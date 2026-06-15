# bgen Architectural Assessment

Status: pre-alpha (`0.1.0`). This is a design-level review of the `bgen-lib`
crate (the reader for the BGEN genotype format). It is not a line-by-line
nitpick and does not propose a rewrite. Findings are ordered by impact.

Scope reviewed: `bgen-lib/src/{lib,types,error,parser,reader,decompression,probabilities}.rs`,
the test corpus under `bgen-lib/tests/`, and the workspace manifests. The CLI
crate is untouched scaffolding (see Finding 9).

Reference: BGEN spec v1.1/v1.2/v1.3,
<https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html>.

## Verified state

- `bgen-lib` builds and all 141 tests pass (`cargo test -p bgen`).
- Coverage (cargo-llvm-cov, region / line): total 78.1% / 80.8%. Per-module
  region coverage: `probabilities.rs` 96.4%, `lib.rs` 90.0%, `types.rs` 87.5%,
  `decompression.rs` 85.9%, `reader.rs` 82.6%, `parser.rs` 59.5%, `error.rs` 0%.
- `bgen-cli` does NOT compile (Finding 9).

## Module boundaries

The crate splits cleanly along format concerns:

- `types` holds the data model (`Header`, `VariantIdentifier`, `GenotypeData`
  enum over `Layout1`/`Layout2`, `SamplePloidy`). No I/O, no logic beyond a few
  `from_*` constructors. Good boundary.
- `decompression` isolates zlib/zstd behind one `decompress(data, kind, expected)`
  function. Clean and the right shape.
- `probabilities` holds the bit-unpacking decoder and the per-sample probability
  count math. Self-contained and the best-tested module.
- `parser` holds winnow combinators.
- `reader` holds the streaming `BgenReader<R: Read + Seek>` and the iterator.

The boundaries themselves are sensible. The problem is the relationship between
`parser` and `reader` (Finding 1).

## Findings

### 1. Two divergent parse paths; the public "winnow-based" path is dead and wrong

`reader.rs::read_variant` is the only code path the public API exercises. It
reads the per-variant identifier block (id, rsid, chromosome, position, allele
count, alleles, genotype length) by hand with `read_exact` and
`u16/u32::from_le_bytes`. It then delegates only the genotype-data body to
`parser::parse_genotype_layout1/2`.

Meanwhile `parser.rs` contains a second, complete variant parser,
`parse_variant` + `parse_variant_identifier`, that nothing calls (confirmed by
grep; only `parse_genotype_layout*` are referenced from `reader`). It accounts
for most of `parser.rs`'s 40% uncovered regions.

This is not merely dead code. The two implementations disagree on the variant
block format:

- `parse_variant_identifier` (parser.rs:101) reads a leading `num_samples: u32`
  for every layout before the variant id.
- `read_variant` (reader.rs) reads that leading `u32` only for Layout 1, and
  the integration test `create_test_bgen_v12` builds Layout 2 variant blocks
  with no such prefix.

So if anyone ever "consolidates onto the winnow parser" (the obvious cleanup,
and what the README advertises), Layout 2 parsing silently breaks. The dead
path is a correctness trap, not just clutter. Recommendation: pick one parsing
strategy. Either route `read_variant` through `parser::parse_variant` (and fix
the Layout 2 `num_samples` discrepancy first, with a test that round-trips a
real Layout 2 file through it), or delete `parse_variant` /
`parse_variant_identifier` and stop claiming a winnow hot path in the README.

### 2. README/API claims that the implementation does not honor

- "Winnow-based parsing" and "Zero-Copy ... uses winnow parser combinator for
  efficient parsing" (README, PORTING_SUMMARY): the hot path is hand-rolled
  `read_exact` into owned `Vec<u8>`/`String`, and every field is copied. winnow
  is used only for the header, sample-id block, and genotype body. The "zero
  copy" claim is inaccurate for the data this library exists to read.
- README says it supports "v1.1, v1.2, and v1.3". v1.3 is only zstd compression
  on top of Layout 2, which is handled, so the claim is defensible, but there is
  no v1.3-specific test fixture and nothing asserts the distinction. Either drop
  the explicit v1.3 mention or add a fixture.

These are API-surface honesty issues for a library that will be published to
crates.io/docs.rs. Fix the docs to match the code (or vice versa) before the
first non-pre-alpha release.

### 3. Header free-data length arithmetic is off by 4 (latent, untested)

`parser.rs::parse_header` (lines 36-42):

```rust
let free_data_len = header_length.saturating_sub(20) as usize;
let free_data = if free_data_len > 0 {
    take(free_data_len - 4).parse_next(input)?.to_vec()
} else { Vec::new() };
```

The header bytes handed to this function begin at the `header_length` field.
Bytes consumed before free data: header_length(4) + num_variants(4) +
num_samples(4) + magic(4) = 16. The trailing flags are 4 bytes. So free-data
length is `header_length - 20`, which the first line computes correctly. The
second line then takes `free_data_len - 4` (= `header_length - 24`) and
afterwards reads the 4-byte flags. Net effect: when `header_length > 20`
(non-empty free data), the flags are read 4 bytes too early and the last 4
bytes of the free-data region are misinterpreted. Compression/layout/sample-id
flags would be parsed from the wrong offset.

Every test fixture has `header_length == 20` (empty free data), so the `else`
branch runs and the bug is invisible. The free-data area is exactly where
"identifying information" lives per the spec (the field is even documented that
way in `types::Header`), so a real-world file with provenance metadata in the
header is the case most likely to hit this. Recommendation: drop the `- 4`,
then add a fixture with non-empty free data and assert both `free_data` and the
flag-derived fields.

### 4. Error type collapses parse failures into `Parse(String)` via `{:?}`

`error.rs` defines a reasonable `BgenError` enum, but the variant-reading path
turns every winnow `ErrMode` into `BgenError::Parse(format!("{:?}", e))`. The
`From<ParseError<...>>` impls do the same. Consequences:

- Callers cannot distinguish "file truncated" from "bad UTF-8 in an allele"
  from "invalid ploidy byte" programmatically; they get a debug-formatted
  string.
- The structured variants `InvalidData`, `UnsupportedLayout`,
  `UnsupportedCompression` exist but are barely used; layout/compression
  rejection happens inside winnow as an opaque `ErrMode::Cut` and surfaces as
  `Parse(...)`, not as `UnsupportedLayout(n)`.

For a format library, error specificity is part of the API. Recommendation:
carry the offending value into the typed variants (e.g. return
`UnsupportedCompression(bits)` from the header parse rather than a cut), and
reserve `Parse(String)` for genuinely structural failures.

### 5. Bioinformatics: coordinate-system and identifier semantics are undocumented

This is the highest-value gap for a bio library, because silent coordinate
errors are the classic way genotype tooling produces wrong science.

- `VariantIdentifier::position` is a bare `u32` copied from the file. BGEN
  positions are 1-based, but nothing in the type, docs, or tests states this.
  Downstream code mixing this with a 0-based or half-open source (BED, internal
  arrays) will be off by one with no warning. Recommendation: document the
  coordinate convention on the field, and consider a newtype
  (`struct Position(u32)`) so it cannot be silently confused with an index.
- `chromosome` is a free `String` with no normalization. BGEN files in the wild
  use "1", "01", "chr1", "X", "0X" inconsistently (the test fixture
  `example.14bits.bgen` itself stores "01"). The library passes bytes through,
  which is a defensible low-level choice, but it should be a documented,
  deliberate decision, and there should be a note that callers must normalize.
  The empty-chromosome case is tested (`zero_len_chrom_id.bgen`); the
  zero-padded / `chr`-prefixed variation is not acknowledged.
- `alleles` ordering and the first-allele-is-reference convention is not
  documented on the type. For multi-allelic variants (the corpus goes up to 8
  alleles) the index-to-allele mapping is load-bearing for interpreting
  probabilities; it deserves an explicit doc contract.
- No validation that `position`, allele count, or ploidy are self-consistent
  with the genotype block. `read_variant` trusts the file. For a parser that
  will be fed adversarial or corrupt files, a documented "we do not validate
  biological plausibility, only structural framing" stance (or actual checks)
  should be chosen on purpose.

### 6. Bioinformatics: probability extraction returns flat `Vec<f64>` with no genotype mapping

`extract_layout2_probabilities` returns `Vec<Option<Vec<f64>>>`: per sample,
either missing or a flat probability vector. The mapping from vector index to
genotype (which ordered genotype each probability corresponds to, and the
inferred final probability that BGEN omits) lives only in prose in
PORTING_SUMMARY and in test comments. For unphased multi-allelic or
higher-ploidy data the genotype enumeration order is non-obvious and is exactly
where a consumer will get it wrong.

This is an API-shape decision worth making before 1.0: either expose the
genotype labels alongside the probabilities (so a caller knows index 3 is, say,
genotype AAB), or document the enumeration order precisely on the function and
add a test that pins it for a triallelic / triploid case. The numeric values
are well tested against four reference implementations; the *meaning* of the
positions is not surfaced in types.

### 7. Layout 1 uncompressed-size and bit-depth assumptions are implicit

`reader.rs` computes the Layout 1 decompressed size as
`num_samples * 6` (3 probabilities x 2 bytes) and `parse_genotype_layout1`
re-encodes the same `* 6` constant. Layout 1 is always 16-bit diploid
biallelic, so the constant is correct, but it is duplicated in two places with
no shared named constant and no assertion tying it to the 16-bit assumption. If
Layout 1 handling is ever touched, the two sites can drift. Minor, but it is the
kind of magic number that causes format bugs. Extract a named constant or a
single helper.

### 8. `read_variant` does no bounds sanity before allocating

Each variant read does `let mut buf = vec![0u8; len as usize]` for id, rsid,
chromosome, each allele, and the genotype block, where `len` comes straight from
the file (`u16` or `u32`). A corrupt or hostile file can declare a 4 GiB allele
and the reader will attempt the allocation before `read_exact` fails. For a
parser that may ingest untrusted files this is a denial-of-service shape.
`#![deny(unsafe_code)]` protects memory safety but not resource exhaustion.
Recommendation: cap per-field lengths against a sane bound (or against remaining
file size) before allocating, and add a truncated-file fixture to
`test_robustness`.

### 9. CLI crate is non-compiling scaffolding

`bgen-cli` fails to build: `src/version.rs` imports `once_cell::sync::Lazy` but
`once_cell` is not in `bgen-cli/Cargo.toml`. The whole `main.rs` is template
boilerplate (`DELETEME` args, prints `Arg = ...`) and exposes none of the
library. Because `cargo test --workspace` builds the CLI, the workspace as a
whole is currently red even though the library is green. Either wire the CLI to
the library and add the missing dependency, or exclude it from the workspace
default members until it is real. As-is it will break any CI that runs
`--workspace`.

### 10. Minor

- `lib.rs` magic-number parse loops `for i in 0..4 { magic[i] = ... }`; clippy
  flags it. `take(4)` into the array is cleaner and matches the rest of the
  parser.
- `parser.rs` computes `(total_bits + 7) / 8`; clippy suggests `div_ceil`.
- `error.rs` has 0% coverage. The `From` impls and most variants are never
  exercised by a test. Once errors are made specific (Finding 4), add tests that
  assert the variant returned for a bad-magic, bad-layout, bad-compression, and
  truncated file.
- `thiserror = "1"` while the ecosystem is on 2.x; a pre-1.0 lib is the cheap
  time to bump.

## Test corpus assessment

Strong where it is strong: 141 tests, real fixtures from four independent
implementations (limix C, jeremymcrae Python, OpenMendel Julia, the C++
reference), bit depths 1-32, zlib and zstd, variable ploidy 1-4, up to 8
alleles, phased and unphased. Probability values are cross-validated against
those implementations. This is genuinely good coverage of the happy paths and
of the genotype math.

Gaps, all of which line up with the findings above:

- No fixture with non-empty header free data (Finding 3 is therefore untested).
- No truncated / structurally-corrupt fixture beyond bad magic (Findings 4, 8).
- The dead winnow `parse_variant` path is uncovered (Finding 1).
- `error.rs` is at 0% (Finding 10).
- No assertion pinning the index-to-genotype meaning of extracted probabilities
  for a multi-allelic/higher-ploidy case (Finding 6).
- `DEVELOPING.md` says the project uses `rstest`, but the tests use plain
  `#[test]`; `rstest` is a dev-dependency that nothing imports. Either adopt it
  (parameterizing the many near-duplicate per-file tests is a natural fit) or
  drop the dependency and the doc claim.

## Summary

The data model and module split are sound, and the probability/decompression
core is well tested against multiple references. The two things to resolve
before this leaves pre-alpha are (a) the duplicated-and-divergent parse paths
plus the README claims that describe a hot path the code does not use
(Findings 1-2), and (b) the bioinformatics contract gaps around coordinates,
identifiers, and probability-to-genotype mapping that are the usual source of
silent scientific error (Findings 5-6). The header free-data off-by-4
(Finding 3) and the unbounded allocations (Finding 8) are concrete latent bugs
worth fixing while the fixtures to expose them are being added. The CLI crate
(Finding 9) should be either finished or excluded so the workspace builds green.
