# BGEN Library Tests

This directory contains comprehensive tests for the BGEN library, including tests ported from the [limix/bgen](https://github.com/limix/bgen) C library and additional edge case, robustness, and stress tests.

## Overview

**Total: 141 tests** (all passing ✅)
- Unit tests for individual components: 12 tests
- Integration tests with real data files: 17 tests
- Ported from limix/bgen: 16 tests (haplotypes + complex + simple)
- v1.1 format tests: 5 tests
- Synthetic data tests: 7 tests
- Edge case tests: 15 tests
- Robustness and stress tests: 13 tests
- Python bgen compatibility tests: 14 tests
- Julia BGEN.jl compatibility tests: 20 tests
- C++ BGEN library compatibility tests: 22 tests

## Test Files

### Ported from limix/bgen

These tests were ported from the C implementation to ensure compatibility and correctness:

- **test_haplotypes.rs** - Tests for phased (haplotype) genotype data
  - Based on `haplotype.c` from limix/bgen
  - Tests file metadata, variant metadata, genotype properties, probability extraction, and iteration
  - 5 tests, all passing ✅

- **test_complex.rs** - Tests for complex BGEN scenarios
  - Based on `complex.c` from limix/bgen
  - Covers variable ploidy (1-4), multi-allelic variants (2-8 alleles), mixed phased/unphased data
  - 8 tests, all passing ✅

- **test_simple.rs** - Simple smoke tests for debugging
  - Tests basic file opening and variant reading
  - 3 tests, all passing ✅

### Format-Specific Tests

- **test_v11_format.rs** - Tests for BGEN v1.1 (Layout 1) format
  - Tests reading older BGEN format files
  - Validates Layout 1 specific behavior (always diploid, biallelic, different compression handling)
  - 5 tests, all passing ✅

### Integration Tests

- **integration_test.rs** - Original integration tests for the library
  - Tests for basic BGEN v1.2 functionality with synthetic data
  - 7 tests, all passing ✅

- **data_file_tests.rs** - Comprehensive data file tests
  - Tests using real BGEN files from multiple sources
  - Validates exact probability values, variant metadata, and edge cases
  - 17 tests, all passing ✅

### Edge Case Tests

- **test_edge_cases.rs** - 15 tests for edge cases and boundary conditions
  - **`test_missing_data_handling`**: Validates proper handling of missing genotype data
  - **`test_empty_chromosome_id`**: Tests parsing of variants with empty chromosome identifiers
  - **`test_monoallelic_variant`**: Verifies all variants have at least 2 alleles (BGEN requirement)
  - **`test_high_ploidy`**: Tests handling of tetraploid samples (ploidy = 4)
  - **`test_multiallelic_high_count`**: Validates variants with 8 alleles and probability extraction
  - **`test_low_precision_probabilities`**: Tests 1-bit precision (probabilities are 0.0 or 1.0)
  - **`test_high_precision_probabilities`**: Tests 32-bit precision with fine-grained values
  - **`test_sequential_variant_reading`**: Validates sequential reading of many variants
  - **`test_reset_and_reread`**: Tests that reset works and variants can be re-read identically
  - **`test_sample_count_consistency`**: Ensures sample counts are consistent across all variants
  - **`test_invalid_file_magic`**: Tests rejection of files with invalid magic numbers
  - **`test_allele_strings`**: Validates proper decoding of allele strings including multi-character alleles
  - **`test_probability_sum_unphased`**: Tests that unphased genotype probabilities sum to ~1.0
  - **`test_different_bit_precisions`**: Tests files with 1, 14, 23, and 32-bit precision
  - **`test_file_position_after_reading`**: Validates correct file position tracking during reading

### Robustness and Stress Tests

- **test_robustness.rs** - 13 tests for robustness under stress conditions
  - **`test_large_file_handling`**: Tests reading from files with 500 samples and 199 variants
  - **`test_repeated_reset`**: Validates that multiple resets work correctly
  - **`test_partial_file_reading`**: Tests reading only some variants and resetting mid-stream
  - **`test_interleaved_operations`**: Tests mixing different operations (reading, header access, sample IDs)
  - **`test_memory_efficiency`**: Verifies no memory leaks when reading many variants
  - **`test_variant_consistency`**: Ensures reading the same variant twice gives identical results
  - **`test_sample_identifier_access`**: Tests that sample IDs remain accessible during reading
  - **`test_mixed_precision_files`**: Tests reading multiple files with different bit precisions
  - **`test_layout_differences`**: Validates correct handling of Layout 1 (v1.1) vs Layout 2 (v1.2)
  - **`test_phasing_consistency`**: Tests that phasing information is consistent within variants
  - **`test_ploidy_boundaries`**: Validates ploidy ranges from 1 (haploid) to 4 (tetraploid)
  - **`test_allele_count_boundaries`**: Tests allele counts from 2 to 8 alleles
  - **`test_header_immutability`**: Ensures header information doesn't change during reading

### Python bgen Compatibility Tests

- **test_python_compat.rs** - 14 tests ported from [jeremymcrae/bgen](https://github.com/jeremymcrae/bgen)
  - **`test_load_example_8bits`**: Tests 8-bit precision file loading
  - **`test_load_example_16bits`**: Tests 16-bit precision file loading
  - **`test_load_example_2bits`**: Tests 2-bit precision with quantized values
  - **`test_zstd_compressed`**: Tests Zstd compression (in addition to Zlib)
  - **`test_load_complex_16bits`**: Tests complex file with variable ploidy at 16-bit precision
  - **`test_load_complex_base`**: Tests base complex file format
  - **`test_bit_depth_consistency`**: Tests files with 1, 2, 8, 14, 16, 32-bit depths
  - **`test_missing_file_error`**: Tests graceful handling of missing files
  - **`test_probability_precision`**: Tests quantization matches bit depth
  - **`test_all_variants_readable_multiple_files`**: Tests reading all variants from multiple files
  - **`test_sample_identifiers`**: Tests sample identifier parsing
  - **`test_complex_multiallelic`**: Tests multi-allelic variants (2-8 alleles)
  - **`test_zstd_vs_zlib_consistency`**: Compares Zstd and Zlib results for consistency
  - **`test_complex_variable_ploidy_all_variants`**: Tests ploidy for all 10 complex variants

### Julia BGEN.jl Compatibility Tests

- **test_julia_compat.rs** - 20 tests ported from [OpenMendel/BGEN.jl](https://github.com/OpenMendel/BGEN.jl)
  - **`test_header_fields`**: Validates exact header field values (offset, length, num_variants, num_samples, compression, layout)
  - **`test_file_size`**: Tests that file size matches expected value
  - **`test_samples`**: Tests sample identifier parsing and format (e.g., "sample_001", "sample_002", ...)
  - **`test_variant_metadata`**: Tests variant metadata parsing (ID, RSID, chromosome, position, alleles)
  - **`test_preamble_fields`**: Tests genotype preamble fields (phased, min/max ploidy, bit depth, num_samples)
  - **`test_getters`**: Tests getter functions for file-level and variant-level properties
  - **`test_10bit_precision`**: Tests 10-bit precision specifically
  - **`test_11bit_precision`**: Tests 11-bit precision
  - **`test_complex_24bit`**: Tests complex file with 24-bit precision
  - **`test_all_variants_readable_10bits`**: Tests reading all 199 variants from 10-bit file
  - **`test_haplotypes_dosage`**: Tests haplotype dosage calculation for phased data
  - **`test_missing_file_julia`**: Tests graceful handling of non-existent files
  - **`test_variant_order`**: Tests that variants are read in correct order
  - **`test_complex_ploidy_values`**: Tests specific ploidy values in complex file (1, 2, 2, 2) and (1, 1, 1, 1)
  - **`test_bit_depth_range`**: Tests various bit depths (1, 2, 8, 10, 11, 14, 16, 32) are correctly identified
  - **`test_probability_bounds`**: Tests that all probabilities are within [0, 1] across multiple files
  - **`test_consistent_sample_count`**: Tests sample count is consistent across variants
  - **`test_allele_consistency`**: Tests that alleles are consistently parsed and non-empty
  - **`test_compression_type`**: Tests that compression type (Zlib, Zstd) is correctly identified
  - **`test_layout_type`**: Tests that layout type (V1, V2) is correctly identified

### C++ BGEN Library Compatibility Tests

- **test_cpp_compat.rs** - 22 tests ported from the reference C++ implementation (https://enkre.net/cgi-bin/code/bgen)
  - **Header Format Tests (3 tests)**:
    - **`test_header_block_reading_basic`**: Tests basic header parsing
    - **`test_header_v11_format`**: Tests v1.1 format header
    - **`test_header_with_different_compressions`**: Tests Zlib and Zstd compression detection
  - **Variant Data Block Tests - V1.0/V1.1 (2 tests)**:
    - **`test_v10_v11_variant_reading`**: Tests v1.1 variant block reading
    - **`test_v11_all_variants_readable`**: Tests reading all 199 variants from v1.1 file
  - **Variant Data Block Tests - V1.2 (4 tests)**:
    - **`test_v12_unphased_data_reading`**: Tests unphased data reading
    - **`test_v12_phased_data_reading`**: Tests phased (haplotype) data reading
    - **`test_v12_multiple_bit_depths`**: Tests specific bit depths (1, 2, 8, 14, 16, 32)
    - **`test_v12_all_bit_depths_1_to_32`**: Tests all available bit depth files
  - **Probability Bound Tests (2 tests)**:
    - **`test_probability_values_in_bounds`**: Tests probabilities are in [0, 1]
    - **`test_probability_sum_constraint`**: Tests probability sums approximately equal 1.0
  - **Complex Variant Tests (2 tests)**:
    - **`test_complex_variable_ploidy`**: Tests variable ploidy (1, 2, 2, 2)
    - **`test_complex_multiallelic`**: Tests multi-allelic variants (3+ alleles)
    - **`test_complex_all_bit_depths`**: Tests complex files with various bit depths
  - **Sample Count Tests (2 tests)**:
    - **`test_sample_count_consistency`**: Tests sample count consistency across variants
    - **`test_different_sample_counts`**: Tests files with different sample counts (4, 500)
  - **Variant Identifier Tests (2 tests)**:
    - **`test_variant_identifiers_complete`**: Tests all identifier fields are parsed
    - **`test_variant_position_ordering`**: Tests variant positions are in order
  - **Round-trip and Consistency Tests (2 tests)**:
    - **`test_reset_and_reread`**: Tests resetting and re-reading variants
    - **`test_partial_reading`**: Tests reading only some variants
  - **Error Handling Tests (2 tests)**:
    - **`test_missing_file_error`**: Tests graceful handling of missing files
    - **`test_invalid_file_error`**: Tests rejection of invalid BGEN files

## Test Data

Test data files are located in `tests/data/`:

### From limix/bgen
- `haplotypes.bgen` - Phased genotype data (4 samples, 4 variants)
- `complex.23bits.bgen` - Complex scenarios with variable ploidy (1-4) and multi-allelic variants (2-8)
- `example.v11.bgen` - BGEN v1.1 format file (500 samples, 199 variants, Layout 1)

### From jeremymcrae/bgen (Python parser)
- `example.2bits.bgen` - 2-bit precision (500 samples, 199 variants)
- `example.8bits.bgen` - 8-bit precision (500 samples, 199 variants)
- `example.16bits.bgen` - 16-bit precision (500 samples, 199 variants)
- `example.16bits.zstd.bgen` - 16-bit precision with Zstd compression
- `complex.16bits.bgen` - Complex file with 16-bit precision (4 samples, 10 variants)
- `complex.bgen` - Base complex file (4 samples, 10 variants, variable precision)

### From OpenMendel/BGEN.jl (Julia parser)
- `example.10bits.bgen` - 10-bit precision (500 samples, 199 variants)
- `example.11bits.bgen` - 11-bit precision (500 samples, 199 variants)
- `complex.24bits.bgen` - Complex file with 24-bit precision (4 samples, 10 variants)

### Reference Data Files
- `example.gen` - GEN format reference data (for validation)
- `example.sample` - Sample file for GEN format
- `haplotypes.haps` - HAPS format reference data (for haplotypes validation)
- `complex.vcf` - VCF format reference data (for complex file validation)
- `complex.sample` - Sample file for complex data

### Additional Test Files
- `example.1bits.bgen` - 1-bit precision (500 samples, 199 variants)
- `example.14bits.bgen` - 14-bit precision (500 samples, 199 variants)
- `example.32bits.bgen` - 32-bit precision (500 samples, 199 variants)
- `zero_len_chrom_id.bgen` - Edge case with empty chromosome ID
- `random.bgen` - Random test data
- `roundtrip1.bgen` - Roundtrip test data
- `example.matrix` - Matrix format example

## Running Tests

Run all tests:
```bash
cargo test
# Output: Total: 99 passed, 0 failed, 0 ignored
```

Run specific test file:
```bash
cargo test --test test_haplotypes
cargo test --test test_complex
cargo test --test test_edge_cases
cargo test --test test_robustness
cargo test --test test_python_compat
```

Run tests by pattern:
```bash
# Run all ploidy-related tests
cargo test ploidy

# Run all precision-related tests
cargo test precision
```

Run with output:
```bash
cargo test -- --nocapture
```

Run a single test:
```bash
cargo test --test test_edge_cases test_high_ploidy -- --nocapture
```

## Test Coverage

### Comprehensive Feature Coverage

#### ✅ File Format Support
- **Layout 1 (BGEN v1.1)**: Fully supported and tested
  - Always diploid, biallelic
  - No uncompressed length prefix in genotype data
  - `num_samples` field in variant blocks
- **Layout 2 (BGEN v1.2+)**: Fully supported and tested
  - Variable ploidy (1-4)
  - Multi-allelic variants (2-8 alleles)
  - Uncompressed length prefix in genotype data

#### ✅ Compression
- Zlib compression (fully tested)
- Zstd compression (implemented, not extensively tested - no test data)
- No compression (tested)

#### ✅ Probability Precision
- 1-bit precision (0.0 or 1.0 only)
- 14-bit precision
- 23-bit precision
- 32-bit precision (high precision floating point)

#### ✅ Genotype Data
- Phased (haplotype) data
- Unphased genotype data
- Variable ploidy across samples (haploid to tetraploid)
- Missing data handling
- Probability extraction and validation

#### ✅ File Operations
- Sequential variant reading
- Iterator interface
- File reset and seeking
- Header access
- Sample identifier access
- File position tracking

#### ✅ Edge Cases
- Empty/zero-length chromosome IDs
- Boundary values (min/max ploidy, allele counts)
- Invalid magic numbers (rejection)
- Large files (500 samples, 199 variants)
- Probability sum validation
- Sample count consistency

#### ✅ Robustness
- Memory efficiency (no leaks)
- Repeated operations (multiple resets)
- Partial file reading
- Interleaved operations
- Variant consistency across reads
- Header immutability

## Key Test Patterns

### 1. Edge Cases
- Empty/zero-length fields
- Boundary values (min/max ploidy, allele counts)
- Low and high precision probabilities
- Missing data handling

### 2. Robustness
- Large file handling (500 samples, 199 variants)
- Repeated operations (reset, re-read)
- Partial file reading
- Memory efficiency
- State consistency

### 3. Correctness
- Probability validation (range [0,1], sum to 1 for unphased)
- Allele string decoding
- Sample count consistency
- Header immutability
- File position tracking

### 4. Format Support
- Layout 1 (v1.1) vs Layout 2 (v1.2)
- Different compression methods (zlib, zstd, none)
- Variable ploidy (1-4)
- Multi-allelic variants (2-8 alleles)
- Phased vs unphased data
- Bit precisions (1, 14, 23, 32 bits)

## Future Test Additions

Potential areas for additional testing:

1. **Performance benchmarks**
   - Reading speed for large files
   - Memory usage profiling
   - Comparison with other BGEN parsers

2. **Error recovery tests**
   - Truncated files
   - Corrupted data
   - Malformed headers

3. **Concurrent access tests**
   - Multiple readers
   - Thread safety validation

4. **Very large file stress tests**
   - Files with millions of variants
   - Files with thousands of samples
   - Memory mapping considerations

5. **Fuzzing tests**
   - Random malformed files
   - Boundary condition fuzzing
   - Security testing

6. **Custom test data generation**
   - Programmatic BGEN file creation
   - Known-value validation
   - Roundtrip testing (read → write → read)

## Notes

- **Layout 2 (BGEN v1.2+)** is fully supported and comprehensively tested
- **Layout 1 (BGEN v1.1)** is fully supported with proper handling of format differences
- Test data files include copies from both limix/bgen and jeremymcrae/bgen test suites
- Probability values are validated for correctness where ground truth is available
- All 99 tests pass with zero warnings
- Tests cover both synthetic and real-world BGEN files
- **Zstd compression** is fully tested (in addition to Zlib)

## Test Comparison

Tests have been ported from both the C implementation ([limix/bgen](https://github.com/limix/bgen)) and Python implementation ([jeremymcrae/bgen](https://github.com/jeremymcrae/bgen)). The test suite covers:

1. **Edge case handling**: Missing data, empty fields, boundary values
2. **Format variations**: Different layouts, compressions, and precisions
3. **Stress testing**: Large files, repeated operations, memory efficiency
4. **Correctness**: Probability validation, consistency checks
5. **Robustness**: Error handling, state management, file positioning

## References

- **limix/bgen C library**: https://github.com/limix/bgen
- **Python bgen parser**: https://github.com/jeremymcrae/bgen
- **BGEN format specification**: https://www.chg.ox.ac.uk/~gav/bgen_format/
- **BGEN software and tools**: https://www.chg.ox.ac.uk/~gav/bgen_format/software.html
