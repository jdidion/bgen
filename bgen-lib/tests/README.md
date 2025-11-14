# BGEN Library Tests

This directory contains tests for the BGEN library, including tests ported from the [limix/bgen](https://github.com/limix/bgen) C library.

## Test Files

### Ported from limix/bgen

These tests were ported from the C implementation to ensure compatibility and correctness:

- **test_haplotypes.rs** - Tests for phased (haplotype) genotype data
  - Based on `haplotype.c` from limix/bgen
  - Tests file metadata, variant metadata, genotype properties, probability extraction, and iteration
  - 5 tests, all passing

- **test_complex.rs** - Tests for complex BGEN scenarios
  - Based on `complex.c` from limix/bgen
  - Covers variable ploidy, multi-allelic variants, mixed phased/unphased data
  - 8 tests, all passing

- **test_simple.rs** - Simple smoke tests for debugging
  - Tests basic file opening and variant reading
  - 3 tests, all passing

### Original Tests

- **integration_test.rs** - Original integration tests for the library
  - Tests for basic BGEN v1.2 functionality
  - 7 tests, all passing

- **data_file_tests.rs** - Additional data file tests
  - 17 tests (13 passing, 4 with test data issues)

## Test Data

Test data files are located in `test-data/`:
- `haplotypes.bgen` - Phased genotype data (4 samples, 4 variants)
- `complex.23bits.bgen` - Complex scenarios with variable ploidy and multi-allelic variants
- `example.v11.bgen` - BGEN v1.1 format file (Layout 1 support in progress)

## Running Tests

Run all tests:
```bash
cargo test --package bgen
```

Run specific test file:
```bash
cargo test --package bgen --test test_haplotypes
cargo test --package bgen --test test_complex
```

Run with output:
```bash
cargo test --package bgen -- --nocapture
```

## Test Coverage

The ported tests cover:
- ✅ Phased (haplotype) genotype data
- ✅ Unphased genotype data  
- ✅ Variable ploidy across samples
- ✅ Multi-allelic variants (2-8 alleles)
- ✅ Mixed phased/unphased data in single file
- ✅ Probability extraction and decoding
- ✅ Zlib compression
- ✅ Iterator interface
- ✅ File reset and seeking
- ✅ Sample identifiers
- ⚠️  Layout 1 (v1.1) format (partial support)

## Notes

- Layout 2 (BGEN v1.2+) is fully supported and tested
- Layout 1 (BGEN v1.1) requires additional work for full support
- Test data files are exact copies from the limix/bgen test suite
- Probability values are validated for correctness where ground truth is available

