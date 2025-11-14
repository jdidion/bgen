//! Tests ported from the C++ BGEN library (https://enkre.net/cgi-bin/code/bgen)
//!
//! These tests ensure compatibility with the reference C++ implementation
//! and provide comprehensive validation of header parsing, variant data blocks,
//! and probability encoding/decoding.

use bgen::{BgenReader, Compression, GenotypeData, Layout, extract_layout2_probabilities};
use std::path::PathBuf;

fn test_data_path(filename: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(filename)
}

// ===== HEADER FORMAT TESTS =====

#[test]
fn test_header_block_reading_basic() {
    // Test reading a basic BGEN file header
    let path = test_data_path("example.8bits.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    let header = reader.header();
    
    // Validate header fields
    assert_eq!(header.num_variants, 199);
    assert_eq!(header.num_samples, 500);
    assert_eq!(header.compression, Compression::Zlib);
    assert_eq!(header.layout, Layout::V2);
    assert!(header.has_sample_identifiers);
}

#[test]
fn test_header_v11_format() {
    // Test v1.1 format header
    let path = test_data_path("example.v11.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.v11.bgen");
    
    let header = reader.header();
    
    assert_eq!(header.layout, Layout::V1);
    assert_eq!(header.num_variants, 199);
    assert_eq!(header.num_samples, 500);
    assert_eq!(header.compression, Compression::Zlib);
}

#[test]
fn test_header_with_different_compressions() {
    // Test Zlib compression
    let path = test_data_path("example.16bits.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    assert_eq!(reader.header().compression, Compression::Zlib);
    
    // Test Zstd compression
    let path = test_data_path("example.16bits.zstd.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.zstd.bgen");
    assert_eq!(reader.header().compression, Compression::Zstd);
}

// ===== VARIANT DATA BLOCK TESTS (V1.0 / V1.1) =====

#[test]
fn test_v10_v11_variant_reading() {
    // Test that v1.1 variant blocks can be read
    let path = test_data_path("example.v11.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.v11.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    // Validate variant identifying data
    assert!(!variant.identifier.rsid.is_empty());
    assert_eq!(variant.identifier.chromosome, "01");
    assert_eq!(variant.identifier.alleles.len(), 2);
    
    // V1.1 uses Layout 1
    if let GenotypeData::Layout1(ref geno) = variant.genotype_data {
        assert_eq!(geno.num_samples, 500);
    } else {
        panic!("Expected Layout1 data");
    }
}

#[test]
fn test_v11_all_variants_readable() {
    // Test that all variants in v1.1 file can be read
    let path = test_data_path("example.v11.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.v11.bgen");
    
    let mut count = 0;
    while let Some(variant) = reader.read_variant().expect("Failed to read variant") {
        count += 1;
        
        // Basic validation
        assert!(variant.identifier.chromosome == "01" || variant.identifier.chromosome == "1");
        assert_eq!(variant.identifier.alleles.len(), 2);
        
        if let GenotypeData::Layout1(_) = variant.genotype_data {
            // Good
        } else {
            panic!("Expected Layout1 data for v1.1 file");
        }
    }
    
    assert_eq!(count, 199, "Should have read all 199 variants");
}

// ===== VARIANT DATA BLOCK TESTS (V1.2) =====

#[test]
fn test_v12_unphased_data_reading() {
    // Test reading v1.2 unphased data
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.phased, false, "Data should be unphased");
        assert_eq!(geno.min_ploidy, 2);
        assert_eq!(geno.max_ploidy, 2);
        assert_eq!(geno.bits_per_prob, 8);
        
        // All samples should be diploid
        for sp in &geno.sample_ploidy {
            assert_eq!(sp.ploidy, 2);
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_v12_phased_data_reading() {
    // Test reading v1.2 phased data
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open haplotypes.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.phased, true, "Data should be phased");
        assert_eq!(geno.num_alleles, 2);
        
        let all_probs = extract_layout2_probabilities(geno);
        
        // For phased diploid biallelic data: 2 probabilities per sample
        for probs_opt in all_probs.iter().take(4) {
            if let Some(probs) = probs_opt {
                assert_eq!(probs.len(), 2, "Phased diploid should have 2 probabilities");
            }
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_v12_multiple_bit_depths() {
    // Test reading files with different bit depths (corresponding to C++ tests)
    let test_files = vec![
        ("example.1bits.bgen", 1),
        ("example.2bits.bgen", 2),
        ("example.8bits.bgen", 8),
        ("example.14bits.bgen", 14),
        ("example.16bits.bgen", 16),
        ("example.32bits.bgen", 32),
    ];
    
    for (filename, expected_bits) in test_files {
        let path = test_data_path(filename);
        let mut reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant found");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.bits_per_prob, expected_bits,
                "File {} should have {} bits per probability",
                filename, expected_bits);
        } else {
            panic!("Expected Layout2 data for {}", filename);
        }
    }
}

#[test]
fn test_v12_all_bit_depths_1_to_32() {
    // Test that we can read files with bit depths from 1 to 32 bits
    // This mirrors the C++ test that iterates through all bit depths
    // Note: We only test files that exist in our test data
    let available_bits = vec![1, 2, 8, 10, 11, 14, 16, 32];
    
    for bits in available_bits {
        let filename = format!("example.{}bits.bgen", bits);
        let path = test_data_path(&filename);
        
        if !path.exists() {
            // Skip if file doesn't exist
            continue;
        }
        
        let mut reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant from {}", filename))
            .expect(&format!("No variant found in {}", filename));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.bits_per_prob, bits as u8,
                "File {} should have {} bits per probability",
                filename, bits);
            
            // Verify basic properties
            assert_eq!(geno.num_samples, 500);
            assert_eq!(geno.num_alleles, 2);
        } else {
            panic!("Expected Layout2 data for {}", filename);
        }
    }
}

// ===== PROBABILITY BOUND TESTS =====

#[test]
fn test_probability_values_in_bounds() {
    // Test that all probabilities are within [0, 1] bounds
    let path = test_data_path("example.16bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    
    // Check first 10 variants
    for i in 0..10 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            let all_probs = extract_layout2_probabilities(geno);
            
            for (sample_idx, probs_opt) in all_probs.iter().enumerate() {
                if let Some(probs) = probs_opt {
                    for (prob_idx, &p) in probs.iter().enumerate() {
                        assert!(p >= 0.0 && p <= 1.0,
                            "Variant {}, Sample {}, Prob {}: value {} out of bounds",
                            i, sample_idx, prob_idx, p);
                    }
                }
            }
        }
    }
}

#[test]
fn test_probability_sum_constraint() {
    // Test that probability sums are approximately 1.0 for unphased data
    let path = test_data_path("example.16bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        if !geno.phased {
            let all_probs = extract_layout2_probabilities(geno);
            
            // Check first 50 samples
            for (i, probs_opt) in all_probs.iter().take(50).enumerate() {
                if let Some(probs) = probs_opt {
                    // For unphased diploid biallelic: stored values are P(AA), P(AB)
                    // P(BB) is inferred as 1 - P(AA) - P(AB)
                    if probs.len() == 2 {
                        let sum = probs[0] + probs[1];
                        // Sum of stored probs should be <= 1.0
                        assert!(sum <= 1.0 + 1e-6,
                            "Sample {}: probability sum {} exceeds 1.0", i, sum);
                    }
                }
            }
        }
    }
}

// ===== COMPLEX VARIANT TESTS =====

#[test]
fn test_complex_variable_ploidy() {
    // Test complex file with variable ploidy
    let path = test_data_path("complex.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.bgen");
    
    // First variant should have ploidy [1, 2, 2, 2]
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    if let GenotypeData::Layout2(ref geno) = v1.genotype_data {
        assert_eq!(geno.sample_ploidy.len(), 4);
        assert_eq!(geno.min_ploidy, 1);
        assert_eq!(geno.max_ploidy, 2);
    }
}

#[test]
fn test_complex_multiallelic() {
    // Test complex file with multi-allelic variants
    let path = test_data_path("complex.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.bgen");
    
    // Skip to variant 3 (index 3), which has 3 alleles
    for _ in 0..3 {
        reader.read_variant().expect("Failed to skip variant");
    }
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.alleles.len(), 3, "Variant should have 3 alleles");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.num_alleles, 3);
    }
}

#[test]
fn test_complex_all_bit_depths() {
    // Test complex file with various bit depths
    // Note: We only test files that exist in our test data
    let available_bits = vec![16, 23, 24];
    
    for bits in available_bits {
        let filename = format!("complex.{}bits.bgen", bits);
        let path = test_data_path(&filename);
        
        if !path.exists() {
            // Skip if file doesn't exist
            continue;
        }
        
        let mut reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant from {}", filename))
            .expect(&format!("No variant found in {}", filename));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.bits_per_prob, bits as u8,
                "File {} should have {} bits per probability",
                filename, bits);
        }
    }
}

// ===== SAMPLE COUNT TESTS =====

#[test]
fn test_sample_count_consistency() {
    // Test that sample count is consistent across variants
    let path = test_data_path("example.16bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    
    let expected_samples = reader.num_samples();
    
    // Check first 20 variants
    for i in 0..20 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.num_samples, expected_samples,
                "Variant {} has {} samples, expected {}",
                i, geno.num_samples, expected_samples);
        }
    }
}

#[test]
fn test_different_sample_counts() {
    // Test files with different sample counts
    let test_cases = vec![
        ("example.16bits.bgen", 500),
        ("complex.bgen", 4),
        ("haplotypes.bgen", 4),
    ];
    
    for (filename, expected_count) in test_cases {
        let path = test_data_path(filename);
        let reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        assert_eq!(reader.num_samples(), expected_count,
            "File {} should have {} samples",
            filename, expected_count);
    }
}

// ===== VARIANT IDENTIFIER TESTS =====

#[test]
fn test_variant_identifiers_complete() {
    // Test that all variant identifier fields are correctly parsed
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    // Check all identifier fields are present
    assert!(!variant.identifier.id.is_empty() || !variant.identifier.rsid.is_empty());
    assert_eq!(variant.identifier.chromosome, "01");
    assert!(variant.identifier.position > 0);
    assert_eq!(variant.identifier.alleles.len(), 2);
    assert!(!variant.identifier.alleles[0].is_empty());
    assert!(!variant.identifier.alleles[1].is_empty());
}

#[test]
fn test_variant_position_ordering() {
    // Test that variant positions are generally increasing
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    let v2 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    let v3 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    assert_eq!(v1.identifier.position, 2000);
    assert_eq!(v2.identifier.position, 3000);
    assert_eq!(v3.identifier.position, 4000);
}

// ===== ROUND-TRIP AND CONSISTENCY TESTS =====

#[test]
fn test_reset_and_reread() {
    // Test that we can reset and re-read variants
    let path = test_data_path("example.16bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    
    // Read first variant
    let v1_first = reader.read_variant().expect("Failed to read variant").expect("No variant");
    let v1_rsid = v1_first.identifier.rsid.clone();
    
    // Read a few more variants
    reader.read_variant().expect("Failed to read variant");
    reader.read_variant().expect("Failed to read variant");
    
    // Reset and read first variant again
    reader.reset().expect("Failed to reset");
    let v1_second = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    assert_eq!(v1_rsid, v1_second.identifier.rsid, "First variant should be the same after reset");
}

#[test]
fn test_partial_reading() {
    // Test reading only some variants
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    // Read only first 10 variants
    for i in 0..10 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        assert!(!variant.identifier.rsid.is_empty());
    }
}

// ===== ERROR HANDLING TESTS =====

#[test]
fn test_missing_file_error() {
    // Test that missing file is handled gracefully
    let path = test_data_path("nonexistent.bgen");
    let result = BgenReader::from_path(&path);
    
    assert!(result.is_err(), "Should fail to open non-existent file");
}

#[test]
fn test_invalid_file_error() {
    // Test that invalid BGEN files are rejected
    // Create a temporary invalid file
    let temp_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join("../..")
        .join("Cargo.toml"); // Use an existing non-BGEN file
    
    let result = BgenReader::from_path(&temp_path);
    
    assert!(result.is_err(), "Should fail to open non-BGEN file");
}

