//! Tests ported from the Python bgen parser (https://github.com/jeremymcrae/bgen)
//!
//! These tests ensure compatibility with the Python implementation and test
//! additional scenarios like Zstd compression and various bit depths.

use bgen::{BgenReader, Compression, GenotypeData, Layout, extract_layout2_probabilities};
use std::path::PathBuf;

fn test_data_path(filename: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(filename)
}

/// Helper to calculate epsilon based on bit depth
fn epsilon(bit_depth: u8) -> f64 {
    2.0 / ((1u64 << (bit_depth - 1)) as f64)
}

/// Helper to check if two probability values are approximately equal given bit depth
fn probs_approx_equal(a: f64, b: f64, bit_depth: u8) -> bool {
    let eps = epsilon(bit_depth);
    let eps_abs = 3.2e-5;
    let delta = (a - b).abs();
    delta < eps || delta < eps_abs
}

#[test]
fn test_load_example_8bits() {
    // Test loading example file with 8-bit precision
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.header().compression, Compression::Zlib);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    // Read first variant and check bit precision
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 8, "Should be 8-bit precision");
        
        // Extract probabilities and verify they're valid
        let all_probs = extract_layout2_probabilities(geno);
        for probs_opt in all_probs.iter().take(10) {
            if let Some(probs) = probs_opt {
                for &p in probs {
                    assert!(p >= 0.0 && p <= 1.0, "Probability {} out of range", p);
                }
            }
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_load_example_16bits() {
    // Test loading example file with 16-bit precision
    let path = test_data_path("example.16bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 16, "Should be 16-bit precision");
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_load_example_2bits() {
    // Test loading example file with 2-bit precision
    let path = test_data_path("example.2bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.2bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 2, "Should be 2-bit precision");
        
        // With 2-bit precision, we have values: 0.0, 0.333..., 0.666..., 1.0
        let all_probs = extract_layout2_probabilities(geno);
        for probs_opt in all_probs.iter().take(10) {
            if let Some(probs) = probs_opt {
                for &p in probs {
                    // Check that probabilities are one of the 4 possible values
                    let possible = [0.0, 1.0/3.0, 2.0/3.0, 1.0];
                    let matches = possible.iter().any(|&v| (p - v).abs() < 0.01);
                    assert!(matches, "2-bit probability {} should be close to 0, 1/3, 2/3, or 1", p);
                }
            }
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_zstd_compressed() {
    // Test loading file with Zstd compression
    let path = test_data_path("example.16bits.zstd.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.zstd.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.header().compression, Compression::Zstd);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    // Read first few variants to ensure decompression works
    for i in 0..10 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        assert!(!variant.identifier.rsid.is_empty());
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.bits_per_prob, 16);
            
            // Extract probabilities to ensure decompression worked correctly
            let all_probs = extract_layout2_probabilities(geno);
            assert_eq!(all_probs.len(), 500);
            
            // Check probabilities are valid
            for probs_opt in all_probs.iter().take(50) {
                if let Some(probs) = probs_opt {
                    for &p in probs {
                        assert!(p >= 0.0 && p <= 1.0, 
                            "Variant {}: probability {} out of range", i, p);
                    }
                }
            }
        } else {
            panic!("Expected Layout2 data");
        }
    }
}

#[test]
fn test_load_complex_16bits() {
    // Test loading complex file with variable ploidy at 16-bit precision
    let path = test_data_path("complex.16bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.16bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 10);
    
    // Read first variant
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 16);
        
        // Complex file has variable ploidy
        let ploidies: Vec<u8> = geno.sample_ploidy.iter().map(|sp| sp.ploidy).collect();
        assert!(ploidies.iter().any(|&p| p != 2), 
            "Complex file should have non-diploid samples");
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_load_complex_base() {
    // Test loading base complex file
    let path = test_data_path("complex.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 10);
    
    // Expected ploidies for first variant
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        // First variant should have ploidy [1, 2, 2, 2]
        assert_eq!(geno.sample_ploidy[0].ploidy, 1);
        assert_eq!(geno.sample_ploidy[1].ploidy, 2);
        assert_eq!(geno.sample_ploidy[2].ploidy, 2);
        assert_eq!(geno.sample_ploidy[3].ploidy, 2);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_bit_depth_consistency() {
    // Test that files with different bit depths are consistent
    let test_cases = vec![
        ("example.1bits.bgen", 1),
        ("example.2bits.bgen", 2),
        ("example.8bits.bgen", 8),
        ("example.14bits.bgen", 14),
        ("example.16bits.bgen", 16),
        ("example.32bits.bgen", 32),
    ];
    
    for (filename, expected_bits) in test_cases {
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
fn test_missing_file_error() {
    // Test that opening a non-existent file fails gracefully
    let path = PathBuf::from("/zzz/jjj/qqq.bgen");
    let result = BgenReader::from_path(&path);
    
    assert!(result.is_err(), "Should fail to open non-existent file");
}

#[test]
fn test_probability_precision() {
    // Test that probability precision matches bit depth
    let test_cases = vec![
        ("example.1bits.bgen", 1),
        ("example.8bits.bgen", 8),
        ("example.16bits.bgen", 16),
    ];
    
    for (filename, bit_depth) in test_cases {
        let path = test_data_path(filename);
        let mut reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant found");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            let all_probs = extract_layout2_probabilities(geno);
            
            // Calculate max possible values for this bit depth
            let max_value = (1u64 << bit_depth) - 1;
            let min_step = 1.0 / max_value as f64;
            
            // For 1-bit, probabilities should be exactly 0 or 1
            if bit_depth == 1 {
                for probs_opt in all_probs.iter().take(50) {
                    if let Some(probs) = probs_opt {
                        for &p in probs {
                            assert!(p == 0.0 || p == 1.0,
                                "1-bit probability should be 0.0 or 1.0, got {}", p);
                        }
                    }
                }
            } else {
                // For higher bit depths, check that values are quantized appropriately
                let mut found_intermediate = false;
                for probs_opt in all_probs.iter().take(100) {
                    if let Some(probs) = probs_opt {
                        for &p in probs {
                            if p > min_step && p < (1.0 - min_step) {
                                found_intermediate = true;
                            }
                        }
                    }
                }
                // We expect to find some intermediate values (not just 0 and 1)
                assert!(found_intermediate,
                    "File {} should have intermediate probability values", filename);
            }
        }
    }
}

#[test]
fn test_all_variants_readable_multiple_files() {
    // Test that all variants in multiple files are readable
    let test_files = vec![
        "example.8bits.bgen",
        "example.16bits.bgen",
        "complex.16bits.bgen",
        "complex.bgen",
    ];
    
    for filename in test_files {
        let path = test_data_path(filename);
        let mut reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        let expected_count = reader.num_variants() as usize;
        let mut count = 0;
        
        while let Some(variant) = reader.read_variant()
            .expect(&format!("Failed to read variant from {}", filename)) {
            count += 1;
            
            // Basic validation
            assert!(!variant.identifier.rsid.is_empty() || !variant.identifier.id.is_empty(),
                "File {}: variant should have RSID or ID", filename);
            assert!(variant.identifier.alleles.len() >= 2,
                "File {}: variant should have at least 2 alleles", filename);
        }
        
        assert_eq!(count, expected_count,
            "File {}: should have read all {} variants", filename, expected_count);
    }
}

#[test]
fn test_sample_identifiers() {
    // Test that sample identifiers are correctly read
    let path = test_data_path("example.16bits.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.16bits.bgen");
    
    assert!(reader.header().has_sample_identifiers);
    
    if let Some(samples) = reader.sample_identifiers() {
        assert_eq!(samples.identifiers.len(), 500);
        assert_eq!(samples.identifiers[0], "sample_001");
        assert_eq!(samples.identifiers[499], "sample_500");
    } else {
        panic!("Expected sample identifiers");
    }
}

#[test]
fn test_complex_multiallelic() {
    // Test that complex file with multi-allelic variants is handled correctly
    let path = test_data_path("complex.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.bgen");
    
    let allele_counts = vec![2, 2, 2, 3, 2, 4, 6, 7, 8, 2];
    
    for (i, expected_count) in allele_counts.iter().enumerate() {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        assert_eq!(variant.identifier.alleles.len(), *expected_count,
            "Variant {} should have {} alleles", i, expected_count);
    }
}

#[test]
fn test_zstd_vs_zlib_consistency() {
    // Test that Zstd and Zlib compressed files give same results
    let zstd_path = test_data_path("example.16bits.zstd.bgen");
    let zlib_path = test_data_path("example.16bits.bgen");
    
    let mut zstd_reader = BgenReader::from_path(&zstd_path)
        .expect("Failed to open zstd file");
    let mut zlib_reader = BgenReader::from_path(&zlib_path)
        .expect("Failed to open zlib file");
    
    // Compare first 5 variants
    for i in 0..5 {
        let zstd_var = zstd_reader.read_variant()
            .expect(&format!("Failed to read zstd variant {}", i))
            .expect(&format!("No zstd variant at index {}", i));
        
        let zlib_var = zlib_reader.read_variant()
            .expect(&format!("Failed to read zlib variant {}", i))
            .expect(&format!("No zlib variant at index {}", i));
        
        // Check that variant identifiers match
        assert_eq!(zstd_var.identifier.rsid, zlib_var.identifier.rsid,
            "Variant {}: RSID mismatch", i);
        assert_eq!(zstd_var.identifier.position, zlib_var.identifier.position,
            "Variant {}: position mismatch", i);
        assert_eq!(zstd_var.identifier.alleles, zlib_var.identifier.alleles,
            "Variant {}: alleles mismatch", i);
        
        // Extract and compare probabilities
        if let (GenotypeData::Layout2(zstd_geno), GenotypeData::Layout2(zlib_geno)) = 
            (&zstd_var.genotype_data, &zlib_var.genotype_data) {
            
            let zstd_probs = extract_layout2_probabilities(zstd_geno);
            let zlib_probs = extract_layout2_probabilities(zlib_geno);
            
            assert_eq!(zstd_probs.len(), zlib_probs.len());
            
            // Compare probabilities for first 50 samples
            for sample_idx in 0..50 {
                match (&zstd_probs[sample_idx], &zlib_probs[sample_idx]) {
                    (Some(zstd_p), Some(zlib_p)) => {
                        assert_eq!(zstd_p.len(), zlib_p.len());
                        for (j, (&zp, &zp2)) in zstd_p.iter().zip(zlib_p.iter()).enumerate() {
                            assert!(probs_approx_equal(zp, zp2, 16),
                                "Variant {}, Sample {}, Prob {}: Zstd={}, Zlib={} differ",
                                i, sample_idx, j, zp, zp2);
                        }
                    }
                    (None, None) => {
                        // Both missing - OK
                    }
                    _ => {
                        panic!("Variant {}, Sample {}: missingness mismatch", i, sample_idx);
                    }
                }
            }
        }
    }
}

#[test]
fn test_complex_variable_ploidy_all_variants() {
    // Test all variants in complex file have correct ploidy
    let path = test_data_path("complex.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.bgen");
    
    let expected_ploidies = vec![
        vec![1, 2, 2, 2],  // V1
        vec![1, 1, 1, 1],  // V2
        vec![1, 2, 2, 2],  // V3
        vec![1, 2, 2, 2],  // V4
        vec![1, 3, 3, 2],  // V5
        vec![1, 1, 1, 1],  // V6
        vec![1, 1, 1, 1],  // V7
        vec![1, 1, 1, 1],  // V8
        vec![1, 1, 1, 2],  // V9
        vec![4, 4, 4, 4],  // V10
    ];
    
    for (variant_idx, expected) in expected_ploidies.iter().enumerate() {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", variant_idx))
            .expect(&format!("No variant at index {}", variant_idx));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            for (sample_idx, &expected_ploidy) in expected.iter().enumerate() {
                assert_eq!(geno.sample_ploidy[sample_idx].ploidy, expected_ploidy,
                    "Variant {}, Sample {}: ploidy mismatch",
                    variant_idx, sample_idx);
            }
        } else {
            panic!("Expected Layout2 data");
        }
    }
}

