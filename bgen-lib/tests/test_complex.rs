//! Tests for complex BGEN scenarios
//!
//! These tests cover:
//! - Variable ploidy across samples
//! - Multi-allelic variants
//! - Mixed phased/unphased data
//! - Missing data
//!
//! Ported from limix/bgen complex.c test

use bgen::{BgenReader, GenotypeData, Layout};

const COMPLEX_PATH: &str = "tests/data/complex.23bits.bgen";

#[test]
fn test_complex_file_metadata() {
    let reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    // Check file metadata
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 10);
    
    // Check header
    let header = reader.header();
    assert_eq!(header.layout, Layout::V2);
    assert!(header.has_sample_identifiers);
    
    // Check sample identifiers
    let sample_ids = reader.sample_identifiers()
        .expect("Sample identifiers should be present");
    assert_eq!(sample_ids.identifiers.len(), 4);
    assert_eq!(sample_ids.identifiers[0], "sample_0");
    assert_eq!(sample_ids.identifiers[3], "sample_3");
}

#[test]
fn test_complex_variant_metadata() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    // Read first variant
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.rsid, "V1");
    
    // Reset and read last variant
    reader.reset().expect("Failed to reset");
    for _ in 0..9 {
        reader.read_variant().expect("Failed to read variant");
    }
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No last variant found");
    assert_eq!(variant.identifier.rsid, "M10");
}

#[test]
fn test_complex_allele_counts() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    let expected_positions = vec![1, 2, 3, 4, 5, 7, 7, 8, 9, 10];
    let expected_nalleles = vec![2, 2, 2, 3, 2, 4, 6, 7, 8, 2];
    
    for (i, (exp_pos, exp_nalleles)) in expected_positions.iter()
        .zip(expected_nalleles.iter())
        .enumerate() 
    {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", i));
        
        assert_eq!(variant.identifier.position, *exp_pos,
            "Variant {}: wrong position", i);
        assert_eq!(variant.identifier.alleles.len(), *exp_nalleles,
            "Variant {}: wrong number of alleles", i);
    }
}

#[test]
fn test_complex_phased_status() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    let expected_phased = vec![false, true, true, false, true, true, true, true, false, false];
    
    for (i, exp_phased) in expected_phased.iter().enumerate() {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", i));
        
        match &variant.genotype_data {
            GenotypeData::Layout2(geno) => {
                assert_eq!(geno.phased, *exp_phased,
                    "Variant {}: wrong phased status", i);
            }
            _ => panic!("Expected Layout2 genotype data"),
        }
    }
}

#[test]
fn test_complex_variable_ploidy() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    // Expected ploidy for each sample in each variant
    let expected_ploidys = vec![
        vec![1, 2, 2, 2],  // Variant 0
        vec![1, 1, 1, 1],  // Variant 1
        vec![1, 2, 2, 2],  // Variant 2
        vec![1, 2, 2, 2],  // Variant 3
        vec![1, 3, 3, 2],  // Variant 4
        vec![1, 1, 1, 1],  // Variant 5
        vec![1, 1, 1, 1],  // Variant 6
        vec![1, 1, 1, 1],  // Variant 7
        vec![1, 1, 1, 2],  // Variant 8
        vec![4, 4, 4, 4],  // Variant 9
    ];
    
    for (variant_idx, expected_ploidy) in expected_ploidys.iter().enumerate() {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", variant_idx));
        
        match &variant.genotype_data {
            GenotypeData::Layout2(geno) => {
                for (sample_idx, (sample_ploidy, expected)) in 
                    geno.sample_ploidy.iter().zip(expected_ploidy.iter()).enumerate() 
                {
                    assert_eq!(sample_ploidy.ploidy, *expected,
                        "Variant {}, Sample {}: wrong ploidy", variant_idx, sample_idx);
                    assert!(!sample_ploidy.missing,
                        "Variant {}, Sample {}: should not be missing", variant_idx, sample_idx);
                }
            }
            _ => panic!("Expected Layout2 genotype data"),
        }
    }
}

#[test]
fn test_complex_multiallelic_alleles() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    // Skip to variant 5 (index 5) which has 4 alleles: A, G, GT, GTT
    for _ in 0..5 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.alleles.len(), 4);
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");
    assert_eq!(variant.identifier.alleles[2], "GT");
    assert_eq!(variant.identifier.alleles[3], "GTT");
}

#[test]
fn test_complex_probability_extraction() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    // Just test that we can extract probabilities for all variants
    for variant_idx in 0..10 {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", variant_idx));
        
        match &variant.genotype_data {
            GenotypeData::Layout2(geno) => {
                let all_probs = bgen::extract_layout2_probabilities(geno);
                assert_eq!(all_probs.len(), 4, 
                    "Variant {}: wrong number of samples", variant_idx);
                
                // Check that we have probabilities for all non-missing samples
                for (sample_idx, probs_opt) in all_probs.iter().enumerate() {
                    let probs = probs_opt.as_ref()
                        .expect(&format!("Variant {}, Sample {}: should not be missing", 
                            variant_idx, sample_idx));
                    
                    // Check that probabilities are valid (between 0 and 1)
                    for &p in probs {
                        assert!(p >= 0.0 && p <= 1.0,
                            "Variant {}, Sample {}: invalid probability {}", 
                            variant_idx, sample_idx, p);
                    }
                }
            }
            _ => panic!("Expected Layout2 genotype data"),
        }
    }
}

#[test]
fn test_complex_bits_per_prob() {
    let mut reader = BgenReader::from_path(COMPLEX_PATH)
        .expect("Failed to open complex.23bits.bgen");
    
    // The file is named "23bits" so all variants should use 23 bits per probability
    for variant_idx in 0..10 {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", variant_idx));
        
        match &variant.genotype_data {
            GenotypeData::Layout2(geno) => {
                assert_eq!(geno.bits_per_prob, 23,
                    "Variant {}: wrong bits per probability", variant_idx);
            }
            _ => panic!("Expected Layout2 genotype data"),
        }
    }
}

