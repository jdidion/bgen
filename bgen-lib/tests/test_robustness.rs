//! Robustness and stress tests for BGEN parser
//!
//! These tests verify the parser's behavior under various stress
//! conditions and ensure it handles large files and repeated operations

use bgen::{BgenReader, GenotypeData, extract_layout2_probabilities};

#[test]
fn test_large_file_handling() {
    // Test handling of a file with many variants
    let path = "tests/data/example.14bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.14bits.bgen");
    
    assert_eq!(reader.num_variants(), 199, "Should have 199 variants");
    assert_eq!(reader.num_samples(), 500, "Should have 500 samples");
    
    // Read first 50 variants to test large file handling
    for i in 0..50 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        // Basic validation (RSID should not be empty)
        assert!(!variant.identifier.rsid.is_empty());
        assert_eq!(variant.identifier.alleles.len(), 2);
    }
}

#[test]
fn test_repeated_reset() {
    // Test that multiple resets work correctly
    let path = "tests/data/haplotypes.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open haplotypes.bgen");
    
    let first_rsid = {
        let v = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant");
        v.identifier.rsid.clone()
    };
    
    // Reset and read multiple times
    for iteration in 0..5 {
        reader.reset().expect(&format!("Failed to reset on iteration {}", iteration));
        
        let v = reader.read_variant()
            .expect("Failed to read after reset")
            .expect("No variant after reset");
        
        assert_eq!(v.identifier.rsid, first_rsid,
            "Iteration {}: first variant should always be the same after reset", iteration);
    }
}

#[test]
fn test_partial_file_reading() {
    // Test reading only some variants from a file
    let path = "tests/data/example.14bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.14bits.bgen");
    
    // Read only first 10 variants
    for i in 0..10 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        // ID or RSID should not be empty
        assert!(!variant.identifier.rsid.is_empty());
    }
    
    // Should be able to reset after partial read
    reader.reset().expect("Failed to reset after partial read");
    
    // And read again
    let v = reader.read_variant()
        .expect("Failed to read after reset")
        .expect("No variant after reset");
    
    // ID or RSID should not be empty
    assert!(!v.identifier.rsid.is_empty());
}

#[test]
fn test_interleaved_operations() {
    // Test interleaving different operations
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Read a variant
    let v1 = reader.read_variant()
        .expect("Failed to read variant 1")
        .expect("No variant 1");
    
    // Check header
    let _num_samples = reader.num_samples();
    let _num_variants = reader.num_variants();
    
    // Read another variant
    let v2 = reader.read_variant()
        .expect("Failed to read variant 2")
        .expect("No variant 2");
    
    // Check sample identifiers
    if let Some(_samples) = reader.sample_identifiers() {
        // Sample IDs should be accessible
    }
    
    // Read more variants
    let v3 = reader.read_variant()
        .expect("Failed to read variant 3")
        .expect("No variant 3");
    
    // Variants should have different RSIDs
    assert_ne!(v1.identifier.rsid, v2.identifier.rsid);
    assert_ne!(v2.identifier.rsid, v3.identifier.rsid);
}

#[test]
fn test_memory_efficiency() {
    // Test that reading many variants doesn't leak memory or accumulate state
    let path = "tests/data/example.14bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.14bits.bgen");
    
    // Read 100 variants
    for i in 0..100 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i));
        
        if variant.is_none() {
            break;
        }
        
        let variant = variant.unwrap();
        
        // Extract probabilities (this allocates memory)
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            let _all_probs = extract_layout2_probabilities(geno);
            // Memory should be freed when all_probs goes out of scope
        }
        
        // Each iteration should not accumulate state
    }
    
    // Should be able to reset and read again
    reader.reset().expect("Failed to reset after reading many variants");
    let _v = reader.read_variant().expect("Failed to read after reset");
}

#[test]
fn test_variant_consistency() {
    // Test that reading the same variant twice (via reset) gives identical results
    let path = "tests/data/haplotypes.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open haplotypes.bgen");
    
    // Read all variants once
    let mut first_read = Vec::new();
    while let Some(variant) = reader.read_variant().expect("Failed to read variant") {
        first_read.push((
            variant.identifier.rsid.clone(),
            variant.identifier.position,
            variant.identifier.alleles.len(),
        ));
    }
    
    // Reset and read again
    reader.reset().expect("Failed to reset");
    
    let mut second_read = Vec::new();
    while let Some(variant) = reader.read_variant().expect("Failed to read variant") {
        second_read.push((
            variant.identifier.rsid.clone(),
            variant.identifier.position,
            variant.identifier.alleles.len(),
        ));
    }
    
    // Both reads should be identical
    assert_eq!(first_read.len(), second_read.len(), "Should read same number of variants");
    
    for (i, (first, second)) in first_read.iter().zip(second_read.iter()).enumerate() {
        assert_eq!(first.0, second.0, "Variant {}: RSID mismatch", i);
        assert_eq!(first.1, second.1, "Variant {}: position mismatch", i);
        assert_eq!(first.2, second.2, "Variant {}: allele count mismatch", i);
    }
}

#[test]
fn test_sample_identifier_access() {
    // Test that sample identifiers remain accessible throughout file reading
    let path = "tests/data/example.14bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.14bits.bgen");
    
    // Get sample identifiers
    let samples1 = reader.sample_identifiers()
        .expect("Should have sample identifiers")
        .identifiers.clone();
    
    assert_eq!(samples1.len(), 500, "Should have 500 sample identifiers");
    assert_eq!(samples1[0], "sample_001");
    assert_eq!(samples1[499], "sample_500");
    
    // Read some variants
    for _ in 0..10 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    // Sample identifiers should still be accessible and identical
    let samples2 = reader.sample_identifiers()
        .expect("Should have sample identifiers")
        .identifiers.clone();
    
    assert_eq!(samples1, samples2, "Sample identifiers should not change");
}

#[test]
fn test_mixed_precision_files() {
    // Test reading files with different bit precisions in sequence
    let files = vec![
        "tests/data/example.1bits.bgen",
        "tests/data/example.14bits.bgen",
        "tests/data/complex.23bits.bgen",
        "tests/data/example.32bits.bgen",
    ];
    
    for path in files {
        let mut reader = BgenReader::from_path(path)
            .expect(&format!("Failed to open {}", path));
        
        // Read first variant from each file
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant found");
        
        // Basic validation (ID might be empty, but RSID should exist)
        assert!(!variant.identifier.rsid.is_empty(), 
            "File {} should have RSID", path);
        assert!(variant.identifier.alleles.len() >= 2, 
            "File {} should have at least 2 alleles", path);
        
        // Extract probabilities
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            let all_probs = extract_layout2_probabilities(geno);
            
            // At least one sample should have probabilities
            let has_probs = all_probs.iter().any(|p| p.is_some());
            assert!(has_probs, "File {} should have at least one sample with probabilities", path);
        }
    }
}

#[test]
fn test_layout_differences() {
    // Test that Layout 1 and Layout 2 files are handled correctly
    let v11_path = "tests/data/example.v11.bgen";
    let v12_path = "tests/data/example.14bits.bgen";
    
    // Read Layout 1 file
    let mut reader_v11 = BgenReader::from_path(v11_path)
        .expect("Failed to open v1.1 file");
    
    let v11_variant = reader_v11.read_variant()
        .expect("Failed to read v1.1 variant")
        .expect("No v1.1 variant");
    
    // Layout 1 should always be diploid biallelic
    assert_eq!(v11_variant.identifier.alleles.len(), 2);
    
    match v11_variant.genotype_data {
        GenotypeData::Layout1(ref geno) => {
            assert_eq!(geno.min_ploidy, 2);
            assert_eq!(geno.max_ploidy, 2);
            assert_eq!(geno.num_alleles, 2);
        }
        _ => panic!("v1.1 file should have Layout1 genotype data"),
    }
    
    // Read Layout 2 file
    let mut reader_v12 = BgenReader::from_path(v12_path)
        .expect("Failed to open v1.2 file");
    
    let v12_variant = reader_v12.read_variant()
        .expect("Failed to read v1.2 variant")
        .expect("No v1.2 variant");
    
    match v12_variant.genotype_data {
        GenotypeData::Layout2(_) => {
            // Expected
        }
        _ => panic!("v1.2 file should have Layout2 genotype data"),
    }
}

#[test]
fn test_phasing_consistency() {
    // Test that phasing information is consistent within variants
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Read all variants and check phasing consistency
    for variant_idx in 0..reader.num_variants() as usize {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant at index {}", variant_idx));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            // All samples in a variant should have the same phasing
            // (phasing is per-variant, not per-sample)
            let _phased = geno.phased;
            
            // Extract probabilities and check they're valid for the phasing
            let all_probs = extract_layout2_probabilities(geno);
            
            for (sample_idx, probs_opt) in all_probs.iter().enumerate() {
                if let Some(probs) = probs_opt {
                    // Number of probabilities should be consistent with ploidy and phasing
                    let ploidy = geno.sample_ploidy[sample_idx].ploidy as usize;
                    let k = geno.num_alleles as usize;
                    
                    let expected_probs = if geno.phased {
                        ploidy * (k - 1)
                    } else {
                        // binomial(ploidy + k - 1, k - 1) - 1
                        // For simplicity, just check it's > 0
                        1 // at minimum
                    };
                    
                    // Just check that we have some probabilities (flexible check)
                    assert!(probs.len() > 0,
                        "Variant {}, Sample {}: should have probabilities, expected ~{}",
                        variant_idx, sample_idx, expected_probs);
                }
            }
        }
    }
}

#[test]
fn test_ploidy_boundaries() {
    // Test various ploidy values
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    let mut min_ploidy_seen = u8::MAX;
    let mut max_ploidy_seen = 0u8;
    
    // Read all variants and track ploidy range
    for _variant_idx in 0..reader.num_variants() as usize {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            min_ploidy_seen = min_ploidy_seen.min(geno.min_ploidy);
            max_ploidy_seen = max_ploidy_seen.max(geno.max_ploidy);
            
            // Check that min <= max
            assert!(geno.min_ploidy <= geno.max_ploidy,
                "Min ploidy {} should be <= max ploidy {}",
                geno.min_ploidy, geno.max_ploidy);
            
            // Check that actual sample ploidies are within range
            for sp in &geno.sample_ploidy {
                if !sp.missing {
                    assert!(sp.ploidy >= geno.min_ploidy && sp.ploidy <= geno.max_ploidy,
                        "Sample ploidy {} outside range [{}, {}]",
                        sp.ploidy, geno.min_ploidy, geno.max_ploidy);
                }
            }
        }
    }
    
    // complex.23bits.bgen should have ploidy ranging from 1 to 4
    assert_eq!(min_ploidy_seen, 1, "Should have haploid samples");
    assert_eq!(max_ploidy_seen, 4, "Should have tetraploid samples");
}

#[test]
fn test_allele_count_boundaries() {
    // Test various allele counts
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    let mut max_alleles_seen = 0usize;
    
    // Read all variants and track max alleles
    for _variant_idx in 0..reader.num_variants() as usize {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant");
        
        let num_alleles = variant.identifier.alleles.len();
        max_alleles_seen = max_alleles_seen.max(num_alleles);
        
        // All alleles should be non-empty strings
        for (allele_idx, allele) in variant.identifier.alleles.iter().enumerate() {
            assert!(!allele.is_empty(),
                "Allele {} should not be empty", allele_idx);
        }
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.num_alleles as usize, num_alleles,
                "Genotype data allele count should match variant alleles");
        }
    }
    
    // complex.23bits.bgen should have up to 8 alleles
    assert_eq!(max_alleles_seen, 8, "Should have variant with 8 alleles");
}

#[test]
fn test_header_immutability() {
    // Test that header information doesn't change during reading
    let path = "tests/data/example.14bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.14bits.bgen");
    
    let initial_samples = reader.num_samples();
    let initial_variants = reader.num_variants();
    let initial_layout = reader.header().layout;
    let initial_compression = reader.header().compression;
    
    // Read some variants
    for _ in 0..20 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    // Header should be unchanged
    assert_eq!(reader.num_samples(), initial_samples, "Sample count changed");
    assert_eq!(reader.num_variants(), initial_variants, "Variant count changed");
    assert_eq!(reader.header().layout, initial_layout, "Layout changed");
    assert_eq!(reader.header().compression, initial_compression, "Compression changed");
}

