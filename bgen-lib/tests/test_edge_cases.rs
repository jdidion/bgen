//! Edge case and error handling tests for BGEN parser
//! 
//! These tests cover various edge cases, boundary conditions,
//! and error scenarios that a robust parser should handle

use bgen::{BgenReader, GenotypeData, extract_layout2_probabilities};
use std::io::Cursor;

#[test]
fn test_missing_data_handling() {
    // Test handling of missing genotype data
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Read all variants and check for missing data handling
    for variant_idx in 0..reader.num_variants() as usize {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant at index {}", variant_idx));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            let all_probs = extract_layout2_probabilities(geno);
            
            // Check that missing samples return None
            for (sample_idx, prob_opt) in all_probs.iter().enumerate() {
                let is_missing = geno.sample_ploidy[sample_idx].missing;
                if is_missing {
                    assert!(prob_opt.is_none(), 
                        "Variant {}, Sample {}: missing sample should have None probabilities", 
                        variant_idx, sample_idx);
                } else {
                    assert!(prob_opt.is_some(), 
                        "Variant {}, Sample {}: non-missing sample should have probabilities", 
                        variant_idx, sample_idx);
                }
            }
        }
    }
}

#[test]
fn test_empty_chromosome_id() {
    // Test handling of empty chromosome IDs
    let path = "tests/data/zero_len_chrom_id.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open zero_len_chrom_id.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    // Chromosome ID should be empty string
    assert_eq!(variant.identifier.chromosome, "");
    // But other fields should still be valid
    assert!(!variant.identifier.rsid.is_empty());
    assert!(!variant.identifier.alleles.is_empty());
}

#[test]
fn test_monoallelic_variant() {
    // Test handling of variants with only one allele (edge case)
    // In BGEN, minimum is 2 alleles, but test boundary
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // All variants should have at least 2 alleles
    for variant_idx in 0..reader.num_variants() as usize {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant at index {}", variant_idx));
        
        assert!(variant.identifier.alleles.len() >= 2,
            "Variant {} has only {} allele(s), expected at least 2",
            variant_idx, variant.identifier.alleles.len());
    }
}

#[test]
fn test_high_ploidy() {
    // Test handling of high ploidy values
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Skip to M10 which has tetraploid samples (ploidy = 4)
    for _ in 0..9 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        // M10 should have samples with ploidy 4
        assert_eq!(geno.max_ploidy, 4);
        for sample_ploidy in &geno.sample_ploidy {
            assert_eq!(sample_ploidy.ploidy, 4, "M10 samples should all be tetraploid");
        }
        
        // Extract probabilities for high ploidy samples
        let all_probs = extract_layout2_probabilities(geno);
        for probs_opt in all_probs {
            assert!(probs_opt.is_some(), "High ploidy samples should have valid probabilities");
            let probs = probs_opt.unwrap();
            // For unphased tetraploid biallelic: binomial(4+2-1, 2-1) - 1 = binomial(5,1) - 1 = 5 - 1 = 4
            // But if phased: 4 * (2-1) = 4
            assert!(probs.len() > 0, "Should have probabilities for tetraploid samples");
        }
    }
}

#[test]
fn test_multiallelic_high_count() {
    // Test handling of variants with many alleles
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Skip to variant with 8 alleles (M9)
    for _ in 0..8 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.rsid, "M9");
    assert_eq!(variant.identifier.alleles.len(), 8, 
        "M9 should have 8 alleles");
    
    // Check that all alleles are distinct
    let mut alleles = variant.identifier.alleles.clone();
    alleles.sort();
    alleles.dedup();
    assert_eq!(alleles.len(), 8, "All 8 alleles should be distinct");
    
    // Test probability extraction for high allele count
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        let all_probs = extract_layout2_probabilities(geno);
        assert_eq!(all_probs.len(), 4, "Should have probabilities for all 4 samples");
        
        for probs_opt in all_probs {
            if let Some(probs) = probs_opt {
                // With 8 alleles, should have many probabilities
                assert!(probs.len() > 0, "Should have probabilities for multiallelic variant");
                // All probabilities should be valid
                for &p in &probs {
                    assert!(p >= 0.0 && p <= 1.0, "Probability {} out of valid range", p);
                }
            }
        }
    }
}

#[test]
fn test_low_precision_probabilities() {
    // Test handling of 1-bit precision probabilities
    let path = "tests/data/example.1bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.1bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 1, "Should be 1-bit precision");
        
        // Extract probabilities
        let all_probs = extract_layout2_probabilities(geno);
        for probs_opt in all_probs.iter().take(10) {
            if let Some(probs) = probs_opt {
                // With 1-bit precision, probabilities should be either 0.0 or 1.0
                for &p in probs {
                    assert!(p == 0.0 || p == 1.0, 
                        "1-bit probability should be 0.0 or 1.0, got {}", p);
                }
            }
        }
    }
}

#[test]
fn test_high_precision_probabilities() {
    // Test handling of 32-bit precision probabilities
    let path = "tests/data/example.32bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.32bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 32, "Should be 32-bit precision");
        
        // Extract probabilities
        let all_probs = extract_layout2_probabilities(geno);
        let mut has_non_integer = false;
        
        for probs_opt in all_probs.iter().take(50) {
            if let Some(probs) = probs_opt {
                for &p in probs {
                    assert!(p >= 0.0 && p <= 1.0, "Probability {} out of range", p);
                    // With 32-bit precision, we should have fine-grained values
                    let fract = p.fract();
                    if fract != 0.0 && fract != 1.0 {
                        has_non_integer = true;
                    }
                }
            }
        }
        
        // With 32-bit precision, we expect non-integer probabilities
        assert!(has_non_integer, 
            "32-bit precision should produce fine-grained probability values");
    }
}

#[test]
fn test_sequential_variant_reading() {
    // Test that reading variants sequentially works correctly
    let path = "tests/data/example.14bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open example.14bits.bgen");
    
    let _total_variants = reader.num_variants() as usize;
    let mut count = 0;
    
    while let Some(variant) = reader.read_variant().expect("Failed to read variant") {
        count += 1;
        
        // Basic validation for each variant
        assert!(!variant.identifier.rsid.is_empty(), "Variant RSID should not be empty");
        assert!(!variant.identifier.alleles.is_empty(), "Should have alleles");
        
        // Don't read all 199 variants, just first 20
        if count >= 20 {
            break;
        }
    }
    
    assert!(count > 0, "Should have read at least one variant");
}

#[test]
fn test_reset_and_reread() {
    // Test that reset works and we can re-read variants
    let path = "tests/data/haplotypes.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open haplotypes.bgen");
    
    // Read first two variants
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant 1");
    let v2 = reader.read_variant().expect("Failed to read variant").expect("No variant 2");
    
    let v1_rsid = v1.identifier.rsid.clone();
    let v2_rsid = v2.identifier.rsid.clone();
    
    // Reset
    reader.reset().expect("Failed to reset");
    
    // Read again and verify they're the same
    let v1_again = reader.read_variant().expect("Failed to read variant").expect("No variant 1 after reset");
    let v2_again = reader.read_variant().expect("Failed to read variant").expect("No variant 2 after reset");
    
    assert_eq!(v1_again.identifier.rsid, v1_rsid, "First variant should be the same after reset");
    assert_eq!(v2_again.identifier.rsid, v2_rsid, "Second variant should be the same after reset");
}

#[test]
fn test_sample_count_consistency() {
    // Test that sample counts are consistent throughout the file
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    let expected_samples = reader.num_samples();
    
    // Check all variants have the expected number of samples
    for variant_idx in 0..reader.num_variants() as usize {
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant at index {}", variant_idx));
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.num_samples, expected_samples,
                "Variant {} has {} samples, expected {}",
                variant_idx, geno.num_samples, expected_samples);
            
            assert_eq!(geno.sample_ploidy.len(), expected_samples as usize,
                "Variant {} sample_ploidy length mismatch",
                variant_idx);
        }
    }
}

#[test]
fn test_invalid_file_magic() {
    // Test that a file with invalid magic number is rejected
    let mut data = Vec::new();
    
    // Offset
    data.extend_from_slice(&20u32.to_le_bytes());
    
    // Header
    data.extend_from_slice(&20u32.to_le_bytes()); // header length
    data.extend_from_slice(&0u32.to_le_bytes());  // num variants
    data.extend_from_slice(&0u32.to_le_bytes());  // num samples
    data.extend_from_slice(b"XXXX");              // invalid magic
    data.extend_from_slice(&(2u32 << 2).to_le_bytes()); // flags
    
    let cursor = Cursor::new(data);
    let result = BgenReader::new(cursor);
    
    // Should fail due to invalid magic number
    assert!(result.is_err(), "Should reject file with invalid magic number");
}

#[test]
fn test_allele_strings() {
    // Test that allele strings are properly decoded
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Skip to M6 which has alleles A, G, GT, GTT
    for _ in 0..5 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");
    assert_eq!(variant.identifier.alleles[2], "GT");
    assert_eq!(variant.identifier.alleles[3], "GTT");
    
    // All alleles should be valid UTF-8
    for allele in &variant.identifier.alleles {
        assert!(allele.is_ascii(), "Allele '{}' should be ASCII", allele);
    }
}

#[test]
fn test_probability_sum_unphased() {
    // For unphased genotypes, probabilities should sum to approximately 1.0
    let path = "tests/data/complex.23bits.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open complex.23bits.bgen");
    
    // Read first variant which should be unphased
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        if !geno.phased && geno.num_alleles == 2 {
            let all_probs = extract_layout2_probabilities(geno);
            
            for (sample_idx, probs_opt) in all_probs.iter().enumerate() {
                if let Some(probs) = probs_opt {
                    // For unphased diploid biallelic: 2 probs stored (AA, AB), BB is inferred
                    // So probs[0] + probs[1] + (1 - probs[0] - probs[1]) = 1.0
                    let sum: f64 = probs.iter().sum();
                    let inferred_prob = 1.0 - sum;
                    
                    // Check that inferred probability is non-negative
                    assert!(inferred_prob >= -1e-6, 
                        "Sample {}: inferred probability {} is negative (sum = {})",
                        sample_idx, inferred_prob, sum);
                    
                    // Check that sum is not greater than 1.0
                    assert!(sum <= 1.0 + 1e-6,
                        "Sample {}: probability sum {} exceeds 1.0",
                        sample_idx, sum);
                }
            }
        }
    }
}

#[test]
fn test_different_bit_precisions() {
    // Test that different bit precisions work correctly
    let test_files = vec![
        ("tests/data/example.1bits.bgen", 1),
        ("tests/data/example.14bits.bgen", 14),
        ("tests/data/example.32bits.bgen", 32),
        ("tests/data/complex.23bits.bgen", 23),
    ];
    
    for (path, expected_bits) in test_files {
        let mut reader = BgenReader::from_path(path)
            .expect(&format!("Failed to open {}", path));
        
        let variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect("No variant found");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.bits_per_prob, expected_bits,
                "File {} should have {} bits per probability",
                path, expected_bits);
            
            // Extract and validate probabilities
            let all_probs = extract_layout2_probabilities(geno);
            for probs_opt in all_probs.iter().take(5) {
                if let Some(probs) = probs_opt {
                    for &p in probs {
                        assert!(p >= 0.0 && p <= 1.0,
                            "File {}: probability {} out of range",
                            path, p);
                    }
                }
            }
        }
    }
}

#[test]
fn test_file_position_after_reading() {
    // Test that file position is correct after reading variants
    let path = "tests/data/haplotypes.bgen";
    let mut reader = BgenReader::from_path(path)
        .expect("Failed to open haplotypes.bgen");
    
    let total_variants = reader.num_variants() as usize;
    
    // Read all variants
    for i in 0..total_variants {
        assert_eq!(reader.current_variant_index(), i,
            "Current variant index should be {}", i);
        
        let _variant = reader.read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant at index {}", i));
        
        assert_eq!(reader.current_variant_index(), i + 1,
            "After reading variant {}, index should be {}", i, i + 1);
    }
    
    // Try to read beyond end
    let beyond = reader.read_variant().expect("Should not error at end");
    assert!(beyond.is_none(), "Should return None after reading all variants");
}

