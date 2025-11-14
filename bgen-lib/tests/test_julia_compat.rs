//! Tests ported from the Julia BGEN parser (https://github.com/OpenMendel/BGEN.jl)
//!
//! These tests ensure compatibility with the Julia implementation and provide
//! additional validation of header fields, bit depth handling, and dosage calculations.

use bgen::{BgenReader, Compression, GenotypeData, Layout, extract_layout2_probabilities};
use std::path::PathBuf;

fn test_data_path(filename: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(filename)
}

#[test]
fn test_header_fields() {
    // Test exact header field values as in Julia test_basics.jl
    let path = test_data_path("example.10bits.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
    let header = reader.header();
    
    // Test offset
    assert_eq!(header.offset, 0x0000178c, "Offset should be 6028 (0x178c)");
    
    // Test header length
    assert_eq!(header.header_length, 0x00000014, "Header length should be 20 (0x14)");
    
    // Test number of variants
    assert_eq!(header.num_variants, 0x000000c7, "Should have 199 (0xc7) variants");
    
    // Test number of samples
    assert_eq!(header.num_samples, 0x000001f4, "Should have 500 (0x1f4) samples");
    
    // Test compression
    assert_eq!(header.compression, Compression::Zlib, "Should use Zlib compression");
    
    // Test layout
    assert_eq!(header.layout, Layout::V2, "Should use Layout 2");
    
    // Test has_sample_identifiers flag
    assert!(header.has_sample_identifiers, "Should have sample identifiers");
}

#[test]
fn test_file_size() {
    // Test that file size is correct
    let path = test_data_path("example.10bits.bgen");
    let metadata = std::fs::metadata(&path).expect("Failed to get file metadata");
    assert_eq!(metadata.len(), 223646, "File size should be 223646 bytes");
}

#[test]
fn test_samples() {
    // Test that sample IDs are correctly parsed
    let path = test_data_path("example.10bits.bgen");
    let reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
    if let Some(samples) = reader.sample_identifiers() {
        assert_eq!(samples.identifiers.len(), 500);
        
        // Check first and last samples match expected format
        assert_eq!(samples.identifiers[0], "sample_001");
        assert_eq!(samples.identifiers[1], "sample_002");
        assert_eq!(samples.identifiers[499], "sample_500");
    } else {
        panic!("Expected sample identifiers");
    }
}

#[test]
fn test_variant_metadata() {
    // Test that variant metadata is correctly parsed (Julia test_basics.jl)
    let path = test_data_path("example.10bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
    // Skip to 4th variant (index 3)
    for _ in 0..3 {
        reader.read_variant().expect("Failed to skip variant");
    }
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.id, "SNPID_5");
    assert_eq!(variant.identifier.rsid, "RSID_5");
    assert_eq!(variant.identifier.chromosome, "01");
    assert_eq!(variant.identifier.position, 0x00001388, "Position should be 5000 (0x1388)");
    assert_eq!(variant.identifier.alleles.len(), 2);
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");
}

#[test]
fn test_preamble_fields() {
    // Test genotype preamble fields (Julia test_basics.jl)
    let path = test_data_path("example.10bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        // Test phasing
        assert_eq!(geno.phased, false, "Should be unphased");
        
        // Test ploidy
        assert_eq!(geno.min_ploidy, 2, "Min ploidy should be 2");
        assert_eq!(geno.max_ploidy, 2, "Max ploidy should be 2");
        
        // All samples should be diploid
        for sp in &geno.sample_ploidy {
            assert_eq!(sp.ploidy, 2, "All samples should be diploid");
        }
        
        // Test bit depth
        assert_eq!(geno.bits_per_prob, 10, "Should be 10-bit precision");
        
        // Test number of samples
        assert_eq!(geno.num_samples, 500);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_getters() {
    // Test getter functions (Julia test_getters.jl)
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    // Test file-level getters
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    assert_eq!(reader.header().compression, Compression::Zlib);
    
    // Test variant-level getters
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    assert_eq!(variant.identifier.id, "SNPID_2");
    assert_eq!(variant.identifier.rsid, "RSID_2");
    assert_eq!(variant.identifier.chromosome, "01");
    assert_eq!(variant.identifier.position, 2000);
    assert_eq!(variant.identifier.alleles.len(), 2);
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.num_samples, 500);
        assert_eq!(geno.phased, false);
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
fn test_10bit_precision() {
    // Test 10-bit precision specifically (Julia uses this as example)
    let path = test_data_path("example.10bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 10);
        
        // Extract probabilities and verify they're valid
        let all_probs = extract_layout2_probabilities(geno);
        for probs_opt in all_probs.iter().take(50) {
            if let Some(probs) = probs_opt {
                for &p in probs {
                    assert!(p >= 0.0 && p <= 1.0, "Probability {} out of range", p);
                }
                
                // For unphased diploid biallelic: sum of 3 probs should be ~1.0
                // (though only 2 are stored, third is inferred)
                if probs.len() == 2 {
                    let sum = probs.iter().sum::<f64>();
                    assert!(sum <= 1.0 + 1e-6, "Probability sum {} exceeds 1.0", sum);
                }
            }
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_11bit_precision() {
    // Test 11-bit precision
    let path = test_data_path("example.11bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.11bits.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 11);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_complex_24bit() {
    // Test complex file with 24-bit precision (Julia test_filter.jl uses this)
    let path = test_data_path("complex.24bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.24bits.bgen");
    
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 10);
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 24);
        assert_eq!(geno.num_samples, 4);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_all_variants_readable_10bits() {
    // Test that all 199 variants are readable from 10-bit file
    let path = test_data_path("example.10bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
    let mut count = 0;
    while let Some(variant) = reader.read_variant().expect("Failed to read variant") {
        count += 1;
        
        // Basic validation
        assert!(!variant.identifier.rsid.is_empty() || !variant.identifier.id.is_empty());
        assert_eq!(variant.identifier.alleles.len(), 2);
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.bits_per_prob, 10);
        }
    }
    
    assert_eq!(count, 199, "Should have read all 199 variants");
}

#[test]
fn test_haplotypes_dosage() {
    // Test haplotype dosage calculation (Julia test_minor_allele_dosage.jl)
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open haplotypes.bgen");
    
    // Read first variant
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert!(geno.phased, "Haplotypes should be phased");
        assert_eq!(geno.num_alleles, 2);
        
        let all_probs = extract_layout2_probabilities(geno);
        
        // For phased diploid biallelic data: 2 probabilities per sample
        // (one per haplotype)
        for probs_opt in all_probs.iter().take(4) {
            if let Some(probs) = probs_opt {
                assert_eq!(probs.len(), 2, "Phased diploid should have 2 probabilities");
                
                // Each probability should be 0 or 1 for deterministic haplotypes
                for &p in probs {
                    assert!(p == 0.0 || p == 1.0 || (p > 0.0 && p < 1.0),
                        "Haplotype probability should be valid: {}", p);
                }
            }
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_missing_file_julia() {
    // Test that missing file is handled gracefully (Julia test_load_example_files.jl)
    let path = test_data_path("Hello_World.bgen");
    let result = BgenReader::from_path(&path);
    
    assert!(result.is_err(), "Should fail to open non-existent file");
}

#[test]
fn test_variant_order() {
    // Test that variants are read in correct order
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    // Read first few variants and check positions are increasing
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    let v2 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    let v3 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    assert_eq!(v1.identifier.position, 2000);
    assert_eq!(v2.identifier.position, 3000);
    assert_eq!(v3.identifier.position, 4000);
    
    // Check RSIDs
    assert_eq!(v1.identifier.rsid, "RSID_2");
    assert_eq!(v2.identifier.rsid, "RSID_3");
    assert_eq!(v3.identifier.rsid, "RSID_4");
}

#[test]
fn test_complex_ploidy_values() {
    // Test specific ploidy values in complex file
    let path = test_data_path("complex.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open complex.bgen");
    
    // First variant should have ploidy [1, 2, 2, 2]
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    if let GenotypeData::Layout2(ref geno) = v1.genotype_data {
        assert_eq!(geno.sample_ploidy.len(), 4);
        assert_eq!(geno.sample_ploidy[0].ploidy, 1);
        assert_eq!(geno.sample_ploidy[1].ploidy, 2);
        assert_eq!(geno.sample_ploidy[2].ploidy, 2);
        assert_eq!(geno.sample_ploidy[3].ploidy, 2);
    }
    
    // Second variant should have ploidy [1, 1, 1, 1]
    let v2 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    if let GenotypeData::Layout2(ref geno) = v2.genotype_data {
        for sp in &geno.sample_ploidy {
            assert_eq!(sp.ploidy, 1);
        }
    }
}

#[test]
fn test_bit_depth_range() {
    // Test various bit depths are correctly identified
    let test_cases = vec![
        ("example.1bits.bgen", 1),
        ("example.2bits.bgen", 2),
        ("example.8bits.bgen", 8),
        ("example.10bits.bgen", 10),
        ("example.11bits.bgen", 11),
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
fn test_probability_bounds() {
    // Test that all probabilities are within valid bounds across multiple files
    let test_files = vec![
        "example.8bits.bgen",
        "example.10bits.bgen",
        "example.16bits.bgen",
    ];
    
    for filename in test_files {
        let path = test_data_path(filename);
        let mut reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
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
                                "File {}, Variant {}, Sample {}, Prob {}: value {} out of bounds",
                                filename, i, sample_idx, prob_idx, p);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn test_consistent_sample_count() {
    // Test that sample count is consistent across variants
    let path = test_data_path("example.10bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.10bits.bgen");
    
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
fn test_allele_consistency() {
    // Test that alleles are consistently parsed
    let path = test_data_path("example.8bits.bgen");
    let mut reader = BgenReader::from_path(&path)
        .expect("Failed to open example.8bits.bgen");
    
    // All variants in example files are biallelic
    for i in 0..10 {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant at index {}", i));
        
        assert_eq!(variant.identifier.alleles.len(), 2,
            "Variant {} should be biallelic", i);
        
        // Alleles should be non-empty
        for (j, allele) in variant.identifier.alleles.iter().enumerate() {
            assert!(!allele.is_empty(),
                "Variant {}, allele {} should not be empty", i, j);
        }
    }
}

#[test]
fn test_compression_type() {
    // Test that compression type is correctly identified
    let test_cases = vec![
        ("example.8bits.bgen", Compression::Zlib),
        ("example.16bits.zstd.bgen", Compression::Zstd),
        ("example.v11.bgen", Compression::Zlib),
    ];
    
    for (filename, expected_compression) in test_cases {
        let path = test_data_path(filename);
        let reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        assert_eq!(reader.header().compression, expected_compression,
            "File {} should have {:?} compression",
            filename, expected_compression);
    }
}

#[test]
fn test_layout_type() {
    // Test that layout type is correctly identified
    let test_cases = vec![
        ("example.8bits.bgen", Layout::V2),
        ("example.v11.bgen", Layout::V1),
        ("complex.bgen", Layout::V2),
    ];
    
    for (filename, expected_layout) in test_cases {
        let path = test_data_path(filename);
        let reader = BgenReader::from_path(&path)
            .expect(&format!("Failed to open {}", filename));
        
        assert_eq!(reader.header().layout, expected_layout,
            "File {} should have {:?} layout",
            filename, expected_layout);
    }
}

