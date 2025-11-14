//! Integration tests using real BGEN data files from the limix/bgen project
//! These tests are ports of the C tests from https://github.com/limix/bgen

use bgen::{BgenReader, Compression, GenotypeData, Layout, extract_layout2_probabilities, extract_sample_probabilities};
use std::path::PathBuf;

fn test_data_path(filename: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(filename)
}

#[test]
fn test_haplotypes_basic() {
    // Port of haplotype.c test
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open haplotypes.bgen");
    
    // Check header
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 4);
    
    // Check sample identifiers
    if let Some(samples) = reader.sample_identifiers() {
        assert_eq!(samples.identifiers[0], "sample_0");
        assert_eq!(samples.identifiers[3], "sample_3");
    }
    
    // Read first variant
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant found");
    
    assert_eq!(variant.identifier.rsid, "RS1");
    assert_eq!(variant.identifier.alleles.len(), 2);
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");
    
    // Check genotype data
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.phased, true);
        assert_eq!(geno.num_alleles, 2);
        assert_eq!(geno.min_ploidy, 2);
        assert_eq!(geno.max_ploidy, 2);
        
        // All samples should be diploid
        for sp in &geno.sample_ploidy {
            assert_eq!(sp.ploidy, 2);
            assert!(!sp.missing);
        }
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_haplotypes_probabilities() {
    // Port of haplotype.c test - verify exact probabilities
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open haplotypes.bgen");
    
    // Expected probabilities based on actual file contents
    // For phased diploid biallelic data: 2 probabilities per sample (one per haplotype)
    let expected_probs = vec![
        // Variant 0: 4 samples * 2 probabilities each = 8 values
        1.0, 1.0,  // Sample 0
        0.0, 1.0,  // Sample 1
        1.0, 0.0,  // Sample 2
        0.0, 0.0,  // Sample 3
        // Variant 1
        0.0, 1.0,  // Sample 0
        1.0, 0.0,  // Sample 1
        0.0, 0.0,  // Sample 2
        1.0, 1.0,  // Sample 3
        // Variant 2
        1.0, 0.0,  // Sample 0
        0.0, 0.0,  // Sample 1
        1.0, 1.0,  // Sample 2
        0.0, 1.0,  // Sample 3
        // Variant 3
        0.0, 0.0,  // Sample 0
        1.0, 1.0,  // Sample 1
        0.0, 1.0,  // Sample 2
        1.0, 0.0,  // Sample 3
    ];
    
    let mut prob_idx = 0;
    for variant_idx in 0..4 {
        let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            let all_probs = extract_layout2_probabilities(geno);
            
            for sample_probs in all_probs {
                let probs = sample_probs.expect("Sample should not be missing");
                for &prob in &probs {
                    assert!((prob - expected_probs[prob_idx]).abs() < 1e-6,
                        "Variant {}, prob_idx {}: expected {}, got {}",
                        variant_idx, prob_idx, expected_probs[prob_idx], prob);
                    prob_idx += 1;
                }
            }
        }
    }
}

#[test]
fn test_complex_basic() {
    // Port of complex.c test
    let path = test_data_path("complex.23bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open complex.23bits.bgen");
    
    // Check header
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 10);
    
    // Check sample identifiers
    if let Some(samples) = reader.sample_identifiers() {
        assert_eq!(samples.identifiers[0], "sample_0");
        assert_eq!(samples.identifiers[3], "sample_3");
    }
    
    // Check variants
    let variants_info = vec![
        ("V1", 1, 2),    // rsid, position, nalleles
        ("V2", 2, 2),
        ("V3", 3, 2),
        ("M4", 4, 3),
        ("M5", 5, 2),
        ("M6", 7, 4),
        ("M7", 7, 6),
        ("M8", 8, 7),
        ("M9", 9, 8),
        ("M10", 10, 2),
    ];
    
    for (rsid, position, nalleles) in variants_info {
        let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
        
        assert_eq!(variant.identifier.rsid, rsid);
        assert_eq!(variant.identifier.position, position);
        assert_eq!(variant.identifier.alleles.len(), nalleles);
    }
}

#[test]
fn test_complex_alleles() {
    // Test that alleles are correctly parsed for multi-allelic variants
    let path = test_data_path("complex.23bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open complex.23bits.bgen");
    
    // Skip to M4 (4th variant) which has 3 alleles
    for _ in 0..3 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    let v4 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    assert_eq!(v4.identifier.rsid, "M4");
    assert_eq!(v4.identifier.alleles.len(), 3);
    assert_eq!(v4.identifier.alleles[0], "A");
    assert_eq!(v4.identifier.alleles[1], "G");
    assert_eq!(v4.identifier.alleles[2], "T");
}

#[test]
fn test_complex_phasing() {
    // Test that phasing information is correctly parsed
    let path = test_data_path("complex.23bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open complex.23bits.bgen");
    
    let expected_phased = vec![false, true, true, false, true, true, true, true, false, false];
    
    for (idx, expected) in expected_phased.iter().enumerate() {
        let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.phased, *expected, "Variant {} phasing mismatch", idx);
        } else {
            panic!("Expected Layout2 data for variant {}", idx);
        }
    }
}

#[test]
fn test_complex_ploidy() {
    // Test that ploidy variations are correctly handled
    let path = test_data_path("complex.23bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open complex.23bits.bgen");
    
    // Expected ploidies for each sample in each variant (from complex.c)
    let expected_ploidies = vec![
        vec![1, 2, 2, 2],  // V1
        vec![1, 1, 1, 1],  // V2
        vec![1, 2, 2, 2],  // V3
        vec![1, 2, 2, 2],  // V4
        vec![1, 3, 3, 2],  // V5
        vec![1, 1, 1, 1],  // V6
        vec![1, 1, 1, 1],  // V7
        vec![1, 1, 1, 1],  // V8
        vec![1, 1, 1, 2],  // M9
        vec![4, 4, 4, 4],  // M10
    ];
    
    for (variant_idx, expected) in expected_ploidies.iter().enumerate() {
        let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
        
        if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
            assert_eq!(geno.sample_ploidy.len(), expected.len());
            for (sample_idx, &expected_ploidy) in expected.iter().enumerate() {
                assert_eq!(
                    geno.sample_ploidy[sample_idx].ploidy,
                    expected_ploidy,
                    "Variant {} sample {} ploidy mismatch",
                    variant_idx,
                    sample_idx
                );
            }
        } else {
            panic!("Expected Layout2 data");
        }
    }
}

#[test]
fn test_v11_format() {
    // Test Layout 1 (v1.1) format
    let path = test_data_path("example.v11.bgen");
    let reader = BgenReader::from_path(&path).expect("Failed to open example.v11.bgen");
    
    assert_eq!(reader.header().layout, Layout::V1);
    assert_eq!(reader.header().compression, Compression::Zlib);
    assert_eq!(reader.num_samples(), 500);
}

#[test]
fn test_v12_zlib_1bit() {
    // Test v1.2 format with 1-bit precision
    let path = test_data_path("example.1bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open example.1bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.header().compression, Compression::Zlib);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    // Read first variant and check bit precision
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 1);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_v12_zlib_14bit() {
    // Test v1.2 format with 14-bit precision
    let path = test_data_path("example.14bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open example.14bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.header().compression, Compression::Zlib);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    // Read first variant and check bit precision
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 14);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_v12_zlib_32bit() {
    // Test v1.2 format with 32-bit precision
    let path = test_data_path("example.32bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open example.32bits.bgen");
    
    assert_eq!(reader.header().layout, Layout::V2);
    assert_eq!(reader.header().compression, Compression::Zlib);
    assert_eq!(reader.num_samples(), 500);
    assert_eq!(reader.num_variants(), 199);
    
    // Read first variant and check bit precision
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        assert_eq!(geno.bits_per_prob, 32);
    } else {
        panic!("Expected Layout2 data");
    }
}

#[test]
fn test_sample_identifiers_v12() {
    // Test that sample identifiers are correctly read
    let path = test_data_path("example.14bits.bgen");
    let reader = BgenReader::from_path(&path).expect("Failed to open example.14bits.bgen");
    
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
fn test_variant_ids() {
    // Test that variant IDs are correctly parsed
    let path = test_data_path("example.14bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open example.14bits.bgen");
    
    // Read first variant
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    assert_eq!(v1.identifier.id, "SNPID_2");
    assert_eq!(v1.identifier.rsid, "RSID_2");
    assert_eq!(v1.identifier.chromosome, "01");
    assert_eq!(v1.identifier.position, 2000);
}

#[test]
fn test_probability_extraction() {
    // Test that we can extract probabilities correctly
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open haplotypes.bgen");
    
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    if let GenotypeData::Layout2(ref geno) = variant.genotype_data {
        // Extract probabilities for all samples
        let all_probs = extract_layout2_probabilities(geno);
        assert_eq!(all_probs.len(), 4);
        
        // Extract probabilities for individual samples
        for sample_idx in 0..4 {
            let sample_probs = extract_sample_probabilities(geno, sample_idx);
            assert!(sample_probs.is_some());
            let probs = sample_probs.unwrap();
            // For phased data with 2 alleles: each haplotype stores K-1 = 1 probability
            // Diploid (2 haplotypes) * 1 probability per haplotype = 2 probabilities total
            assert_eq!(probs.len(), 2);
        }
        
        // Test out of bounds
        assert!(extract_sample_probabilities(geno, 4).is_none());
    }
}

#[test]
fn test_reset_reader() {
    // Test that we can reset and re-read variants
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open haplotypes.bgen");
    
    // Read first variant
    let v1 = reader.read_variant().expect("Failed to read variant").expect("No variant");
    let rsid1 = v1.identifier.rsid.clone();
    
    // Reset
    reader.reset().expect("Failed to reset");
    
    // Read first variant again
    let v1_again = reader.read_variant().expect("Failed to read variant").expect("No variant");
    assert_eq!(v1_again.identifier.rsid, rsid1);
}

#[test]
fn test_iterator_interface() {
    // Test the iterator interface
    let path = test_data_path("haplotypes.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open haplotypes.bgen");
    
    let variants: Result<Vec<_>, _> = reader.variants().collect();
    let variants = variants.expect("Failed to read variants");
    
    assert_eq!(variants.len(), 4);
    assert_eq!(variants[0].identifier.rsid, "RS1");
    assert_eq!(variants[3].identifier.rsid, "RS4");
}

#[test]
fn test_zero_len_chrom_id() {
    // Test handling of empty chromosome IDs
    let path = test_data_path("zero_len_chrom_id.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open zero_len_chrom_id.bgen");
    
    // Should be able to read without crashing
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant");
    
    // Chromosome ID should be empty
    assert_eq!(variant.identifier.chromosome, "");
}

#[test]
fn test_all_variants_readable() {
    // Stress test: make sure we can read all variants from a file
    let path = test_data_path("example.14bits.bgen");
    let mut reader = BgenReader::from_path(&path).expect("Failed to open example.14bits.bgen");
    
    let expected_count = reader.num_variants() as usize;
    let mut count = 0;
    
    while let Some(variant) = reader.read_variant().expect("Failed to read variant") {
        count += 1;
        // Verify basic structure
        assert!(!variant.identifier.id.is_empty());
        assert!(!variant.identifier.alleles.is_empty());
    }
    
    assert_eq!(count, expected_count);
}

