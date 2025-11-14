//! Tests for BGEN v1.1 (Layout 1) format
//!
//! Tests reading older BGEN format files

use bgen::{BgenReader, GenotypeData, Layout};

const V11_PATH: &str = "tests/data/example.v11.bgen";

#[test]
fn test_v11_file_metadata() {
    let reader = BgenReader::from_path(V11_PATH)
        .expect("Failed to open example.v11.bgen");
    
    // Check file metadata
    assert!(reader.num_samples() > 0);
    assert!(reader.num_variants() > 0);
    
    println!("V1.1 file has {} samples and {} variants", 
        reader.num_samples(), reader.num_variants());
    
    // Check header
    let header = reader.header();
    assert_eq!(header.layout, Layout::V1);
}

#[test]
fn test_v11_variant_reading() {
    let mut reader = BgenReader::from_path(V11_PATH)
        .expect("Failed to open example.v11.bgen");
    
    // Try to read the first variant
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    // V1.1 format always has 2 alleles
    assert_eq!(variant.identifier.alleles.len(), 2);
    
    // Check genotype data type
    match &variant.genotype_data {
        GenotypeData::Layout1(geno) => {
            // Layout 1 is always diploid
            assert_eq!(geno.min_ploidy, 2);
            assert_eq!(geno.max_ploidy, 2);
            assert_eq!(geno.num_alleles, 2);
        }
        _ => panic!("Expected Layout1 genotype data for v1.1 file"),
    }
}

#[test]
fn test_v11_multiple_variants() {
    let mut reader = BgenReader::from_path(V11_PATH)
        .expect("Failed to open example.v11.bgen");
    
    let num_to_read = 10.min(reader.num_variants() as usize);
    
    for i in 0..num_to_read {
        let variant = reader.read_variant()
            .expect(&format!("Failed to read variant {}", i))
            .expect(&format!("No variant {} found", i));
        
        assert!(!variant.identifier.id.is_empty(), 
            "Variant {} should have an ID", i);
        assert_eq!(variant.identifier.alleles.len(), 2,
            "Variant {} should have 2 alleles", i);
    }
}

#[test]
fn test_v11_iterator() {
    let mut reader = BgenReader::from_path(V11_PATH)
        .expect("Failed to open example.v11.bgen");
    
    let variants: Result<Vec<_>, _> = reader.variants().take(5).collect();
    let variants = variants.expect("Failed to read variants");
    
    assert_eq!(variants.len(), 5);
    
    for (i, variant) in variants.iter().enumerate() {
        assert_eq!(variant.identifier.alleles.len(), 2,
            "Variant {} should have 2 alleles", i);
    }
}

#[test]
fn test_v11_reset() {
    let mut reader = BgenReader::from_path(V11_PATH)
        .expect("Failed to open example.v11.bgen");
    
    // Read first variant
    let variant1 = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    let first_id = variant1.identifier.id.clone();
    
    // Read a few more
    for _ in 0..3 {
        reader.read_variant().expect("Failed to read variant");
    }
    
    // Reset
    reader.reset().expect("Failed to reset");
    
    // Read first variant again
    let variant2 = reader.read_variant()
        .expect("Failed to read variant after reset")
        .expect("No variant found after reset");
    
    assert_eq!(variant2.identifier.id, first_id,
        "After reset, should read the same first variant");
}

