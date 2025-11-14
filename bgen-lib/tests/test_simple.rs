//! Simple tests to debug the reader

use bgen::{BgenReader};

const HAPLOTYPES_PATH: &str = "tests/data/haplotypes.bgen";

#[test]
fn test_can_open_file() {
    let reader = BgenReader::from_path(HAPLOTYPES_PATH)
        .expect("Failed to open haplotypes.bgen");
    
    println!("Opened file successfully");
    println!("Samples: {}", reader.num_samples());
    println!("Variants: {}", reader.num_variants());
    println!("Layout: {:?}", reader.header().layout);
    println!("Compression: {:?}", reader.header().compression);
}

#[test]
fn test_read_first_variant() {
    let mut reader = BgenReader::from_path(HAPLOTYPES_PATH)
        .expect("Failed to open haplotypes.bgen");
    
    let variant = reader.read_variant()
        .expect("Failed to read variant")
        .expect("No variant found");
    
    println!("First variant ID: {}", variant.identifier.id);
    println!("First variant RSID: {}", variant.identifier.rsid);
    println!("First variant alleles: {:?}", variant.identifier.alleles);
}

#[test]
fn test_read_two_variants() {
    let mut reader = BgenReader::from_path(HAPLOTYPES_PATH)
        .expect("Failed to open haplotypes.bgen");
    
    let variant1 = reader.read_variant()
        .expect("Failed to read variant 1")
        .expect("No variant 1 found");
    println!("Variant 1 RSID: {}", variant1.identifier.rsid);
    
    let variant2 = reader.read_variant()
        .expect("Failed to read variant 2")
        .expect("No variant 2 found");
    println!("Variant 2 RSID: {}", variant2.identifier.rsid);
    
    assert_eq!(variant1.identifier.rsid, "RS1");
    assert_eq!(variant2.identifier.rsid, "RS2");
}

