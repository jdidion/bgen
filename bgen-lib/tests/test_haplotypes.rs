//! Tests for phased (haplotype) genotype data
//!
//! These tests are ported from the limix/bgen C library haplotype.c test

use bgen::{BgenReader, GenotypeData, Layout};

const HAPLOTYPES_PATH: &str = "tests/data/haplotypes.bgen";

#[test]
fn test_haplotype_file_metadata() {
    let reader = BgenReader::from_path(HAPLOTYPES_PATH).expect("Failed to open haplotypes.bgen");

    // Check file metadata
    assert_eq!(reader.num_samples(), 4);
    assert_eq!(reader.num_variants(), 4);

    // Check header
    let header = reader.header();
    assert_eq!(header.layout, Layout::V2);
    assert!(header.has_sample_identifiers);

    // Check sample identifiers
    let sample_ids = reader.sample_identifiers().expect("Sample identifiers should be present");
    assert_eq!(sample_ids.identifiers.len(), 4);
    assert_eq!(sample_ids.identifiers[0], "sample_0");
    assert_eq!(sample_ids.identifiers[1], "sample_1");
    assert_eq!(sample_ids.identifiers[2], "sample_2");
    assert_eq!(sample_ids.identifiers[3], "sample_3");
}

#[test]
fn test_haplotype_variant_metadata() {
    let mut reader =
        BgenReader::from_path(HAPLOTYPES_PATH).expect("Failed to open haplotypes.bgen");

    // Read first variant
    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant found");

    assert_eq!(variant.identifier.rsid, "RS1");
    assert_eq!(variant.identifier.alleles.len(), 2);
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");

    // Check all variants have the same alleles
    reader.reset().expect("Failed to reset");
    for i in 0..4 {
        let variant = reader
            .read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", i));

        assert_eq!(variant.identifier.alleles[0], "A");
        assert_eq!(variant.identifier.alleles[1], "G");
    }
}

#[test]
fn test_haplotype_genotype_properties() {
    let mut reader =
        BgenReader::from_path(HAPLOTYPES_PATH).expect("Failed to open haplotypes.bgen");

    // Skip first variant, read second (index 1)
    reader.read_variant().expect("Failed to read variant");
    let variant =
        reader.read_variant().expect("Failed to read variant").expect("No second variant found");

    match &variant.genotype_data {
        GenotypeData::Layout2(geno) => {
            assert_eq!(geno.num_samples, 4);
            assert_eq!(geno.num_alleles, 2);
            assert_eq!(geno.min_ploidy, 2);
            assert_eq!(geno.max_ploidy, 2);
            assert!(geno.phased, "Data should be phased");

            // Check all samples are diploid and not missing
            for sample_ploidy in &geno.sample_ploidy {
                assert_eq!(sample_ploidy.ploidy, 2);
                assert!(!sample_ploidy.missing);
            }
        }
        _ => panic!("Expected Layout2 genotype data"),
    }
}

#[test]
fn test_haplotype_probabilities() {
    let mut reader =
        BgenReader::from_path(HAPLOTYPES_PATH).expect("Failed to open haplotypes.bgen");

    // For phased diploid biallelic data: we store K-1=1 probability per haplotype * 2 haplotypes = 2 values per sample
    for variant_idx in 0..4 {
        let variant = reader
            .read_variant()
            .expect("Failed to read variant")
            .expect(&format!("No variant {} found", variant_idx));

        match &variant.genotype_data {
            GenotypeData::Layout2(geno) => {
                assert_eq!(geno.num_samples, 4);
                assert_eq!(geno.num_alleles, 2);
                assert!(geno.phased);

                let all_probs = bgen::extract_layout2_probabilities(geno);
                assert_eq!(all_probs.len(), 4, "Should have 4 samples");

                for (sample_idx, sample_probs_opt) in all_probs.iter().enumerate() {
                    let sample_probs = sample_probs_opt.as_ref().expect(&format!(
                        "Variant {}, Sample {} should not be missing",
                        variant_idx, sample_idx
                    ));

                    // For phased diploid biallelic: 2 probabilities per sample
                    assert_eq!(
                        sample_probs.len(),
                        2,
                        "Variant {}, Sample {}: should have 2 probabilities",
                        variant_idx,
                        sample_idx
                    );

                    // Probabilities should be valid (0 or 1 for deterministic haplotypes)
                    for &p in sample_probs {
                        assert!(
                            p >= 0.0 && p <= 1.0,
                            "Variant {}, Sample {}: invalid probability {}",
                            variant_idx,
                            sample_idx,
                            p
                        );
                    }
                }
            }
            _ => panic!("Expected Layout2 genotype data"),
        }
    }
}

#[test]
fn test_haplotype_iteration() {
    let mut reader =
        BgenReader::from_path(HAPLOTYPES_PATH).expect("Failed to open haplotypes.bgen");

    let variants: Result<Vec<_>, _> = reader.variants().collect();
    let variants = variants.expect("Failed to read all variants");

    assert_eq!(variants.len(), 4);

    // Check RSIDs
    let expected_rsids = ["RS1", "RS2", "RS3", "RS4"];
    for (i, variant) in variants.iter().enumerate() {
        assert_eq!(variant.identifier.rsid, expected_rsids[i]);
    }
}
