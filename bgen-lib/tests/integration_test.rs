//! Integration tests for the BGEN reader

use bgen::{BgenReader, Compression, Layout};
use std::io::Cursor;

/// Create a minimal valid BGEN file in memory for testing
fn create_test_bgen_v12() -> Vec<u8> {
    let mut data = Vec::new();

    // Calculate offsets
    let header_len = 20u32;
    let offset = header_len;

    // Offset (first 4 bytes)
    data.extend_from_slice(&offset.to_le_bytes());

    // Header block
    data.extend_from_slice(&header_len.to_le_bytes()); // header length
    data.extend_from_slice(&1u32.to_le_bytes()); // 1 variant
    data.extend_from_slice(&2u32.to_le_bytes()); // 2 samples
    data.extend_from_slice(b"bgen"); // magic number

    // Flags: no compression (0), layout 2 (bits 2-5 = 2), no sample IDs (bit 31 = 0)
    let flags = 0u32 | (2u32 << 2); // Layout 2
    data.extend_from_slice(&flags.to_le_bytes());

    // Variant data block
    // Note: Variant data does NOT start with num_samples in actual BGEN files

    // Variant ID
    let id = "VAR001";
    data.extend_from_slice(&(id.len() as u16).to_le_bytes());
    data.extend_from_slice(id.as_bytes());

    // RSID
    let rsid = "rs123";
    data.extend_from_slice(&(rsid.len() as u16).to_le_bytes());
    data.extend_from_slice(rsid.as_bytes());

    // Chromosome
    let chr = "1";
    data.extend_from_slice(&(chr.len() as u16).to_le_bytes());
    data.extend_from_slice(chr.as_bytes());

    // Position
    data.extend_from_slice(&1000u32.to_le_bytes());

    // Number of alleles (Layout 2)
    data.extend_from_slice(&2u16.to_le_bytes());

    // Alleles
    let allele1 = "A";
    data.extend_from_slice(&(allele1.len() as u32).to_le_bytes());
    data.extend_from_slice(allele1.as_bytes());

    let allele2 = "G";
    data.extend_from_slice(&(allele2.len() as u32).to_le_bytes());
    data.extend_from_slice(allele2.as_bytes());

    // Genotype data block
    let mut geno_data = Vec::new();

    // Number of individuals
    geno_data.extend_from_slice(&2u32.to_le_bytes());

    // Number of alleles
    geno_data.extend_from_slice(&2u16.to_le_bytes());

    // Min ploidy
    geno_data.push(2u8);

    // Max ploidy
    geno_data.push(2u8);

    // Sample ploidy (2 samples, both diploid, not missing)
    geno_data.push(2u8); // Sample 1: ploidy 2, not missing
    geno_data.push(2u8); // Sample 2: ploidy 2, not missing

    // Phased flag (0 = unphased)
    geno_data.push(0u8);

    // Bits per probability (8 bits)
    geno_data.push(8u8);

    // Probabilities (unphased, diploid, 2 alleles = 2 probs per sample: P(AA), P(AB))
    // Sample 1: P(AA)=0.8, P(AB)=0.2, P(BB)=0.0 (inferred)
    geno_data.push((0.8 * 255.0) as u8); // P(AA)
    geno_data.push((0.2 * 255.0) as u8); // P(AB)

    // Sample 2: P(AA)=0.1, P(AB)=0.6, P(BB)=0.3 (inferred)
    geno_data.push((0.1 * 255.0) as u8); // P(AA)
    geno_data.push((0.6 * 255.0) as u8); // P(AB)

    // Genotype data length (no compression)
    data.extend_from_slice(&(geno_data.len() as u32).to_le_bytes());
    data.extend_from_slice(&geno_data);

    data
}

#[test]
fn test_read_header() {
    let data = create_test_bgen_v12();
    let cursor = Cursor::new(data);
    let reader = BgenReader::new(cursor).expect("Failed to create reader");

    assert_eq!(reader.header().num_variants, 1);
    assert_eq!(reader.header().num_samples, 2);
    assert_eq!(reader.header().compression, Compression::None);
    assert_eq!(reader.header().layout, Layout::V2);
    assert!(!reader.header().has_sample_identifiers);
    assert_eq!(&reader.header().magic, b"bgen");
}

#[test]
fn test_read_variant() {
    let data = create_test_bgen_v12();
    let cursor = Cursor::new(data);
    let mut reader = BgenReader::new(cursor).expect("Failed to create reader");

    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant found");

    assert_eq!(variant.identifier.id, "VAR001");
    assert_eq!(variant.identifier.rsid, "rs123");
    assert_eq!(variant.identifier.chromosome, "1");
    assert_eq!(variant.identifier.position, 1000);
    assert_eq!(variant.identifier.alleles.len(), 2);
    assert_eq!(variant.identifier.alleles[0], "A");
    assert_eq!(variant.identifier.alleles[1], "G");

    // Check genotype data
    match variant.genotype_data {
        bgen::GenotypeData::Layout2(ref geno) => {
            assert_eq!(geno.num_samples, 2);
            assert_eq!(geno.num_alleles, 2);
            assert_eq!(geno.min_ploidy, 2);
            assert_eq!(geno.max_ploidy, 2);
            assert!(!geno.phased);
            assert_eq!(geno.bits_per_prob, 8);
            assert_eq!(geno.sample_ploidy.len(), 2);
            assert_eq!(geno.sample_ploidy[0].ploidy, 2);
            assert!(!geno.sample_ploidy[0].missing);
        }
        _ => panic!("Expected Layout2 genotype data"),
    }
}

#[test]
fn test_variant_iterator() {
    let data = create_test_bgen_v12();
    let cursor = Cursor::new(data);
    let mut reader = BgenReader::new(cursor).expect("Failed to create reader");

    let variants: Result<Vec<_>, _> = reader.variants().collect();
    let variants = variants.expect("Failed to read variants");

    assert_eq!(variants.len(), 1);
    assert_eq!(variants[0].identifier.id, "VAR001");
}

#[test]
fn test_extract_probabilities() {
    let data = create_test_bgen_v12();
    let cursor = Cursor::new(data);
    let mut reader = BgenReader::new(cursor).expect("Failed to create reader");

    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant found");

    if let bgen::GenotypeData::Layout2(ref geno) = variant.genotype_data {
        let all_probs = bgen::extract_layout2_probabilities(geno);

        assert_eq!(all_probs.len(), 2);

        // Sample 1
        let sample1_probs = all_probs[0].as_ref().expect("Sample 1 missing");
        assert_eq!(sample1_probs.len(), 2);
        assert!((sample1_probs[0] - 0.8).abs() < 0.01);
        assert!((sample1_probs[1] - 0.2).abs() < 0.01);

        // Sample 2
        let sample2_probs = all_probs[1].as_ref().expect("Sample 2 missing");
        assert_eq!(sample2_probs.len(), 2);
        assert!((sample2_probs[0] - 0.1).abs() < 0.01);
        assert!((sample2_probs[1] - 0.6).abs() < 0.01);
    } else {
        panic!("Expected Layout2 genotype data");
    }
}

#[test]
fn test_extract_sample_probabilities() {
    let data = create_test_bgen_v12();
    let cursor = Cursor::new(data);
    let mut reader = BgenReader::new(cursor).expect("Failed to create reader");

    let variant = reader.read_variant().expect("Failed to read variant").expect("No variant found");

    if let bgen::GenotypeData::Layout2(ref geno) = variant.genotype_data {
        // Extract sample 1 probabilities
        let sample1_probs =
            bgen::extract_sample_probabilities(geno, 0).expect("Failed to extract sample 1");
        assert_eq!(sample1_probs.len(), 2);
        assert!((sample1_probs[0] - 0.8).abs() < 0.01);

        // Extract sample 2 probabilities
        let sample2_probs =
            bgen::extract_sample_probabilities(geno, 1).expect("Failed to extract sample 2");
        assert_eq!(sample2_probs.len(), 2);
        assert!((sample2_probs[0] - 0.1).abs() < 0.01);

        // Try to extract non-existent sample
        assert!(bgen::extract_sample_probabilities(geno, 2).is_none());
    } else {
        panic!("Expected Layout2 genotype data");
    }
}

#[test]
fn test_reader_reset() {
    let data = create_test_bgen_v12();
    let cursor = Cursor::new(data);
    let mut reader = BgenReader::new(cursor).expect("Failed to create reader");

    // Read the variant
    let variant1 =
        reader.read_variant().expect("Failed to read variant").expect("No variant found");
    assert_eq!(variant1.identifier.id, "VAR001");

    // Try to read again (should be None since we only have 1 variant)
    let variant2 = reader.read_variant().expect("Failed to read variant");
    assert!(variant2.is_none());

    // Reset and read again
    reader.reset().expect("Failed to reset");
    let variant3 =
        reader.read_variant().expect("Failed to read variant").expect("No variant found");
    assert_eq!(variant3.identifier.id, "VAR001");
}

#[test]
fn test_with_sample_identifiers() {
    let mut data = Vec::new();

    // Calculate offsets
    let header_len = 20u32;
    // Sample block: LSI (4) + N (4) + sample1_len (2) + "S1" (2) + sample2_len (2) + "S2" (2) = 16
    let sample_block_len = 4u32 + 4 + 2 + 2 + 2 + 2;
    let offset = header_len + sample_block_len;

    // Offset (first 4 bytes)
    data.extend_from_slice(&offset.to_le_bytes());

    // Header block
    data.extend_from_slice(&header_len.to_le_bytes());
    data.extend_from_slice(&0u32.to_le_bytes()); // 0 variants
    data.extend_from_slice(&2u32.to_le_bytes()); // 2 samples
    data.extend_from_slice(b"bgen");

    // Flags: layout 2, WITH sample IDs (bit 31 = 1)
    let flags = (2u32 << 2) | (1u32 << 31);
    data.extend_from_slice(&flags.to_le_bytes());

    // Sample identifier block
    data.extend_from_slice(&sample_block_len.to_le_bytes()); // LSI
    data.extend_from_slice(&2u32.to_le_bytes()); // N

    // Sample 1: "S1"
    data.extend_from_slice(&2u16.to_le_bytes());
    data.extend_from_slice(b"S1");

    // Sample 2: "S2"
    data.extend_from_slice(&2u16.to_le_bytes());
    data.extend_from_slice(b"S2");

    let cursor = Cursor::new(data);
    let reader = BgenReader::new(cursor).expect("Failed to create reader");

    assert!(reader.header().has_sample_identifiers);
    let sample_ids = reader.sample_identifiers().expect("Sample identifiers not found");
    assert_eq!(sample_ids.identifiers.len(), 2);
    assert_eq!(sample_ids.identifiers[0], "S1");
    assert_eq!(sample_ids.identifiers[1], "S2");
}

/// Regression test: a compressed Layout 2 variant whose genotype block is
/// shorter than the 4-byte uncompressed-length prefix must return an error,
/// not panic on `&geno_data[4..]`. (Previously a `slice index out of bounds`
/// panic on hostile/truncated input.)
#[test]
fn test_short_compressed_layout2_genotype_block_does_not_panic() {
    let mut data = Vec::new();

    let header_len = 20u32;
    let offset = header_len;
    data.extend_from_slice(&offset.to_le_bytes());

    // Header
    data.extend_from_slice(&header_len.to_le_bytes()); // header length
    data.extend_from_slice(&1u32.to_le_bytes()); // 1 variant
    data.extend_from_slice(&2u32.to_le_bytes()); // 2 samples
    data.extend_from_slice(b"bgen"); // magic

    // Flags: zlib compression (1) + Layout 2 (2 << 2)
    let flags = 1u32 | (2u32 << 2);
    data.extend_from_slice(&flags.to_le_bytes());

    // Variant identifier block
    let id = "VAR001";
    data.extend_from_slice(&(id.len() as u16).to_le_bytes());
    data.extend_from_slice(id.as_bytes());
    let rsid = "rs123";
    data.extend_from_slice(&(rsid.len() as u16).to_le_bytes());
    data.extend_from_slice(rsid.as_bytes());
    let chr = "1";
    data.extend_from_slice(&(chr.len() as u16).to_le_bytes());
    data.extend_from_slice(chr.as_bytes());
    data.extend_from_slice(&1000u32.to_le_bytes()); // position
    data.extend_from_slice(&2u16.to_le_bytes()); // num alleles
    let allele1 = "A";
    data.extend_from_slice(&(allele1.len() as u32).to_le_bytes());
    data.extend_from_slice(allele1.as_bytes());
    let allele2 = "G";
    data.extend_from_slice(&(allele2.len() as u32).to_le_bytes());
    data.extend_from_slice(allele2.as_bytes());

    // Genotype block declared as 2 bytes (< 4): too short to hold the
    // compressed-Layout-2 uncompressed-length prefix.
    let geno_data: [u8; 2] = [0x00, 0x00];
    data.extend_from_slice(&(geno_data.len() as u32).to_le_bytes());
    data.extend_from_slice(&geno_data);

    let cursor = Cursor::new(data);
    let mut reader = BgenReader::new(cursor).expect("Failed to create reader");
    let result = reader.read_variant();
    assert!(
        result.is_err(),
        "expected an error for a too-short compressed genotype block, got {result:?}"
    );
}
