//! Winnow parsers for BGEN format

use crate::parse_string_2;
use crate::types::{
    Compression, GenotypeDataLayout1, GenotypeDataLayout2, Header, Layout, SampleIdentifiers,
    SamplePloidy,
};
use winnow::binary::{le_u16, le_u32, le_u8};
use winnow::combinator::repeat;
use winnow::error::{ContextError, ErrMode, ModalResult};
use winnow::token::take;
use winnow::{Parser, Partial};

/// Parse the offset (first 4 bytes of the file)
pub fn parse_offset(input: &mut Partial<&[u8]>) -> ModalResult<u32, ContextError> {
    le_u32.parse_next(input)
}

/// Parse the BGEN header block
pub fn parse_header(input: &mut Partial<&[u8]>) -> ModalResult<Header, ContextError> {
    // Parse header length
    let header_length = le_u32.parse_next(input)?;

    // Parse number of variants
    let num_variants = le_u32.parse_next(input)?;

    // Parse number of samples
    let num_samples = le_u32.parse_next(input)?;

    // Parse magic number (4 bytes: should be "bgen" or zeros)
    let mut magic = [0u8; 4];
    for byte in &mut magic {
        *byte = le_u8.parse_next(input)?;
    }

    // Parse free data area. Within the header_length-byte block the layout is:
    // header_length(4) + num_variants(4) + num_samples(4) + magic(4) = 16 bytes
    // consumed above, then the free-data area, then the 4-byte flags. So the
    // free-data length is header_length - 16 - 4 = header_length - 20.
    let free_data_len = header_length.saturating_sub(20) as usize;
    let free_data = if free_data_len > 0 {
        take(free_data_len).parse_next(input)?.to_vec()
    } else {
        Vec::new()
    };

    // Parse flags (4 bytes)
    let flags = le_u32.parse_next(input)?;

    // Extract compression type (bits 0-1)
    let compression_bits = flags & 0b11;
    let compression =
        Compression::from_u32(compression_bits).ok_or_else(|| ErrMode::Cut(ContextError::new()))?;

    // Extract layout (bits 2-5)
    let layout_bits = (flags >> 2) & 0b1111;
    let layout = Layout::from_u32(layout_bits).ok_or_else(|| ErrMode::Cut(ContextError::new()))?;

    // Extract sample identifiers flag (bit 31)
    let has_sample_identifiers = (flags & (1 << 31)) != 0;

    // Note: offset is not included in this function - it's parsed separately
    Ok(Header {
        offset: 0, // Will be set by the caller
        header_length,
        num_variants,
        num_samples,
        magic,
        free_data,
        compression,
        layout,
        has_sample_identifiers,
    })
}

/// Parse sample identifiers block
pub fn parse_sample_identifiers(
    input: &mut Partial<&[u8]>,
    expected_num_samples: u32,
) -> ModalResult<SampleIdentifiers, ContextError> {
    // Parse length of sample identifier block
    let _block_length = le_u32.parse_next(input)?;

    // Parse number of samples
    let num_samples = le_u32.parse_next(input)?;

    // Verify it matches expected
    if num_samples != expected_num_samples {
        return Err(ErrMode::Cut(ContextError::new()));
    }

    // Parse each sample identifier (2-byte length prefix)
    let identifiers = repeat(num_samples as usize, parse_string_2).parse_next(input)?;

    Ok(SampleIdentifiers { identifiers })
}

/// Parse genotype data for Layout 1
pub fn parse_genotype_layout1(
    input: &mut Partial<&[u8]>,
    num_samples: u32,
) -> ModalResult<GenotypeDataLayout1, ContextError> {
    // Layout 1 has fixed structure:
    // - Always diploid (ploidy = 2)
    // - Always 2 alleles
    // - Each sample has 3 probabilities (AA, AB, BB) stored as 2 bytes each (16-bit)

    let num_alleles = 2u16;
    let min_ploidy = 2u8;
    let max_ploidy = 2u8;

    // Each sample has 3 probabilities, each stored as 2 bytes
    let prob_size = num_samples as usize * 6; // 3 probs * 2 bytes
    let probabilities = take(prob_size).parse_next(input)?.to_vec();

    Ok(GenotypeDataLayout1 { num_samples, num_alleles, min_ploidy, max_ploidy, probabilities })
}

/// Parse genotype data for Layout 2
pub fn parse_genotype_layout2(
    input: &mut Partial<&[u8]>,
) -> ModalResult<GenotypeDataLayout2, ContextError> {
    // Number of samples
    let num_samples = le_u32.parse_next(input)?;

    // Number of alleles
    let num_alleles = le_u16.parse_next(input)?;

    // Minimum ploidy
    let min_ploidy = le_u8.parse_next(input)?;

    // Maximum ploidy
    let max_ploidy = le_u8.parse_next(input)?;

    // Per-sample ploidy and missingness
    let sample_ploidy: Vec<SamplePloidy> =
        repeat(num_samples as usize, |input: &mut Partial<&[u8]>| {
            let byte = le_u8.parse_next(input)?;
            Ok(SamplePloidy::from_byte(byte))
        })
        .parse_next(input)?;

    // Phased flag
    let phased_byte = le_u8.parse_next(input)?;
    let phased = phased_byte == 1;

    // Bits per probability
    let bits_per_prob = le_u8.parse_next(input)?;

    // Calculate total number of probabilities needed
    let mut total_probs = 0usize;
    for sp in &sample_ploidy {
        if !sp.missing {
            let k = num_alleles as usize;
            let z = sp.ploidy as usize;

            if phased {
                // Phased: Z * (K - 1) probabilities per sample
                total_probs += z * (k - 1);
            } else {
                // Unphased: binomial(Z + K - 1, K - 1) - 1 probabilities per sample
                total_probs += binomial_coefficient(z + k - 1, k - 1) - 1;
            }
        }
    }

    // Calculate bytes needed for probabilities (round up to nearest byte)
    let total_bits = total_probs * bits_per_prob as usize;
    let total_bytes = total_bits.div_ceil(8);

    // Read probability data
    let probabilities = take(total_bytes).parse_next(input)?.to_vec();

    Ok(GenotypeDataLayout2 {
        num_samples,
        num_alleles,
        min_ploidy,
        max_ploidy,
        sample_ploidy,
        phased,
        bits_per_prob,
        probabilities,
    })
}

/// Calculate binomial coefficient (n choose k)
fn binomial_coefficient(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    if k == 0 || k == n {
        return 1;
    }

    let k = k.min(n - k); // Take advantage of symmetry
    let mut result = 1usize;

    for i in 0..k {
        result = result * (n - i) / (i + 1);
    }

    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_binomial_coefficient() {
        assert_eq!(binomial_coefficient(5, 0), 1);
        assert_eq!(binomial_coefficient(5, 1), 5);
        assert_eq!(binomial_coefficient(5, 2), 10);
        assert_eq!(binomial_coefficient(5, 3), 10);
        assert_eq!(binomial_coefficient(5, 4), 5);
        assert_eq!(binomial_coefficient(5, 5), 1);
        assert_eq!(binomial_coefficient(10, 5), 252);
    }

    #[test]
    fn test_sample_ploidy_from_byte() {
        // Ploidy 2, not missing
        let sp = SamplePloidy::from_byte(0x02);
        assert_eq!(sp.ploidy, 2);
        assert!(!sp.missing);

        // Ploidy 2, missing (bit 7 set)
        let sp = SamplePloidy::from_byte(0x82);
        assert_eq!(sp.ploidy, 2);
        assert!(sp.missing);

        // Ploidy 3, not missing
        let sp = SamplePloidy::from_byte(0x03);
        assert_eq!(sp.ploidy, 3);
        assert!(!sp.missing);
    }
}
