//! Utilities for working with BGEN probability data

use crate::types::GenotypeDataLayout2;

/// Extract probabilities from packed bit representation
pub struct ProbabilityDecoder<'a> {
    data: &'a [u8],
    bits_per_prob: u8,
    bit_position: usize,
}

impl<'a> ProbabilityDecoder<'a> {
    /// Create a new probability decoder
    pub fn new(data: &'a [u8], bits_per_prob: u8) -> Self {
        Self {
            data,
            bits_per_prob,
            bit_position: 0,
        }
    }
    
    /// Read the next probability value as a u32
    pub fn read_prob_value(&mut self) -> Option<u32> {
        if self.bits_per_prob == 0 || self.bits_per_prob > 32 {
            return None;
        }
        
        let mut value = 0u32;
        let bits_to_read = self.bits_per_prob as usize;
        
        for i in 0..bits_to_read {
            let byte_pos = self.bit_position / 8;
            let bit_pos = self.bit_position % 8;
            
            if byte_pos >= self.data.len() {
                return None;
            }
            
            let bit = (self.data[byte_pos] >> bit_pos) & 1;
            value |= (bit as u32) << i;
            
            self.bit_position += 1;
        }
        
        Some(value)
    }
    
    /// Read the next probability as a f64 (scaled to [0, 1])
    pub fn read_prob(&mut self) -> Option<f64> {
        let value = self.read_prob_value()?;
        let max_value = (1u64 << self.bits_per_prob) - 1;
        Some(value as f64 / max_value as f64)
    }
    
    /// Read multiple probabilities
    pub fn read_probs(&mut self, count: usize) -> Option<Vec<f64>> {
        let mut probs = Vec::with_capacity(count);
        for _ in 0..count {
            probs.push(self.read_prob()?);
        }
        Some(probs)
    }
}

/// Calculate the number of probabilities stored for a sample in Layout 2
pub fn num_probs_for_sample(ploidy: u8, num_alleles: u16, phased: bool) -> usize {
    let k = num_alleles as usize;
    let z = ploidy as usize;
    
    if phased {
        // Phased: Z * (K - 1) probabilities per sample
        z * (k - 1)
    } else {
        // Unphased: binomial(Z + K - 1, K - 1) - 1 probabilities per sample
        binomial_coefficient(z + k - 1, k - 1) - 1
    }
}

/// Calculate binomial coefficient (n choose k)
fn binomial_coefficient(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    if k == 0 || k == n {
        return 1;
    }
    
    let k = k.min(n - k);
    let mut result = 1usize;
    
    for i in 0..k {
        result = result * (n - i) / (i + 1);
    }
    
    result
}

/// Extract all probabilities for all samples from Layout 2 genotype data
pub fn extract_layout2_probabilities(data: &GenotypeDataLayout2) -> Vec<Option<Vec<f64>>> {
    let mut decoder = ProbabilityDecoder::new(&data.probabilities, data.bits_per_prob);
    let mut result = Vec::with_capacity(data.num_samples as usize);
    
    for sample_ploidy in &data.sample_ploidy {
        if sample_ploidy.missing {
            result.push(None);
        } else {
            let num_probs = num_probs_for_sample(
                sample_ploidy.ploidy,
                data.num_alleles,
                data.phased,
            );
            let probs = decoder.read_probs(num_probs);
            result.push(probs);
        }
    }
    
    result
}

/// Extract probabilities for a specific sample from Layout 2 genotype data
pub fn extract_sample_probabilities(
    data: &GenotypeDataLayout2,
    sample_idx: usize,
) -> Option<Vec<f64>> {
    if sample_idx >= data.num_samples as usize {
        return None;
    }
    
    let mut decoder = ProbabilityDecoder::new(&data.probabilities, data.bits_per_prob);
    
    // Skip probabilities for samples before this one
    for i in 0..sample_idx {
        let sp = data.sample_ploidy[i];
        if !sp.missing {
            let num_probs = num_probs_for_sample(sp.ploidy, data.num_alleles, data.phased);
            for _ in 0..num_probs {
                decoder.read_prob()?;
            }
        }
    }
    
    // Read probabilities for this sample
    let sp = data.sample_ploidy[sample_idx];
    if sp.missing {
        return None;
    }
    
    let num_probs = num_probs_for_sample(sp.ploidy, data.num_alleles, data.phased);
    decoder.read_probs(num_probs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_probability_decoder_8bit() {
        // Test with 8-bit probabilities
        let data = vec![0x00, 0xFF, 0x80];
        let mut decoder = ProbabilityDecoder::new(&data, 8);
        
        assert_eq!(decoder.read_prob_value(), Some(0x00));
        assert_eq!(decoder.read_prob_value(), Some(0xFF));
        assert_eq!(decoder.read_prob_value(), Some(0x80));
        assert_eq!(decoder.read_prob_value(), None);
    }
    
    #[test]
    fn test_probability_decoder_4bit() {
        // Test with 4-bit probabilities
        // Data: 0xAB = 0b10101011
        // First 4 bits (LSB): 0b1011 = 11
        // Next 4 bits: 0b1010 = 10
        let data = vec![0xAB];
        let mut decoder = ProbabilityDecoder::new(&data, 4);
        
        assert_eq!(decoder.read_prob_value(), Some(0x0B));
        assert_eq!(decoder.read_prob_value(), Some(0x0A));
        assert_eq!(decoder.read_prob_value(), None);
    }
    
    #[test]
    fn test_probability_decoder_2bit() {
        // Test with 2-bit probabilities
        // Data: 0xE4 = 0b11100100
        // Reading LSB first in 2-bit chunks:
        // Bits 0-1: 00
        // Bits 2-3: 01
        // Bits 4-5: 10
        // Bits 6-7: 11
        let data = vec![0xE4];
        let mut decoder = ProbabilityDecoder::new(&data, 2);
        
        assert_eq!(decoder.read_prob_value(), Some(0b00));
        assert_eq!(decoder.read_prob_value(), Some(0b01));
        assert_eq!(decoder.read_prob_value(), Some(0b10));
        assert_eq!(decoder.read_prob_value(), Some(0b11));
        assert_eq!(decoder.read_prob_value(), None);
    }
    
    #[test]
    fn test_probability_decoder_scaled() {
        // Test scaling to [0, 1]
        let data = vec![0x00, 0xFF];
        let mut decoder = ProbabilityDecoder::new(&data, 8);
        
        assert!((decoder.read_prob().unwrap() - 0.0).abs() < 1e-10);
        assert!((decoder.read_prob().unwrap() - 1.0).abs() < 1e-10);
    }
    
    #[test]
    fn test_num_probs_for_sample() {
        // Diploid, biallelic, unphased: 2 probs (AA, AB; BB inferred)
        assert_eq!(num_probs_for_sample(2, 2, false), 2);
        
        // Diploid, biallelic, phased: 2 probs (one per haplotype, one per allele minus ref)
        assert_eq!(num_probs_for_sample(2, 2, true), 2);
        
        // Diploid, triallelic, unphased: 5 probs
        // Genotypes: AA, AB, BB, AC, BC, CC -> store 5, infer CC
        assert_eq!(num_probs_for_sample(2, 3, false), 5);
        
        // Triploid, biallelic, unphased: 3 probs (AAA, AAB, ABB; BBB inferred)
        assert_eq!(num_probs_for_sample(3, 2, false), 3);
    }
}

