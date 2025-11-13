//! Data structures for BGEN format

/// Compression types for BGEN variant data blocks
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    /// No compression
    None = 0,
    /// Zlib compression
    Zlib = 1,
    /// Zstandard compression
    Zstd = 2,
}

impl Compression {
    /// Create a Compression from a u32 value
    pub fn from_u32(value: u32) -> Option<Self> {
        match value {
            0 => Some(Compression::None),
            1 => Some(Compression::Zlib),
            2 => Some(Compression::Zstd),
            _ => None,
        }
    }
}

/// Layout version for BGEN variant data blocks
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Layout {
    /// Layout 1 (v1.1 format)
    V1 = 1,
    /// Layout 2 (v1.2+ format) - recommended
    V2 = 2,
}

impl Layout {
    /// Create a Layout from a u32 value
    pub fn from_u32(value: u32) -> Option<Self> {
        match value {
            1 => Some(Layout::V1),
            2 => Some(Layout::V2),
            _ => None,
        }
    }
}

/// BGEN file header
#[derive(Debug, Clone)]
pub struct Header {
    /// Offset to the first variant data block (relative to byte 5)
    pub offset: u32,
    /// Length of the header block in bytes
    pub header_length: u32,
    /// Number of variant data blocks in the file
    pub num_variants: u32,
    /// Number of samples in the file
    pub num_samples: u32,
    /// Magic number (should be "bgen" or all zeros for backwards compatibility)
    pub magic: [u8; 4],
    /// Free data area (can contain identifying information)
    pub free_data: Vec<u8>,
    /// Compression type for variant data blocks
    pub compression: Compression,
    /// Layout version
    pub layout: Layout,
    /// Whether sample identifiers are stored in the file
    pub has_sample_identifiers: bool,
}

/// Sample identifiers
#[derive(Debug, Clone)]
pub struct SampleIdentifiers {
    /// List of sample identifiers
    pub identifiers: Vec<String>,
}

/// Variant identifying data
#[derive(Debug, Clone)]
pub struct VariantIdentifier {
    /// Variant ID
    pub id: String,
    /// RS ID
    pub rsid: String,
    /// Chromosome
    pub chromosome: String,
    /// Position
    pub position: u32,
    /// Alleles
    pub alleles: Vec<String>,
}

/// Per-sample ploidy and missingness information
#[derive(Debug, Clone, Copy)]
pub struct SamplePloidy {
    /// Ploidy (0-63)
    pub ploidy: u8,
    /// Whether data is missing for this sample
    pub missing: bool,
}

impl SamplePloidy {
    /// Parse from a byte
    pub fn from_byte(byte: u8) -> Self {
        Self {
            ploidy: byte & 0x3F,  // Lower 6 bits
            missing: (byte & 0x80) != 0,  // Most significant bit
        }
    }
}

/// Genotype data for Layout 2
#[derive(Debug, Clone)]
pub struct GenotypeDataLayout2 {
    /// Number of samples
    pub num_samples: u32,
    /// Number of alleles
    pub num_alleles: u16,
    /// Minimum ploidy
    pub min_ploidy: u8,
    /// Maximum ploidy
    pub max_ploidy: u8,
    /// Per-sample ploidy and missingness
    pub sample_ploidy: Vec<SamplePloidy>,
    /// Whether data is phased
    pub phased: bool,
    /// Number of bits per probability
    pub bits_per_prob: u8,
    /// Raw probability data (packed bits)
    pub probabilities: Vec<u8>,
}

/// Genotype data for Layout 1
#[derive(Debug, Clone)]
pub struct GenotypeDataLayout1 {
    /// Number of samples
    pub num_samples: u32,
    /// Number of alleles
    pub num_alleles: u16,
    /// Minimum ploidy (always 2 for Layout 1)
    pub min_ploidy: u8,
    /// Maximum ploidy (always 2 for Layout 1)
    pub max_ploidy: u8,
    /// Raw probability data (uncompressed)
    pub probabilities: Vec<u8>,
}

/// Genotype data (either Layout 1 or Layout 2)
#[derive(Debug, Clone)]
pub enum GenotypeData {
    /// Layout 1 genotype data
    Layout1(GenotypeDataLayout1),
    /// Layout 2 genotype data
    Layout2(GenotypeDataLayout2),
}

/// A variant data block
#[derive(Debug, Clone)]
pub struct Variant {
    /// Variant identifying information
    pub identifier: VariantIdentifier,
    /// Genotype probability data
    pub genotype_data: GenotypeData,
}

