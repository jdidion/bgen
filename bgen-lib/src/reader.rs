//! High-level API for reading BGEN files

use crate::error::{BgenError, Result};
use crate::types::{
    Compression, GenotypeData, Header, Layout, SampleIdentifiers, Variant, VariantIdentifier,
};
use crate::{decompression, parser};
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;
use winnow::{Parser, Partial};

/// A reader for BGEN files
pub struct BgenReader<R: Read + Seek> {
    reader: BufReader<R>,
    header: Header,
    sample_identifiers: Option<SampleIdentifiers>,
    /// Offset in the file where variant data blocks start
    variant_data_offset: u64,
    /// Current variant index
    current_variant: usize,
    /// Total size of the underlying stream, in bytes. Used to reject
    /// file-supplied field lengths that exceed what the file can hold before
    /// allocating a buffer for them (guards against unbounded allocation /
    /// denial of service from corrupt or hostile files).
    stream_len: u64,
}

/// Read a length-prefixed byte buffer, rejecting a declared length that cannot
/// fit in the remaining stream before allocating. This bounds allocation by the
/// real file size so a corrupt field cannot request a multi-gigabyte buffer.
fn read_bounded<R: Read + Seek>(
    reader: &mut BufReader<R>,
    len: usize,
    stream_len: u64,
    what: &str,
) -> Result<Vec<u8>> {
    let pos = reader.stream_position()?;
    let remaining = stream_len.saturating_sub(pos);
    if len as u64 > remaining {
        return Err(BgenError::InvalidData(format!(
            "declared {what} length {len} exceeds {remaining} bytes remaining in the file (corrupt or truncated input)"
        )));
    }
    let mut buf = vec![0u8; len];
    reader.read_exact(&mut buf)?;
    Ok(buf)
}

impl BgenReader<File> {
    /// Open a BGEN file from a path
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path)?;
        Self::new(file)
    }
}

impl<R: Read + Seek> BgenReader<R> {
    /// Create a new BGEN reader from a Read + Seek object
    pub fn new(reader: R) -> Result<Self> {
        let mut buf_reader = BufReader::new(reader);

        // Determine the total stream length so variant reads can bounds-check
        // file-supplied field lengths before allocating.
        let stream_len = buf_reader.seek(SeekFrom::End(0))?;
        buf_reader.seek(SeekFrom::Start(0))?;

        // Read the offset (first 4 bytes)
        let mut offset_bytes = [0u8; 4];
        buf_reader.read_exact(&mut offset_bytes)?;
        let mut offset_input = Partial::new(offset_bytes.as_slice());
        let offset = parser::parse_offset(&mut offset_input)
            .map_err(|e| BgenError::Parse(format!("Failed to parse offset: {:?}", e)))?;

        // Read header
        // First, read header length to know how much to read
        let mut header_len_bytes = [0u8; 4];
        buf_reader.read_exact(&mut header_len_bytes)?;
        let header_length = u32::from_le_bytes(header_len_bytes);

        // Read the rest of the header
        let mut header_bytes = vec![0u8; header_length as usize];
        // Copy the header length bytes we already read
        header_bytes[0..4].copy_from_slice(&header_len_bytes);
        buf_reader.read_exact(&mut header_bytes[4..])?;

        let mut header_input = Partial::new(header_bytes.as_slice());
        let mut header = parser::parse_header(&mut header_input)
            .map_err(|e| BgenError::Parse(format!("Failed to parse header: {:?}", e)))?;
        header.offset = offset;

        // Validate magic number
        if &header.magic != b"bgen" && header.magic != [0, 0, 0, 0] {
            return Err(BgenError::InvalidMagicNumber);
        }

        // Read sample identifiers if present
        let sample_identifiers = if header.has_sample_identifiers {
            // Read sample identifier block length
            let mut si_len_bytes = [0u8; 4];
            buf_reader.read_exact(&mut si_len_bytes)?;
            let si_length = u32::from_le_bytes(si_len_bytes);

            // Read the entire sample identifier block
            let mut si_bytes = vec![0u8; si_length as usize];
            si_bytes[0..4].copy_from_slice(&si_len_bytes);
            buf_reader.read_exact(&mut si_bytes[4..])?;

            let mut si_input = Partial::new(si_bytes.as_slice());
            Some(parser::parse_sample_identifiers(&mut si_input, header.num_samples).map_err(
                |e| BgenError::Parse(format!("Failed to parse sample identifiers: {:?}", e)),
            )?)
        } else {
            None
        };

        // Calculate where variant data starts (byte 4 + offset)
        let variant_data_offset = 4 + offset as u64;

        // Seek to the start of variant data
        buf_reader.seek(SeekFrom::Start(variant_data_offset))?;

        Ok(Self {
            reader: buf_reader,
            header,
            sample_identifiers,
            variant_data_offset,
            current_variant: 0,
            stream_len,
        })
    }

    /// Get the header
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Get the sample identifiers (if available)
    pub fn sample_identifiers(&self) -> Option<&SampleIdentifiers> {
        self.sample_identifiers.as_ref()
    }

    /// Get the number of variants in the file
    pub fn num_variants(&self) -> u32 {
        self.header.num_variants
    }

    /// Get the number of samples in the file
    pub fn num_samples(&self) -> u32 {
        self.header.num_samples
    }

    /// Get the current variant index
    pub fn current_variant_index(&self) -> usize {
        self.current_variant
    }

    /// Read the next variant
    pub fn read_variant(&mut self) -> Result<Option<Variant>> {
        if self.current_variant >= self.header.num_variants as usize {
            return Ok(None);
        }

        // We need to read the entire variant data block
        // Layout 1 (v1.1): variant blocks start with num_samples (4 bytes)
        // Layout 2 (v1.2): variant blocks do NOT start with num_samples

        if self.header.layout == Layout::V1 {
            // Read and validate num_samples for Layout 1
            let mut num_samples_bytes = [0u8; 4];
            self.reader.read_exact(&mut num_samples_bytes)?;
            let _num_samples = u32::from_le_bytes(num_samples_bytes);
            // Could validate that _num_samples == self.header.num_samples
        }

        // Read variant ID length (2 bytes) and ID
        let mut id_len_bytes = [0u8; 2];
        self.reader.read_exact(&mut id_len_bytes)?;
        let id_len = u16::from_le_bytes(id_len_bytes) as usize;
        let id_bytes = read_bounded(&mut self.reader, id_len, self.stream_len, "variant id")?;

        // Read rsid length (2 bytes) and rsid
        let mut rsid_len_bytes = [0u8; 2];
        self.reader.read_exact(&mut rsid_len_bytes)?;
        let rsid_len = u16::from_le_bytes(rsid_len_bytes) as usize;
        let rsid_bytes = read_bounded(&mut self.reader, rsid_len, self.stream_len, "rsid")?;

        // Read chromosome length (2 bytes) and chromosome
        let mut chr_len_bytes = [0u8; 2];
        self.reader.read_exact(&mut chr_len_bytes)?;
        let chr_len = u16::from_le_bytes(chr_len_bytes) as usize;
        let chr_bytes = read_bounded(&mut self.reader, chr_len, self.stream_len, "chromosome")?;

        // Read position (4 bytes)
        let mut pos_bytes = [0u8; 4];
        self.reader.read_exact(&mut pos_bytes)?;

        // Read number of alleles (2 bytes for Layout 2, implicit 2 for Layout 1)
        let num_alleles = match self.header.layout {
            Layout::V1 => 2u16,
            Layout::V2 => {
                let mut allele_count_bytes = [0u8; 2];
                self.reader.read_exact(&mut allele_count_bytes)?;
                u16::from_le_bytes(allele_count_bytes)
            }
        };

        // Read alleles
        let mut alleles = Vec::new();
        for _ in 0..num_alleles {
            let mut allele_len_bytes = [0u8; 4];
            self.reader.read_exact(&mut allele_len_bytes)?;
            let allele_len = u32::from_le_bytes(allele_len_bytes) as usize;
            let allele_bytes =
                read_bounded(&mut self.reader, allele_len, self.stream_len, "allele")?;
            alleles.push(String::from_utf8(allele_bytes)?);
        }

        // Read genotype data length
        let mut geno_len_bytes = [0u8; 4];
        self.reader.read_exact(&mut geno_len_bytes)?;
        let geno_total_length = u32::from_le_bytes(geno_len_bytes);

        // Read the genotype data
        let geno_data = read_bounded(
            &mut self.reader,
            geno_total_length as usize,
            self.stream_len,
            "genotype block",
        )?;

        // Now parse the genotype data
        let mut geno_input = Partial::new(geno_data.as_slice());

        // Check if compressed
        let genotype_data = if self.header.compression != Compression::None {
            // Layout 2: First 4 bytes are uncompressed length
            // Layout 1: No uncompressed length field, entire block is compressed data

            let (compressed_data, uncompressed_length) = match self.header.layout {
                Layout::V2 => {
                    // First 4 bytes are the uncompressed length; the rest is the
                    // compressed block. Guard against a declared length < 4, which
                    // would otherwise panic on the &geno_data[4..] slice.
                    if geno_data.len() < 4 {
                        return Err(BgenError::InvalidData(format!(
                            "Layout 2 compressed genotype block too short: {} bytes (need at least 4 for the uncompressed-length prefix)",
                            geno_data.len()
                        )));
                    }
                    let mut uncomp_len_input = geno_input;
                    let uncomp_len: u32 = winnow::binary::le_u32
                        .parse_next(&mut uncomp_len_input)
                        .map_err(|e: winnow::error::ErrMode<winnow::error::ContextError>| {
                            BgenError::Parse(format!(
                                "Failed to parse uncompressed length: {:?}",
                                e
                            ))
                        })?;
                    (&geno_data[4..], uncomp_len as usize)
                }
                Layout::V1 => {
                    // For Layout 1: entire block is compressed, uncompressed size = num_samples * 6 bytes
                    let uncomp_len = self.header.num_samples as usize * 6;
                    (&geno_data[..], uncomp_len)
                }
            };

            // Decompress
            let decompressed = decompression::decompress(
                compressed_data,
                self.header.compression,
                uncompressed_length,
            )?;

            // Parse decompressed data
            let mut decomp_input = Partial::new(decompressed.as_slice());
            match self.header.layout {
                Layout::V1 => {
                    let geno =
                        parser::parse_genotype_layout1(&mut decomp_input, self.header.num_samples)
                            .map_err(|e| {
                                BgenError::Parse(format!("Failed to parse genotype data: {:?}", e))
                            })?;
                    GenotypeData::Layout1(geno)
                }
                Layout::V2 => {
                    let geno = parser::parse_genotype_layout2(&mut decomp_input).map_err(|e| {
                        BgenError::Parse(format!("Failed to parse genotype data: {:?}", e))
                    })?;
                    GenotypeData::Layout2(geno)
                }
            }
        } else {
            // Not compressed, parse directly
            match self.header.layout {
                Layout::V1 => {
                    let geno =
                        parser::parse_genotype_layout1(&mut geno_input, self.header.num_samples)
                            .map_err(|e| {
                                BgenError::Parse(format!("Failed to parse genotype data: {:?}", e))
                            })?;
                    GenotypeData::Layout1(geno)
                }
                Layout::V2 => {
                    let geno = parser::parse_genotype_layout2(&mut geno_input).map_err(|e| {
                        BgenError::Parse(format!("Failed to parse genotype data: {:?}", e))
                    })?;
                    GenotypeData::Layout2(geno)
                }
            }
        };

        let variant = Variant {
            identifier: VariantIdentifier {
                id: String::from_utf8(id_bytes)?,
                rsid: String::from_utf8(rsid_bytes)?,
                chromosome: String::from_utf8(chr_bytes)?,
                position: u32::from_le_bytes(pos_bytes),
                alleles,
            },
            genotype_data,
        };

        self.current_variant += 1;
        Ok(Some(variant))
    }

    /// Reset to the beginning of the variant data
    pub fn reset(&mut self) -> Result<()> {
        self.reader.seek(SeekFrom::Start(self.variant_data_offset))?;
        self.current_variant = 0;
        Ok(())
    }

    /// Get an iterator over all variants
    pub fn variants(&mut self) -> VariantIterator<'_, R> {
        VariantIterator { reader: self }
    }
}

/// Iterator over variants in a BGEN file
pub struct VariantIterator<'a, R: Read + Seek> {
    reader: &'a mut BgenReader<R>,
}

impl<'a, R: Read + Seek> Iterator for VariantIterator<'a, R> {
    type Item = Result<Variant>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.reader.read_variant() {
            Ok(Some(variant)) => Some(Ok(variant)),
            Ok(None) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_basic_reader_creation() {
        // This is a minimal test - in practice you'd need a real BGEN file
        // Create a minimal BGEN-like structure for testing
        let mut data = Vec::new();

        // Offset (4 bytes) - 20 bytes (header starts after first 4 bytes)
        data.extend_from_slice(&20u32.to_le_bytes());

        // Header (20 bytes minimum)
        data.extend_from_slice(&20u32.to_le_bytes()); // header length
        data.extend_from_slice(&0u32.to_le_bytes()); // num variants
        data.extend_from_slice(&0u32.to_le_bytes()); // num samples
        data.extend_from_slice(b"bgen"); // magic
                                         // Flags: Layout 1 (bit 2 = 1), no compression, no sample IDs
        data.extend_from_slice(&(1u32 << 2).to_le_bytes());

        let cursor = Cursor::new(data);
        let result = BgenReader::new(cursor);

        if let Err(ref e) = result {
            eprintln!("Error creating reader: {:?}", e);
        }

        assert!(result.is_ok());
        let reader = result.unwrap();
        assert_eq!(reader.num_variants(), 0);
        assert_eq!(reader.num_samples(), 0);
    }
}
