//! Decompression utilities for BGEN format

use crate::error::{BgenError, Result};
use crate::types::Compression;
use flate2::read::ZlibDecoder;
use std::io::Read;

/// Decompress data according to the specified compression type
pub fn decompress(data: &[u8], compression: Compression, expected_size: usize) -> Result<Vec<u8>> {
    match compression {
        Compression::None => Ok(data.to_vec()),
        Compression::Zlib => decompress_zlib(data, expected_size),
        Compression::Zstd => decompress_zstd(data, expected_size),
    }
}

/// Decompress zlib-compressed data
fn decompress_zlib(data: &[u8], expected_size: usize) -> Result<Vec<u8>> {
    let mut decoder = ZlibDecoder::new(data);
    let mut result = Vec::with_capacity(expected_size);
    decoder
        .read_to_end(&mut result)
        .map_err(|e| BgenError::Decompression(format!("Zlib decompression failed: {}", e)))?;
    
    if result.len() != expected_size {
        return Err(BgenError::Decompression(format!(
            "Decompressed size mismatch: expected {}, got {}",
            expected_size,
            result.len()
        )));
    }
    
    Ok(result)
}

/// Decompress zstd-compressed data
fn decompress_zstd(data: &[u8], expected_size: usize) -> Result<Vec<u8>> {
    let result = zstd::decode_all(data)
        .map_err(|e| BgenError::Decompression(format!("Zstd decompression failed: {}", e)))?;
    
    if result.len() != expected_size {
        return Err(BgenError::Decompression(format!(
            "Decompressed size mismatch: expected {}, got {}",
            expected_size,
            result.len()
        )));
    }
    
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decompress_none() {
        let data = vec![1, 2, 3, 4, 5];
        let result = decompress(&data, Compression::None, 5).unwrap();
        assert_eq!(result, data);
    }

    #[test]
    fn test_decompress_zlib() {
        // "test" compressed with zlib
        let compressed = vec![
            0x78, 0x9c, 0x2b, 0x49, 0x2d, 0x2e, 0x01, 0x00, 0x04, 0x5d, 0x01, 0xc1,
        ];
        let result = decompress(&compressed, Compression::Zlib, 4).unwrap();
        assert_eq!(result, b"test");
    }
}

