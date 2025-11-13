//! Error types for the BGEN parser

use std::io;
use thiserror::Error;
use winnow::Partial;

/// Result type for BGEN operations
pub type Result<T> = std::result::Result<T, BgenError>;

/// Errors that can occur when reading BGEN files
#[derive(Debug, Error)]
pub enum BgenError {
    /// I/O error
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),

    /// Parse error
    #[error("Parse error: {0}")]
    Parse(String),

    /// Invalid magic number in header
    #[error("Invalid magic number (expected 'bgen' or zeros)")]
    InvalidMagicNumber,

    /// Unsupported layout version
    #[error("Unsupported layout version: {0}")]
    UnsupportedLayout(u32),

    /// Unsupported compression type
    #[error("Unsupported compression type: {0}")]
    UnsupportedCompression(u32),

    /// Decompression error
    #[error("Decompression error: {0}")]
    Decompression(String),

    /// Invalid data
    #[error("Invalid data: {0}")]
    InvalidData(String),

    /// UTF-8 error
    #[error("UTF-8 error: {0}")]
    Utf8(#[from] std::string::FromUtf8Error),
}

impl From<winnow::error::ParseError<&[u8], winnow::error::ContextError>> for BgenError {
    fn from(err: winnow::error::ParseError<&[u8], winnow::error::ContextError>) -> Self {
        BgenError::Parse(format!("{:?}", err))
    }
}

impl From<winnow::error::ParseError<Partial<&[u8]>, winnow::error::ContextError>> for BgenError {
    fn from(err: winnow::error::ParseError<Partial<&[u8]>, winnow::error::ContextError>) -> Self {
        BgenError::Parse(format!("{:?}", err))
    }
}

