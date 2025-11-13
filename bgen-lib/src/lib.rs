#![deny(unsafe_code)]

//! A Rust library for reading BGEN format files.
//!
//! This library implements a parser for the BGEN format (v1.1, v1.2, and v1.3)
//! as specified at <https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html>

use winnow::binary::{le_u16, le_u32};
use winnow::error::ErrMode;
use winnow::token::take;
use winnow::{Parser, Partial};

pub mod error;
pub mod types;
pub mod decompression;
pub mod parser;
pub mod reader;
pub mod probabilities;

pub use error::{BgenError, Result};
pub use types::*;
pub use reader::BgenReader;
pub use probabilities::{ProbabilityDecoder, extract_layout2_probabilities, extract_sample_probabilities};

/// Parse a length-prefixed string (2-byte length prefix)
fn parse_string_2(input: &mut Partial<&[u8]>) -> std::result::Result<String, ErrMode<winnow::error::ContextError>> {
    let len = le_u16.parse_next(input)? as usize;
    let bytes = take(len).parse_next(input)?;
    String::from_utf8(bytes.to_vec())
        .map_err(|_| ErrMode::Cut(winnow::error::ContextError::new()))
}

/// Parse a length-prefixed string (4-byte length prefix)
fn parse_string_4(input: &mut Partial<&[u8]>) -> std::result::Result<String, ErrMode<winnow::error::ContextError>> {
    let len = le_u32.parse_next(input)? as usize;
    let bytes = take(len).parse_next(input)?;
    String::from_utf8(bytes.to_vec())
        .map_err(|_| ErrMode::Cut(winnow::error::ContextError::new()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_string_2() {
        let data = vec![0x05, 0x00, b'H', b'e', b'l', b'l', b'o'];
        let mut input = Partial::new(data.as_slice());
        let result = parse_string_2(&mut input).unwrap();
        assert_eq!(result, "Hello");
    }

    #[test]
    fn test_parse_string_4() {
        let data = vec![0x05, 0x00, 0x00, 0x00, b'H', b'e', b'l', b'l', b'o'];
        let mut input = Partial::new(data.as_slice());
        let result = parse_string_4(&mut input).unwrap();
        assert_eq!(result, "Hello");
    }
}
