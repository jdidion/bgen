# bgen

A Rust library for reading BGEN format files.

## Overview

This library implements a parser for the BGEN format (v1.1, v1.2, and v1.3) as specified at https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html

BGEN is a compressed binary format for storing genotype and imputed genotype data, commonly used in genetics research.

## Features

- **Winnow-based parsing**: Uses the winnow parser combinator library for robust and efficient parsing
- **Support for multiple BGEN versions**: Handles Layout 1 (v1.1) and Layout 2 (v1.2+) formats
- **Compression support**: Supports zlib and zstd compression
- **Flexible data access**: Read variants sequentially or iterate over all variants
- **Probability extraction**: Utilities for extracting and interpreting probability data

## Usage

Add this to your `Cargo.toml`:

```toml
[dependencies]
bgen = "0.1.0"
```

### Basic Example

```rust
use bgen::BgenReader;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Open a BGEN file
    let mut reader = BgenReader::from_path("example.bgen")?;
    
    // Access header information
    println!("Number of samples: {}", reader.num_samples());
    println!("Number of variants: {}", reader.num_variants());
    
    // Read sample identifiers (if available)
    if let Some(sample_ids) = reader.sample_identifiers() {
        println!("First sample: {}", sample_ids.identifiers[0]);
    }
    
    // Iterate over variants
    for variant_result in reader.variants() {
        let variant = variant_result?;
        println!("Variant: {} at {}:{}", 
            variant.identifier.rsid,
            variant.identifier.chromosome,
            variant.identifier.position
        );
    }
    
    Ok(())
}
```

### Extracting Probabilities

```rust
use bgen::{BgenReader, GenotypeData, extract_layout2_probabilities};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut reader = BgenReader::from_path("example.bgen")?;
    
    if let Some(variant) = reader.read_variant()? {
        match &variant.genotype_data {
            GenotypeData::Layout2(geno) => {
                // Extract probabilities for all samples
                let all_probs = extract_layout2_probabilities(geno);
                
                // Process each sample's probabilities
                for (i, probs_opt) in all_probs.iter().enumerate() {
                    if let Some(probs) = probs_opt {
                        println!("Sample {}: {:?}", i, probs);
                    } else {
                        println!("Sample {}: missing data", i);
                    }
                }
            }
            GenotypeData::Layout1(geno) => {
                // Handle Layout 1 data
                println!("Layout 1 variant with {} bytes of probability data", 
                    geno.probabilities.len());
            }
        }
    }
    
    Ok(())
}
```

### Custom Probability Decoding

For fine-grained control over probability extraction:

```rust
use bgen::{ProbabilityDecoder, GenotypeData};

fn process_variant(variant: &bgen::Variant) {
    if let GenotypeData::Layout2(geno) = &variant.genotype_data {
        let mut decoder = ProbabilityDecoder::new(
            &geno.probabilities, 
            geno.bits_per_prob
        );
        
        // Read individual probabilities
        while let Some(prob) = decoder.read_prob() {
            println!("Probability: {}", prob);
        }
    }
}
```

## Data Structures

### Header

Contains metadata about the BGEN file:
- `num_variants`: Number of variants in the file
- `num_samples`: Number of samples
- `compression`: Compression type (None, Zlib, or Zstd)
- `layout`: Layout version (V1 or V2)
- `has_sample_identifiers`: Whether sample IDs are stored

### Variant

Represents a genetic variant with:
- `identifier`: Variant ID, RS ID, chromosome, position, and alleles
- `genotype_data`: Probability data (either Layout1 or Layout2)

### GenotypeDataLayout2

Layout 2 genotype data with:
- `num_samples`, `num_alleles`: Basic dimensions
- `min_ploidy`, `max_ploidy`: Ploidy range
- `sample_ploidy`: Per-sample ploidy and missingness information
- `phased`: Whether data is phased
- `bits_per_prob`: Precision of probabilities
- `probabilities`: Packed probability data

## Compression Support

The library automatically handles decompression of:
- **Zlib** (DEFLATE algorithm)
- **Zstd** (Zstandard algorithm)

No additional configuration is needed - compression is detected from the file header.

## Performance Considerations

- Use the iterator interface for streaming large files
- Probabilities are stored in a packed bit format - use the provided decoders for efficient extraction
- The library uses buffered I/O for efficient file reading

## Limitations

- This is a read-only library - writing BGEN files is not supported
- Layout 0 (legacy format) is not supported

## License

MIT

## References

- [BGEN Format Specification](https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html)
- [Winnow Parser Combinator Library](https://github.com/winnow-rs/winnow)

