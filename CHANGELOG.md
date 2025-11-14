# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Created project from [rust template](https://github.com/jdidion/rust-template).
- Used Cursor with Claude 4.5 to:
  - Generate code using the following prompt
  > Implement a Rust reader for the BGEN format in the bgen-lib folder. The format is described here https://www.chg.ox.ac.uk/\~gav/bgen_format/spec/latest.html . There is also a PDF with a table that describes the format here https://github.com/limix/bgen/blob/main/bgen-file-format.pdf. Use the winnow library to implement the parser.
  This resulted in the following:
    - Initial implementation of BGEN reader
    - Support for BGEN format v1.1, v1.2, and v1.3
    - Winnow-based parser for efficient and robust parsing
    - Support for Layout 1 and Layout 2 variant data blocks
    - Zlib and Zstd decompression support
    - `BgenReader` for reading BGEN files
    - Utility functions for extracting probabilities from packed bit representation
    - Comprehensive test suite with unit and integration tests
    - Documentation and examples
  - Add tests using the following prompts (see the [porting summary](PORTING_SUMMARY.md) for details):
  > This project is a BGEN parser writen in python: https://github.com/limix/bgen. It has tests in the `test` folder. Port those tests to rust in the bgen-lib project.
  > This project is a BGEN parser writen in python: https://github.com/jeremymcrae/bgen. It has tests in the `tests` folder. Clone the project to a temp directory and then port those tests to rust in the bgen-lib project.
  > This project is a BGEN parser writen in julia: https://github.com/OpenMendel/BGEN.jl. It has tests in the `test` folder. Clone the project to a temp directory and then port those tests to rust in the bgen-lib project.
  > This project is a BGEN parser writen in c++: https://enkre.net/cgi-bin/code/bgen/dir?ci=trunk. It has tests in the `test` folder. Clone the project to a temp directory and then port those tests to rust in the bgen-lib project.
