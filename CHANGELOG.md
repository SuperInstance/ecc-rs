## 0.2.1

- Licence: MIT, everywhere and only MIT.
- Visitor-facing README: install, latest release, version history.

# Changelog

## 0.2.0

Fixed:
- `crc16_ccitt`, `crc16_ibm` and `crc32` were bit-reversed, so they did not give the named CRCs.
- GF(2^8) used a polynomial for which 2 is not a generator. Long Reed-Solomon codes missed two-symbol errors. Only m = 3, 4 and 8 had a right field at all.
- Shortened Reed-Solomon codes rejected their own codewords.
- Reed-Solomon codes with an odd number of parity symbols wasted one.
- `viterbi_decode` could end in a state the encoder cannot end in, and failed to correct some two-bit errors.
- `LinearCode` called its own codewords invalid unless the generator was systematic.
- `LinearCode::from_parity_check` gave wrong codes for dependent rows, and lost `n` when only the zero word was left.
- `binomial` and the bounds overflowed for large arguments.

Changed:
- GF(2^8) products differ, and so do CRC results for the three polynomials above.
- Invalid Reed-Solomon sizes, wrong syndrome lengths, too much data for `CyclicCode::encode` and `encode_systematic` with a non-cyclic generator now panic.
- The unused `nalgebra` dependency is gone.
