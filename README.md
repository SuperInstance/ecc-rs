# ecc-rs

[![crates.io](https://img.shields.io/crates/v/ecc-codes)](https://crates.io/crates/ecc-codes)
[![license](https://img.shields.io/badge/license-MIT%2FApache--2.0-blue.svg)](./LICENSE)
[![docs](https://docs.rs/ecc-codes/badge.svg)](https://docs.rs/ecc-codes)

**Error-correcting codes in Rust. When your data has to survive the real world.**

Parity checks, Hamming codes, linear codes, cyclic codes, Reed-Solomon codes, convolutional codes with Viterbi decoding, CRC, and Shannon's noisy-channel coding theorem.

`serde` for serialization · GF(2) and GF(2ᵐ) arithmetic

---

## What This Does

When bits travel through a noisy channel, some flip. Error-correcting codes add structured redundancy so the receiver can detect *and fix* errors. This library walks the classical stack. Only Hamming codes and convolutional codes correct errors here; the others encode and detect.

- **Parity codes** — single-bit error detection
- **Hamming codes** — single-error correction (two errors are "corrected" to the wrong word)
- **Linear codes** — generator matrices, parity-check matrices, minimum distance, syndromes
- **Cyclic codes** — polynomial codes over GF(2), generator polynomials
- **Reed-Solomon codes** — encoding and error detection over GF(2ᵐ), no decoder
- **Convolutional codes** — trellis-based encoding with Viterbi (maximum-likelihood) decoding
- **CRC** — cyclic redundancy checks for error detection
- **Shannon's theorem** — theoretical bounds: channel capacity, entropy, Hamming bound, Singleton bound

---

## Key Idea

Shannon proved in 1948 that reliable communication over a noisy channel is possible as long as your transmission rate is below the channel capacity C. This library makes that promise concrete: you pick a code, encode your data, and, for the codes that have a decoder, it recovers the original message as long as the errors are few enough.

The hierarchy of codes mirrors a pedagogical journey:

```
Parity → Hamming → Linear → Cyclic → Reed-Solomon → Convolutional
                                          ↕
                                    Shannon's bounds
```

Each level adds something: parity detects, Hamming corrects, linear codes generalize, cyclic codes add algebraic structure, Reed-Solomon works on whole symbols, and convolutional codes handle streams.

---

## Install

```bash
cargo add ecc-codes@0.2.1
```

## Quick Start

```rust
use ecc_codes::{crc, hamming, parity, shannon};

// 1. Parity check
let data = vec![1, 0, 1, 1, 0, 1, 0];
let parity_bit = parity::even_parity(&data);
assert_eq!(parity_bit, 0); // even number of 1s

// 2. Hamming(7,4) — encode and correct
let code = hamming::HammingCode::new(3); // r=3 parity bits → (7,4) code
let mut received = code.encode(&[1, 0, 1, 1]);
received[3] ^= 1; // one bit flipped
assert_eq!(code.decode_to_data(&received), vec![1, 0, 1, 1]); // error corrected!

// 3. CRC check
let mut message = vec![1, 0, 1, 1, 0, 0, 1, 0];
let polynomial = crc::polynomials::crc8();
let checksum = crc::compute_crc(&message, &polynomial);
message.extend(checksum);
assert!(crc::verify_crc(&message, &polynomial));

// 4. Shannon's channel capacity
let capacity = shannon::bsc_capacity(0.01); // BSC with p=0.01
println!("BSC capacity: {:.4} bits/use", capacity);
```

---

## API Reference

### `parity` — Parity Codes

| Function | Description |
|----------|-------------|
| `even_parity(bits)` | Compute even parity bit |
| `odd_parity(bits)` | Compute odd parity bit |
| `check_even_parity(bits)` | Verify even parity of word (including parity bit) |
| `single_parity_check_matrix(n)` | Construct an (n, n−1) parity-check matrix |

### `hamming` — Hamming Codes

| Type/Method | Description |
|-------------|-------------|
| `HammingCode::new(r)` | Create a Hamming code with `r` parity bits → (2ʳ−1, 2ʳ−r−1) code |
| `encode(data)` | Encode a data word |
| `decode(received)` | Correct up to 1 error; returns the codeword and the position |
| `decode_to_data(received)` | The same, returning the data bits |
| `syndrome(received)` | Compute the syndrome vector |
| `generator_matrix()` | Get the generator matrix G |
| `parity_check_matrix()` | Get the parity-check matrix H |

### `linear` — Linear Codes

| Type/Method | Description |
|-------------|-------------|
| `LinearCode::new(generator)` | Define a code by its generator matrix rows |
| `LinearCode::from_parity_check(h)` | Define a code by its parity-check matrix |
| `encode(data)` | Linear encoding: c = d·G |
| `syndrome(received)`, `is_valid(received)` | Detect errors. There is no correcting decoder |
| `parity_check_matrix()` | Compute H from G |
| `minimum_distance()` | Compute d_min (tries all 2ᵏ words; rows of G must be independent) |

### `cyclic` — Cyclic Codes

| Type/Method | Description |
|-------------|-------------|
| `BinaryPolynomial` | Polynomial over GF(2) with arithmetic |
| `CyclicCode::new(generator, n)` | Define a cyclic code by generator polynomial and length |
| `encode(data)` | c(x) = d(x)·g(x) |
| `encode_systematic(data)` | Data followed by parity; g(x) must divide xⁿ − 1 |
| `syndrome(received)`, `is_valid(received)` | Detect errors. There is no correcting decoder |

### `reed_solomon` — Reed-Solomon Codes

| Type/Method | Description |
|-------------|-------------|
| `GFElement` | Element of GF(2ᵐ), 2 ≤ m ≤ 15 |
| `ReedSolomonCode::new(m, n, k)` | RS code: n symbols, k data symbols, n ≤ 2ᵐ − 1 |
| `encode(data)` | Data followed by n − k parity symbols |
| `syndromes(received)`, `is_valid(received)` | Notices any n − k or fewer wrong symbols. There is no correcting decoder |

### `convolutional` — Convolutional Codes + Viterbi

| Type/Method | Description |
|-------------|-------------|
| `ConvolutionalCode::new(constraint_length, generators)` | Define a code by its generator polynomials |
| `encode(bits)` | Encode a bit stream |
| `viterbi_decode(received)` | Maximum-likelihood decoding of what `encode` produced (hard decisions) |

### `crc` — Cyclic Redundancy Check

| Function | Description |
|----------|-------------|
| `compute_crc(data, polynomial)` | Compute CRC checksum via polynomial long division |
| `verify_crc(data_with_crc, polynomial)` | Verify CRC (remainder should be zero) |

### `shannon` — Information-Theoretic Bounds

| Function | Description |
|----------|-------------|
| `binary_entropy(p)` | H(p) = −p log₂ p − (1−p) log₂(1−p) |
| `bsc_capacity(p)` | C = 1 − H(p) for a binary symmetric channel |
| `hamming_bound(n, d, q, words)` | Whether the sphere-packing bound allows such a code |
| `singleton_bound(n, k)` | d ≤ n − k + 1 |
| `gilbert_varshamov_bound(n, d, k)` | Whether a linear [n, k] code with distance d surely exists |

---

## How It Works

### Encoding Pipeline

1. **Input**: a vector of data bits/symbols
2. **Choose a code**: based on your error model (random → Hamming/linear, burst → Reed-Solomon, streaming → convolutional)
3. **Encode**: add redundant bits via the code's generator matrix or polynomial
4. **Transmit**: send the codeword through the channel
5. **Receive**: get a possibly-corrupted word
6. **Decode**: syndrome-based correction (Hamming), detection (other block codes) or Viterbi traceback (convolutional)

### Decoding Strategies

| Code | What the decoder does | Complexity |
|------|-------------------|------------|
| Hamming | Syndrome gives the error position | O(r·n) |
| Linear, cyclic, Reed-Solomon | Detection only | — |
| Convolutional | Viterbi (dynamic programming on trellis) | O(n · 2ᴷ) |

### GF(2) and GF(2ᵐ) Arithmetic

All binary codes operate over GF(2) — the field {0, 1} with XOR addition and AND multiplication. Reed-Solomon codes operate over extension fields GF(2ᵐ), where elements are polynomials modulo a primitive polynomial (x⁸ + x⁴ + x³ + x² + 1 for GF(2⁸), not the AES one). The library implements full field arithmetic (add, multiply, inverse) for both.

---

## The Math

### Hamming Distance

The **Hamming distance** d(x, y) between two codewords is the number of positions where they differ. A code's **minimum distance** d_min determines its error-correction capability:

> Can correct up to ⌊(d_min − 1)/2⌋ errors
> Can detect up to d_min − 1 errors

### Linear Codes

A linear [n, k, d] code over GF(2) is a k-dimensional subspace of GF(2)ⁿ. It has:

- **Generator matrix** G (k × n): every codeword is c = d·G
- **Parity-check matrix** H ((n−k) × n): every codeword satisfies c·Hᵀ = 0
- **Syndrome** s = r·Hᵀ: s = 0 means no error, s ≠ 0 identifies the error pattern

### Reed-Solomon Codes

An RS(n, k) code over GF(2ᵐ) encodes k data symbols into n codeword symbols as the remainder of a polynomial division. It achieves the **Singleton bound** with equality: d_min = n − k + 1. This makes it a **Maximum Distance Separable (MDS)** code — the best possible for given n, k.

### Convolutional Codes

Unlike block codes, convolutional codes encode a continuous stream. A rate 1/r code with constraint length K processes one input bit at a time, producing r output bits based on the current bit and K−1 previous bits (the encoder state). The Viterbi algorithm finds the most likely input sequence by finding the shortest path through the **trellis diagram**.

### Shannon's Noisy-Channel Coding Theorem

For a discrete memoryless channel with capacity C:

> For any rate R < C, there exists a code of rate R with arbitrarily low error probability.
> For any rate R > C, the error probability is bounded away from zero.

The capacity of a binary symmetric channel with crossover probability p:

> C = 1 − H(p) = 1 + p log₂ p + (1−p) log₂(1−p)

---

## License

MIT OR Apache-2.0

**Latest release:** [0.2.1](https://docs.rs/ecc-codes/0.2.1) · [source](https://github.com/SuperInstance/ecc-rs) · [changelog](https://github.com/SuperInstance/ecc-rs/blob/main/CHANGELOG.md)

## Version history

| Version | Released | What changed |
|---|---|---|
| 0.2.1 | 2026-12-25 | Licence: MIT, everywhere and only MIT. Visitor-facing README. |
| 0.1.0 | 2026-06-02 | See the changelog. |
