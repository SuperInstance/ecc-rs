//! Every error pattern on small codes, and checks against published values.

use ecc_codes::convolutional::ConvolutionalCode;
use ecc_codes::crc::{bytes_to_bits, compute_crc, polynomials};
use ecc_codes::cyclic::{BinaryPolynomial, CyclicCode};
use ecc_codes::hamming::HammingCode;
use ecc_codes::linear::LinearCode;
use ecc_codes::reed_solomon::ReedSolomonCode;
use ecc_codes::{shannon, GFElement};

fn bits(value: usize, len: usize) -> Vec<u8> {
    (0..len).map(|i| ((value >> i) & 1) as u8).collect()
}

fn crc_of_check_string(poly: &[u8]) -> u64 {
    compute_crc(&bytes_to_bits(b"123456789"), poly)
        .iter()
        .fold(0, |a, &b| (a << 1) | u64::from(b))
}

#[test]
fn crc_polynomials_give_the_published_check_values() {
    // CRC-8/SMBUS, CRC-16/XMODEM, CRC-16/UMTS, and CRC-32/CKSUM before its
    // final complement.
    assert_eq!(crc_of_check_string(&polynomials::crc8()), 0xF4);
    assert_eq!(crc_of_check_string(&polynomials::crc16_ccitt()), 0x31C3);
    assert_eq!(crc_of_check_string(&polynomials::crc16_ibm()), 0xFEE8);
    assert_eq!(crc_of_check_string(&polynomials::crc32()), 0x89A1_897F);
}

#[test]
fn every_nonzero_element_is_a_power_of_alpha() {
    for m in 2..=15u8 {
        let alpha = ReedSolomonCode::new(m, 3, 1).alpha();
        let one = GFElement::new(1, m);
        let mut x = alpha;
        let mut order = 1u32;
        while x != one && order < 1 << m {
            x = x.mul(&alpha);
            order += 1;
        }
        assert_eq!(order, (1 << m) - 1, "m = {m}");
    }
}

#[test]
fn reed_solomon_long_code_over_gf256_detects_two_errors() {
    let rs = ReedSolomonCode::new(8, 255, 251);
    let mut word = vec![GFElement::new(0, 8); 255];
    for gap in 1..255 {
        word[0].val = 1;
        word[gap].val = 1;
        assert!(!rs.is_valid(&word), "errors at 0 and {gap} pass");
        word[gap].val = 0;
    }
}

/// Every error on up to `n - k` symbols must be noticed.
fn all_rs_errors_detected(m: u8, n: usize, k: usize) {
    let rs = ReedSolomonCode::new(m, n, k);
    let q = 1usize << m;
    for seed in 0..20 {
        let data: Vec<GFElement> = (0..k)
            .map(|i| GFElement::new(((seed * 7 + i * 3 + seed * i) % q) as u16, m))
            .collect();
        let word = rs.encode(&data);
        assert_eq!(&word[..k], &data[..], "systematic");
        assert!(rs.is_valid(&word), "({n},{k}) rejects its own codeword");
    }
    // The code is linear, so errors on the zero word cover every codeword.
    let zero = vec![GFElement::new(0, m); n];
    for pattern in 1..q.pow(n as u32) {
        let mut rest = pattern;
        let mut word = zero.clone();
        for symbol in word.iter_mut() {
            symbol.val = (rest % q) as u16;
            rest /= q;
        }
        let weight = word.iter().filter(|s| s.val != 0).count();
        if weight <= n - k {
            assert!(!rs.is_valid(&word), "({n},{k}) misses {word:?}");
        }
    }
}

#[test]
fn reed_solomon_full_length() {
    all_rs_errors_detected(2, 3, 1);
    all_rs_errors_detected(3, 7, 3);
}

#[test]
fn reed_solomon_shortened() {
    all_rs_errors_detected(3, 5, 3);
}

#[test]
fn reed_solomon_odd_parity_count() {
    all_rs_errors_detected(3, 7, 4);
}

#[test]
fn hamming_corrects_every_single_error_and_no_double_error() {
    for r in 2..=4 {
        let code = HammingCode::new(r);
        for value in 0..1usize << code.k {
            let word = code.encode(&bits(value, code.k));
            for i in 0..code.n {
                let mut bad = word.clone();
                bad[i] ^= 1;
                assert_eq!(code.decode(&bad), (word.clone(), Some(i)));
                for j in i + 1..code.n {
                    let mut worse = bad.clone();
                    worse[j] ^= 1;
                    assert_ne!(code.decode(&worse).0, word);
                }
            }
        }
    }
}

/// Every parity check matrix with up to 3 rows and 5 columns.
#[test]
fn linear_codes_from_any_parity_check_matrix() {
    for n in 1..=5usize {
        for r in 1..=3usize {
            for value in 0..1usize << (n * r) {
                let h: Vec<Vec<u8>> = (0..r).map(|i| bits(value >> (i * n), n)).collect();
                let zero_syndrome = |w: &[u8]| h.iter().all(|row| ecc_codes::gf2::dot(row, w) == 0);
                let want: Vec<Vec<u8>> = (0..1usize << n)
                    .map(|w| bits(w, n))
                    .filter(|w| zero_syndrome(w))
                    .collect();
                let code = LinearCode::from_parity_check(h.clone());
                assert_eq!(code.n, n, "{h:?}");
                assert_eq!(1usize << code.k, want.len(), "{h:?}");
                for w in (0..1usize << n).map(|w| bits(w, n)) {
                    assert_eq!(code.is_valid(&w), want.contains(&w), "{h:?} {w:?}");
                }
                let mut got = code.all_codewords();
                got.sort();
                got.dedup();
                assert_eq!(got.len(), want.len(), "{h:?}");
            }
        }
    }
}

#[test]
fn a_generator_in_any_form_accepts_its_own_codewords() {
    let code = LinearCode::new(vec![vec![1, 1, 1, 0], vec![0, 0, 1, 1]]);
    for word in code.all_codewords() {
        assert!(code.is_valid(&word), "{word:?}");
    }
}

#[test]
fn convolutional_decoding_is_maximum_likelihood() {
    let code = ConvolutionalCode::new(3, vec![vec![1, 1, 1], vec![1, 0, 1]]);
    let k = 4;
    let words: Vec<Vec<u8>> = (0..1usize << k).map(|v| code.encode(&bits(v, k))).collect();
    let distance = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(x, y)| x != y).count();
    for received in (0..1usize << words[0].len()).map(|v| bits(v, words[0].len())) {
        let best = words.iter().map(|w| distance(w, &received)).min().unwrap();
        let decoded = code.viterbi_decode(&received);
        assert_eq!(
            distance(&code.encode(&decoded), &received),
            best,
            "{received:?}"
        );
    }
}

#[test]
fn convolutional_corrects_every_two_errors() {
    let code = ConvolutionalCode::new(3, vec![vec![1, 1, 1], vec![1, 0, 1]]);
    for value in 0..64 {
        let data = bits(value, 6);
        let word = code.encode(&data);
        for i in 0..word.len() {
            for j in i..word.len() {
                let mut bad = word.clone();
                bad[i] ^= 1;
                if j != i {
                    bad[j] ^= 1;
                }
                assert_eq!(code.viterbi_decode(&bad), data, "errors {i} {j}");
            }
        }
    }
}

#[test]
fn systematic_cyclic_codewords_are_valid_or_refused() {
    let code = CyclicCode::new(BinaryPolynomial::new(vec![1, 1, 0, 1]), 6);
    let got = std::panic::catch_unwind(|| code.encode_systematic(&[1, 0, 0]));
    if let Ok(word) = got {
        assert!(code.is_valid(&word), "{word:?}");
    }
}

#[test]
fn bounds_do_not_overflow() {
    // C(100, 2) and friends, without overflowing on the way.
    assert_eq!(shannon::binomial(62, 31), 465_428_353_255_261_088);
    assert_eq!(shannon::binomial(100, 50), u64::MAX);
    assert!(shannon::max_codewords_sphere_packing(64, 1) > 1e17);
    assert!(shannon::gilbert_varshamov_bound(8, 1, 4));
}
