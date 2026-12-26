//! Linear codes: generator matrices, parity check, minimum distance.

use crate::{gf2, Bit, BitVec};

/// A linear code defined by a generator matrix.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct LinearCode {
    /// Generator matrix G (k x n): rows are basis vectors.
    pub generator: Vec<BitVec>,
    /// Codeword length n.
    pub n: usize,
    /// Data length k.
    pub k: usize,
}

impl LinearCode {
    /// Create a linear code from a generator matrix.
    pub fn new(generator: Vec<BitVec>) -> Self {
        let k = generator.len();
        let n = generator.first().map(|r| r.len()).unwrap_or(0);
        LinearCode { generator, n, k }
    }

    /// Create a linear code from a parity check matrix H (r x n).
    /// Finds a generator G such that G * H^T = 0.
    ///
    /// Rows of H may depend on each other. If H leaves only the zero word, the
    /// code has `k = 0`.
    pub fn from_parity_check(h: Vec<BitVec>) -> Self {
        let n = h.first().map(|row| row.len()).unwrap_or(0);
        LinearCode {
            generator: null_space(&h, n),
            n,
            k: n - rank(&h, n),
        }
    }

    /// Encode data bits using the generator matrix.
    pub fn encode(&self, data: &[Bit]) -> BitVec {
        assert_eq!(data.len(), self.k, "Data must be {} bits", self.k);
        let mut codeword = vec![0u8; self.n];
        for i in 0..self.k {
            if data[i] == 1 {
                for j in 0..self.n {
                    codeword[j] ^= self.generator[i][j];
                }
            }
        }
        codeword
    }

    /// Compute a parity check matrix from the generator.
    ///
    /// For a systematic G = [I_k | P] this is H = [P^T | I_r].
    pub fn parity_check_matrix(&self) -> Vec<BitVec> {
        null_space(&self.generator, self.n)
    }

    /// Compute syndrome: H * received^T.
    ///
    /// # Panics
    ///
    /// If `received` does not have `n` bits.
    pub fn syndrome(&self, received: &[Bit]) -> BitVec {
        assert_eq!(received.len(), self.n, "Received must be {} bits", self.n);
        let h = self.parity_check_matrix();
        h.iter().map(|row| gf2::dot(row, received)).collect()
    }

    /// Check if received word is a valid codeword.
    pub fn is_valid(&self, received: &[Bit]) -> bool {
        self.syndrome(received).iter().all(|&b| b == 0)
    }

    /// Compute the minimum distance (Hamming weight of the minimum-weight non-zero codeword).
    /// Brute force: enumerate all 2^k codewords.
    pub fn minimum_distance(&self) -> usize {
        if self.k == 0 {
            return 0;
        }

        let total = 1usize << self.k;
        let mut min_weight = self.n;

        for i in 1..total {
            let data: BitVec = (0..self.k).map(|j| ((i >> j) & 1) as u8).collect();
            let codeword = self.encode(&data);
            let weight = codeword.iter().filter(|&&b| b == 1).count();
            if weight < min_weight {
                min_weight = weight;
            }
        }
        min_weight
    }

    /// Compute the weight (number of non-zero elements) of a vector.
    pub fn weight(v: &[Bit]) -> usize {
        v.iter().filter(|&&b| b == 1).count()
    }

    /// Compute Hamming distance between two vectors.
    pub fn hamming_distance(a: &[Bit], b: &[Bit]) -> usize {
        a.iter().zip(b.iter()).filter(|(&x, &y)| x != y).count()
    }

    /// Get all codewords (only practical for small k).
    pub fn all_codewords(&self) -> Vec<BitVec> {
        let total = 1usize << self.k;
        (0..total)
            .map(|i| {
                let data: BitVec = (0..self.k).map(|j| ((i >> j) & 1) as u8).collect();
                self.encode(&data)
            })
            .collect()
    }

    /// The error-detection capability: d_min - 1.
    pub fn error_detection_capability(&self) -> usize {
        self.minimum_distance().saturating_sub(1)
    }

    /// The error-correction capability: floor((d_min - 1) / 2).
    pub fn error_correction_capability(&self) -> usize {
        (self.minimum_distance().saturating_sub(1)) / 2
    }
}

/// Row-reduce `rows` over GF(2). Returns the nonzero rows and their pivot columns.
fn reduce(rows: &[BitVec], n: usize) -> (Vec<BitVec>, Vec<usize>) {
    let mut rows = rows.to_vec();
    let mut pivots = Vec::new();
    for col in 0..n {
        let top = pivots.len();
        let Some(found) = (top..rows.len()).find(|&i| rows[i][col] == 1) else {
            continue;
        };
        rows.swap(top, found);
        let pivot_row = rows[top].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i != top && row[col] == 1 {
                *row = gf2::vec_add(row, &pivot_row);
            }
        }
        pivots.push(col);
    }
    rows.truncate(pivots.len());
    (rows, pivots)
}

fn rank(rows: &[BitVec], n: usize) -> usize {
    reduce(rows, n).1.len()
}

/// A basis of the words of length `n` that are orthogonal to every row.
fn null_space(rows: &[BitVec], n: usize) -> Vec<BitVec> {
    let (reduced, pivots) = reduce(rows, n);
    (0..n)
        .filter(|col| !pivots.contains(col))
        .map(|free| {
            let mut word = vec![0u8; n];
            word[free] = 1;
            for (row, &pivot) in reduced.iter().zip(&pivots) {
                word[pivot] = row[free];
            }
            word
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_linear_code_encode() {
        // Simple [5, 2] code
        let g = vec![vec![1, 0, 1, 1, 0], vec![0, 1, 0, 1, 1]];
        let code = LinearCode::new(g);
        assert_eq!(code.n, 5);
        assert_eq!(code.k, 2);

        let codeword = code.encode(&[0, 0]);
        assert_eq!(codeword, vec![0, 0, 0, 0, 0]);

        let codeword = code.encode(&[1, 0]);
        assert_eq!(codeword, vec![1, 0, 1, 1, 0]);
    }

    #[test]
    fn test_linear_code_minimum_distance() {
        // Repetition code [3, 1]: G = [[1,1,1]], d_min = 3
        let g = vec![vec![1, 1, 1]];
        let code = LinearCode::new(g);
        assert_eq!(code.minimum_distance(), 3);
    }

    #[test]
    fn test_linear_code_min_distance_simple() {
        let g = vec![vec![1, 0, 1], vec![0, 1, 1]];
        let code = LinearCode::new(g);
        // Codewords: 000, 101, 011, 110 -> min weight = 2
        assert_eq!(code.minimum_distance(), 2);
    }

    #[test]
    fn test_parity_check_systematic() {
        let g = vec![
            vec![1, 0, 0, 1, 1],
            vec![0, 1, 0, 0, 1],
            vec![0, 0, 1, 1, 0],
        ];
        let code = LinearCode::new(g);
        let h = code.parity_check_matrix();
        assert_eq!(h.len(), 2);
        // H * G^T should be 0
        for grow in &code.generator {
            for hrow in &h {
                assert_eq!(gf2::dot(grow, hrow), 0);
            }
        }
    }

    #[test]
    fn test_syndrome_decoding() {
        let g = vec![vec![1, 0, 0, 1], vec![0, 1, 0, 1], vec![0, 0, 1, 1]];
        let code = LinearCode::new(g);
        let codeword = code.encode(&[1, 0, 1]);
        assert!(code.is_valid(&codeword));

        let mut corrupted = codeword.clone();
        corrupted[2] ^= 1;
        assert!(!code.is_valid(&corrupted));
        let syndrome = code.syndrome(&corrupted);
        assert!(syndrome.contains(&1));
    }

    #[test]
    fn test_from_parity_check() {
        let h = vec![vec![1, 1, 0], vec![0, 1, 1]];
        let code = LinearCode::from_parity_check(h);
        assert_eq!(code.n, 3);
        assert_eq!(code.k, 1);
        // The generator should produce valid codewords
        for i in 0..2 {
            let data = vec![i as u8];
            let cw = code.encode(&data);
            assert!(code.is_valid(&cw), "Codeword {:?} should be valid", cw);
        }
    }

    #[test]
    fn test_error_capabilities() {
        let g = vec![vec![1, 1, 1]];
        let code = LinearCode::new(g);
        assert_eq!(code.error_detection_capability(), 2);
        assert_eq!(code.error_correction_capability(), 1);
    }

    #[test]
    fn test_all_codewords() {
        let g = vec![vec![1, 0, 1], vec![0, 1, 1]];
        let code = LinearCode::new(g);
        let cws = code.all_codewords();
        assert_eq!(cws.len(), 4);
    }

    #[test]
    fn test_hamming_distance() {
        assert_eq!(LinearCode::hamming_distance(&[0, 0, 0], &[0, 0, 0]), 0);
        assert_eq!(LinearCode::hamming_distance(&[1, 0, 1], &[0, 1, 1]), 2);
    }
}
