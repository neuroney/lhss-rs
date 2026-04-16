use rand::seq::SliceRandom;
use rand::{Rng, RngCore, SeedableRng};
use rand_chacha::ChaCha20Rng;
use rand_distr::{Distribution, Normal};
use rug::Integer;

use crate::arith::bigint::mod_reduce;
use crate::arith::u64::signed_reduce;
use crate::error::{LhssError, Result};
use crate::params::LhssParams;
use crate::poly::poly::Poly;
use crate::poly::rns::RnsPoly;
use crate::util::checked_hamming_weight;

pub struct Sampler {
    rng: ChaCha20Rng,
    normal: Normal<f64>,
}

impl Sampler {
    pub fn from_seed(seed: [u8; 32]) -> Result<Self> {
        let normal = Normal::new(0.0, LhssParams::SIGMA)
            .map_err(|err| LhssError::Sampling(format!("normal distribution: {err}")))?;
        Ok(Self {
            rng: ChaCha20Rng::from_seed(seed),
            normal,
        })
    }

    pub fn seed_from_u64(seed: u64) -> Result<Self> {
        Ok(Self {
            rng: ChaCha20Rng::seed_from_u64(seed),
            normal: Normal::new(0.0, LhssParams::SIGMA)
                .map_err(|err| LhssError::Sampling(format!("normal distribution: {err}")))?,
        })
    }

    pub fn sample_uniform_integer_below(&mut self, modulus: &Integer) -> Result<Integer> {
        if modulus <= &Integer::from(0) {
            return Err(LhssError::InvalidParameter(
                "uniform modulus must be positive".to_string(),
            ));
        }

        let bits = modulus.significant_bits() as usize;
        let words = bits.div_ceil(64).max(1);
        let excess_bits = words * 64 - bits;

        loop {
            let mut candidate = Integer::new();
            for _ in 0..words {
                candidate <<= 64;
                candidate += self.rng.next_u64();
            }
            if excess_bits > 0 {
                candidate >>= excess_bits;
            }
            if &candidate < modulus {
                return Ok(candidate);
            }
        }
    }

    pub fn sample_uniform_poly(&mut self, degree: usize, modulus: &Integer) -> Result<Poly> {
        let mut coeffs = Vec::with_capacity(degree);
        for _ in 0..degree {
            coeffs.push(self.sample_uniform_integer_below(modulus)?);
        }
        Ok(Poly::from_coeffs_exact(coeffs))
    }

    pub fn sample_uniform_rns_poly(&mut self, params: &LhssParams) -> Result<RnsPoly> {
        let mut residues = Vec::with_capacity(params.ciphertext_moduli.len());
        for &modulus in &params.ciphertext_moduli {
            let mut coeffs = Vec::with_capacity(params.degree);
            for _ in 0..params.degree {
                coeffs.push(self.rng.gen_range(0..modulus));
            }
            residues.push(coeffs);
        }
        Ok(RnsPoly::from_residues_unchecked(residues))
    }

    pub fn sample_noise_poly(&mut self, params: &LhssParams) -> Poly {
        if params.noise_bound == 0 {
            return Poly::zero(params.degree);
        }

        let mut coeffs = Vec::with_capacity(params.degree);
        for _ in 0..params.degree {
            let sample = self.sample_bounded_noise(params.noise_bound);
            coeffs.push(mod_reduce(&Integer::from(sample), &params.q));
        }
        Poly::from_coeffs_exact(coeffs)
    }

    pub fn sample_noise_rns_poly(&mut self, params: &LhssParams) -> Result<RnsPoly> {
        if params.noise_bound == 0 {
            return Ok(RnsPoly::zero(params));
        }

        let mut residues = vec![vec![0; params.degree]; params.ciphertext_moduli.len()];
        for j in 0..params.degree {
            let sample = self.sample_bounded_noise(params.noise_bound);
            if sample == 0 {
                continue;
            }
            for (modulus_index, modulus) in params.ciphertext_moduli.iter().enumerate() {
                residues[modulus_index][j] = signed_reduce(sample, *modulus);
            }
        }
        Ok(RnsPoly::from_residues_unchecked(residues))
    }

    pub fn sample_ternary_with_hamming_weight(
        &mut self,
        degree: usize,
        modulus: &Integer,
        hw: usize,
    ) -> Result<Poly> {
        checked_hamming_weight(hw, degree)?;
        let mut coeffs = vec![Integer::new(); degree];
        let mut indices: Vec<usize> = (0..degree).collect();
        indices.shuffle(&mut self.rng);

        for index in indices.into_iter().take(hw) {
            let signed = if self.rng.gen_bool(0.5) { 1 } else { -1 };
            coeffs[index] = mod_reduce(&Integer::from(signed), modulus);
        }

        Ok(Poly::from_coeffs_exact(coeffs))
    }

    pub fn sample_ternary_rns_with_hamming_weight(
        &mut self,
        params: &LhssParams,
        hw: usize,
    ) -> Result<RnsPoly> {
        checked_hamming_weight(hw, params.degree)?;
        let mut residues = vec![vec![0; params.degree]; params.ciphertext_moduli.len()];
        let mut indices: Vec<usize> = (0..params.degree).collect();
        indices.shuffle(&mut self.rng);

        for index in indices.into_iter().take(hw) {
            let signed = if self.rng.gen_bool(0.5) { 1 } else { -1 };
            for (modulus_index, modulus) in params.ciphertext_moduli.iter().enumerate() {
                residues[modulus_index][index] = signed_reduce(signed, *modulus);
            }
        }

        Ok(RnsPoly::from_residues_unchecked(residues))
    }

    fn sample_bounded_noise(&mut self, bound: i64) -> i64 {
        if bound == 0 {
            return 0;
        }

        loop {
            let sample = self.normal.sample(&mut self.rng).round() as i64;
            if sample.abs() <= bound {
                return sample;
            }
        }
    }
}
