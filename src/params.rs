use rug::Integer;
use std::sync::OnceLock;

use crate::arith::bigint::{mod_reduce, BigInt};
use crate::arith::u64::{inv_mod, shoup_precompute};
use crate::error::{LhssError, Result};
use crate::poly::rns::RnsRing;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LhssSecurityLevel {
    #[default]
    Bits80,
    Bits128,
}

#[derive(Debug)]
pub struct LhssParams {
    pub degree: usize,
    pub plain_moduli: Vec<u64>,
    pub ciphertext_moduli: Vec<u64>,
    pub p: BigInt,
    pub q: BigInt,
    pub delta: BigInt,
    pub q_div_qis: Vec<BigInt>,
    pub q_div_qi_inv_mod_qis: Vec<u64>,
    pub crt_lift_coeffs: Vec<BigInt>,
    pub q_half_floor: BigInt,
    pub q_half_ceil: BigInt,
    pub p_half_ceil: BigInt,
    pub noise_bound: i64,
    scale_round_fast_path: Option<ScaleRoundFastPath>,
    ring_q: OnceLock<RnsRing>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ScaleRoundFastPath {
    pub plain_indices: Vec<usize>,
    pub extra_indices: Vec<usize>,
    pub plain_crt_lift_coeffs: Vec<BigInt>,
    pub delta_crt_lift_coeffs: Vec<BigInt>,
    pub delta_half_ceil: BigInt,
    pub delta_inv_mod_plain_moduli: Vec<u64>,
    pub delta_inv_shoup_mod_plain_moduli: Vec<u64>,
    pub p_mod_extra_moduli: Vec<u64>,
}

impl Clone for LhssParams {
    fn clone(&self) -> Self {
        Self {
            degree: self.degree,
            plain_moduli: self.plain_moduli.clone(),
            ciphertext_moduli: self.ciphertext_moduli.clone(),
            p: self.p.clone(),
            q: self.q.clone(),
            delta: self.delta.clone(),
            q_div_qis: self.q_div_qis.clone(),
            q_div_qi_inv_mod_qis: self.q_div_qi_inv_mod_qis.clone(),
            crt_lift_coeffs: self.crt_lift_coeffs.clone(),
            q_half_floor: self.q_half_floor.clone(),
            q_half_ceil: self.q_half_ceil.clone(),
            p_half_ceil: self.p_half_ceil.clone(),
            noise_bound: self.noise_bound,
            scale_round_fast_path: self.scale_round_fast_path.clone(),
            ring_q: OnceLock::new(),
        }
    }
}

impl PartialEq for LhssParams {
    fn eq(&self, other: &Self) -> bool {
        self.degree == other.degree
            && self.plain_moduli == other.plain_moduli
            && self.ciphertext_moduli == other.ciphertext_moduli
            && self.p == other.p
            && self.q == other.q
            && self.delta == other.delta
            && self.q_div_qis == other.q_div_qis
            && self.q_div_qi_inv_mod_qis == other.q_div_qi_inv_mod_qis
            && self.crt_lift_coeffs == other.crt_lift_coeffs
            && self.q_half_floor == other.q_half_floor
            && self.q_half_ceil == other.q_half_ceil
            && self.p_half_ceil == other.p_half_ceil
            && self.noise_bound == other.noise_bound
            && self.scale_round_fast_path == other.scale_round_fast_path
    }
}

impl Eq for LhssParams {}

impl LhssParams {
    /// Sparse-secret total Hamming weight used in parameter search.
    pub const SECRET_HAMMING_WEIGHT: usize = 64;
    pub const SIGMA: f64 = 8.0;
    pub const NOISE_BOUND: i64 = 64;

    pub fn new(plain_moduli: Vec<u64>, ciphertext_moduli: Vec<u64>, degree: usize) -> Result<Self> {
        if plain_moduli.is_empty() {
            return Err(LhssError::EmptyModulusSet("P"));
        }
        if ciphertext_moduli.is_empty() {
            return Err(LhssError::EmptyModulusSet("Q"));
        }
        if degree == 0 || !degree.is_power_of_two() {
            return Err(LhssError::NonPowerOfTwoDegree(degree));
        }
        if plain_moduli.iter().any(|&m| m <= 1) {
            return Err(LhssError::InvalidParameter(
                "plaintext moduli must be greater than one".to_string(),
            ));
        }
        if ciphertext_moduli.iter().any(|&m| m <= 1) {
            return Err(LhssError::InvalidParameter(
                "ciphertext moduli must be greater than one".to_string(),
            ));
        }

        let p = product_u64(&plain_moduli);
        let q = product_u64(&ciphertext_moduli);
        if mod_reduce(&q, &p) != 0 {
            return Err(LhssError::ModulusNotDivisible);
        }
        if q <= p {
            return Err(LhssError::InvalidParameter(
                "Q must be strictly larger than P for scale-and-round".to_string(),
            ));
        }

        let delta = Integer::from(&q / &p);
        let (q_div_qis, q_div_qi_inv_mod_qis, crt_lift_coeffs) =
            compute_crt_precomp(&q, &ciphertext_moduli)?;
        let q_half_floor = Integer::from(&q / 2);
        let q_half_ceil = ceil_half(&q);
        let p_half_ceil = ceil_half(&p);
        let scale_round_fast_path =
            build_scale_round_fast_path(&plain_moduli, &ciphertext_moduli, &p, &delta)?;

        Ok(Self {
            degree,
            plain_moduli,
            ciphertext_moduli,
            p,
            q,
            delta,
            q_div_qis,
            q_div_qi_inv_mod_qis,
            crt_lift_coeffs,
            q_half_floor,
            q_half_ceil,
            p_half_ceil,
            noise_bound: Self::NOISE_BOUND,
            scale_round_fast_path,
            ring_q: OnceLock::new(),
        })
    }

    pub fn with_noise_bound(mut self, noise_bound: i64) -> Result<Self> {
        if noise_bound < 0 {
            return Err(LhssError::InvalidParameter(
                "noise bound must be non-negative".to_string(),
            ));
        }
        self.noise_bound = noise_bound;
        Ok(self)
    }

    /// Parameter presets tuned for 80-bit security by default.
    ///
    /// Use [`Self::preset_for_message_bits_with_security`] to explicitly pick
    /// either 80-bit or 128-bit security tables.
    pub fn preset_for_message_bits(max_bound_message_bit: usize) -> Result<Self> {
        Self::preset_for_message_bits_with_security(
            max_bound_message_bit,
            LhssSecurityLevel::Bits80,
        )
    }

    /// C++ preset moduli from `LHSS/include/lhss/lhss.hpp` (128-bit) and
    /// locally searched 80-bit variants from `param_est/lhss_80.txt`.
    pub fn preset_for_message_bits_with_security(
        max_bound_message_bit: usize,
        security_level: LhssSecurityLevel,
    ) -> Result<Self> {
        match security_level {
            LhssSecurityLevel::Bits80 => Self::preset_for_message_bits_80(max_bound_message_bit),
            LhssSecurityLevel::Bits128 => Self::preset_for_message_bits_128(max_bound_message_bit),
        }
    }

    fn preset_for_message_bits_80(max_bound_message_bit: usize) -> Result<Self> {
        match max_bound_message_bit {
            1 => Self::new(
                vec![4_294_475_777, 2_147_352_577],
                vec![
                    4_294_475_777,
                    2_147_352_577,
                    4_398_046_150_657,
                    2_199_023_190_017,
                ],
                1 << 13,
            ),
            16 => Self::new(
                vec![549_755_731_969, 549_755_486_209],
                vec![
                    549_755_731_969,
                    549_755_486_209,
                    562_949_952_847_873,
                    562_949_952_798_721,
                ],
                1 << 13,
            ),
            32 => Self::new(
                vec![140_737_488_273_409, 140_737_488_125_953],
                vec![
                    140_737_488_273_409,
                    140_737_488_125_953,
                    144_115_188_075_593_729,
                    144_115_188_075_134_977,
                ],
                1 << 13,
            ),
            64 => Self::new(
                vec![8_796_092_858_369, 4_398_046_150_657, 4_398_044_938_241],
                vec![
                    8_796_092_858_369,
                    4_398_046_150_657,
                    4_398_044_938_241,
                    1_125_899_904_679_937,
                    562_949_952_798_721,
                    562_949_952_700_417,
                ],
                1 << 14,
            ),
            128 => Self::new(
                vec![
                    281_474_976_546_817,
                    281_474_976_317_441,
                    281_474_975_662_081,
                    140_737_488_125_953,
                ],
                vec![
                    281_474_976_546_817,
                    281_474_976_317_441,
                    281_474_975_662_081,
                    140_737_488_125_953,
                    9_007_199_253_921_793,
                    9_007_199_252_840_449,
                    9_007_199_252_807_681,
                    9_007_199_252_545_537,
                ],
                1 << 14,
            ),
            256 => Self::new(
                vec![
                    18_014_398_506_729_473,
                    18_014_398_505_943_041,
                    9_007_199_252_840_449,
                    9_007_199_252_119_553,
                    9_007_199_251_660_801,
                    9_007_199_250_874_369,
                ],
                vec![
                    18_014_398_506_729_473,
                    18_014_398_505_943_041,
                    9_007_199_252_840_449,
                    9_007_199_252_119_553,
                    9_007_199_251_660_801,
                    9_007_199_250_874_369,
                    144_115_188_075_593_729,
                    144_115_188_075_134_977,
                    144_115_188_070_809_601,
                    144_115_188_070_023_169,
                    144_115_188_068_319_233,
                    144_115_188_068_253_697,
                ],
                1 << 15,
            ),
            other => Err(LhssError::InvalidParameter(format!(
                "message bit bound must be one of 1, 16, 32, 64, 128, 256; got {other}"
            ))),
        }
    }

    fn preset_for_message_bits_128(max_bound_message_bit: usize) -> Result<Self> {
        match max_bound_message_bit {
            1 => Self::new(
                vec![4_294_475_777, 2_147_352_577],
                vec![
                    4_294_475_777,
                    2_147_352_577,
                    4_398_046_150_657,
                    2_199_023_190_017,
                ],
                1 << 13,
            ),
            16 => Self::new(
                vec![1_099_510_054_913, 549_755_486_209],
                vec![
                    1_099_510_054_913,
                    549_755_486_209,
                    1_125_899_904_679_937,
                    1_125_899_903_991_809,
                ],
                1 << 14,
            ),
            32 => Self::new(
                vec![281_474_976_546_817, 140_737_488_125_953],
                vec![
                    281_474_976_546_817,
                    140_737_488_125_953,
                    288_230_376_150_630_401,
                    288_230_376_149_975_041,
                ],
                1 << 14,
            ),
            64 => Self::new(
                vec![8_796_092_858_369, 4_398_046_150_657, 4_398_044_938_241],
                vec![
                    8_796_092_858_369,
                    4_398_046_150_657,
                    4_398_044_938_241,
                    1_125_899_904_679_937,
                    562_949_952_798_721,
                    562_949_952_700_417,
                ],
                1 << 14,
            ),
            128 => Self::new(
                vec![
                    281_474_976_317_441,
                    281_474_975_662_081,
                    281_474_974_482_433,
                    281_474_972_188_673,
                ],
                vec![
                    281_474_976_317_441,
                    281_474_975_662_081,
                    281_474_974_482_433,
                    281_474_972_188_673,
                    18_014_398_506_729_473,
                    18_014_398_505_943_041,
                    9_007_199_252_840_449,
                    9_007_199_252_119_553,
                ],
                1 << 15,
            ),
            256 => Self::new(
                vec![
                    18_014_398_506_729_473,
                    18_014_398_505_943_041,
                    9_007_199_252_840_449,
                    9_007_199_252_119_553,
                    9_007_199_251_660_801,
                    9_007_199_250_874_369,
                ],
                vec![
                    18_014_398_506_729_473,
                    18_014_398_505_943_041,
                    9_007_199_252_840_449,
                    9_007_199_252_119_553,
                    9_007_199_251_660_801,
                    9_007_199_250_874_369,
                    144_115_188_075_593_729,
                    144_115_188_075_134_977,
                    144_115_188_070_809_601,
                    144_115_188_070_023_169,
                    144_115_188_068_319_233,
                    144_115_188_068_253_697,
                ],
                1 << 15,
            ),
            other => Err(LhssError::InvalidParameter(format!(
                "message bit bound must be one of 1, 16, 32, 64, 128, 256; got {other}"
            ))),
        }
    }

    pub fn validate_poly_len(&self, len: usize) -> Result<()> {
        if len != self.degree {
            return Err(LhssError::DimensionMismatch {
                expected: self.degree,
                actual: len,
            });
        }
        Ok(())
    }

    pub fn reconstruct_q(&self, residues: &[u64]) -> Result<BigInt> {
        if residues.len() != self.ciphertext_moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: self.ciphertext_moduli.len(),
                actual: residues.len(),
            });
        }

        let mut out = Integer::new();
        for (residue, crt_lift_coeff) in residues.iter().zip(self.crt_lift_coeffs.iter()) {
            if *residue == 0 {
                continue;
            }
            let mut term = Integer::from(*residue);
            term *= crt_lift_coeff;
            out += term;
        }
        Ok(mod_reduce(&out, &self.q))
    }

    pub fn reconstruct_q_at(
        &self,
        residues_by_modulus: &[Vec<u64>],
        index: usize,
    ) -> Result<BigInt> {
        if residues_by_modulus.len() != self.ciphertext_moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: self.ciphertext_moduli.len(),
                actual: residues_by_modulus.len(),
            });
        }
        if index >= self.degree {
            return Err(LhssError::DimensionMismatch {
                expected: self.degree,
                actual: index + 1,
            });
        }

        let mut out = Integer::new();
        for (coeffs, crt_lift_coeff) in residues_by_modulus.iter().zip(self.crt_lift_coeffs.iter())
        {
            let residue = coeffs[index];
            if residue == 0 {
                continue;
            }
            let mut term = Integer::from(residue);
            term *= crt_lift_coeff;
            out += term;
        }
        Ok(mod_reduce(&out, &self.q))
    }

    #[inline(always)]
    pub(crate) fn reconstruct_p_from_q_residues(&self, residues: &[u64]) -> Result<BigInt> {
        if residues.len() != self.ciphertext_moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: self.ciphertext_moduli.len(),
                actual: residues.len(),
            });
        }

        if let Some(fast_path) = self.scale_round_fast_path() {
            let mut out = Integer::new();
            for (plain_slot, crt_lift_coeff) in fast_path.plain_crt_lift_coeffs.iter().enumerate() {
                let residue = residues[fast_path.plain_indices[plain_slot]];
                if residue == 0 {
                    continue;
                }
                let mut term = Integer::from(residue);
                term *= crt_lift_coeff;
                out += term;
            }
            return Ok(mod_reduce(&out, &self.p));
        }

        let q_value = self.reconstruct_q(residues)?;
        Ok(mod_reduce(&q_value, &self.p))
    }

    #[inline(always)]
    pub(crate) fn reconstruct_p_at_from_q_residues(
        &self,
        residues_by_modulus: &[Vec<u64>],
        index: usize,
    ) -> Result<BigInt> {
        if residues_by_modulus.len() != self.ciphertext_moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: self.ciphertext_moduli.len(),
                actual: residues_by_modulus.len(),
            });
        }
        if index >= self.degree {
            return Err(LhssError::DimensionMismatch {
                expected: self.degree,
                actual: index + 1,
            });
        }

        if let Some(fast_path) = self.scale_round_fast_path() {
            let mut out = Integer::new();
            for (plain_slot, crt_lift_coeff) in fast_path.plain_crt_lift_coeffs.iter().enumerate() {
                let residue = residues_by_modulus[fast_path.plain_indices[plain_slot]][index];
                if residue == 0 {
                    continue;
                }
                let mut term = Integer::from(residue);
                term *= crt_lift_coeff;
                out += term;
            }
            return Ok(mod_reduce(&out, &self.p));
        }

        let q_value = self.reconstruct_q_at(residues_by_modulus, index)?;
        Ok(mod_reduce(&q_value, &self.p))
    }

    pub fn ring_q(&self) -> Result<&RnsRing> {
        if let Some(ring_q) = self.ring_q.get() {
            return Ok(ring_q);
        }

        let ring_q = RnsRing::new(self)?;
        let _ = self.ring_q.set(ring_q);
        Ok(self
            .ring_q
            .get()
            .expect("ring cache must be initialized after successful construction"))
    }

    pub(crate) fn scale_round_fast_path(&self) -> Option<&ScaleRoundFastPath> {
        self.scale_round_fast_path.as_ref()
    }

    pub fn scale_round_asymmetric_canonical(&self, value_mod_q: &Integer) -> Integer {
        debug_assert!(*value_mod_q >= 0);
        debug_assert!(*value_mod_q < self.q);

        let mut rounded = Integer::from(value_mod_q);
        rounded *= &self.p;
        rounded += &self.q_half_floor;
        rounded /= &self.q;
        if rounded >= self.p {
            rounded -= &self.p;
        }
        rounded
    }

    #[inline(always)]
    pub fn scale_round_centered_canonical(&self, value_mod_q: &Integer) -> Integer {
        // The centered and asymmetric variants differ by an integer multiple
        // of `P` before the final canonical reduction, so their outputs in
        // `Z_P` are identical.
        self.scale_round_asymmetric_canonical(value_mod_q)
    }

    pub fn residues_q(&self, value: &Integer) -> Vec<u64> {
        self.ciphertext_moduli
            .iter()
            .map(|&modulus| integer_mod_u64(value, modulus))
            .collect()
    }
}

fn product_u64(values: &[u64]) -> BigInt {
    let mut product = Integer::from(1);
    for value in values {
        product *= *value;
    }
    product
}

fn compute_crt_precomp(
    q: &Integer,
    moduli: &[u64],
) -> Result<(Vec<BigInt>, Vec<u64>, Vec<BigInt>)> {
    let mut q_div_qis = Vec::with_capacity(moduli.len());
    let mut q_div_qi_inv_mod_qis = Vec::with_capacity(moduli.len());
    let mut crt_lift_coeffs = Vec::with_capacity(moduli.len());

    for &qi in moduli {
        let q_div_qi = Integer::from(q / qi);
        let mut q_div_qi_mod_qi = Integer::from(&q_div_qi);
        q_div_qi_mod_qi %= qi;
        let q_div_qi_mod_qi = q_div_qi_mod_qi.to_u64().expect("residue below u64 modulus");
        let q_div_qi_inv_mod_qi = inv_mod(q_div_qi_mod_qi, qi)?;
        let mut crt_lift_coeff = q_div_qi.clone();
        crt_lift_coeff *= q_div_qi_inv_mod_qi;
        q_div_qi_inv_mod_qis.push(q_div_qi_inv_mod_qi);
        crt_lift_coeffs.push(crt_lift_coeff);
        q_div_qis.push(q_div_qi);
    }

    Ok((q_div_qis, q_div_qi_inv_mod_qis, crt_lift_coeffs))
}

fn build_scale_round_fast_path(
    plain_moduli: &[u64],
    ciphertext_moduli: &[u64],
    p: &Integer,
    delta: &Integer,
) -> Result<Option<ScaleRoundFastPath>> {
    let Some(plain_indices) = find_subset_indices(plain_moduli, ciphertext_moduli) else {
        return Ok(None);
    };

    let mut is_plain_index = vec![false; ciphertext_moduli.len()];
    for &index in &plain_indices {
        is_plain_index[index] = true;
    }
    let extra_indices = ciphertext_moduli
        .iter()
        .enumerate()
        .filter_map(|(index, _)| (!is_plain_index[index]).then_some(index))
        .collect::<Vec<_>>();
    if extra_indices.is_empty() {
        return Ok(None);
    }

    let delta_moduli = extra_indices
        .iter()
        .map(|&index| ciphertext_moduli[index])
        .collect::<Vec<_>>();
    let (_, _, plain_crt_lift_coeffs) = compute_crt_precomp(p, plain_moduli)?;
    let (_, _, delta_crt_lift_coeffs) = compute_crt_precomp(delta, &delta_moduli)?;
    let delta_half_ceil = ceil_half(delta);

    let mut delta_inv_mod_plain_moduli = Vec::with_capacity(plain_moduli.len());
    let mut delta_inv_shoup_mod_plain_moduli = Vec::with_capacity(plain_moduli.len());
    for &plain_modulus in plain_moduli {
        let delta_mod_plain = integer_mod_u64(delta, plain_modulus);
        let Ok(delta_inv_mod_plain) = inv_mod(delta_mod_plain, plain_modulus) else {
            return Ok(None);
        };
        delta_inv_shoup_mod_plain_moduli.push(shoup_precompute(delta_inv_mod_plain, plain_modulus));
        delta_inv_mod_plain_moduli.push(delta_inv_mod_plain);
    }

    let p_mod_extra_moduli = delta_moduli
        .iter()
        .map(|&extra_modulus| integer_mod_u64(p, extra_modulus))
        .collect::<Vec<_>>();

    Ok(Some(ScaleRoundFastPath {
        plain_indices,
        extra_indices,
        plain_crt_lift_coeffs,
        delta_crt_lift_coeffs,
        delta_half_ceil,
        delta_inv_mod_plain_moduli,
        delta_inv_shoup_mod_plain_moduli,
        p_mod_extra_moduli,
    }))
}

fn find_subset_indices(subset: &[u64], superset: &[u64]) -> Option<Vec<usize>> {
    let mut used = vec![false; superset.len()];
    let mut indices = Vec::with_capacity(subset.len());

    for &modulus in subset {
        let index = superset
            .iter()
            .enumerate()
            .find_map(|(index, &candidate)| {
                (!used[index] && candidate == modulus).then_some(index)
            })?;
        used[index] = true;
        indices.push(index);
    }

    Some(indices)
}

fn integer_mod_u64(value: &Integer, modulus: u64) -> u64 {
    let mut residue = Integer::from(value);
    residue %= modulus;
    if residue < 0 {
        residue += modulus;
    }
    residue.to_u64().expect("residue below u64 modulus")
}

fn ceil_half(value: &Integer) -> Integer {
    let mut half = Integer::from(value + 1);
    half /= 2;
    half
}
