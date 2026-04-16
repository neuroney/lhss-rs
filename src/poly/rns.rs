use std::cell::RefCell;

use rug::Integer;
use tfhe_ntt::prime64::Plan as Prime64Plan;

use crate::arith::u64::{add_mod, mul_mod, mul_mod_shoup, neg_mod, signed_reduce, sub_mod};
use crate::error::{LhssError, Result};
use crate::params::{LhssParams, ScaleRoundFastPath};
use crate::poly::poly::Poly;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RnsPoly {
    residues: Vec<Vec<u64>>,
}

pub struct RnsRing {
    degree: usize,
    moduli: Vec<u64>,
    ntt_plans: Vec<Option<Prime64Plan>>,
    scratch: RefCell<RnsMulScratch>,
}

#[derive(Debug)]
struct RnsMulScratch {
    lhs_ntt: Vec<u64>,
    rhs_ntt: Vec<u64>,
}

impl RnsMulScratch {
    fn new(degree: usize) -> Self {
        Self {
            lhs_ntt: vec![0; degree],
            rhs_ntt: vec![0; degree],
        }
    }
}

impl Clone for RnsRing {
    fn clone(&self) -> Self {
        Self {
            degree: self.degree,
            moduli: self.moduli.clone(),
            ntt_plans: self.ntt_plans.clone(),
            scratch: RefCell::new(RnsMulScratch::new(self.degree)),
        }
    }
}

impl std::fmt::Debug for RnsRing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RnsRing")
            .field("degree", &self.degree)
            .field("moduli", &self.moduli)
            .field("ntt_plans", &self.ntt_plans)
            .finish()
    }
}

impl RnsPoly {
    pub fn zero(params: &LhssParams) -> Self {
        Self::zero_with_moduli(params.degree, params.ciphertext_moduli.len())
    }

    pub fn zero_with_moduli(degree: usize, nmoduli: usize) -> Self {
        Self {
            residues: vec![vec![0; degree]; nmoduli],
        }
    }

    pub fn constant(params: &LhssParams, value: &Integer) -> Self {
        let mut out = Self::zero(params);
        for (modulus_index, modulus) in params.ciphertext_moduli.iter().enumerate() {
            out.residues[modulus_index][0] = integer_mod_u64(value, *modulus);
        }
        out
    }

    pub fn from_plain_scaled(params: &LhssParams, plaintext: &Poly) -> Result<Self> {
        params.validate_poly_len(plaintext.degree())?;
        let mut out = Self::zero(params);
        for (j, coeff) in plaintext.coeffs().iter().enumerate() {
            if coeff == &0 {
                continue;
            }
            let mut scaled = crate::arith::bigint::mod_reduce(coeff, &params.p);
            scaled *= &params.delta;
            for (modulus_index, modulus) in params.ciphertext_moduli.iter().enumerate() {
                out.residues[modulus_index][j] = integer_mod_u64(&scaled, *modulus);
            }
        }
        Ok(out)
    }

    pub fn from_p_lift(params: &LhssParams, poly_p: &Poly) -> Result<Self> {
        params.validate_poly_len(poly_p.degree())?;
        let centered = poly_p.centered_lift(&params.p);
        let mut out = Self::zero(params);
        for (j, coeff) in centered.coeffs().iter().enumerate() {
            if coeff == &0 {
                continue;
            }
            for (modulus_index, modulus) in params.ciphertext_moduli.iter().enumerate() {
                out.residues[modulus_index][j] = integer_mod_u64(coeff, *modulus);
            }
        }
        Ok(out)
    }

    pub fn from_i64_coeffs_mod_q(params: &LhssParams, coeffs: &[i64]) -> Result<Self> {
        if coeffs.len() != params.degree {
            return Err(LhssError::DimensionMismatch {
                expected: params.degree,
                actual: coeffs.len(),
            });
        }
        let mut out = Self::zero(params);
        for (j, coeff) in coeffs.iter().enumerate() {
            if *coeff == 0 {
                continue;
            }
            for (modulus_index, modulus) in params.ciphertext_moduli.iter().enumerate() {
                out.residues[modulus_index][j] = signed_reduce(*coeff, *modulus);
            }
        }
        Ok(out)
    }

    pub fn from_residues(residues: Vec<Vec<u64>>, params: &LhssParams) -> Result<Self> {
        if residues.len() != params.ciphertext_moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: params.ciphertext_moduli.len(),
                actual: residues.len(),
            });
        }
        for (modulus_index, coeffs) in residues.iter().enumerate() {
            if coeffs.len() != params.degree {
                return Err(LhssError::DimensionMismatch {
                    expected: params.degree,
                    actual: coeffs.len(),
                });
            }
            if coeffs
                .iter()
                .any(|&coeff| coeff >= params.ciphertext_moduli[modulus_index])
            {
                return Err(LhssError::InvalidParameter(
                    "RNS residue is outside its modulus".to_string(),
                ));
            }
        }
        Ok(Self { residues })
    }

    pub(crate) fn from_residues_unchecked(residues: Vec<Vec<u64>>) -> Self {
        Self { residues }
    }

    pub fn degree(&self) -> usize {
        self.residues.first().map_or(0, Vec::len)
    }

    pub fn nmoduli(&self) -> usize {
        self.residues.len()
    }

    pub fn residues(&self) -> &[Vec<u64>] {
        &self.residues
    }

    pub fn residues_mut(&mut self) -> &mut [Vec<u64>] {
        &mut self.residues
    }

    pub fn add_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        self.ensure_shape(rhs, params)?;
        let mut out = Self::zero(params);
        for (k, modulus) in params.ciphertext_moduli.iter().enumerate() {
            for j in 0..params.degree {
                out.residues[k][j] = add_mod(self.residues[k][j], rhs.residues[k][j], *modulus);
            }
        }
        Ok(out)
    }

    pub fn add_mod_assign(&mut self, rhs: &Self, params: &LhssParams) -> Result<()> {
        self.ensure_shape(rhs, params)?;
        for (k, modulus) in params.ciphertext_moduli.iter().enumerate() {
            for j in 0..params.degree {
                self.residues[k][j] = add_mod(self.residues[k][j], rhs.residues[k][j], *modulus);
            }
        }
        Ok(())
    }

    pub fn sub_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        self.ensure_shape(rhs, params)?;
        let mut out = Self::zero(params);
        for (k, modulus) in params.ciphertext_moduli.iter().enumerate() {
            for j in 0..params.degree {
                out.residues[k][j] = sub_mod(self.residues[k][j], rhs.residues[k][j], *modulus);
            }
        }
        Ok(out)
    }

    pub fn sub_mod_assign(&mut self, rhs: &Self, params: &LhssParams) -> Result<()> {
        self.ensure_shape(rhs, params)?;
        for (k, modulus) in params.ciphertext_moduli.iter().enumerate() {
            for j in 0..params.degree {
                self.residues[k][j] = sub_mod(self.residues[k][j], rhs.residues[k][j], *modulus);
            }
        }
        Ok(())
    }

    pub fn neg_mod(&self, params: &LhssParams) -> Result<Self> {
        self.ensure_params(params)?;
        let mut out = Self::zero(params);
        for (k, modulus) in params.ciphertext_moduli.iter().enumerate() {
            for j in 0..params.degree {
                out.residues[k][j] = neg_mod(self.residues[k][j], *modulus);
            }
        }
        Ok(out)
    }

    pub fn reconstruct_coefficient_q(&self, params: &LhssParams, index: usize) -> Result<Integer> {
        self.ensure_params(params)?;
        params.reconstruct_q_at(&self.residues, index)
    }

    pub fn scale_round_asymmetric_q_to_p(&self, params: &LhssParams) -> Result<Poly> {
        self.ensure_params(params)?;

        if let Some(fast_path) = params.scale_round_fast_path() {
            let mut coeffs = Vec::with_capacity(params.degree);
            let mut plain_residues = vec![0u64; fast_path.plain_indices.len()];
            for j in 0..params.degree {
                let coeff = self.scale_round_asymmetric_plain_coeff_at(
                    params,
                    fast_path,
                    j,
                    &mut plain_residues,
                );
                coeffs.push(coeff);
            }
            return Ok(Poly::from_coeffs_exact(coeffs));
        }

        self.scale_round_q_to_p_generic(params, false)
    }

    pub fn scale_round_asymmetric_and_lift_to_q(&self, params: &LhssParams) -> Result<Self> {
        self.ensure_params(params)?;

        let Some(fast_path) = params.scale_round_fast_path() else {
            let scaled_p = self.scale_round_asymmetric_q_to_p(params)?;
            return Self::from_p_lift(params, &scaled_p);
        };

        let mut out = Self::zero(params);
        let mut plain_residues = vec![0u64; fast_path.plain_indices.len()];

        for j in 0..params.degree {
            let lifted_plain = self.scale_round_asymmetric_plain_coeff_at(
                params,
                fast_path,
                j,
                &mut plain_residues,
            );
            let negative = lifted_plain >= params.p_half_ceil;

            for (plain_slot, &plain_index) in fast_path.plain_indices.iter().enumerate() {
                out.residues[plain_index][j] = plain_residues[plain_slot];
            }

            for (extra_slot, &extra_index) in fast_path.extra_indices.iter().enumerate() {
                let extra_modulus = params.ciphertext_moduli[extra_index];
                let mut residue = integer_mod_u64(&lifted_plain, extra_modulus);
                if negative {
                    residue = sub_mod(
                        residue,
                        fast_path.p_mod_extra_moduli[extra_slot],
                        extra_modulus,
                    );
                }
                out.residues[extra_index][j] = residue;
            }
        }

        Ok(out)
    }

    pub fn scale_round_centered_q_to_p(&self, params: &LhssParams) -> Result<Poly> {
        self.scale_round_asymmetric_q_to_p(params)
    }

    pub fn add_reduce_to_p(&self, rhs: &Self, params: &LhssParams) -> Result<Poly> {
        self.ensure_shape(rhs, params)?;

        if let Some(fast_path) = params.scale_round_fast_path() {
            let mut coeffs = Vec::with_capacity(params.degree);
            let mut plain_residues = vec![0u64; fast_path.plain_indices.len()];
            for j in 0..params.degree {
                for (plain_slot, &plain_index) in fast_path.plain_indices.iter().enumerate() {
                    plain_residues[plain_slot] = add_mod(
                        self.residues[plain_index][j],
                        rhs.residues[plain_index][j],
                        params.plain_moduli[plain_slot],
                    );
                }
                coeffs.push(reconstruct_residues(
                    &plain_residues,
                    &fast_path.plain_crt_lift_coeffs,
                    &params.p,
                ));
            }
            return Ok(Poly::from_coeffs_exact(coeffs));
        }

        self.add_mod(rhs, params)?.reduce_to_p(params)
    }

    fn scale_round_q_to_p_generic(&self, params: &LhssParams, centered: bool) -> Result<Poly> {
        self.ensure_params(params)?;
        let mut coeffs = Vec::with_capacity(params.degree);
        for j in 0..params.degree {
            let q_coeff = self.reconstruct_coefficient_q(params, j)?;
            let p_coeff = if centered {
                params.scale_round_centered_canonical(&q_coeff)
            } else {
                params.scale_round_asymmetric_canonical(&q_coeff)
            };
            coeffs.push(p_coeff);
        }
        Ok(Poly::from_coeffs_exact(coeffs))
    }

    pub fn reduce_to_p(&self, params: &LhssParams) -> Result<Poly> {
        self.ensure_params(params)?;
        let mut coeffs = Vec::with_capacity(params.degree);
        for j in 0..params.degree {
            coeffs.push(params.reconstruct_p_at_from_q_residues(&self.residues, j)?);
        }
        Ok(Poly::from_coeffs_exact(coeffs))
    }

    #[inline(always)]
    fn scale_round_asymmetric_plain_coeff_at(
        &self,
        params: &LhssParams,
        fast_path: &ScaleRoundFastPath,
        index: usize,
        plain_residues: &mut [u64],
    ) -> Integer {
        let delta_residue = reconstruct_indexed_coefficient(
            &self.residues,
            &fast_path.extra_indices,
            &fast_path.delta_crt_lift_coeffs,
            &params.delta,
            index,
        );
        let carry = delta_residue >= fast_path.delta_half_ceil;

        for plain_slot in 0..fast_path.plain_indices.len() {
            let plain_modulus = params.plain_moduli[plain_slot];
            let plain_index = fast_path.plain_indices[plain_slot];
            let x_mod_plain = self.residues[plain_index][index];
            let delta_mod_plain = integer_mod_u64(&delta_residue, plain_modulus);
            let quotient_mod_plain = mul_mod_shoup(
                sub_mod(x_mod_plain, delta_mod_plain, plain_modulus),
                fast_path.delta_inv_mod_plain_moduli[plain_slot],
                fast_path.delta_inv_shoup_mod_plain_moduli[plain_slot],
                plain_modulus,
            );
            plain_residues[plain_slot] = if carry {
                add_mod(quotient_mod_plain, 1, plain_modulus)
            } else {
                quotient_mod_plain
            };
        }

        reconstruct_residues(
            &plain_residues[..fast_path.plain_indices.len()],
            &fast_path.plain_crt_lift_coeffs,
            &params.p,
        )
    }

    fn ensure_shape(&self, rhs: &Self, params: &LhssParams) -> Result<()> {
        self.ensure_params(params)?;
        rhs.ensure_params(params)?;
        Ok(())
    }

    fn ensure_params(&self, params: &LhssParams) -> Result<()> {
        if self.nmoduli() != params.ciphertext_moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: params.ciphertext_moduli.len(),
                actual: self.nmoduli(),
            });
        }
        if self.degree() != params.degree {
            return Err(LhssError::DimensionMismatch {
                expected: params.degree,
                actual: self.degree(),
            });
        }
        Ok(())
    }
}

impl RnsRing {
    pub fn new(params: &LhssParams) -> Result<Self> {
        let mut ntt_plans = Vec::with_capacity(params.ciphertext_moduli.len());

        for modulus in &params.ciphertext_moduli {
            ntt_plans.push(Prime64Plan::try_new(params.degree, *modulus));
        }

        Ok(Self {
            degree: params.degree,
            moduli: params.ciphertext_moduli.clone(),
            ntt_plans,
            scratch: RefCell::new(RnsMulScratch::new(params.degree)),
        })
    }

    pub fn mul(&self, lhs: &RnsPoly, rhs: &RnsPoly) -> Result<RnsPoly> {
        self.ensure_poly(lhs)?;
        self.ensure_poly(rhs)?;

        let mut out = RnsPoly::zero_with_moduli(self.degree, self.moduli.len());
        let mut scratch = self.scratch.borrow_mut();

        for (k, out_coeffs) in out.residues.iter_mut().enumerate() {
            if let Some(plan) = &self.ntt_plans[k] {
                let RnsMulScratch { lhs_ntt, rhs_ntt } = &mut *scratch;
                lhs_ntt.copy_from_slice(&lhs.residues[k]);
                rhs_ntt.copy_from_slice(&rhs.residues[k]);
                plan.fwd(lhs_ntt);
                plan.fwd(rhs_ntt);
                plan.mul_assign_normalize(lhs_ntt, rhs_ntt);
                plan.inv(lhs_ntt);
                out_coeffs.copy_from_slice(lhs_ntt);
            } else {
                self.mul_single_modulus_naive_into(
                    k,
                    &lhs.residues[k],
                    &rhs.residues[k],
                    out_coeffs,
                );
            }
        }
        Ok(out)
    }

    pub fn ntt_plan_count(&self) -> usize {
        self.ntt_plans.iter().filter(|plan| plan.is_some()).count()
    }

    pub fn uses_ntt_for_all_moduli(&self) -> bool {
        self.ntt_plan_count() == self.moduli.len()
    }

    fn mul_single_modulus_naive_into(
        &self,
        modulus_index: usize,
        lhs: &[u64],
        rhs: &[u64],
        out: &mut [u64],
    ) {
        let modulus = self.moduli[modulus_index];
        out.fill(0);

        for (i, &lhs_coeff) in lhs.iter().enumerate() {
            if lhs_coeff == 0 {
                continue;
            }
            for (j, &rhs_coeff) in rhs.iter().enumerate() {
                if rhs_coeff == 0 {
                    continue;
                }
                let product = mul_mod(lhs_coeff, rhs_coeff, modulus);
                let index = i + j;
                if index < self.degree {
                    out[index] = add_mod(out[index], product, modulus);
                } else {
                    out[index - self.degree] = sub_mod(out[index - self.degree], product, modulus);
                }
            }
        }
    }

    fn ensure_poly(&self, poly: &RnsPoly) -> Result<()> {
        if poly.nmoduli() != self.moduli.len() {
            return Err(LhssError::DimensionMismatch {
                expected: self.moduli.len(),
                actual: poly.nmoduli(),
            });
        }
        if poly.degree() != self.degree {
            return Err(LhssError::DimensionMismatch {
                expected: self.degree,
                actual: poly.degree(),
            });
        }
        Ok(())
    }
}

#[inline(always)]
fn integer_mod_u64(value: &Integer, modulus: u64) -> u64 {
    let mut residue = Integer::from(value);
    residue %= modulus;
    if residue < 0 {
        residue += modulus;
    }
    residue.to_u64().expect("residue below u64 modulus")
}

#[inline(always)]
fn reconstruct_indexed_coefficient(
    residues_by_modulus: &[Vec<u64>],
    indices: &[usize],
    crt_lift_coeffs: &[Integer],
    modulus: &Integer,
    index: usize,
) -> Integer {
    let mut out = Integer::new();
    for (slot, crt_lift_coeff) in crt_lift_coeffs.iter().enumerate() {
        let residue = residues_by_modulus[indices[slot]][index];
        if residue == 0 {
            continue;
        }
        let mut term = Integer::from(residue);
        term *= crt_lift_coeff;
        out += term;
    }
    out %= modulus;
    if out < 0 {
        out += modulus;
    }
    out
}

#[inline(always)]
fn reconstruct_residues(
    residues: &[u64],
    crt_lift_coeffs: &[Integer],
    modulus: &Integer,
) -> Integer {
    let mut out = Integer::new();
    for (residue, crt_lift_coeff) in residues.iter().zip(crt_lift_coeffs.iter()) {
        if *residue == 0 {
            continue;
        }
        let mut term = Integer::from(*residue);
        term *= crt_lift_coeff;
        out += term;
    }
    out %= modulus;
    if out < 0 {
        out += modulus;
    }
    out
}
