use crate::arith::u64::add_mod;
use crate::error::Result;
use crate::hss::eval::dot_product;
use crate::hss::{Ciphertext, SecretKey, Share};
use crate::params::LhssParams;
use crate::poly::poly::Poly;

pub fn decrypt(params: &LhssParams, sk: &SecretKey, ct: &Ciphertext) -> Result<Poly> {
    let raw = dot_product(params, sk, ct)?;
    raw.scale_round_centered_q_to_p(params)
}

pub fn reconstruct_message(params: &LhssParams, lhs: &Share, rhs: &Share) -> Result<Poly> {
    lhs.b.add_reduce_to_p(&rhs.b, params)
}

pub fn reconstruct_constant_u64(params: &LhssParams, lhs: &Share, rhs: &Share) -> Result<u64> {
    let residues = lhs
        .b
        .residues()
        .iter()
        .zip(rhs.b.residues().iter())
        .zip(params.ciphertext_moduli.iter())
        .map(|((lhs_coeffs, rhs_coeffs), modulus)| add_mod(lhs_coeffs[0], rhs_coeffs[0], *modulus))
        .collect::<Vec<_>>();
    let coeff_p = params.reconstruct_p_from_q_residues(&residues)?;
    coeff_p.to_u64().ok_or_else(|| {
        crate::error::LhssError::Conversion("constant coefficient does not fit u64".to_string())
    })
}
