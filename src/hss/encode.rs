use rug::Integer;

use crate::error::Result;
use crate::hss::{Ciphertext, HssCiphertext, PublicKey};
use crate::params::LhssParams;
use crate::poly::poly::Poly;
use crate::poly::rns::RnsPoly;
use crate::sampler::noise::Sampler;

pub fn encode_constant(params: &LhssParams, value: i64) -> Poly {
    Poly::constant(params.degree, &Integer::from(value), &params.p)
}

pub fn encode_coefficients<I>(params: &LhssParams, coeffs: I) -> Result<Poly>
where
    I: IntoIterator,
    I::Item: Into<Integer>,
{
    Poly::from_coeffs_mod(coeffs, params.degree, &params.p)
}

pub fn encrypt_zero_public(
    params: &LhssParams,
    pk: &PublicKey,
    sampler: &mut Sampler,
) -> Result<Ciphertext> {
    let ring_q = params.ring_q()?;
    let e0 = sampler.sample_noise_rns_poly(params)?;
    let e1 = sampler.sample_noise_rns_poly(params)?;
    let v = sampler.sample_noise_rns_poly(params)?;

    let mut b = ring_q.mul(&pk.ct.b, &v)?;
    b.add_mod_assign(&e0, params)?;
    let mut a = ring_q.mul(&pk.ct.a, &v)?;
    a.add_mod_assign(&e1, params)?;
    Ok(Ciphertext { b, a })
}

pub fn encrypt(
    params: &LhssParams,
    pk: &PublicKey,
    plaintext: &Poly,
    sampler: &mut Sampler,
) -> Result<Ciphertext> {
    params.validate_poly_len(plaintext.degree())?;
    let scaled_plain = scale_plain_to_q(params, plaintext)?;
    let mut ct = encrypt_zero_public(params, pk, sampler)?;
    ct.b.add_mod_assign(&scaled_plain, params)?;
    Ok(ct)
}

pub fn encrypt_m_times_sk(
    params: &LhssParams,
    pk: &PublicKey,
    plaintext: &Poly,
    sampler: &mut Sampler,
) -> Result<Ciphertext> {
    params.validate_poly_len(plaintext.degree())?;
    let scaled_plain = scale_plain_to_q(params, plaintext)?;
    let mut ct = encrypt_zero_public(params, pk, sampler)?;
    ct.a.add_mod_assign(&scaled_plain, params)?;
    Ok(ct)
}

pub fn hss_encrypt(
    params: &LhssParams,
    pk: &PublicKey,
    plaintext: &Poly,
    sampler: &mut Sampler,
) -> Result<HssCiphertext> {
    Ok(HssCiphertext {
        enc_m: encrypt(params, pk, plaintext, sampler)?,
        enc_m_times_s: encrypt_m_times_sk(params, pk, plaintext, sampler)?,
    })
}

pub(crate) fn scale_plain_to_q(params: &LhssParams, plaintext: &Poly) -> Result<RnsPoly> {
    RnsPoly::from_plain_scaled(params, plaintext)
}
