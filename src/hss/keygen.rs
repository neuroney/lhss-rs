use rug::Integer;

use crate::error::Result;
use crate::hss::{Ciphertext, KeyPair, PublicKey, SecretKey, Share};
use crate::params::LhssParams;
use crate::poly::rns::RnsPoly;
use crate::sampler::noise::Sampler;
use crate::util::checked_hamming_weight;

pub fn keygen(params: &LhssParams, sampler: &mut Sampler, hw: usize) -> Result<KeyPair> {
    checked_hamming_weight(hw, params.degree)?;

    let one = Integer::from(1);
    let sk = SecretKey {
        b: RnsPoly::constant(params, &one),
        a: sampler.sample_ternary_rns_with_hamming_weight(params, hw)?,
    };
    let public_key = PublicKey {
        ct: encrypt_zero_under_secret_key(params, &sk, sampler)?,
    };

    Ok(KeyPair {
        secret_key: sk,
        public_key,
    })
}

/// Upstream load-optimized additive sharing: party 0 keeps the constant `b=1`
/// term, while party 1 carries only the `a` component. This is useful for the
/// first `load` step because `ct.b * 1` can skip a polynomial multiplication.
pub fn share_secret_key(
    params: &LhssParams,
    sk: &SecretKey,
    sampler: &mut Sampler,
) -> Result<(Share, Share)> {
    let one = Integer::from(1);
    let zero = Integer::from(0);
    let s0 = Share {
        b: RnsPoly::constant(params, &one),
        a: sampler.sample_uniform_rns_poly(params)?,
    };
    let s1 = Share {
        b: RnsPoly::constant(params, &zero),
        a: sk.a.sub_mod(&s0.a, params)?,
    };
    Ok((s0, s1))
}

pub(crate) fn encrypt_zero_under_secret_key(
    params: &LhssParams,
    sk: &SecretKey,
    sampler: &mut Sampler,
) -> Result<Ciphertext> {
    let ring_q = params.ring_q()?;
    let a = sampler.sample_uniform_rns_poly(params)?;
    let a_times_s = ring_q.mul(&a, &sk.a)?;
    let mut b = sampler.sample_noise_rns_poly(params)?;
    b.sub_mod_assign(&a_times_s, params)?;
    Ok(Ciphertext { b, a })
}
