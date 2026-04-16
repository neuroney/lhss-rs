use crate::error::{LhssError, Result};
use crate::hss::{Ciphertext, HssCiphertext, Share};
use crate::params::LhssParams;
use crate::poly::rns::RnsPoly;

pub fn dot_product(params: &LhssParams, share: &Share, ct: &Ciphertext) -> Result<RnsPoly> {
    let ring_q = params.ring_q()?;
    let mut b_term = ring_q.mul(&ct.b, &share.b)?;
    let a_term = ring_q.mul(&ct.a, &share.a)?;
    b_term.add_mod_assign(&a_term, params)?;
    Ok(b_term)
}

pub fn conv_hss_ctxt_to_share(
    params: &LhssParams,
    hss_ct: &HssCiphertext,
    sk_share: &Share,
) -> Result<Share> {
    if constant_secret_b_kind(sk_share, params).is_none() {
        return Err(LhssError::InvalidParameter(
            "secret-key share used for load must have b equal to constant 0 or 1".to_string(),
        ));
    }

    let x_raw = dot_product_load_opt(params, sk_share, &hss_ct.enc_m)?;
    let xs_raw = dot_product_load_opt(params, sk_share, &hss_ct.enc_m_times_s)?;
    Ok(Share {
        b: scale_round_and_lift(params, &x_raw)?,
        a: scale_round_and_lift(params, &xs_raw)?,
    })
}

pub fn mult_hss_ctxt_and_share(
    params: &LhssParams,
    hss_ct: &HssCiphertext,
    share: &Share,
) -> Result<Share> {
    let x_raw = dot_product(params, share, &hss_ct.enc_m)?;
    let xs_raw = dot_product(params, share, &hss_ct.enc_m_times_s)?;
    Ok(Share {
        b: scale_round_and_lift(params, &x_raw)?,
        a: scale_round_and_lift(params, &xs_raw)?,
    })
}

pub fn add_shares(params: &LhssParams, lhs: &Share, rhs: &Share) -> Result<Share> {
    lhs.add_mod(rhs, params)
}

pub fn scale_round_and_lift(params: &LhssParams, raw_q: &RnsPoly) -> Result<RnsPoly> {
    raw_q.scale_round_asymmetric_and_lift_to_q(params)
}

fn dot_product_load_opt(params: &LhssParams, share: &Share, ct: &Ciphertext) -> Result<RnsPoly> {
    let ring_q = params.ring_q()?;
    let mut b_term = match constant_secret_b_kind(share, params) {
        Some(0) => RnsPoly::zero(params),
        Some(1) => ct.b.clone(),
        _ => ring_q.mul(&ct.b, &share.b)?,
    };
    let a_term = ring_q.mul(&ct.a, &share.a)?;
    b_term.add_mod_assign(&a_term, params)?;
    Ok(b_term)
}

fn constant_secret_b_kind(share: &Share, params: &LhssParams) -> Option<u64> {
    if share.b.degree() != params.degree || share.b.nmoduli() != params.ciphertext_moduli.len() {
        return None;
    }

    let mut kind = None;
    for coeffs in share.b.residues() {
        if coeffs.len() != params.degree {
            return None;
        }
        if coeffs[1..].iter().any(|&coeff| coeff != 0) {
            return None;
        }
        let coeff0 = coeffs[0];
        if coeff0 != 0 && coeff0 != 1 {
            return None;
        }
        match kind {
            None => kind = Some(coeff0),
            Some(prev) if prev == coeff0 => {}
            Some(_) => return None,
        }
    }
    kind
}
