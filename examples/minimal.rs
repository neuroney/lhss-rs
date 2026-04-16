use std::time::Instant;

use lhss::hss::{decode, encode, eval, keygen};
use lhss::{LhssParams, Result, Sampler};

fn timed_step<T, F>(label: &str, f: F) -> Result<T>
where
    F: FnOnce() -> Result<T>,
{
    let start = Instant::now();
    let out = f()?;
    println!("{label:<28} {:?}", start.elapsed());
    Ok(out)
}

fn main() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(64)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(14)?;

    let keys = timed_step("keygen", || {
        keygen::keygen(
            &params,
            &mut sampler,
            LhssParams::SECRET_HAMMING_WEIGHT,
        )
    })?;
    let (s0, s1) = timed_step("share_secret_key", || {
        keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)
    })?;

    let ct1 = timed_step("hss_encrypt(40)", || {
        encode::hss_encrypt(
            &params,
            &keys.public_key,
            &encode::encode_constant(&params, 40),
            &mut sampler,
        )
    })?;
    let ct2 = timed_step("hss_encrypt(50)", || {
        encode::hss_encrypt(
            &params,
            &keys.public_key,
            &encode::encode_constant(&params, 50),
            &mut sampler,
        )
    })?;
    let ct3 = timed_step("hss_encrypt(26)", || {
        encode::hss_encrypt(
            &params,
            &keys.public_key,
            &encode::encode_constant(&params, 26),
            &mut sampler,
        )
    })?;

    let t0 = timed_step("party0 load", || eval::conv_hss_ctxt_to_share(&params, &ct1, &s0))?;
    let t0_product = timed_step("party0 mult", || {
        eval::mult_hss_ctxt_and_share(&params, &ct2, &t0)
    })?;
    let t0_addend =
        timed_step("party0 load addend", || eval::conv_hss_ctxt_to_share(&params, &ct3, &s0))?;
    let t0_out = timed_step("party0 add shares", || {
        eval::add_shares(&params, &t0_product, &t0_addend)
    })?;

    let t1 = timed_step("party1 load", || eval::conv_hss_ctxt_to_share(&params, &ct1, &s1))?;
    let t1_product = timed_step("party1 mult", || {
        eval::mult_hss_ctxt_and_share(&params, &ct2, &t1)
    })?;
    let t1_addend =
        timed_step("party1 load addend", || eval::conv_hss_ctxt_to_share(&params, &ct3, &s1))?;
    let t1_out = timed_step("party1 add shares", || {
        eval::add_shares(&params, &t1_product, &t1_addend)
    })?;

    let result = timed_step("reconstruct_constant", || {
        decode::reconstruct_constant_u64(&params, &t0_out, &t1_out)
    })?;
    println!("Result = {result}");
    Ok(())
}
