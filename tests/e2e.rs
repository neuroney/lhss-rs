use lhss::hss::{decode, encode, eval, keygen};
use lhss::poly::rns::RnsRing;
use lhss::{LhssParams, LhssSecurityLevel, Result, Sampler};
use rug::Integer;

const HW: usize = LhssParams::SECRET_HAMMING_WEIGHT;

#[test]
fn public_key_encrypt_decrypt_constant() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(1)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(11)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;

    let msg = encode::encode_constant(&params, 1234);
    let ct = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler)?;
    let decoded = decode::decrypt(&params, &keys.secret_key, &ct)?;

    assert_eq!(decoded.coeffs()[0], 1234);
    assert!(decoded.coeffs()[1..].iter().all(|coeff| coeff == &0));
    Ok(())
}

#[test]
fn hss_two_party_multiply_then_add_matches_cpp_demo_flow() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(1)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(12)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)?;

    let ct1 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 40),
        &mut sampler,
    )?;
    let ct2 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 50),
        &mut sampler,
    )?;
    let ct3 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 26),
        &mut sampler,
    )?;

    let party0_loaded = eval::conv_hss_ctxt_to_share(&params, &ct1, &s0)?;
    let party0_product = eval::mult_hss_ctxt_and_share(&params, &ct2, &party0_loaded)?;
    let party0_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s0)?;
    let party0_out = eval::add_shares(&params, &party0_product, &party0_addend)?;

    let party1_loaded = eval::conv_hss_ctxt_to_share(&params, &ct1, &s1)?;
    let party1_product = eval::mult_hss_ctxt_and_share(&params, &ct2, &party1_loaded)?;
    let party1_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s1)?;
    let party1_out = eval::add_shares(&params, &party1_product, &party1_addend)?;

    let result = decode::reconstruct_constant_u64(&params, &party0_out, &party1_out)?;
    assert_eq!(result, 2026);
    Ok(())
}

#[test]
fn preset_1bit_random_constants_round_trip() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(1)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(13)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;

    for value in [0, 1, 2, 17, 255, 4096] {
        let msg = encode::encode_constant(&params, value);
        let ct = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler)?;
        let decoded = decode::decrypt(&params, &keys.secret_key, &ct)?;
        assert_eq!(decoded.coeffs()[0], value);
    }

    Ok(())
}

#[test]
fn preset_64bit_parameters_match_cpp_demo_flow() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(64)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(14)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)?;

    let ct1 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 40),
        &mut sampler,
    )?;
    let ct2 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 50),
        &mut sampler,
    )?;
    let ct3 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 26),
        &mut sampler,
    )?;

    let party0_loaded = eval::conv_hss_ctxt_to_share(&params, &ct1, &s0)?;
    let party0_product = eval::mult_hss_ctxt_and_share(&params, &ct2, &party0_loaded)?;
    let party0_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s0)?;
    let party0_out = eval::add_shares(&params, &party0_product, &party0_addend)?;

    let party1_loaded = eval::conv_hss_ctxt_to_share(&params, &ct1, &s1)?;
    let party1_product = eval::mult_hss_ctxt_and_share(&params, &ct2, &party1_loaded)?;
    let party1_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s1)?;
    let party1_out = eval::add_shares(&params, &party1_product, &party1_addend)?;

    let result = decode::reconstruct_constant_u64(&params, &party0_out, &party1_out)?;
    assert_eq!(result, 2026);
    Ok(())
}

#[test]
fn preset_noise_defaults_match_bound() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(64)?;
    assert_eq!(LhssParams::SIGMA, 8.0);
    assert_eq!(params.noise_bound, LhssParams::NOISE_BOUND);
    assert_eq!(params.noise_bound, 64);
    Ok(())
}

#[test]
fn preset_64bit_encrypt_decrypt_large_boundary_constants() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(64)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(15)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;

    let p = params.p.clone();
    let values = [
        Integer::from(0),
        Integer::from(1),
        Integer::from(-1),
        Integer::from(&p - 1),
        Integer::from(&p),
        Integer::from(&p + 1),
        Integer::from(Integer::from(&p << 1) - 1),
        Integer::from(Integer::from(&p << 1) + 12345),
    ];

    for value in values {
        let msg = encode::encode_coefficients(&params, [value.clone()])?;
        let ct = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler)?;
        let decoded = decode::decrypt(&params, &keys.secret_key, &ct)?;
        let expected = ((value % &params.p) + &params.p) % &params.p;
        assert_eq!(&decoded.coeffs()[0], &expected);
        assert!(decoded.coeffs()[1..].iter().all(|coeff| coeff == &0));
    }

    Ok(())
}

#[test]
fn preset_64bit_hss_large_values_match_mod_p_arithmetic() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(64)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(16)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)?;

    let m1 = Integer::from(&params.p - 123);
    let m2 = Integer::from(&params.p - 456);
    let m3 = Integer::from(&params.p - 789);

    let ct1 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_coefficients(&params, [m1.clone()])?,
        &mut sampler,
    )?;
    let ct2 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_coefficients(&params, [m2.clone()])?,
        &mut sampler,
    )?;
    let ct3 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_coefficients(&params, [m3.clone()])?,
        &mut sampler,
    )?;

    let party0_loaded = eval::conv_hss_ctxt_to_share(&params, &ct1, &s0)?;
    let party0_product = eval::mult_hss_ctxt_and_share(&params, &ct2, &party0_loaded)?;
    let party0_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s0)?;
    let party0_out = eval::add_shares(&params, &party0_product, &party0_addend)?;

    let party1_loaded = eval::conv_hss_ctxt_to_share(&params, &ct1, &s1)?;
    let party1_product = eval::mult_hss_ctxt_and_share(&params, &ct2, &party1_loaded)?;
    let party1_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s1)?;
    let party1_out = eval::add_shares(&params, &party1_product, &party1_addend)?;

    let result = decode::reconstruct_message(&params, &party0_out, &party1_out)?;
    let mut expected = Integer::from(&m1 * &m2);
    expected += &m3;
    expected %= &params.p;
    if expected < 0 {
        expected += &params.p;
    }

    assert_eq!(&result.coeffs()[0], &expected);
    assert!(result.coeffs()[1..].iter().all(|coeff| coeff == &0));
    Ok(())
}

#[test]
fn preset_64bit_round_trip_with_noise_bound() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(64)?;
    let mut sampler = Sampler::seed_from_u64(17)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;

    for value in [0, 1, 17, 2020, 1 << 20, 1 << 30] {
        let msg = encode::encode_constant(&params, value);
        let ct = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler)?;
        let decoded = decode::decrypt(&params, &keys.secret_key, &ct)?;
        assert_eq!(decoded.coeffs()[0], value);
    }

    Ok(())
}

#[test]
fn preset_128bit_parameters_match_estimated_shape_and_ntt_support() -> Result<()> {
    let params =
        LhssParams::preset_for_message_bits_with_security(128, LhssSecurityLevel::Bits128)?;
    assert_eq!(params.degree, 1 << 15);
    assert_eq!(params.p.significant_bits(), 192);
    assert_eq!(params.q.significant_bits(), 406);
    assert_eq!(params.noise_bound, LhssParams::NOISE_BOUND);
    assert!(RnsRing::new(&params)?.uses_ntt_for_all_moduli());
    Ok(())
}

#[test]
fn preset_256bit_parameters_match_estimated_shape_and_ntt_support() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(256)?;
    assert_eq!(params.degree, 1 << 15);
    assert_eq!(params.p.significant_bits(), 320);
    assert_eq!(params.q.significant_bits(), 662);
    assert_eq!(params.noise_bound, LhssParams::NOISE_BOUND);
    assert!(RnsRing::new(&params)?.uses_ntt_for_all_moduli());
    Ok(())
}

#[test]
fn preset_128bit_encrypt_decrypt_large_constant_round_trip() -> Result<()> {
    let params =
        LhssParams::preset_for_message_bits_with_security(128, LhssSecurityLevel::Bits128)?
            .with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(18)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let value = Integer::from(Integer::from(&params.p << 1) - 98_765);
    let msg = encode::encode_coefficients(&params, [value.clone()])?;
    let ct = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler)?;
    let decoded = decode::decrypt(&params, &keys.secret_key, &ct)?;
    let expected = ((value % &params.p) + &params.p) % &params.p;
    assert_eq!(&decoded.coeffs()[0], &expected);
    assert!(decoded.coeffs()[1..].iter().all(|coeff| coeff == &0));
    Ok(())
}

#[test]
fn preset_256bit_encrypt_decrypt_large_constant_round_trip() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(256)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(19)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let value = Integer::from(Integer::from(&params.p << 1) + 123_456_789);
    let msg = encode::encode_coefficients(&params, [value.clone()])?;
    let ct = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler)?;
    let decoded = decode::decrypt(&params, &keys.secret_key, &ct)?;
    let expected = ((value % &params.p) + &params.p) % &params.p;
    assert_eq!(&decoded.coeffs()[0], &expected);
    assert!(decoded.coeffs()[1..].iter().all(|coeff| coeff == &0));
    Ok(())
}

#[test]
fn hss_ciphertext_add_mod_and_add_constant_match_plaintext_arithmetic() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(1)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(20)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)?;

    let ct1 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 40),
        &mut sampler,
    )?;
    let ct2 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 50),
        &mut sampler,
    )?;

    let combined = ct1.add_mod(&ct2, &params)?.add_constant(&params, 20)?;
    let t0 = eval::conv_hss_ctxt_to_share(&params, &combined, &s0)?;
    let t1 = eval::conv_hss_ctxt_to_share(&params, &combined, &s1)?;
    let result = decode::reconstruct_constant_u64(&params, &t0, &t1)?;
    assert_eq!(result, 110);
    Ok(())
}

#[test]
fn load_shares_match_standard_reconstruction() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(1)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(21)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)?;

    let ct = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, 40),
        &mut sampler,
    )?;

    let t0 = eval::conv_hss_ctxt_to_share(&params, &ct, &s0)?;
    let t1 = eval::conv_hss_ctxt_to_share(&params, &ct, &s1)?;
    let result = decode::reconstruct_constant_u64(&params, &t0, &t1)?;
    assert_eq!(result, 40);
    Ok(())
}

#[test]
fn branching_program_style_rms_pipeline_matches_plain_arithmetic() -> Result<()> {
    let params = LhssParams::preset_for_message_bits(1)?.with_noise_bound(64)?;
    let mut sampler = Sampler::seed_from_u64(22)?;
    let keys = keygen::keygen(&params, &mut sampler, HW)?;
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler)?;

    let x0 = 7u64;
    let x1 = 11u64;
    let x2 = 5u64;
    let x3 = 13u64;

    let ct0 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, x0 as i64),
        &mut sampler,
    )?;
    let ct1 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, x1 as i64),
        &mut sampler,
    )?;
    let ct2 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, x2 as i64),
        &mut sampler,
    )?;
    let ct3 = encode::hss_encrypt(
        &params,
        &keys.public_key,
        &encode::encode_constant(&params, x3 as i64),
        &mut sampler,
    )?;

    // This mirrors the README-level branching-program/RMS model:
    // load(input + input + constant), multiply by another input, then add a share.
    let load_ct = ct0.add_mod(&ct1, &params)?.add_constant(&params, 3)?;

    let t0_load = eval::conv_hss_ctxt_to_share(&params, &load_ct, &s0)?;
    let t1_load = eval::conv_hss_ctxt_to_share(&params, &load_ct, &s1)?;

    let t0_mul = eval::mult_hss_ctxt_and_share(&params, &ct2, &t0_load)?;
    let t1_mul = eval::mult_hss_ctxt_and_share(&params, &ct2, &t1_load)?;

    let t0_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s0)?;
    let t1_addend = eval::conv_hss_ctxt_to_share(&params, &ct3, &s1)?;

    let t0_out = eval::add_shares(&params, &t0_mul, &t0_addend)?;
    let t1_out = eval::add_shares(&params, &t1_mul, &t1_addend)?;

    let result = decode::reconstruct_constant_u64(&params, &t0_out, &t1_out)?;
    assert_eq!(result, x2 * (x0 + x1 + 3) + x3);
    Ok(())
}
