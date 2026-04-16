use lhss::arith::bigint::centered_lift;
use lhss::{LhssParams, Sampler};
use rug::Integer;

#[test]
fn fixed_seed_sampling_is_reproducible() {
    let params = LhssParams::preset_for_message_bits(1).unwrap();
    let mut s0 = Sampler::seed_from_u64(7).unwrap();
    let mut s1 = Sampler::seed_from_u64(7).unwrap();

    let p0 = s0.sample_uniform_poly(params.degree, &params.q).unwrap();
    let p1 = s1.sample_uniform_poly(params.degree, &params.q).unwrap();
    assert_eq!(p0, p1);
}

#[test]
fn ternary_hamming_weight_is_exact() {
    let params = LhssParams::preset_for_message_bits(1).unwrap();
    let mut sampler = Sampler::seed_from_u64(8).unwrap();
    let poly = sampler
        .sample_ternary_with_hamming_weight(params.degree, &params.q, 4)
        .unwrap();

    let non_zero = poly
        .coeffs()
        .iter()
        .filter(|coeff| **coeff != Integer::from(0))
        .count();
    assert_eq!(non_zero, 4);
}

#[test]
fn noise_sampler_respects_bound_after_centering() {
    let params = LhssParams::preset_for_message_bits(1)
        .unwrap()
        .with_noise_bound(64)
        .unwrap();
    let mut sampler = Sampler::seed_from_u64(9).unwrap();
    let noise = sampler.sample_noise_poly(&params);

    for coeff in noise.coeffs() {
        let centered = centered_lift(coeff, &params.q);
        assert!(centered >= -64);
        assert!(centered <= 64);
    }
}
