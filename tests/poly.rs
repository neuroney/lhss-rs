use lhss::poly::ring::Ring;
use lhss::poly::rns::{RnsPoly, RnsRing};
use lhss::LhssParams;
use rug::Integer;

#[test]
fn poly_add_sub_scalar_are_modular() {
    let ring = Ring::new(4, Integer::from(17));
    let a = ring.from_coeffs_mod([1, 16, 3, 4]).unwrap();
    let b = ring.from_coeffs_mod([16, 2, 14, 4]).unwrap();

    assert_eq!(ring.add(&a, &b).unwrap().coeffs(), &[0, 1, 0, 8]);
    assert_eq!(ring.sub(&a, &b).unwrap().coeffs(), &[2, 14, 6, 0]);
    assert_eq!(ring.scalar_mul(&a, 3).coeffs(), &[3, 14, 9, 12]);
}

#[test]
fn naive_mul_uses_negacyclic_reduction() {
    let ring = Ring::new(4, Integer::from(17));
    let a = ring.from_coeffs_mod([1, 0, 0, 1]).unwrap();
    let x = ring.from_coeffs_mod([0, 1, 0, 0]).unwrap();

    let product = ring.mul(&a, &x).unwrap();
    assert_eq!(product.coeffs(), &[16, 1, 0, 0]);
}

#[test]
fn multiplication_reduces_all_coefficients() {
    let ring = Ring::new(4, Integer::from(17));
    let a = ring.from_coeffs_mod([5, 6, 7, 8]).unwrap();
    let b = ring.from_coeffs_mod([2, 3, 4, 5]).unwrap();

    let product = ring.mul(&a, &b).unwrap();
    assert_eq!(product.coeffs(), &[13, 11, 12, 1]);
}

#[test]
fn rns_ring_uses_ntt_for_preset_1_and_matches_bigint_oracle() {
    let params = LhssParams::preset_for_message_bits(1)
        .unwrap()
        .with_noise_bound(64)
        .unwrap();
    let ring_rns = RnsRing::new(&params).unwrap();
    assert!(ring_rns.uses_ntt_for_all_moduli());

    let mut lhs = vec![0i64; params.degree];
    lhs[..4].copy_from_slice(&[5, 6, 7, 8]);
    let mut rhs = vec![0i64; params.degree];
    rhs[..4].copy_from_slice(&[2, 3, 4, 5]);

    let lhs_rns = RnsPoly::from_i64_coeffs_mod_q(&params, &lhs).unwrap();
    let rhs_rns = RnsPoly::from_i64_coeffs_mod_q(&params, &rhs).unwrap();
    let product_rns = ring_rns.mul(&lhs_rns, &rhs_rns).unwrap();

    let ring_big = Ring::new(params.degree, params.q.clone());
    let lhs_big = ring_big.from_coeffs_mod(lhs).unwrap();
    let rhs_big = ring_big.from_coeffs_mod(rhs).unwrap();
    let product_big = ring_big.mul(&lhs_big, &rhs_big).unwrap();

    for j in 0..params.degree {
        assert_eq!(
            product_rns.reconstruct_coefficient_q(&params, j).unwrap(),
            product_big.coeffs()[j]
        );
    }
}

#[test]
fn asymmetric_scale_round_and_lift_fast_path_matches_generic_path() {
    for bits in [64usize, 128, 256] {
        let params = LhssParams::preset_for_message_bits(bits)
            .unwrap()
            .with_noise_bound(64)
            .unwrap();
        let delta_half_floor = Integer::from(&params.delta / 2);
        let samples = [
            Integer::from(0),
            Integer::from(1),
            Integer::from(-1),
            Integer::from(&delta_half_floor - 1),
            Integer::from(&delta_half_floor),
            Integer::from(&delta_half_floor + 1),
            Integer::from(&params.delta - 1),
            Integer::from(&params.delta),
            Integer::from(&params.q_half_floor),
            Integer::from(&params.q_half_ceil),
            Integer::from(&params.q - 1),
        ];

        for sample in samples {
            let raw = RnsPoly::constant(&params, &sample);
            let generic = RnsPoly::from_p_lift(
                &params,
                &raw.scale_round_asymmetric_q_to_p(&params).unwrap(),
            )
            .unwrap();
            let fast = raw.scale_round_asymmetric_and_lift_to_q(&params).unwrap();

            assert_eq!(fast, generic, "message bits = {bits}, sample = {sample}");
        }
    }
}

#[test]
fn centered_scale_round_matches_asymmetric_path() {
    let params = LhssParams::preset_for_message_bits(64)
        .unwrap()
        .with_noise_bound(64)
        .unwrap();
    let samples = [
        Integer::from(0),
        Integer::from(1),
        Integer::from(&params.delta - 1),
        Integer::from(&params.delta),
        Integer::from(&params.q_half_floor),
        Integer::from(&params.q_half_ceil),
        Integer::from(&params.q - 1),
    ];

    for sample in samples {
        let raw = RnsPoly::constant(&params, &sample);
        assert_eq!(
            raw.scale_round_centered_q_to_p(&params).unwrap(),
            raw.scale_round_asymmetric_q_to_p(&params).unwrap()
        );
    }
}

#[test]
fn add_reduce_to_p_matches_add_then_reduce() {
    let params = LhssParams::preset_for_message_bits(64)
        .unwrap()
        .with_noise_bound(64)
        .unwrap();

    let mut lhs = vec![0i64; params.degree];
    lhs[..5].copy_from_slice(&[-17, 1, 12345, -23456, 7]);
    let mut rhs = vec![0i64; params.degree];
    rhs[..5].copy_from_slice(&[9, -2, 34567, 45678, -11]);

    let lhs_rns = RnsPoly::from_i64_coeffs_mod_q(&params, &lhs).unwrap();
    let rhs_rns = RnsPoly::from_i64_coeffs_mod_q(&params, &rhs).unwrap();

    assert_eq!(
        lhs_rns.add_reduce_to_p(&rhs_rns, &params).unwrap(),
        lhs_rns
            .add_mod(&rhs_rns, &params)
            .unwrap()
            .reduce_to_p(&params)
            .unwrap()
    );
}
