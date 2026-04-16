use lhss::arith::bigint::{
    centered_lift, div_round_nearest_ties_away, mod_add, mod_mul, mod_reduce, mod_sub,
    scale_round_asymmetric, scale_round_centered,
};
use lhss::arith::u64::{
    add_u64_with_carry, mul_mod, mul_mod_shoup, mul_u64_wide, shoup_precompute,
};
use lhss::LhssParams;
use rug::Integer;

#[test]
fn mod_reduce_uses_canonical_interval() {
    let q = Integer::from(17);
    assert_eq!(mod_reduce(&Integer::from(-1), &q), 16);
    assert_eq!(mod_reduce(&Integer::from(34), &q), 0);
    assert_eq!(mod_reduce(&Integer::from(18), &q), 1);
}

#[test]
fn modular_add_sub_mul_are_canonical() {
    let q = Integer::from(17);
    assert_eq!(mod_add(&Integer::from(14), &Integer::from(5), &q), 2);
    assert_eq!(mod_sub(&Integer::from(3), &Integer::from(9), &q), 11);
    assert_eq!(mod_mul(&Integer::from(8), &Integer::from(9), &q), 4);
}

#[test]
fn centered_lift_matches_documented_interval() {
    let q = Integer::from(17);
    assert_eq!(centered_lift(&Integer::from(8), &q), 8);
    assert_eq!(centered_lift(&Integer::from(9), &q), -8);
    assert_eq!(centered_lift(&Integer::from(16), &q), -1);
}

#[test]
fn scale_round_asymmetric_maps_delta_multiples() {
    let p = Integer::from(257);
    let q = Integer::from(257 * 1024);
    let delta = Integer::from(1024);
    let mut encoded = Integer::from(42);
    encoded *= &delta;
    assert_eq!(scale_round_asymmetric(&encoded, &q, &p), 42);
}

#[test]
fn signed_rounding_uses_ties_away_from_zero() {
    assert_eq!(
        div_round_nearest_ties_away(&Integer::from(4), &Integer::from(7)),
        1
    );
    assert_eq!(
        div_round_nearest_ties_away(&Integer::from(-4), &Integer::from(7)),
        -1
    );
    assert_eq!(
        div_round_nearest_ties_away(&Integer::from(3), &Integer::from(7)),
        0
    );
}

#[test]
fn portable_u64_helpers_do_not_require_x86_intrinsics() {
    assert_eq!(add_u64_with_carry(u64::MAX, 1), (0, 1));
    assert_eq!(mul_u64_wide(u64::MAX, u64::MAX), (1, u64::MAX - 1));
    assert_eq!(mul_mod(8, 9, 17), 4);
}

#[test]
fn shoup_constant_multiply_matches_generic_reduction() {
    let modulus = 2_199_023_190_017u64;
    let rhs = 1_234_567_890_123u64 % modulus;
    let rhs_shoup = shoup_precompute(rhs, modulus);

    for lhs in [0u64, 1, 17, 42, modulus / 2, modulus - 1] {
        assert_eq!(
            mul_mod_shoup(lhs, rhs, rhs_shoup, modulus),
            mul_mod(lhs, rhs, modulus)
        );
    }
}

#[test]
fn canonical_scale_round_fast_paths_match_generic_helpers() {
    let params = LhssParams::preset_for_message_bits(64).unwrap();
    let samples = [
        Integer::from(0),
        Integer::from(1),
        Integer::from(2),
        Integer::from(&params.q_half_floor),
        Integer::from(&params.q_half_ceil),
        Integer::from(&params.q - 1),
        Integer::from(&params.delta),
        Integer::from(Integer::from(&params.delta << 1) + 123),
    ];

    for sample in samples {
        assert_eq!(
            params.scale_round_asymmetric_canonical(&sample),
            scale_round_asymmetric(&sample, &params.q, &params.p)
        );
        assert_eq!(
            params.scale_round_centered_canonical(&sample),
            scale_round_centered(&sample, &params.q, &params.p)
        );
    }
}

#[test]
fn centered_and_asymmetric_scale_round_are_identical_mod_p() {
    let params = LhssParams::preset_for_message_bits(64).unwrap();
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
        assert_eq!(
            params.scale_round_centered_canonical(&sample),
            params.scale_round_asymmetric_canonical(&sample)
        );
        assert_eq!(
            scale_round_centered(&sample, &params.q, &params.p),
            scale_round_asymmetric(&sample, &params.q, &params.p)
        );
    }
}
