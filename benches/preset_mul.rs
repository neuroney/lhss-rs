use std::time::Duration;

use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion};
use lhss::hss::{encode, eval, keygen};
use lhss::poly::rns::RnsRing;
use lhss::{LhssParams, Sampler};

const PRESET_BITS: [usize; 6] = [1, 16, 32, 64, 128, 256];

fn bench_preset_mul(c: &mut Criterion) {
    let mut poly_group = c.benchmark_group("preset/poly_mul_rns_ntt");
    poly_group.sample_size(10);
    poly_group.warm_up_time(Duration::from_millis(300));
    poly_group.measurement_time(Duration::from_millis(750));

    for bits in PRESET_BITS {
        let params = LhssParams::preset_for_message_bits(bits)
            .unwrap()
            .with_noise_bound(64)
            .unwrap();
        let mut sampler = Sampler::seed_from_u64(30_000 + bits as u64).unwrap();
        let ring = RnsRing::new(&params).unwrap();
        let lhs = sampler.sample_uniform_rns_poly(&params).unwrap();
        let rhs = sampler.sample_uniform_rns_poly(&params).unwrap();

        poly_group.bench_with_input(BenchmarkId::from_parameter(bits), &bits, |b, _| {
            b.iter(|| black_box(ring.mul(black_box(&lhs), black_box(&rhs)).unwrap()))
        });
    }
    poly_group.finish();

    let mut eval_group = c.benchmark_group("preset/eval_mult_hss_ctxt_and_share");
    eval_group.sample_size(10);
    eval_group.warm_up_time(Duration::from_millis(300));
    eval_group.measurement_time(Duration::from_millis(750));

    for bits in PRESET_BITS {
        let params = LhssParams::preset_for_message_bits(bits)
            .unwrap()
            .with_noise_bound(64)
            .unwrap();
        let mut sampler = Sampler::seed_from_u64(40_000 + bits as u64).unwrap();
        let keys = keygen::keygen(
            &params,
            &mut sampler,
            LhssParams::SECRET_HAMMING_WEIGHT,
        )
        .unwrap();
        let (s0, _) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler).unwrap();
        let msg = encode::encode_constant(&params, 42);
        let ct = encode::hss_encrypt(&params, &keys.public_key, &msg, &mut sampler).unwrap();
        let share0 = eval::conv_hss_ctxt_to_share(&params, &ct, &s0).unwrap();

        eval_group.bench_with_input(BenchmarkId::from_parameter(bits), &bits, |b, _| {
            b.iter(|| {
                black_box(
                    eval::mult_hss_ctxt_and_share(
                        black_box(&params),
                        black_box(&ct),
                        black_box(&share0),
                    )
                    .unwrap(),
                )
            })
        });
    }
    eval_group.finish();
}

criterion_group!(preset_mul_benches, bench_preset_mul);
criterion_main!(preset_mul_benches);
