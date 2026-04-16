use criterion::{black_box, criterion_group, criterion_main, BatchSize, Criterion};
use lhss::hss::{decode, encode, eval, keygen};
use lhss::poly::rns::RnsRing;
use lhss::{LhssParams, Sampler};

fn bench_protocol(c: &mut Criterion) {
    let params = LhssParams::preset_for_message_bits(1)
        .unwrap()
        .with_noise_bound(64)
        .unwrap();

    c.bench_function("keygen/generate_keypair", |b| {
        b.iter_batched(
            || Sampler::seed_from_u64(100).unwrap(),
            |mut sampler| {
                keygen::keygen(
                    black_box(&params),
                    &mut sampler,
                    LhssParams::SECRET_HAMMING_WEIGHT,
                )
                .unwrap()
            },
            BatchSize::SmallInput,
        )
    });

    let mut sampler = Sampler::seed_from_u64(101).unwrap();
    let keys = keygen::keygen(
        &params,
        &mut sampler,
        LhssParams::SECRET_HAMMING_WEIGHT,
    )
    .unwrap();
    let (s0, s1) = keygen::share_secret_key(&params, &keys.secret_key, &mut sampler).unwrap();
    let msg = encode::encode_constant(&params, 42);
    let msg_rhs = encode::encode_constant(&params, 7);
    let ct_dec = encode::encrypt(&params, &keys.public_key, &msg, &mut sampler).unwrap();
    let ct = encode::hss_encrypt(&params, &keys.public_key, &msg, &mut sampler).unwrap();
    let ct_rhs = encode::hss_encrypt(&params, &keys.public_key, &msg_rhs, &mut sampler).unwrap();
    let share0 = eval::conv_hss_ctxt_to_share(&params, &ct, &s0).unwrap();

    c.bench_function("encode/hss_encrypt", |b| {
        b.iter_batched(
            || Sampler::seed_from_u64(102).unwrap(),
            |mut local_sampler| {
                encode::hss_encrypt(
                    black_box(&params),
                    black_box(&keys.public_key),
                    black_box(&msg),
                    &mut local_sampler,
                )
                .unwrap()
            },
            BatchSize::SmallInput,
        )
    });

    c.bench_function("ciphertext/hss_add_mod", |b| {
        b.iter(|| ct.add_mod(black_box(&ct_rhs), black_box(&params)).unwrap())
    });

    c.bench_function("ciphertext/hss_add_constant", |b| {
        b.iter(|| ct.add_constant(black_box(&params), 7).unwrap())
    });

    c.bench_function("eval/conv_hss_ctxt_to_share", |b| {
        b.iter(|| {
            eval::conv_hss_ctxt_to_share(black_box(&params), black_box(&ct), black_box(&s0))
                .unwrap()
        })
    });

    c.bench_function("eval/mult_hss_ctxt_and_share", |b| {
        b.iter(|| {
            eval::mult_hss_ctxt_and_share(black_box(&params), black_box(&ct), black_box(&share0))
                .unwrap()
        })
    });

    c.bench_function("decode/decrypt", |b| {
        b.iter(|| {
            decode::decrypt(
                black_box(&params),
                black_box(&keys.secret_key),
                black_box(&ct_dec),
            )
            .unwrap()
        })
    });

    let out0 = eval::conv_hss_ctxt_to_share(&params, &ct, &s0).unwrap();
    let out1 = eval::conv_hss_ctxt_to_share(&params, &ct, &s1).unwrap();
    c.bench_function("decode/reconstruct", |b| {
        b.iter(|| {
            decode::reconstruct_constant_u64(black_box(&params), black_box(&out0), black_box(&out1))
                .unwrap()
        })
    });

    c.bench_function("decode/reconstruct_poly", |b| {
        b.iter(|| {
            decode::reconstruct_message(black_box(&params), black_box(&out0), black_box(&out1))
                .unwrap()
        })
    });

    let ring_rns = RnsRing::new(&params).unwrap();
    let a_rns = sampler.sample_uniform_rns_poly(&params).unwrap();
    let b_rns = sampler.sample_uniform_rns_poly(&params).unwrap();
    c.bench_function("poly_mul_rns_ntt", |b| {
        b.iter(|| ring_rns.mul(black_box(&a_rns), black_box(&b_rns)).unwrap())
    });
}

criterion_group!(benches, bench_protocol);
criterion_main!(benches);
