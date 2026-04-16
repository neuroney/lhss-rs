# lhss-rs

A Rust implementation of lattice-based homomorphic secret sharing (LHSS),
adapted from [`uishi/LHSS`](https://github.com/uishi/LHSS) and based on [BKS19].

[BKS19]: Elette Boyle, Lisa Kohl and Peter Scholl, 
*Homomorphic Secret Sharing from Lattices Without FHE*, 
in *EUROCRYPT 2019*.
DOI: [10.1007/978-3-030-17656-3_1](https://doi.org/10.1007/978-3-030-17656-3_1)

This repository is **not** for production use; it is not extensively tested.

## Rust Version

Tested with `rustc 1.94.1`. Use Rust `1.94` or newer.

## Build

```bash
cargo build
cargo test
cargo run --release --example minimal
```

The minimal example computes:

```bash
40 * 50 + 26 = 2026
```

## Benchmarks

```bash
cargo bench --bench protocol
cargo bench --bench preset_mul
```

- `protocol` measures the protocol hot path on the `b_max = 1` preset, with
  sampler setup kept out of the timed region
- `preset_mul` measures multiplication cost across all parameter presets

## Parameter Selection

The preset chains in [`src/params.rs`](src/params.rs) are generated from the
Sage/Python scripts [`param_est/LPR_HSS.py`](param_est/LPR_HSS.py). These scripts depend on the
LWE estimator (`lattice-estimator`); the current script expects that checkout
to be available at `../lattice-estimator`.

Example:

```bash
sage -python ./param_est/LPR_HSS.py --all --m n --full 0 --txt lhss_all.txt
```

## Caveats
Pseudorandom functions are derived from a seeded `ChaCha20Rng` sampler, so the present
behavior is "seeded RNG-driven sampling" rather than an explicit keyed PRF
construction with domain separation.
