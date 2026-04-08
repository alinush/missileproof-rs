# MissileProof (Rust)

A Rust implementation of MissileProof [GWHW24], a **non**-zero-knowledge range proof for polynomial-based vector commitments, using KZG over BLS12-381 via arkworks 0.5.0.

## Proof size

The proof is **constant-size** (independent of vector length and bit width):

```
 9 G1 × 48 bytes = 432 bytes
 8 Fr × 32 bytes = 256 bytes
 0 G2             =   0 bytes
─────────────────────────────
Total:              688 bytes
```

The vector commitment `cm_f` is the *statement*, not part of the proof.
Opening proofs are batched by evaluation point (3 batched proofs instead of 7 individual).

To print the proof size breakdown:

```bash
cargo test print_proof_size -- --ignored --nocapture
```

## Tests

```bash
cargo test
```

## Benchmarks

Benchmark parameters match the [DeKART blog post](https://alinush.github.io/dekart#benchmarks-for-b2-over-bls12-381), where `ell` is the bit width (values in `[0, 2^ell)`) and `n` is the vector size.

```bash
cargo bench --bench missileproof_bench            # run all
cargo bench --bench missileproof_bench -- "ell=16" # filter by bit width
```
