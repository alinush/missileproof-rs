# MissileProof implementation to Rust

To read the paper, use the `ck` tool in `~/repos/ck`.
It has its own CLAUDE.md.

The paper's citation key is GWHW24, so it is in ~/Dropbox/Papers/GWHW24.pdf

## Attempt 0

**Step 1:** Read the paper, as described above.

**Step 2:** Tell me what elliptic curve library (or libraries?) they are using, what choice(s?) of curves and what choices of polynomial commitment schemes (PCS).

**Step 3:** Use arkworks 0.5.0 to implement MissileProof *fully* using KZG over BLS12-381. Use the academic paper as a reference.

For KZG inspiration, see `~/repos/aptos-core/crates/aptos-dkg/src/pcs/univariate_kzg.rs` (or nearby).

### Performance requirements

- **Maximize MSM batching:** Combine separate MSMs into a single MSM wherever possible. Never do multiple small MSMs when one large MSM would suffice.
- **Maximize multi-pairing usage:** Combine separate pairing checks into a single multi-pairing using random linear combination tricks. The verifier should ideally do one `multi_pairing` call for the entire proof, not individual pairings per opening proof.

### What "optimal" means

The implementation is NOT yet optimal. Here is what optimal means:

1. **Defer MSMs using representations.** Functions that compute group elements via MSM should return a "representation" (a vector of bases and a vector of scalars of the same length) instead of eagerly computing the MSM. Callers that combine multiple MSM results (e.g., adding them, or scaling one and adding to another) should merge the representations and compute a single MSM at the end.

   **Current status:** In the current proof format, all 14 prover MSM results are stored independently in the proof struct — no MSM result is ever added to or combined with another. So with this proof format, there's no wasted MSM work.

   **The real optimization is to change the proof format.** Three groups of polynomials are opened at the same point:
   - m(X,Y) and u(X,Y) at (τ_x, τ_y): could batch into 1 bivariate open instead of 2 → **saves ~l·n MSM work**
   - f(X) and e(X) at τ_x: could batch into 1 univariate open instead of 2 → saves ~l
   - q(Y) and g(Y) at τ_y: could batch into 1 univariate open instead of 2 → saves ~3n

   Batching uses a random linear combination: derive challenge α, form combined = poly₁ + α·poly₂, do one open. This reduces total prover MSM work from ~4·l·n to ~3·l·n, and saves 4 G1 proof elements. The dominant saving is batching the two bivariate opens.

   For the verifier: the 3-bucket MSM structure (one per distinct G2 element) is already correct. With batched openings, each bucket has fewer entries but the multi_pairing stays at 3 terms.

2. **Batch multi-pairings in the verifier.** Already done: the verifier groups all KZG opening checks into 3 G1 buckets (one per distinct G2 element) using random linear combination, then does a single `multi_pairing` of 3 terms. The random coefficients are sampled locally (not via Fiat-Shamir, since this is a verifier-only optimization).

3. **Use FFTs everywhere.** Replace all naive polynomial multiplications with FFT-based multiplication. Replace multi-point evaluations over structured domains (like evaluating a polynomial at all points of H_n) with FFT instead of repeated Horner evaluations. Currently done for: bivariate polynomial multiply (2D FFT), univariate poly_mul, and the M*'(τ_r, X) computation (FFT + fold for degree > n).

## Updating the DeKART blogpost with benchmarks

The DeKART ZK blogpost at `~/repos/alinush.github.io/_posts/2025-09-30-univariate-dekart-zk.md` has comparison tables for Bulletproofs, DeKART, and MissileProof.

**Benchmark infrastructure:**
- DeKART benchmarks: `~/repos/aptos-core/crates/aptos-dkg/benches/range_proof.rs`
- Bulletproofs benchmarks: `~/repos/aptos-core/crates/aptos-crypto/benches/bulletproofs.rs`
- Run script: `~/repos/aptos-core/crates/aptos-crypto/benches/run-range-proof-benches.sh`
- Table generator: `~/repos/aptos-core/crates/aptos-crypto/benches/print-range-proof-markdown-table.py`
- MissileProof benchmarks: `~/repos/CCS2024-MissileProof/missileproof-rs/benches/missileproof_bench.rs`

**How to re-run & update (all schemes):**
1. Ensure `BATCH_SIZES` in `range_proof.rs` in aptos-dkg is `[1, 3, 7, 15, 31, 63, 127, 255, 511, 1023, 2047]` (blog post values)
2. Run `cd ~/repos/aptos-core/crates/aptos-crypto/benches && ./run-range-proof-benches.sh -b` (with Bulletproofs)
3. Run MissileProof benchmarks: `cd ~/repos/CCS2024-MissileProof/missileproof-rs && cargo bench --bench missileproof_bench`
4. Collect MissileProof CSV data via `cargo criterion-means` in the MissileProof repo
5. Feed combined CSV into `benches/print-range-proof-markdown-table.py` in this repo 
6. Paste tables into the blogpost

**How to re-run only DeKART:**
- Run `./run-range-proof-benches.sh` (no `-b` flag, skips Bulletproofs) in aptos-crypto

**How to re-run only MissileProof:**
- Run `cargo bench --bench missileproof_bench` in this repo
- Extract CSV, regenerate tables using the Python script in benches/ in this repo

**How to re-run only Bulletproofs:**
- Run `./run-range-proof-benches.sh -b` in aptos-crypto and answer 'n' to skip re-running (uses cached DeKART results)
