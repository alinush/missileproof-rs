use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use missileproof::protocol::{self, Params, MissileProof};
use missileproof::kzg::UniKzgCommitment;
use ark_std::test_rng;

/// Benchmark parameters matching the DeKART blog post.
///
/// DeKART naming convention (used in benchmark labels):
///   ℓ (ell) = bit width, i.e., values lie in [0, 2^ℓ)
///   n       = vector size (number of values to range-prove)
///
/// MissileProof paper convention (used internally):
///   l = vector length    ← corresponds to DeKART's n
///   n = bit width        ← corresponds to DeKART's ℓ
///
/// MissileProof requires both to be powers of 2.
/// DeKART benchmarks vector sizes 1,3,7,...,2047 — we round up to the next power of 2.

/// Generate a random vector of `count` values in [0, 2^bit_width).
fn random_vector(count: usize, bit_width: usize, rng: &mut impl rand::Rng) -> Vec<u64> {
    if bit_width >= 64 {
        (0..count).map(|_| rng.gen()).collect()
    } else {
        let max = 1u64 << bit_width;
        (0..count).map(|_| rng.gen_range(0..max)).collect()
    }
}

// DeKART blog vector sizes (before rounding to power of 2)
const DEKART_VECTOR_SIZES: &[usize] = &[1, 3, 7, 15, 31, 63, 127, 255, 511, 1023, 2047];
const BIT_WIDTHS: &[usize] = &[8, 16, 32, 64];

/// Cached setup data for a given (vec_len, ell) pair.
struct SetupData {
    params: Params,
    v: Vec<u64>,
    cm_f: UniKzgCommitment,
    proof: MissileProof,
}

fn get_setup(vec_len: usize, ell: usize) -> SetupData {
    let rng = &mut test_rng();
    let params = Params::setup(vec_len, ell, rng);
    let v = random_vector(vec_len, ell, rng);
    let cm_f = protocol::commit(&params, &v);
    let proof = protocol::prove(&params, &cm_f, &v);
    SetupData { params, v, cm_f, proof }
}

fn bench_prove(c: &mut Criterion) {
    for &ell in BIT_WIDTHS {
        let mut group = c.benchmark_group(format!("prove/ell={ell}"));
        group.sample_size(10);

        for &vec_size in DEKART_VECTOR_SIZES {
            let vec_len = vec_size.next_power_of_two();
            if vec_len * ell > 128 * 1024 {
                continue;
            }

            group.bench_function(
                BenchmarkId::from_parameter(format!("n={vec_size}")),
                |b| {
                    let setup = get_setup(vec_len, ell);
                    b.iter(|| protocol::prove(&setup.params, &setup.cm_f, &setup.v));
                },
            );
        }
        group.finish();
    }
}

fn bench_verify(c: &mut Criterion) {
    for &ell in BIT_WIDTHS {
        let mut group = c.benchmark_group(format!("verify/ell={ell}"));
        group.sample_size(10);

        for &vec_size in DEKART_VECTOR_SIZES {
            let vec_len = vec_size.next_power_of_two();
            if vec_len * ell > 128 * 1024 {
                continue;
            }

            group.bench_function(
                BenchmarkId::from_parameter(format!("n={vec_size}")),
                |b| {
                    let setup = get_setup(vec_len, ell);
                    let rng = &mut test_rng();
                    b.iter(|| protocol::verify(&setup.params, &setup.cm_f, &setup.proof, rng));
                },
            );
        }
        group.finish();
    }
}

criterion_group!(benches, bench_prove, bench_verify);
criterion_main!(benches);
