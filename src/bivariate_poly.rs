use ark_ff::{FftField, Field, Zero};
use ark_poly::{
    DenseUVPolynomial, EvaluationDomain, Polynomial, Radix2EvaluationDomain,
    univariate::DensePolynomial,
};

/// A bivariate polynomial m(X,Y) = Σ_{i,j} c_{i,j} X^i Y^j
///
/// Represented as a vector of univariate polynomials in Y, one per X-degree:
///   coeffs_x[i] is the polynomial in Y that is the coefficient of X^i.
///
/// So m(X,Y) = Σ_i coeffs_x[i](Y) · X^i
#[derive(Clone, Debug)]
pub struct BivariatePoly<F: Field> {
    /// coeffs_x[i] = polynomial in Y, coefficient of X^i
    pub coeffs_x: Vec<DensePolynomial<F>>,
}

impl<F: Field> BivariatePoly<F> {
    /// Create from a 2D coefficient matrix. coeffs[i][j] = coefficient of X^i Y^j.
    pub fn from_coeffs(coeffs: Vec<Vec<F>>) -> Self {
        let coeffs_x = coeffs
            .into_iter()
            .map(|row| DensePolynomial::from_coefficients_vec(row))
            .collect();
        Self { coeffs_x }
    }

    /// Max degree in X (number of X-coefficients minus 1, or 0 if empty).
    pub fn deg_x(&self) -> usize {
        if self.coeffs_x.is_empty() {
            0
        } else {
            self.coeffs_x.len() - 1
        }
    }

    /// Max degree in Y across all X-coefficients.
    pub fn deg_y(&self) -> usize {
        self.coeffs_x
            .iter()
            .map(|p| if p.is_zero() { 0 } else { p.degree() })
            .max()
            .unwrap_or(0)
    }

    /// Construct from evaluations on H_l × H_n via 2D IFFT.
    ///
    /// evals[i][j] = m(a_i, b_j) where a_i ∈ H_l, b_j ∈ H_n.
    /// H_l and H_n are multiplicative subgroups of sizes l and n (powers of 2).
    pub fn from_evaluations(
        domain_x: &Radix2EvaluationDomain<F>,
        domain_y: &Radix2EvaluationDomain<F>,
        evals: &[Vec<F>],
    ) -> Self
    where
        F: FftField,
    {
        let l = domain_x.size();
        let n = domain_y.size();
        assert_eq!(evals.len(), l);
        for row in evals {
            assert_eq!(row.len(), n);
        }

        // Step 1: For each row i, IFFT over domain_y to get coefficients in Y
        let mut coeffs_at_x_evals: Vec<Vec<F>> = Vec::with_capacity(l);
        for i in 0..l {
            let y_coeffs = domain_y.ifft(&evals[i]);
            coeffs_at_x_evals.push(y_coeffs);
        }

        // Step 2: For each Y-degree j, collect the j-th coefficient across all rows,
        // then IFFT over domain_x to get coefficients in X for that Y-degree.
        let mut result_coeffs: Vec<Vec<F>> = vec![vec![]; l];
        for j in 0..n {
            let column: Vec<F> = (0..l).map(|i| {
                if j < coeffs_at_x_evals[i].len() {
                    coeffs_at_x_evals[i][j]
                } else {
                    F::zero()
                }
            }).collect();
            let x_coeffs = domain_x.ifft(&column);
            for i in 0..l {
                if result_coeffs[i].len() <= j {
                    result_coeffs[i].resize(j + 1, F::zero());
                }
                result_coeffs[i][j] = x_coeffs[i];
            }
        }

        Self::from_coeffs(result_coeffs)
    }

    /// Evaluate m(x, y) at a specific point.
    pub fn evaluate(&self, x: &F, y: &F) -> F {
        // Horner's method in X: accumulate from highest degree down
        let mut result = F::zero();
        for i in (0..self.coeffs_x.len()).rev() {
            result *= x;
            result += self.coeffs_x[i].evaluate(y);
        }
        result
    }

    /// Partial evaluation at X = x, returning a univariate polynomial in Y.
    /// m(x, Y) = Σ_i coeffs_x[i](Y) · x^i
    pub fn evaluate_at_x(&self, x: &F) -> DensePolynomial<F> {
        if self.coeffs_x.is_empty() {
            return DensePolynomial::zero();
        }

        let max_y_len = self.coeffs_x.iter().map(|p| p.coeffs().len()).max().unwrap_or(0);
        let mut result = vec![F::zero(); max_y_len];

        let mut x_pow = F::one();
        for poly_y in &self.coeffs_x {
            for (j, c) in poly_y.coeffs().iter().enumerate() {
                result[j] += x_pow * c;
            }
            x_pow *= x;
        }

        DensePolynomial::from_coefficients_vec(result)
    }

    /// Partial evaluation at Y = y, returning a univariate polynomial in X.
    /// m(X, y) = Σ_i coeffs_x[i](y) · X^i
    pub fn evaluate_at_y(&self, y: &F) -> DensePolynomial<F> {
        let x_coeffs: Vec<F> = self.coeffs_x
            .iter()
            .map(|p| p.evaluate(y))
            .collect();
        DensePolynomial::from_coefficients_vec(x_coeffs)
    }

    /// Multiply two bivariate polynomials using 2D FFT.
    ///
    /// Cost: O(LN · log(LN)) where L, N are the padded domain sizes,
    /// instead of O(l²n²) for the naive approach.
    pub fn mul(&self, other: &Self) -> Self
    where
        F: FftField,
    {
        if self.coeffs_x.is_empty() || other.coeffs_x.is_empty() {
            return Self { coeffs_x: vec![] };
        }

        let result_deg_x = self.deg_x() + other.deg_x();
        let result_deg_y = self.deg_y() + other.deg_y();

        // We need evaluation domains large enough to avoid aliasing.
        let domain_x = Radix2EvaluationDomain::<F>::new(result_deg_x + 1).unwrap();
        let domain_y = Radix2EvaluationDomain::<F>::new(result_deg_y + 1).unwrap();
        let lx = domain_x.size();
        let ly = domain_y.size();

        // Convert both polynomials to 2D evaluation form:
        // Step 1: FFT each X-coefficient (a polynomial in Y) over domain_y.
        // Step 2: For each Y-evaluation point, FFT the resulting column over domain_x.
        let evals_a = self.to_2d_evals(&domain_x, &domain_y, lx, ly);
        let evals_b = other.to_2d_evals(&domain_x, &domain_y, lx, ly);

        // Pointwise multiply in evaluation form.
        let mut evals_c = vec![vec![F::zero(); ly]; lx];
        for i in 0..lx {
            for j in 0..ly {
                evals_c[i][j] = evals_a[i][j] * evals_b[i][j];
            }
        }

        // Convert back to coefficient form via 2D IFFT.
        // Step 1: IFFT each row (over domain_y).
        let mut coeffs_at_x_evals: Vec<Vec<F>> = Vec::with_capacity(lx);
        for i in 0..lx {
            coeffs_at_x_evals.push(domain_y.ifft(&evals_c[i]));
        }

        // Step 2: For each Y-degree j, IFFT the column over domain_x.
        let mut result_coeffs: Vec<Vec<F>> = vec![vec![F::zero(); result_deg_y + 1]; result_deg_x + 1];
        for j in 0..=result_deg_y {
            let column: Vec<F> = (0..lx).map(|i| {
                if j < coeffs_at_x_evals[i].len() {
                    coeffs_at_x_evals[i][j]
                } else {
                    F::zero()
                }
            }).collect();
            let x_coeffs = domain_x.ifft(&column);
            for i in 0..=result_deg_x {
                result_coeffs[i][j] = x_coeffs[i];
            }
        }

        Self::from_coeffs(result_coeffs)
    }

    /// Convert to 2D evaluation form on domain_x × domain_y.
    fn to_2d_evals(
        &self,
        domain_x: &Radix2EvaluationDomain<F>,
        domain_y: &Radix2EvaluationDomain<F>,
        lx: usize,
        ly: usize,
    ) -> Vec<Vec<F>>
    where
        F: FftField,
    {
        // Step 1: FFT each X-coefficient polynomial over domain_y.
        let mut y_evals: Vec<Vec<F>> = Vec::with_capacity(self.coeffs_x.len());
        for poly_y in &self.coeffs_x {
            let mut padded = poly_y.coeffs().to_vec();
            padded.resize(ly, F::zero());
            y_evals.push(domain_y.fft(&padded));
        }
        // Pad with zero rows up to lx.
        while y_evals.len() < lx {
            y_evals.push(vec![F::zero(); ly]);
        }

        // Step 2: For each Y-evaluation index j, FFT the column over domain_x.
        let mut result = vec![vec![F::zero(); ly]; lx];
        for j in 0..ly {
            let column: Vec<F> = (0..lx).map(|i| y_evals[i][j]).collect();
            let x_evals = domain_x.fft(&column);
            for i in 0..lx {
                result[i][j] = x_evals[i];
            }
        }
        result
    }

    /// Subtract a univariate polynomial p(Y) from the X^0 component.
    /// Returns m(X,Y) - p(Y).
    pub fn sub_univariate_y(&self, p: &DensePolynomial<F>) -> Self {
        let mut result = self.clone();
        if result.coeffs_x.is_empty() {
            // -p(Y) as X^0 component
            let neg: Vec<F> = p.coeffs().iter().map(|c| -(*c)).collect();
            result.coeffs_x.push(DensePolynomial::from_coefficients_vec(neg));
        } else {
            // Subtract from existing X^0 component
            let existing = &result.coeffs_x[0];
            let max_len = existing.coeffs().len().max(p.coeffs().len());
            let mut new_coeffs = vec![F::zero(); max_len];
            for (j, c) in existing.coeffs().iter().enumerate() {
                new_coeffs[j] += c;
            }
            for (j, c) in p.coeffs().iter().enumerate() {
                new_coeffs[j] -= c;
            }
            result.coeffs_x[0] = DensePolynomial::from_coefficients_vec(new_coeffs);
        }
        result
    }

    /// Subtract a univariate polynomial f(X) from the Y^0 coefficients.
    /// For each X-power i, subtracts f_i from the Y^0 coefficient of coeffs_x[i].
    /// Returns m(X,Y) - f(X) (where f(X) is embedded as f(X)·Y^0).
    pub fn sub_univariate_x_from_y0(&self, f_x: &DensePolynomial<F>) -> Self {
        let mut result = self.clone();
        for (i, fi) in f_x.coeffs().iter().enumerate() {
            while result.coeffs_x.len() <= i {
                result.coeffs_x.push(DensePolynomial::zero());
            }
            let c = result.coeffs_x[i].coeffs();
            let mut new_coeffs = c.to_vec();
            if new_coeffs.is_empty() {
                new_coeffs.push(-*fi);
            } else {
                new_coeffs[0] -= fi;
            }
            result.coeffs_x[i] = DensePolynomial::from_coefficients_vec(new_coeffs);
        }
        result
    }

    /// Compute self + scalar * other.
    pub fn add_scaled(&self, scalar: &F, other: &Self) -> Self {
        let max_x = self.coeffs_x.len().max(other.coeffs_x.len());
        let mut result = Vec::with_capacity(max_x);
        for i in 0..max_x {
            let a = if i < self.coeffs_x.len() { &self.coeffs_x[i] } else { &DensePolynomial::zero() };
            let b = if i < other.coeffs_x.len() { &other.coeffs_x[i] } else { &DensePolynomial::zero() };
            let max_y = a.coeffs().len().max(b.coeffs().len());
            let mut coeffs = vec![F::zero(); max_y];
            for (j, c) in a.coeffs().iter().enumerate() {
                coeffs[j] += c;
            }
            for (j, c) in b.coeffs().iter().enumerate() {
                coeffs[j] += *scalar * c;
            }
            result.push(DensePolynomial::from_coefficients_vec(coeffs));
        }
        Self { coeffs_x: result }
    }

    /// Divide by Y: assuming the Y^0 coefficient is zero for all X-powers,
    /// shift all Y-degrees down by 1.
    ///
    /// This is used to compute u(X,Y) = (m(X,Y) - f(X)/n) / Y
    /// where the numerator has no Y^0 term.
    pub fn divide_by_y(&self) -> Self {
        let coeffs_x = self.coeffs_x.iter().map(|poly_y| {
            let c = poly_y.coeffs();
            if c.is_empty() {
                DensePolynomial::zero()
            } else {
                // Assert Y^0 coefficient is zero
                debug_assert!(c[0].is_zero(), "Y^0 coefficient must be zero to divide by Y");
                // Shift down: drop c[0], new_coeffs[j] = c[j+1]
                DensePolynomial::from_coefficients_vec(c[1..].to_vec())
            }
        }).collect();
        Self { coeffs_x }
    }

    /// Divide by (X - tau_x), returning (quotient bivariate, remainder univariate in Y).
    ///
    /// m(X,Y) = q(X,Y) · (X - tau_x) + r(Y)
    ///
    /// Algorithm: synthetic division on the X-variable, treating Y-coefficients as elements.
    pub fn divide_by_x_minus_tau(&self, tau_x: &F) -> (Self, DensePolynomial<F>) {
        let n = self.coeffs_x.len();
        if n == 0 {
            return (Self { coeffs_x: vec![] }, DensePolynomial::zero());
        }
        if n == 1 {
            // m(X,Y) = coeffs_x[0](Y), degree 0 in X
            // Dividing by (X - tau_x) gives quotient 0, remainder coeffs_x[0](Y)
            return (Self { coeffs_x: vec![] }, self.coeffs_x[0].clone());
        }

        // Synthetic division from highest X-degree down.
        // If m(X,Y) = c_{d}(Y) X^d + ... + c_0(Y), then:
        //   q_{d-1}(Y) = c_d(Y)
        //   q_{i-1}(Y) = c_i(Y) + tau_x · q_i(Y)  for i = d-1, ..., 1
        //   remainder   = c_0(Y) + tau_x · q_0(Y)

        let d = n - 1; // degree in X
        let mut q_coeffs_x: Vec<DensePolynomial<F>> = vec![DensePolynomial::zero(); d];

        // q[d-1] = c[d]
        q_coeffs_x[d - 1] = self.coeffs_x[d].clone();

        // q[i-1] = c[i] + tau_x * q[i]
        for i in (1..d).rev() {
            let tau_q = scalar_mul_poly(tau_x, &q_coeffs_x[i]);
            q_coeffs_x[i - 1] = add_polys(&self.coeffs_x[i], &tau_q);
        }

        // remainder = c[0] + tau_x * q[0]
        let tau_q0 = scalar_mul_poly(tau_x, &q_coeffs_x[0]);
        let remainder = add_polys(&self.coeffs_x[0], &tau_q0);

        (Self { coeffs_x: q_coeffs_x }, remainder)
    }

    /// Flatten coefficients for MSM: returns pairs (coefficient, (i, j)) in order
    /// suitable for commitment against SRS[i][j] = g1^{alpha_x^i * alpha_y^j}.
    ///
    /// Returns (scalars, max_j_per_i) where scalars are laid out for the SRS grid.
    pub fn flatten_coeffs(&self, max_deg_y: usize) -> Vec<F> {
        let stride = max_deg_y + 1;
        let mut result = vec![F::zero(); self.coeffs_x.len() * stride];
        for (i, poly_y) in self.coeffs_x.iter().enumerate() {
            for (j, c) in poly_y.coeffs().iter().enumerate() {
                result[i * stride + j] = *c;
            }
        }
        result
    }
}

/// Scalar multiply a polynomial by a field element.
fn scalar_mul_poly<F: Field>(s: &F, p: &DensePolynomial<F>) -> DensePolynomial<F> {
    let coeffs: Vec<F> = p.coeffs().iter().map(|c| *s * c).collect();
    DensePolynomial::from_coefficients_vec(coeffs)
}

/// Add two polynomials.
fn add_polys<F: Field>(a: &DensePolynomial<F>, b: &DensePolynomial<F>) -> DensePolynomial<F> {
    let max_len = a.coeffs().len().max(b.coeffs().len());
    let mut result = vec![F::zero(); max_len];
    for (j, c) in a.coeffs().iter().enumerate() {
        result[j] += c;
    }
    for (j, c) in b.coeffs().iter().enumerate() {
        result[j] += c;
    }
    DensePolynomial::from_coefficients_vec(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bls12_381::Fr;
    use ark_std::test_rng;
    use ark_std::UniformRand;

    #[test]
    fn test_from_evaluations_roundtrip() {
        let l = 4usize;
        let n = 8usize;
        let domain_x = Radix2EvaluationDomain::<Fr>::new(l).unwrap();
        let domain_y = Radix2EvaluationDomain::<Fr>::new(n).unwrap();
        let rng = &mut test_rng();

        // Random evaluations
        let evals: Vec<Vec<Fr>> = (0..l)
            .map(|_| (0..n).map(|_| Fr::rand(rng)).collect())
            .collect();

        let poly = BivariatePoly::from_evaluations(&domain_x, &domain_y, &evals);

        // Check that evaluating at domain points recovers original values
        let xs: Vec<Fr> = domain_x.elements().collect();
        let ys: Vec<Fr> = domain_y.elements().collect();
        for i in 0..l {
            for j in 0..n {
                let val = poly.evaluate(&xs[i], &ys[j]);
                assert_eq!(val, evals[i][j], "Mismatch at ({}, {})", i, j);
            }
        }
    }

    #[test]
    fn test_partial_evaluate() {
        let l = 2usize;
        let n = 4usize;
        let domain_x = Radix2EvaluationDomain::<Fr>::new(l).unwrap();
        let domain_y = Radix2EvaluationDomain::<Fr>::new(n).unwrap();
        let rng = &mut test_rng();

        let evals: Vec<Vec<Fr>> = (0..l)
            .map(|_| (0..n).map(|_| Fr::rand(rng)).collect())
            .collect();

        let poly = BivariatePoly::from_evaluations(&domain_x, &domain_y, &evals);

        let x = Fr::rand(rng);
        let y = Fr::rand(rng);

        // evaluate_at_x should give a univariate in Y that, when evaluated at y, gives m(x,y)
        let poly_y = poly.evaluate_at_x(&x);
        assert_eq!(poly_y.evaluate(&y), poly.evaluate(&x, &y));

        // evaluate_at_y should give a univariate in X that, when evaluated at x, gives m(x,y)
        let poly_x = poly.evaluate_at_y(&y);
        assert_eq!(poly_x.evaluate(&x), poly.evaluate(&x, &y));
    }

    #[test]
    fn test_divide_by_x_minus_tau() {
        let l = 4usize;
        let n = 4usize;
        let domain_x = Radix2EvaluationDomain::<Fr>::new(l).unwrap();
        let domain_y = Radix2EvaluationDomain::<Fr>::new(n).unwrap();
        let rng = &mut test_rng();

        let evals: Vec<Vec<Fr>> = (0..l)
            .map(|_| (0..n).map(|_| Fr::rand(rng)).collect())
            .collect();
        let poly = BivariatePoly::from_evaluations(&domain_x, &domain_y, &evals);

        let tau_x = Fr::rand(rng);
        let tau_y = Fr::rand(rng);
        let value = poly.evaluate(&tau_x, &tau_y);

        // Subtract value from constant term so that (X - tau_x) divides the result
        // Actually, m(X,Y) - m(tau_x, Y) is divisible by (X - tau_x)
        // But for bivariate KZG we need: m(X,Y) - value = q(X,Y)(X - tau_x) + r(Y)
        // where r(Y) = m(tau_x, Y) - value, and then r(Y) should be divisible by (Y - tau_y).

        // First subtract value
        let mut poly_minus_v = poly.clone();
        let c0 = &poly_minus_v.coeffs_x[0];
        let mut new_c0 = c0.coeffs().to_vec();
        if new_c0.is_empty() {
            new_c0.push(-value);
        } else {
            new_c0[0] -= value;
        }
        poly_minus_v.coeffs_x[0] = DensePolynomial::from_coefficients_vec(new_c0);

        let (q_xy, r_y) = poly_minus_v.divide_by_x_minus_tau(&tau_x);

        // Verify: q(X,Y) * (X - tau_x) + r(Y) should equal m(X,Y) - value
        // Check at random point
        let rx = Fr::rand(rng);
        let ry = Fr::rand(rng);
        let lhs = poly.evaluate(&rx, &ry) - value;
        let rhs = q_xy.evaluate(&rx, &ry) * (rx - tau_x) + r_y.evaluate(&ry);
        assert_eq!(lhs, rhs);
    }

    #[test]
    fn test_multiply() {
        // m1(X,Y) = X + Y, m2(X,Y) = X - Y
        // product = X^2 - Y^2
        let m1 = BivariatePoly::from_coeffs(vec![
            vec![Fr::from(0u64), Fr::from(1u64)],  // X^0: 0 + 1*Y
            vec![Fr::from(1u64)],                    // X^1: 1
        ]);
        let m2 = BivariatePoly::from_coeffs(vec![
            vec![Fr::from(0u64), -Fr::from(1u64)], // X^0: 0 - Y
            vec![Fr::from(1u64)],                    // X^1: 1
        ]);

        let product = m1.mul(&m2);

        let rng = &mut test_rng();
        let x = Fr::rand(rng);
        let y = Fr::rand(rng);

        let expected = (x + y) * (x - y); // x^2 - y^2
        assert_eq!(product.evaluate(&x, &y), expected);
    }
}
