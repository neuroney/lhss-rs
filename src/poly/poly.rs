use rug::Integer;

use crate::arith::bigint::{
    centered_lift, lift_centered_to_mod, mod_add, mod_mul, mod_reduce, mod_reduce_assign, mod_sub,
    scale_round_asymmetric, scale_round_centered,
};
use crate::error::{LhssError, Result};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    coeffs: Vec<Integer>,
}

impl Poly {
    pub fn zero(degree: usize) -> Self {
        Self {
            coeffs: vec![Integer::new(); degree],
        }
    }

    pub fn constant(degree: usize, value: &Integer, modulus: &Integer) -> Self {
        let mut out = Self::zero(degree);
        if degree > 0 {
            out.coeffs[0] = mod_reduce(value, modulus);
        }
        out
    }

    pub fn from_coeffs_mod<I>(coeffs: I, degree: usize, modulus: &Integer) -> Result<Self>
    where
        I: IntoIterator,
        I::Item: Into<Integer>,
    {
        let mut out = Self::zero(degree);
        let mut count = 0usize;
        for (i, coeff) in coeffs.into_iter().enumerate() {
            if i >= degree {
                return Err(LhssError::DimensionMismatch {
                    expected: degree,
                    actual: i + 1,
                });
            }
            out.coeffs[i] = mod_reduce(&coeff.into(), modulus);
            count = i + 1;
        }
        if count > degree {
            return Err(LhssError::DimensionMismatch {
                expected: degree,
                actual: count,
            });
        }
        Ok(out)
    }

    pub fn from_coeffs_exact(coeffs: Vec<Integer>) -> Self {
        Self { coeffs }
    }

    pub fn degree(&self) -> usize {
        self.coeffs.len()
    }

    pub fn coeffs(&self) -> &[Integer] {
        &self.coeffs
    }

    pub fn coeffs_mut(&mut self) -> &mut [Integer] {
        &mut self.coeffs
    }

    pub fn coeff(&self, index: usize) -> Option<&Integer> {
        self.coeffs.get(index)
    }

    pub fn set_coeff_mod(
        &mut self,
        index: usize,
        value: &Integer,
        modulus: &Integer,
    ) -> Result<()> {
        let degree = self.degree();
        let coeff = self
            .coeffs
            .get_mut(index)
            .ok_or(LhssError::DimensionMismatch {
                expected: degree,
                actual: index + 1,
            })?;
        *coeff = mod_reduce(value, modulus);
        Ok(())
    }

    pub fn normalize_assign(&mut self, modulus: &Integer) {
        for coeff in &mut self.coeffs {
            mod_reduce_assign(coeff, modulus);
        }
    }

    pub fn add_mod(&self, rhs: &Self, modulus: &Integer) -> Result<Self> {
        self.ensure_same_degree(rhs)?;
        let coeffs = self
            .coeffs
            .iter()
            .zip(rhs.coeffs.iter())
            .map(|(lhs, rhs)| mod_add(lhs, rhs, modulus))
            .collect();
        Ok(Self { coeffs })
    }

    pub fn add_mod_assign(&mut self, rhs: &Self, modulus: &Integer) -> Result<()> {
        self.ensure_same_degree(rhs)?;
        for (lhs, rhs) in self.coeffs.iter_mut().zip(rhs.coeffs.iter()) {
            *lhs += rhs;
            mod_reduce_assign(lhs, modulus);
        }
        Ok(())
    }

    pub fn sub_mod(&self, rhs: &Self, modulus: &Integer) -> Result<Self> {
        self.ensure_same_degree(rhs)?;
        let coeffs = self
            .coeffs
            .iter()
            .zip(rhs.coeffs.iter())
            .map(|(lhs, rhs)| mod_sub(lhs, rhs, modulus))
            .collect();
        Ok(Self { coeffs })
    }

    pub fn neg_mod(&self, modulus: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| {
                if coeff == &Integer::from(0) {
                    Integer::new()
                } else {
                    let mut out = Integer::from(modulus);
                    out -= coeff;
                    mod_reduce_assign(&mut out, modulus);
                    out
                }
            })
            .collect();
        Self { coeffs }
    }

    pub fn scalar_mul_mod(&self, scalar: &Integer, modulus: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| mod_mul(coeff, scalar, modulus))
            .collect();
        Self { coeffs }
    }

    pub fn mul_naive_mod(&self, rhs: &Self, modulus: &Integer) -> Result<Self> {
        self.ensure_same_degree(rhs)?;
        let n = self.degree();
        let mut acc = vec![Integer::new(); n];

        for (i, lhs_coeff) in self.coeffs.iter().enumerate() {
            if lhs_coeff == &Integer::from(0) {
                continue;
            }
            for (j, rhs_coeff) in rhs.coeffs.iter().enumerate() {
                if rhs_coeff == &Integer::from(0) {
                    continue;
                }
                let mut product = Integer::from(lhs_coeff);
                product *= rhs_coeff;
                let index = i + j;
                if index < n {
                    acc[index] += product;
                } else {
                    acc[index - n] -= product;
                }
            }
        }

        for coeff in &mut acc {
            mod_reduce_assign(coeff, modulus);
        }
        Ok(Self { coeffs: acc })
    }

    pub fn centered_lift(&self, modulus: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| centered_lift(coeff, modulus))
            .collect();
        Self { coeffs }
    }

    pub fn lift_centered_to_mod(&self, modulus: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| lift_centered_to_mod(coeff, modulus))
            .collect();
        Self { coeffs }
    }

    pub fn scale_round_asymmetric_q_to_p(&self, q: &Integer, p: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| scale_round_asymmetric(coeff, q, p))
            .collect();
        Self { coeffs }
    }

    pub fn scale_round_centered_q_to_p(&self, q: &Integer, p: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| scale_round_centered(coeff, q, p))
            .collect();
        Self { coeffs }
    }

    pub fn reduce_mod(&self, modulus: &Integer) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .map(|coeff| mod_reduce(coeff, modulus))
            .collect();
        Self { coeffs }
    }

    pub fn ensure_same_degree(&self, rhs: &Self) -> Result<()> {
        if self.degree() != rhs.degree() {
            return Err(LhssError::DimensionMismatch {
                expected: self.degree(),
                actual: rhs.degree(),
            });
        }
        Ok(())
    }

    pub fn try_constant_u64(&self) -> Result<u64> {
        let coeff = self.coeffs.first().ok_or(LhssError::DimensionMismatch {
            expected: 1,
            actual: 0,
        })?;
        coeff.to_u64().ok_or_else(|| {
            LhssError::Conversion("constant coefficient does not fit u64".to_string())
        })
    }
}
