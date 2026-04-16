use rug::Integer;

use crate::error::Result;
use crate::poly::poly::Poly;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ring {
    degree: usize,
    modulus: Integer,
}

impl Ring {
    pub fn new(degree: usize, modulus: Integer) -> Self {
        Self { degree, modulus }
    }

    pub fn degree(&self) -> usize {
        self.degree
    }

    pub fn modulus(&self) -> &Integer {
        &self.modulus
    }

    pub fn zero(&self) -> Poly {
        Poly::zero(self.degree)
    }

    pub fn constant<T: Into<Integer>>(&self, value: T) -> Poly {
        Poly::constant(self.degree, &value.into(), &self.modulus)
    }

    pub fn from_coeffs_mod<I>(&self, coeffs: I) -> Result<Poly>
    where
        I: IntoIterator,
        I::Item: Into<Integer>,
    {
        Poly::from_coeffs_mod(coeffs, self.degree, &self.modulus)
    }

    pub fn add(&self, lhs: &Poly, rhs: &Poly) -> Result<Poly> {
        lhs.add_mod(rhs, &self.modulus)
    }

    pub fn sub(&self, lhs: &Poly, rhs: &Poly) -> Result<Poly> {
        lhs.sub_mod(rhs, &self.modulus)
    }

    pub fn scalar_mul<T: Into<Integer>>(&self, lhs: &Poly, scalar: T) -> Poly {
        lhs.scalar_mul_mod(&scalar.into(), &self.modulus)
    }

    pub fn mul(&self, lhs: &Poly, rhs: &Poly) -> Result<Poly> {
        lhs.mul_naive_mod(rhs, &self.modulus)
    }
}
