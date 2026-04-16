use rug::Integer;

use crate::error::Result;
use crate::params::LhssParams;
use crate::poly::poly::Poly;
use crate::poly::rns::RnsPoly;

pub mod decode;
pub mod encode;
pub mod eval;
pub mod keygen;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ciphertext {
    pub b: RnsPoly,
    pub a: RnsPoly,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HssCiphertext {
    pub enc_m: Ciphertext,
    pub enc_m_times_s: Ciphertext,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Share {
    pub b: RnsPoly,
    pub a: RnsPoly,
}

pub type SecretKey = Share;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PublicKey {
    pub ct: Ciphertext,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KeyPair {
    pub secret_key: SecretKey,
    pub public_key: PublicKey,
}

impl Ciphertext {
    pub fn add_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        Ok(Self {
            b: self.b.add_mod(&rhs.b, params)?,
            a: self.a.add_mod(&rhs.a, params)?,
        })
    }

    pub fn sub_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        Ok(Self {
            b: self.b.sub_mod(&rhs.b, params)?,
            a: self.a.sub_mod(&rhs.a, params)?,
        })
    }
}

impl HssCiphertext {
    pub fn add_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        Ok(Self {
            enc_m: self.enc_m.add_mod(&rhs.enc_m, params)?,
            enc_m_times_s: self.enc_m_times_s.add_mod(&rhs.enc_m_times_s, params)?,
        })
    }

    pub fn sub_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        Ok(Self {
            enc_m: self.enc_m.sub_mod(&rhs.enc_m, params)?,
            enc_m_times_s: self.enc_m_times_s.sub_mod(&rhs.enc_m_times_s, params)?,
        })
    }

    pub fn add_plaintext(&self, params: &LhssParams, plaintext: &Poly) -> Result<Self> {
        params.validate_poly_len(plaintext.degree())?;
        let scaled_plain = RnsPoly::from_plain_scaled(params, plaintext)?;

        let mut enc_m = self.enc_m.clone();
        enc_m.b.add_mod_assign(&scaled_plain, params)?;

        let mut enc_m_times_s = self.enc_m_times_s.clone();
        enc_m_times_s.a.add_mod_assign(&scaled_plain, params)?;

        Ok(Self {
            enc_m,
            enc_m_times_s,
        })
    }

    pub fn add_constant<T: Into<Integer>>(&self, params: &LhssParams, value: T) -> Result<Self> {
        let value = value.into();
        let plaintext = Poly::constant(params.degree, &value, &params.p);
        self.add_plaintext(params, &plaintext)
    }
}

impl Share {
    pub fn add_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        Ok(Self {
            b: self.b.add_mod(&rhs.b, params)?,
            a: self.a.add_mod(&rhs.a, params)?,
        })
    }

    pub fn sub_mod(&self, rhs: &Self, params: &LhssParams) -> Result<Self> {
        Ok(Self {
            b: self.b.sub_mod(&rhs.b, params)?,
            a: self.a.sub_mod(&rhs.a, params)?,
        })
    }
}
