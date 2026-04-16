//! Research prototype of lattice-based HSS.
//!
//! The protocol hot path follows the standard lattice layout: ciphertexts and
//! shares live in RNS form over `u64` limbs, and polynomial multiplication uses
//! NTT when the modulus supports it.  `rug::Integer` is kept only for product
//! moduli, CRT reconstruction, and scale-and-round boundaries where the
//! compiled presets exceed `u128`.

pub mod arith;
pub mod error;
pub mod hss;
pub mod params;
pub mod poly;
pub mod sampler;
pub mod util;

pub use arith::bigint::BigInt;
pub use error::{LhssError, Result};
pub use hss::{
    decode, encode, eval, keygen, Ciphertext, HssCiphertext, KeyPair, PublicKey, SecretKey, Share,
};
pub use params::{LhssParams, LhssSecurityLevel};
pub use poly::poly::Poly;
pub use sampler::noise::Sampler;
