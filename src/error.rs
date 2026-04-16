use thiserror::Error;

pub type Result<T> = std::result::Result<T, LhssError>;

#[derive(Debug, Error)]
pub enum LhssError {
    #[error("invalid parameter: {0}")]
    InvalidParameter(String),

    #[error("empty modulus set: {0}")]
    EmptyModulusSet(&'static str),

    #[error("ring degree must be a non-zero power of two, got {0}")]
    NonPowerOfTwoDegree(usize),

    #[error("ciphertext modulus Q must be divisible by plaintext modulus P")]
    ModulusNotDivisible,

    #[error("dimension mismatch: expected {expected}, got {actual}")]
    DimensionMismatch { expected: usize, actual: usize },

    #[error("modulus mismatch")]
    ModulusMismatch,

    #[error("sampling error: {0}")]
    Sampling(String),

    #[error("value does not fit in target type: {0}")]
    Conversion(String),
}
