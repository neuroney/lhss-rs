use crate::error::{LhssError, Result};

pub fn checked_hamming_weight(hw: usize, degree: usize) -> Result<usize> {
    if hw > degree {
        return Err(LhssError::InvalidParameter(format!(
            "hamming weight {hw} exceeds ring degree {degree}"
        )));
    }
    Ok(hw)
}
