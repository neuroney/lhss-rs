use crate::error::{LhssError, Result};

#[inline]
pub fn add_mod(lhs: u64, rhs: u64, modulus: u64) -> u64 {
    debug_assert!(lhs < modulus);
    debug_assert!(rhs < modulus);
    let (sum, overflow) = lhs.overflowing_add(rhs);
    if overflow || sum >= modulus {
        sum.wrapping_sub(modulus)
    } else {
        sum
    }
}

#[inline]
pub fn sub_mod(lhs: u64, rhs: u64, modulus: u64) -> u64 {
    debug_assert!(lhs < modulus);
    debug_assert!(rhs < modulus);
    if lhs >= rhs {
        lhs - rhs
    } else {
        lhs.wrapping_sub(rhs).wrapping_add(modulus)
    }
}

#[inline]
pub fn neg_mod(value: u64, modulus: u64) -> u64 {
    debug_assert!(value < modulus);
    if value == 0 {
        0
    } else {
        modulus - value
    }
}

#[inline(always)]
pub fn add_u64_with_carry(lhs: u64, rhs: u64) -> (u64, u64) {
    #[cfg(target_arch = "x86_64")]
    {
        return crate::arith::x86_64::add_u64_with_carry(lhs, rhs);
    }

    #[allow(unreachable_code)]
    {
        let (sum, carry) = lhs.overflowing_add(rhs);
        (sum, u64::from(carry))
    }
}

#[inline(always)]
pub fn mul_u64_wide(lhs: u64, rhs: u64) -> (u64, u64) {
    #[cfg(target_arch = "x86_64")]
    {
        return crate::arith::x86_64::mul_u64_wide(lhs, rhs);
    }

    #[allow(unreachable_code)]
    {
        let product = (lhs as u128) * (rhs as u128);
        (product as u64, (product >> 64) as u64)
    }
}

#[inline]
pub fn mul_mod(lhs: u64, rhs: u64, modulus: u64) -> u64 {
    debug_assert!(lhs < modulus);
    debug_assert!(rhs < modulus);
    (((lhs as u128) * (rhs as u128)) % (modulus as u128)) as u64
}

#[inline]
pub fn shoup_precompute(value: u64, modulus: u64) -> u64 {
    debug_assert!(value < modulus);
    (((value as u128) << 64) / (modulus as u128)) as u64
}

#[inline]
pub fn mul_mod_shoup(lhs: u64, rhs: u64, rhs_shoup: u64, modulus: u64) -> u64 {
    debug_assert!(lhs < modulus);
    debug_assert!(rhs < modulus);

    let (_, quotient) = mul_u64_wide(lhs, rhs_shoup);
    let (product_lo, _) = mul_u64_wide(lhs, rhs);
    let reduced = product_lo.wrapping_sub(quotient.wrapping_mul(modulus));
    if reduced >= modulus {
        reduced - modulus
    } else {
        reduced
    }
}

pub fn inv_mod(value: u64, modulus: u64) -> Result<u64> {
    if modulus <= 1 {
        return Err(LhssError::InvalidParameter(
            "modular inverse modulus must be greater than one".to_string(),
        ));
    }

    let mut old_r = value as i128;
    let mut r = modulus as i128;
    let mut old_s = 1i128;
    let mut s = 0i128;

    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
    }

    if old_r != 1 {
        return Err(LhssError::InvalidParameter(format!(
            "{value} has no inverse modulo {modulus}"
        )));
    }

    let mut out = old_s % modulus as i128;
    if out < 0 {
        out += modulus as i128;
    }
    Ok(out as u64)
}

#[inline]
pub fn signed_reduce(value: i64, modulus: u64) -> u64 {
    if value >= 0 {
        (value as u64) % modulus
    } else {
        let residue = value.unsigned_abs() % modulus;
        if residue == 0 {
            0
        } else {
            modulus - residue
        }
    }
}
