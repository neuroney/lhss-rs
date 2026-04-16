use std::sync::OnceLock;

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::{_addcarry_u64, _mulx_u64};

type MulWideFn = fn(u64, u64) -> (u64, u64);

static MUL_WIDE_IMPL: OnceLock<MulWideFn> = OnceLock::new();

#[inline(always)]
pub fn add_u64_with_carry(lhs: u64, rhs: u64) -> (u64, u64) {
    let mut out = 0u64;
    let carry = _addcarry_u64(0, lhs, rhs, &mut out);
    (out, carry as u64)
}

#[inline(always)]
pub fn mul_u64_wide(lhs: u64, rhs: u64) -> (u64, u64) {
    let mul_wide = *MUL_WIDE_IMPL.get_or_init(select_mul_wide_impl);
    mul_wide(lhs, rhs)
}

fn select_mul_wide_impl() -> MulWideFn {
    if std::is_x86_feature_detected!("bmi2") {
        mul_u64_wide_bmi2_dispatch
    } else {
        mul_u64_wide_portable
    }
}

#[inline(always)]
fn mul_u64_wide_bmi2_dispatch(lhs: u64, rhs: u64) -> (u64, u64) {
    unsafe { mul_u64_wide_bmi2(lhs, rhs) }
}

#[target_feature(enable = "bmi2")]
unsafe fn mul_u64_wide_bmi2(lhs: u64, rhs: u64) -> (u64, u64) {
    let mut hi = 0u64;
    let lo = _mulx_u64(lhs, rhs, &mut hi);
    (lo, hi)
}

#[inline(always)]
fn mul_u64_wide_portable(lhs: u64, rhs: u64) -> (u64, u64) {
    let product = (lhs as u128) * (rhs as u128);
    (product as u64, (product >> 64) as u64)
}
