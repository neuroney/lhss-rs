use rug::Integer;

pub type BigInt = Integer;

/// Canonical modular representation: every public arithmetic helper returns
/// residues in `[0, modulus)`.
pub fn mod_reduce(value: &Integer, modulus: &Integer) -> Integer {
    let mut out = Integer::from(value);
    mod_reduce_assign(&mut out, modulus);
    out
}

pub fn mod_reduce_assign(value: &mut Integer, modulus: &Integer) {
    *value %= modulus;
    if *value < 0 {
        *value += modulus;
    }
}

pub fn mod_add(lhs: &Integer, rhs: &Integer, modulus: &Integer) -> Integer {
    let mut out = Integer::from(lhs);
    out += rhs;
    mod_reduce_assign(&mut out, modulus);
    out
}

pub fn mod_sub(lhs: &Integer, rhs: &Integer, modulus: &Integer) -> Integer {
    let mut out = Integer::from(lhs);
    out -= rhs;
    mod_reduce_assign(&mut out, modulus);
    out
}

pub fn mod_mul(lhs: &Integer, rhs: &Integer, modulus: &Integer) -> Integer {
    let mut out = Integer::from(lhs);
    out *= rhs;
    mod_reduce_assign(&mut out, modulus);
    out
}

pub fn centered_lift(value: &Integer, modulus: &Integer) -> Integer {
    let mut out = mod_reduce(value, modulus);
    let half_ceil = ceil_half(modulus);
    if out >= half_ceil {
        out -= modulus;
    }
    out
}

pub fn lift_centered_to_mod(value: &Integer, modulus: &Integer) -> Integer {
    mod_reduce(value, modulus)
}

pub fn div_round_nearest_ties_away(numerator: &Integer, denominator: &Integer) -> Integer {
    debug_assert!(*denominator > 0);
    if numerator < &Integer::from(0) {
        let mut positive = Integer::from(numerator);
        positive = -positive;
        let mut rounded = div_round_nearest_ties_away(&positive, denominator);
        rounded = -rounded;
        return rounded;
    }

    let mut shifted = Integer::from(numerator);
    let half_floor = Integer::from(denominator / 2);
    shifted += half_floor;
    shifted / denominator
}

pub fn scale_round_asymmetric(value_mod_q: &Integer, q: &Integer, p: &Integer) -> Integer {
    let value = mod_reduce(value_mod_q, q);
    let mut numerator = value;
    numerator *= p;
    let rounded = div_round_nearest_ties_away(&numerator, q);
    mod_reduce(&rounded, p)
}

pub fn scale_round_centered(value_mod_q: &Integer, q: &Integer, p: &Integer) -> Integer {
    let centered = centered_lift(value_mod_q, q);
    let mut numerator = centered;
    numerator *= p;
    let rounded = div_round_nearest_ties_away(&numerator, q);
    mod_reduce(&rounded, p)
}

pub fn ceil_half(value: &Integer) -> Integer {
    let mut out = Integer::from(value + 1);
    out /= 2;
    out
}
