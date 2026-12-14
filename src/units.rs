//! Parsing of SPICE numeric values with engineering suffixes.
//!
//! Follows SPICE conventions: suffixes are case-insensitive, `m` is milli and
//! `meg` is mega, and any trailing letters after the suffix (units such as
//! `ohm`, `F`, `V`) are ignored. So `1k`, `1kohm`, `1e3` and `1000Ohms` all
//! parse to 1000.

/// Parse a SPICE number such as `4.7k`, `10u`, `1meg`, `2.5e-3`, `100pF`.
///
/// The value is computed the way ngspice's `INPevaluate` does it, so that
/// both simulators see the same double: every digit, before and after the
/// point, is accumulated into one mantissa, which is then multiplied by
/// `10^exponent` (so `1.2` is `12 * 0.1`, one unit in the last place above
/// the nearest double). This matters where a value meets a threshold
/// exactly, such as a swept source reaching a switch's `VT + VH`.
pub fn parse_value(s: &str) -> Option<f64> {
    let lower = s.trim().to_ascii_lowercase();
    let b = lower.as_bytes();
    let mut i = 0;
    let mut sign = 1.0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        if b[i] == b'-' {
            sign = -1.0;
        }
        i += 1;
    }
    let mut mantis = 0.0f64;
    let mut expo1: i32 = 0;
    let mut digits = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        mantis = 10.0 * mantis + f64::from(b[i] - b'0');
        digits += 1;
        i += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            mantis = 10.0 * mantis + f64::from(b[i] - b'0');
            expo1 -= 1;
            digits += 1;
            i += 1;
        }
    }
    // Need at least one digit in the mantissa.
    if digits == 0 {
        return None;
    }
    // Exponent: 'e' (or 'd') followed by optional sign and at least one
    // digit.
    let mut expo2: i32 = 0;
    if i < b.len() && (b[i] == b'e' || b[i] == b'd') {
        let mut j = i + 1;
        let mut esign = 1;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            if b[j] == b'-' {
                esign = -1;
            }
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_digit() {
            let mut e: i32 = 0;
            while j < b.len() && b[j].is_ascii_digit() {
                e = e.saturating_mul(10).saturating_add(i32::from(b[j] - b'0'));
                j += 1;
            }
            expo2 = esign * e;
            i = j;
        } else if b[i] == b'd' {
            // `d` alone is not an exponent (nor a scale factor).
            return None;
        }
    }
    let rest = &lower[i..];
    if rest.starts_with("meg") {
        expo1 += 6;
    } else if rest.starts_with("mil") {
        expo1 -= 6;
        mantis *= 25.4;
    } else {
        match rest.as_bytes().first() {
            None => {}
            Some(b't') => expo1 += 12,
            Some(b'g') => expo1 += 9,
            Some(b'k') => expo1 += 3,
            Some(b'm') => expo1 -= 3,
            Some(b'u') => expo1 -= 6,
            Some(b'n') => expo1 -= 9,
            Some(b'p') => expo1 -= 12,
            Some(b'f') => expo1 -= 15,
            Some(b'a') => expo1 -= 18,
            Some(c) if c.is_ascii_alphabetic() => {} // bare unit, e.g. "5V"
            Some(_) => return None,
        }
    }
    if digits > 0 && expo1 == 0 && expo2 == 0 {
        return Some(sign * mantis);
    }
    Some(sign * mantis * 10f64.powf(f64::from(expo1.saturating_add(expo2))))
}

#[cfg(test)]
mod tests {
    use super::parse_value;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(1e-30)
    }

    #[test]
    fn plain_numbers() {
        assert_eq!(parse_value("10"), Some(10.0));
        assert_eq!(parse_value("-2.5"), Some(-2.5));
        assert_eq!(parse_value(".5"), Some(0.5));
        assert_eq!(parse_value("1e3"), Some(1000.0));
        assert_eq!(parse_value("1.5E-3"), Some(1.5e-3));
    }

    #[test]
    fn suffixes() {
        assert!(close(parse_value("4.7k").unwrap(), 4700.0));
        assert!(close(parse_value("1MEG").unwrap(), 1e6));
        assert!(close(parse_value("1m").unwrap(), 1e-3));
        assert!(close(parse_value("10u").unwrap(), 10e-6));
        assert!(close(parse_value("100pF").unwrap(), 100e-12));
        assert!(close(parse_value("1f").unwrap(), 1e-15));
        assert!(close(parse_value("2mil").unwrap(), 50.8e-6));
        assert!(close(parse_value("1e-3k").unwrap(), 1.0));
    }

    #[test]
    fn units_ignored() {
        assert_eq!(parse_value("5V"), Some(5.0));
        assert!(close(parse_value("1kohm").unwrap(), 1000.0));
        assert_eq!(parse_value("3ohms"), Some(3.0));
    }

    #[test]
    fn invalid() {
        assert_eq!(parse_value("abc"), None);
        assert_eq!(parse_value(""), None);
        assert_eq!(parse_value("-"), None);
        assert_eq!(parse_value("1.2.3"), None);
    }
}
