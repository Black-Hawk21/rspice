//! Validation of user-typed SPICE numbers and node names.
//!
//! This crate does not depend on the simulator, so it carries its own copy of
//! the SPICE number grammar. The round-trip tests check that every value it
//! accepts is read back identically by the rspice parser.

/// Parse a SPICE number such as `4.7k`, `10u`, `1meg`, `2.5e-3` or `100pF`.
///
/// Stricter than SPICE in one way: anything after the number must be letters
/// (a scale suffix and/or a unit), so a value can never break the netlist line.
pub fn parse_spice_number(s: &str) -> Option<f64> {
    let lower = s.trim().to_ascii_lowercase();
    let b = lower.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let mantissa_start = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
    }
    if !lower[mantissa_start..i].bytes().any(|c| c.is_ascii_digit()) {
        return None;
    }
    if i < b.len() && b[i] == b'e' {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_digit() {
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    let rest = &lower[i..];
    if !rest.bytes().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    // The value as ngspice's INPevaluate (and the rspice parser) compute
    // it: all digits in one mantissa, times a power of ten.
    let (mut mantis, mut expo, mut sign) = (0.0f64, 0i32, 1.0);
    let mut k = 0;
    if b[0] == b'-' || b[0] == b'+' {
        if b[0] == b'-' {
            sign = -1.0;
        }
        k = 1;
    }
    let mut frac = false;
    while k < i {
        match b[k] {
            b'.' => frac = true,
            d @ b'0'..=b'9' => {
                mantis = 10.0 * mantis + f64::from(d - b'0');
                if frac {
                    expo -= 1;
                }
            }
            b'e' => {
                let e: i32 = lower[k + 1..i].parse().ok()?;
                expo = expo.saturating_add(e);
                break;
            }
            _ => return None,
        }
        k += 1;
    }
    if rest.starts_with("meg") {
        expo += 6;
    } else if rest.starts_with("mil") {
        expo -= 6;
        mantis *= 25.4;
    } else {
        expo += match rest.as_bytes().first() {
            Some(b't') => 12,
            Some(b'g') => 9,
            Some(b'k') => 3,
            Some(b'm') => -3,
            Some(b'u') => -6,
            Some(b'n') => -9,
            Some(b'p') => -12,
            Some(b'f') => -15,
            Some(b'a') => -18,
            _ => 0,
        };
    }
    let v = if expo == 0 {
        sign * mantis
    } else {
        sign * mantis * 10f64.powf(f64::from(expo))
    };
    v.is_finite().then_some(v)
}

/// Node names the netlist parser reads back unchanged.
pub fn is_valid_node_name(name: &str) -> bool {
    !name.is_empty()
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'))
        && !name.starts_with(['.', '-'])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert_eq!(parse_spice_number("10"), Some(10.0));
        assert_eq!(parse_spice_number(" 1k "), Some(1000.0));
        assert_eq!(parse_spice_number("1kohm"), Some(1000.0));
        assert_eq!(parse_spice_number("1meg"), Some(1e6));
        assert_eq!(parse_spice_number("-2.5e-3"), Some(-2.5e-3));
        assert_eq!(parse_spice_number(""), None);
        assert_eq!(parse_spice_number("k"), None);
        assert_eq!(parse_spice_number("1k)"), None);
        assert_eq!(parse_spice_number("1 k"), None);
        assert_eq!(parse_spice_number("1=2"), None);
        assert_eq!(parse_spice_number("1e999"), None);
    }

    #[test]
    fn node_names() {
        assert!(is_valid_node_name("out"));
        assert!(is_valid_node_name("v_in.2"));
        assert!(!is_valid_node_name("a b"));
        assert!(!is_valid_node_name("a(b)"));
        assert!(!is_valid_node_name(".tran"));
        assert!(!is_valid_node_name(""));
    }
}
