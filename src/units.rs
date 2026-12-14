//! Parsing of SPICE numeric values with engineering suffixes.
//!
//! Follows SPICE conventions: suffixes are case-insensitive, `m` is milli and
//! `meg` is mega, and any trailing letters after the suffix (units such as
//! `ohm`, `F`, `V`) are ignored. So `1k`, `1kohm`, `1e3` and `1000Ohms` all
//! parse to 1000.

/// Parse a SPICE number such as `4.7k`, `10u`, `1meg`, `2.5e-3`, `100pF`.
pub fn parse_value(s: &str) -> Option<f64> {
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
    // Need at least one digit in the mantissa.
    if !lower[mantissa_start..i].bytes().any(|c| c.is_ascii_digit()) {
        return None;
    }
    // Exponent: 'e' followed by optional sign and at least one digit.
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
    let number: f64 = lower[..i].parse().ok()?;
    let rest = &lower[i..];

    let scale = if rest.starts_with("meg") {
        1e6
    } else if rest.starts_with("mil") {
        25.4e-6
    } else {
        match rest.as_bytes().first() {
            None => 1.0,
            Some(b't') => 1e12,
            Some(b'g') => 1e9,
            Some(b'k') => 1e3,
            Some(b'm') => 1e-3,
            Some(b'u') => 1e-6,
            Some(b'n') => 1e-9,
            Some(b'p') => 1e-12,
            Some(b'f') => 1e-15,
            Some(b'a') => 1e-18,
            Some(c) if c.is_ascii_alphabetic() => 1.0, // bare unit, e.g. "5V"
            Some(_) => return None,
        }
    };
    Some(number * scale)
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
