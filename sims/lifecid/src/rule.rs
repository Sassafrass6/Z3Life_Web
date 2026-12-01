//! Life-like (outer-totalistic, Moore neighbourhood) rules in B/S notation.

use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rule {
    /// bit n set: a dead cell with n live neighbours is born
    pub birth: u16,
    /// bit n set: a live cell with n live neighbours survives
    pub survive: u16,
}

/// Named rules used in the earlier study (and a few classics).
pub const NAMED: &[(&str, &str)] = &[
    ("Life", "B3/S23"),
    ("HighLife", "B36/S23"),
    ("2x2", "B36/S125"),
    ("Morley", "B368/S245"),
    ("Maze", "B3/S12345"),
    ("DayNight", "B3678/S34678"),
    ("Anneal", "B4678/S35678"),
    ("Seeds", "B2/S"),
    ("LongLife", "B345/S5"),
    ("Diamoeba", "B35678/S5678"),
    ("Replicator", "B1357/S1357"),
    ("Coral", "B3/S45678"),
    ("Amoeba", "B357/S1358"),
    ("DrighLife", "B367/S23"),
    ("LifeWithoutDeath", "B3/S012345678"),
];

impl Rule {
    /// Parse "B3/S23", "b3/s23", "B3S23" or a name from [`NAMED`] (case-insensitive;
    /// "Day & Night" and "DayNight" are both accepted).
    pub fn parse(s: &str) -> Result<Rule, String> {
        let norm: String = s.chars().filter(|c| c.is_alphanumeric()).collect::<String>().to_lowercase();
        for (name, bs) in NAMED {
            if name.to_lowercase() == norm {
                return Rule::parse_bs(bs);
            }
        }
        Rule::parse_bs(s)
    }

    fn parse_bs(s: &str) -> Result<Rule, String> {
        let u = s.trim().to_uppercase().replace('/', "");
        if !u.starts_with('B') {
            return Err(format!("cannot parse rule '{s}' (expected e.g. B3/S23 or a name)"));
        }
        let si = u.find('S').ok_or_else(|| format!("rule '{s}' has no S part"))?;
        let mut r = Rule { birth: 0, survive: 0 };
        for c in u[1..si].chars() {
            let d = c.to_digit(10).filter(|&d| d <= 8).ok_or_else(|| format!("bad digit '{c}' in '{s}'"))?;
            r.birth |= 1 << d;
        }
        for c in u[si + 1..].chars() {
            let d = c.to_digit(10).filter(|&d| d <= 8).ok_or_else(|| format!("bad digit '{c}' in '{s}'"))?;
            r.survive |= 1 << d;
        }
        if r.birth & 1 != 0 {
            return Err(format!("rule '{s}' has B0, which the engines do not support"));
        }
        Ok(r)
    }

    pub fn next(&self, alive: bool, n: u32) -> bool {
        if alive { self.survive >> n & 1 == 1 } else { self.birth >> n & 1 == 1 }
    }

    /// Short display name if the rule is a named one.
    pub fn name(&self) -> String {
        let bs = self.to_string();
        NAMED.iter().find(|(_, b)| *b == bs).map(|(n, _)| n.to_string()).unwrap_or(bs)
    }

    /// Stable 64-bit id for seeding.
    pub fn id(&self) -> u64 {
        ((self.birth as u64) << 16) | self.survive as u64
    }
}

impl fmt::Display for Rule {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "B")?;
        for n in 0..9 {
            if self.birth >> n & 1 == 1 {
                write!(f, "{n}")?;
            }
        }
        write!(f, "/S")?;
        for n in 0..9 {
            if self.survive >> n & 1 == 1 {
                write!(f, "{n}")?;
            }
        }
        Ok(())
    }
}

/// Bit-sliced evaluation of a rule on a word of cells: `alive` holds the cells,
/// (s0, s1, s2, s3) the binary digits of their neighbour counts.
#[inline(always)]
pub fn apply_sliced<T>(rule: &Rule, alive: T, s: [T; 4]) -> T
where
    T: Copy
        + std::ops::BitAnd<Output = T>
        + std::ops::BitOr<Output = T>
        + std::ops::Not<Output = T>
        + Default,
{
    let mut out = T::default();
    let dead = !alive;
    for n in 0..9u32 {
        let b = rule.birth >> n & 1 == 1;
        let sv = rule.survive >> n & 1 == 1;
        if !b && !sv {
            continue;
        }
        let mut eq = !T::default();
        for k in 0..4 {
            eq = eq & if (n >> k) & 1 == 1 { s[k] } else { !s[k] };
        }
        let who = match (b, sv) {
            (true, true) => !T::default(),
            (true, false) => dead,
            (false, true) => alive,
            _ => unreachable!(),
        };
        out = out | (eq & who);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parse_roundtrip() {
        for (_, bs) in NAMED {
            assert_eq!(Rule::parse(bs).unwrap().to_string(), *bs);
        }
        assert_eq!(Rule::parse("Day & Night").unwrap().to_string(), "B3678/S34678");
        assert_eq!(Rule::parse("life").unwrap().to_string(), "B3/S23");
        assert!(Rule::parse("B03/S23").is_err());
    }
}
