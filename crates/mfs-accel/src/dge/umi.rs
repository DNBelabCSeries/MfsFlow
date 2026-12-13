use rustc_hash::FxHashMap;
use std::cmp::Ordering;
use std::sync::Arc;

// Nonzero digits, left aligned: numeric order equals byte order, including prefixes.
const BASES: &[u8; 5] = b"ACGNT";
#[derive(Clone, Eq, PartialEq, Hash, Debug)]
pub(crate) enum UmiKey {
    Packed(u64),
    Other(Arc<Vec<u8>>),
}

impl UmiKey {
    pub(crate) fn from_bytes(bytes: &[u8]) -> Self {
        if bytes.len() <= 21 {
            let mut bits = 0;
            for (i, &b) in bytes.iter().enumerate() {
                let digit = match b {
                    b'A' => 1u64,
                    b'C' => 2,
                    b'G' => 3,
                    b'N' => 4,
                    b'T' => 5,
                    _ => return Self::Other(Arc::new(bytes.to_vec())),
                };
                bits |= digit << (60 - 3 * i);
            }
            Self::Packed(bits)
        } else {
            Self::Other(Arc::new(bytes.to_vec()))
        }
    }

    pub(crate) fn to_bytes(&self) -> Vec<u8> {
        match self {
            Self::Packed(bits) => (0..21)
                .map(|i| ((bits >> (60 - i * 3)) & 7u64) as usize)
                .take_while(|&b| b != 0)
                .map(|b| BASES[b - 1])
                .collect(),
            Self::Other(bytes) => bytes.as_ref().clone(),
        }
    }

    fn compare(&self, other: &Self) -> Ordering {
        match (self, other) {
            (Self::Packed(a), Self::Packed(b)) => a.cmp(b),
            _ => self.to_bytes().cmp(&other.to_bytes()),
        }
    }
}

pub(crate) type CorrectionMap = FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, UmiKey>>>;

pub(crate) fn cluster_umis(
    counts: &FxHashMap<UmiKey, u64>,
    threshold: usize,
) -> FxHashMap<UmiKey, UmiKey> {
    let mut parents: FxHashMap<_, _> = counts.keys().map(|u| (u.clone(), u.clone())).collect();
    if threshold == 0 || counts.len() < 2 {
        return parents;
    }
    let mut ordered: Vec<_> = counts.iter().collect();
    ordered.sort_unstable_by(|a, b| b.1.cmp(a.1).then_with(|| a.0.compare(b.0)));
    for (parent, _) in ordered {
        if &parents[parent] != parent {
            continue;
        }
        // Only an identity entry is still eligible to become a child.
        let mut visit = |neighbor: UmiKey| {
            if let Some(value) = parents.get_mut(&neighbor) {
                if *value == neighbor {
                    *value = parent.clone();
                }
            }
        };
        if let UmiKey::Packed(bits) = parent {
            for i in 0..21 {
                let shift = 60 - i * 3;
                let orig = (bits >> shift) & 7u64;
                if orig == 0 {
                    break;
                }
                for digit in 1..=5 {
                    if digit != orig {
                        visit(UmiKey::Packed(bits ^ ((orig ^ digit) << shift)));
                    }
                }
            }
            if threshold == 1 {
                continue;
            }
        }
        let mut buf = parent.to_bytes();
        let first = if matches!(parent, UmiKey::Packed(_)) {
            2
        } else {
            1
        };
        for dist in first..=threshold.min(buf.len()) {
            visit_neighbors(&mut buf, 0, dist, &mut visit);
        }
    }
    parents
}

fn visit_neighbors(buf: &mut [u8], start: usize, dist: usize, visit: &mut impl FnMut(UmiKey)) {
    if dist == 0 {
        visit(UmiKey::from_bytes(buf));
        return;
    }
    for pos in start..=buf.len() - dist {
        let orig = buf[pos];
        for &b in BASES {
            if b != orig {
                buf[pos] = b;
                visit_neighbors(buf, pos + 1, dist - 1, visit);
            }
        }
        buf[pos] = orig;
    }
}
