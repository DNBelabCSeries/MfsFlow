use std::cmp::Ordering as CmpOrdering;
use std::hash::{Hash, Hasher};

use rustc_hash::{FxHashMap, FxHashSet};

#[derive(Clone, Eq)]
pub(crate) enum UmiKey {
    Inline { len: u8, buf: [u8; 16] },
    Heap(Box<[u8]>),
}

impl UmiKey {
    pub(crate) fn from_bytes(bytes: &[u8]) -> Self {
        if bytes.len() <= 16 {
            let mut buf = [0u8; 16];
            buf[..bytes.len()].copy_from_slice(bytes);
            Self::Inline {
                len: bytes.len() as u8,
                buf,
            }
        } else {
            Self::Heap(bytes.to_vec().into_boxed_slice())
        }
    }

    pub(crate) fn as_slice(&self) -> &[u8] {
        match self {
            Self::Inline { len, buf } => &buf[..usize::from(*len)],
            Self::Heap(b) => b,
        }
    }
}

impl PartialEq for UmiKey {
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl Hash for UmiKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_slice().hash(state);
    }
}

impl Ord for UmiKey {
    fn cmp(&self, other: &Self) -> CmpOrdering {
        self.as_slice().cmp(other.as_slice())
    }
}

impl PartialOrd for UmiKey {
    fn partial_cmp(&self, other: &Self) -> Option<CmpOrdering> {
        Some(self.cmp(other))
    }
}

pub(crate) type CorrectionMap = FxHashMap<usize, FxHashMap<usize, FxHashMap<UmiKey, UmiKey>>>;

/// Deterministically map low-count UMI neighbors to higher-count parents,
/// matching `mfsflow/scripts/umi_utils.py::cluster_umis` semantics.
pub(crate) fn cluster_umis(
    counts: &FxHashMap<UmiKey, u64>,
    threshold: usize,
) -> FxHashMap<UmiKey, UmiKey> {
    let mut unique_umis: Vec<(&UmiKey, u64)> = counts.iter().map(|(u, &c)| (u, c)).collect();
    unique_umis.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));

    let mut parent_map: FxHashMap<UmiKey, UmiKey> = FxHashMap::default();
    parent_map.reserve(unique_umis.len());
    for (u, _) in &unique_umis {
        parent_map.insert((*u).clone(), (*u).clone());
    }
    if threshold == 0 || unique_umis.is_empty() {
        return parent_map;
    }

    let umi_set: FxHashSet<&[u8]> = unique_umis.iter().map(|(u, _)| u.as_slice()).collect();
    let mut visited: FxHashSet<UmiKey> = FxHashSet::default();

    for (parent, _) in &unique_umis {
        if visited.contains(*parent) {
            continue;
        }
        let mut buf = (*parent).as_slice().to_vec();
        let mut neighbors = Vec::new();
        for dist in 1..=threshold {
            collect_hamming_neighbors(&mut buf, 0, dist, &umi_set, &visited, &mut neighbors);
        }
        for neighbor in neighbors {
            if neighbor != **parent && !visited.contains(&neighbor) {
                visited.insert(neighbor.clone());
                parent_map.insert(neighbor, (*parent).clone());
            }
        }
    }
    parent_map
}

fn collect_hamming_neighbors(
    buf: &mut Vec<u8>,
    start_pos: usize,
    remaining_dist: usize,
    umi_set: &FxHashSet<&[u8]>,
    visited: &FxHashSet<UmiKey>,
    out: &mut Vec<UmiKey>,
) {
    if remaining_dist == 0 {
        if umi_set.contains(buf.as_slice()) {
            let key = UmiKey::from_bytes(buf);
            if !visited.contains(&key) {
                out.push(key);
            }
        }
        return;
    }
    let len = buf.len();
    if start_pos + remaining_dist > len {
        return;
    }
    const BASES: [u8; 5] = *b"ACGTN";
    for pos in start_pos..=(len - remaining_dist) {
        let orig = buf[pos];
        for &b in &BASES {
            if b == orig {
                continue;
            }
            buf[pos] = b;
            collect_hamming_neighbors(buf, pos + 1, remaining_dist - 1, umi_set, visited, out);
        }
        buf[pos] = orig;
    }
}
