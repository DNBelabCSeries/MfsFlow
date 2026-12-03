pub(super) fn balance_tid_chunks(
    tids_with_loads: &[(u32, u64)],
    max_workers: usize,
) -> Vec<Vec<u32>> {
    if tids_with_loads.is_empty() {
        return Vec::new();
    }
    let workers = max_workers.max(1).min(tids_with_loads.len());
    let mut sorted: Vec<(u32, u64, usize)> = tids_with_loads
        .iter()
        .enumerate()
        .map(|(idx, &(tid, load))| (tid, load, idx))
        .collect();
    sorted.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.2.cmp(&b.2)));

    let mut chunks: Vec<Vec<u32>> = vec![Vec::new(); workers];
    let mut loads: Vec<u64> = vec![0; workers];
    for (tid, load, _) in sorted {
        let target = (0..workers)
            .min_by_key(|&i| (loads[i], chunks[i].len(), i))
            .unwrap_or(0);
        chunks[target].push(tid);
        loads[target] += load;
    }
    chunks.into_iter().filter(|c| !c.is_empty()).collect()
}

pub(super) fn partition_contiguous_tids(
    tids_with_loads: &[(u32, u64)],
    max_workers: usize,
) -> Vec<Vec<u32>> {
    if tids_with_loads.is_empty() {
        return Vec::new();
    }
    let workers = max_workers.max(1).min(tids_with_loads.len());
    if workers == 1 {
        return vec![tids_with_loads.iter().map(|&(tid, _)| tid).collect()];
    }
    let weights: Vec<u64> = tids_with_loads
        .iter()
        .map(|&(_, load)| load.max(1))
        .collect();
    let total_weight: u64 = weights.iter().sum();
    let mut remaining_weight = total_weight;
    let mut target_per_slice = (total_weight as f64) / (workers as f64);

    let mut slices = Vec::with_capacity(workers);
    let mut current_slice = Vec::new();
    let mut current_weight = 0u64;

    for (idx, (&(tid, _), &weight)) in tids_with_loads.iter().zip(weights.iter()).enumerate() {
        current_slice.push(tid);
        current_weight += weight;
        remaining_weight -= weight;
        let remaining_refs = tids_with_loads.len() - idx - 1;
        let remaining_slices = workers - slices.len() - 1;
        if remaining_slices > 0
            && remaining_refs >= remaining_slices
            && ((current_weight as f64) >= target_per_slice || remaining_refs == remaining_slices)
        {
            slices.push(current_slice);
            current_slice = Vec::new();
            current_weight = 0;
            target_per_slice = (remaining_weight as f64) / (remaining_slices as f64);
        }
    }
    if !current_slice.is_empty() {
        slices.push(current_slice);
    }
    slices
}
