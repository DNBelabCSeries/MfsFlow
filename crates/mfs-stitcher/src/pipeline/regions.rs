use super::GeneInfo;

pub(super) fn gene_cluster_ranges(genes: &[GeneInfo]) -> Vec<(usize, usize)> {
    if genes.is_empty() {
        return Vec::new();
    }

    let mut ranges = Vec::new();
    let mut cluster_start = 0;
    let mut cluster_end = genes[0].end;

    for (index, gene) in genes.iter().enumerate().skip(1) {
        if gene.start > cluster_end.saturating_add(1) {
            ranges.push((cluster_start, index));
            cluster_start = index;
            cluster_end = gene.end;
        } else {
            cluster_end = cluster_end.max(gene.end);
        }
    }
    ranges.push((cluster_start, genes.len()));
    ranges
}
