use crate::schema::{
    AlleleBytes, GenotypeAllele, REF_FLAG_MISSING_GT, RefBlock, VariantRecord,
};
use smallvec::SmallVec;

/// Number of diploid genotypes (`Number=G`) for `num_alleles` total alleles (including `REF`).
#[inline]
pub const fn diploid_pl_count(num_alleles: usize) -> usize {
    (num_alleles * (num_alleles + 1)) / 2
}

/// VCF 4.3 colexicographical 0-based index for diploid genotype `(a, b)`.
#[inline]
pub const fn diploid_pl_index(a: usize, b: usize) -> usize {
    let (u, v) = if a <= b { (a, b) } else { (b, a) };
    (v * (v + 1)) / 2 + u
}

/// Checks whether a sample's local allele (`sample_alt` with `sample_ref`), when right-padded
/// to match `cohort_ref`, is identical to `cohort_alt` without allocating.
#[inline]
pub fn allele_matches_padded(
    sample_ref: &[u8],
    sample_alt: &[u8],
    cohort_ref: &[u8],
    cohort_alt: &[u8],
) -> bool {
    if sample_ref.len() > cohort_ref.len() {
        return false;
    }
    // Symbolic alleles like `<*>` or `*` do not get right-padded with reference bases.
    if sample_alt.starts_with(b"<") || sample_alt == b"*" {
        return sample_alt == cohort_alt;
    }
    let pad_len = cohort_ref.len() - sample_ref.len();
    if cohort_alt.len() != sample_alt.len() + pad_len {
        return false;
    }
    if !cohort_alt.starts_with(sample_alt) {
        return false;
    }
    let ref_suffix = &cohort_ref[sample_ref.len()..];
    &cohort_alt[sample_alt.len()..] == ref_suffix
}

/// Right-pads a sample's alternate allele with trailing reference bases from `cohort_ref`.
#[inline]
pub fn normalize_allele(
    sample_ref: &[u8],
    sample_alt: &[u8],
    cohort_ref: &[u8],
) -> AlleleBytes {
    if sample_alt.starts_with(b"<") || sample_alt == b"*" || sample_ref.len() >= cohort_ref.len() {
        return AlleleBytes::from_slice(sample_alt);
    }
    let suffix = &cohort_ref[sample_ref.len()..];
    let mut out = AlleleBytes::with_capacity(sample_alt.len() + suffix.len());
    out.extend_from_slice(sample_alt);
    out.extend_from_slice(suffix);
    out
}

/// Conservatively aggregates one or more sorted `RefBlock`s overlapping `[span_start, span_end]`.
///
/// - If `blocks` do not contiguously cover `[span_start, span_end]`, or any overlapping block
///   has a missing genotype (`./.`), returns a missing `RefBlock` (`REF_FLAG_MISSING_GT`).
/// - Otherwise, takes the minimum `min_dp`, `gq`, `pl_01`, and `pl_11` across all blocks
///   overlapping the span.
pub fn aggregate_ref_blocks(
    blocks: &[RefBlock],
    span_start: u32,
    span_end: u32,
) -> Option<RefBlock> {
    if blocks.is_empty() || span_start > span_end {
        return None;
    }

    let mut expected_pos = span_start;
    let mut min_dp = u16::MAX;
    let mut min_gq = u8::MAX;
    let mut min_pl_01 = u16::MAX;
    let mut min_pl_11 = u16::MAX;
    let mut any_missing = false;
    let mut any_overlap = false;

    for b in blocks {
        if b.end < span_start {
            continue;
        }
        if b.start > span_end {
            break;
        }
        any_overlap = true;

        // Check for gap before this block
        if b.start > expected_pos {
            any_missing = true;
        }
        if b.is_missing() {
            any_missing = true;
        }

        min_dp = min_dp.min(b.min_dp);
        min_gq = min_gq.min(b.gq);
        min_pl_01 = min_pl_01.min(b.pl_01);
        min_pl_11 = min_pl_11.min(b.pl_11);

        if b.end >= expected_pos {
            expected_pos = b.end.saturating_add(1);
        }
    }

    if !any_overlap {
        return None;
    }

    if expected_pos <= span_end {
        // Span was not covered all the way to `span_end`
        any_missing = true;
    }

    if any_missing {
        Some(RefBlock::new(
            span_start,
            span_end,
            if min_dp == u16::MAX { 0 } else { min_dp },
            0,
            0,
            0,
            REF_FLAG_MISSING_GT,
        ))
    } else {
        Some(RefBlock::new(
            span_start,
            span_end,
            min_dp,
            min_pl_01,
            min_pl_11,
            min_gq,
            0,
        ))
    }
}

/// Projects a `RefBlock`'s 3 likelihoods (`[0, pl_01, pl_11]`) into a cohort site
/// with `num_cohort_alts` concrete alternate alleles (`K`), writing `(K+1)(K+2)/2` entries.
#[inline]
pub fn project_ref_block_pl(
    block: &RefBlock,
    num_cohort_alts: usize,
    out_pl: &mut SmallVec<[u16; 6]>,
) {
    let total_alleles = 1 + num_cohort_alts;
    out_pl.clear();
    out_pl.reserve(diploid_pl_count(total_alleles));

    if block.is_missing() {
        out_pl.resize(diploid_pl_count(total_alleles), 0);
        return;
    }

    // k = 0: (0, 0) -> REF/REF
    out_pl.push(0);

    // k = 1..=K:
    //   j = 0 -> (0, k) uses pl_01 (REF / <*>)
    //   j = 1..=k -> (j, k) uses pl_11 (<*> / <*>)
    for k in 1..total_alleles {
        out_pl.push(block.pl_01);
        for _j in 1..=k {
            out_pl.push(block.pl_11);
        }
    }
}

/// Projects a sample's `VariantRecord` (`GT` and `PL`) into the unified cohort allele list
/// `[cohort_ref, cohort_alts[0], ..., cohort_alts[K-1]]`.
///
/// Returns the remapped diploid `GT` in the cohort allele index space and populates `out_pl`.
pub fn project_variant_record_pl(
    var: &VariantRecord,
    cohort_ref: &[u8],
    cohort_alts: &[AlleleBytes],
    out_pl: &mut SmallVec<[u16; 6]>,
) -> [GenotypeAllele; 2] {
    let m_s = var.alt_alleles.len();
    let non_ref_idx = m_s + 1; // Index of `<*>` in the sample's gVCF PL table
    let k_cohort = cohort_alts.len();
    let total_cohort_alleles = 1 + k_cohort;

    // 1. Map each cohort allele (0..=K) to the sample's local allele index (0..=m_s+1)
    let mut cohort_to_sample: SmallVec<[usize; 8]> = SmallVec::with_capacity(total_cohort_alleles);
    cohort_to_sample.push(0); // REF -> 0

    // Also track where each of the sample's local concrete alleles (1..=m_s) lands in the cohort
    let mut sample_to_cohort: SmallVec<[GenotypeAllele; 4]> = SmallVec::with_capacity(m_s + 1);
    sample_to_cohort.push(GenotypeAllele::REF);
    sample_to_cohort.resize(m_s + 1, GenotypeAllele::MISSING);

    for (c_idx, c_alt) in cohort_alts.iter().enumerate() {
        let cohort_allele_idx = c_idx + 1;
        let mut matched_local = None;
        for (s_idx, s_alt) in var.alt_alleles.iter().enumerate() {
            if allele_matches_padded(&var.ref_allele, s_alt, cohort_ref, c_alt) {
                matched_local = Some(s_idx + 1);
                if cohort_allele_idx < u8::MAX as usize {
                    sample_to_cohort[s_idx + 1] = GenotypeAllele::allele(cohort_allele_idx as u8);
                }
                break;
            }
        }
        cohort_to_sample.push(matched_local.unwrap_or(non_ref_idx));
    }

    // 2. Remap called GT without re-calling
    let remap_gt = |g: GenotypeAllele| -> GenotypeAllele {
        match g.index() {
            None => GenotypeAllele::MISSING,
            Some(0) => GenotypeAllele::REF,
            Some(local_idx) if local_idx <= m_s => sample_to_cohort[local_idx],
            Some(_) => GenotypeAllele::MISSING,
        }
    };
    let remapped_gt = [remap_gt(var.gt[0]), remap_gt(var.gt[1])];

    // 3. Project PL table via colexicographical index lookup
    let num_out_pl = diploid_pl_count(total_cohort_alleles);
    out_pl.clear();
    out_pl.reserve(num_out_pl);

    let expected_sample_pl = diploid_pl_count(var.total_gvcf_alleles());
    if var.pl.len() < expected_sample_pl {
        // Fallback if sample record had missing/truncated PL
        out_pl.resize(num_out_pl, 0);
        return remapped_gt;
    }

    for k in 0..total_cohort_alleles {
        let sk = cohort_to_sample[k];
        for j in 0..=k {
            let sj = cohort_to_sample[j];
            let src_idx = diploid_pl_index(sj, sk);
            out_pl.push(var.pl[src_idx]);
        }
    }

    remapped_gt
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::FilterStatus;
    use smallvec::smallvec;

    #[test]
    fn test_colexicographical_indexing() {
        assert_eq!(diploid_pl_index(0, 0), 0);
        assert_eq!(diploid_pl_index(0, 1), 1);
        assert_eq!(diploid_pl_index(1, 1), 2);
        assert_eq!(diploid_pl_index(0, 2), 3);
        assert_eq!(diploid_pl_index(1, 2), 4);
        assert_eq!(diploid_pl_index(2, 2), 5);
        assert_eq!(diploid_pl_count(3), 6);
        assert_eq!(diploid_pl_count(4), 10);
    }

    #[test]
    fn test_ref_block_pl_projection_multiallelic() {
        // Sample is in a RefBlock with PL = [0, 45, 450]
        // Cohort site has 2 alternate alleles: ALT1, ALT2 (3 alleles total -> 6 PL values)
        let block = RefBlock::new(100, 200, 30, 45, 450, 45, 0);
        let mut out_pl = SmallVec::new();
        project_ref_block_pl(&block, 2, &mut out_pl);

        // Expected order:
        // (0,0)=0, (0,1)=45, (1,1)=450, (0,2)=45, (1,2)=450, (2,2)=450
        assert_eq!(out_pl.as_slice(), &[0, 45, 450, 45, 450, 450]);
    }

    #[test]
    fn test_variant_pl_projection_with_unseen_allele_and_padding() {
        // Sample A called SNP at pos=100: REF="A", ALT=["G"], implicit "<*>"
        // Sample A's gVCF PL for [A, G, <*>]:
        //   (A,A)=300, (A,G)=0, (G,G)=350, (A,<*>)=320, (G,<*>)=340, (<*>,<*>)=900
        let sample_a = VariantRecord {
            pos: 100,
            qual: 30.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 30,
            dp: 25,
            ad: smallvec![12, 13],
            vaf: smallvec![0.52],
            pl: smallvec![300, 0, 350, 320, 340, 900],
        };

        // Cohort at pos=100 also has a deletion from Sample B: REF="ACGT", ALT1="GCGT" (Sample A's SNP padded), ALT2="A" (Sample B's deletion)
        let cohort_ref = b"ACGT";
        let cohort_alts = [
            AlleleBytes::from_slice(b"GCGT"),
            AlleleBytes::from_slice(b"A"),
        ];

        let mut out_pl = SmallVec::new();
        let remapped_gt =
            project_variant_record_pl(&sample_a, cohort_ref, &cohort_alts, &mut out_pl);

        assert_eq!(
            remapped_gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        // Cohort alleles: 0="ACGT"(->0), 1="GCGT"(->1), 2="A"(->2 i.e. <*>)
        // So cohort PL should match sample_a's 6-element PL table directly!
        assert_eq!(out_pl.as_slice(), &[300, 0, 350, 320, 340, 900]);

        // Now flip cohort ALT order: ALT1="A" (unseen in Sample A -> <*>), ALT2="GCGT" (Sample A's allele 1)
        let cohort_alts_flipped = [
            AlleleBytes::from_slice(b"A"),
            AlleleBytes::from_slice(b"GCGT"),
        ];
        let remapped_gt_flipped =
            project_variant_record_pl(&sample_a, cohort_ref, &cohort_alts_flipped, &mut out_pl);

        // Sample A's GT 0/1 should now be remapped to 0/2!
        assert_eq!(
            remapped_gt_flipped,
            [GenotypeAllele::REF, GenotypeAllele::allele(2)]
        );
        // Cohort alleles: 0->0(A), 1->2(<*>), 2->1(G)
        // (0,0) -> (0,0) = 300
        // (0,1) -> (0,2) = 320
        // (1,1) -> (2,2) = 900
        // (0,2) -> (0,1) = 0
        // (1,2) -> (2,1) = (1,2) = 340
        // (2,2) -> (1,1) = 350
        assert_eq!(out_pl.as_slice(), &[300, 320, 900, 0, 340, 350]);
    }

    #[test]
    fn test_aggregate_ref_blocks_across_deletion_span() {
        let blocks = [
            RefBlock::new(95, 101, 30, 60, 900, 60, 0),
            RefBlock::new(102, 110, 18, 24, 300, 24, 0),
        ];

        // Span 100..=103 crosses both blocks -> takes conservative minimum
        let agg = aggregate_ref_blocks(&blocks, 100, 103).unwrap();
        assert!(!agg.is_missing());
        assert_eq!(agg.min_dp, 18);
        assert_eq!(agg.gq, 24);
        assert_eq!(agg.pl_01, 24);
        assert_eq!(agg.pl_11, 300);

        // Gap in coverage (100..=115 extends past 110) -> marked missing
        let agg_gap = aggregate_ref_blocks(&blocks, 100, 115).unwrap();
        assert!(agg_gap.is_missing());
        assert_eq!(agg_gap.pl_array(), [0, 0, 0]);
    }
}
