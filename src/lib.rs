pub mod genotyper;
pub mod index;
pub mod parser;
pub mod pl;
pub mod schema;
pub mod store;
pub mod unifier;
pub mod writer;

use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};

use anyhow::Result;
use rayon::prelude::*;

use crate::genotyper::{DefaultDeepVariantAggregator, genotype_window_filtered};
use crate::index::{
    TargetRegions, load_cohort_metadata, plan_macro_regions_with_targets, read_sample_macro_region,
};
use crate::store::RegionStore;
use crate::writer::{
    CohortVcfWriter, EncodedWindowChunk, OutputIndexFormat,
    encode_indexed_window_records_for_format,
};

/// Maximum coordinate supported by the Tabix (`.tbi`) linear/binning index ($2^{29}$ bp).
pub const TABIX_MAX_CONTIG_LEN: u32 = 1 << 29;

/// Configuration for the `GLobster` DeepVariant gVCF-to-pVCF merge pipeline.
#[derive(Debug, Clone)]
pub struct MergeConfig {
    /// Paths to indexed single-sample DeepVariant `.g.vcf.gz` files.
    pub input_gvcfs: Vec<PathBuf>,
    /// Output population VCF path (`.vcf.gz` / `.bgz` for BGZF-compressed, or `.vcf` for plain text).
    pub output_vcf: PathBuf,
    /// On-the-fly index format to write alongside `.vcf.gz` output (default: `Tbi`).
    pub index_format: OutputIndexFormat,
    /// Optional target genomic regions (`-r` / `-R`) to restrict merging.
    pub target_regions: Option<TargetRegions>,
    /// Genomic Macro-Region size in base pairs (default: 30,000,000 bp).
    pub macro_region_size: u32,
    /// Genomic Micro-Window size in base pairs (default: 100,000 bp).
    pub window_size: u32,
    /// Maximum `SurrealKV` in-memory `vart` memtable size in MiB per Macro-Region (default: 256 MiB).
    pub max_memtable_mb: usize,
}

impl Default for MergeConfig {
    fn default() -> Self {
        Self {
            input_gvcfs: Vec::new(),
            output_vcf: PathBuf::from("merged.vcf.gz"),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            macro_region_size: 30_000_000,
            window_size: 100_000,
            max_memtable_mb: 256,
        }
    }
}

/// Summary statistics returned upon completing a cohort merge.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MergeStats {
    pub num_samples: usize,
    pub num_contigs: usize,
    pub num_macro_regions: usize,
    pub total_variant_sites: usize,
    pub output_index_path: Option<PathBuf>,
}

/// Executes the end-to-end `GLobster` parallel Macro-Region gVCF merge pipeline.
pub fn run_merge_pipeline(config: &MergeConfig) -> Result<MergeStats> {
    let cohort = load_cohort_metadata(&config.input_gvcfs)?;
    let macro_regions = plan_macro_regions_with_targets(
        &cohort.contigs,
        config.macro_region_size,
        config.window_size,
        config.target_regions.as_ref(),
    );

    let sample_names: Vec<String> = cohort
        .samples
        .iter()
        .map(|s| s.sample_name.clone())
        .collect();

    // Automatically upgrade Tbi -> Csi if any contig exceeds Tabix's 2^29 bp limit
    let effective_index_format = if config.index_format == OutputIndexFormat::Tbi
        && cohort
            .contigs
            .iter()
            .any(|c| c.length.unwrap_or(0) > TABIX_MAX_CONTIG_LEN)
    {
        OutputIndexFormat::Csi
    } else {
        config.index_format
    };

    let mut vcf_writer = CohortVcfWriter::create_with_index(
        &config.output_vcf,
        &cohort.contigs,
        &sample_names,
        effective_index_format,
    )?;
    let output_format = vcf_writer.output_format();
    let aggregator = DefaultDeepVariantAggregator;

    let mut total_variant_sites = 0usize;
    let memtable_bytes = config.max_memtable_mb.max(16) * 1024 * 1024;

    for region in &macro_regions {
        let (start_win, end_win) = region.window_id_range();
        let num_windows = (end_win - start_win + 1) as usize;
        let window_has_variants: Vec<AtomicBool> =
            (0..num_windows).map(|_| AtomicBool::new(false)).collect();

        let store = RegionStore::new_ephemeral(memtable_bytes)?;

        // Phase 1: Parallel sample ingest across the Macro-Region via in-memory Tabix/CSI index seeks
        cohort
            .samples
            .par_iter()
            .try_for_each(|sample| -> Result<()> {
                let sparse_windows = read_sample_macro_region(sample, region)?;
                for (win_id, buf) in &sparse_windows {
                    if !buf.variants.is_empty() && *win_id >= start_win && *win_id <= end_win {
                        window_has_variants[(*win_id - start_win) as usize]
                            .store(true, Ordering::Relaxed);
                    }
                }
                store.put_sparse_sample_windows(
                    region.contig_id,
                    sample.sample_id,
                    &sparse_windows,
                )?;
                Ok(())
            })?;

        // Phase 2: Parallel 100 kb Micro-Window prefix scan, allele unification, PL projection & BGZF compression
        let window_ids: Vec<u32> = (start_win..=end_win).collect();
        let encoded_windows: Vec<(usize, EncodedWindowChunk)> = window_ids
            .into_par_iter()
            .map(|win_id| -> Result<(usize, EncodedWindowChunk)> {
                let offset = (win_id - start_win) as usize;
                if !window_has_variants[offset].load(Ordering::Relaxed)
                    || !region.window_overlaps_targets(win_id)
                {
                    return Ok((0, EncodedWindowChunk::default()));
                }

                let (win_start, win_end) = region.window_bounds(win_id);
                let win_targets = region.window_target_intervals(win_id);
                let sample_buffers =
                    store.load_window(region.contig_id, win_id, cohort.samples.len())?;
                let merged_records = genotype_window_filtered(
                    &sample_buffers,
                    win_start,
                    win_end,
                    win_targets.as_deref(),
                    &aggregator,
                );
                if merged_records.is_empty() {
                    return Ok((0, EncodedWindowChunk::default()));
                }
                let site_count = merged_records.len();
                let encoded = encode_indexed_window_records_for_format(
                    region.contig_id,
                    &region.contig_name,
                    &merged_records,
                    output_format,
                )?;
                Ok((site_count, encoded))
            })
            .collect::<Result<Vec<_>>>()?;

        // Phase 3: Ordered BGZF block concatenation, on-the-fly index update & teardown of `store`
        for (site_count, chunk) in encoded_windows {
            total_variant_sites += site_count;
            vcf_writer.write_encoded_window(&region.contig_name, &chunk)?;
        }
    }

    let output_index_path = vcf_writer.finish_with_index()?;

    Ok(MergeStats {
        num_samples: cohort.samples.len(),
        num_contigs: cohort.contigs.len(),
        num_macro_regions: macro_regions.len(),
        total_variant_sites,
        output_index_path,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::write_indexed_gvcf_from_str;
    use noodles::bgzf;
    use std::fs::File;
    use std::io::Read;
    use tempfile::tempdir;

    #[test]
    fn test_end_to_end_multi_sample_multi_contig_merge() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("HG001.g.vcf.gz");
        let s2_path = dir.path().join("HG002.g.vcf.gz");
        let s3_path = dir.path().join("HG003.g.vcf.gz");
        let out_path = dir.path().join("cohort.vcf.gz");

        // Sample 1:
        // - chr1:1000 SNP A->G (0/1)
        // - chr1:1001..=150000 RefBlock (spans across 100kb micro-window boundary into window 1)
        // - chr1:120000 (inside window 1) covered by that RefBlock
        // - chr2:5000 RefBlock
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990
chr1\t1001\t.\tC\t<*>\t0\t.\tEND=150000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
chr2\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:35:50:30:0,70,700
";

        // Sample 2:
        // - chr1:1000 deletion AC->A (0/1), co-occurring with Sample 1's SNP A->G at chr1:1000!
        // - chr1:120000 SNP G->T (1/1) in window 1
        // - chr2:5000 RefCall (0/0) only -> should NOT emit a cohort variant site on chr2!
        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:25:40:20:0,50,500
chr1\t1000\t.\tAC\tA,<*>\t72.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:720,0,680,750,710,990
chr1\t1002\t.\tG\t<*>\t0\t.\tEND=119999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t120000\t.\tG\tT,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:900,120,0,900,120,900
chr2\t5000\t.\tA\tC,<*>\t5.0\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:20:18:17,1,0:0.05,0:0,20,250,30,260,300
";

        // Sample 3:
        // - chr1:1..=200000 single chromosome-wide RefBlock
        // - chr2:50000 completely absent (tests missingness `./.`)
        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003
chr1\t1\t.\tN\t<*>\t0\t.\tEND=200000\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        let config = MergeConfig {
            input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
            output_vcf: out_path.clone(),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            macro_region_size: 200_000,
            window_size: 100_000,
            max_memtable_mb: 32,
        };

        let stats = run_merge_pipeline(&config)?;
        assert_eq!(stats.num_samples, 3);
        assert_eq!(stats.num_contigs, 2);
        assert_eq!(stats.total_variant_sites, 2); // chr1:1000 and chr1:120000 (chr2:5000 RefCall suppressed)
        let idx_path = stats.output_index_path.expect("expected .tbi index");
        assert!(idx_path.exists());

        // Verify the on-the-fly index can seek directly to window 1 (chr1:120000)
        let out_index = crate::index::LoadedIndex::load_for_vcf(&out_path)?;
        let chunks = out_index.query_chunks("chr1", 119_000, 121_000)?;
        assert_eq!(chunks.len(), 1);

        let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
        let mut out_text = String::new();
        reader.read_to_string(&mut out_text)?;

        let data_lines: Vec<&str> = out_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 2);

        // Site 1: chr1:1000 unified REF="AC", ALTs=["GC", "A"] (encounter order: Sample 1's right-padded SNP "GC", then Sample 2's deletion "A")
        // Sample 1 had A->G (allele 1 "GC") => 0/1
        // Sample 2 had AC->A (allele 2 "A") => 0/2
        // Sample 3 had RefBlock => 0/0 with multi-allelic projected PL [0, 65, 650, 65, 650, 650]
        assert!(
            data_lines[0].starts_with(
                "chr1\t1000\t.\tAC\tGC,A\t72.0\tPASS\tDP=92;AN=6;AC=1,1\tGT:GQ:DP:AD:VAF:PL\t"
            ),
            "actual line 0: {}",
            data_lines[0]
        );
        assert!(data_lines[0].contains("\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990\t"));
        assert!(data_lines[0].contains("\t0/2:50:30:15,0,15:0,0.5:720,750,990,0,710,680\t"));
        assert!(data_lines[0].ends_with("\t0/0:50:30:.:.:0,65,650,65,650,650"));

        // Site 2: chr1:120000 in micro-window 1 (100001..=200000)
        // Sample 1 covered by clamped RefBlock (MIN_DP=24, PL=[0,45,450])
        // Sample 2 1/1 T
        // Sample 3 covered by clamped RefBlock (MIN_DP=30, PL=[0,65,650])
        assert_eq!(
            data_lines[1],
            "chr1\t120000\t.\tG\tT\t90.0\tPASS\tDP=94;AN=6;AC=2\tGT:GQ:DP:AD:VAF:PL\t0/0:45:24:.:.:0,45,450\t1/1:60:40:0,40:1:900,120,0\t0/0:50:30:.:.:0,65,650"
        );

        // Now test target region filtering (-r / -R): restrict strictly to chr1:115000-125000
        let filtered_out_path = dir.path().join("cohort.filtered.vcf.gz");
        let mut target_regions = TargetRegions::new();
        target_regions.add_region_str("chr1:115000-125000")?;

        let filtered_config = MergeConfig {
            input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
            output_vcf: filtered_out_path.clone(),
            index_format: OutputIndexFormat::Tbi,
            target_regions: Some(target_regions.clone()),
            macro_region_size: 200_000,
            window_size: 100_000,
            max_memtable_mb: 32,
        };
        let filtered_stats = run_merge_pipeline(&filtered_config)?;
        assert_eq!(filtered_stats.num_macro_regions, 1); // chr2 skipped completely
        assert_eq!(filtered_stats.total_variant_sites, 1); // only chr1:120000 emitted

        let mut f_reader = bgzf::io::Reader::new(File::open(&filtered_out_path)?);
        let mut f_text = String::new();
        f_reader.read_to_string(&mut f_text)?;
        let f_lines: Vec<&str> = f_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(f_lines.len(), 1);
        assert_eq!(f_lines[0], data_lines[1]);

        // Also test BCF2 (.bcf) end-to-end output + on-the-fly .bcf.csi index
        let bcf_out_path = dir.path().join("cohort.bcf");
        let bcf_config = MergeConfig {
            input_gvcfs: vec![s1_path, s2_path, s3_path],
            output_vcf: bcf_out_path.clone(),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            macro_region_size: 200_000,
            window_size: 100_000,
            max_memtable_mb: 32,
        };
        let bcf_stats = run_merge_pipeline(&bcf_config)?;
        assert_eq!(bcf_stats.total_variant_sites, 2);
        let bcf_idx = bcf_stats.output_index_path.expect("expected .bcf.csi index");
        assert!(bcf_idx.exists());
        assert!(bcf_idx.to_string_lossy().ends_with(".bcf.csi"));

        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        assert_eq!(bcf_header.sample_names().len(), 3);
        let bcf_records: Vec<_> = bcf_reader
            .records()
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(bcf_records.len(), 2);

        // Convert decoded BCF2 records back to VCF text via noodles::vcf::io::Writer and verify exact match
        use noodles::vcf::variant::io::Write as _;
        let mut vcf_reencoded = Vec::new();
        {
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut vcf_reencoded);
            for bcf_rec in &bcf_records {
                let rec_buf =
                    noodles::vcf::variant::RecordBuf::try_from_variant_record(&bcf_header, bcf_rec)?;
                vcf_writer.write_variant_record(&bcf_header, &rec_buf)?;
            }
        }
        let bcf_as_vcf_text = String::from_utf8(vcf_reencoded)?;
        let bcf_as_vcf_lines: Vec<&str> = bcf_as_vcf_text.lines().collect();
        assert_eq!(bcf_as_vcf_lines.len(), 2);
        assert!(
            bcf_as_vcf_lines[0].starts_with("chr1\t1000\t.\tAC\tGC,A\t72\tPASS\tDP=92;AN=6;AC=1,1\tGT:GQ:DP:AD:VAF:PL\t")
        );
        assert!(
            bcf_as_vcf_lines[1].starts_with("chr1\t120000\t.\tG\tT\t90\tPASS\tDP=94;AN=6;AC=2\tGT:GQ:DP:AD:VAF:PL\t")
        );

        Ok(())
    }
}
