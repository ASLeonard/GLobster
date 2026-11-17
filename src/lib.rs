pub mod genotyper;
pub mod index;
pub mod parser;
pub mod pl;
pub mod ploidy;
pub mod schema;
pub mod store;
pub mod unifier;
pub mod writer;

use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};

use anyhow::Result;
use rayon::prelude::*;

use crate::genotyper::{
    DefaultDeepVariantAggregator, FilterConfig, genotype_window_with_config,
};
use crate::index::{
    TargetRegions, load_cohort_metadata, plan_macro_regions_with_targets, read_sample_macro_region,
};
use crate::ploidy::PloidyConfig;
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
    /// Ploidy, sex chromosome (`chrX`/`chrY`), PAR (`PAR1`/`PAR2`), and haploid contig configuration.
    pub ploidy_config: PloidyConfig,
    /// Site-level `FILTER` (`PASS` / `<REASON>`) quality control thresholds.
    pub filter_config: FilterConfig,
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
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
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
    let active_contigs = cohort.active_contigs();
    let macro_regions = plan_macro_regions_with_targets(
        &active_contigs,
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
                    config.ploidy_config.validate_sample_window(
                        &region.contig_name,
                        &sample.sample_name,
                        buf,
                    )?;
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
                let merged_records = genotype_window_with_config(
                    &sample_buffers,
                    win_start,
                    win_end,
                    win_targets.as_deref(),
                    Some((&region.contig_name, &sample_names, &config.ploidy_config)),
                    &config.filter_config,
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
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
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
        // Sample 3 had RefBlock (DP=34, MIN_DP=30) => 0/0 with multi-allelic projected PL [0, 65, 650, 65, 650, 650]
        assert!(
            data_lines[0].starts_with(
                "chr1\t1000\t.\tAC\tGC,A\t72.0\tPASS\tDP=96;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t"
            ),
            "actual line 0: {}",
            data_lines[0]
        );
        assert!(data_lines[0].contains("\t0/1:48:32:.:16,16,0:0.5,0:550,0,520,600,580,990:PASS\t"));
        assert!(data_lines[0].contains("\t0/2:50:30:.:15,0,15:0,0.5:720,750,990,0,710,680:PASS\t"));
        assert!(data_lines[0].ends_with("\t0/0:50:34:30:.:.:0,65,650,65,650,650:PASS"));

        // Site 2: chr1:120000 in micro-window 1 (100001..=200000)
        // Sample 1 covered by clamped RefBlock (DP=28, MIN_DP=24, PL=[0,45,450])
        // Sample 2 1/1 T (DP=40)
        // Sample 3 covered by clamped RefBlock (DP=34, MIN_DP=30, PL=[0,65,650])
        assert_eq!(
            data_lines[1],
            "chr1\t120000\t.\tG\tT\t90.0\tPASS\tDP=102;NS=3;AN=6;AC=2;AF=0.3333;AQ=900\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/0:45:28:24:.:.:0,45,450:PASS\t1/1:60:40:.:0,40:1:900,120,0:PASS\t0/0:50:34:30:.:.:0,65,650:PASS"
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
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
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
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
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
            bcf_as_vcf_lines[0].starts_with("chr1\t1000\t.\tAC\tGC,A\t72\tPASS\tDP=96;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t")
        );
        assert!(
            bcf_as_vcf_lines[1].starts_with("chr1\t120000\t.\tG\tT\t90\tPASS\tDP=102;NS=3;AN=6;AC=2;AF=0.3333;AQ=900\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t")
        );

        Ok(())
    }

    #[test]
    fn test_haploid_sex_chromosomes_par_and_mitochondrial_merge() -> Result<()> {
        use crate::ploidy::SampleSex;

        let dir = tempdir()?;
        let male_path = dir.path().join("MALE_XY.g.vcf.gz");
        let female_path = dir.path().join("FEMALE_XX.g.vcf.gz");
        let par_bed_path = dir.path().join("par.bed");
        let vcf_out_path = dir.path().join("sex_cohort.vcf.gz");
        let bcf_out_path = dir.path().join("sex_cohort.bcf");

        std::fs::write(
            &par_bed_path,
            "chrX\t10000\t2781479\nchrX\t155701382\t156030895\n",
        )?;

        // Test scenarios with explicit --par-bed and --haploid-contigs chrM:
        // 1. chrX:500000 (inside PAR BED 10001..=2781479):
        //    - Male has 0/1 (diploid in PAR1)
        //    - Female has 0/0 RefBlock (diploid in PAR1)
        //    => Expected: AN=4, AC=1, Male=0/1 (3 PLs), Female=0/0 (3 PLs)
        // 2. chrX:5000000 (non-PAR chrX):
        //    - Male has native haploid `1` (G->A, PL=800,0,990 for [G, A, <*>])
        //    - Female has 0/1 (G->A, diploid) -> remains `0/1` with 3 PLs
        //    => Expected: AN=3, AC=2, Male=`1:...:800,0`, Female=`0/1:...:450,0,420`
        // 3. chrX:6000000 (non-PAR chrX):
        //    - Male has native haploid RefBlock (`0`, PL=0,55)
        //    - Female has 1/1 (C->T)
        //    => Expected: AN=3, AC=2, Male=`0:55:22:.:.:0,55`, Female=`1/1:60:30:0,30:1:700,90,0`
        // 4. chrY:5000000 (non-PAR chrY):
        //    - Male has native haploid variant `1` (A->G, PL=600,0,900 for [A, G, <*>])
        //    - Female has a spurious RefBlock/variant at chrY:5000000 AND a female-only artifact at chrY:8000000!
        //    => Expected:
        //       * chrY:5000000 emitted with AN=1, AC=1, Male=`1:50:20:0,20:1:600,0`, Female=`.:.:.:.:.:.`
        //       * chrY:8000000 (female-only artifact on chrY) is completely suppressed from cohort site discovery!
        // 5. chrM:1000 (explicitly configured via --haploid-contigs chrM):
        //    - Male has haploid `1` (T->C, PL=500,0,800)
        //    - Female has haploid RefBlock `0` (PL=0,400)
        //    => Expected: AN=2, AC=1, Male=`1:45:80:0,80:1:500,0`, Female=`0:40:60:.:.:0,400`
        let male_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=10000000>
##contig=<ID=chrY,length=10000000>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_XY
chrX\t500000\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:500,0,480,550,520,990
chrX\t5000000\t.\tG\tA,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:60:25:0,25,0:1,0:800,0,990
chrX\t5000001\t.\tN\t<*>\t0\t.\tEND=7000000\tGT:GQ:MIN_DP:PL\t0:55:22:0,55
chrY\t5000000\t.\tA\tG,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:50:20:0,20,0:1,0:600,0,900
chrY\t5000001\t.\tN\t<*>\t0\t.\tEND=9000000\tGT:GQ:MIN_DP:PL\t0:45:18:0,45
chrM\t1000\t.\tT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:45:80:0,80,0:1,0:500,0,800
";

        let female_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=10000000>
##contig=<ID=chrY,length=10000000>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFEMALE_XX
chrX\t1\t.\tN\t<*>\t0\t.\tEND=1000000\tGT:GQ:MIN_DP:PL\t0/0:50:30:0,60,600
chrX\t5000000\t.\tG\tA,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:42:30:15,15,0:0.5,0:450,0,420,500,480,990
chrX\t6000000\t.\tC\tT,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:30:0,30,0:1,0:700,90,0,750,110,990
chrY\t1\t.\tN\t<*>\t0\t.\tEND=7999999\tGT:GQ:MIN_DP:PL\t0/0:20:5:0,15,150
chrY\t8000000\t.\tC\tA,<*>\t35.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:6:3,3,0:0.5,0:350,0,300,400,380,800
chrM\t1\t.\tN\t<*>\t0\t.\tEND=16569\tGT:GQ:MIN_DP:PL\t0:40:60:0,400
";

        write_indexed_gvcf_from_str(&male_path, male_vcf)?;
        write_indexed_gvcf_from_str(&female_path, female_vcf)?;

        let mut ploidy_config = PloidyConfig::new();
        ploidy_config.load_par_bed_file(&par_bed_path)?;
        ploidy_config.add_haploid_contigs_str("chrM");
        ploidy_config.set_sample_sex("MALE_XY", SampleSex::Male);
        ploidy_config.set_sample_sex("FEMALE_XX", SampleSex::Female);

        let vcf_config = MergeConfig {
            input_gvcfs: vec![male_path.clone(), female_path.clone()],
            output_vcf: vcf_out_path.clone(),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: ploidy_config.clone(),
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
        };
        let vcf_stats = run_merge_pipeline(&vcf_config)?;
        // 5 cohort sites total (chrY:8000000 female artifact is suppressed!)
        assert_eq!(vcf_stats.total_variant_sites, 5);

        let mut reader = bgzf::io::Reader::new(File::open(&vcf_out_path)?);
        let mut out_text = String::new();
        reader.read_to_string(&mut out_text)?;
        let lines: Vec<&str> = out_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 5);

        // 1. chrX:500000 (PAR1 -> both diploid, NS=2, AN=4, AC=1, AF=0.25)
        assert_eq!(
            lines[0],
            "chrX\t500000\t.\tA\tG\t50.0\tPASS\tDP=58;NS=2;AN=4;AC=1;AF=0.25;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:28:.:14,14:0.5:500,0,480:PASS\t0/0:50:30:30:.:.:0,60,600:PASS"
        );
        // 2. chrX:5000000 (non-PAR -> Male coerced to haploid `1`, Female diploid `0/1`, NS=2, AN=3, AC=2, AF=0.6667)
        assert_eq!(
            lines[1],
            "chrX\t5000000\t.\tG\tA\t80.0\tPASS\tDP=55;NS=2;AN=3;AC=2;AF=0.6667;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:60:25:.:0,25:1:800,0:PASS\t0/1:42:30:.:15,15:0.5:450,0,420:PASS"
        );
        // 3. chrX:6000000 (non-PAR -> Male native haploid RefBlock `0`, Female diploid `1/1`, NS=2, AN=3, AC=2, AF=0.6667)
        assert_eq!(
            lines[2],
            "chrX\t6000000\t.\tC\tT\t70.0\tPASS\tDP=52;NS=2;AN=3;AC=2;AF=0.6667;AQ=700\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0:55:22:22:.:.:0,55:PASS\t1/1:60:30:.:0,30:1:700,90,0:PASS"
        );
        // 4. chrY:5000000 (non-PAR -> Male haploid `1`, Female ploidy=0 missing `.`, NS=1, AN=1, AC=1, AF=1, DP=20)
        assert_eq!(
            lines[3],
            "chrY\t5000000\t.\tA\tG\t60.0\tPASS\tDP=20;NS=1;AN=1;AC=1;AF=1;AQ=600\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:50:20:.:0,20:1:600,0:PASS\t.:.:.:.:.:.:.:."
        );
        // 5. chrM:1000 (mitochondrial -> both haploid, NS=2, AN=2, AC=1, AF=0.5)
        assert_eq!(
            lines[4],
            "chrM\t1000\t.\tT\tC\t50.0\tPASS\tDP=140;NS=2;AN=2;AC=1;AF=0.5;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:45:80:.:0,80:1:500,0:PASS\t0:40:60:60:.:.:0,400:PASS"
        );

        // Now verify BCF2 (.bcf) binary output for the exact same mixed-ploidy cohort!
        let bcf_config = MergeConfig {
            input_gvcfs: vec![male_path, female_path],
            output_vcf: bcf_out_path.clone(),
            index_format: OutputIndexFormat::Csi,
            target_regions: None,
            ploidy_config,
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
        };
        let bcf_stats = run_merge_pipeline(&bcf_config)?;
        assert_eq!(bcf_stats.total_variant_sites, 5);

        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        let bcf_records: Vec<_> = bcf_reader
            .records()
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(bcf_records.len(), 5);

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
        let bcf_as_vcf = String::from_utf8(vcf_reencoded)?;
        let bcf_lines: Vec<&str> = bcf_as_vcf.lines().collect();
        assert_eq!(bcf_lines.len(), 5);
        assert!(bcf_lines[1].ends_with("\t1:60:25:.:0,25:1:800,0:PASS\t0/1:42:30:.:15,15:0.5:450,0,420:PASS"));
        assert!(bcf_lines[2].ends_with("\t0:55:22:22:.:.:0,55:PASS\t1/1:60:30:.:0,30:1:700,90,0:PASS"));
        assert!(bcf_lines[3].starts_with("chrY\t5000000\t.\tA\tG\t60\tPASS\tDP=20;NS=1;AN=1;AC=1;AF=1;AQ=600\t"));
        assert!(bcf_lines[4].ends_with("\t1:45:80:.:0,80:1:500,0:PASS\t0:40:60:60:.:.:0,400:PASS"));

        Ok(())
    }

    #[test]
    fn test_sex_map_and_haploid_contigs_reject_diploid_upstream_gvcfs() -> Result<()> {
        use crate::ploidy::SampleSex;

        let dir = tempdir()?;
        let male_dip_x_path = dir.path().join("MALE_DIP_X.g.vcf.gz");
        let chrm_dip_path = dir.path().join("CHRM_DIP.g.vcf.gz");
        let out_path = dir.path().join("should_fail.vcf.gz");

        let male_dip_x_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=10000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_XY
chrX\t5000000\t.\tG\tA,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:25:12,13,0:0.52,0:500,0,480,550,520,990
";
        let chrm_dip_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chrM\t1000\t.\tT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:80:40,40,0:0.5,0:500,0,500,600,600,900
";
        write_indexed_gvcf_from_str(&male_dip_x_path, male_dip_x_vcf)?;
        write_indexed_gvcf_from_str(&chrm_dip_path, chrm_dip_vcf)?;

        // 1. `--sex-map` on a male sample with diploid non-PAR chrX call must error
        let mut sex_ploidy = PloidyConfig::new();
        sex_ploidy.set_sample_sex("MALE_XY", SampleSex::Male);
        let sex_cfg = MergeConfig {
            input_gvcfs: vec![male_dip_x_path.clone()],
            output_vcf: out_path.clone(),
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: sex_ploidy,
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
        };
        let sex_err = run_merge_pipeline(&sex_cfg)
            .expect_err("expected diploid male chrX call to fail when --sex-map is set");
        assert!(sex_err.to_string().contains("MALE_XY"));
        assert!(sex_err.to_string().contains("chrX"));

        // 2. `--haploid-contigs chrM` on a sample with diploid chrM call must error
        let mut hap_ploidy = PloidyConfig::new();
        hap_ploidy.add_haploid_contigs_str("chrM");
        let hap_cfg = MergeConfig {
            input_gvcfs: vec![chrm_dip_path.clone()],
            output_vcf: out_path.clone(),
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: hap_ploidy,
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
        };
        let hap_err = run_merge_pipeline(&hap_cfg)
            .expect_err("expected diploid chrM call to fail when --haploid-contigs chrM is set");
        assert!(hap_err.to_string().contains("chrM"));

        // 3. Without `--sex-map` or `--haploid-contigs`, both merge cleanly preserving diploid 0/1
        let default_cfg = MergeConfig {
            input_gvcfs: vec![male_dip_x_path, chrm_dip_path],
            output_vcf: out_path,
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
        };
        let stats = run_merge_pipeline(&default_cfg)?;
        assert_eq!(stats.total_variant_sites, 2);

        Ok(())
    }

    #[test]
    fn test_cohort_info_and_filter_columns_in_vcf_and_bcf() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let vcf_out_path = dir.path().join("filtered_cohort.vcf.gz");
        let bcf_out_path = dir.path().join("filtered_cohort.bcf");

        // Five sites on chr1:
        // - pos=1000: PASS phased site (0|1 with PS=950 in S1 and uncalled candidate T, RefBlock with DP=29, MIN_DP=25 in S2) -> FILTER=PASS, DP=59, UNCALLED=T
        // - pos=2000: LowQual variant call (QUAL=12, DP=10, NS=2, AN=4, AC=1, AF=0.25) -> FILTER=LowQual;LowDP, S1 FT=LowQual
        // - pos=3000: PASS variant record with GT=0/0 (AC=0 across cohort) -> FILTER=RefCall
        // - pos=3400: PacBio homopolymer stutter indel (REF=C, ALT=CA,CAA,<*> with GT=0/1 in S1) -> FILTER=Homopolymer, ALT=CA, UNCALLED=CAA
        // - pos=4000: PASS variant in S1 (QUAL=50, DP=30), S2 missing (NS=1/2 = 0.5 < 0.8) -> FILTER=LowCallRate
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000\t.\tA\tG,T,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:50:30:15,15,0,0:0.5,0,0:600,0,580,610,605,900,650,620,910,990:950
chr1\t2000\t.\tC\tT,<*>\t12.0\tLowQual\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:12:5:3,2,0:0.4,0:120,0,100,140,130,300
chr1\t3000\t.\tG\tA,<*>\t25.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:25:20:20,0,0:0,0:0,25,250,30,260,300
chr1\t3400\t.\tC\tCA,CAA,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:24:11,10,3,0:0.4167,0.125,0:380,0,350,390,370,700,420,400,720,990
chr1\t4000\t.\tT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,550,520,990
";

        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=1500\tGT:DP:GQ:MIN_DP:PL\t0/0:29:45:25:0,45,450
chr1\t1501\t.\tN\t<*>\t0\t.\tEND=2500\tGT:GQ:MIN_DP:PL\t0/0:15:5:0,15,150
chr1\t2501\t.\tN\t<*>\t0\t.\tEND=3500\tGT:GQ:MIN_DP:PL\t0/0:40:22:0,40,400
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;

        let filter_config = FilterConfig {
            min_qual: 20.0,
            min_dp: 15,
            min_call_rate: 0.8,
            max_homopolymer_alleles: 2,
            min_aq: 0,
        };

        for out_path in [&vcf_out_path, &bcf_out_path] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config,
                macro_region_size: 10_000,
                window_size: 10_000,
                max_memtable_mb: 32,
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.total_variant_sites, 5);
        }

        // 1. Strictly parse the `.vcf.gz` output with `noodles::vcf::io::Reader` to verify zero header/record parse errors
        let mut vcf_reader =
            noodles::vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&vcf_out_path)?));
        let vcf_header = vcf_reader.read_header()?;
        let mut parsed_vcf_records = Vec::new();
        for res in vcf_reader.record_bufs(&vcf_header) {
            let rec = res?;
            parsed_vcf_records.push(rec);
        }
        assert_eq!(parsed_vcf_records.len(), 5);

        // 2. Strictly parse the `.bcf` output with `noodles::bcf::io::Reader` and verify identical filters & INFO
        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        let mut parsed_bcf_records = Vec::new();
        for res in bcf_reader.records() {
            let rec = res?;
            let rec_buf =
                noodles::vcf::variant::RecordBuf::try_from_variant_record(&bcf_header, &rec)?;
            parsed_bcf_records.push(rec_buf);
        }
        assert_eq!(parsed_bcf_records.len(), parsed_vcf_records.len());
        for (bcf_rec, vcf_rec) in parsed_bcf_records.iter().zip(parsed_vcf_records.iter()) {
            assert_eq!(bcf_rec.reference_sequence_name(), vcf_rec.reference_sequence_name());
            assert_eq!(bcf_rec.variant_start(), vcf_rec.variant_start());
            assert_eq!(bcf_rec.filters(), vcf_rec.filters());
            // Note: BCF v2.2 encodes a 1-element integer array with count=1 (`0x11`/`0x12`/`0x13`),
            // which `noodles-bcf` decodes as `Value::Integer(v)` for non-reserved `Number=A` tags
            // such as `AQ`, whereas `noodles-vcf` decodes it as `Value::Array(Integer([Some(v)]))`.
            assert_eq!(bcf_rec.info().keys().count(), vcf_rec.info().keys().count());
            for k in vcf_rec.info().keys() {
                let vcf_val = vcf_rec.info().get(k).unwrap_or_else(|| {
                    panic!("missing INFO key {k} in VCF record");
                });
                let bcf_val = bcf_rec.info().get(k).unwrap_or_else(|| {
                    panic!("missing INFO key {k} in BCF record");
                });
                if k == "AQ" {
                    use noodles::vcf::variant::record_buf::info::field::{Value, value::Array};
                    match (bcf_val, vcf_val) {
                        (Some(Value::Integer(a)), Some(Value::Array(Array::Integer(b))))
                            if b.as_slice() == [Some(*a)] => {}
                        _ => assert_eq!(bcf_val, vcf_val),
                    }
                } else {
                    assert_eq!(bcf_val, vcf_val);
                }
            }
        }

        // 3. Check raw VCF lines for exact FILTER, INFO, and FORMAT (FT, MIN_DP, PS) strings
        let mut raw_reader = bgzf::io::Reader::new(File::open(&vcf_out_path)?);
        let mut raw_text = String::new();
        raw_reader.read_to_string(&mut raw_text)?;
        let lines: Vec<&str> = raw_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 5);
        assert_eq!(
            lines[0],
            "chr1\t1000\t.\tA\tG\t60.0\tPASS\tDP=59;NS=2;AN=4;AC=1;AF=0.25;AQ=600;UNCALLED=T\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:50:30:.:15,15:0.5:600,0,580:PASS:950\t0/0:45:29:25:.:.:0,45,450:PASS:."
        );
        assert_eq!(
            lines[1],
            "chr1\t2000\t.\tC\tT\t12.0\tLowQual;LowDP\tDP=10;NS=2;AN=4;AC=1;AF=0.25;AQ=120\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:12:5:.:3,2:0.4:120,0,100:LowQual\t0/0:15:5:5:.:.:0,15,150:PASS"
        );
        assert_eq!(
            lines[2],
            "chr1\t3000\t.\tG\tA\t25.0\tRefCall\tDP=42;NS=2;AN=4;AC=0;AF=0;AQ=0\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/0:25:20:.:20,0:0:0,25,250:PASS\t0/0:40:22:22:.:.:0,40,400:PASS"
        );
        assert_eq!(
            lines[3],
            "chr1\t3400\t.\tC\tCA\t45.0\tHomopolymer\tDP=46;NS=2;AN=4;AC=1;AF=0.25;AQ=380;UNCALLED=CAA\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:40:24:.:11,10:0.4167:380,0,350:PASS\t0/0:40:22:22:.:.:0,40,400:PASS"
        );
        assert_eq!(
            lines[4],
            "chr1\t4000\t.\tT\tC\t50.0\tLowCallRate\tDP=30;NS=1;AN=2;AC=1;AF=0.5;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:30:.:15,15:0.5:500,0,480:PASS\t./.:.:.:.:.:.:0,0,0:."
        );

        // 4. Re-serialize decoded BCF2 records to VCF text via `noodles::vcf::io::Writer` and verify `FT`, `MIN_DP`, and `PS`
        use noodles::vcf::variant::io::Write as _;
        let mut bcf_reencoded = Vec::new();
        {
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut bcf_reencoded);
            for rec_buf in &parsed_bcf_records {
                vcf_writer.write_variant_record(&bcf_header, rec_buf)?;
            }
        }
        let bcf_as_vcf = String::from_utf8(bcf_reencoded)?;
        let bcf_lines: Vec<&str> = bcf_as_vcf.lines().collect();
        assert_eq!(bcf_lines.len(), 5);
        assert!(
            bcf_lines[0].ends_with(
                "\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:50:30:.:15,15:0.5:600,0,580:PASS:950\t0/0:45:29:25:.:.:0,45,450:PASS:."
            )
        );
        assert!(
            bcf_lines[1].ends_with(
                "\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:12:5:.:3,2:0.4:120,0,100:LowQual\t0/0:15:5:5:.:.:0,15,150:PASS"
            )
        );
        assert!(
            bcf_lines[3].starts_with(
                "chr1\t3400\t.\tC\tCA\t45\tHomopolymer\tDP=46;NS=2;AN=4;AC=1;AF=0.25;AQ=380;UNCALLED=CAA\t"
            )
        );
        assert!(
            bcf_lines[4].ends_with(
                "\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:30:.:15,15:0.5:500,0,480:PASS\t./.:.:.:.:.:.:0,0,0:."
            )
        );

        Ok(())
    }

    #[test]
    fn test_spanning_deletions_across_window_boundaries_in_vcf_and_bcf() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let vcf_out_path = dir.path().join("spanning_cohort.vcf.gz");
        let bcf_out_path = dir.path().join("spanning_cohort.bcf");

        // Test both same-window and cross-window overlapping alleles (with window_size = 1000):
        // 1. Same-window overlap (Window 0: 1..=1000):
        //    - S1 has a 3bp deletion at chr1:500 (REF=ACGT, ALT=A, spans 500..=503, GT=0|1, PS=500)
        //    - S2 has RefBlock 1..=501, SNP at chr1:502 (REF=G, ALT=T, GT=0/1), RefBlock 503..=998
        // 2. Cross-window overlap (crossing boundary 1000 -> 1001):
        //    - S1 has a 4bp deletion at chr1:999 (REF=ACGTA, ALT=A, spans 999..=1003, GT=1/1)
        //    - S2 has RefBlock 503..=1001, SNP at chr1:1002 in Window 1 (REF=T, ALT=C, GT=0/1), RefBlock 1003..=2000
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t500\t.\tACGT\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:48:30:15,15,0:0.5,0:400,0,380,420,430,900:500
chr1\t504\t.\tN\t<*>\t0\t.\tEND=998\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t999\t.\tACGTA\tA,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:28:0,28,0:1,0:800,80,0,820,90,990
chr1\t1004\t.\tN\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
";

        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=501\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t502\t.\tG\tT,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:26:13,13,0:0.5,0:350,0,320,400,380,900
chr1\t503\t.\tN\t<*>\t0\t.\tEND=1001\tGT:DP:GQ:MIN_DP:PL\t0/0:32:48:29:0,48,480
chr1\t1002\t.\tT\tC,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:46:24:12,12,0:0.5,0:360,0,340,410,390,900
chr1\t1003\t.\tN\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;

        for out_path in [&vcf_out_path, &bcf_out_path] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 10_000,
                window_size: 1_000,
                max_memtable_mb: 32,
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.total_variant_sites, 4);
        }

        let mut raw_reader = bgzf::io::Reader::new(File::open(&vcf_out_path)?);
        let mut raw_text = String::new();
        raw_reader.read_to_string(&mut raw_text)?;
        let lines: Vec<&str> = raw_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 4);

        // 1. chr1:500 (S1=0|1 deletion ACGT->A, S2=0/0 bridged across SNP at 502)
        assert_eq!(
            lines[0],
            "chr1\t500\t.\tACGT\tA\t60.0\tPASS\tDP=56;NS=2;AN=4;AC=1;AF=0.25;AQ=400\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:48:30:.:15,15:0.5:400,0,380:PASS:500\t0/0:45:26:26:.:.:0,48,480:PASS:."
        );
        // 2. chr1:502 (ALT=T,*, S1=0|2 spanning deletion with PS=500, S2=0/1 T)
        assert_eq!(
            lines[1],
            "chr1\t502\t.\tG\tT,*\t50.0\tPASS\tDP=56;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=350,400\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|2:48:30:.:15,0,15:0,0.5:400,420,900,0,430,380:PASS:500\t0/1:45:26:.:13,13,0:0.5,0:350,0,320,400,380,900:PASS:."
        );
        // 3. chr1:999 (crosses boundary 1000->1001: S1=1/1 deletion ACGTA->A, S2=0/0)
        assert_eq!(
            lines[2],
            "chr1\t999\t.\tACGTA\tA\t80.0\tPASS\tDP=60;NS=2;AN=4;AC=2;AF=0.5;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1/1:60:28:.:0,28:1:800,80,0:PASS\t0/0:48:32:29:.:.:0,48,480:PASS"
        );
        // 4. chr1:1002 in Window 1 (ALT=C,*, S1=2/2 spanning deletion from Window 0, S2=0/1 C)
        assert_eq!(
            lines[3],
            "chr1\t1002\t.\tT\tC,*\t55.0\tPASS\tDP=52;NS=2;AN=4;AC=1,2;AF=0.25,0.5;AQ=360,800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t2/2:60:28:.:0,0,28:0,1:800,820,990,80,90,0:PASS\t0/1:46:24:.:12,12,0:0.5,0:360,0,340,410,390,900:PASS"
        );

        // Verify BCF2 output decodes identically via noodles::bcf::io::Reader
        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        let mut bcf_reencoded = Vec::new();
        {
            use noodles::vcf::variant::io::Write as _;
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut bcf_reencoded);
            for res in bcf_reader.records() {
                let rec = res?;
                let rec_buf =
                    noodles::vcf::variant::RecordBuf::try_from_variant_record(&bcf_header, &rec)?;
                vcf_writer.write_variant_record(&bcf_header, &rec_buf)?;
            }
        }
        let bcf_as_vcf = String::from_utf8(bcf_reencoded)?;
        let bcf_lines: Vec<&str> = bcf_as_vcf.lines().collect();
        assert_eq!(bcf_lines.len(), 4);
        assert!(bcf_lines[1].starts_with("chr1\t502\t.\tG\tT,*\t50\tPASS\tDP=56;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=350,400\t"));
        assert!(bcf_lines[3].starts_with("chr1\t1002\t.\tT\tC,*\t55\tPASS\tDP=52;NS=2;AN=4;AC=1,2;AF=0.25,0.5;AQ=360,800\t"));

        Ok(())
    }
}
