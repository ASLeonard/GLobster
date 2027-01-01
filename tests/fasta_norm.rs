mod common;

use std::collections::HashSet;
use std::fs::File;
use std::io::Read;
use std::path::Path;
use std::process::Command;

use anyhow::Result;
use common::{run_globster, write_fasta_and_fai, write_indexed_gvcf_from_str};
use noodles::bcf;
use noodles::bgzf;
use noodles::vcf;
use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::AlternateBases as _;
use noodles::vcf::variant::record::Samples as _;
use noodles::vcf::variant::record::samples::Sample as _;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value as SampleVal;
use noodles::vcf::variant::record::samples::series::value::Array as SampleArr;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use tempfile::tempdir;

fn read_bgzf_to_string(path: &Path) -> Result<String> {
    let f = File::open(path)?;
    let mut r = bgzf::io::Reader::new(f);
    let mut s = String::new();
    r.read_to_string(&mut s)?;
    Ok(s)
}

fn data_lines(vcf_text: &str) -> Vec<&str> {
    vcf_text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect()
}

fn build_ref(len: usize, overlays: &[(usize, &[u8])]) -> Vec<u8> {
    let motif = b"CGCGCTCG";
    let mut seq: Vec<u8> = (0..len).map(|i| motif[i % motif.len()]).collect();
    for &(pos_1based, bases) in overlays {
        let s = pos_1based - 1;
        seq[s..s + bases.len()].copy_from_slice(bases);
    }
    seq
}

fn find_bcftools() -> Option<&'static str> {
    ["bcftools", "/opt/homebrew/bin/bcftools"]
        .into_iter()
        .find(|&bin| {
            Command::new(bin)
                .arg("--version")
                .output()
                .is_ok_and(|o| o.status.success())
        })
}

type DecodedBcfRecord = (
    usize,
    String,
    Vec<String>,
    Vec<Option<String>>,
    Vec<Option<Vec<Option<i32>>>>,
);

fn read_bcf_records(path: &Path) -> Result<Vec<DecodedBcfRecord>> {
    let mut reader = bcf::io::Reader::new(File::open(path)?);
    let header: vcf::Header = reader.read_header()?;
    let mut out = Vec::new();
    for res in reader.records() {
        let rec = RecordBuf::try_from_variant_record(&header, &res?)?;
        let pos = usize::from(rec.variant_start().unwrap());
        let ref_b = rec.reference_bases().to_string();
        let alts = rec
            .alternate_bases()
            .iter()
            .map(|a| a.unwrap().unwrap().to_string())
            .collect();
        let (mut gts, mut pls) = (Vec::new(), Vec::new());
        for sample in rec.samples().iter() {
            let gt = match sample.get(&header, key::GENOTYPE) {
                Some(Ok(Some(SampleVal::Genotype(g)))) => {
                    let mut s = String::new();
                    for (i, allele_res) in g.iter().enumerate() {
                        let (allele, phasing) = allele_res?;
                        if i > 0 {
                            s.push(if matches!(phasing, Phasing::Phased) { '|' } else { '/' });
                        }
                        match allele {
                            Some(idx) => s.push_str(&idx.to_string()),
                            None => s.push('.'),
                        }
                    }
                    Some(s)
                }
                _ => None,
            };
            let pl = match sample.get(&header, key::GENOTYPE_LIKELIHOODS) {
                Some(Ok(Some(SampleVal::Array(SampleArr::Integer(arr))))) => {
                    Some(arr.iter().collect::<std::io::Result<Vec<_>>>()?)
                }
                _ => None,
            };
            gts.push(gt);
            pls.push(pl);
        }
        out.push((pos, ref_b, alts, gts, pls));
    }
    Ok(out)
}

fn ref_line(start: usize, base: &str, end: usize) -> String {
    format!("chr1\t{start}\t.\t{base}\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n")
}

fn het_line(pos: usize, ref_s: &str, alt_s: &str) -> String {
    format!("chr1\t{pos}\t.\t{ref_s}\t{alt_s},<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n")
}

fn make_gvcf(sample: &str, contig_len: usize, lines: &[String]) -> String {
    format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length={contig_len}>\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position\">\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=RefCall,Description=\"RefCall\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n{}",
        lines.concat()
    )
}

fn write_sample(dir: &Path, name: &str, contig_len: usize, lines: &[String]) -> Result<std::path::PathBuf> {
    let path = dir.join(format!("{name}.g.vcf.gz"));
    write_indexed_gvcf_from_str(&path, &make_gvcf(name, contig_len, lines))?;
    Ok(path)
}

#[test]
fn test_cli_issue35_four_cases_and_bcftools_norm_parity() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 400;
    let seq = build_ref(
        ref_len,
        &[
            (20, b"ATTTTTTTTT"),   // Case 1: 8 bp poly-T at 20 / 21
            (100, b"TAAAAAAAAAAA"), // Case 2: 10 bp poly-A at 100 / 101
            (200, b"ATTTTTCT"),     // Case 3: 4 bp poly-T multiallelic at 200 / 201
            (300, b"ATTGTTTTTCT"),  // Case 4: 9 bp repeat at 300 / 301
        ],
    );
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let s1 = write_sample(
        dir.path(),
        "S1",
        ref_len,
        &[
            ref_line(1, "C", 19),
            het_line(20, "ATTTTTTTT", "A"),
            ref_line(29, "T", 99),
            het_line(100, "TAAAAAAAAAA", "T"),
            ref_line(111, "A", 199),
            "chr1\t200\t.\tATTTTT\tATT,ATTTT,AT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/3:30:30:15,0,0,15,0:0,0,0.5,0:40,90,90,90,90,90,0,90,90,50,200,210,210,210,900\n".into(),
            ref_line(206, "C", 299),
            het_line(300, "ATTGTTTTTC", "A"),
            ref_line(310, "T", 400),
        ],
    )?;
    let s2 = write_sample(
        dir.path(),
        "S2",
        ref_len,
        &[
            ref_line(1, "C", 20),
            het_line(21, "TTTTTTTTT", "T"),
            ref_line(30, "C", 100),
            het_line(101, "AAAAAAAAAAA", "A"),
            ref_line(112, "C", 200),
            "chr1\t201\t.\tTTTTTCT\tTCT,TTTTTCC,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0,0:0.5,0,0:40,0,50,90,95,120,200,210,220,900\n".into(),
            ref_line(208, "C", 300),
            het_line(301, "TTGTTTTTCT", "T"),
            ref_line(311, "C", 400),
        ],
    )?;

    let out_norm = dir.path().join("norm.vcf.gz");
    let run = run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        s1.to_str().unwrap(), s2.to_str().unwrap(),
        "-o", out_norm.to_str().unwrap(),
    ]);
    let stderr_norm = String::from_utf8_lossy(&run.stderr);
    assert!(!stderr_norm.contains("--fasta <FILE> was not provided"), "unexpected missing-fasta note: {stderr_norm}");

    let vcf_text = read_bgzf_to_string(&out_norm)?;
    assert!(vcf_text.contains("##GLobster_fasta_norm=true"));
    let lines = data_lines(&vcf_text);
    assert_eq!(lines.len(), 4, "expected 4 collapsed sites, got:\n{vcf_text}");
    assert_eq!(
        lines.iter().map(|l| l.split('\t').nth(1).unwrap()).collect::<Vec<_>>(),
        vec!["20", "100", "200", "300"]
    );
    for line in &lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols[9].split(':').next().unwrap(), "0/1", "unexpected S1 GT on {line}");
        assert_eq!(cols[10].split(':').next().unwrap(), "0/1", "unexpected S2 GT on {line}");
    }

    if let Some(bcftools) = find_bcftools() {
        let bcf_out = Command::new(bcftools)
            .args(["norm", "-m", "-any", "-f", fa_path.to_str().unwrap(), out_norm.to_str().unwrap()])
            .output()?;
        assert!(bcf_out.status.success(), "bcftools norm failed: {}", String::from_utf8_lossy(&bcf_out.stderr));
        let normed = String::from_utf8(bcf_out.stdout)?;
        let mut seen = HashSet::new();
        for l in data_lines(&normed) {
            let cols: Vec<&str> = l.split('\t').collect();
            let key = (cols[0], cols[1], cols[3], cols[4]);
            assert!(seen.insert(key), "duplicate normalized allele {key:?} in:\n{normed}");
        }
        assert_eq!(seen.len(), 4);
    }
    Ok(())
}

#[test]
fn test_cli_cross_window_and_cross_batch_boundary_parity() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 256;
    // Poly-T straddles the 64 | 65 window AND macro-region boundary (58..=74).
    let seq = build_ref(ref_len, &[(58, b"ATTTTTTTTTTTTTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let ref50 = String::from_utf8(seq[49..145].to_vec())?;
    let alt50 = String::from_utf8(vec![seq[49]])?;
    let ref140 = (seq[139] as char).to_string();
    let alt140 = if seq[139] == b'A' { "C" } else { "A" };
    let s1 = write_sample(
        dir.path(),
        "S1",
        ref_len,
        &[ref_line(1, "C", 57), het_line(58, "ATTTTTTTT", "A"), ref_line(67, "T", 139), het_line(140, &ref140, alt140), ref_line(141, "C", 256)],
    )?;
    // S2 starts in window 1 (pos 65) and shifts left across 64|65 into window 0 (pos 58).
    let s2 = write_sample(
        dir.path(),
        "S2",
        ref_len,
        &[ref_line(1, "C", 64), het_line(65, "TTTTTTTTT", "T"), ref_line(74, "C", 256)],
    )?;
    // S3 carries a multi-window deletion 50..=145 spanning windows 0, 1, and 2 across 3 batches.
    let s3 = write_sample(
        dir.path(),
        "S3",
        ref_len,
        &[ref_line(1, "C", 49), het_line(50, &ref50, &alt50), ref_line(146, "C", 256)],
    )?;

    let out_split = dir.path().join("split.vcf.gz");
    let out_whole = dir.path().join("whole.vcf.gz");
    for (out, sz) in [(&out_split, "64"), (&out_whole, "1024")] {
        run_globster(&[
            "--fasta", fa_path.to_str().unwrap(),
            "--window-size", sz,
            "--macro-region-size", sz,
            s1.to_str().unwrap(), s2.to_str().unwrap(), s3.to_str().unwrap(),
            "-o", out.to_str().unwrap(),
        ]);
    }

    let split_txt = read_bgzf_to_string(&out_split)?;
    let whole_txt = read_bgzf_to_string(&out_whole)?;
    let split_lines = data_lines(&split_txt);
    assert_eq!(split_lines, data_lines(&whole_txt));
    assert_eq!(split_lines.len(), 3, "expected sites at 50, 58, 140:\n{split_txt}");
    let tr_cols: Vec<&str> = split_lines[1].split('\t').collect();
    assert_eq!(tr_cols[1], "58");
    assert_eq!(tr_cols[9].split(':').next().unwrap(), "0/1");
    assert_eq!(tr_cols[10].split(':').next().unwrap(), "0/1");
    let snp_cols: Vec<&str> = split_lines[2].split('\t').collect();
    assert_eq!(snp_cols[1], "140");
    assert!(snp_cols[4].split(',').any(|a| a == "*"), "expected spanning '*' allele at pos 140: {}", split_lines[2]);
    assert_eq!(snp_cols[11].split(':').next().unwrap(), "0/2", "expected S3 spanning del 0/2 at pos 140: {}", split_lines[2]);
    Ok(())
}

#[test]
fn test_cli_glst_purity_and_roundtrip_with_fasta() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 200;
    let seq = build_ref(ref_len, &[(20, b"ATTTTTTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let s1 = write_sample(dir.path(), "S1", ref_len, &[ref_line(1, "C", 19), het_line(20, "ATTTTTTTT", "A"), ref_line(29, "T", 200)])?;
    let s2 = write_sample(dir.path(), "S2", ref_len, &[ref_line(1, "C", 20), het_line(21, "TTTTTTTTT", "T"), ref_line(30, "C", 200)])?;

    let store_path = dir.path().join("cohort.glst");
    let direct_norm = dir.path().join("direct_norm.vcf.gz");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--write-store", store_path.to_str().unwrap(),
        s1.to_str().unwrap(), s2.to_str().unwrap(),
        "-o", direct_norm.to_str().unwrap(),
    ]);

    // 1. Export S2 from .glst -> verbatim raw unshifted pos 21 record preserved!
    let export_dir = dir.path().join("exported");
    run_globster(&["--store", store_path.to_str().unwrap(), "--write-gvcfs", export_dir.to_str().unwrap(), "--fasta", fa_path.to_str().unwrap()]);
    let s2_exp = read_bgzf_to_string(&export_dir.join("S2.g.vcf.gz"))?;
    let s2_var = data_lines(&s2_exp)
        .into_iter()
        .find(|l| l.split('\t').nth(4).is_some_and(|alt| alt != "<*>"))
        .expect("expected variant in exported S2");
    assert!(s2_var.starts_with("chr1\t21\t.\tTTTTTTTTT\tT,<*>"), "expected raw unshifted S2 record in .glst export, got: {s2_var}");

    // 2. Re-merge from .glst WITHOUT --fasta -> 2 raw sites + stderr Note recommendation.
    let raw_from_store = dir.path().join("raw_from_store.vcf.gz");
    let raw_run = run_globster(&["--store", store_path.to_str().unwrap(), "-o", raw_from_store.to_str().unwrap()]);
    let raw_stderr = String::from_utf8_lossy(&raw_run.stderr);
    assert!(raw_stderr.contains("[globster] Note: --fasta <FILE> was not provided"), "missing --fasta Note in stderr: {raw_stderr}");
    assert!(!raw_stderr.contains("[globster] Warning:"), "must not emit [globster] Warning: for missing --fasta: {raw_stderr}");
    assert_eq!(data_lines(&read_bgzf_to_string(&raw_from_store)?).len(), 2);

    // 3. Re-merge from .glst WITH --fasta -> matches direct_norm.vcf.gz across all rows.
    let store_norm = dir.path().join("store_norm.vcf.gz");
    run_globster(&["--store", store_path.to_str().unwrap(), "--fasta", fa_path.to_str().unwrap(), "-o", store_norm.to_str().unwrap()]);
    assert_eq!(data_lines(&read_bgzf_to_string(&store_norm)?), data_lines(&read_bgzf_to_string(&direct_norm)?));
    Ok(())
}

fn run_globster_expect_fail(args: &[&str]) -> std::process::Output {
    let out = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args(args)
        .output()
        .expect("failed to execute globster binary");
    assert!(
        !out.status.success(),
        "expected globster {:?} to fail, but it succeeded\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    out
}

#[test]
fn test_cli_broken_combinations_and_store_wave_parity() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 256;
    let mut long_poly_t = vec![b'A'];
    long_poly_t.extend(std::iter::repeat_n(b'T', 90)); // 50=A, 51..=140=T
    let seq = build_ref(ref_len, &[(20, b"ATTTTTTTTT"), (50, &long_poly_t), (180, b"ATTTTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let s1 = write_sample(
        dir.path(),
        "S1",
        ref_len,
        &[ref_line(1, "C", 19), het_line(20, "ATTTTTTTT", "A"), ref_line(29, "T", 179), het_line(180, "A", "AT"), ref_line(181, "T", ref_len)],
    )?;
    let s2 = write_sample(
        dir.path(),
        "S2",
        ref_len,
        &[ref_line(1, "C", 20), het_line(21, "TTTTTTTTT", "T"), ref_line(30, "C", 186), het_line(187, "T", "TT"), ref_line(188, "C", ref_len)],
    )?;
    let s3 = write_sample(
        dir.path(),
        "S3",
        ref_len,
        &[ref_line(1, "C", 20), het_line(21, "TTTTTTTTT", "T"), ref_line(30, "C", 186), het_line(187, "T", "TTT"), ref_line(188, "C", ref_len)],
    )?;

    let store_path = dir.path().join("wave.glst");
    let wave0_bcf = dir.path().join("wave0.bcf");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--write-store", store_path.to_str().unwrap(),
        s1.to_str().unwrap(), s2.to_str().unwrap(),
        "-o", wave0_bcf.to_str().unwrap(),
    ]);

    // 1. Explicit --pVCF + --fasta must fail fast and recommend --store.
    let bad1 = run_globster_expect_fail(&[
        "--pVCF", wave0_bcf.to_str().unwrap(),
        "--store", store_path.to_str().unwrap(),
        "--fasta", fa_path.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o", dir.path().join("bad1.bcf").to_str().unwrap(),
    ]);
    let bad1_err = String::from_utf8_lossy(&bad1.stderr);
    assert!(bad1_err.contains("--pvcf / --pVCF cannot be combined with --fasta"), "unexpected stderr: {bad1_err}");
    assert!(bad1_err.contains("--store"), "expected --store recommendation: {bad1_err}");

    // 2. Updating a ##GLobster_fasta_norm=true base pVCF without --fasta must also fail fast.
    let bad2 = run_globster_expect_fail(&[
        "--pVCF", wave0_bcf.to_str().unwrap(),
        "--store", store_path.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o", dir.path().join("bad2.bcf").to_str().unwrap(),
    ]);
    let bad2_err = String::from_utf8_lossy(&bad2.stderr);
    assert!(bad2_err.contains("##GLobster_fasta_norm=true"), "unexpected stderr: {bad2_err}");
    assert!(bad2_err.contains("--store"), "expected --store recommendation: {bad2_err}");

    // 3. Recommended store-backed N+M wave matches from-scratch 3-sample --fasta merge.
    let wave1_bcf = dir.path().join("wave1.bcf");
    run_globster(&[
        "--store", store_path.to_str().unwrap(),
        "--write-store", store_path.to_str().unwrap(),
        "--fasta", fa_path.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o", wave1_bcf.to_str().unwrap(),
    ]);
    let scratch_bcf = dir.path().join("scratch.bcf");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        s1.to_str().unwrap(), s2.to_str().unwrap(), s3.to_str().unwrap(),
        "-o", scratch_bcf.to_str().unwrap(),
    ]);
    let w1_recs = read_bcf_records(&wave1_bcf)?;
    assert_eq!(w1_recs, read_bcf_records(&scratch_bcf)?);
    assert_eq!(w1_recs.len(), 2);

    // 4. Partial-contig -r with --fasta emits a Note; whole-contig -r does not.
    let partial_run = run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "-r", "chr1:1-120",
        s1.to_str().unwrap(),
        "-o", dir.path().join("partial.vcf.gz").to_str().unwrap(),
    ]);
    assert!(String::from_utf8_lossy(&partial_run.stderr).contains("[globster] Note: --fasta is active with partial-contig --regions"));

    let whole_run = run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "-r", "chr1",
        s1.to_str().unwrap(),
        "-o", dir.path().join("whole.vcf.gz").to_str().unwrap(),
    ]);
    assert!(!String::from_utf8_lossy(&whole_run.stderr).contains("partial-contig --regions"));

    // 5. Cross-batch 1-window lookbehind clamp emits an explicit Warning.
    let s_clamp = write_sample(
        dir.path(),
        "S_clamp",
        ref_len,
        &[ref_line(1, "C", 131), het_line(132, "TTTTT", "T"), ref_line(137, "T", ref_len)],
    )?;
    let clamp_run = run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "64",
        s_clamp.to_str().unwrap(),
        "-o", dir.path().join("clamped.vcf.gz").to_str().unwrap(),
    ]);
    let clamp_err = String::from_utf8_lossy(&clamp_run.stderr);
    assert!(clamp_err.contains("[globster] Note: --fasta is active with a small --window-size (64 bp)"), "missing small window note: {clamp_err}");
    assert!(
        clamp_err.contains("[globster] Warning: 1 variant record(s) reached the 1-window cross-batch lookbehind limit"),
        "missing seam clamp warning: {clamp_err}"
    );
    Ok(())
}

#[test]
fn test_fasta_norm_partial_region_right_boundary_and_divergent_ad() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 256;
    let mut poly_t = vec![b'A'];
    poly_t.extend(std::iter::repeat_n(b'T', 20)); // 58=A, 59..=78=T
    let seq = build_ref(ref_len, &[(58, &poly_t), (120, b"ATTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let ref95 = (seq[94] as char).to_string();
    let alt95 = if seq[94] == b'A' { "C" } else { "A" };
    // S1 has 4-bp deletion 58..=62 (strictly inside 1..=64) and SNP at 95 (strictly inside 65..=128).
    let s1 = write_sample(
        dir.path(),
        "S1",
        ref_len,
        &[
            ref_line(1, "C", 57),
            het_line(58, "ATTTT", "A"),
            ref_line(63, "T", 94),
            het_line(95, &ref95, alt95),
            ref_line(96, "C", ref_len),
        ],
    )?;
    // S2 has the identical 4-bp deletion right-anchored at pos 70 (inside 65..=128), shifting left to 58.
    let s2 = write_sample(
        dir.path(),
        "S2",
        ref_len,
        &[
            ref_line(1, "C", 69),
            het_line(70, "TTTTT", "T"),
            ref_line(75, "T", ref_len),
        ],
    )?;

    // 1. Cross-window (macro=256) and cross-batch (macro=64 via HeldWindowSlot) partial-contig -r chr1:1-64.
    let out_xwin = dir.path().join("part_xwin.vcf.gz");
    let out_xbatch = dir.path().join("part_xbatch.vcf.gz");
    for (out, macro_sz) in [(&out_xwin, "256"), (&out_xbatch, "64")] {
        run_globster(&[
            "--fasta", fa_path.to_str().unwrap(),
            "--window-size", "64",
            "--macro-region-size", macro_sz,
            "-r", "chr1:1-64",
            s1.to_str().unwrap(), s2.to_str().unwrap(),
            "-o", out.to_str().unwrap(),
        ]);
    }
    let xwin_txt = read_bgzf_to_string(&out_xwin)?;
    let xbatch_txt = read_bgzf_to_string(&out_xbatch)?;
    let xwin_lines = data_lines(&xwin_txt);
    assert_eq!(xwin_lines, data_lines(&xbatch_txt));
    assert_eq!(xwin_lines.len(), 1, "expected only site at 58, got:\n{xwin_txt}");
    let cols: Vec<&str> = xwin_lines[0].split('\t').collect();
    assert_eq!(cols[1], "58");
    assert_eq!(cols[9].split(':').next().unwrap(), "0/1");
    assert_eq!(cols[10].split(':').next().unwrap(), "0/1");

    // 2. Store-backed --fasta with -r chr1:1-64 matches direct merge identically.
    let store_path = dir.path().join("cohort.glst");
    let full_bcf = dir.path().join("full.bcf");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "64",
        "--write-store", store_path.to_str().unwrap(),
        s1.to_str().unwrap(), s2.to_str().unwrap(),
        "-o", full_bcf.to_str().unwrap(),
    ]);
    let out_store = dir.path().join("part_store.vcf.gz");
    run_globster(&[
        "--store", store_path.to_str().unwrap(),
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "64",
        "-r", "chr1:1-64",
        "-o", out_store.to_str().unwrap(),
    ]);
    assert_eq!(data_lines(&read_bgzf_to_string(&out_store)?), xwin_lines);

    // 3. Scatter-gather (-r chr1:1-64 + -r chr1:65-128) matches -r chr1:1-128 site-for-site.
    let out_right = dir.path().join("part_right.vcf.gz");
    let out_both = dir.path().join("part_both.vcf.gz");
    for (out, reg) in [(&out_right, "chr1:65-128"), (&out_both, "chr1:1-128")] {
        run_globster(&[
            "--fasta", fa_path.to_str().unwrap(),
            "--window-size", "64",
            "--macro-region-size", "64",
            "-r", reg,
            s1.to_str().unwrap(), s2.to_str().unwrap(),
            "-o", out.to_str().unwrap(),
        ]);
    }
    let right_txt = read_bgzf_to_string(&out_right)?;
    let both_txt = read_bgzf_to_string(&out_both)?;
    let mut combined = xbatch_txt.lines().filter(|l| !l.is_empty() && !l.starts_with('#')).collect::<Vec<_>>();
    combined.extend(data_lines(&right_txt));
    assert_eq!(combined, data_lines(&both_txt));
    assert_eq!(combined.len(), 2);

    // 3b. Disjoint partial-contig -r under --fasta matches identically between --io-mode stream and indexed.
    let out_disjoint_stream = dir.path().join("disjoint_stream.vcf.gz");
    let out_disjoint_indexed = dir.path().join("disjoint_indexed.vcf.gz");
    for (out, io_mode) in [
        (&out_disjoint_stream, "stream"),
        (&out_disjoint_indexed, "indexed"),
    ] {
        run_globster(&[
            "--fasta", fa_path.to_str().unwrap(),
            "--window-size", "64",
            "--macro-region-size", "256",
            "--io-mode", io_mode,
            "-r", "chr1:1-64,chr1:193-256",
            s1.to_str().unwrap(), s2.to_str().unwrap(),
            "-o", out.to_str().unwrap(),
        ]);
    }
    let disjoint_stream_txt = read_bgzf_to_string(&out_disjoint_stream)?;
    let disjoint_indexed_txt = read_bgzf_to_string(&out_disjoint_indexed)?;
    let disjoint_stream_lines = data_lines(&disjoint_stream_txt);
    assert_eq!(disjoint_stream_lines, data_lines(&disjoint_indexed_txt));
    assert_eq!(disjoint_stream_lines, xwin_lines);

    // 4. End-to-end CLI --info AB on divergent 1|2 split emits AD=15,15 and AB=0.5 at both sites.
    let s3 = write_sample(
        dir.path(),
        "S3",
        ref_len,
        &[
            ref_line(1, "C", 120),
            "chr1\t121\t.\tTTTTT\tT,TTTTC,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1|2:30:30:0,15,15,0:0.5,0.5,0:100,60,80,50,0,70,200,190,180,900\n".into(),
            ref_line(126, "C", ref_len),
        ],
    )?;
    let out_ab = dir.path().join("ab.vcf.gz");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--info", "AB",
        s3.to_str().unwrap(),
        "-o", out_ab.to_str().unwrap(),
    ]);
    let ab_txt = read_bgzf_to_string(&out_ab)?;
    let ab_lines = data_lines(&ab_txt);
    assert_eq!(ab_lines.len(), 2, "expected 2 split sites, got:\n{ab_txt}");
    for (line, expected_pos) in ab_lines.iter().zip(["120", "125"]) {
        let c: Vec<&str> = line.split('\t').collect();
        assert_eq!(c[1], expected_pos);
        assert!(
            c[7].split(';').any(|kv| kv == "AB=0.5"),
            "expected INFO/AB=0.5 in {line}"
        );
        let fmt_keys: Vec<&str> = c[8].split(':').collect();
        let fmt_vals: Vec<&str> = c[9].split(':').collect();
        let ad_idx = fmt_keys.iter().position(|&k| k == "AD").expect("missing AD");
        assert_eq!(fmt_vals[ad_idx], "15,15", "expected folded AD=15,15 in {line}");
        let vaf_idx = fmt_keys.iter().position(|&k| k == "VAF").expect("missing VAF");
        assert_eq!(fmt_vals[vaf_idx], "0.5", "expected VAF=0.5 in {line}");
    }
    Ok(())
}

fn make_multi_contig_gvcf(sample: &str, contigs: &[(&str, usize)], lines: &[String]) -> String {
    let contig_hdr: String = contigs
        .iter()
        .map(|(name, len)| format!("##contig=<ID={name},length={len}>\n"))
        .collect();
    format!(
        "##fileformat=VCFv4.2\n\
         {contig_hdr}\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position\">\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=RefCall,Description=\"RefCall\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n{}",
        lines.concat()
    )
}

#[test]
fn test_fasta_norm_multi_contig_held_slot_flush_and_discontinuity() -> Result<()> {
    let dir = tempdir()?;
    let seq1 = build_ref(128, &[(20, b"ATTTTT")]);
    let seq2 = build_ref(128, &[(80, b"ATTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq1), ("chr2", &seq2)])?;

    let s1_path = dir.path().join("S1.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s1_path,
        &make_multi_contig_gvcf(
            "S1",
            &[("chr1", 128), ("chr2", 128)],
            &[
                "chr1\t1\t.\tC\t<*>\t0\t.\tEND=20\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chr1\t21\t.\tTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n".into(),
                "chr1\t26\t.\tT\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chr2\t1\t.\tC\t<*>\t0\t.\tEND=80\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chr2\t81\t.\tTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n".into(),
                "chr2\t86\t.\tT\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
            ],
        ),
    )?;

    // Single batch covering both chr1 and chr2 so chr2:65-128 is popped with batch_contig_idx == 1.
    let out_direct = dir.path().join("direct.vcf.gz");
    let store_dir = dir.path().join("cohort.glst");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "1024",
        "--write-store", store_dir.to_str().unwrap(),
        s1_path.to_str().unwrap(),
        "-o", out_direct.to_str().unwrap(),
    ]);
    let direct_txt = read_bgzf_to_string(&out_direct)?;
    let direct_lines = data_lines(&direct_txt);
    assert_eq!(direct_lines.len(), 2, "got:\n{direct_txt}");
    let d0: Vec<&str> = direct_lines[0].split('\t').collect();
    let d1: Vec<&str> = direct_lines[1].split('\t').collect();
    assert_eq!((d0[0], d0[1], d0[3], d0[4]), ("chr1", "20", "ATTTT", "A"));
    assert_eq!((d1[0], d1[1], d1[3], d1[4]), ("chr2", "80", "ATTTT", "A"));

    // Store-backed merge takes the same HeldWindowSlot path.
    let out_store = dir.path().join("store.vcf.gz");
    run_globster(&[
        "--store", store_dir.to_str().unwrap(),
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "1024",
        "-o", out_store.to_str().unwrap(),
    ]);
    assert_eq!(data_lines(&read_bgzf_to_string(&out_store)?), direct_lines);

    // Non-contiguous `-r chr1:1-64,chr2:1-64` forces HeldWindowSlot flush across contigs.
    let out_disc = dir.path().join("disc.vcf.gz");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "1024",
        "-r", "chr1:1-64,chr2:1-64",
        s1_path.to_str().unwrap(),
        "-o", out_disc.to_str().unwrap(),
    ]);
    let disc_txt = read_bgzf_to_string(&out_disc)?;
    let disc_lines = data_lines(&disc_txt);
    assert_eq!(disc_lines.len(), 1);
    let dd: Vec<&str> = disc_lines[0].split('\t').collect();
    assert_eq!((dd[0], dd[1], dd[3], dd[4]), ("chr1", "20", "ATTTT", "A"));
    Ok(())
}

#[test]
fn test_fasta_norm_cross_batch_right_prefix_trim_and_multi_batch_jump() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 256;
    let seq = build_ref(ref_len, &[(64, b"AT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    // S1 trims from chr1:64 (Batch 1: 1..=64) to chr1:65 (Batch 2: 65..=128).
    let s1 = write_sample(
        dir.path(),
        "S1",
        ref_len,
        &[
            ref_line(1, "C", 63),
            het_line(64, "AT", "AC"),
            ref_line(66, "C", ref_len),
        ],
    )?;
    // S2 trims across 100 shared prefix bases from chr1:50 (Batch 1) past Batch 2 (65..=128) into
    // chr1:150 (Batch 3: 129..=192).
    let ref_50_150 = std::str::from_utf8(&seq[49..150])?;
    let alt150_base = if seq[149] == b'A' { "G" } else { "A" };
    let alt_50_150 = format!("{}{alt150_base}", std::str::from_utf8(&seq[49..149])?);
    let s2 = write_sample(
        dir.path(),
        "S2",
        ref_len,
        &[
            ref_line(1, "C", 49),
            het_line(50, ref_50_150, &alt_50_150),
            ref_line(151, "C", ref_len),
        ],
    )?;
    let s3 = write_sample(dir.path(), "S3", ref_len, &[ref_line(1, "C", ref_len)])?;

    let out_single = dir.path().join("single.vcf.gz");
    let out_xbatch = dir.path().join("xbatch.vcf.gz");
    let store_dir = dir.path().join("cohort.glst");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "256",
        "--macro-region-size", "256",
        s1.to_str().unwrap(), s2.to_str().unwrap(), s3.to_str().unwrap(),
        "-o", out_single.to_str().unwrap(),
    ]);
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "64",
        "--write-store", store_dir.to_str().unwrap(),
        s1.to_str().unwrap(), s2.to_str().unwrap(), s3.to_str().unwrap(),
        "-o", out_xbatch.to_str().unwrap(),
    ]);
    let out_store = dir.path().join("store.vcf.gz");
    run_globster(&[
        "--store", store_dir.to_str().unwrap(),
        "--fasta", fa_path.to_str().unwrap(),
        "--window-size", "64",
        "--macro-region-size", "64",
        "-o", out_store.to_str().unwrap(),
    ]);

    let single_txt = read_bgzf_to_string(&out_single)?;
    let single_lines = data_lines(&single_txt);
    assert_eq!(single_lines.len(), 2, "got:\n{single_txt}");
    let c65: Vec<&str> = single_lines[0].split('\t').collect();
    assert_eq!((c65[1], c65[3], c65[4]), ("65", "T", "C"));
    assert_eq!(c65[9].split(':').next().unwrap(), "0/1");
    assert_eq!(c65[10].split(':').next().unwrap(), "0/0");
    assert_eq!(c65[11].split(':').next().unwrap(), "0/0");
    let c150: Vec<&str> = single_lines[1].split('\t').collect();
    assert_eq!(c150[1], "150");
    assert_eq!(c150[4], alt150_base);
    assert_eq!(c150[9].split(':').next().unwrap(), "0/0");
    assert_eq!(c150[10].split(':').next().unwrap(), "0/1");
    assert_eq!(c150[11].split(':').next().unwrap(), "0/0");

    assert_eq!(data_lines(&read_bgzf_to_string(&out_xbatch)?), single_lines);
    assert_eq!(data_lines(&read_bgzf_to_string(&out_store)?), single_lines);
    Ok(())
}

#[test]
fn test_fasta_norm_cli_haploid_and_unphased_hom_collisions() -> Result<()> {
    let dir = tempdir()?;
    let seq = build_ref(128, &[(20, b"ATTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq), ("chrM", &seq)])?;

    let s_hap = dir.path().join("S_hap.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s_hap,
        &make_multi_contig_gvcf(
            "S_hap",
            &[("chr1", 128), ("chrM", 128)],
            &[
                "chr1\t1\t.\tC\t<*>\t0\t.\tEND=19\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chr1\t20\t.\tA\tG,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1.0,0:200,50,0,300,250,900\n".into(),
                "chr1\t21\t.\tTTTTT\tT,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1.0,0:200,50,0,300,250,900\n".into(),
                "chr1\t26\t.\tT\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chrM\t1\t.\tC\t<*>\t0\t.\tEND=19\tGT:GQ:MIN_DP:PL\t0:40:30:0,60\n".into(),
                "chrM\t20\t.\tA\tG,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:40:30:0,30,0:1.0,0:200,0,900\n".into(),
                "chrM\t21\t.\tTTTTT\tT,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:40:30:0,30,0:1.0,0:200,0,900\n".into(),
                "chrM\t26\t.\tT\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0:40:30:0,60\n".into(),
            ],
        ),
    )?;
    let s_sex = dir.path().join("S_sex.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s_sex,
        &make_multi_contig_gvcf(
            "S_sex",
            &[("chr1", 128), ("chrM", 128)],
            &[
                "chr1\t1\t.\tC\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chrM\t1\t.\tC\t<*>\t0\t.\tEND=19\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chrM\t20\t.\tA\tG,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1.0,0:200,50,0,300,250,900\n".into(),
                "chrM\t21\t.\tTTTTT\tT,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1.0,0:200,50,0,300,250,900\n".into(),
                "chrM\t26\t.\tT\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
            ],
        ),
    )?;

    let out_vcf = dir.path().join("collisions.vcf.gz");
    run_globster(&[
        "--fasta", fa_path.to_str().unwrap(),
        "--haploid-contigs", "chrM",
        s_hap.to_str().unwrap(), s_sex.to_str().unwrap(),
        "-o", out_vcf.to_str().unwrap(),
    ]);
    let txt = read_bgzf_to_string(&out_vcf)?;
    let lines = data_lines(&txt);
    assert_eq!(lines.len(), 2, "got:\n{txt}");

    let chr1: Vec<&str> = lines[0].split('\t').collect();
    assert_eq!((chr1[0], chr1[1], chr1[3], chr1[4]), ("chr1", "20", "ATTTT", "G"));
    assert_eq!(chr1[9].split(':').next().unwrap(), "1/1");
    assert_eq!(chr1[10].split(':').next().unwrap(), "0/0");

    let chrm: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!((chrm[0], chrm[1], chrm[3], chrm[4]), ("chrM", "20", "ATTTT", "G"));
    assert_eq!(chrm[9].split(':').next().unwrap(), "1");
    assert_eq!(chrm[10].split(':').next().unwrap(), "1");
    Ok(())
}

#[test]
fn test_fasta_norm_pichuan_review_cli_regressions() -> Result<()> {
    let dir = tempdir()?;

    // 1. Partial-contig `--fasta -r chr1:101-120` preserves upstream spanning deletion 95..=105.
    let seq1 = build_ref(256, &[]);
    let fa1 = dir.path().join("ref1.fa");
    write_fasta_and_fai(&fa1, &[("chr1", &seq1)])?;
    let del_ref = std::str::from_utf8(&seq1[94..105])?;
    let del_alt = std::str::from_utf8(&seq1[94..95])?;
    let ref_103 = std::str::from_utf8(&seq1[102..103])?;
    let alt_103 = if seq1[102] == b'A' { "C" } else { "A" };
    let s0_1 = write_sample(
        dir.path(),
        "S0_1",
        256,
        &[
            ref_line(1, "C", 94),
            format!("chr1\t95\t.\t{del_ref}\t{del_alt},<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1.0,0:200,50,0,300,250,900\n"),
            ref_line(106, "C", 256),
        ],
    )?;
    let s1_1 = write_sample(
        dir.path(),
        "S1_1",
        256,
        &[
            ref_line(1, "C", 102),
            het_line(103, ref_103, alt_103),
            ref_line(104, "C", 256),
        ],
    )?;
    let store1 = dir.path().join("store1.glst");
    run_globster(&[
        "--window-size", "100",
        "--macro-region-size", "1000",
        "--write-store", store1.to_str().unwrap(),
        s0_1.to_str().unwrap(), s1_1.to_str().unwrap(),
        "-o", dir.path().join("raw1.bcf").to_str().unwrap(),
    ]);
    for (name, extra_args) in [
        ("r1_stream.vcf.gz", vec!["--io-mode", "stream", s0_1.to_str().unwrap(), s1_1.to_str().unwrap()]),
        ("r1_indexed.vcf.gz", vec!["--io-mode", "indexed", s0_1.to_str().unwrap(), s1_1.to_str().unwrap()]),
        ("r1_store.vcf.gz", vec!["--store", store1.to_str().unwrap()]),
    ] {
        let out = dir.path().join(name);
        let mut args = vec![
            "--fasta", fa1.to_str().unwrap(),
            "--window-size", "100",
            "--macro-region-size", "1000",
            "-r", "chr1:101-120",
            "-o", out.to_str().unwrap(),
        ];
        args.extend(extra_args);
        run_globster(&args);
        let txt = read_bgzf_to_string(&out)?;
        let lines = data_lines(&txt);
        assert_eq!(lines.len(), 1, "{name} got:\n{txt}");
        let cols: Vec<&str> = lines[0].split('\t').collect();
        assert_eq!(cols[1], "103");
        assert_eq!(cols[9].split(':').next().unwrap(), "2/2", "{name} line: {}", lines[0]);
    }

    // 2. Same-pos collision before downstream spanning copy matches across macro-region sizes.
    let mut poly30 = vec![b'A'];
    poly30.extend(std::iter::repeat_n(b'T', 30)); // 50=A, 51..=80=T
    let seq2 = build_ref(128, &[(50, &poly30)]);
    let fa2 = dir.path().join("ref2.fa");
    write_fasta_and_fai(&fa2, &[("chr1", &seq2)])?;
    let del_long_ref = std::str::from_utf8(&seq2[49..80])?;
    let s0_2 = write_sample(
        dir.path(),
        "S0_2",
        128,
        &[
            ref_line(1, "C", 49),
            format!("chr1\t50\t.\t{del_long_ref}\tA,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1.0,0:200,50,0,300,250,900\n"),
            het_line(55, "TTTTT", "T"),
            ref_line(81, "C", 128),
        ],
    )?;
    let s1_2 = write_sample(
        dir.path(),
        "S1_2",
        128,
        &[
            ref_line(1, "C", 67),
            het_line(68, "T", "C"),
            ref_line(69, "T", 128),
        ],
    )?;
    let out_m64 = dir.path().join("m64.vcf.gz");
    let out_m128 = dir.path().join("m128.vcf.gz");
    for (out, macro_sz) in [(&out_m64, "64"), (&out_m128, "128")] {
        run_globster(&[
            "--fasta", fa2.to_str().unwrap(),
            "--window-size", "64",
            "--macro-region-size", macro_sz,
            s0_2.to_str().unwrap(), s1_2.to_str().unwrap(),
            "-o", out.to_str().unwrap(),
        ]);
    }
    let m64_txt = read_bgzf_to_string(&out_m64)?;
    let m128_txt = read_bgzf_to_string(&out_m128)?;
    let m64_lines = data_lines(&m64_txt);
    assert_eq!(m64_lines, data_lines(&m128_txt));
    let line68 = m64_lines
        .iter()
        .find(|l| l.split('\t').nth(1) == Some("68"))
        .expect("expected site at 68");
    let c68: Vec<&str> = line68.split('\t').collect();
    assert_eq!(c68[9].split(':').next().unwrap(), "0/2", "line68: {line68}");

    // 3. Per-chromosome `--fasta chr2_only.fa -r chr2` succeeds on multi-contig gVCF and .glst.
    let seq_chr2 = build_ref(128, &[(20, b"ATTTTT")]);
    let fa_chr2 = dir.path().join("chr2_only.fa");
    write_fasta_and_fai(&fa_chr2, &[("chr2", &seq_chr2)])?;
    let s_mc = dir.path().join("S_mc.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s_mc,
        &make_multi_contig_gvcf(
            "S_mc",
            &[("chr1", 128), ("chr2", 128)],
            &[
                "chr1\t1\t.\tC\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chr2\t1\t.\tC\t<*>\t0\t.\tEND=20\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
                "chr2\t21\t.\tTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n".into(),
                "chr2\t26\t.\tT\t<*>\t0\t.\tEND=128\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n".into(),
            ],
        ),
    )?;
    let store_mc = dir.path().join("store_mc.glst");
    run_globster(&[
        "--write-store", store_mc.to_str().unwrap(),
        s_mc.to_str().unwrap(),
        "-o", dir.path().join("mc_raw.bcf").to_str().unwrap(),
    ]);
    for (name, extra_args) in [
        ("chr2_direct.vcf.gz", vec![s_mc.to_str().unwrap()]),
        ("chr2_store.vcf.gz", vec!["--store", store_mc.to_str().unwrap()]),
    ] {
        let out = dir.path().join(name);
        let mut args = vec![
            "--fasta", fa_chr2.to_str().unwrap(),
            "-r", "chr2",
            "-o", out.to_str().unwrap(),
        ];
        args.extend(extra_args);
        run_globster(&args);
        let txt = read_bgzf_to_string(&out)?;
        let lines = data_lines(&txt);
        assert_eq!(lines.len(), 1, "{name} got:\n{txt}");
        let cols: Vec<&str> = lines[0].split('\t').collect();
        assert_eq!((cols[0], cols[1], cols[3], cols[4]), ("chr2", "20", "ATTTT", "A"));
    }

    // 4. Overlapping divergent 1/2 split emits AD=0,15,15 (no deletion-read double count) at pos 23.
    let s4 = write_sample(
        dir.path(),
        "S4",
        128,
        &[
            ref_line(1, "C", 20),
            "chr1\t21\t.\tTTTTT\tT,TTCTT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/2:30:30:0,15,15,0:0.5,0.5,0:100,60,80,50,0,70,200,190,180,900\n".into(),
            ref_line(26, "C", 128),
        ],
    )?;
    let fa4 = dir.path().join("ref4.fa");
    write_fasta_and_fai(&fa4, &[("chr1", &seq_chr2)])?;
    let out_ov4 = dir.path().join("ov_split4.vcf.gz");
    run_globster(&[
        "--fasta", fa4.to_str().unwrap(),
        s4.to_str().unwrap(),
        "-o", out_ov4.to_str().unwrap(),
    ]);
    let ov_txt = read_bgzf_to_string(&out_ov4)?;
    let ov_lines = data_lines(&ov_txt);
    assert_eq!(ov_lines.len(), 2, "got:\n{ov_txt}");
    let c23: Vec<&str> = ov_lines[1].split('\t').collect();
    assert_eq!((c23[1], c23[3], c23[4]), ("23", "T", "C,*"));
    let fmt_keys: Vec<&str> = c23[8].split(':').collect();
    let fmt_vals: Vec<&str> = c23[9].split(':').collect();
    let gt_idx = fmt_keys.iter().position(|&k| k == "GT").expect("missing GT");
    let ad_idx = fmt_keys.iter().position(|&k| k == "AD").expect("missing AD");
    assert_eq!(fmt_vals[gt_idx], "1/2");
    assert_eq!(fmt_vals[ad_idx], "0,15,15", "unexpected AD in {}", ov_lines[1]);
    Ok(())
}
