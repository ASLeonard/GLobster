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
    let file = File::open(path)?;
    let mut reader = bcf::io::Reader::new(file);
    let header: vcf::Header = reader.read_header()?;
    let mut out = Vec::new();
    for res in reader.records() {
        let rec = RecordBuf::try_from_variant_record(&header, &res?)?;
        let pos = usize::from(rec.variant_start().unwrap());
        let ref_b = rec.reference_bases().to_string();
        let alts: Vec<String> = rec
            .alternate_bases()
            .iter()
            .map(|a| a.unwrap().unwrap().to_string())
            .collect();
        let mut gts = Vec::new();
        let mut pls = Vec::new();
        for sample in rec.samples().iter() {
            let gt = match sample.get(&header, key::GENOTYPE) {
                Some(Ok(Some(SampleVal::Genotype(g)))) => {
                    let mut s = String::new();
                    for (i, allele_res) in g.iter().enumerate() {
                        let (allele, phasing) = allele_res?;
                        if i > 0 {
                            s.push(match phasing {
                                Phasing::Phased => '|',
                                Phasing::Unphased => '/',
                            });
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
                    let mut vals = Vec::new();
                    for v in arr.iter() {
                        vals.push(v?);
                    }
                    Some(vals)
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

fn make_gvcf(sample: &str, contig_len: usize, body: &str) -> String {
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
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
         {body}"
    )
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

    let s1 = dir.path().join("S1.g.vcf.gz");
    let s2 = dir.path().join("S2.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s1,
        &make_gvcf(
            "S1",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=19\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t20\t.\tATTTTTTTT\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t29\t.\tT\t<*>\t0\t.\tEND=99\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t100\t.\tTAAAAAAAAAA\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t111\t.\tA\t<*>\t0\t.\tEND=199\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t200\t.\tATTTTT\tATT,ATTTT,AT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/3:30:30:15,0,0,15,0:0,0,0.5,0:40,90,90,90,90,90,0,90,90,50,200,210,210,210,900\n\
             chr1\t206\t.\tC\t<*>\t0\t.\tEND=299\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t300\t.\tATTGTTTTTC\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t310\t.\tT\t<*>\t0\t.\tEND=400\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;
    write_indexed_gvcf_from_str(
        &s2,
        &make_gvcf(
            "S2",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=20\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t21\t.\tTTTTTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t30\t.\tC\t<*>\t0\t.\tEND=100\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t101\t.\tAAAAAAAAAAA\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t112\t.\tC\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t201\t.\tTTTTTCT\tTCT,TTTTTCC,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0,0:0.5,0,0:40,0,50,90,95,120,200,210,220,900\n\
             chr1\t208\t.\tC\t<*>\t0\t.\tEND=300\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t301\t.\tTTGTTTTTCT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t311\t.\tC\t<*>\t0\t.\tEND=400\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;

    let out_norm = dir.path().join("norm.vcf.gz");
    let run = run_globster(&[
        "--fasta",
        fa_path.to_str().unwrap(),
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        "-o",
        out_norm.to_str().unwrap(),
    ]);
    let stderr_norm = String::from_utf8_lossy(&run.stderr);
    assert!(
        !stderr_norm.contains("--fasta <FILE> was not provided"),
        "unexpected missing-fasta note: {stderr_norm}"
    );

    let vcf_text = read_bgzf_to_string(&out_norm)?;
    assert!(vcf_text.contains("##GLobster_fasta_norm=true"));
    let lines = data_lines(&vcf_text);
    assert_eq!(lines.len(), 4, "expected 4 collapsed sites, got:\n{vcf_text}");
    let positions: Vec<&str> = lines.iter().map(|l| l.split('\t').nth(1).unwrap()).collect();
    assert_eq!(positions, vec!["20", "100", "200", "300"]);
    for line in &lines {
        let cols: Vec<&str> = line.split('\t').collect();
        let s1_gt = cols[9].split(':').next().unwrap();
        let s2_gt = cols[10].split(':').next().unwrap();
        assert_eq!(s1_gt, "0/1", "unexpected S1 GT on {line}");
        assert_eq!(s2_gt, "0/1", "unexpected S2 GT on {line}");
    }

    // Verify bcftools norm -m -any -f ref.fa produces 0 duplicate (CHROM, POS, REF, ALT) rows.
    if let Some(bcftools) = find_bcftools() {
        let bcf_out = Command::new(bcftools)
            .args([
                "norm",
                "-m",
                "-any",
                "-f",
                fa_path.to_str().unwrap(),
                out_norm.to_str().unwrap(),
            ])
            .output()?;
        assert!(
            bcf_out.status.success(),
            "bcftools norm failed: {}",
            String::from_utf8_lossy(&bcf_out.stderr)
        );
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

    let s1 = dir.path().join("S1.g.vcf.gz");
    let s2 = dir.path().join("S2.g.vcf.gz");
    let s3 = dir.path().join("S3.g.vcf.gz");
    let ref50 = String::from_utf8(seq[49..145].to_vec())?;
    let alt50 = String::from_utf8(vec![seq[49]])?;
    let ref140 = seq[139] as char;
    let alt140 = if seq[139] == b'A' { 'C' } else { 'A' };
    write_indexed_gvcf_from_str(
        &s1,
        &make_gvcf(
            "S1",
            ref_len,
            &format!(
                "chr1\t1\t.\tC\t<*>\t0\t.\tEND=57\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
                 chr1\t58\t.\tATTTTTTTT\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
                 chr1\t67\t.\tT\t<*>\t0\t.\tEND=139\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
                 chr1\t140\t.\t{ref140}\t{alt140},<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
                 chr1\t141\t.\tC\t<*>\t0\t.\tEND=256\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n"
            ),
        ),
    )?;
    // S2 starts in window 1 (pos 65) and shifts left across 64|65 into window 0 (pos 58).
    write_indexed_gvcf_from_str(
        &s2,
        &make_gvcf(
            "S2",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=64\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t65\t.\tTTTTTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t74\t.\tC\t<*>\t0\t.\tEND=256\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;
    // S3 carries a multi-window deletion 50..=145 spanning windows 0, 1, and 2 across 3 batches,
    // verifying spanning `*` propagation at pos 140 under `--fasta` with 64-bp batches.
    write_indexed_gvcf_from_str(
        &s3,
        &make_gvcf(
            "S3",
            ref_len,
            &format!(
                "chr1\t1\t.\tC\t<*>\t0\t.\tEND=49\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
                 chr1\t50\t.\t{ref50}\t{alt50},<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
                 chr1\t146\t.\tC\t<*>\t0\t.\tEND=256\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n"
            ),
        ),
    )?;

    let out_split = dir.path().join("split.vcf.gz");
    let out_whole = dir.path().join("whole.vcf.gz");
    run_globster(&[
        "--fasta",
        fa_path.to_str().unwrap(),
        "--window-size",
        "64",
        "--macro-region-size",
        "64",
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o",
        out_split.to_str().unwrap(),
    ]);
    run_globster(&[
        "--fasta",
        fa_path.to_str().unwrap(),
        "--window-size",
        "1024",
        "--macro-region-size",
        "1024",
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o",
        out_whole.to_str().unwrap(),
    ]);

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
    assert!(
        snp_cols[4].split(',').any(|a| a == "*"),
        "expected spanning '*' allele at pos 140: {}",
        split_lines[2]
    );
    let s3_gt_140 = snp_cols[11].split(':').next().unwrap();
    assert_eq!(s3_gt_140, "0/2", "expected S3 spanning del 0/2 at pos 140: {}", split_lines[2]);
    Ok(())
}

#[test]
fn test_cli_glst_purity_and_roundtrip_with_fasta() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 200;
    let seq = build_ref(ref_len, &[(20, b"ATTTTTTTTT")]);
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let s1 = dir.path().join("S1.g.vcf.gz");
    let s2 = dir.path().join("S2.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s1,
        &make_gvcf(
            "S1",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=19\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t20\t.\tATTTTTTTT\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t29\t.\tT\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;
    write_indexed_gvcf_from_str(
        &s2,
        &make_gvcf(
            "S2",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=20\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t21\t.\tTTTTTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t30\t.\tC\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;

    let store_path = dir.path().join("cohort.glst");
    let direct_norm = dir.path().join("direct_norm.vcf.gz");
    run_globster(&[
        "--fasta",
        fa_path.to_str().unwrap(),
        "--write-store",
        store_path.to_str().unwrap(),
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        "-o",
        direct_norm.to_str().unwrap(),
    ]);

    // 1. Export S2 from .glst -> verbatim raw unshifted pos 21 record preserved!
    let export_dir = dir.path().join("exported");
    run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        export_dir.to_str().unwrap(),
        "--fasta",
        fa_path.to_str().unwrap(),
    ]);
    let s2_exp = read_bgzf_to_string(&export_dir.join("S2.g.vcf.gz"))?;
    let s2_var = data_lines(&s2_exp)
        .into_iter()
        .find(|l| l.split('\t').nth(4).is_some_and(|alt| alt != "<*>"))
        .expect("expected variant in exported S2");
    assert!(
        s2_var.starts_with("chr1\t21\t.\tTTTTTTTTT\tT,<*>"),
        "expected raw unshifted S2 record in .glst export, got: {s2_var}"
    );

    // 2. Re-merge from .glst WITHOUT --fasta -> 2 raw sites + stderr Note recommendation.
    let raw_from_store = dir.path().join("raw_from_store.vcf.gz");
    let raw_run = run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "-o",
        raw_from_store.to_str().unwrap(),
    ]);
    let raw_stderr = String::from_utf8_lossy(&raw_run.stderr);
    assert!(
        raw_stderr.contains("[globster] Note: --fasta <FILE> was not provided"),
        "missing --fasta Note in stderr: {raw_stderr}"
    );
    assert!(
        !raw_stderr.contains("[globster] Warning:"),
        "must not emit [globster] Warning: for missing --fasta: {raw_stderr}"
    );
    let raw_txt = read_bgzf_to_string(&raw_from_store)?;
    assert_eq!(data_lines(&raw_txt).len(), 2);

    // 3. Re-merge from .glst WITH --fasta -> matches direct_norm.vcf.gz across all rows.
    let store_norm = dir.path().join("store_norm.vcf.gz");
    run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "--fasta",
        fa_path.to_str().unwrap(),
        "-o",
        store_norm.to_str().unwrap(),
    ]);
    assert_eq!(
        data_lines(&read_bgzf_to_string(&store_norm)?),
        data_lines(&read_bgzf_to_string(&direct_norm)?)
    );
    Ok(())
}

#[test]
fn test_cli_pvcf_store_fasta_incremental_parity() -> Result<()> {
    let dir = tempdir()?;
    let ref_len = 200;
    let seq = build_ref(
        ref_len,
        &[
            (20, b"ATTTTTTTTT"), // Deletion TR at 20 / 21
            (100, b"ATTTTTTT"),  // Insertion TR at 100 / 107
        ],
    );
    let fa_path = dir.path().join("ref.fa");
    write_fasta_and_fai(&fa_path, &[("chr1", &seq)])?;

    let s1 = dir.path().join("S1.g.vcf.gz");
    let s2 = dir.path().join("S2.g.vcf.gz");
    let s3 = dir.path().join("S3.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s1,
        &make_gvcf(
            "S1",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=19\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t20\t.\tATTTTTTTT\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t29\t.\tT\t<*>\t0\t.\tEND=99\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t100\t.\tA\tAT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t101\t.\tT\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;
    // S2 has right-anchored raw deletion at 21 and right-anchored insertion at 107.
    write_indexed_gvcf_from_str(
        &s2,
        &make_gvcf(
            "S2",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=20\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t21\t.\tTTTTTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t30\t.\tC\t<*>\t0\t.\tEND=106\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t107\t.\tT\tTT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t108\t.\tC\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;
    // S3 adds a clean matching deletion (right-anchored at 21) and a dirty novel insertion at 107 (T>TTT -> 100: A>ATT).
    write_indexed_gvcf_from_str(
        &s3,
        &make_gvcf(
            "S3",
            ref_len,
            "chr1\t1\t.\tC\t<*>\t0\t.\tEND=20\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t21\t.\tTTTTTTTTT\tT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t30\t.\tC\t<*>\t0\t.\tEND=106\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n\
             chr1\t107\t.\tT\tTTT,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:30:15,15,0:0.5,0:40,0,50,200,210,900\n\
             chr1\t108\t.\tC\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP:PL\t0/0:40:30:0,60,600\n",
        ),
    )?;

    let store_path = dir.path().join("wave.glst");
    let wave0_bcf = dir.path().join("wave0.bcf");
    run_globster(&[
        "--fasta",
        fa_path.to_str().unwrap(),
        "--write-store",
        store_path.to_str().unwrap(),
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        "-o",
        wave0_bcf.to_str().unwrap(),
    ]);

    let wave1_bcf = dir.path().join("wave1.bcf");
    run_globster(&[
        "--pVCF",
        wave0_bcf.to_str().unwrap(),
        "--store",
        store_path.to_str().unwrap(),
        "--fasta",
        fa_path.to_str().unwrap(),
        "--write-store",
        store_path.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o",
        wave1_bcf.to_str().unwrap(),
    ]);

    let scratch_bcf = dir.path().join("scratch.bcf");
    run_globster(&[
        "--fasta",
        fa_path.to_str().unwrap(),
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        s3.to_str().unwrap(),
        "-o",
        scratch_bcf.to_str().unwrap(),
    ]);

    let w1_recs = read_bcf_records(&wave1_bcf)?;
    let sc_recs = read_bcf_records(&scratch_bcf)?;
    assert_eq!(w1_recs, sc_recs);
    assert_eq!(w1_recs.len(), 2);
    // Specifically verify S2 retained 0/1 or 0/2 (not flipped to 0/0) at both loci.
    for rec in &w1_recs {
        let s2_gt = rec.3[1].as_deref().expect("expected S2 GT");
        assert!(
            s2_gt == "0/1" || s2_gt == "0/2",
            "expected S2 to stay het on {rec:?}, got {s2_gt}"
        );
    }

    Ok(())
}
