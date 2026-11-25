use std::fs::{self, File};
use std::path::Path;
use std::process::{Command, Output};

use anyhow::{Context, Result};
use globster::index::write_indexed_gvcf_from_str;
use noodles::bcf;
use noodles::bgzf;
use noodles::csi;
use noodles::tabix;
use noodles::vcf;
use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::Filters as _;
use noodles::vcf::variant::record::Samples as _;
use tempfile::tempdir;

const SYNTH_1_GVCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH_1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:500,0,480,550,520,990
chr1\t1001\t.\tN\t<*>\t0\t.\tEND=1999\tGT:DP:GQ:MIN_DP:PL\t0/0:28:48:24:0,55,550
chr1\t2000\t.\tC\tT,A,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:32:16,14,2,0:0.4375,0.0625,0:450,0,420,500,480,990,520,510,990,990
chr1\t2001\t.\tN\t<*>\t0\t.\tEND=3001\tGT:DP:GQ:MIN_DP:PL\t0/0:30:45:25:0,50,500
chr1\t3002\t.\tC\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:42:26:13,13,0:0.5,0:400,0,380,450,430,900
chr1\t3003\t.\tN\t<*>\t0\t.\tEND=100000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:45:25:0,50,500
chr2\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:28:0,60,600
";

const SYNTH_2_GVCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH_2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:35:0,35,0:1,0:800,105,0,820,120,990
chr1\t1001\t.\tN\t<*>\t0\t.\tEND=2999\tGT:DP:GQ:MIN_DP:PL\t0/0:29:46:24:0,52,520
chr1\t3000\t.\tGTC\tG,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:28:14,14,0:0.5,0:600,0,580,650,620,990
chr1\t3003\t.\tN\t<*>\t0\t.\tEND=100000\tGT:DP:GQ:MIN_DP:PL\t0/0:29:46:24:0,52,520
chr2\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:48:25:0,55,550
";

const SYNTH_3_GVCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH_3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=100000\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
chr2\t1\t.\tN\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:45:25:0,50,500
chr2\t500\t.\tT\tC,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:900,120,0,910,130,990
chr2\t501\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:45:25:0,50,500
";

fn run_globster(args: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args(args)
        .output()
        .expect("failed to execute globster binary");
    assert!(
        output.status.success(),
        "globster {:?} failed with status {}\n--- stdout ---\n{}\n--- stderr ---\n{}",
        args,
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn read_vcf_gz_records(path: &Path) -> Result<(vcf::Header, Vec<RecordBuf>)> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(file));
    let header = reader.read_header()?;
    let records = reader
        .record_bufs(&header)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Ok((header, records))
}

fn read_bcf_records(path: &Path) -> Result<(vcf::Header, Vec<RecordBuf>)> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut reader = bcf::io::Reader::new(file);
    let header = reader.read_header()?;
    let mut records = Vec::new();
    for res in reader.records() {
        let rec = res?;
        records.push(RecordBuf::try_from_variant_record(&header, &rec)?);
    }
    Ok((header, records))
}

fn record_gts(header: &vcf::Header, rec: &RecordBuf) -> Vec<Option<String>> {
    use noodles::vcf::variant::record::samples::Sample as _;
    use noodles::vcf::variant::record::samples::keys::key;
    use noodles::vcf::variant::record::samples::series::Value;

    rec.samples()
        .iter()
        .map(|sample| {
            let Some(Ok(Some(val))) = sample.get(header, key::GENOTYPE) else {
                return None;
            };
            match val {
                Value::Genotype(gt) => Some(
                    gt.iter()
                        .map(|res| {
                            let (allele, phasing) = res.ok()?;
                            let idx = allele.map_or_else(|| ".".to_string(), |i| i.to_string());
                            let sep = match phasing {
                                noodles::vcf::variant::record::samples::series::value::genotype::Phasing::Phased => "|",
                                noodles::vcf::variant::record::samples::series::value::genotype::Phasing::Unphased => "/",
                            };
                            Some((idx, sep))
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|parts| {
                            let mut s = String::new();
                            for (i, (idx, sep)) in parts.into_iter().enumerate() {
                                if i > 0 {
                                    s.push_str(sep);
                                }
                                s.push_str(&idx);
                            }
                            s
                        })?,
                ),
                Value::String(s) => Some(s.to_string()),
                _ => None,
            }
        })
        .collect()
}

fn record_signature(header: &vcf::Header, rec: &RecordBuf) -> (String, usize, String, Vec<String>, Vec<String>, Vec<Option<String>>) {
    let chrom = rec.reference_sequence_name().to_string();
    let pos = usize::from(rec.variant_start().expect("expected variant position"));
    let ref_bases = rec.reference_bases().to_string();
    let alt_bases: Vec<String> = rec.alternate_bases().as_ref().to_vec();
    let filters: Vec<String> = rec
        .filters()
        .iter(header)
        .map(|r| r.expect("valid filter").to_string())
        .collect();
    let gts = record_gts(header, rec);
    (chrom, pos, ref_bases, alt_bases, filters, gts)
}

#[test]
fn test_cli_synthetic_end_to_end_smoke() -> Result<()> {
    let dir = tempdir()?;
    let s1_path = dir.path().join("SYNTH_1.g.vcf.gz");
    let s2_path = dir.path().join("SYNTH_2.g.vcf.gz");
    let s3_path = dir.path().join("SYNTH_3.g.vcf.gz");

    write_indexed_gvcf_from_str(&s1_path, SYNTH_1_GVCF)?;
    write_indexed_gvcf_from_str(&s2_path, SYNTH_2_GVCF)?;
    write_indexed_gvcf_from_str(&s3_path, SYNTH_3_GVCF)?;

    let list_path = dir.path().join("gvcfs.txt");
    fs::write(
        &list_path,
        format!(
            "{}\n{}\n{}\n",
            s1_path.display(),
            s2_path.display(),
            s3_path.display()
        ),
    )?;

    // 1. VCF.gz merge via `-L` file list with `-t 2 -v`
    let vcf_out = dir.path().join("cohort.vcf.gz");
    let vcf_output = run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "-t",
        "2",
        "-v",
        "-o",
        vcf_out.to_str().unwrap(),
    ]);
    let stderr_str = String::from_utf8_lossy(&vcf_output.stderr);
    assert!(
        stderr_str.contains("[globster] Merged 3 samples"),
        "unexpected stderr:\n{stderr_str}"
    );

    let tbi_path = dir.path().join("cohort.vcf.gz.tbi");
    assert!(vcf_out.exists(), "missing {}", vcf_out.display());
    assert!(tbi_path.exists(), "missing {}", tbi_path.display());
    let _tbi = tabix::fs::read(&tbi_path)?;

    let (vcf_header, vcf_records) = read_vcf_gz_records(&vcf_out)?;
    assert_eq!(
        vcf_header.sample_names().iter().map(String::as_str).collect::<Vec<_>>(),
        vec!["SYNTH_1", "SYNTH_2", "SYNTH_3"]
    );
    assert_eq!(vcf_records.len(), 5, "expected 5 cohort variant sites");

    let vcf_sigs: Vec<_> = vcf_records
        .iter()
        .map(|r| record_signature(&vcf_header, r))
        .collect();

    assert_eq!(
        vcf_sigs[0],
        (
            "chr1".into(),
            1000,
            "A".into(),
            vec!["G".into()],
            vec!["PASS".into()],
            vec![Some("0/1".into()), Some("1/1".into()), Some("0/0".into())],
        )
    );
    assert_eq!(
        vcf_sigs[1],
        (
            "chr1".into(),
            2000,
            "C".into(),
            vec!["T".into()],
            vec!["PASS".into()],
            vec![Some("0/1".into()), Some("0/0".into()), Some("0/0".into())],
        )
    );
    // Verify INFO/UNCALLED=A was preserved for the pruned uncalled allele at chr1:2000
    assert!(
        vcf_records[1].info().get("UNCALLED").is_some(),
        "expected INFO/UNCALLED at chr1:2000"
    );
    assert_eq!(
        vcf_sigs[2],
        (
            "chr1".into(),
            3000,
            "GTC".into(),
            vec!["G".into()],
            vec!["PASS".into()],
            vec![Some("0/0".into()), Some("0/1".into()), Some("0/0".into())],
        )
    );
    assert_eq!(
        vcf_sigs[3],
        (
            "chr1".into(),
            3002,
            "C".into(),
            vec!["A".into(), "*".into()],
            vec!["PASS".into()],
            vec![Some("0/1".into()), Some("0/2".into()), Some("0/0".into())],
        )
    );
    assert_eq!(
        vcf_sigs[4],
        (
            "chr2".into(),
            500,
            "T".into(),
            vec!["C".into()],
            vec!["PASS".into()],
            vec![Some("0/0".into()), Some("0/0".into()), Some("1/1".into())],
        )
    );

    // 2. BCF2 merge via positional arguments (`-t 2`) and site-by-site parity check
    let bcf_out = dir.path().join("cohort.bcf");
    run_globster(&[
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        s3_path.to_str().unwrap(),
        "-t",
        "2",
        "-o",
        bcf_out.to_str().unwrap(),
    ]);
    let csi_path = dir.path().join("cohort.bcf.csi");
    assert!(bcf_out.exists(), "missing {}", bcf_out.display());
    assert!(csi_path.exists(), "missing {}", csi_path.display());
    let _csi = csi::fs::read(&csi_path)?;

    let (bcf_header, bcf_records) = read_bcf_records(&bcf_out)?;
    assert_eq!(
        bcf_header.sample_names().iter().map(String::as_str).collect::<Vec<_>>(),
        vec!["SYNTH_1", "SYNTH_2", "SYNTH_3"]
    );
    let bcf_sigs: Vec<_> = bcf_records
        .iter()
        .map(|r| record_signature(&bcf_header, r))
        .collect();
    assert_eq!(bcf_sigs, vcf_sigs);

    // 3. Region-restricted merge (`-r chr2`)
    let chr2_out = dir.path().join("chr2_only.vcf.gz");
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "-r",
        "chr2",
        "-t",
        "2",
        "-o",
        chr2_out.to_str().unwrap(),
    ]);
    let (chr2_header, chr2_records) = read_vcf_gz_records(&chr2_out)?;
    assert_eq!(chr2_records.len(), 1);
    assert_eq!(record_signature(&chr2_header, &chr2_records[0]), vcf_sigs[4]);

    // 4. Incremental `N+M` update (`--pVCF`) from 2-sample base BCF to 3-sample VCF.gz
    let base_bcf = dir.path().join("base.bcf");
    run_globster(&[
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        "-t",
        "2",
        "-o",
        base_bcf.to_str().unwrap(),
    ]);
    let updated_vcf = dir.path().join("updated.vcf.gz");
    run_globster(&[
        "--pVCF",
        base_bcf.to_str().unwrap(),
        "-L",
        list_path.to_str().unwrap(),
        "-t",
        "2",
        "-o",
        updated_vcf.to_str().unwrap(),
    ]);
    let (updated_header, updated_records) = read_vcf_gz_records(&updated_vcf)?;
    let updated_sigs: Vec<_> = updated_records
        .iter()
        .map(|r| record_signature(&updated_header, r))
        .collect();
    assert_eq!(updated_sigs, vcf_sigs);

    Ok(())
}
