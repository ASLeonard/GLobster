mod common;

use std::fs::{self, File};
use std::path::Path;
use std::process::Command;

use anyhow::{Context, Result};
use common::{run_globster, write_indexed_gvcf_from_str};
use noodles::bcf;
use noodles::bgzf;
use noodles::csi;
use noodles::tabix;
use noodles::vcf;
use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::Filters as _;
use noodles::vcf::variant::record::Ids as _;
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

fn sanitize_vcf45_local_number_line(line: &str) -> std::borrow::Cow<'_, str> {
    if line == "##fileformat=VCFv4.5" {
        std::borrow::Cow::Borrowed("##fileformat=VCFv4.4")
    } else if line.starts_with("##FORMAT=<")
        && (line.contains(",Number=LR,")
            || line.contains(",Number=LA,")
            || line.contains(",Number=LG,"))
    {
        std::borrow::Cow::Owned(
            line.replace(",Number=LR,", ",Number=.,")
                .replace(",Number=LA,", ",Number=.,")
                .replace(",Number=LG,", ",Number=.,"),
        )
    } else {
        std::borrow::Cow::Borrowed(line)
    }
}

fn read_vcf_gz_records(path: &Path) -> Result<(vcf::Header, Vec<RecordBuf>)> {
    use std::io::BufRead as _;

    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut buf_reader = std::io::BufReader::new(bgzf::io::Reader::new(file));
    let mut parser = vcf::header::Parser::default();
    let mut line_buf = String::new();
    while buf_reader.read_line(&mut line_buf)? > 0 {
        let trimmed = line_buf.trim_end_matches(&['\r', '\n'][..]);
        let sanitized = sanitize_vcf45_local_number_line(trimmed);
        let is_chrom = trimmed.starts_with("#CHROM\t");
        parser.parse_partial(sanitized.as_bytes())?;
        line_buf.clear();
        if is_chrom {
            break;
        }
    }
    let header = parser.finish()?;
    let mut reader = vcf::io::Reader::new(buf_reader);
    let records = reader
        .record_bufs(&header)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Ok((header, records))
}

fn read_bcf_records(path: &Path) -> Result<(vcf::Header, Vec<RecordBuf>)> {
    use std::io::Read as _;

    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut reader = bcf::io::Reader::new(file);
    let mut hr = reader.header_reader();
    let magic = hr.read_magic_number()?;
    anyhow::ensure!(magic == *b"BCF", "invalid BCF magic");
    let _ver = hr.read_format_version()?;
    let mut raw_hr = hr.raw_vcf_header_reader()?;
    let mut raw_text = String::new();
    raw_hr.read_to_string(&mut raw_text)?;
    raw_hr.discard_to_end()?;

    let mut parser = vcf::header::Parser::default();
    let mut string_maps = vcf::header::StringMaps::default();
    for line in raw_text.lines() {
        let trimmed = line.trim_end_matches('\r');
        if trimmed.is_empty() {
            continue;
        }
        let sanitized = sanitize_vcf45_local_number_line(trimmed);
        let entry = parser.parse_partial(sanitized.as_bytes())?;
        string_maps.insert_entry(&entry)?;
    }
    let mut header = parser.finish()?;
    *header.string_maps_mut() = string_maps;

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

type RecordSignature = (String, usize, String, Vec<String>, Vec<String>, Vec<Option<String>>);

fn record_signature(header: &vcf::Header, rec: &RecordBuf) -> RecordSignature {
    let chrom = rec.reference_sequence_name().to_string();
    let pos = usize::from(rec.variant_start().expect("expected variant position"));
    let ref_bases = rec.reference_bases().to_string();
    let alt_bases: Vec<String> = rec
        .alternate_bases()
        .as_ref()
        .iter()
        .map(|a| a.clone().unwrap_or_else(|| ".".to_string()))
        .collect();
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
        vcf_header.file_format(),
        noodles::vcf::header::FileFormat::new(4, 2),
        "default output must be VCFv4.2 for downstream compatibility"
    );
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

#[test]
fn test_cli_rnc_masking_rich_info_and_provenance() -> Result<()> {
    use noodles::vcf::variant::record::samples::series::Value as SampleVal;
    use noodles::vcf::variant::record_buf::info::field::{Value as InfoVal, value::Array as InfoArr};
    use std::io::Read;

    let dir = tempdir()?;
    let s1_path = dir.path().join("SYNTH_1.g.vcf.gz");
    let s2_path = dir.path().join("SYNTH_2.g.vcf.gz");

    let s1_with_dv = SYNTH_1_GVCF.replace(
        "##fileformat=VCFv4.2\n",
        "##fileformat=VCFv4.2\n##DeepVariant_version=1.9.0\n",
    );
    let s2_with_dv = SYNTH_2_GVCF.replace(
        "##fileformat=VCFv4.2\n",
        "##fileformat=VCFv4.2\n##DeepVariant_version=1.10.0\n",
    );
    write_indexed_gvcf_from_str(&s1_path, &s1_with_dv)?;
    write_indexed_gvcf_from_str(&s2_path, &s2_with_dv)?;

    let out_vcf = dir.path().join("rich.vcf.gz");
    let out_bcf = dir.path().join("rich.bcf");
    for out_path in [&out_vcf, &out_bcf] {
        run_globster(&[
            s1_path.to_str().unwrap(),
            s2_path.to_str().unwrap(),
            "--rnc",
            "--min-sample-dp",
            "30",
            "--info",
            "ALL",
            "-t",
            "2",
            "-o",
            out_path.to_str().unwrap(),
        ]);
    }

    // Heterogeneous cohorts emit compact ##GLobster_input_profile summaries (no ##SAMPLE/##META)
    let mut vcf_raw = String::new();
    bgzf::io::Reader::new(File::open(&out_vcf)?).read_to_string(&mut vcf_raw)?;
    assert!(vcf_raw.contains("##GLobster_version="));
    assert!(vcf_raw.contains("rnc=true;info=ALL"));
    assert!(!vcf_raw.contains("sample_headers="));
    assert!(vcf_raw.contains("##GLobster_input_profile=<ID=P1,Count=1,DeepVariant_version=\"1.9.0\">"));
    assert!(vcf_raw.contains("##GLobster_input_profile=<ID=P2,Count=1,DeepVariant_version=\"1.10.0\">"));
    assert!(!vcf_raw.contains("##META=<ID=InputProfile"));
    assert!(!vcf_raw.contains("##SAMPLE=<ID="));

    let (vcf_header, vcf_records) = read_vcf_gz_records(&out_vcf)?;
    let (bcf_header, bcf_records) = read_bcf_records(&out_bcf)?;
    assert_eq!(vcf_records.len(), bcf_records.len());

    // Find chr1:2000 (SYNTH_1 Variant DP=32 -> 0/1, SYNTH_2 RefBlock DP=29 < 30 -> masked ./. with RNC="DD")
    let v_2000 = vcf_records
        .iter()
        .find(|r| usize::from(r.variant_start().unwrap()) == 2000)
        .expect("missing chr1:2000 in VCF");
    let b_2000 = bcf_records
        .iter()
        .find(|r| usize::from(r.variant_start().unwrap()) == 2000)
        .expect("missing chr1:2000 in BCF");

    assert_eq!(
        record_gts(&vcf_header, v_2000),
        vec![Some("0/1".to_string()), Some("./.".to_string())]
    );
    assert_eq!(
        record_gts(&bcf_header, b_2000),
        vec![Some("0/1".to_string()), Some("./.".to_string())]
    );

    for (hdr, rec) in [(&vcf_header, v_2000), (&bcf_header, b_2000)] {
        let s2 = rec.samples().iter().nth(1).unwrap();
        let rnc_s2 = s2.get(hdr, "RNC").and_then(|r| r.ok()).flatten();
        assert!(matches!(rnc_s2, Some(SampleVal::String(ref st)) if st == "DD"));
        assert!(matches!(
            rec.info().get("F_MISSING"),
            Some(Some(InfoVal::Float(f))) if (*f - 0.5).abs() < 1e-6
        ));
        assert!(matches!(
            rec.info().get("HWE"),
            Some(Some(InfoVal::Array(InfoArr::Float(vals)))) if vals.len() == 1
        ));
        assert!(matches!(
            rec.info().get("ExcHet"),
            Some(Some(InfoVal::Array(InfoArr::Float(vals)))) if vals.len() == 1
        ));
        assert!(rec.info().get("HP").is_some());
    }

    // chr1:1000 has SYNTH_1 DP=30, SYNTH_2 DP=35 (both pass -> RNC omitted from FORMAT!)
    let b_1000 = bcf_records
        .iter()
        .find(|r| usize::from(r.variant_start().unwrap()) == 1000)
        .expect("missing chr1:1000 in BCF");
    for s in b_1000.samples().iter() {
        assert!(s.get(&bcf_header, "RNC").is_none());
    }
    assert!(matches!(
        b_1000.info().get("MAF"),
        Some(Some(InfoVal::Float(m))) if (*m - 0.25).abs() < 1e-6
    ));

    Ok(())
}

#[test]
fn test_cli_variant_id_modes() -> Result<()> {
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

    let collect_vcf_ids = |p: &Path| -> Result<Vec<Vec<String>>> {
        let (_, recs) = read_vcf_gz_records(p)?;
        Ok(recs
            .iter()
            .map(|r| r.ids().iter().map(str::to_string).collect())
            .collect())
    };
    let collect_bcf_ids = |p: &Path| -> Result<Vec<Vec<String>>> {
        let (_, recs) = read_bcf_records(p)?;
        Ok(recs
            .iter()
            .map(|r| r.ids().iter().map(str::to_string).collect())
            .collect())
    };

    // 1. Default (`allele`) in VCF.gz and BCF
    let allele_vcf = dir.path().join("allele.vcf.gz");
    let allele_bcf = dir.path().join("allele.bcf");
    for out in [&allele_vcf, &allele_bcf] {
        run_globster(&["-L", list_path.to_str().unwrap(), "-t", "2", "-o", out.to_str().unwrap()]);
    }
    let expected_allele = vec![
        vec!["chr1_1000_A_G".to_string()],
        vec!["chr1_2000_C_T".to_string()],
        vec!["chr1_3000_GTC_G".to_string()],
        vec!["chr1_3002_C_A".to_string(), "chr1_3002_C_*".to_string()],
        vec!["chr2_500_T_C".to_string()],
    ];
    assert_eq!(collect_vcf_ids(&allele_vcf)?, expected_allele);
    assert_eq!(collect_bcf_ids(&allele_bcf)?, expected_allele);

    // 2. `--id-mode none`
    let none_vcf = dir.path().join("none.vcf.gz");
    let none_bcf = dir.path().join("none.bcf");
    for out in [&none_vcf, &none_bcf] {
        run_globster(&[
            "-L",
            list_path.to_str().unwrap(),
            "--id-mode",
            "none",
            "-t",
            "2",
            "-o",
            out.to_str().unwrap(),
        ]);
    }
    let expected_none = vec![Vec::<String>::new(); 5];
    assert_eq!(collect_vcf_ids(&none_vcf)?, expected_none);
    assert_eq!(collect_bcf_ids(&none_bcf)?, expected_none);

    // 3. `--id-mode hash` (identical across VCF, BCF, and incremental --pVCF)
    let hash_vcf = dir.path().join("hash.vcf.gz");
    let hash_bcf = dir.path().join("hash.bcf");
    for out in [&hash_vcf, &hash_bcf] {
        run_globster(&[
            "-L",
            list_path.to_str().unwrap(),
            "--id-mode",
            "hash",
            "-t",
            "2",
            "-o",
            out.to_str().unwrap(),
        ]);
    }
    let hash_ids = collect_vcf_ids(&hash_vcf)?;
    assert_eq!(hash_ids.len(), 5);
    assert_eq!(collect_bcf_ids(&hash_bcf)?, hash_ids);
    for id_list in &hash_ids {
        assert_eq!(id_list.len(), 1);
        assert_eq!(id_list[0].len(), 22);
        assert!(id_list[0].starts_with("v_"));
    }
    let unique_hashes: std::collections::HashSet<&str> =
        hash_ids.iter().map(|v| v[0].as_str()).collect();
    assert_eq!(unique_hashes.len(), 5);

    let base_bcf = dir.path().join("base.bcf");
    run_globster(&[
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        "--id-mode",
        "hash",
        "-t",
        "2",
        "-o",
        base_bcf.to_str().unwrap(),
    ]);
    let pvcf_hash_vcf = dir.path().join("pvcf_hash.vcf.gz");
    run_globster(&[
        "--pVCF",
        base_bcf.to_str().unwrap(),
        "-L",
        list_path.to_str().unwrap(),
        "--id-mode",
        "hash",
        "-t",
        "2",
        "-o",
        pvcf_hash_vcf.to_str().unwrap(),
    ]);
    assert_eq!(collect_vcf_ids(&pvcf_hash_vcf)?, hash_ids);

    // 4. `--id-mode sequential` across default, narrow `--window-size 1000` BCF, and `--pVCF`
    let seq_vcf = dir.path().join("seq.vcf.gz");
    let seq_bcf = dir.path().join("seq_narrow.bcf");
    let seq_pvcf = dir.path().join("seq_pvcf.vcf.gz");
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "--id-mode",
        "sequential",
        "-t",
        "2",
        "-o",
        seq_vcf.to_str().unwrap(),
    ]);
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "--id-mode",
        "sequential",
        "--window-size",
        "1000",
        "-t",
        "2",
        "-o",
        seq_bcf.to_str().unwrap(),
    ]);
    run_globster(&[
        "--pVCF",
        base_bcf.to_str().unwrap(),
        "-L",
        list_path.to_str().unwrap(),
        "--id-mode",
        "sequential",
        "-t",
        "2",
        "-o",
        seq_pvcf.to_str().unwrap(),
    ]);
    let expected_seq = vec![
        vec!["1".to_string()],
        vec!["2".to_string()],
        vec!["3".to_string()],
        vec!["4".to_string()],
        vec!["5".to_string()],
    ];
    assert_eq!(collect_vcf_ids(&seq_vcf)?, expected_seq);
    assert_eq!(collect_bcf_ids(&seq_bcf)?, expected_seq);
    assert_eq!(collect_vcf_ids(&seq_pvcf)?, expected_seq);

    Ok(())
}

#[test]
fn cli_adaptive_io_compression_level_zero_and_vcf_rejection() -> Result<()> {
    let dir = tempdir()?;
    let g1 = dir.path().join("S1.g.vcf.gz");
    let g2 = dir.path().join("S2.g.vcf.gz");
    let g3 = dir.path().join("S3.g.vcf.gz");
    write_indexed_gvcf_from_str(&g1, SYNTH_1_GVCF)?;
    write_indexed_gvcf_from_str(&g2, SYNTH_2_GVCF)?;
    write_indexed_gvcf_from_str(&g3, SYNTH_3_GVCF)?;

    let list_path = dir.path().join("inputs.list");
    fs::write(
        &list_path,
        format!("{}\n{}\n{}\n", g1.display(), g2.display(), g3.display()),
    )?;

    // 1. Adaptive I/O is OFF by default (`2` readers with 3 samples, -t 2), opt-in via `--adaptive-io` (`2..3 (adaptive)`), and `--no-adaptive-io` remains accepted
    let default_out = dir.path().join("default_fixed.vcf.gz");
    let adapt_out = dir.path().join("opt_in_adaptive.vcf.gz");
    let no_adapt_out = dir.path().join("no_adaptive.vcf.gz");
    let z0_out = dir.path().join("level0.vcf.gz");

    let out_default = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-L",
            list_path.to_str().unwrap(),
            "-t",
            "2",
            "-v",
            "-o",
            default_out.to_str().unwrap(),
        ])
        .output()
        .context("failed running globster default adaptive_io")?;
    assert!(out_default.status.success());
    let stderr_default = String::from_utf8_lossy(&out_default.stderr);
    assert!(
        !stderr_default.contains("(adaptive)"),
        "expected default -v run to disable adaptive I/O, got:\n{stderr_default}"
    );

    let out_adapt = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-L",
            list_path.to_str().unwrap(),
            "-t",
            "2",
            "-v",
            "--adaptive-io",
            "-o",
            adapt_out.to_str().unwrap(),
        ])
        .output()
        .context("failed running globster --adaptive-io")?;
    assert!(out_adapt.status.success());
    let stderr_adapt = String::from_utf8_lossy(&out_adapt.stderr);
    assert!(
        stderr_adapt.contains("(adaptive)"),
        "expected --adaptive-io to enable adaptive I/O, got:\n{stderr_adapt}"
    );

    let out_no_adapt = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-L",
            list_path.to_str().unwrap(),
            "-t",
            "2",
            "-v",
            "--no-adaptive-io",
            "-o",
            no_adapt_out.to_str().unwrap(),
        ])
        .output()
        .context("failed running globster --no-adaptive-io")?;
    assert!(out_no_adapt.status.success());
    let stderr_no_adapt = String::from_utf8_lossy(&out_no_adapt.stderr);
    assert!(
        !stderr_no_adapt.contains("(adaptive)"),
        "expected --no-adaptive-io to disable adaptive I/O, got:\n{stderr_no_adapt}"
    );

    // 2. `--compression-level 0` produces valid uncompressed BGZF readable identically
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "-t",
        "2",
        "--compression-level",
        "0",
        "-o",
        z0_out.to_str().unwrap(),
    ]);

    let default_recs = read_vcf_gz_records(&default_out)?;
    assert_eq!(read_vcf_gz_records(&adapt_out)?, default_recs);
    assert_eq!(read_vcf_gz_records(&no_adapt_out)?, default_recs);
    assert_eq!(read_vcf_gz_records(&z0_out)?, default_recs);
    assert!(!default_recs.1.is_empty());

    // 3. Uncompressed `.vcf` output extension is cleanly rejected with actionable guidance
    let plain_vcf = dir.path().join("rejected.vcf");
    let rejected = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-L",
            list_path.to_str().unwrap(),
            "-o",
            plain_vcf.to_str().unwrap(),
        ])
        .output()
        .context("failed executing globster for .vcf rejection check")?;
    assert!(
        !rejected.status.success(),
        "expected plain .vcf output path to be rejected"
    );
    let err_msg = String::from_utf8_lossy(&rejected.stderr);
    assert!(
        err_msg.contains(".vcf.gz") && err_msg.contains(".bcf"),
        "expected guidance mentioning .vcf.gz/.bcf in stderr, got:\n{err_msg}"
    );

    Ok(())
}

#[test]
fn test_cli_homopolymer_default_off_and_uncalled_excluded() -> Result<()> {
    let dir = tempdir()?;
    let gvcf_path = dir.path().join("S1.g.vcf.gz");
    // Site 1 (chr20:105364): Pichuan's exact reproducer — 1 called del (C) + 1 uncalled ins (CAA)
    // Site 2 (chr20:105500): 2 called same-motif homopolymer alleles (1/2 on CA,CAA)
    let gvcf_text = "\
##fileformat=VCFv4.2
##contig=<ID=chr20,length=1000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr20\t105364\t.\tCA\tC,CAA,<*>\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/1:30:34:15,19,0,0:30,0,30,990,990,990,990,990,990,990
chr20\t105500\t.\tC\tCA,CAA,<*>\t60\tPASS\t.\tGT:GQ:DP:AD:PL\t1/2:40:30:2,14,14,0:380,350,360,370,0,340,420,400,410,990
";
    write_indexed_gvcf_from_str(&gvcf_path, gvcf_text)?;

    // 1. Default invocation: both sites must be PASS
    let out_default = dir.path().join("default.vcf.gz");
    run_globster(&[gvcf_path.to_str().unwrap(), "-o", out_default.to_str().unwrap()]);
    let (hdr_def, recs_def) = read_vcf_gz_records(&out_default)?;
    assert_eq!(recs_def.len(), 2);
    assert_eq!(
        record_signature(&hdr_def, &recs_def[0]).4,
        vec!["PASS".to_string()]
    );
    assert_eq!(
        record_signature(&hdr_def, &recs_def[1]).4,
        vec!["PASS".to_string()]
    );

    // 2. Explicit `--max-homopolymer-alleles 2`:
    //    chr20:105364 stays PASS (only 1 called homopolymer ALT; CAA in UNCALLED is excluded),
    //    chr20:105500 gets FILTER=Homopolymer (2 called same-motif homopolymer ALTs).
    let out_hp2 = dir.path().join("hp2.vcf.gz");
    run_globster(&[
        gvcf_path.to_str().unwrap(),
        "--max-homopolymer-alleles",
        "2",
        "-o",
        out_hp2.to_str().unwrap(),
    ]);
    let (hdr_hp2, recs_hp2) = read_vcf_gz_records(&out_hp2)?;
    assert_eq!(recs_hp2.len(), 2);
    assert_eq!(
        record_signature(&hdr_hp2, &recs_hp2[0]).4,
        vec!["PASS".to_string()]
    );
    assert_eq!(
        record_signature(&hdr_hp2, &recs_hp2[1]).4,
        vec!["Homopolymer".to_string()]
    );

    Ok(())
}

#[test]
fn test_cli_sex_aware_dv110_sex_map_par_and_haploid_contigs() -> Result<()> {
    let dir = tempdir()?;
    let male_path = dir.path().join("MALE_1.g.vcf.gz");
    let male2_path = dir.path().join("MALE_2.g.vcf.gz");
    let female_path = dir.path().join("FEMALE_1.g.vcf.gz");
    let bad_male_path = dir.path().join("BAD_MALE.g.vcf.gz");
    let sex_path = dir.path().join("sex.ped");
    let par_path = dir.path().join("par.bed");

    fs::write(
        &sex_path,
        "1\tMALE_1\t0\t0\t1\t0\n1\tMALE_2\t0\t0\t1\t0\n1\tFEMALE_1\t0\t0\t2\t0\n",
    )?;
    fs::write(&par_path, "chrX\t10000\t2781479\n")?;

    // Male called with DeepVariant 1.10.0 --haploid_contigs="chrX,chrY" + PAR BED:
    // - PAR1 het at 500000
    // - PAR-straddling RefBlock 2781470..=2781500
    // - Non-PAR RefBlock 2781501..=2781926 (PL=0,990,0 ambiguous)
    // - Non-PAR 1/1 variant at 2781927
    // - Non-PAR RefBlock 2781928..=2782000 (PL=0,9959,539)
    // - Non-PAR chrY 0/0 RefBlock
    // - chrM 1/1 homozygous diploid variant
    let male_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_1
chrX\t500000\t.\tG\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,420,500,480,990
chrX\t2781470\t.\tT\t<*>\t0\t.\tEND=2781500\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:25:28:0,42,659
chrX\t2781501\t.\tC\t<*>\t0\t.\tEND=2781926\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:0:3:3:0,990,0
chrX\t2781927\t.\tA\tG,<*>\t52.5\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:52:28:0,28,0:1,0:52,99,0,990,990,990
chrX\t2781928\t.\tT\t<*>\t0\t.\tEND=2782000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:17:22:0,9959,539
chrY\t10000000\t.\tA\t<*>\t0\t.\tEND=10001000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:15:18:0,9959,400
chrM\t1000\t.\tT\tC,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:80:0,80,0:1,0:800,120,0,820,140,990
";

    let female_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFEMALE_1
chrX\t499990\t.\tN\t<*>\t0\t.\tEND=500010\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:30:32:0,50,500
chrX\t2781479\t.\tC\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:400,0,420,450,450,900
chrX\t2781480\t.\tG\tA,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:400,0,420,450,450,900
chrX\t2781481\t.\tN\t<*>\t0\t.\tEND=2781926\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:30:32:0,50,500
chrX\t2781600\t.\tA\tC,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:400,0,420,450,450,900
chrX\t2781927\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:42:30:15,15,0:0.5,0:420,0,440,460,460,900
chrX\t2781928\t.\tN\t<*>\t0\t.\tEND=2781929\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:30:32:0,50,500
chrX\t2781930\t.\tT\tC,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:400,0,420,450,450,900
chrY\t10000500\t.\tG\tT,<*>\t20.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:10:2:1,1,0:0.5,0:50,0,50,60,60,100
chrM\t1000\t.\tT\tC,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:80:0,80,0:1,0:800,120,0,820,140,990
";

    let male2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_2
chrY\t10000500\t.\tG\tT,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:25:0,25,0:1,0:500,75,0,520,90,990
";

    write_indexed_gvcf_from_str(&male_path, male_vcf)?;
    write_indexed_gvcf_from_str(&male2_path, male2_vcf)?;
    write_indexed_gvcf_from_str(&female_path, female_vcf)?;

    let out_vcf = dir.path().join("sex_aware.vcf.gz");
    run_globster(&[
        male_path.to_str().unwrap(),
        male2_path.to_str().unwrap(),
        female_path.to_str().unwrap(),
        "--sex-map",
        sex_path.to_str().unwrap(),
        "--par-bed",
        par_path.to_str().unwrap(),
        "--haploid-contigs",
        "chrM",
        "-o",
        out_vcf.to_str().unwrap(),
    ]);

    let (hdr, recs) = read_vcf_gz_records(&out_vcf)?;
    // chrX: 500000, 2781479, 2781480, 2781600, 2781927, 2781930; chrY: 10000500; chrM: 1000
    assert_eq!(recs.len(), 8);

    let sigs: Vec<_> = recs.iter().map(|r| record_signature(&hdr, r)).collect();
    assert_eq!(sigs[0].1, 500_000);
    assert_eq!(
        sigs[0].5,
        vec![Some("0/1".into()), Some("./.".into()), Some("0/0".into())]
    );
    assert_eq!(sigs[1].1, 2_781_479);
    assert_eq!(
        sigs[1].5,
        vec![Some("0/0".into()), Some("./.".into()), Some("0/1".into())]
    );
    assert_eq!(sigs[2].1, 2_781_480);
    assert_eq!(
        sigs[2].5,
        vec![Some("0".into()), None, Some("0/1".into())]
    );
    assert_eq!(sigs[3].1, 2_781_600);
    assert_eq!(
        sigs[3].5,
        vec![Some("0".into()), None, Some("0/1".into())]
    );
    assert_eq!(sigs[4].1, 2_781_927);
    assert_eq!(
        sigs[4].5,
        vec![Some("1".into()), None, Some("0/1".into())]
    );
    assert_eq!(sigs[5].1, 2_781_930);
    assert_eq!(
        sigs[5].5,
        vec![Some("0".into()), None, Some("0/1".into())]
    );
    assert_eq!(sigs[6].0, "chrY");
    assert_eq!(
        sigs[6].5,
        vec![Some("0".into()), Some("1".into()), None]
    );
    assert_eq!(sigs[7].0, "chrM");
    assert_eq!(
        sigs[7].5,
        vec![Some("1".into()), None, Some("1".into())]
    );

    // Check raw PL lines for ambiguous RefBlock (PL=0,0) and non-PAR RefBlock (PL=0,539)
    let mut raw_text = String::new();
    use std::io::Read as _;
    bgzf::io::Reader::new(File::open(&out_vcf)?).read_to_string(&mut raw_text)?;
    let data_lines: Vec<&str> = raw_text.lines().filter(|l| !l.starts_with('#')).collect();
    assert!(data_lines[3].contains("\t0:0:3:3:.:.:0,0:PASS\t"));
    assert!(data_lines[4].contains("\t1:52:28:.:0,28:1:52,0:PASS\t"));
    assert!(data_lines[5].contains("\t0:50:22:17:.:.:0,539:PASS\t"));

    // Verify a non-sex-aware male het (0/1 outside PAR) still exits non-zero
    let bad_male_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=156040895>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_1
chrX\t5000000\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,420,500,480,990
";
    write_indexed_gvcf_from_str(&bad_male_path, bad_male_vcf)?;
    let fail_out = dir.path().join("should_fail.vcf.gz");
    let status = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            bad_male_path.to_str().unwrap(),
            "--sex-map",
            sex_path.to_str().unwrap(),
            "--par-bed",
            par_path.to_str().unwrap(),
            "-o",
            fail_out.to_str().unwrap(),
        ])
        .output()?;
    assert!(!status.status.success());

    Ok(())
}

#[test]
fn test_cli_bcf_gt_above_62_alts() -> Result<()> {
    let dir = tempdir()?;
    let mut gvcf_paths = Vec::new();
    for i in 1..=65usize {
        let p = dir.path().join(format!("S{i:02}.g.vcf.gz"));
        let ins: String = std::iter::repeat_n('C', i).collect();
        let text = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{i:02}
chr1\t1000\t.\tA\tA{ins},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:500,0,480,550,520,990
"
        );
        write_indexed_gvcf_from_str(&p, &text)?;
        gvcf_paths.push(p);
    }

    let list_path = dir.path().join("gvcfs_65.txt");
    let list_body: String = gvcf_paths
        .iter()
        .map(|p| format!("{}\n", p.display()))
        .collect();
    fs::write(&list_path, list_body)?;

    let bcf_out = dir.path().join("cohort_65.bcf");
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "-o",
        bcf_out.to_str().unwrap(),
    ]);

    let (hdr, recs) = read_bcf_records(&bcf_out)?;
    assert_eq!(recs.len(), 1);
    assert_eq!(recs[0].alternate_bases().as_ref().len(), 65);
    let gts = record_gts(&hdr, &recs[0]);
    assert_eq!(gts.len(), 65);
    for (idx, gt) in gts.iter().enumerate() {
        let expected = format!("0/{}", idx + 1);
        assert_eq!(gt.as_deref(), Some(expected.as_str()), "sample {idx} GT mismatch");
    }

    Ok(())
}

#[test]
fn test_cli_pvcf_strategy1_strategy3_and_chained_updates() -> Result<()> {
    let dir = tempdir()?;
    let s1_path = dir.path().join("HG003.g.vcf.gz");
    let s2_path = dir.path().join("HG004.g.vcf.gz");
    let s3_path = dir.path().join("HG002.g.vcf.gz");
    let s4_path = dir.path().join("S4.g.vcf.gz");

    let ref32 = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let ref25 = "TTTACGTACGTACGTACGTACGTAC";

    let s1_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38882299\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38882300\t.\t{ref32}\tA,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:55:30:15,15,0:0.5,0:600,0,580,650,620,990
chr1\t38882301\t.\tN\t<*>\t0\t.\tEND=38882332\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:20:25:0,45,450
chr1\t38882333\t.\tT\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:28:14,14,0:0.5,0:500,0,480,550,520,990
chr1\t38882334\t.\tN\t<*>\t0\t.\tEND=38882999\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38883000\t.\tG\tC,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,420,500,480,990
chr1\t38883001\t.\tN\t<*>\t0\t.\tEND=38886000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
"
    );
    let s2_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG004
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38882330\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38882331\t.\t{ref25}\tT,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:58:32:16,16,0:0.5,0:650,0,620,700,680,990
chr1\t38882332\t.\tN\t<*>\t0\t.\tEND=38883999\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38884000\t.\tA\tG,<*>\t62.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:500,0,480,550,520,990
chr1\t38884001\t.\tN\t<*>\t0\t.\tEND=38886000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
"
    );
    let s3_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38882299\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38882300\t.\t{ref32}\tA,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:65:34:0,34,0:1,0:900,102,0,920,120,990
chr1\t38882301\t.\tN\t<*>\t0\t.\tEND=38882332\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:20:25:0,45,450
chr1\t38882333\t.\tT\tA,<*>\t88.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:62:32:0,32,0:1,0:880,96,0,900,110,990
chr1\t38882334\t.\tN\t<*>\t0\t.\tEND=38882999\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38883000\t.\tG\tT,<*>\t58.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:46:30:15,15,0:0.5,0:460,0,440,510,490,990
chr1\t38883001\t.\tN\t<*>\t0\t.\tEND=38886000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
"
    );
    let s4_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS4
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38884999\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38885000\t.\tC\tT,<*>\t64.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:520,0,500,560,540,990
chr1\t38885001\t.\tN\t<*>\t0\t.\tEND=38886000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
";

    write_indexed_gvcf_from_str(&s1_path, &s1_vcf)?;
    write_indexed_gvcf_from_str(&s2_path, &s2_vcf)?;
    write_indexed_gvcf_from_str(&s3_path, &s3_vcf)?;
    write_indexed_gvcf_from_str(&s4_path, s4_vcf)?;

    // Batch 4-sample reference
    let batch_out = dir.path().join("batch4.vcf.gz");
    run_globster(&[
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        s3_path.to_str().unwrap(),
        s4_path.to_str().unwrap(),
        "-o",
        batch_out.to_str().unwrap(),
    ]);

    // Base 2-sample cohort
    let step2_out = dir.path().join("step2.vcf.gz");
    run_globster(&[
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        "-o",
        step2_out.to_str().unwrap(),
    ]);

    // Strategy 1 chained: 2 -> 3 -> 4 (passing all existing + new gVCFs)
    let s1_step3 = dir.path().join("s1_step3.vcf.gz");
    run_globster(&[
        "--pVCF",
        step2_out.to_str().unwrap(),
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        s3_path.to_str().unwrap(),
        "-o",
        s1_step3.to_str().unwrap(),
    ]);
    let s1_step4 = dir.path().join("s1_step4.vcf.gz");
    run_globster(&[
        "--pVCF",
        s1_step3.to_str().unwrap(),
        s1_path.to_str().unwrap(),
        s2_path.to_str().unwrap(),
        s3_path.to_str().unwrap(),
        s4_path.to_str().unwrap(),
        "-o",
        s1_step4.to_str().unwrap(),
    ]);

    // Strategy 3 chained: 2 -> 3 -> 4 (passing only new gVCFs)
    let s3_step3 = dir.path().join("s3_step3.vcf.gz");
    run_globster(&[
        "--pVCF",
        step2_out.to_str().unwrap(),
        s3_path.to_str().unwrap(),
        "-o",
        s3_step3.to_str().unwrap(),
    ]);
    let s3_step4 = dir.path().join("s3_step4.vcf.gz");
    run_globster(&[
        "--pVCF",
        s3_step3.to_str().unwrap(),
        s4_path.to_str().unwrap(),
        "-o",
        s3_step4.to_str().unwrap(),
    ]);

    let (b_hdr, b_recs) = read_vcf_gz_records(&batch_out)?;
    let (s1_hdr, s1_recs) = read_vcf_gz_records(&s1_step4)?;
    let (s3_hdr, s3_recs) = read_vcf_gz_records(&s3_step4)?;

    let b_sigs: Vec<_> = b_recs.iter().map(|r| record_signature(&b_hdr, r)).collect();
    let s1_sigs: Vec<_> = s1_recs.iter().map(|r| record_signature(&s1_hdr, r)).collect();
    let s3_sigs: Vec<_> = s3_recs.iter().map(|r| record_signature(&s3_hdr, r)).collect();

    assert_eq!(b_sigs.len(), 6);
    assert_eq!(s1_sigs, b_sigs, "Strategy 1 chained 2->3->4 must match batch 100%");
    // Strategy 3 matches 100% on the first 5 sites (spanning deletions, multiallelic, clean),
    // and emits ./. for omitted existing samples at novel singleton pos=38885000.
    assert_eq!(s3_sigs[..5], b_sigs[..5]);
    assert_eq!(s3_sigs[5].1, 38_885_000);
    assert_eq!(
        s3_sigs[5].5,
        vec![
            Some("./.".into()),
            Some("./.".into()),
            Some("./.".into()),
            Some("0/1".into()),
        ]
    );

    Ok(())
}

#[test]
fn test_cli_long_read_med_dp_phasing_and_multiallelic_span_del() -> Result<()> {
    let dir = tempdir()?;
    let lr1_path = dir.path().join("LR1.g.vcf.gz");
    let lr2_path = dir.path().join("LR2.g.vcf.gz");

    // LR1 has:
    // - phased multiallelic 1|2 at 34856194 (allele 1 deletes 34856201, allele 2 does not), PS=34825202
    // - phased local het SNP 0|1 at 34856201 on the non-deleting haplotype, PS=34825202
    // - MED_DP RefBlocks (MIN_DP=12, MED_DP=31)
    let lr1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr25,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLR1
chr25\t34856000\t.\tN\t<*>\t0\t.\tEND=34856193\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:12:31:0,50,500
chr25\t34856194\t.\tAAAAAAAAC\tA,AAACAAAAAAAC,<*>\t91.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t1|2:48:33:6,11,15,0:0.333333,0.454545,0:72,36,66,30,0,58,990,990,990,990:34825202
chr25\t34856201\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:40:30:15,15,0:0.5,0:400,0,420,450,450,900:34825202
chr25\t34856203\t.\tN\t<*>\t0\t.\tEND=34856300\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:12:31:0,50,500
";
    let lr2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr25,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLR2
chr25\t34856000\t.\tN\t<*>\t0\t.\tEND=34856193\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:12:31:0,50,500
chr25\t34856194\t.\tN\t<*>\t0\t.\tEND=34856250\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:12:31:0,50,500
chr25\t34856251\t.\tT\tC,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t1|0:45:29:14,15,0:0.5172,0:450,0,430,500,480,990:34856251
";

    write_indexed_gvcf_from_str(&lr1_path, lr1_vcf)?;
    write_indexed_gvcf_from_str(&lr2_path, lr2_vcf)?;

    let vcf_out = dir.path().join("longread.vcf.gz");
    let bcf_out = dir.path().join("longread.bcf");
    run_globster(&[
        lr1_path.to_str().unwrap(),
        lr2_path.to_str().unwrap(),
        "-o",
        vcf_out.to_str().unwrap(),
    ]);
    run_globster(&[
        lr1_path.to_str().unwrap(),
        lr2_path.to_str().unwrap(),
        "-o",
        bcf_out.to_str().unwrap(),
    ]);

    let (v_hdr, v_recs) = read_vcf_gz_records(&vcf_out)?;
    let (b_hdr, b_recs) = read_bcf_records(&bcf_out)?;
    assert_eq!(v_recs.len(), 3);
    assert_eq!(b_recs.len(), 3);

    for (hdr, recs) in [(&v_hdr, &v_recs), (&b_hdr, &b_recs)] {
        let sig0 = record_signature(hdr, &recs[0]);
        let sig1 = record_signature(hdr, &recs[1]);
        let sig2 = record_signature(hdr, &recs[2]);
        assert_eq!(sig0.1, 34_856_194);
        assert_eq!(sig0.5, vec![Some("1|2".into()), Some("0/0".into())]);
        assert_eq!(sig1.1, 34_856_201);
        assert_eq!(sig1.3, vec!["G".to_string(), "*".to_string()]);
        // Phased multiallelic 1|2 spanning deletion + 0|1 SNP preserves phasing: 2|1 (*|G)
        assert_eq!(sig1.5, vec![Some("2|1".into()), Some("0/0".into())]);
        assert_eq!(sig2.1, 34_856_251);
        assert_eq!(sig2.5, vec![Some("0/0".into()), Some("1|0".into())]);
    }

    // Check raw VCF lines verify MED_DP -> FORMAT/DP=31, MIN_DP=12, and PS=34825202 preserved
    let mut raw_text = String::new();
    use std::io::Read as _;
    bgzf::io::Reader::new(File::open(&vcf_out)?).read_to_string(&mut raw_text)?;
    let data_lines: Vec<&str> = raw_text.lines().filter(|l| !l.starts_with('#')).collect();
    assert!(
        data_lines[0].contains("\t0/0:50:31:12:.:.:0,50,500,50,500,500:PASS:."),
        "expected MED_DP=31 -> DP and MIN_DP=12 on RefBlock in line 0:\n{}",
        data_lines[0]
    );
    assert!(
        data_lines[1].contains("2|1:") && data_lines[1].contains(":34825202\t"),
        "expected preserved PS=34825202 at compound-het site in line 1:\n{}",
        data_lines[1]
    );

    Ok(())
}

#[test]
fn test_cli_local_alleles_vcf45_pvcf_and_above_253_alts() -> Result<()> {
    use noodles::vcf::variant::record_buf::samples::sample::value::{
        Array as SampleArray, Value as SampleValue,
    };
    use std::io::Read as _;

    let dir = tempdir()?;
    let g1 = dir.path().join("SYNTH_1.g.vcf.gz");
    let g2 = dir.path().join("SYNTH_2.g.vcf.gz");
    let g3 = dir.path().join("SYNTH_3.g.vcf.gz");
    write_indexed_gvcf_from_str(&g1, SYNTH_1_GVCF)?;
    write_indexed_gvcf_from_str(&g2, SYNTH_2_GVCF)?;
    write_indexed_gvcf_from_str(&g3, SYNTH_3_GVCF)?;

    // 1. Batch merge with --local-alleles --info ALL to VCF.gz and BCF
    let vcf_out = dir.path().join("local_cohort.vcf.gz");
    let bcf_out = dir.path().join("local_cohort.bcf");
    run_globster(&[
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--local-alleles",
        "--info",
        "ALL",
        "-o",
        vcf_out.to_str().unwrap(),
    ]);
    run_globster(&[
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--local-alleles",
        "--info",
        "ALL",
        "-o",
        bcf_out.to_str().unwrap(),
    ]);

    let mut raw_vcf = String::new();
    bgzf::io::Reader::new(File::open(&vcf_out)?).read_to_string(&mut raw_vcf)?;
    assert!(raw_vcf.starts_with("##fileformat=VCFv4.5\n"));
    assert!(raw_vcf.contains(";local_alleles=true"));
    assert!(raw_vcf.contains("ID=LAD,Number=LR,"));
    assert!(raw_vcf.contains("ID=LVAF,Number=LA,"));
    assert!(raw_vcf.contains("ID=LPL,Number=LG,"));
    assert!(raw_vcf.contains("\tGT:GQ:DP:MIN_DP:LAA:LAD:LVAF:LPL:FT\t"));

    let (v_hdr, v_recs) = read_vcf_gz_records(&vcf_out)?;
    let (b_hdr, b_recs) = read_bcf_records(&bcf_out)?;
    assert_eq!(v_recs.len(), b_recs.len());
    for (vr, br) in v_recs.iter().zip(b_recs.iter()) {
        assert_eq!(record_signature(&v_hdr, vr), record_signature(&b_hdr, br));
    }

    // 2. --pVCF Strategy 1 and Strategy 3 incremental update parity with --local-alleles
    let base_bcf = dir.path().join("base_local.bcf");
    run_globster(&[
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        "--local-alleles",
        "--info",
        "ALL",
        "-o",
        base_bcf.to_str().unwrap(),
    ]);
    let s1_out = dir.path().join("pvcf_s1_local.vcf.gz");
    let s3_out = dir.path().join("pvcf_s3_local.vcf.gz");
    let g12 = format!(
        "{},{},{}",
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        g3.to_str().unwrap()
    );
    let _ = g12;
    let existing_list = dir.path().join("existing.txt");
    fs::write(
        &existing_list,
        format!("{}\n{}\n", g1.display(), g2.display()),
    )?;
    run_globster(&[
        "--pvcf",
        base_bcf.to_str().unwrap(),
        "--file-list",
        existing_list.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--local-alleles",
        "--info",
        "ALL",
        "-o",
        s1_out.to_str().unwrap(),
    ]);
    run_globster(&[
        "--pvcf",
        base_bcf.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--local-alleles",
        "--info",
        "ALL",
        "-o",
        s3_out.to_str().unwrap(),
    ]);
    let (s1_hdr, s1_recs) = read_vcf_gz_records(&s1_out)?;
    let (s3_hdr, s3_recs) = read_vcf_gz_records(&s3_out)?;
    assert_eq!(s1_recs.len(), v_recs.len());
    assert_eq!(s3_recs.len(), v_recs.len());
    for (i, ((vr, r1), r3)) in v_recs
        .iter()
        .zip(s1_recs.iter())
        .zip(s3_recs.iter())
        .enumerate()
    {
        let exp = record_signature(&v_hdr, vr);
        assert_eq!(exp, record_signature(&s1_hdr, r1));
        if i < 4 {
            assert_eq!(exp, record_signature(&s3_hdr, r3));
        } else {
            // Strategy 3 has no base record on chr2:500 so unrepresented samples become ./.
            assert_eq!(
                record_signature(&s3_hdr, r3),
                (
                    "chr2".into(),
                    500,
                    "T".into(),
                    vec!["C".into()],
                    vec!["PASS".into()],
                    vec![Some("./.".into()), Some("./.".into()), Some("1/1".into())],
                )
            );
        }
    }

    // 3. >253 ALT alleles at a single locus via CLI --local-alleles (260 samples, 260 distinct ALT alleles)
    let multi_dir = dir.path().join("alts260");
    fs::create_dir_all(&multi_dir)?;
    let mut list_contents = String::new();
    let num_alts = 260usize;
    let mut expected_alts: Vec<String> = Vec::with_capacity(num_alts);
    for i in 0..num_alts {
        let len = i + 2;
        let alt = format!("A{}", "C".repeat(len - 1));
        expected_alts.push(alt);
    }
    for (i, alt) in expected_alts.iter().enumerate() {
        let p = multi_dir.join(format!("A{i:03}.g.vcf.gz"));
        let gvcf = format!(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr1,length=10000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA{i:03}\n\
             chr1\t500\t.\tA\t{alt},<*>\t60\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,430,500,480,990\n"
        );
        write_indexed_gvcf_from_str(&p, &gvcf)?;
        list_contents.push_str(&format!("{}\n", p.display()));
    }
    let list_path = multi_dir.join("inputs.txt");
    fs::write(&list_path, list_contents)?;

    let out260_vcf = dir.path().join("alts260.vcf.gz");
    let out260_bcf = dir.path().join("alts260.bcf");
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "--local-alleles",
        "-o",
        out260_vcf.to_str().unwrap(),
    ]);
    run_globster(&[
        "-L",
        list_path.to_str().unwrap(),
        "--local-alleles",
        "-o",
        out260_bcf.to_str().unwrap(),
    ]);

    let (_h260v, r260v) = read_vcf_gz_records(&out260_vcf)?;
    let (_h260b, r260b) = read_bcf_records(&out260_bcf)?;
    for (label, recs) in [("vcf.gz", &r260v), ("bcf", &r260b)] {
        assert_eq!(recs.len(), 1, "{label}: expected 1 site");
        let rec = &recs[0];
        assert_eq!(rec.alternate_bases().as_ref().len(), num_alts, "{label}: 260 ALTs");

        // Check sample carrying allele 255 and sample carrying allele 260 (ordered by canonical alt order)
        let alt_vec: Vec<String> = rec
            .alternate_bases()
            .as_ref()
            .iter()
            .map(|a| a.as_deref().unwrap_or(".").to_string())
            .collect();
        for check_sample in [254usize, 259usize] {
            let expected_idx = alt_vec
                .iter()
                .position(|a| a == &expected_alts[check_sample])
                .unwrap()
                + 1;
            let sample = rec.samples().values().nth(check_sample).unwrap();
            let gt = match sample.get("GT").unwrap().unwrap() {
                SampleValue::Genotype(g) => g.as_ref().to_vec(),
                other => panic!("{label}: unexpected GT {other:?}"),
            };
            assert_eq!(gt[0].position(), Some(0));
            assert_eq!(gt[1].position(), Some(expected_idx));
            let laa = match sample.get("LAA").unwrap().unwrap() {
                SampleValue::Integer(v) => vec![*v],
                SampleValue::Array(SampleArray::Integer(vs)) => {
                    vs.iter().flatten().copied().collect()
                }
                other => panic!("{label}: unexpected LAA {other:?}"),
            };
            assert_eq!(laa, vec![expected_idx as i32]);
        }
    }

    // Optional bcftools validation if installed in PATH (validates VCFv4.5 + Number=LA/LR/LG via htslib)
    if let Ok(status_check) = Command::new("bcftools").arg("--version").output()
        && status_check.status.success()
    {
        for p in [&vcf_out, &bcf_out, &out260_vcf, &out260_bcf] {
            let out = Command::new("bcftools")
                .args(["view", "-H", p.to_str().unwrap()])
                .output()?;
            assert!(
                out.status.success(),
                "bcftools view failed on {}: {}",
                p.display(),
                String::from_utf8_lossy(&out.stderr)
            );
            assert!(
                out.stderr.is_empty(),
                "bcftools view emitted stderr on {}: {}",
                p.display(),
                String::from_utf8_lossy(&out.stderr)
            );
        }
    }

    Ok(())
}

#[test]
fn test_cli_store_lossless_replacement_and_pvcf_incremental_append() -> Result<()> {
    let dir = tempdir()?;
    let s1 = dir.path().join("S1.g.vcf.gz");
    let s2 = dir.path().join("S2.g.vcf.gz");
    let s3 = dir.path().join("S3.g.vcf.gz");
    let s4 = dir.path().join("S4.g.vcf.gz");

    let s1_txt = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.10.0
##contig=<ID=chr1,length=300000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:30:0,40,600
chr1\t1000\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990
chr1\t1001\t.\tC\t<*>\t0\t.\tEND=150000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:38:22:28:0,38,480
";
    let s2_txt = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.10.0
##contig=<ID=chr1,length=300000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:28:30:0,42,610
chr1\t1000\t.\tA\t<*>\t0\t.\tEND=2500\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:35:20:24:0,35,450
chr1\t2501\t.\tACGT\tA,<*>\t62.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:620,0,590,650,630,990
chr1\t2505\t.\tT\t<*>\t0\t.\tEND=150000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:27:0,40,500
";
    let s3_txt = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.10.0
##contig=<ID=chr1,length=300000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=2502\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:26:0,40,500
chr1\t2503\t.\tG\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:24:12,12,0:0.5,0:450,0,420,500,480,990
chr1\t2504\t.\tT\t<*>\t0\t.\tEND=150000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:41:24:25:0,41,510
";
    let s4_txt = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.10.0
##contig=<ID=chr1,length=300000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS4
chr1\t1\t.\tN\t<*>\t0\t.\tEND=120000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:39:22:24:0,39,490
chr1\t120001\t.\tG\tA,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:700,120,0,720,140,990
chr1\t120002\t.\tT\t<*>\t0\t.\tEND=150000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:39:22:24:0,39,490
";

    write_indexed_gvcf_from_str(&s1, s1_txt)?;
    write_indexed_gvcf_from_str(&s2, s2_txt)?;
    write_indexed_gvcf_from_str(&s3, s3_txt)?;
    write_indexed_gvcf_from_str(&s4, s4_txt)?;

    // 1. Fresh 4-sample merge + write single-file .glst store
    let fresh4_bcf = dir.path().join("fresh4.bcf");
    let store4_file = dir.path().join("store4.glst");
    run_globster(&[
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        s3.to_str().unwrap(),
        s4.to_str().unwrap(),
        "--store-batch-size",
        "2",
        "--write-store",
        store4_file.to_str().unwrap(),
        "-o",
        fresh4_bcf.to_str().unwrap(),
    ]);
    assert!(store4_file.is_file());
    let store4_bytes = fs::read(&store4_file)?;
    assert_eq!(&store4_bytes[..16], b"GLST:ornatus\0\0\0\0");
    assert_eq!(&store4_bytes[store4_bytes.len() - 8..], b"ornatus!");

    // 2. Delete raw gVCFs for S1..S4 and re-merge purely from --store
    for p in [&s1, &s2, &s3, &s4] {
        fs::remove_file(p)?;
        let csi = std::path::PathBuf::from(format!("{}.csi", p.display()));
        if csi.exists() {
            fs::remove_file(csi)?;
        }
    }
    let from_store4_bcf = dir.path().join("from_store4.bcf");
    run_globster(&[
        "--store",
        store4_file.to_str().unwrap(),
        "-o",
        from_store4_bcf.to_str().unwrap(),
    ]);
    let (h_fresh, r_fresh) = read_bcf_records(&fresh4_bcf)?;
    let (h_store, r_store) = read_bcf_records(&from_store4_bcf)?;
    assert_eq!(h_fresh.sample_names(), h_store.sample_names());
    assert_eq!(
        r_fresh
            .iter()
            .map(|r| record_signature(&h_fresh, r))
            .collect::<Vec<_>>(),
        r_store
            .iter()
            .map(|r| record_signature(&h_store, r))
            .collect::<Vec<_>>()
    );

    // 3. Chained incremental 2 -> 2+1 (in-place append) -> 3+1 (in-place append) using --pvcf + --store
    let s1_b = dir.path().join("S1_b.g.vcf.gz");
    let s2_b = dir.path().join("S2_b.g.vcf.gz");
    let s3_b = dir.path().join("S3_b.g.vcf.gz");
    let s4_b = dir.path().join("S4_b.g.vcf.gz");
    write_indexed_gvcf_from_str(&s1_b, s1_txt)?;
    write_indexed_gvcf_from_str(&s2_b, s2_txt)?;
    write_indexed_gvcf_from_str(&s3_b, s3_txt)?;
    write_indexed_gvcf_from_str(&s4_b, s4_txt)?;

    let base2_bcf = dir.path().join("base2.bcf");
    let base2_store = dir.path().join("base2.glst");
    let inc_store = dir.path().join("inc.glst");
    run_globster(&[
        s1_b.to_str().unwrap(),
        s2_b.to_str().unwrap(),
        "--store-batch-size",
        "2",
        "--write-store",
        inc_store.to_str().unwrap(),
        "-o",
        base2_bcf.to_str().unwrap(),
    ]);
    fs::copy(&inc_store, &base2_store)?;
    // Delete S1_b and S2_b so incremental updates MUST read them via --store!
    fs::remove_file(&s1_b)?;
    fs::remove_file(&s2_b)?;

    let inc3_bcf = dir.path().join("inc3.bcf");
    run_globster(&[
        "--pvcf",
        base2_bcf.to_str().unwrap(),
        "--store",
        inc_store.to_str().unwrap(),
        "--write-store",
        inc_store.to_str().unwrap(),
        s3_b.to_str().unwrap(),
        "-o",
        inc3_bcf.to_str().unwrap(),
    ]);

    // 4. Separate output DB copy-to-new-file updates (without --pvcf AND with --pvcf)
    let updated3_bcf = dir.path().join("updated3.bcf");
    let updated3_store = dir.path().join("updated3.glst");
    run_globster(&[
        "--store",
        base2_store.to_str().unwrap(),
        "--write-store",
        updated3_store.to_str().unwrap(),
        s3_b.to_str().unwrap(),
        "-o",
        updated3_bcf.to_str().unwrap(),
    ]);
    fs::remove_file(&s3_b)?;

    let updated4_bcf = dir.path().join("updated4.bcf");
    let updated4_store = dir.path().join("updated4.glst");
    run_globster(&[
        "--pvcf",
        updated3_bcf.to_str().unwrap(),
        "--store",
        updated3_store.to_str().unwrap(),
        "--write-store",
        updated4_store.to_str().unwrap(),
        s4_b.to_str().unwrap(),
        "-o",
        updated4_bcf.to_str().unwrap(),
    ]);

    let inc4_bcf = dir.path().join("inc4.bcf");
    run_globster(&[
        "--pvcf",
        inc3_bcf.to_str().unwrap(),
        "--store",
        inc_store.to_str().unwrap(),
        "--write-store",
        inc_store.to_str().unwrap(),
        s4_b.to_str().unwrap(),
        "-o",
        inc4_bcf.to_str().unwrap(),
    ]);
    fs::remove_file(&s4_b)?;

    // base2.glst stayed at 2 samples; updated4.glst is a single file with all 4 samples
    assert_eq!(
        globster::store::StoreReader::open(&base2_store)?.num_samples(),
        2
    );
    assert_eq!(
        globster::store::StoreReader::open(&updated4_store)?.num_samples(),
        4
    );
    let from_updated4_bcf = dir.path().join("from_updated4.bcf");
    run_globster(&[
        "--store",
        updated4_store.to_str().unwrap(),
        "-o",
        from_updated4_bcf.to_str().unwrap(),
    ]);

    let (h_inc4, r_inc4) = read_bcf_records(&inc4_bcf)?;
    let (h_upd4, r_upd4) = read_bcf_records(&updated4_bcf)?;
    let (h_from_upd4, r_from_upd4) = read_bcf_records(&from_updated4_bcf)?;
    assert_eq!(h_fresh.sample_names(), h_inc4.sample_names());
    assert_eq!(h_fresh.sample_names(), h_upd4.sample_names());
    assert_eq!(h_fresh.sample_names(), h_from_upd4.sample_names());
    let fresh_sigs: Vec<_> = r_fresh
        .iter()
        .map(|r| record_signature(&h_fresh, r))
        .collect();
    assert_eq!(
        fresh_sigs,
        r_inc4
            .iter()
            .map(|r| record_signature(&h_inc4, r))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        fresh_sigs,
        r_upd4
            .iter()
            .map(|r| record_signature(&h_upd4, r))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        fresh_sigs,
        r_from_upd4
            .iter()
            .map(|r| record_signature(&h_from_upd4, r))
            .collect::<Vec<_>>()
    );
    let fresh_gts: Vec<_> = r_fresh.iter().map(|r| record_gts(&h_fresh, r)).collect();
    let inc4_gts: Vec<_> = r_inc4.iter().map(|r| record_gts(&h_inc4, r)).collect();
    let from_upd4_gts: Vec<_> = r_from_upd4
        .iter()
        .map(|r| record_gts(&h_from_upd4, r))
        .collect();
    assert_eq!(fresh_gts, inc4_gts);
    assert_eq!(fresh_gts, from_upd4_gts);

    // 5. Using --write-store together with --regions/-r must be rejected cleanly across all modes.
    let s5 = dir.path().join("S5.g.vcf.gz");
    write_indexed_gvcf_from_str(&s5, s4_txt)?;
    let bad_region_store = dir.path().join("bad_region.glst");
    let bad_out = dir.path().join("bad_region.bcf");
    for bad_args in [
        vec![
            s5.to_str().unwrap(),
            "--write-store",
            bad_region_store.to_str().unwrap(),
            "-r",
            "chr25:1-200",
            "-o",
            bad_out.to_str().unwrap(),
        ],
        vec![
            "--store",
            inc_store.to_str().unwrap(),
            "--write-store",
            bad_region_store.to_str().unwrap(),
            "-r",
            "chr25:1-200",
            s5.to_str().unwrap(),
            "-o",
            bad_out.to_str().unwrap(),
        ],
        vec![
            "--pvcf",
            inc4_bcf.to_str().unwrap(),
            "--write-store",
            inc_store.to_str().unwrap(),
            "-r",
            "chr25:1-200",
            s5.to_str().unwrap(),
            "-o",
            bad_out.to_str().unwrap(),
        ],
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_globster"))
            .args(&bad_args)
            .output()?;
        assert!(
            !output.status.success(),
            "expected failure for --write-store + -r with {:?}",
            bad_args
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains("--write-store") && stderr.contains("--regions"),
            "unexpected stderr for {bad_args:?}: {stderr}"
        );
    }

    Ok(())
}

#[test]
fn test_cli_window_boundary_warnings_stderr() -> Result<()> {
    let dir = tempdir()?;
    let hdr = |sample: &str| {
        format!(
            concat!(
                "##fileformat=VCFv4.2\n",
                "##contig=<ID=chr1,length=2000>\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n",
            ),
            sample = sample,
        )
    };
    let s0_path = dir.path().join("S0.g.vcf.gz");
    let s1_path = dir.path().join("S1.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s0_path,
        &format!(
            "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=494\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600\n\
chr1\t495\t.\tACGTACGTACGTACGT\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1,0:900,90,0,900,90,990\n\
chr1\t511\t.\tA\t<*>\t0\t.\tEND=599\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600\n\
chr1\t600\t.\tC\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n\
chr1\t601\t.\tA\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600\n",
            hdr = hdr("S0")
        ),
    )?;
    write_indexed_gvcf_from_str(
        &s1_path,
        &format!(
            "{hdr}chr1\t1\t.\tA\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600\n",
            hdr = hdr("S1")
        ),
    )?;

    // 1a. Normal whole-contig merge (no -r, no --verbose) suppresses right-clamp stderr noise.
    let out_quiet_whole = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--window-size",
            "500",
            "-o",
            dir.path().join("right_quiet.bcf").to_str().unwrap(),
            s0_path.to_str().unwrap(),
            s1_path.to_str().unwrap(),
        ])
        .output()?;
    assert!(
        out_quiet_whole.status.success(),
        "{}",
        String::from_utf8_lossy(&out_quiet_whole.stderr)
    );
    let quiet_whole_stderr = String::from_utf8_lossy(&out_quiet_whole.stderr);
    assert!(
        !quiet_whole_stderr.contains("[globster] Warning:"),
        "expected no boundary warnings on quiet whole-contig merge, got: {quiet_whole_stderr}"
    );

    // 1b. Whole-contig merge with --verbose prints the right-clamp summary warning on stderr.
    let out_verbose_whole = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--verbose",
            "--window-size",
            "500",
            "-o",
            dir.path().join("right_verbose.bcf").to_str().unwrap(),
            s0_path.to_str().unwrap(),
            s1_path.to_str().unwrap(),
        ])
        .output()?;
    assert!(
        out_verbose_whole.status.success(),
        "{}",
        String::from_utf8_lossy(&out_verbose_whole.stderr)
    );
    let verbose_whole_stderr = String::from_utf8_lossy(&out_verbose_whole.stderr);
    assert!(
        verbose_whole_stderr.contains("[globster] Warning: 1 emitted site(s) extended past a window_end boundary")
            && verbose_whole_stderr.contains("chr1:495-510 past window_end 500"),
        "expected right-clamp warning on --verbose whole-contig merge, got: {verbose_whole_stderr}"
    );
    assert!(
        !verbose_whole_stderr.contains("upstream multi-base variant"),
        "unexpected left-omitted warning on whole-contig merge: {verbose_whole_stderr}"
    );

    // 1c. Targeted -r merge (without --verbose) prints the right-clamp summary warning on stderr.
    let out_right_target = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--window-size",
            "500",
            "-r",
            "chr1:480-1020",
            "-o",
            dir.path().join("right_target.bcf").to_str().unwrap(),
            s0_path.to_str().unwrap(),
            s1_path.to_str().unwrap(),
        ])
        .output()?;
    assert!(
        out_right_target.status.success(),
        "{}",
        String::from_utf8_lossy(&out_right_target.stderr)
    );
    let right_target_stderr = String::from_utf8_lossy(&out_right_target.stderr);
    assert!(
        right_target_stderr.contains("[globster] Warning: 1 emitted site(s) extended past a window_end boundary")
            && right_target_stderr.contains("chr1:495-510 past window_end 500"),
        "expected right-clamp warning on targeted -r merge, got: {right_target_stderr}"
    );

    // 2a. Left-omitted deletion on -r chr1:501-1000 emits left-omitted summary warning with '*' clause.
    let out_left = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--window-size",
            "500",
            "-r",
            "chr1:501-1000",
            "-o",
            dir.path().join("left.bcf").to_str().unwrap(),
            s0_path.to_str().unwrap(),
            s1_path.to_str().unwrap(),
        ])
        .output()?;
    assert!(out_left.status.success(), "{}", String::from_utf8_lossy(&out_left.stderr));
    let left_stderr = String::from_utf8_lossy(&out_left.stderr);
    assert!(
        left_stderr.contains("[globster] Warning: 1 upstream multi-base variant(s) overlapped a target region")
            && left_stderr.contains("chr1:495-510 before window_start 501")
            && left_stderr.contains("downstream spanning '*' alleles were still applied"),
        "expected left-omitted warning with '*' clause on stderr, got: {left_stderr}"
    );
    assert!(
        !left_stderr.contains("window_end boundary"),
        "unexpected right-clamp warning on -r chr1:501-1000: {left_stderr}"
    );

    // 2b. With --no-spanning-deletions, the left-omitted warning omits the spanning '*' clause.
    let out_left_no_star = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--window-size",
            "500",
            "--no-spanning-deletions",
            "-r",
            "chr1:501-1000",
            "-o",
            dir.path().join("left_no_star.bcf").to_str().unwrap(),
            s0_path.to_str().unwrap(),
            s1_path.to_str().unwrap(),
        ])
        .output()?;
    assert!(
        out_left_no_star.status.success(),
        "{}",
        String::from_utf8_lossy(&out_left_no_star.stderr)
    );
    let left_no_star_stderr = String::from_utf8_lossy(&out_left_no_star.stderr);
    assert!(
        left_no_star_stderr.contains("[globster] Warning: 1 upstream multi-base variant(s) overlapped a target region")
            && left_no_star_stderr.contains("chr1:495-510 before window_start 501")
            && !left_no_star_stderr.contains("spanning '*' alleles"),
        "expected left-omitted warning without '*' clause on stderr, got: {left_no_star_stderr}"
    );

    // 3. Clean targeted merge without boundary crossings produces no boundary warnings on stderr.
    let out_clean = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--window-size",
            "1000",
            "-r",
            "chr1:480-1000",
            "-o",
            dir.path().join("clean.bcf").to_str().unwrap(),
            s0_path.to_str().unwrap(),
            s1_path.to_str().unwrap(),
        ])
        .output()?;
    assert!(out_clean.status.success(), "{}", String::from_utf8_lossy(&out_clean.stderr));
    let clean_stderr = String::from_utf8_lossy(&out_clean.stderr);
    assert!(
        !clean_stderr.contains("[globster] Warning:"),
        "expected no warnings on clean targeted merge, got: {clean_stderr}"
    );

    Ok(())
}

#[test]
fn test_cli_write_store_whole_contig_regions() -> Result<()> {
    let dir = tempdir()?;
    let p = |path: &std::path::Path| path.to_str().unwrap().to_string();
    let make_gvcf = |sample: &str, c1_alt: &str, c2_alt: &str, c3_alt: &str| {
        format!(
            concat!(
                "##fileformat=VCFv4.2\n",
                "##DeepVariant_version=1.10.0\n",
                "##contig=<ID=chr1,length=2000>\n",
                "##contig=<ID=chr2,length=2000>\n",
                "##contig=<ID=chr3,length=2000>\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n",
                "chr1\t1\t.\tA\t<*>\t0\t.\tEND=99\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\n",
                "{c1_alt}",
                "chr1\t101\t.\tC\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\n",
                "chr2\t1\t.\tA\t<*>\t0\t.\tEND=499\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:26:30:0,42,610\n",
                "{c2_alt}",
                "chr2\t501\t.\tG\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:26:30:0,42,610\n",
                "chr3\t1\t.\tT\t<*>\t0\t.\tEND=799\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:38:22:25:0,38,550\n",
                "{c3_alt}",
                "chr3\t801\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:38:22:25:0,38,550\n",
            ),
            sample = sample,
            c1_alt = c1_alt,
            c2_alt = c2_alt,
            c3_alt = c3_alt,
        )
    };
    let s1 = dir.path().join("S1.g.vcf.gz");
    let s2 = dir.path().join("S2.g.vcf.gz");
    let s3 = dir.path().join("S3.g.vcf.gz");
    let s4 = dir.path().join("S4.g.vcf.gz");
    let s5 = dir.path().join("S5.g.vcf.gz");
    let r1 = "chr1\t100\t.\tA\t<*>\t0\t.\tEND=100\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\n";
    let r2 = "chr2\t500\t.\tC\t<*>\t0\t.\tEND=500\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:26:30:0,42,610\n";
    let r3 = "chr3\t800\t.\tG\t<*>\t0\t.\tEND=800\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:38:22:25:0,38,550\n";
    write_indexed_gvcf_from_str(
        &s1,
        &make_gvcf(
            "S1",
            "chr1\t100\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,520,510,990\n",
            "chr2\t500\t.\tC\tT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990\n",
            r3,
        ),
    )?;
    write_indexed_gvcf_from_str(
        &s2,
        &make_gvcf(
            "S2",
            r1,
            r2,
            "chr3\t800\t.\tG\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1,0:600,90,0,620,110,990\n",
        ),
    )?;
    write_indexed_gvcf_from_str(
        &s3,
        &make_gvcf(
            "S3",
            "chr1\t100\t.\tA\tC,<*>\t48.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:44:28:14,14,0:0.5,0:480,0,460,500,490,990\n",
            "chr2\t500\t.\tC\tA,<*>\t62.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:34:17,17,0:0.5,0:620,0,590,650,630,990\n",
            r3,
        ),
    )?;
    write_indexed_gvcf_from_str(
        &s4,
        &make_gvcf(
            "S4",
            r1,
            "chr2\t500\t.\tC\tT,<*>\t66.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:55:36:0,36,0:1,0:660,108,0,690,130,990\n",
            "chr3\t800\t.\tG\tT,<*>\t52.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:46:30:15,15,0:0.5,0:520,0,500,540,520,990\n",
        ),
    )?;
    write_indexed_gvcf_from_str(&s5, &make_gvcf("S5", r1, r2, r3))?;

    let (s1s, s2s, s3s, s4s, s5s) = (p(&s1), p(&s2), p(&s3), p(&s4), p(&s5));
    let assert_bcf_eq = |a: &std::path::Path, b: &std::path::Path| -> Result<()> {
        let (ha, ra) = read_bcf_records(a)?;
        let (hb, rb) = read_bcf_records(b)?;
        assert_eq!(ha.sample_names(), hb.sample_names());
        assert_eq!(
            ra.iter().map(|r| record_signature(&ha, r)).collect::<Vec<_>>(),
            rb.iter().map(|r| record_signature(&hb, r)).collect::<Vec<_>>()
        );
        assert_eq!(
            ra.iter().map(|r| record_gts(&ha, r)).collect::<Vec<_>>(),
            rb.iter().map(|r| record_gts(&hb, r)).collect::<Vec<_>>()
        );
        Ok(())
    };
    let store_contigs = |path: &std::path::Path| -> Result<Vec<String>> {
        Ok(globster::store::StoreReader::open(path)?
            .contigs()
            .iter()
            .map(|c| c.name.clone())
            .collect())
    };

    // 1. Fresh `-r chr2 --write-store` (and full-contig `-R` BED), re-merge, `--write-gvcfs`
    //    round-trip, and 0-new-sample copy-append.
    let fresh2_chr2 = dir.path().join("fresh2_chr2.bcf");
    let chr2_store = dir.path().join("chr2.glst");
    let chr2_bcf = dir.path().join("chr2_from_write.bcf");
    run_globster(&[&s1s, &s2s, "-r", "chr2", "-o", &p(&fresh2_chr2)]);
    run_globster(&[
        &s1s, &s2s, "-r", "chr2", "--store-batch-size", "2", "--write-store", &p(&chr2_store), "-o", &p(&chr2_bcf),
    ]);
    assert_bcf_eq(&fresh2_chr2, &chr2_bcf)?;

    let reader2 = globster::store::StoreReader::open(&chr2_store)?;
    assert_eq!(
        reader2.contigs().iter().map(|c| (c.id, c.name.as_str(), c.length)).collect::<Vec<_>>(),
        vec![(0, "chr2", Some(2000))]
    );
    assert!(reader2.has_contig_data("chr2") && !reader2.has_contig_data("chr1"));
    drop(reader2);

    let remerge2 = dir.path().join("remerge2_chr2.bcf");
    run_globster(&["--store", &p(&chr2_store), "-o", &p(&remerge2)]);
    assert_bcf_eq(&fresh2_chr2, &remerge2)?;

    let exported_dir = dir.path().join("exported_chr2");
    let exported_remerge = dir.path().join("exported_remerge2.bcf");
    run_globster(&["--store", &p(&chr2_store), "--write-gvcfs", &p(&exported_dir)]);
    run_globster(&[
        &p(&exported_dir.join("S1.g.vcf.gz")),
        &p(&exported_dir.join("S2.g.vcf.gz")),
        "-o",
        &p(&exported_remerge),
    ]);
    assert_bcf_eq(&fresh2_chr2, &exported_remerge)?;

    let chr2_copy0 = dir.path().join("chr2_copy0.glst");
    let chr2_copy0_bcf = dir.path().join("chr2_copy0.bcf");
    run_globster(&[
        "--store", &p(&chr2_store), "--write-store", &p(&chr2_copy0), "-r", "chr2", "-o", &p(&chr2_copy0_bcf),
    ]);
    assert_bcf_eq(&fresh2_chr2, &chr2_copy0_bcf)?;
    assert_eq!(globster::store::StoreReader::open(&chr2_copy0)?.num_samples(), 2);

    let bed_path = dir.path().join("chr2.bed");
    fs::write(&bed_path, "chr2\t0\t2000\n")?;
    let bed_bcf = dir.path().join("chr2_bed.bcf");
    run_globster(&[
        &s1s, &s2s, "-R", &p(&bed_path), "--write-store", &p(&dir.path().join("chr2_bed.glst")), "-o", &p(&bed_bcf),
    ]);
    assert_bcf_eq(&fresh2_chr2, &bed_bcf)?;

    // 2. Append S3/S4 (whole-genome gVCFs) via `--store` (copy + in-place) and `--pvcf`
    //    (copy, in-place, and standalone) with `-r chr2`.
    let fresh4_chr2 = dir.path().join("fresh4_chr2.bcf");
    run_globster(&[&s1s, &s2s, &s3s, &s4s, "-r", "chr2", "-o", &p(&fresh4_chr2)]);

    let chr2_v3_copy = dir.path().join("chr2_v3_copy.glst");
    let chr2_v3_bcf = dir.path().join("chr2_v3.bcf");
    let chr2_v4_bcf = dir.path().join("chr2_v4_pvcf.bcf");
    let chr2_v4_copy = dir.path().join("chr2_v4_copy.glst");
    run_globster(&[
        "--store", &p(&chr2_store), "--write-store", &p(&chr2_v3_copy), "-r", "chr2", &s3s, "-o", &p(&chr2_v3_bcf),
    ]);
    run_globster(&[
        "--store", &p(&chr2_store), "--write-store", &p(&chr2_store), "-r", "chr2", &s3s, "-o", &p(&dir.path().join("chr2_v3_inplace.bcf")),
    ]);
    run_globster(&[
        "--pvcf", &p(&chr2_v3_bcf), "--store", &p(&chr2_v3_copy), "--write-store", &p(&chr2_v4_copy), "-r", "chr2", &s4s, "-o", &p(&chr2_v4_bcf),
    ]);
    run_globster(&[
        "--pvcf", &p(&chr2_v3_bcf), "--store", &p(&chr2_store), "--write-store", &p(&chr2_store), "-r", "chr2", &s4s, "-o", &p(&dir.path().join("chr2_v4_inplace.bcf")),
    ]);
    assert_bcf_eq(&fresh4_chr2, &chr2_v4_bcf)?;
    for (idx, st) in [&chr2_store, &chr2_v4_copy].iter().enumerate() {
        let out = dir.path().join(format!("remerge4_{idx}.bcf"));
        run_globster(&["--store", &p(st), "-o", &p(&out)]);
        assert_bcf_eq(&fresh4_chr2, &out)?;
    }

    let standalone_store = dir.path().join("pvcf_standalone_chr2.glst");
    let standalone3 = dir.path().join("pvcf_standalone3.bcf");
    run_globster(&[
        "--pvcf", &p(&fresh2_chr2), "--write-store", &p(&standalone_store), "-r", "chr2", &s3s, "-o", &p(&standalone3),
    ]);
    run_globster(&[
        "--pvcf", &p(&standalone3), "--write-store", &p(&standalone_store), "-r", "chr2", &s4s, "-o", &p(&dir.path().join("pvcf_standalone4.bcf")),
    ]);
    let standalone_reader = globster::store::StoreReader::open(&standalone_store)?;
    assert_eq!(standalone_reader.sample_names(), &["S3", "S4"]);
    assert_eq!(store_contigs(&standalone_store)?, vec!["chr2"]);
    drop(standalone_reader);

    // 3. Whole-genome `.glst` subsetted to a per-contig `.glst` (0 new samples and +S3/S4 with
    //    `--store-external-index`), multi-contig reversed-order `-r chr3,chr1` -> `-r chr1,chr3`,
    //    and empty declared contig (`chrY`) -> append with larger contig length (3000 > 1000).
    let wg_store = dir.path().join("wg.glst");
    run_globster(&[&s1s, &s2s, "--write-store", &p(&wg_store), "-o", &p(&dir.path().join("wg.bcf"))]);

    let sub_chr2_0 = dir.path().join("wg_sub_chr2_0new.glst");
    let sub_chr2_0_bcf = dir.path().join("wg_sub_chr2_0new.bcf");
    run_globster(&[
        "--store", &p(&wg_store), "--write-store", &p(&sub_chr2_0), "-r", "chr2", "-o", &p(&sub_chr2_0_bcf),
    ]);
    assert_bcf_eq(&fresh2_chr2, &sub_chr2_0_bcf)?;
    assert_eq!(store_contigs(&sub_chr2_0)?, vec!["chr2"]);

    let sub_chr2_store = dir.path().join("wg_sub_chr2.glst");
    let sub_chr2_bcf = dir.path().join("wg_sub_chr2.bcf");
    run_globster(&[
        "--store", &p(&wg_store), "--write-store", &p(&sub_chr2_store), "-r", "chr2", "--store-external-index", &s3s, &s4s, "-o", &p(&sub_chr2_bcf),
    ]);
    assert_bcf_eq(&fresh4_chr2, &sub_chr2_bcf)?;
    assert!(globster::store::external_index_path(&sub_chr2_store).is_file());
    assert_eq!(store_contigs(&sub_chr2_store)?, vec!["chr2"]);
    assert_eq!(globster::store::StoreReader::open(&sub_chr2_store)?.num_samples(), 4);

    let multi_store = dir.path().join("chr1_chr3.glst");
    let multi3_bcf = dir.path().join("multi3.bcf");
    let fresh3_multi = dir.path().join("fresh3_multi.bcf");
    run_globster(&[&s1s, &s2s, "-r", "chr3,chr1", "--write-store", &p(&multi_store), "-o", &p(&dir.path().join("multi2.bcf"))]);
    run_globster(&["--store", &p(&multi_store), "--write-store", &p(&multi_store), "-r", "chr1,chr3", &s3s, "-o", &p(&multi3_bcf)]);
    run_globster(&[&s1s, &s2s, &s3s, "-r", "chr1,chr3", "-o", &p(&fresh3_multi)]);
    assert_bcf_eq(&fresh3_multi, &multi3_bcf)?;

    let s_empty_y = dir.path().join("S_empty_y.g.vcf.gz");
    let s_with_y_long = dir.path().join("S_with_y_long.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s_empty_y,
        "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=2000>\n##contig=<ID=chrY,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_empty_y\nchr2\t1\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\n",
    )?;
    write_indexed_gvcf_from_str(
        &s_with_y_long,
        "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=2000>\n##contig=<ID=chrY,length=3000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_with_y_long\nchr2\t1\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\nchrY\t1\t.\tA\t<*>\t0\t.\tEND=2499\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\nchrY\t2500\t.\tG\tT,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1,0:600,90,0,620,110,990\nchrY\t2501\t.\tC\t<*>\t0\t.\tEND=3000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:25:28:0,40,600\n",
    )?;
    let chry_store = dir.path().join("chrY.glst");
    let chry_remerge = dir.path().join("chrY_remerge.bcf");
    run_globster(&[&p(&s_empty_y), "-r", "chrY", "--write-store", &p(&chry_store), "-o", &p(&dir.path().join("chrY_empty.bcf"))]);
    run_globster(&["--store", &p(&chry_store), "--write-store", &p(&chry_store), "-r", "chrY", &p(&s_with_y_long), "-o", &p(&dir.path().join("chrY_appended.bcf"))]);
    assert_eq!(globster::store::StoreReader::open(&chry_store)?.contigs()[0].length, Some(3000));
    run_globster(&["--store", &p(&chry_store), "-o", &p(&chry_remerge)]);
    let (_, chry_recs) = read_bcf_records(&chry_remerge)?;
    assert_eq!(chry_recs.len(), 1);
    assert_eq!(usize::from(chry_recs[0].variant_start().unwrap()), 2500);

    // 3b. Passing a per-chromosome `--store` (`chr2.glst`) alongside a whole-genome `--pvcf`
    //     without `--write-store` must fall back to pVCF synthesis on contigs absent from the
    //     store (`chr1`, `chr3`) instead of erasing existing genotypes to `./.`.
    let wg_bcf = dir.path().join("wg.bcf");
    let wg_pvcf_nostore = dir.path().join("wg_pvcf_nostore.bcf");
    let wg_pvcf_chr2store = dir.path().join("wg_pvcf_chr2store.bcf");
    run_globster(&["--pvcf", &p(&wg_bcf), &s3s, "-o", &p(&wg_pvcf_nostore)]);
    run_globster(&[
        "--pvcf", &p(&wg_bcf), "--store", &p(&chr2_store), &s3s, "-o", &p(&wg_pvcf_chr2store),
    ]);
    let (h_ns, r_ns) = read_bcf_records(&wg_pvcf_nostore)?;
    let (h_cs, r_cs) = read_bcf_records(&wg_pvcf_chr2store)?;
    let chr1_sig_ns = r_ns.iter().map(|r| record_signature(&h_ns, r)).find(|s| s.0 == "chr1");
    let chr1_sig_cs = r_cs.iter().map(|r| record_signature(&h_cs, r)).find(|s| s.0 == "chr1");
    assert_eq!(chr1_sig_ns, chr1_sig_cs);
    assert!(chr1_sig_cs.as_ref().is_some_and(|sig| {
        sig.3.iter().any(|a| a == "G")
            && sig.3.iter().any(|a| a == "C")
            && sig.5[0].as_deref() == Some("0/1")
    }));

    // 4. Safety rejections: none may create `-o` or a new store file, and chr2.glst stays intact.
    let s_nolen = dir.path().join("S_nolen.g.vcf.gz");
    let s_chr1_only = dir.path().join("S_chr1_only.g.vcf.gz");
    write_indexed_gvcf_from_str(
        &s_nolen,
        "##fileformat=VCFv4.2\n##contig=<ID=chrNoLen>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_nolen\nchrNoLen\t10\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,520,510,990\n",
    )?;
    write_indexed_gvcf_from_str(
        &s_chr1_only,
        &format!("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=2000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_chr1_only\n{r1}"),
    )?;
    let (nolen_s, chr1_only_s) = (p(&s_nolen), p(&s_chr1_only));
    let (chr2_s, wg_s, v3_s, stand_s) = (p(&chr2_store), p(&wg_store), p(&chr2_v3_bcf), p(&standalone_store));
    let rejection_cases: Vec<(&str, &str, Vec<&str>, bool)> = vec![
        ("partial-contig fresh", "partial-contig", vec![&s5s, "-r", "chr2:1-1000", "--write-store", "{STORE}", "-o", "{OUT}"], true),
        ("unknown contig fresh", "not found in input contig headers", vec![&s5s, "-r", "chr99", "--write-store", "{STORE}", "-o", "{OUT}"], true),
        ("missing contig length fresh", "lacks a positive length", vec![&nolen_s, "-r", "chrNoLen", "--write-store", "{STORE}", "-o", "{OUT}"], true),
        ("incoming gVCF missing requested contig (--store)", "not found in input contig headers", vec!["--store", &chr2_s, "--write-store", &chr2_s, "-r", "chr2", &chr1_only_s, "-o", "{OUT}"], false),
        ("incoming gVCF missing requested contig (--pvcf)", "not found in input contig headers", vec!["--pvcf", &v3_s, "--store", &chr2_s, "--write-store", &chr2_s, "-r", "chr2", &chr1_only_s, "-o", "{OUT}"], false),
        ("mismatched in-place append (chr1 into chr2)", "mismatched --regions", vec!["--store", &chr2_s, "--write-store", &chr2_s, "-r", "chr1", &s5s, "-o", "{OUT}"], false),
        ("mismatched in-place append (chr2 into wg)", "mismatched --regions", vec!["--store", &wg_s, "--write-store", &wg_s, "-r", "chr2", &s5s, "-o", "{OUT}"], false),
        ("forgot -r appending wg gVCF into chr2 (in-place)", "additional contig(s)", vec!["--store", &chr2_s, "--write-store", &chr2_s, &s5s, "-o", "{OUT}"], false),
        ("forgot -r appending wg gVCF into chr2 (copy)", "additional contig(s)", vec!["--store", &chr2_s, "--write-store", "{STORE}", &s5s, "-o", "{OUT}"], true),
        ("subset rebuild contig absent from store", "not present in", vec!["--store", &chr2_s, "--write-store", "{STORE}", "-r", "chr1", &s5s, "-o", "{OUT}"], true),
        ("pvcf copy-append mismatched -r vs wg store", "cannot write a new combined .glst store in --pvcf mode", vec!["--pvcf", &v3_s, "--store", &wg_s, "--write-store", "{STORE}", "-r", "chr2", &s5s, "-o", "{OUT}"], true),
        ("pvcf standalone append mismatched -r", "mismatched --regions", vec!["--pvcf", &v3_s, "--write-store", &stand_s, "-r", "chr1", &s5s, "-o", "{OUT}"], false),
        ("pvcf standalone append forgetting -r", "additional contig(s)", vec!["--pvcf", &v3_s, "--write-store", &stand_s, &s5s, "-o", "{OUT}"], false),
        ("in-place append mismatched --window-size", "tile_size=", vec!["--store", &chr2_s, "--write-store", &chr2_s, "-r", "chr2", "--window-size", "50000", &s5s, "-o", "{OUT}"], false),
    ];
    for (idx, (label, expected_err, raw_args, expects_no_store)) in rejection_cases.into_iter().enumerate() {
        let case_out = dir.path().join(format!("rejected_{idx}.bcf"));
        let case_store = dir.path().join(format!("rejected_{idx}.glst"));
        let (out_s, store_s) = (p(&case_out), p(&case_store));
        let args: Vec<&str> = raw_args
            .into_iter()
            .map(|a| match a {
                "{OUT}" => out_s.as_str(),
                "{STORE}" => store_s.as_str(),
                other => other,
            })
            .collect();
        let out = Command::new(env!("CARGO_BIN_EXE_globster")).args(&args).output()?;
        assert!(!out.status.success(), "expected failure for '{label}', exited 0");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(expected_err), "'{label}' stderr missing '{expected_err}': {stderr}");
        assert!(!case_out.exists(), "'{label}' created {}", case_out.display());
        if expects_no_store {
            assert!(!case_store.exists(), "'{label}' created {}", case_store.display());
        }
    }
    assert_eq!(globster::store::StoreReader::open(&chr2_store)?.num_samples(), 4);
    assert_eq!(store_contigs(&chr2_store)?, vec!["chr2"]);

    Ok(())
}

#[test]
fn test_cli_vcf_guard_and_allow_vcf_and_zero_refblock_warning() -> Result<()> {
    let dir = tempdir()?;
    let reg_vcf1 = dir.path().join("REG1.vcf.gz");
    let reg_vcf2 = dir.path().join("REG2.vcf.gz");
    let stripped_gvcf = dir.path().join("STRIPPED.g.vcf.gz");
    let full_gvcf = dir.path().join("FULL.g.vcf.gz");

    write_indexed_gvcf_from_str(
        &reg_vcf1,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tREG1
chr1\t500\t.\tA\tG\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15:0.5:550,0,520
",
    )?;
    write_indexed_gvcf_from_str(
        &reg_vcf2,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tREG2
chr1\t500\t.\tA\t.\t0\tPASS\t.\tGT:GQ:DP\t0/0:40:25
",
    )?;
    write_indexed_gvcf_from_str(
        &stripped_gvcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTRIPPED
chr1\t500\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:550,0,520,600,580,990
",
    )?;
    write_indexed_gvcf_from_str(
        &full_gvcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFULL
chr1\t1\t.\tA\t<*>\t0\t.\tEND=10000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
    )?;

    // 1a. Regular variant VCF (ALT=G) paired with a valid gVCF fails deterministically with sample name, path, and --allow-vcf hint.
    let out_reject_var = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-o",
            dir.path().join("reject_var.vcf.gz").to_str().unwrap(),
            reg_vcf1.to_str().unwrap(),
            full_gvcf.to_str().unwrap(),
        ])
        .output()?;
    assert!(!out_reject_var.status.success());
    let reject_var_stderr = String::from_utf8_lossy(&out_reject_var.stderr);
    assert!(
        reject_var_stderr.contains("REG1")
            && reject_var_stderr.contains(reg_vcf1.to_str().unwrap())
            && reject_var_stderr.contains("--allow-vcf"),
        "unexpected reject_var stderr: {reject_var_stderr}"
    );

    // 1b. Regular monomorphic VCF (ALT=.) paired with a valid gVCF fails deterministically with sample name, path, ALT='.', and --allow-vcf hint.
    let out_reject_mono = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-o",
            dir.path().join("reject_mono.vcf.gz").to_str().unwrap(),
            full_gvcf.to_str().unwrap(),
            reg_vcf2.to_str().unwrap(),
        ])
        .output()?;
    assert!(!out_reject_mono.status.success());
    let reject_mono_stderr = String::from_utf8_lossy(&out_reject_mono.stderr);
    assert!(
        reject_mono_stderr.contains("REG2")
            && reject_mono_stderr.contains(reg_vcf2.to_str().unwrap())
            && reject_mono_stderr.contains("ALT is '.'")
            && reject_mono_stderr.contains("--allow-vcf"),
        "unexpected reject_mono stderr: {reject_mono_stderr}"
    );

    // 2. Regular VCF with --allow-vcf succeeds, prints warning, and preserves genotypes & PLs.
    let allow_out = dir.path().join("allowed.vcf.gz");
    let out_allow = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--allow-vcf",
            "-o",
            allow_out.to_str().unwrap(),
            reg_vcf1.to_str().unwrap(),
            reg_vcf2.to_str().unwrap(),
        ])
        .output()?;
    assert!(
        out_allow.status.success(),
        "{}",
        String::from_utf8_lossy(&out_allow.stderr)
    );
    let allow_stderr = String::from_utf8_lossy(&out_allow.stderr);
    assert!(
        allow_stderr.contains("[globster] Warning: --allow-vcf active:")
            && allow_stderr.contains("REG1"),
        "unexpected --allow-vcf stderr: {allow_stderr}"
    );
    let mut allowed_text = String::new();
    {
        use std::io::Read as _;
        noodles::bgzf::io::Reader::new(std::fs::File::open(&allow_out)?)
            .read_to_string(&mut allowed_text)?;
    }
    let data: Vec<&str> = allowed_text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(data.len(), 1);
    assert!(data[0].contains("0/1:48:30:.:15,15:0.5:550,0,520:"), "{}", data[0]);
    assert!(data[0].contains("0/0:40:25:25:.:.:0,40,400:"), "{}", data[0]);

    // 3. Ref-block-stripped gVCF without --allow-vcf succeeds and prints zero-RefBlock warning.
    let out_stripped = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "-o",
            dir.path().join("stripped.vcf.gz").to_str().unwrap(),
            stripped_gvcf.to_str().unwrap(),
            full_gvcf.to_str().unwrap(),
        ])
        .output()?;
    assert!(
        out_stripped.status.success(),
        "{}",
        String::from_utf8_lossy(&out_stripped.stderr)
    );
    let stripped_stderr = String::from_utf8_lossy(&out_stripped.stderr);
    assert!(
        stripped_stderr.contains(
            "[globster] Warning: 1 input sample(s) contained variant records but zero '<*>'/'<NON_REF>' reference blocks"
        ) && stripped_stderr.contains("STRIPPED"),
        "unexpected stripped stderr: {stripped_stderr}"
    );

    // 4. --write-gvcfs combined with --allow-vcf fails cleanly.
    let out_export = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args([
            "--store",
            dir.path().join("dummy.glst").to_str().unwrap(),
            "--write-gvcfs",
            dir.path().join("exported").to_str().unwrap(),
            "--allow-vcf",
        ])
        .output()?;
    assert!(!out_export.status.success());
    let export_stderr = String::from_utf8_lossy(&out_export.stderr);
    assert!(
        export_stderr.contains("--allow-vcf cannot be used with --write-gvcfs"),
        "unexpected export stderr: {export_stderr}"
    );

    Ok(())
}
