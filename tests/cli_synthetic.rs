use std::fs::{self, File};
use std::path::Path;
use std::process::{Command, Output};

use anyhow::{Context, Result};
use noodles::bcf;
use noodles::bgzf;
use noodles::core::Position;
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

fn write_indexed_gvcf_from_str(vcf_gz_path: &Path, vcf_text: &str) -> Result<()> {
    use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
    use std::io::Write;

    let file = File::create(vcf_gz_path)
        .with_context(|| format!("failed to create {}", vcf_gz_path.display()))?;
    let mut writer = bgzf::io::Writer::new(file);
    let mut indexer = tabix::index::Indexer::default();
    indexer.set_header(csi::binning_index::index::header::Builder::vcf().build());

    for raw_line in vcf_text.lines() {
        let line = raw_line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let start_vpos = writer.virtual_position();
        writer.write_all(line.as_bytes())?;
        writer.write_all(b"\n")?;
        writer.flush()?;
        let end_vpos = writer.virtual_position();

        if !line.starts_with('#') {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() >= 8 {
                let chrom = fields[0];
                let pos: usize = fields[1].parse()?;
                let ref_len = fields[3].len();
                let mut end_pos = pos + ref_len.saturating_sub(1);
                for token in fields[7].split(';') {
                    if let Some(end_str) = token.strip_prefix("END=")
                        && let Ok(parsed_end) = end_str.parse::<usize>()
                    {
                        end_pos = end_pos.max(parsed_end);
                    }
                }
                let start_p = Position::try_from(pos)?;
                let end_p = Position::try_from(end_pos)?;
                indexer.add_record(chrom, start_p, end_p, Chunk::new(start_vpos, end_vpos))?;
            }
        }
    }

    writer.finish()?;
    let index = indexer.build();
    let mut tbi_os = vcf_gz_path.as_os_str().to_os_string();
    tbi_os.push(".tbi");
    tabix::fs::write(Path::new(&tbi_os), &index)?;
    Ok(())
}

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

type RecordSignature = (String, usize, String, Vec<String>, Vec<String>, Vec<Option<String>>);

fn record_signature(header: &vcf::Header, rec: &RecordBuf) -> RecordSignature {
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

#[test]
fn test_cli_rnc_masking_rich_info_and_provenance() -> Result<()> {
    use noodles::vcf::variant::record::samples::series::Value as SampleVal;
    use noodles::vcf::variant::record_buf::info::field::Value as InfoVal;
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

    // Check raw VCF header provenance & conditional RNC / masked GT at chr1:2000 (SYNTH_1 DP=32, SYNTH_2 DP=29 < 30)
    let mut vcf_raw = String::new();
    bgzf::io::Reader::new(File::open(&out_vcf)?).read_to_string(&mut vcf_raw)?;
    assert!(vcf_raw.contains("##GLobster_version="));
    assert!(vcf_raw.contains("rnc=true;info=ALL"));
    assert!(vcf_raw.contains("##GLobster_input_profile=<ID=P1,Count=1,DeepVariant_version=\"1.9.0\">"));
    assert!(vcf_raw.contains("##GLobster_input_profile=<ID=P2,Count=1,DeepVariant_version=\"1.10.0\">"));
    assert!(vcf_raw.contains("##META=<ID=InputProfile,Type=String,Number=1,Values=[P1, P2]>"));
    assert!(vcf_raw.contains("##SAMPLE=<ID=SYNTH_1,InputProfile=P1>"));
    assert!(vcf_raw.contains("##SAMPLE=<ID=SYNTH_2,InputProfile=P2>"));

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

    // 1. Adaptive I/O is ON by default (`2..3 (adaptive)` with 3 samples, -t 2) and disabled via `--no-adaptive-io`
    let default_out = dir.path().join("default_adaptive.vcf.gz");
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
        stderr_default.contains("(adaptive)"),
        "expected default -v run to enable adaptive I/O, got:\n{stderr_default}"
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
