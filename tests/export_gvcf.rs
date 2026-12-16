use std::fs::{self, File};
use std::io::{BufRead, Write};
use std::path::Path;
use std::process::{Command, Output};

use anyhow::{Context, Result};
use globster::writer::compress_bgzf_chunk_with_level;
use noodles::bgzf;
use noodles::core::Region;
use noodles::csi;
use noodles::tabix;
use noodles::vcf;
use tempfile::tempdir;

fn write_indexed_gvcf_from_str(vcf_gz_path: &Path, vcf_text: &str) -> Result<()> {
    use noodles::core::Position;
    use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;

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

fn build_synthetic_fasta_seqs() -> (String, String, String) {
    let bases = *b"ACGT";
    let make_seq = |len: usize, seed: usize| -> String {
        (0..len)
            .map(|i| bases[(i * 7 + seed + i / 13) % 4] as char)
            .collect()
    };
    // Match specific variant alleles in our synthetic test gVCFs:
    // chr1:500 = A, chr1:998..1000 = GTC (spans tile 0->1 at 1000), chr1:1500 = C
    let mut chr1: Vec<u8> = make_seq(3000, 0).into_bytes();
    chr1[499] = b'A';
    chr1[997..1000].copy_from_slice(b"GTC");
    chr1[1499] = b'C';
    // chr2:500 = T
    let mut chr2: Vec<u8> = make_seq(2500, 1).into_bytes();
    chr2[499] = b'T';
    // chrX:300 = G
    let mut chrx: Vec<u8> = make_seq(2000, 2).into_bytes();
    chrx[299] = b'G';

    (
        String::from_utf8(chr1).unwrap(),
        String::from_utf8(chr2).unwrap(),
        String::from_utf8(chrx).unwrap(),
    )
}

fn write_plain_fasta_and_fai(dir: &Path) -> Result<(std::path::PathBuf, String, String, String)> {
    let (chr1, chr2, chrx) = build_synthetic_fasta_seqs();
    let fa_path = dir.join("ref.fa");
    let fai_path = dir.path_buf_join("ref.fa.fai");

    let mut fa_bytes = Vec::new();
    let mut fai_str = String::new();
    for (name, seq) in [("chr1", &chr1), ("chr2", &chr2), ("chrX", &chrx)] {
        fa_bytes.extend_from_slice(format!(">{name}\n").as_bytes());
        let data_offset = fa_bytes.len();
        for chunk in seq.as_bytes().chunks(60) {
            fa_bytes.extend_from_slice(chunk);
            fa_bytes.push(b'\n');
        }
        fai_str.push_str(&format!("{name}\t{}\t{data_offset}\t60\t61\n", seq.len()));
    }
    fs::write(&fa_path, &fa_bytes)?;
    fs::write(&fai_path, &fai_str)?;
    Ok((fa_path, chr1, chr2, chrx))
}

trait PathExtHelper {
    fn path_buf_join(&self, name: &str) -> std::path::PathBuf;
}

impl PathExtHelper for Path {
    fn path_buf_join(&self, name: &str) -> std::path::PathBuf {
        self.join(name)
    }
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

fn run_globster_expect_err(args: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_globster"))
        .args(args)
        .output()
        .expect("failed to execute globster binary");
    assert!(
        !output.status.success(),
        "expected globster {:?} to fail, but it succeeded",
        args
    );
    output
}

fn read_vcf_data_lines(path: &Path) -> Result<Vec<String>> {
    let f = File::open(path)?;
    let mut reader = bgzf::io::Reader::new(f);
    let mut lines = Vec::new();
    let mut buf = String::new();
    loop {
        buf.clear();
        let n = reader.read_line(&mut buf)?;
        if n == 0 {
            break;
        }
        let trimmed = buf.trim_end_matches(&['\r', '\n'][..]);
        if !trimmed.starts_with('#') && !trimmed.is_empty() {
            lines.push(trimmed.to_string());
        }
    }
    Ok(lines)
}

fn read_vcf_header_lines(path: &Path) -> Result<Vec<String>> {
    let f = File::open(path)?;
    let mut reader = bgzf::io::Reader::new(f);
    let mut lines = Vec::new();
    let mut buf = String::new();
    loop {
        buf.clear();
        let n = reader.read_line(&mut buf)?;
        if n == 0 {
            break;
        }
        let trimmed = buf.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.starts_with('#') {
            lines.push(trimmed.to_string());
        } else {
            break;
        }
    }
    Ok(lines)
}

fn make_sample_gvcfs(chr1: &str, chr2: &str, chrx: &str) -> (String, String, String) {
    let r = |s: &str, p1: usize| s.as_bytes()[p1 - 1] as char;

    // Sample 1: MED_DP schema, SNP, tile-boundary-spanning RefBlock, phased PS, haploid chrX
    let s1 = format!(
        "##fileformat=VCFv4.2\n\
         ##DeepVariant_version=1.10.0\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=RefCall,Description=\"RefCall\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
         ##FORMAT=<ID=MED_DP,Number=1,Type=Integer,Description=\"MED_DP\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"PS\">\n\
         ##contig=<ID=chr1,length=3000>\n\
         ##contig=<ID=chr2,length=2500>\n\
         ##contig=<ID=chrX,length=2000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t1\t.\t{r1_1}\t<*>\t0\t.\tEND=499\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,60,600\n\
         chr1\t500\t.\tA\tG,<*>\t55.5\tPASS\t.\tGT:GQ:DP:AD:VAF:PS:PL\t0|1:48:30:15,15,0:0.5,0:500:500,0,480,550,520,990\n\
         chr1\t501\t.\t{r1_501}\t<*>\t0\t.\tEND=1499\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:24:29:0,55,550\n\
         chr1\t1500\t.\tC\tT,A,<*>\t62\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:32:16,14,2,0:0.4375,0.0625,0:450,0,420,500,480,990,520,510,990,990\n\
         chr1\t1501\t.\t{r1_1501}\t<*>\t0\t.\tEND=3000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:46:26:31:0,52,520\n\
         chr2\t1\t.\t{r2_1}\t<*>\t0\t.\tEND=2500\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:32:0,60,600\n\
         chrX\t1\t.\t{rx_1}\t<*>\t0\t.\tEND=299\tGT:GQ:MIN_DP:MED_DP:PL\t0:40:15:18:0,40\n\
         chrX\t300\t.\tG\tT,<*>\t44\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:40:18:0,18,0:1,0:440,0,450\n\
         chrX\t301\t.\t{rx_301}\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:MED_DP:PL\t0:42:16:18:0,42\n",
        r1_1 = r(chr1, 1),
        r1_501 = r(chr1, 501),
        r1_1501 = r(chr1, 1501),
        r2_1 = r(chr2, 1),
        rx_1 = r(chrx, 1),
        rx_301 = r(chrx, 301),
    );

    // Sample 2: DP schema, deletion spanning 998..1000 across tile boundary (1000->1001), RefCall & ./. RefBlock
    let s2 = format!(
        "##fileformat=VCFv4.2\n\
         ##DeepVariant_version=1.9.0\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=RefCall,Description=\"RefCall\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         ##contig=<ID=chr1,length=3000>\n\
         ##contig=<ID=chr2,length=2500>\n\
         ##contig=<ID=chrX,length=2000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
         chr1\t1\t.\t{r1_1}\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600\n\
         chr1\t500\t.\tA\tG,<*>\t80\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:35:0,35,0:1,0:800,105,0,820,120,990\n\
         chr1\t501\t.\t{r1_501}\t<*>\t0\t.\tEND=997\tGT:DP:GQ:MIN_DP:PL\t0/0:29:46:24:0,52,520\n\
         chr1\t998\t.\tGTC\tG,<*>\t65\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:28:14,14,0:0.5,0:600,0,580,650,620,990\n\
         chr1\t1001\t.\t{r1_1001}\t<*>\t0\tRefCall\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:20:30:15:0,30,300\n\
         chr1\t2001\t.\t{r1_2001}\t<*>\t0\t.\tEND=3000\tGT:DP:GQ:MIN_DP:PL\t./.:0:0:0:0,0,0\n\
         chr2\t1\t.\t{r2_1}\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:48:25:0,55,550\n\
         chr2\t500\t.\tT\tC,<*>\t90\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:900,120,0,910,130,990\n\
         chr2\t501\t.\t{r2_501}\t<*>\t0\t.\tEND=2500\tGT:DP:GQ:MIN_DP:PL\t0/0:30:45:25:0,50,500\n\
         chrX\t1\t.\t{rx_1}\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t./.:0:0:0:0,0,0\n",
        r1_1 = r(chr1, 1),
        r1_501 = r(chr1, 501),
        r1_1001 = r(chr1, 1001),
        r1_2001 = r(chr1, 2001),
        r2_1 = r(chr2, 1),
        r2_501 = r(chr2, 501),
        rx_1 = r(chrx, 1),
    );

    // Sample 3: MIN_DP schema, lands in batch 1 when --store-batch-size 2
    let s3 = format!(
        "##fileformat=VCFv4.2\n\
         ##DeepVariant_version=1.10.0\n\
         ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         ##contig=<ID=chr1,length=3000>\n\
         ##contig=<ID=chr2,length=2500>\n\
         ##contig=<ID=chrX,length=2000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n\
         chr1\t1\t.\t{r1_1}\t<*>\t0\t.\tEND=3000\tGT:GQ:MIN_DP:PL\t0/0:50:30:0,65,650\n\
         chr2\t1\t.\t{r2_1}\t<*>\t0\t.\tEND=499\tGT:GQ:MIN_DP:PL\t0/0:45:25:0,50,500\n\
         chr2\t500\t.\tT\tC,<*>\t75\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:52:30:15,15,0:0.5,0:750,0,700,760,720,990\n\
         chr2\t501\t.\t{r2_501}\t<*>\t0\t.\tEND=2500\tGT:GQ:MIN_DP:PL\t0/0:45:25:0,50,500\n\
         chrX\t1\t.\t{rx_1}\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:PL\t0/0:48:26:0,55,550\n",
        r1_1 = r(chr1, 1),
        r2_1 = r(chr2, 1),
        r2_501 = r(chr2, 501),
        rx_1 = r(chrx, 1),
    );

    (s1, s2, s3)
}

#[test]
fn test_export_gvcf_full_roundtrip_stitching_and_tabix_interior() -> Result<()> {
    let dir = tempdir()?;
    let (fa_path, chr1, chr2, chrx) = write_plain_fasta_and_fai(dir.path())?;
    let (s1_txt, s2_txt, s3_txt) = make_sample_gvcfs(&chr1, &chr2, &chrx);

    let g1 = dir.path().join("S1.g.vcf.gz");
    let g2 = dir.path().join("S2.g.vcf.gz");
    let g3 = dir.path().join("S3.g.vcf.gz");
    write_indexed_gvcf_from_str(&g1, &s1_txt)?;
    write_indexed_gvcf_from_str(&g2, &s2_txt)?;
    write_indexed_gvcf_from_str(&g3, &s3_txt)?;

    // Include a deletion spanning tile 0 -> tile 1 (1000 bp windows) at pos 999..=1002 in S2
    let s2_span = s2_txt
        .replace(
            &format!("chr1\t501\t.\t{}\t<*>\t0\t.\tEND=997", chr1.as_bytes()[500] as char),
            &format!("chr1\t501\t.\t{}\t<*>\t0\t.\tEND=998", chr1.as_bytes()[500] as char),
        )
        .replace(
            "chr1\t998\t.\tGTC\tG,<*>\t65",
            &format!("chr1\t999\t.\t{}\t{},<*>\t65", &chr1[998..1002], &chr1[998..999]),
        )
        .replace(
            &format!("chr1\t1001\t.\t{}\t<*>\t0\tRefCall\tEND=2000", chr1.as_bytes()[1000] as char),
            &format!("chr1\t1003\t.\t{}\t<*>\t0\tRefCall\tEND=2000", chr1.as_bytes()[1002] as char),
        );
    write_indexed_gvcf_from_str(&g2, &s2_span)?;

    let store_path = dir.path().join("cohort.glst");
    let orig_pvcf = dir.path().join("orig.vcf.gz");
    run_globster(&[
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--window-size",
        "1000",
        "--store-batch-size",
        "2",
        "--write-store",
        store_path.to_str().unwrap(),
        "-o",
        orig_pvcf.to_str().unwrap(),
    ]);

    let export_dir = dir.path().join("exported");
    run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        export_dir.to_str().unwrap(),
        "--fasta",
        fa_path.to_str().unwrap(),
        "--macro-region-size",
        "2000",
    ]);

    let e1 = export_dir.join("S1.g.vcf.gz");
    let e2 = export_dir.join("S2.g.vcf.gz");
    let e3 = export_dir.join("S3.g.vcf.gz");
    for p in [&e1, &e2, &e3] {
        assert!(p.is_file(), "missing exported gVCF {}", p.display());
        let mut tbi = p.as_os_str().to_os_string();
        tbi.push(".tbi");
        assert!(Path::new(&tbi).is_file(), "missing .tbi for {}", p.display());
    }

    // Verify S1's tile-boundary-split RefBlocks stitched back together:
    // chr1:501..=1499 and chr1:1501..=3000 and chr1:1..=499
    let e1_lines = read_vcf_data_lines(&e1)?;
    assert_eq!(e1_lines.len(), 9, "unexpected S1 line count: {e1_lines:#?}");
    assert!(e1_lines[0].starts_with(&format!("chr1\t1\t.\t{}\t<*>\t0\t.\tEND=499\tGT:GQ:MIN_DP:MED_DP:PL\t", chr1.as_bytes()[0] as char)));
    assert!(e1_lines[2].starts_with(&format!("chr1\t501\t.\t{}\t<*>\t0\t.\tEND=1499\t", chr1.as_bytes()[500] as char)));
    assert!(e1_lines[4].starts_with(&format!("chr1\t1501\t.\t{}\t<*>\t0\t.\tEND=3000\t", chr1.as_bytes()[1500] as char)));

    // Verify S2's tile-boundary-spanning deletion at pos 999..=1002 is NOT duplicated and RefCall block stitched
    let e2_lines = read_vcf_data_lines(&e2)?;
    assert_eq!(e2_lines.len(), 10, "unexpected S2 line count: {e2_lines:#?}");
    let span_hits: Vec<_> = e2_lines.iter().filter(|l| l.starts_with("chr1\t999\t")).collect();
    assert_eq!(span_hits.len(), 1);
    assert!(e2_lines[4].contains("RefCall\tEND=2000\t"));

    // Verify S3's stitched 1..=3000 block across macro-region boundary (2000->2001) kept base at pos 1
    let e3_lines = read_vcf_data_lines(&e3)?;
    assert_eq!(e3_lines.len(), 5, "unexpected S3 line count: {e3_lines:#?}");
    assert!(e3_lines[0].starts_with(&format!("chr1\t1\t.\t{}\t<*>\t0\t.\tEND=3000\tGT:GQ:MIN_DP:PL\t", chr1.as_bytes()[0] as char)));

    // Verify Tabix indexed query into the INTERIOR of S3's stitched chr1:1..=3000 RefBlock (e.g., chr1:2500-2500)
    let mut tbi_reader = vcf::io::indexed_reader::Builder::default().build_from_path(&e3)?;
    let tbi_header = tbi_reader.read_header()?;
    let region: Region = "chr1:2500-2500".parse()?;
    let queried: Vec<_> = tbi_reader
        .query(&tbi_header, &region)?
        .records()
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(queried.len(), 1, "tabix interior query missed stitched RefBlock");
    assert_eq!(usize::from(queried[0].variant_start().transpose()?.unwrap()), 1);

    // Re-merge the exported gVCFs and compare pVCF data lines record-for-record against orig_pvcf!
    let remerged_pvcf = dir.path().join("remerged.vcf.gz");
    run_globster(&[
        e1.to_str().unwrap(),
        e2.to_str().unwrap(),
        e3.to_str().unwrap(),
        "-o",
        remerged_pvcf.to_str().unwrap(),
    ]);
    assert_eq!(
        read_vcf_data_lines(&orig_pvcf)?,
        read_vcf_data_lines(&remerged_pvcf)?,
        "re-merged pVCF from exported gVCFs differed from original pVCF"
    );
    Ok(())
}

#[test]
fn test_export_subset_samples_regions_csi_no_raw_headers_and_bgzf_fasta() -> Result<()> {
    let dir = tempdir()?;
    let (plain_fa_path, chr1, chr2, chrx) = write_plain_fasta_and_fai(dir.path())?;
    let (s1_txt, s2_txt, s3_txt) = make_sample_gvcfs(&chr1, &chr2, &chrx);

    let g1 = dir.path().join("S1.g.vcf.gz");
    let g2 = dir.path().join("S2.g.vcf.gz");
    let g3 = dir.path().join("S3.g.vcf.gz");
    write_indexed_gvcf_from_str(&g1, &s1_txt)?;
    write_indexed_gvcf_from_str(&g2, &s2_txt)?;
    write_indexed_gvcf_from_str(&g3, &s3_txt)?;

    // Create BGZF FASTA + .fai + .gzi
    let bgzf_fa = dir.path().join("ref.fa.gz");
    let mut bgzf_fai = bgzf_fa.as_os_str().to_os_string();
    bgzf_fai.push(".fai");
    let mut bgzf_gzi = bgzf_fa.as_os_str().to_os_string();
    bgzf_gzi.push(".gzi");
    fs::copy(plain_fa_path.with_extension("fa.fai"), &bgzf_fai)?;
    let raw_fa = fs::read(&plain_fa_path)?;
    let mut gzi_entries = Vec::new();
    let mut out_fa = File::create(&bgzf_fa)?;
    let mut comp_off = 0u64;
    let mut uncomp_off = 0u64;
    for chunk in raw_fa.chunks(512) {
        if uncomp_off > 0 {
            gzi_entries.push((comp_off, uncomp_off));
        }
        let comp = compress_bgzf_chunk_with_level(chunk, 4)?;
        out_fa.write_all(&comp)?;
        comp_off += comp.len() as u64;
        uncomp_off += chunk.len() as u64;
    }
    out_fa.write_all(&globster::writer::BGZF_EOF_BLOCK)?;
    out_fa.flush()?;
    bgzf::gzi::fs::write(&bgzf_gzi, &bgzf::gzi::Index::from(gzi_entries))?;

    // Build store with --store-no-raw-headers and --store-batch-size 2 (so S1/S2 in batch 0, S3 in batch 1)
    let store_path = dir.path().join("cohort_noraw.glst");
    let pvcf_path = dir.path().join("pvcf.vcf.gz");
    run_globster(&[
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--window-size",
        "1000",
        "--store-batch-size",
        "2",
        "--store-no-raw-headers",
        "--write-store",
        store_path.to_str().unwrap(),
        "-o",
        pvcf_path.to_str().unwrap(),
    ]);

    // 1. Multi-sample subset across batches via --samples + --samples-file, --csi, -r chr2, BGZF FASTA
    let samples_file = dir.path().join("pick.txt");
    fs::write(&samples_file, "# pick S3\nS3\n")?;
    let sub_dir = dir.path().join("sub_out");
    run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        sub_dir.to_str().unwrap(),
        "--fasta",
        bgzf_fa.to_str().unwrap(),
        "--samples",
        "S1",
        "--samples-file",
        samples_file.to_str().unwrap(),
        "-r",
        "chr2:1-1000",
        "--csi",
    ]);

    assert!(sub_dir.join("S1.g.vcf.gz").is_file());
    assert!(sub_dir.join("S1.g.vcf.gz.csi").is_file());
    assert!(!sub_dir.join("S1.g.vcf.gz.tbi").exists());
    assert!(!sub_dir.join("S2.g.vcf.gz").exists());
    assert!(sub_dir.join("S3.g.vcf.gz").is_file());
    assert!(sub_dir.join("S3.g.vcf.gz.csi").is_file());

    // Synthesized header should carry DeepVariant provenance and valid #CHROM line
    let s1_hdr = read_vcf_header_lines(&sub_dir.join("S1.g.vcf.gz"))?;
    assert!(s1_hdr.iter().any(|l| l.starts_with("##DeepVariant_version=1.10.0")));
    assert_eq!(
        s1_hdr.last().unwrap(),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
    );

    // Only chr2 records should appear
    let s3_chr2_lines = read_vcf_data_lines(&sub_dir.join("S3.g.vcf.gz"))?;
    assert!(s3_chr2_lines.iter().all(|l| l.starts_with("chr2\t")));
    assert_eq!(s3_chr2_lines.len(), 3);

    // 2. Single-sample parallel slice export with --no-index
    let single_dir = dir.path().join("single_out");
    run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        single_dir.to_str().unwrap(),
        "--fasta",
        bgzf_fa.to_str().unwrap(),
        "--samples",
        "S2",
        "--no-index",
        "-t",
        "4",
    ]);
    assert!(single_dir.join("S2.g.vcf.gz").is_file());
    assert!(!single_dir.join("S2.g.vcf.gz.tbi").exists());
    assert!(!single_dir.join("S2.g.vcf.gz.csi").exists());
    assert_eq!(read_vcf_data_lines(&single_dir.join("S2.g.vcf.gz"))?.len(), 10);

    Ok(())
}

#[test]
fn test_export_gvcf_error_cases() -> Result<()> {
    let dir = tempdir()?;
    let (fa_path, chr1, chr2, chrx) = write_plain_fasta_and_fai(dir.path())?;
    let (s1_txt, _, _) = make_sample_gvcfs(&chr1, &chr2, &chrx);
    let g1 = dir.path().join("S1.g.vcf.gz");
    write_indexed_gvcf_from_str(&g1, &s1_txt)?;

    let store_path = dir.path().join("cohort.glst");
    let pvcf_path = dir.path().join("pvcf.vcf.gz");
    run_globster(&[
        g1.to_str().unwrap(),
        "--write-store",
        store_path.to_str().unwrap(),
        "-o",
        pvcf_path.to_str().unwrap(),
    ]);

    let out_dir = dir.path().join("err_out");

    // Unknown sample
    let err_sample = run_globster_expect_err(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        out_dir.to_str().unwrap(),
        "--fasta",
        fa_path.to_str().unwrap(),
        "--samples",
        "NO_SUCH_SAMPLE",
    ]);
    assert!(String::from_utf8_lossy(&err_sample.stderr).contains("NO_SUCH_SAMPLE"));

    // Missing .fai
    let bad_fa = dir.path().join("nofai.fa");
    fs::write(&bad_fa, ">chr1\nACGT\n")?;
    let err_fai = run_globster_expect_err(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        out_dir.to_str().unwrap(),
        "--fasta",
        bad_fa.to_str().unwrap(),
    ]);
    assert!(String::from_utf8_lossy(&err_fai.stderr).contains("missing FASTA index"));

    // Mismatched FASTA contig length fails up front before creating partial output files
    let mismatch_fa = dir.path().join("mismatch.fa");
    let mismatch_fai = dir.path().join("mismatch.fa.fai");
    fs::write(&mismatch_fa, ">chr1\nACGT\n>chr2\nACGT\n>chrX\nACGT\n")?;
    fs::write(&mismatch_fai, "chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\nchrX\t4\t28\t4\t5\n")?;
    let mismatch_dir = dir.path().join("mismatch_out");
    let err_len = run_globster_expect_err(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        mismatch_dir.to_str().unwrap(),
        "--fasta",
        mismatch_fa.to_str().unwrap(),
    ]);
    assert!(String::from_utf8_lossy(&err_len.stderr).contains("length mismatch"));
    assert!(!mismatch_dir.join("S1.g.vcf.gz").exists());

    // Conflicting merge flag
    run_globster_expect_err(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        out_dir.to_str().unwrap(),
        "--fasta",
        fa_path.to_str().unwrap(),
        "--min-qual",
        "20",
    ]);

    Ok(())
}

#[test]
fn test_export_gvcf_without_fasta_warns_uses_ref_n_and_remerges_identically() -> Result<()> {
    let dir = tempdir()?;
    let (_fa_path, chr1, chr2, chrx) = write_plain_fasta_and_fai(dir.path())?;
    let (s1_txt, s2_txt, s3_txt) = make_sample_gvcfs(&chr1, &chr2, &chrx);

    let g1 = dir.path().join("S1.g.vcf.gz");
    let g2 = dir.path().join("S2.g.vcf.gz");
    let g3 = dir.path().join("S3.g.vcf.gz");
    write_indexed_gvcf_from_str(&g1, &s1_txt)?;
    write_indexed_gvcf_from_str(&g2, &s2_txt)?;
    write_indexed_gvcf_from_str(&g3, &s3_txt)?;

    let store_path = dir.path().join("cohort.glst");
    let orig_pvcf = dir.path().join("orig.vcf.gz");
    run_globster(&[
        g1.to_str().unwrap(),
        g2.to_str().unwrap(),
        g3.to_str().unwrap(),
        "--window-size",
        "1000",
        "--write-store",
        store_path.to_str().unwrap(),
        "-o",
        orig_pvcf.to_str().unwrap(),
    ]);

    let export_dir = dir.path().join("exported_no_fa");
    let out = run_globster(&[
        "--store",
        store_path.to_str().unwrap(),
        "--write-gvcfs",
        export_dir.to_str().unwrap(),
    ]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("WARNING:"));
    assert!(stderr.contains("REF=N"));

    let e1 = export_dir.join("S1.g.vcf.gz");
    let e2 = export_dir.join("S2.g.vcf.gz");
    let e3 = export_dir.join("S3.g.vcf.gz");
    let e1_lines = read_vcf_data_lines(&e1)?;
    assert!(e1_lines[0].starts_with("chr1\t1\t.\tN\t<*>\t0\t.\tEND=499\t"));

    let remerged_pvcf = dir.path().join("remerged_no_fa.vcf.gz");
    run_globster(&[
        e1.to_str().unwrap(),
        e2.to_str().unwrap(),
        e3.to_str().unwrap(),
        "-o",
        remerged_pvcf.to_str().unwrap(),
    ]);
    assert_eq!(
        read_vcf_data_lines(&orig_pvcf)?,
        read_vcf_data_lines(&remerged_pvcf)?
    );

    Ok(())
}
