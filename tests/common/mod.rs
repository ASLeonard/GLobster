use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

use anyhow::{Context, Result};
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::tabix;

#[allow(dead_code)]
pub fn write_indexed_gvcf_from_str(vcf_gz_path: &Path, vcf_text: &str) -> Result<()> {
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

/// Writes a 60-bp-wrapped plain FASTA file and its companion `.fai` index for `contigs`.
///
/// - `fasta_path`: output `.fa` file path (the index is written to `<fasta_path>.fai`).
/// - `contigs`: slice of `(contig_name, ascii_bases)` pairs.
#[allow(dead_code)]
pub fn write_fasta_and_fai(fasta_path: &Path, contigs: &[(&str, &[u8])]) -> Result<()> {
    let mut fa = File::create(fasta_path)
        .with_context(|| format!("failed to create {}", fasta_path.display()))?;
    let mut fai_os = fasta_path.as_os_str().to_os_string();
    fai_os.push(".fai");
    let mut fai = File::create(Path::new(&fai_os))
        .with_context(|| format!("failed to create {}", Path::new(&fai_os).display()))?;

    let mut offset: u64 = 0;
    for &(name, seq) in contigs {
        let header = format!(">{name}\n");
        fa.write_all(header.as_bytes())?;
        offset += header.len() as u64;
        let seq_offset = offset;
        let line_bases = 60usize.min(seq.len().max(1));
        for chunk in seq.chunks(line_bases) {
            fa.write_all(chunk)?;
            fa.write_all(b"\n")?;
            offset += (chunk.len() + 1) as u64;
        }
        writeln!(
            fai,
            "{name}\t{}\t{seq_offset}\t{line_bases}\t{}",
            seq.len(),
            line_bases + 1
        )?;
    }
    fa.flush()?;
    fai.flush()?;
    Ok(())
}

#[allow(dead_code)]
pub fn run_globster(args: &[&str]) -> Output {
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

#[allow(dead_code)]
pub fn run_globster_expect_err(args: &[&str]) -> Output {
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
