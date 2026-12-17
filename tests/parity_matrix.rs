//! Standalone cross-mode parity and invariant test suite for GLobster.
//!
//! Verifies record-for-record equivalence between fresh single-shot merging and:
//! 1. `--store` read-only merge against a base `.glst` store
//! 2. `--store --write-store` in-place append plus store-only re-export (0 new gVCFs)
//! 3. `--write-gvcfs` per-sample `.g.vcf.gz` export (with and without `--fasta`) + fresh re-merge
//! 4. Hybrid `--pvcf --store` incremental updates (matching and mismatched `window_size`)
//! 5. Stateless `--pvcf` incremental updates (single-hop and 2-hop chained)
//! 6. `.vcf.gz` vs `.bcf` output encoding equivalence and `-r` region-slice parity
//!
//! Exercises multi-allelic loci, overlapping spanning deletions (`*`), phased `PS`
//! blocks, multi-base `./.` no-call records adjacent to `0/0` ref blocks,
//! hemizygous `1/1` calls under `0/1` vs `1/1` deletions, haploid contigs (`chrY`),
//! `--no-spanning-deletions`, and window/tile boundary crossings under both VCFv4.2
//! and VCFv4.5 (`--local-alleles`).

mod common;

use std::borrow::Cow;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, Read};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use common::{write_fasta_and_fai, write_indexed_gvcf_from_str as write_indexed_gvcf};
use globster::export::{ExportGvcfConfig, run_export_gvcf_pipeline};
use globster::genotyper::{ExtraInfoFlags, FilterConfig};
use globster::index::TargetRegions;
use globster::ploidy::PloidyConfig;
use globster::writer::OutputIndexFormat;
use globster::{IoConfig, MergeConfig, run_merge_pipeline};
use noodles::bcf;
use noodles::bgzf;
use noodles::vcf;
use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::io::Write as _;
use tempfile::tempdir;

/// Minimal deterministic SplitMix64 PRNG (avoids adding external dev-dependencies).
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    /// Creates a new SplitMix64 generator seeded with `seed`.
    fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
    }

    /// Returns the next pseudo-random `u64`.
    fn next_u64(&mut self) -> u64 {
        let mut z = self.state;
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Returns a uniform pseudo-random integer in `0..upper`.
    fn range(&mut self, upper: usize) -> usize {
        (self.next_u64() as usize) % upper
    }

    /// Returns `true` with probability `num / den`.
    fn chance(&mut self, num: usize, den: usize) -> bool {
        self.range(den) < num
    }
}

/// Builds a deterministic synthetic DNA sequence of length `len` using `seed`.
fn make_ref_sequence(seed: u64, len: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut rng = SplitMix64::new(seed);
    (0..len).map(|_| BASES[rng.range(4)]).collect()
}

/// Returns a deterministic alternate base different from `ref_base` given `step`.
fn alt_base(ref_base: u8, step: usize) -> u8 {
    const BASES: [u8; 4] = *b"ACGT";
    let idx = BASES.iter().position(|&b| b == ref_base).unwrap_or(0);
    BASES[(idx + 1 + (step % 3)) % 4]
}

/// Sanitizes VCFv4.5 header lines (`Number=LR/LA/LG`) so `noodles::vcf` (v4.4 parser) can parse them.
fn sanitize_vcf45_header_line(line: &str) -> Cow<'_, str> {
    if line == "##fileformat=VCFv4.5" {
        Cow::Borrowed("##fileformat=VCFv4.4")
    } else if line.starts_with("##FORMAT=<")
        && (line.contains(",Number=LR,")
            || line.contains(",Number=LA,")
            || line.contains(",Number=LG,"))
    {
        Cow::Owned(
            line.replace(",Number=LR,", ",Number=.,")
                .replace(",Number=LA,", ",Number=.,")
                .replace(",Number=LG,", ",Number=.,"),
        )
    } else {
        Cow::Borrowed(line)
    }
}

/// Decodes a `.vcf.gz` or `.bcf` file into `(raw_header_lines, canonical_record_lines)`.
///
/// Both `.vcf.gz` and `.bcf` are parsed into `noodles::vcf::variant::RecordBuf` and rendered
/// through `noodles::vcf::io::Writer` so formatting differences (e.g. `65.0` vs `65` for
/// integer-valued `QUAL`) do not obscure real field mismatches while still checking every site,
/// `INFO`, `FORMAT`, and per-sample value.
fn read_canonical_records(path: &Path) -> Result<(Vec<String>, Vec<String>)> {
    let is_bcf = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("bcf"));

    let (raw_headers, header, record_bufs) = if !is_bcf {
        let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
        let mut buf_reader = std::io::BufReader::new(bgzf::io::Reader::new(file));
        let mut raw_headers = Vec::new();
        let mut parser = vcf::header::Parser::default();
        let mut line_buf = String::new();
        while buf_reader.read_line(&mut line_buf)? > 0 {
            let trimmed = line_buf.trim_end_matches(&['\r', '\n'][..]);
            let is_chrom = trimmed.starts_with("#CHROM\t");
            if !trimmed.is_empty() {
                raw_headers.push(trimmed.to_string());
                let sanitized = sanitize_vcf45_header_line(trimmed);
                parser.parse_partial(sanitized.as_bytes())?;
            }
            line_buf.clear();
            if is_chrom {
                break;
            }
        }
        let header = parser.finish()?;
        let mut reader = vcf::io::Reader::new(buf_reader);
        let recs = reader
            .record_bufs(&header)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        (raw_headers, header, recs)
    } else {
        let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
        let mut reader = bcf::io::Reader::new(file);
        let mut hr = reader.header_reader();
        let magic = hr.read_magic_number()?;
        anyhow::ensure!(magic == *b"BCF", "invalid BCF magic in {}", path.display());
        let _ver = hr.read_format_version()?;
        let mut raw_hr = hr.raw_vcf_header_reader()?;
        let mut raw_text = String::new();
        raw_hr.read_to_string(&mut raw_text)?;
        raw_hr.discard_to_end()?;

        let mut raw_headers = Vec::new();
        let mut parser = vcf::header::Parser::default();
        let mut string_maps = vcf::header::StringMaps::default();
        for raw_line in raw_text.lines() {
            let trimmed = raw_line.trim_end_matches('\r');
            if trimmed.is_empty() {
                continue;
            }
            raw_headers.push(trimmed.to_string());
            let sanitized = sanitize_vcf45_header_line(trimmed);
            let entry = parser.parse_partial(sanitized.as_bytes())?;
            string_maps.insert_entry(&entry)?;
        }
        let mut header = parser.finish()?;
        *header.string_maps_mut() = string_maps;

        let mut recs = Vec::new();
        for res in reader.records() {
            let rec = res?;
            recs.push(RecordBuf::try_from_variant_record(&header, &rec)?);
        }
        (raw_headers, header, recs)
    };

    let mut out_buf = Vec::new();
    {
        let mut vcf_writer = vcf::io::Writer::new(&mut out_buf);
        for rec_buf in &record_bufs {
            vcf_writer.write_variant_record(&header, rec_buf)?;
        }
    }
    let rendered = String::from_utf8(out_buf)?;
    let records = rendered
        .lines()
        .filter(|l| !l.is_empty())
        .map(str::to_string)
        .collect();
    Ok((raw_headers, records))
}

/// Normalizes `noodles-vcf`'s display of single-allele BCF missing GT (`/.`) to standard `.`.
///
/// `bcftools view` renders BCF `[0x00]` as `.`, while `noodles-vcf 0.97` renders a 1-element
/// unphased missing genotype as `/.`.
fn normalize_gt_display(gt: &str) -> &str {
    if gt == "/." { "." } else { gt }
}

/// Asserts that two decoded header lists contain identical `#CHROM\t...` sample column lines.
fn assert_chrom_header_matches(label: &str, expected_headers: &[String], actual_headers: &[String]) {
    let exp_chrom = expected_headers.iter().find(|h| h.starts_with("#CHROM\t"));
    let act_chrom = actual_headers.iter().find(|h| h.starts_with("#CHROM\t"));
    assert!(
        exp_chrom.is_some(),
        "[{label}] missing #CHROM header line in expected output"
    );
    assert_eq!(
        exp_chrom, act_chrom,
        "[{label}] #CHROM sample header mismatch"
    );
}

/// Compares two VCF/BCF outputs record-for-record and panics with the first differing site.
///
/// - `label`: human-readable description of the mode being verified.
/// - `expected_path`: baseline output (typically fresh single-shot merge).
/// - `actual_path`: candidate output to compare against `expected_path`.
fn assert_records_identical(label: &str, expected_path: &Path, actual_path: &Path) -> Result<()> {
    let (exp_headers, expected) = read_canonical_records(expected_path)?;
    let (act_headers, actual) = read_canonical_records(actual_path)?;
    assert_chrom_header_matches(label, &exp_headers, &act_headers);

    let min_len = expected.len().min(actual.len());
    for i in 0..min_len {
        if expected[i] != actual[i] {
            panic!(
                "[{label}] first record mismatch at index {i} (expected {} records, actual {} records)\n  expected: {}\n  actual:   {}",
                expected.len(),
                actual.len(),
                expected[i],
                actual[i]
            );
        }
    }
    if expected.len() != actual.len() {
        let extra = if expected.len() > actual.len() {
            format!("missing from actual: {}", expected[min_len])
        } else {
            format!("extra in actual: {}", actual[min_len])
        };
        panic!(
            "[{label}] record count mismatch: expected {} vs actual {}\n  {extra}",
            expected.len(),
            actual.len()
        );
    }
    Ok(())
}

/// Compares `.vcf.gz` and `.bcf` outputs strictly on all discrete fields and within float
/// formatting precision on floating-point `INFO`/`FORMAT` fields (`.vcf.gz` prints 1 decimal for
/// `QUAL`, 4-6 decimals for ratios, and `{val:.3e}` for p-values `< 0.001`; `.bcf` stores `f32`).
///
/// - `label`: human-readable description of the comparison.
/// - `vcf_path`: `.vcf.gz` output path.
/// - `bcf_path`: `.bcf` output path.
fn assert_vcf_bcf_records_equivalent(
    label: &str,
    vcf_path: &Path,
    bcf_path: &Path,
) -> Result<()> {
    let (vcf_headers, vcf_recs) = read_canonical_records(vcf_path)?;
    let (bcf_headers, bcf_recs) = read_canonical_records(bcf_path)?;
    assert_chrom_header_matches(label, &vcf_headers, &bcf_headers);
    assert_eq!(
        vcf_recs.len(),
        bcf_recs.len(),
        "[{label}] record count mismatch: vcf={} vs bcf={}",
        vcf_recs.len(),
        bcf_recs.len()
    );

    let approx_csv_eq = |a: &str, b: &str| -> bool {
        let av: Vec<&str> = a.split(',').collect();
        let bv: Vec<&str> = b.split(',').collect();
        if av.len() != bv.len() {
            return false;
        }
        av.iter().zip(bv.iter()).all(|(x, y)| {
            if x == y {
                return true;
            }
            match (x.parse::<f64>(), y.parse::<f64>()) {
                (Ok(fx), Ok(fy)) => {
                    let scale = fx.abs().max(fy.abs());
                    if scale < 1e-3 {
                        (fx - fy).abs() <= scale * 1e-2
                    } else {
                        (fx - fy).abs() <= 1e-4
                    }
                }
                _ => false,
            }
        })
    };

    for (i, (v, b)) in vcf_recs.iter().zip(bcf_recs.iter()).enumerate() {
        let vc: Vec<&str> = v.split('\t').collect();
        let bc: Vec<&str> = b.split('\t').collect();
        assert_eq!(vc.len(), bc.len(), "[{label}] col count mismatch at idx {i}");
        for col_idx in [0, 1, 2, 3, 4, 6, 8] {
            assert_eq!(
                vc[col_idx], bc[col_idx],
                "[{label}] col {col_idx} mismatch at idx {i}\n  vcf: {v}\n  bcf: {b}"
            );
        }
        assert!(
            approx_csv_eq(vc[5], bc[5]),
            "[{label}] QUAL mismatch at idx {i}\n  vcf: {v}\n  bcf: {b}"
        );
        let vi: Vec<&str> = vc[7].split(';').collect();
        let bi: Vec<&str> = bc[7].split(';').collect();
        assert_eq!(
            vi.len(),
            bi.len(),
            "[{label}] INFO len mismatch at idx {i}\n  vcf: {v}\n  bcf: {b}"
        );
        for (vt, bt) in vi.iter().zip(bi.iter()) {
            if vt != bt {
                let ok = match (vt.split_once('='), bt.split_once('=')) {
                    (Some((vk, vv)), Some((bk, bv))) => vk == bk && approx_csv_eq(vv, bv),
                    _ => false,
                };
                assert!(
                    ok,
                    "[{label}] INFO mismatch ({vt} vs {bt}) at idx {i}\n  vcf: {v}\n  bcf: {b}"
                );
            }
        }
        for s_idx in 9..vc.len() {
            if vc[s_idx] != bc[s_idx] {
                let vf: Vec<&str> = vc[s_idx].split(':').collect();
                let bf: Vec<&str> = bc[s_idx].split(':').collect();
                assert_eq!(
                    vf.len(),
                    bf.len(),
                    "[{label}] sample {s_idx} field count mismatch at idx {i}\n  vcf: {v}\n  bcf: {b}"
                );
                for (f_idx, (vs, bs)) in vf.iter().zip(bf.iter()).enumerate() {
                    let ok = if f_idx == 0 {
                        normalize_gt_display(vs) == normalize_gt_display(bs)
                    } else {
                        approx_csv_eq(vs, bs)
                    };
                    assert!(
                        ok,
                        "[{label}] sample {s_idx} field {f_idx} mismatch ({vs} vs {bs}) at idx {i}\n  vcf: {v}\n  bcf: {b}"
                    );
                }
            }
        }
    }
    Ok(())
}

/// Asserts stateless `--pvcf` structural and genotyping parity against a fresh baseline.
///
/// - `label`: human-readable description of the mode being verified.
/// - `expected_path`: fresh single-shot baseline output.
/// - `actual_path`: stateless `--pvcf` output to compare against `expected_path`.
/// - `hop_bases`: ordered list of `(base_pvcf_path, num_samples_in_base)` for each `--pvcf`
///   hop (1 entry for single-hop, 2 entries `[base, hop1]` for 2-hop). A sample `s_idx` that
///   belonged to hop `h`'s base (with `s_idx < num_samples_in_base`) may be missing (`./.` / `.`)
///   with `RNC=PP/P/MM/M` (or inherited `II/I` from an earlier hop) only if the site was absent
///   from that hop's base pVCF.
fn assert_pvcf_gt_ps_parity(
    label: &str,
    expected_path: &Path,
    actual_path: &Path,
    hop_bases: &[(&Path, usize)],
) -> Result<()> {
    let (exp_headers, expected) = read_canonical_records(expected_path)?;
    let (act_headers, actual) = read_canonical_records(actual_path)?;
    assert_chrom_header_matches(label, &exp_headers, &act_headers);

    let hop_site_sets: Vec<(HashSet<(String, String)>, usize)> = hop_bases
        .iter()
        .map(|(path, n_base)| -> Result<_> {
            let (_, recs) = read_canonical_records(path)?;
            let sites = recs
                .iter()
                .map(|l| {
                    let mut it = l.split('\t');
                    (
                        it.next().unwrap_or("").to_string(),
                        it.next().unwrap_or("").to_string(),
                    )
                })
                .collect();
            Ok((sites, *n_base))
        })
        .collect::<Result<_>>()?;

    assert_eq!(
        expected.len(),
        actual.len(),
        "[{label}] record count mismatch: expected {} vs actual {}",
        expected.len(),
        actual.len()
    );

    for (i, (exp, act)) in expected.iter().zip(actual.iter()).enumerate() {
        let ec: Vec<&str> = exp.split('\t').collect();
        let ac: Vec<&str> = act.split('\t').collect();
        for col_idx in [0, 1, 3, 4] {
            assert_eq!(
                ec[col_idx], ac[col_idx],
                "[{label}] site col {col_idx} mismatch at idx {i}\n  expected: {exp}\n  actual:   {act}"
            );
        }

        let site_key = (ec[0].to_string(), ec[1].to_string());
        let e_fmt: Vec<&str> = ec[8].split(':').collect();
        let a_fmt: Vec<&str> = ac[8].split(':').collect();
        let e_ps_idx = e_fmt.iter().position(|&k| k == "PS");
        let a_ps_idx = a_fmt.iter().position(|&k| k == "PS");
        let a_rnc_idx = a_fmt.iter().position(|&k| k == "RNC");

        for s_idx in 0..(ec.len() - 9) {
            let ef: Vec<&str> = ec[9 + s_idx].split(':').collect();
            let af: Vec<&str> = ac[9 + s_idx].split(':').collect();
            let e_gt = normalize_gt_display(ef[0]);
            let a_gt = normalize_gt_display(af[0]);
            let e_ps = e_ps_idx.and_then(|k| ef.get(k).copied()).unwrap_or(".");
            let a_ps = a_ps_idx.and_then(|k| af.get(k).copied()).unwrap_or(".");
            if e_gt == a_gt && e_ps == a_ps {
                continue;
            }
            let a_rnc = a_rnc_idx.and_then(|k| af.get(k).copied()).unwrap_or(".");
            let is_missing_gt = a_gt == "./." || a_gt == ".";
            let allowed_unobserved = is_missing_gt
                && hop_site_sets.iter().enumerate().any(|(h_idx, (sites, n_base))| {
                    let is_last_hop = h_idx + 1 == hop_site_sets.len();
                    let rnc_ok = if is_last_hop {
                        matches!(a_rnc, "PP" | "P" | "MM" | "M")
                    } else {
                        matches!(a_rnc, "PP" | "P" | "MM" | "M" | "II" | "I")
                    };
                    s_idx < *n_base && !sites.contains(&site_key) && rnc_ok
                });
            assert!(
                allowed_unobserved,
                "[{label}] GT/PS mismatch at idx {i} ({}:{}, sample={s_idx})\n  expected GT/PS: {e_gt} / {e_ps}\n  actual   GT/PS: {a_gt} / {a_ps} (RNC={a_rnc})\n  full exp: {exp}\n  full act: {act}",
                ec[0], ec[1]
            );
        }
    }
    Ok(())
}

/// Checks VCF spec and genotyping invariants on a merged output file.
///
/// Validates:
/// - `INFO/HWE` and `INFO/ExcHet` declare `Number=A`, match `ALT.len()`, and lie in `[0, 1]`.
/// - `INFO/AC` sum <= `INFO/AN` and `INFO/NS` <= `num_samples`.
/// - Every called `GT` allele index is within `0..=ALT.len()`.
/// - Under `no_spanning_deletions`, no `*` allele appears in `ALT`.
/// - Under `local_alleles`, `LAA` indices are in `1..=ALT.len()` and `LAD`/`LVAF`/`LPL`
///   cardinalities match VCFv4.5 (`LR`, `LA`, `LG`).
fn assert_vcf_invariants(
    label: &str,
    path: &Path,
    num_samples: usize,
    local_alleles: bool,
    no_spanning_deletions: bool,
) -> Result<()> {
    let (headers, records) = read_canonical_records(path)?;
    assert!(
        !records.is_empty(),
        "[{label}] expected non-empty output records"
    );

    let has_hwe_number_a = headers
        .iter()
        .any(|h| h.starts_with("##INFO=<ID=HWE,Number=A,"));
    let has_exchet_number_a = headers
        .iter()
        .any(|h| h.starts_with("##INFO=<ID=ExcHet,Number=A,"));
    assert!(
        has_hwe_number_a && has_exchet_number_a,
        "[{label}] INFO/HWE and INFO/ExcHet must declare Number=A"
    );
    if local_alleles {
        assert!(
            headers.iter().any(|h| h == "##fileformat=VCFv4.5"),
            "[{label}] --local-alleles output must declare ##fileformat=VCFv4.5"
        );
    }

    for rec in &records {
        let cols: Vec<&str> = rec.split('\t').collect();
        assert_eq!(
            cols.len(),
            9 + num_samples,
            "[{label}] bad column count: {rec}"
        );
        let alts: Vec<&str> = cols[4].split(',').collect();
        let n_alt = alts.len();
        if no_spanning_deletions {
            assert!(
                !alts.contains(&"*"),
                "[{label}] unexpected `*` ALT under --no-spanning-deletions: {rec}"
            );
        }

        let mut saw_ns = false;
        let mut saw_hwe = false;
        let mut saw_exchet = false;
        let mut an: Option<usize> = None;
        let mut ac_sum: Option<usize> = None;
        for item in cols[7].split(';') {
            if let Some((k, v)) = item.split_once('=') {
                match k {
                    "NS" => {
                        saw_ns = true;
                        let ns: usize = v.parse()?;
                        assert!(
                            ns <= num_samples,
                            "[{label}] NS={ns} > {num_samples}: {rec}"
                        );
                    }
                    "AN" => an = Some(v.parse()?),
                    "AC" => {
                        let vals: Vec<usize> = v
                            .split(',')
                            .map(|x| x.parse::<usize>())
                            .collect::<std::result::Result<_, _>>()?;
                        assert_eq!(vals.len(), n_alt, "[{label}] AC len != ALT len: {rec}");
                        ac_sum = Some(vals.iter().sum());
                    }
                    "HWE" | "ExcHet" => {
                        if k == "HWE" {
                            saw_hwe = true;
                        } else {
                            saw_exchet = true;
                        }
                        let vals: Vec<&str> = v.split(',').collect();
                        assert_eq!(vals.len(), n_alt, "[{label}] {k} len != ALT len: {rec}");
                        for raw in vals {
                            if raw != "." {
                                let f: f64 = raw.parse()?;
                                assert!(
                                    (0.0..=1.0001).contains(&f),
                                    "[{label}] {k}={raw} out of [0,1]: {rec}"
                                );
                            }
                        }
                    }
                    _ => {}
                }
            }
        }
        assert!(
            saw_ns && an.is_some() && ac_sum.is_some() && saw_hwe && saw_exchet,
            "[{label}] missing required INFO tags (NS/AN/AC/HWE/ExcHet): {rec}"
        );
        let (an_val, ac_val) = (an.unwrap(), ac_sum.unwrap());
        assert!(
            ac_val <= an_val,
            "[{label}] sum(AC)={ac_val} > AN={an_val}: {rec}"
        );

        let fmt_keys: Vec<&str> = cols[8].split(':').collect();
        assert_eq!(
            fmt_keys[0], "GT",
            "[{label}] GT must be first FORMAT key: {rec}"
        );
        let laa_idx = fmt_keys.iter().position(|&k| k == "LAA");
        let lad_idx = fmt_keys.iter().position(|&k| k == "LAD");
        let lvaf_idx = fmt_keys.iter().position(|&k| k == "LVAF");
        let lpl_idx = fmt_keys.iter().position(|&k| k == "LPL");
        if local_alleles {
            assert!(
                laa_idx.is_some() && lad_idx.is_some() && lvaf_idx.is_some() && lpl_idx.is_some(),
                "[{label}] --local-alleles record missing LAA/LAD/LVAF/LPL in FORMAT: {rec}"
            );
        }

        for sample_str in &cols[9..] {
            let fields: Vec<&str> = sample_str.split(':').collect();
            let gt = normalize_gt_display(fields[0]);
            let gt_alleles: Vec<&str> = gt.split(['/', '|']).collect();
            let is_haploid = gt_alleles.len() == 1;
            let mut called_alts = Vec::new();
            for a in &gt_alleles {
                if *a != "." {
                    let idx: usize = a
                        .parse()
                        .with_context(|| format!("[{label}] invalid GT allele {a:?}: {rec}"))?;
                    assert!(
                        idx <= n_alt,
                        "[{label}] GT allele {idx} > ALT.len()={n_alt}: {rec}"
                    );
                    if idx > 0 {
                        called_alts.push(idx);
                    }
                }
            }
            if local_alleles {
                let laa_vals: Vec<usize> = laa_idx
                    .and_then(|i| fields.get(i))
                    .filter(|s| **s != ".")
                    .map(|s| {
                        s.split(',')
                            .map(|x| x.parse::<usize>())
                            .collect::<std::result::Result<Vec<_>, _>>()
                    })
                    .transpose()?
                    .unwrap_or_default();
                for &idx in &laa_vals {
                    assert!(
                        (1..=n_alt).contains(&idx),
                        "[{label}] LAA index {idx} out of 1..={n_alt}: {rec}"
                    );
                }
                for &alt_idx in &called_alts {
                    assert!(
                        laa_vals.contains(&alt_idx),
                        "[{label}] called GT allele {alt_idx} missing from LAA={laa_vals:?}: {rec}"
                    );
                }
                let local_r = laa_vals.len() + 1;
                let lad_val = lad_idx.and_then(|i| fields.get(i)).filter(|s| **s != ".");
                let lvaf_val = lvaf_idx.and_then(|i| fields.get(i)).filter(|s| **s != ".");
                let lpl_val = lpl_idx.and_then(|i| fields.get(i)).filter(|s| **s != ".");
                if !laa_vals.is_empty() {
                    assert!(
                        lad_val.is_some() && lvaf_val.is_some() && lpl_val.is_some(),
                        "[{label}] non-empty LAA={laa_vals:?} missing LAD/LVAF/LPL: {rec}"
                    );
                }
                if let Some(v) = lad_val {
                    assert_eq!(
                        v.split(',').count(),
                        local_r,
                        "[{label}] LAD cardinality != LAA+1: {rec}"
                    );
                }
                if let Some(v) = lvaf_val {
                    assert_eq!(
                        v.split(',').count(),
                        laa_vals.len(),
                        "[{label}] LVAF cardinality != LAA: {rec}"
                    );
                }
                if let Some(v) = lpl_val {
                    let expected_lg = if is_haploid {
                        local_r
                    } else {
                        local_r * (local_r + 1) / 2
                    };
                    assert_eq!(
                        v.split(',').count(),
                        expected_lg,
                        "[{label}] LPL cardinality != expected LG ({expected_lg}): {rec}"
                    );
                }
            }
        }
    }
    Ok(())
}

/// Shared options controlling a parity test run.
#[derive(Clone)]
struct ParityOpts {
    /// Emit VCFv4.5 Local Alleles (`--local-alleles`) instead of dense VCFv4.2.
    local_alleles: bool,
    /// Write `.bcf` output (with `.csi`) when `true`, or `.vcf.gz` (with `.tbi`) when `false`.
    use_bcf: bool,
    /// Enable `*` spanning deletion alleles (`false` exercises `--no-spanning-deletions`).
    spanning_deletions: bool,
    /// Micro-window / `.glst` tile size in bp.
    window_size: u32,
    /// Optional alternate window size for `--pvcf --store` tile re-windowing parity.
    mismatched_store_window: Option<u32>,
    /// When `true`, also verifies single-hop and 2-hop stateless `--pvcf` parity.
    check_stateless_pvcf: bool,
    /// Comma-separated haploid contig names (e.g. `"chrY"`).
    haploid_contigs: &'static str,
}

impl ParityOpts {
    /// Output filename extension corresponding to `self.use_bcf`.
    fn ext(&self) -> &'static str {
        if self.use_bcf { "bcf" } else { "vcf.gz" }
    }

    /// Constructs a `MergeConfig` with `inputs`, `output`, and optional incremental/region overrides.
    fn merge_config(
        &self,
        inputs: Vec<PathBuf>,
        output: PathBuf,
        base_pvcf: Option<PathBuf>,
        input_store: Option<PathBuf>,
        write_store: Option<PathBuf>,
        target_regions: Option<TargetRegions>,
    ) -> MergeConfig {
        let is_bcf = output
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("bcf"));
        let mut ploidy_config = PloidyConfig::new();
        if !self.haploid_contigs.is_empty() {
            ploidy_config.add_haploid_contigs_str(self.haploid_contigs);
        }
        MergeConfig {
            input_gvcfs: inputs,
            output_vcf: output,
            base_pvcf,
            input_store,
            write_store,
            index_format: if is_bcf {
                OutputIndexFormat::Csi
            } else {
                OutputIndexFormat::Tbi
            },
            target_regions,
            ploidy_config,
            filter_config: FilterConfig {
                local_alleles: self.local_alleles,
                spanning_deletions: self.spanning_deletions,
                emit_rnc: true,
                extra_info: ExtraInfoFlags::ALL,
                ..FilterConfig::default()
            },
            macro_region_size: 100_000,
            window_size: self.window_size,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
        }
    }
}

type ContigSeqs<'a> = &'a [(&'a str, &'a [u8])];

/// Parses every exported `.g.vcf.gz` via `noodles::vcf` and verifies that:
/// 1. Every `<*>` reference block carries the exact reference base from `expected_contigs`
///    (when `--fasta` was provided) or `"N"` (when `--fasta` was omitted).
/// 2. Samples whose original input gVCFs never emitted `MED_DP` on `<*>` blocks (default
///    DeepVariant / legacy `DP`+`MIN_DP`) do not have `MED_DP` fabricated on export, while
///    cohorts containing `MED_DP` ref-block samples preserve `MED_DP` on export.
///
/// - `label`: assertion context prefix.
/// - `input_paths`: original input `.g.vcf.gz` paths used to determine which samples emit `MED_DP`.
/// - `exported_paths`: `.g.vcf.gz` files emitted by `run_export_gvcf_pipeline`.
/// - `expected_contigs`: `Some(&[(contig_name, ascii_bases)])` for `--fasta` exports, or `None` for `REF=N`.
fn assert_exported_gvcf_records(
    label: &str,
    input_paths: &[PathBuf],
    exported_paths: &[PathBuf],
    expected_contigs: Option<ContigSeqs<'_>>,
) -> Result<()> {
    let mut input_med_dp_samples = HashSet::new();
    for input_path in input_paths {
        let (samples, input_recs) = read_canonical_records(input_path)?;
        let has_med_dp = input_recs.iter().any(|rec| {
            let mut cols = rec.split('\t');
            let alt_col = cols.nth(4).unwrap_or("");
            let format_col = cols.nth(3).unwrap_or("");
            alt_col == "<*>" && format_col.split(':').any(|k| k == "MED_DP")
        });
        if has_med_dp && let Some(sample) = samples.first() {
            input_med_dp_samples.insert(sample.clone());
        }
    }

    let mut saw_ref_block = false;
    let mut saw_med_dp_export = false;
    for exported_path in exported_paths {
        let (samples, gvcf_recs) = read_canonical_records(exported_path)?;
        let sample_name = samples.first().map(String::as_str).unwrap_or("");
        let allow_med_dp = input_med_dp_samples.contains(sample_name);
        for rec in &gvcf_recs {
            let mut cols = rec.split('\t');
            let chrom = cols.next().unwrap_or("");
            let pos: usize = cols.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let _id = cols.next();
            let ref_col = cols.next().unwrap_or("");
            let alt_col = cols.next().unwrap_or("");
            let format_col = cols.nth(3).unwrap_or("");
            if alt_col == "<*>" {
                saw_ref_block = true;
                if let Some(contigs) = expected_contigs {
                    let seq = contigs
                        .iter()
                        .find_map(|&(name, bases)| (name == chrom).then_some(bases))
                        .unwrap_or_else(|| {
                            panic!("[{label}] unexpected contig '{chrom}' in exported gVCF: {rec}")
                        });
                    assert!(
                        pos >= 1 && pos <= seq.len(),
                        "[{label}] exported <*> pos {pos} out of bounds for {chrom} (len {}): {rec}",
                        seq.len()
                    );
                    let expected_base = seq[pos - 1].to_ascii_uppercase() as char;
                    assert_eq!(
                        ref_col,
                        expected_base.to_string(),
                        "[{label}] --fasta export REF mismatch at {chrom}:{pos}: {rec}"
                    );
                } else {
                    assert_eq!(
                        ref_col, "N",
                        "[{label}] no-FASTA export must emit REF=N on <*> block: {rec}"
                    );
                }
                let has_med_dp = format_col.split(':').any(|k| k == "MED_DP");
                if has_med_dp {
                    assert!(
                        allow_med_dp,
                        "[{label}] sample '{sample_name}' fabricated MED_DP on exported <*> block: {rec}"
                    );
                    saw_med_dp_export = true;
                }
            }
        }
    }
    assert!(
        saw_ref_block,
        "[{label}] expected at least one <*> ref block in exported gVCFs"
    );
    if !input_med_dp_samples.is_empty() {
        assert!(
            saw_med_dp_export,
            "[{label}] expected at least one exported <*> ref block to preserve MED_DP"
        );
    }
    Ok(())
}

/// Runs all lossless `.glst` store modes (including `--write-gvcfs` export-then-remerge, plus
/// optional stateless `--pvcf` checks) on `(base_inputs, add_inputs)` and asserts exact
/// record-for-record parity against fresh merging.
///
/// - `dir`: temporary working directory for intermediate files.
/// - `tag`: unique filename and assertion prefix.
/// - `base_inputs`: initial cohort gVCFs used to build the base pVCF and `.glst` store.
/// - `add_inputs`: newly added cohort gVCFs.
/// - `export_fasta`: optional `(fasta_path, contigs)` passed to `--write-gvcfs` and used to verify
///   exact `<*>` `REF` bases (`None` exercises the `REF=N` fallback).
/// - `opts`: shared merge, format, window-size, and mode flags.
fn verify_store_and_pvcf_modes(
    dir: &Path,
    tag: &str,
    base_inputs: &[PathBuf],
    add_inputs: &[PathBuf],
    export_fasta: Option<(&Path, ContigSeqs<'_>)>,
    opts: &ParityOpts,
) -> Result<()> {
    let ext = opts.ext();
    let mut all_inputs = base_inputs.to_vec();
    all_inputs.extend_from_slice(add_inputs);
    let total_samples = all_inputs.len();

    // 0. Fresh single-shot merge baseline + VCF spec invariants.
    let fresh_out = dir.join(format!("{tag}_fresh.{ext}"));
    run_merge_pipeline(&opts.merge_config(all_inputs.clone(), fresh_out.clone(), None, None, None, None))?;
    assert_vcf_invariants(
        &format!("{tag}/fresh"),
        &fresh_out,
        total_samples,
        opts.local_alleles,
        !opts.spanning_deletions,
    )?;

    // Build base pVCF + base .glst store together.
    let base_out = dir.join(format!("{tag}_base.{ext}"));
    let store_path = dir.join(format!("{tag}_cohort.glst"));
    run_merge_pipeline(&opts.merge_config(
        base_inputs.to_vec(),
        base_out.clone(),
        None,
        None,
        Some(store_path.clone()),
        None,
    ))?;

    // 1. `--store` read-only merge.
    let store_ro_out = dir.join(format!("{tag}_store_ro.{ext}"));
    run_merge_pipeline(&opts.merge_config(
        add_inputs.to_vec(),
        store_ro_out.clone(),
        None,
        Some(store_path.clone()),
        None,
        None,
    ))?;
    assert_records_identical(&format!("{tag}/store_ro"), &fresh_out, &store_ro_out)?;

    // 2. Hybrid `--pvcf --store` at matching window_size.
    let pvcf_store_out = dir.join(format!("{tag}_pvcf_store.{ext}"));
    run_merge_pipeline(&opts.merge_config(
        add_inputs.to_vec(),
        pvcf_store_out.clone(),
        Some(base_out.clone()),
        Some(store_path.clone()),
        None,
        None,
    ))?;
    assert_records_identical(&format!("{tag}/pvcf_store"), &fresh_out, &pvcf_store_out)?;

    // 3. Optional `--pvcf --store` with mismatched window_size != tile_size.
    if let Some(alt_ws) = opts.mismatched_store_window {
        let alt_opts = ParityOpts {
            window_size: alt_ws,
            ..opts.clone()
        };
        let fresh_alt_out = dir.join(format!("{tag}_fresh_alt.{ext}"));
        run_merge_pipeline(&alt_opts.merge_config(all_inputs.clone(), fresh_alt_out.clone(), None, None, None, None))?;
        let pvcf_store_alt = dir.join(format!("{tag}_pvcf_store_alt.{ext}"));
        run_merge_pipeline(&alt_opts.merge_config(
            add_inputs.to_vec(),
            pvcf_store_alt.clone(),
            Some(base_out.clone()),
            Some(store_path.clone()),
            None,
            None,
        ))?;
        assert_records_identical(
            &format!("{tag}/pvcf_store_alt_ws"),
            &fresh_alt_out,
            &pvcf_store_alt,
        )?;
    }

    // 4. `--store --write-store` in-place append + store-only re-export (0 new gVCFs).
    let store_append_out = dir.join(format!("{tag}_store_append.{ext}"));
    run_merge_pipeline(&opts.merge_config(
        add_inputs.to_vec(),
        store_append_out.clone(),
        None,
        Some(store_path.clone()),
        Some(store_path.clone()),
        None,
    ))?;
    assert_records_identical(&format!("{tag}/store_append"), &fresh_out, &store_append_out)?;

    let store_reexport_out = dir.join(format!("{tag}_store_reexport.{ext}"));
    run_merge_pipeline(&opts.merge_config(
        Vec::new(),
        store_reexport_out.clone(),
        None,
        Some(store_path.clone()),
        None,
        None,
    ))?;
    assert_records_identical(&format!("{tag}/store_reexport"), &fresh_out, &store_reexport_out)?;

    // 4b. `--write-gvcfs` export from the multi-batch appended `.glst` store, validate exported
    //     `.g.vcf.gz` files with `noodles::vcf` (checking exact `<*>` REF bases), and assert fresh
    //     re-merge matches `fresh_out`.
    let export_dir = dir.join(format!("{tag}_exported_gvcfs"));
    let export_stats = run_export_gvcf_pipeline(&ExportGvcfConfig {
        store_path,
        output_dir: export_dir,
        fasta_path: export_fasta.map(|(p, _)| p.to_path_buf()),
        samples: None,
        target_regions: None,
        index_format: OutputIndexFormat::Tbi,
        compression_level: 1,
        macro_region_size: opts.window_size * 2,
        memory_budget_bytes: None,
        verbose: false,
    })?;
    assert_eq!(
        export_stats.num_samples, total_samples,
        "[{tag}/export_gvcf] unexpected exported sample count"
    );
    assert_eq!(
        export_stats.output_paths.len(),
        total_samples,
        "[{tag}/export_gvcf] missing exported .g.vcf.gz files"
    );
    assert_eq!(
        export_stats.index_paths.len(),
        total_samples,
        "[{tag}/export_gvcf] missing exported .tbi index files"
    );
    assert_exported_gvcf_records(
        &format!("{tag}/export_gvcf"),
        &all_inputs,
        &export_stats.output_paths,
        export_fasta.map(|(_, contigs)| contigs),
    )?;
    let export_remerge_out = dir.join(format!("{tag}_export_remerge.{ext}"));
    run_merge_pipeline(&opts.merge_config(
        export_stats.output_paths,
        export_remerge_out.clone(),
        None,
        None,
        None,
        None,
    ))?;
    assert_records_identical(
        &format!("{tag}/export_gvcf_remerge"),
        &fresh_out,
        &export_remerge_out,
    )?;

    // 5. Optional stateless `--pvcf` (single-hop and 2-hop chained).
    if opts.check_stateless_pvcf {
        let pvcf_out = dir.join(format!("{tag}_pvcf.{ext}"));
        run_merge_pipeline(&opts.merge_config(
            add_inputs.to_vec(),
            pvcf_out.clone(),
            Some(base_out.clone()),
            None,
            None,
            None,
        ))?;
        assert_vcf_invariants(
            &format!("{tag}/pvcf"),
            &pvcf_out,
            total_samples,
            opts.local_alleles,
            !opts.spanning_deletions,
        )?;
        assert_pvcf_gt_ps_parity(
            &format!("{tag}/pvcf"),
            &fresh_out,
            &pvcf_out,
            &[(base_out.as_path(), base_inputs.len())],
        )?;

        if add_inputs.len() >= 2 {
            let hop1_out = dir.join(format!("{tag}_pvcf_hop1.{ext}"));
            run_merge_pipeline(&opts.merge_config(
                vec![add_inputs[0].clone()],
                hop1_out.clone(),
                Some(base_out.clone()),
                None,
                None,
                None,
            ))?;
            let hop2_out = dir.join(format!("{tag}_pvcf_hop2.{ext}"));
            run_merge_pipeline(&opts.merge_config(
                add_inputs[1..].to_vec(),
                hop2_out.clone(),
                Some(hop1_out.clone()),
                None,
                None,
                None,
            ))?;
            assert_vcf_invariants(
                &format!("{tag}/pvcf_2hop"),
                &hop2_out,
                total_samples,
                opts.local_alleles,
                !opts.spanning_deletions,
            )?;
            assert_pvcf_gt_ps_parity(
                &format!("{tag}/pvcf_2hop"),
                &fresh_out,
                &hop2_out,
                &[
                    (base_out.as_path(), base_inputs.len()),
                    (hop1_out.as_path(), base_inputs.len() + 1),
                ],
            )?;
        }
    }

    Ok(())
}

/// Generates a synthetic DeepVariant-style gVCF for one sample across diploid `chr1` and
/// haploid `chrY`, densely packing multi-allelics, long overlapping deletions, phased `PS`
/// blocks, multi-base `./.` no-call records, and ref-block boundaries across `window_size`.
///
/// - `rng`: deterministic PRNG stream.
/// - `sample_name`: sample ID placed in `#CHROM` header.
/// - `chr1_ref`: synthetic reference bases for `chr1`.
/// - `chry_ref`: synthetic reference bases for haploid `chrY`.
/// - `is_long_read`: when `true`, emits `##DeepVariant_model_type=PACBIO`, phased `PS` blocks
///   more frequently, and `MED_DP` on ref blocks (`GT:GQ:MIN_DP:MED_DP:PL`); when `false`,
///   declares `MED_DP` in the header while emitting default DeepVariant `GT:GQ:MIN_DP:PL` ref
///   blocks (in real DeepVariant, `--include_med_dp` is an orthogonal flag across instruments).
fn generate_random_gvcf(
    rng: &mut SplitMix64,
    sample_name: &str,
    chr1_ref: &[u8],
    chry_ref: &[u8],
    is_long_read: bool,
) -> String {
    let mut out = String::with_capacity(8192);
    out.push_str("##fileformat=VCFv4.2\n");
    out.push_str("##FORMAT=<ID=MED_DP,Number=1,Type=Integer,Description=\"Median DP\">\n");
    out.push_str(&format!("##contig=<ID=chr1,length={}>\n", chr1_ref.len()));
    out.push_str(&format!("##contig=<ID=chrY,length={}>\n", chry_ref.len()));
    if is_long_read {
        out.push_str("##DeepVariant_model_type=PACBIO\n");
    }
    out.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n"
    ));

    let emit_contig = |out: &mut String,
                       rng: &mut SplitMix64,
                       chrom: &str,
                       seq: &[u8],
                       haploid: bool| {
        let len = seq.len();
        let mut pos: usize = 1;
        let mut active_ps: u32 = 1;

        while pos <= len {
            if rng.chance(1, 14) {
                active_ps = pos as u32;
            }
            let roll = rng.range(100);
            if roll < 42 {
                let block_len = 3 + rng.range(58);
                let end = (pos + block_len - 1).min(len);
                let dp = 12 + rng.range(30);
                let min_dp = (dp - rng.range(6).min(dp - 1)).max(1);
                let gq = 15 + rng.range(45);
                // Long-read samples emit `MED_DP` on ref blocks; short-read samples declare
                // `MED_DP` in the header while emitting `GT:GQ:MIN_DP:PL` (default DeepVariant).
                if haploid {
                    if is_long_read {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP:MED_DP:PL\t0:{gq}:{min_dp}:{dp}:0,{gq}\n",
                            seq[pos - 1] as char
                        ));
                    } else {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP:PL\t0:{gq}:{min_dp}:0,{gq}\n",
                            seq[pos - 1] as char
                        ));
                    }
                } else {
                    let pl2 = gq * 10;
                    if is_long_read {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:{gq}:{min_dp}:{dp}:0,{gq},{pl2}\n",
                            seq[pos - 1] as char
                        ));
                    } else {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP:PL\t0/0:{gq}:{min_dp}:0,{gq},{pl2}\n",
                            seq[pos - 1] as char
                        ));
                    }
                }
                pos = end + 1;
                if rng.chance(1, 20) {
                    pos = (pos + 1 + rng.range(4)).min(len + 1);
                }
            } else if roll < 54 && pos + 8 < len {
                let ref_len = 1 + rng.range(7);
                let ref_str = std::str::from_utf8(&seq[pos - 1..pos - 1 + ref_len]).unwrap();
                let alt_str = std::str::from_utf8(&seq[pos - 1..pos]).unwrap();
                let alt_col = if ref_len > 1 {
                    format!("{alt_str},<*>")
                } else {
                    format!("{},<*>", alt_base(seq[pos - 1], rng.range(3)) as char)
                };
                if haploid {
                    out.push_str(&format!(
                        "{chrom}\t{pos}\t.\t{ref_str}\t{alt_col}\t0.0\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t.:0:4:2,2,0:0.5,0:0,0,50\n"
                    ));
                } else {
                    out.push_str(&format!(
                        "{chrom}\t{pos}\t.\t{ref_str}\t{alt_col}\t0.0\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t./.:0:4:2,2,0:0.5,0:0,0,0,50,50,99\n"
                    ));
                }
                pos += 1;
            } else if roll < 76 && pos + 25 < len {
                let del_len = 2 + rng.range(23);
                let ref_str = std::str::from_utf8(&seq[pos - 1..pos - 1 + del_len]).unwrap();
                let alt_str = std::str::from_utf8(&seq[pos - 1..pos]).unwrap();
                let dp = 16 + rng.range(24);
                let gq = 25 + rng.range(35);
                let qual = 35.0 + (rng.range(40) as f32);
                if haploid {
                    out.push_str(&format!(
                        "{chrom}\t{pos}\t.\t{ref_str}\t{alt_str},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:{gq}:{dp}:0,{dp},0:1,0:450,0,990\n"
                    ));
                } else {
                    let phased = is_long_read && rng.chance(3, 5);
                    let (gt, ad, vaf, pl) = match rng.range(4) {
                        0 => (
                            if phased { "0|1" } else { "0/1" },
                            format!("{},{},0", dp / 2, dp - dp / 2),
                            "0.5,0",
                            "420,0,450,480,500,990",
                        ),
                        1 => (
                            if phased { "1|0" } else { "0/1" },
                            format!("{},{},0", dp / 2, dp - dp / 2),
                            "0.5,0",
                            "420,0,450,480,500,990",
                        ),
                        2 => (
                            if phased { "1|1" } else { "1/1" },
                            format!("0,{dp},0"),
                            "1,0",
                            "600,80,0,620,90,990",
                        ),
                        _ => (
                            "0/1",
                            format!("{},{},0", dp / 2, dp - dp / 2),
                            "0.5,0",
                            "400,0,420,460,480,990",
                        ),
                    };
                    if phased {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{ref_str}\t{alt_str},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t{gt}:{gq}:{dp}:{ad}:{vaf}:{pl}:{active_ps}\n"
                        ));
                    } else {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{ref_str}\t{alt_str},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{dp}:{ad}:{vaf}:{pl}\n"
                        ));
                    }
                }
                pos += 1 + rng.range(del_len.min(6));
            } else {
                let ref_b = seq[pos - 1];
                let a1 = alt_base(ref_b, rng.range(3)) as char;
                let a2 = alt_base(ref_b, rng.range(3) + 1) as char;
                let is_ins = rng.chance(1, 4);
                let alt1 = if is_ins {
                    format!("{}{a1}", ref_b as char)
                } else {
                    a1.to_string()
                };
                let dp = 16 + rng.range(24);
                let gq = 20 + rng.range(40);
                let qual = 30.0 + (rng.range(50) as f32);
                if haploid {
                    out.push_str(&format!(
                        "{chrom}\t{pos}\t.\t{}\t{alt1},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:{gq}:{dp}:0,{dp},0:1,0:500,0,990\n",
                        ref_b as char
                    ));
                } else if !is_ins && a2 != a1 && rng.chance(1, 5) {
                    let phased = is_long_read && rng.chance(1, 2);
                    let gt = if phased { "1|2" } else { "1/2" };
                    if phased {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t{alt1},{a2},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t{gt}:{gq}:{dp}:0,{},{},0:0.5,0.5,0:600,450,420,450,0,420,650,500,500,990:{active_ps}\n",
                            ref_b as char,
                            dp / 2,
                            dp - dp / 2
                        ));
                    } else {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t{alt1},{a2},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{dp}:0,{},{},0:0.5,0.5,0:600,450,420,450,0,420,650,500,500,990\n",
                            ref_b as char,
                            dp / 2,
                            dp - dp / 2
                        ));
                    }
                } else {
                    let phased = is_long_read && rng.chance(1, 2);
                    let (gt, ad, vaf, pl) = match rng.range(3) {
                        0 => (
                            if phased { "0|1" } else { "0/1" },
                            format!("{},{},0", dp / 2, dp - dp / 2),
                            "0.5,0",
                            "420,0,440,480,500,990",
                        ),
                        1 => (
                            if phased { "1|0" } else { "0/1" },
                            format!("{},{},0", dp / 2, dp - dp / 2),
                            "0.5,0",
                            "420,0,440,480,500,990",
                        ),
                        _ => (
                            if phased { "1|1" } else { "1/1" },
                            format!("0,{dp},0"),
                            "1,0",
                            "600,90,0,620,100,990",
                        ),
                    };
                    if phased {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t{alt1},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t{gt}:{gq}:{dp}:{ad}:{vaf}:{pl}:{active_ps}\n",
                            ref_b as char
                        ));
                    } else {
                        out.push_str(&format!(
                            "{chrom}\t{pos}\t.\t{}\t{alt1},<*>\t{qual:.1}\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:{gq}:{dp}:{ad}:{vaf}:{pl}\n",
                            ref_b as char
                        ));
                    }
                }
                pos += 1;
            }
        }
    };

    emit_contig(&mut out, rng, "chr1", chr1_ref, false);
    emit_contig(&mut out, rng, "chrY", chry_ref, true);
    out
}

#[test]
fn test_parity_matrix_tricky_loci_all_modes_vcf42_and_vcf45() -> Result<()> {
    let dir = tempdir()?;
    let ref_seq = make_ref_sequence(0xABCD_1234, 2000);
    let r = |s: usize, e: usize| std::str::from_utf8(&ref_seq[s - 1..e]).unwrap().to_string();

    // S1 combines:
    // - unphased deletion (490..=515 crossing 500 bp window boundary) + phased deletion (505..=525, PS=480) [PR #20]
    // - 1/1 SNV (705) under 0/1 deletion (700..=712) -> must become 1/* [PR #18]
    // - 1/1 SNV (904) inside 1/1 deletion (900..=910) -> must stay 1/1 [PR #18 guard]
    // - 1-bp coverage gap at 1100 (0/0 at 1101..=2000) under S2's 11-bp deletion at 1100..=1110,
    //   producing a multi-base `./.` at 1100 in base pVCF that must not poison `0/0` at 1104 [PR #19]
    // - haploid chrY deletion (495..=510 crossing 500 bp window boundary)
    let s1_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
##contig=<ID=chrY,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=489\tGT:GQ:DP:MIN_DP:PL\t0/0:50:28:25:0,50,500
chr1\t490\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:24:12,12,0:0.5,0:400,0,420,450,470,990
chr1\t491\t.\tN\t<*>\t0\t.\tEND=504\tGT:GQ:DP:MIN_DP:PL\t0/0:45:20:20:0,45,450
chr1\t505\t.\t{}\t{},<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t1|0:35:16:8,8,0:0.5,0:350,0,380,400,420,990:480
chr1\t506\t.\tN\t<*>\t0\t.\tEND=699\tGT:GQ:DP:MIN_DP:PL\t0/0:45:20:20:0,45,450
chr1\t700\t.\t{}\t{},<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:26:13,13,0:0.5,0:450,0,470,500,520,990
chr1\t705\t.\t{}\t{},<*>\t40.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:30:12:0,12,0:1,0:300,36,0,320,40,990
chr1\t706\t.\tN\t<*>\t0\t.\tEND=899\tGT:GQ:DP:MIN_DP:PL\t0/0:48:26:24:0,48,480
chr1\t900\t.\t{}\t{},<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:55:24:0,24,0:1,0:600,72,0,620,80,990
chr1\t904\t.\t{}\t{},<*>\t35.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:25:10:0,10,0:1,0:250,30,0,270,35,990
chr1\t905\t.\tN\t<*>\t0\t.\tEND=1099\tGT:GQ:DP:MIN_DP:PL\t0/0:48:26:24:0,48,480
chr1\t1101\t.\tN\t<*>\t0\t.\tEND=2000\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chrY\t1\t.\tN\t<*>\t0\t.\tEND=494\tGT:GQ:DP:MIN_DP:PL\t0:45:20:18:0,45
chrY\t495\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:50:20:0,20,0:1,0:500,0,990
chrY\t496\t.\tN\t<*>\t0\t.\tEND=1000\tGT:GQ:DP:MIN_DP:PL\t0:45:20:18:0,45
",
        r(490, 515),
        r(490, 490),
        r(505, 525),
        r(505, 505),
        r(700, 712),
        r(700, 700),
        r(705, 705),
        alt_base(ref_seq[704], 0) as char,
        r(900, 910),
        r(900, 900),
        r(904, 904),
        alt_base(ref_seq[903], 0) as char,
        r(495, 510),
        r(495, 495),
    );

    let s2_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
##contig=<ID=chrY,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=509\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t510\t.\t{}\t{},<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:450,0,480,500,520,990
chr1\t511\t.\tN\t<*>\t0\t.\tEND=1099\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t1100\t.\t{}\t{},<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:500,0,520,540,560,990
chr1\t1101\t.\tN\t<*>\t0\t.\tEND=1103\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t1104\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:480,0,500,520,540,990
chr1\t1105\t.\tN\t<*>\t0\t.\tEND=2000\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chrY\t1\t.\tN\t<*>\t0\t.\tEND=501\tGT:GQ:DP:MIN_DP:PL\t0:45:22:20:0,45
chrY\t502\t.\t{}\t{},<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:45:22:0,22,0:1,0:450,0,990
chrY\t503\t.\tN\t<*>\t0\t.\tEND=1000\tGT:GQ:DP:MIN_DP:PL\t0:45:22:20:0,45
",
        r(510, 510),
        alt_base(ref_seq[509], 0) as char,
        r(1100, 1110),
        r(1100, 1100),
        r(1104, 1104),
        alt_base(ref_seq[1103], 0) as char,
        r(502, 502),
        alt_base(ref_seq[501], 0) as char,
    );

    let s3_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
##contig=<ID=chrY,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=509\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t510\t.\t{}\t{},<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:450,0,480,500,520,990
chr1\t511\t.\tN\t<*>\t0\t.\tEND=1099\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t1100\t.\t{}\t{},<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:500,0,520,540,560,990
chr1\t1101\t.\tN\t<*>\t0\t.\tEND=1299\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t1300\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:26:13,13,0:0.5,0:450,0,470,500,520,990
chr1\t1301\t.\tN\t<*>\t0\t.\tEND=2000\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chrY\t1\t.\tN\t<*>\t0\t.\tEND=1000\tGT:GQ:DP:MIN_DP:PL\t0:48:24:22:0,48
",
        r(510, 510),
        alt_base(ref_seq[509], 1) as char,
        r(1100, 1110),
        r(1100, 1100),
        r(1300, 1300),
        alt_base(ref_seq[1299], 0) as char,
    );

    let s4_vcf = format!(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
##contig=<ID=chrY,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS4
chr1\t1\t.\tN\t<*>\t0\t.\tEND=704\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t705\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:26:13,13,0:0.5,0:450,0,470,500,520,990
chr1\t706\t.\tN\t<*>\t0\t.\tEND=1103\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t1104\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:28:0,28,0:1,0:600,84,0,620,90,990
chr1\t1105\t.\tN\t<*>\t0\t.\tEND=1399\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chr1\t1400\t.\t{}\t{},<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:450,0,470,500,520,990
chr1\t1401\t.\tN\t<*>\t0\t.\tEND=2000\tGT:GQ:DP:MIN_DP:PL\t0/0:50:30:28:0,50,500
chrY\t1\t.\tN\t<*>\t0\t.\tEND=501\tGT:GQ:DP:MIN_DP:PL\t0:45:20:18:0,45
chrY\t502\t.\t{}\t{},<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:40:18:0,18,0:1,0:400,0,990
chrY\t503\t.\tN\t<*>\t0\t.\tEND=1000\tGT:GQ:DP:MIN_DP:PL\t0:45:20:18:0,45
",
        r(705, 705),
        alt_base(ref_seq[704], 1) as char,
        r(1104, 1104),
        alt_base(ref_seq[1103], 1) as char,
        r(1400, 1400),
        alt_base(ref_seq[1399], 0) as char,
        r(502, 502),
        alt_base(ref_seq[501], 1) as char,
    );

    let paths: Vec<PathBuf> = [
        ("S1.g.vcf.gz", s1_vcf),
        ("S2.g.vcf.gz", s2_vcf),
        ("S3.g.vcf.gz", s3_vcf),
        ("S4.g.vcf.gz", s4_vcf),
    ]
    .into_iter()
    .map(|(name, body)| {
        let p = dir.path().join(name);
        write_indexed_gvcf(&p, &body).map(|()| p)
    })
    .collect::<Result<_>>()?;

    let tricky_contigs: &[(&str, &[u8])] = &[("chr1", &ref_seq), ("chrY", &ref_seq[..1000])];
    let tricky_fa = dir.path().join("tricky_ref.fa");
    write_fasta_and_fai(&tricky_fa, tricky_contigs)?;

    for (local_alleles, use_bcf, export_fasta) in [
        (false, true, None),
        (true, false, Some((tricky_fa.as_path(), tricky_contigs))),
    ] {
        let tag = format!(
            "tricky_{}_{}",
            if local_alleles { "v45" } else { "v42" },
            if use_bcf { "bcf" } else { "vcf" }
        );
        let opts = ParityOpts {
            local_alleles,
            use_bcf,
            spanning_deletions: true,
            window_size: 500,
            mismatched_store_window: Some(300),
            check_stateless_pvcf: true,
            haploid_contigs: "chrY",
        };
        verify_store_and_pvcf_modes(
            dir.path(),
            &tag,
            &paths[..2],
            &paths[2..],
            export_fasta,
            &opts,
        )?;
    }

    // Verify PR #18/#19/#20 semantic expectations on S1.
    let (_, recs) = read_canonical_records(&dir.path().join("tricky_v45_vcf_fresh.vcf.gz"))?;
    let find_s1_gt = |records: &[String], pos: &str| -> String {
        records
            .iter()
            .find(|l| l.starts_with("chr1\t") && l.split('\t').nth(1) == Some(pos))
            .unwrap_or_else(|| panic!("missing chr1:{pos}"))
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .next()
            .unwrap()
            .to_string()
    };
    assert_eq!(find_s1_gt(&recs, "510"), "3|0", "PR #20: S1 must keep phased *|0");
    assert_eq!(find_s1_gt(&recs, "705"), "1/3", "PR #18: 1/1 under 0/1 del -> 1/*");
    assert_eq!(
        find_s1_gt(&recs, "904"),
        "1/1",
        "PR #18 guard: 1/1 under 1/1 del stays 1/1"
    );
    assert_eq!(
        find_s1_gt(&recs, "1104"),
        "0/0",
        "PR #19: multi-base ./. at 1100 must not poison 0/0 at 1104"
    );

    // Verify --no-spanning-deletions invariants, masking semantics, and --store parity (PR #17).
    let no_span_opts = ParityOpts {
        local_alleles: true,
        use_bcf: false,
        spanning_deletions: false,
        window_size: 500,
        mismatched_store_window: None,
        check_stateless_pvcf: false,
        haploid_contigs: "chrY",
    };
    verify_store_and_pvcf_modes(
        dir.path(),
        "tricky_nospan",
        &paths[..2],
        &paths[2..],
        None,
        &no_span_opts,
    )?;
    let (_, nospan_recs) =
        read_canonical_records(&dir.path().join("tricky_nospan_fresh.vcf.gz"))?;
    assert_eq!(
        find_s1_gt(&nospan_recs, "510"),
        "./.",
        "PR #17: --no-spanning-deletions must mask deletion-overlapped S1 to ./. (not 0/0)"
    );

    Ok(())
}

#[test]
fn test_parity_matrix_randomized_multiseed_store_fuzz() -> Result<()> {
    let dir = tempdir()?;

    // 4 deterministic seeds covering all 4 `(VCFv4.2/v4.5 x BCF/VCF.GZ)` combinations
    // (~1,600+ dense multi-allelic, spanning-deletion, phased, and haploid sites across 3x400 bp
    // windows), verifying exact parsed-record parity across all lossless `.glst` store modes
    // (`--store` read-only, `--pvcf --store`, in-place append, store-only re-export, and
    // `--write-gvcfs` export-then-remerge with and without `--fasta`).
    for (seed, local_alleles, use_bcf, use_fasta) in [
        (1u64, false, true, true),
        (2u64, true, true, true),
        (3u64, false, false, false),
        (4u64, true, false, true),
    ] {
        let seed_dir = dir.path().join(format!("seed_{seed}"));
        std::fs::create_dir_all(&seed_dir)?;
        let chr1_ref = make_ref_sequence(seed * 1009 + 17, 1200);
        let chry_ref = make_ref_sequence(seed * 2027 + 31, 600);
        let seed_contigs: &[(&str, &[u8])] = &[("chr1", &chr1_ref), ("chrY", &chry_ref)];
        let fa_path = seed_dir.join("ref.fa");
        if use_fasta {
            write_fasta_and_fai(&fa_path, seed_contigs)?;
        }
        let mut rng = SplitMix64::new(seed * 7919 + 3);

        let n_samples = 8;
        let mut gvcfs = Vec::with_capacity(n_samples);
        for s in 0..n_samples {
            let is_long_read = ((s + seed as usize) & 1) == 0;
            let text = generate_random_gvcf(
                &mut rng,
                &format!("SAMPLE_{seed}_{s}"),
                &chr1_ref,
                &chry_ref,
                is_long_read,
            );
            let path = seed_dir.join(format!("S{s}.g.vcf.gz"));
            write_indexed_gvcf(&path, &text)?;
            gvcfs.push(path);
        }

        let tag = format!(
            "seed{seed}_{}_{}",
            if local_alleles { "v45" } else { "v42" },
            if use_bcf { "bcf" } else { "vcf" }
        );
        let opts = ParityOpts {
            local_alleles,
            use_bcf,
            spanning_deletions: true,
            window_size: 400,
            mismatched_store_window: None,
            check_stateless_pvcf: false,
            haploid_contigs: "chrY",
        };
        verify_store_and_pvcf_modes(
            &seed_dir,
            &tag,
            &gvcfs[..5],
            &gvcfs[5..],
            use_fasta.then_some((fa_path.as_path(), seed_contigs)),
            &opts,
        )?;
    }

    Ok(())
}

#[test]
fn test_parity_matrix_vcf_bcf_and_region_slice_equivalence() -> Result<()> {
    let dir = tempdir()?;
    let chr1_ref = make_ref_sequence(0x55AA_9911, 2000);
    let chry_ref = make_ref_sequence(0x77BB_3344, 1000);
    let mut rng = SplitMix64::new(42_4242);

    let mut gvcfs = Vec::new();
    for s in 0..6 {
        let text = generate_random_gvcf(
            &mut rng,
            &format!("S{s}"),
            &chr1_ref,
            &chry_ref,
            s % 2 == 1,
        );
        let p = dir.path().join(format!("S{s}.g.vcf.gz"));
        write_indexed_gvcf(&p, &text)?;
        gvcfs.push(p);
    }

    let eq_contigs: &[(&str, &[u8])] = &[("chr1", &chr1_ref), ("chrY", &chry_ref)];
    let eq_fa = dir.path().join("eq_ref.fa");
    write_fasta_and_fai(&eq_fa, eq_contigs)?;

    for local_alleles in [false, true] {
        let tag = if local_alleles { "v45" } else { "v42" };
        let vcf_out = dir.path().join(format!("eq_{tag}.vcf.gz"));
        let bcf_out = dir.path().join(format!("eq_{tag}.bcf"));
        let store_path = dir.path().join(format!("eq_{tag}.glst"));

        let opts = ParityOpts {
            local_alleles,
            use_bcf: true,
            spanning_deletions: true,
            window_size: 500,
            mismatched_store_window: None,
            check_stateless_pvcf: false,
            haploid_contigs: "chrY",
        };

        // 1. `.vcf.gz` vs `.bcf` full-record equivalence.
        run_merge_pipeline(&opts.merge_config(
            gvcfs.clone(),
            vcf_out.clone(),
            None,
            None,
            Some(store_path.clone()),
            None,
        ))?;
        run_merge_pipeline(&opts.merge_config(
            gvcfs.clone(),
            bcf_out.clone(),
            None,
            None,
            None,
            None,
        ))?;
        assert_vcf_bcf_records_equivalent(&format!("vcf_vs_bcf/{tag}"), &vcf_out, &bcf_out)?;

        // 2. Region slice parity (`fresh` vs `--store` vs full-contig subset) across:
        //    - window-aligned `-r chr1:501-1000` and `-r chr1:1001-1500` (with left-edge spanning deletions)
        //    - non-window-aligned `-r chr1:480-1020` (Issue #26 right-edge deletion regression)
        //    - multi-interval `-R` (`chr1:480-1020` + `chr1:1200-1450`)
        let (_, full_bcf_recs) = read_canonical_records(&bcf_out)?;
        let region_cases: &[(&str, &[(u32, u32)])] = &[
            ("aligned_501_1000", &[(501, 1000)]),
            ("aligned_1001_1500", &[(1001, 1500)]),
            ("unaligned_480_1020", &[(480, 1020)]),
            ("multi_bed", &[(480, 1020), (1200, 1450)]),
        ];
        for (case_name, ivs) in region_cases {
            let mut regions = TargetRegions::new();
            for &(s, e) in *ivs {
                regions.add_interval("chr1", s, e)?;
            }
            let reg_fresh = dir.path().join(format!("reg_fresh_{case_name}_{tag}.bcf"));
            let reg_store = dir.path().join(format!("reg_store_{case_name}_{tag}.bcf"));
            run_merge_pipeline(&opts.merge_config(
                gvcfs.clone(),
                reg_fresh.clone(),
                None,
                None,
                None,
                Some(regions.clone()),
            ))?;
            run_merge_pipeline(&opts.merge_config(
                Vec::new(),
                reg_store.clone(),
                None,
                Some(store_path.clone()),
                None,
                Some(regions.clone()),
            ))?;
            assert_records_identical(
                &format!("region_slice/{case_name}/{tag}"),
                &reg_fresh,
                &reg_store,
            )?;

            // On window-aligned regions, `--write-gvcfs -r` export + `-r` fresh re-merge must
            // also match `reg_fresh` exactly (including when spanning deletions cross the left
            // window edge, as in `aligned_1001_1500`).
            if case_name.starts_with("aligned_") {
                let reg_export_dir = dir.path().join(format!("reg_export_{case_name}_{tag}"));
                let reg_export_stats = run_export_gvcf_pipeline(&ExportGvcfConfig {
                    store_path: store_path.clone(),
                    output_dir: reg_export_dir,
                    fasta_path: Some(eq_fa.clone()),
                    samples: None,
                    target_regions: Some(regions.clone()),
                    index_format: OutputIndexFormat::Tbi,
                    compression_level: 1,
                    macro_region_size: opts.window_size * 2,
                    memory_budget_bytes: None,
                    verbose: false,
                })?;
                assert_exported_gvcf_records(
                    &format!("region_slice/{case_name}_export/{tag}"),
                    &gvcfs,
                    &reg_export_stats.output_paths,
                    Some(eq_contigs),
                )?;
                let reg_export_remerge =
                    dir.path().join(format!("reg_export_remerge_{case_name}_{tag}.bcf"));
                run_merge_pipeline(&opts.merge_config(
                    reg_export_stats.output_paths,
                    reg_export_remerge.clone(),
                    None,
                    None,
                    None,
                    Some(regions),
                ))?;
                assert_records_identical(
                    &format!("region_slice/{case_name}_export_remerge/{tag}"),
                    &reg_fresh,
                    &reg_export_remerge,
                )?;
            }

            let (_, reg_recs) = read_canonical_records(&reg_fresh)?;
            assert!(
                !reg_recs.is_empty(),
                "[region_slice/{case_name}/{tag}] expected non-empty records"
            );
            // Active windows are the 500-bp windows overlapping any target interval; sites in
            // active windows are emitted iff their `[pos, pos + ref.len() - 1]` overlaps a target.
            let win_size = opts.window_size;
            let expected_subset: Vec<String> = full_bcf_recs
                .iter()
                .filter(|line| {
                    let mut cols = line.split('\t');
                    let chrom = cols.next().unwrap_or("");
                    if chrom != "chr1" {
                        return false;
                    }
                    let pos: u32 = cols.next().and_then(|s| s.parse().ok()).unwrap_or(0);
                    let _id = cols.next();
                    let ref_len = cols.next().map_or(1, str::len) as u32;
                    let end_pos = pos + ref_len.saturating_sub(1);
                    let win_start = ((pos - 1) / win_size) * win_size + 1;
                    let win_end = win_start + win_size - 1;
                    ivs.iter().any(|&(s, e)| {
                        s <= win_end
                            && e >= win_start
                            && pos <= e.min(win_end)
                            && end_pos >= s.max(win_start)
                    })
                })
                .cloned()
                .collect();
            assert_eq!(
                reg_recs, expected_subset,
                "[region_slice/{case_name}/{tag}] region slice must match full-contig subset"
            );
        }
    }

    Ok(())
}

#[test]
fn test_region_boundary_crossing_deletions_preserve_ref_coverage() -> Result<()> {
    let dir = tempdir()?;
    let hdr = |sample: &str| {
        format!(
            concat!(
                "##fileformat=VCFv4.2\n",
                "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
                "##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n",
                "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Min DP\">\n",
                "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n",
                "##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n",
                "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n",
                "##contig=<ID=chr1,length=2000>\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
            ),
            sample = sample
        )
    };

    // Sample 0 carries two 16-bp deletions crossing the target interval `[480, 1020]`:
    //   - left edge:  chr1:470..=485 (starts before 480, ends inside)
    //   - right edge: chr1:1011..=1026 (starts inside, ends past 1020)
    // Plus out-of-target SNPs at 460 and 1035 that must NOT be emitted.
    let s0_text = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=459\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t460\t.\tA\tG,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n\
chr1\t461\t.\tA\t<*>\t0\t.\tEND=469\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t470\t.\tGATTTGGATCAAGTGT\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t486\t.\tA\t<*>\t0\t.\tEND=1010\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t1011\t.\tGATTTGGATCAAGTGT\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t1027\t.\tA\t<*>\t0\t.\tEND=1034\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t1035\t.\tC\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n\
chr1\t1036\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0")
    );

    // Sample 1 is hom-ref across both deletions, but splits its records right outside each edge:
    //   - left edge:  450..=475 (strictly < 480) + 476..=979
    //   - right edge: 980..=1020 + 1021 (0/1 SNP strictly > 1020) + 1022..=2000
    let s1_text = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=449\tGT:GQ:MIN_DP:DP:PL\t0/0:50:25:25:0,50,500\n\
chr1\t450\t.\tA\t<*>\t0\t.\tEND=475\tGT:GQ:MIN_DP:DP:PL\t0/0:44:22:24:0,44,440\n\
chr1\t476\t.\tA\t<*>\t0\t.\tEND=979\tGT:GQ:MIN_DP:DP:PL\t0/0:48:25:26:0,48,480\n\
chr1\t980\t.\tA\t<*>\t0\t.\tEND=1020\tGT:GQ:MIN_DP:DP:PL\t0/0:43:13:15:0,43,430\n\
chr1\t1021\t.\tA\tC,<*>\t33.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:33:15:8,7,0:0.4667,0:330,0,330,400,400,990\n\
chr1\t1022\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:49:20:22:0,49,490\n",
        hdr = hdr("S1")
    );

    let s0_path = dir.path().join("S0.g.vcf.gz");
    let s1_path = dir.path().join("S1.g.vcf.gz");
    write_indexed_gvcf(&s0_path, &s0_text)?;
    write_indexed_gvcf(&s1_path, &s1_text)?;
    let gvcfs = vec![s0_path, s1_path];

    let opts = ParityOpts {
        local_alleles: false,
        use_bcf: true,
        spanning_deletions: true,
        window_size: 500,
        mismatched_store_window: None,
        check_stateless_pvcf: false,
        haploid_contigs: "",
    };

    let full_out = dir.path().join("full.bcf");
    let store_path = dir.path().join("cohort.glst");
    run_merge_pipeline(&opts.merge_config(
        gvcfs.clone(),
        full_out.clone(),
        None,
        None,
        Some(store_path.clone()),
        None,
    ))?;

    let mut target = TargetRegions::new();
    target.add_interval("chr1", 480, 1020)?;
    let reg_fresh = dir.path().join("reg_fresh.bcf");
    let reg_store = dir.path().join("reg_store.bcf");
    run_merge_pipeline(&opts.merge_config(
        gvcfs.clone(),
        reg_fresh.clone(),
        None,
        None,
        None,
        Some(target.clone()),
    ))?;
    run_merge_pipeline(&opts.merge_config(
        Vec::new(),
        reg_store.clone(),
        None,
        Some(store_path),
        None,
        Some(target.clone()),
    ))?;

    // Also verify `--pvcf -r` (adding S1 onto a base pVCF containing S0).
    let base_s0 = dir.path().join("base_s0.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![gvcfs[0].clone()],
        base_s0.clone(),
        None,
        None,
        None,
        None,
    ))?;
    let reg_pvcf = dir.path().join("reg_pvcf.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![gvcfs[1].clone()],
        reg_pvcf.clone(),
        Some(base_s0),
        None,
        None,
        Some(target.clone()),
    ))?;

    let base_s1 = dir.path().join("base_s1.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![gvcfs[1].clone()],
        base_s1.clone(),
        None,
        None,
        None,
        None,
    ))?;
    let full_pvcf_rev = dir.path().join("full_pvcf_rev.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![gvcfs[0].clone()],
        full_pvcf_rev.clone(),
        Some(base_s1.clone()),
        None,
        None,
        None,
    ))?;
    let reg_pvcf_rev = dir.path().join("reg_pvcf_rev.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![gvcfs[0].clone()],
        reg_pvcf_rev.clone(),
        Some(base_s1),
        None,
        None,
        Some(target),
    ))?;

    assert_records_identical("boundary_del_fresh_vs_store", &reg_fresh, &reg_store)?;
    assert_records_identical("boundary_del_fresh_vs_pvcf", &reg_fresh, &reg_pvcf)?;
    let (_, full_pvcf_rev_recs) = read_canonical_records(&full_pvcf_rev)?;
    let (_, reg_pvcf_rev_recs) = read_canonical_records(&reg_pvcf_rev)?;
    let expected_pvcf_rev_subset: Vec<String> = full_pvcf_rev_recs
        .into_iter()
        .filter(|l| {
            let pos = l.split('\t').nth(1).unwrap().parse::<u32>().unwrap();
            pos == 470 || pos == 1011
        })
        .collect();
    assert_eq!(
        reg_pvcf_rev_recs, expected_pvcf_rev_subset,
        "reverse --pvcf -r (base=S1, new=S0) must match full-contig --pvcf at [470, 1011]"
    );
    let (_, full_recs) = read_canonical_records(&full_out)?;
    let (_, reg_recs) = read_canonical_records(&reg_fresh)?;
    let expected_full_subset: Vec<String> = full_recs
        .into_iter()
        .filter(|l| {
            let pos = l.split('\t').nth(1).unwrap().parse::<u32>().unwrap();
            pos == 470 || pos == 1011
        })
        .collect();
    assert_eq!(
        reg_recs, expected_full_subset,
        "region merge must match full-contig merge across all INFO/FORMAT fields at [470, 1011]"
    );
    let emitted_positions: Vec<u32> = reg_recs
        .iter()
        .map(|l| l.split('\t').nth(1).unwrap().parse::<u32>().unwrap())
        .collect();
    assert_eq!(
        emitted_positions,
        vec![470, 1011],
        "only the two boundary-crossing deletions overlapping [480, 1020] should be emitted"
    );
    for rec in &reg_recs {
        let s1_col = rec.split('\t').nth(10).unwrap();
        assert!(
            s1_col.starts_with("0/0:"),
            "S1 must remain 0/0 (not ./. RNC=PP) on boundary-crossing deletion: {rec}"
        );
    }

    Ok(())
}

#[test]
fn test_region_overhang_gt_1kb_and_mismatched_store_tiles() -> Result<()> {
    let dir = tempdir()?;
    let hdr = |sample: &str, contig_len: u32| {
        format!(
            concat!(
                "##fileformat=VCFv4.2\n",
                "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
                "##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n",
                "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Min DP\">\n",
                "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n",
                "##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n",
                "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n",
                "##contig=<ID=chr1,length={contig_len}>\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
            ),
            contig_len = contig_len,
            sample = sample,
        )
    };

    // Part A: deletions overhanging target `[2_000, 2_500]` by > 1 Kbp inside a 5,000-bp window.
    let del_ref_1200: String = std::iter::repeat_n('A', 1_200).collect();
    let s0_long = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=749\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t750\t.\tA\tG,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n\
chr1\t751\t.\tA\t<*>\t0\t.\tEND=810\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t811\t.\t{del_ref_1200}\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t2011\t.\tA\t<*>\t0\t.\tEND=2489\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t2490\t.\t{del_ref_1200}\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t3690\t.\tA\t<*>\t0\t.\tEND=3799\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t3800\t.\tC\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n\
chr1\t3801\t.\tA\t<*>\t0\t.\tEND=10000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0", 10_000),
    );
    // S1 splits its ref blocks > 1 Kbp outside [2_000, 2_500] on both sides (at 950 and 3_551).
    let s1_long = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=950\tGT:GQ:MIN_DP:DP:PL\t0/0:44:22:24:0,44,440\n\
chr1\t951\t.\tA\t<*>\t0\t.\tEND=2500\tGT:GQ:MIN_DP:DP:PL\t0/0:48:25:26:0,48,480\n\
chr1\t2501\t.\tA\t<*>\t0\t.\tEND=3550\tGT:GQ:MIN_DP:DP:PL\t0/0:43:13:15:0,43,430\n\
chr1\t3551\t.\tA\tC,<*>\t33.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:33:15:8,7,0:0.4667,0:330,0,330,400,400,990\n\
chr1\t3552\t.\tA\t<*>\t0\t.\tEND=10000\tGT:GQ:MIN_DP:DP:PL\t0/0:49:20:22:0,49,490\n",
        hdr = hdr("S1", 10_000),
    );
    let s0_long_path = dir.path().join("S0_long.g.vcf.gz");
    let s1_long_path = dir.path().join("S1_long.g.vcf.gz");
    write_indexed_gvcf(&s0_long_path, &s0_long)?;
    write_indexed_gvcf(&s1_long_path, &s1_long)?;
    let long_gvcfs = vec![s0_long_path, s1_long_path];

    let long_opts = ParityOpts {
        local_alleles: false,
        use_bcf: true,
        spanning_deletions: true,
        window_size: 5_000,
        mismatched_store_window: None,
        check_stateless_pvcf: false,
        haploid_contigs: "",
    };
    let full_long = dir.path().join("full_long.bcf");
    let store_long = dir.path().join("long.glst");
    run_merge_pipeline(&long_opts.merge_config(
        long_gvcfs.clone(),
        full_long.clone(),
        None,
        None,
        Some(store_long.clone()),
        None,
    ))?;

    let mut long_target = TargetRegions::new();
    long_target.add_interval("chr1", 2_000, 2_500)?;
    let reg_long_fresh = dir.path().join("reg_long_fresh.bcf");
    let reg_long_store = dir.path().join("reg_long_store.bcf");
    run_merge_pipeline(&long_opts.merge_config(
        long_gvcfs.clone(),
        reg_long_fresh.clone(),
        None,
        None,
        None,
        Some(long_target.clone()),
    ))?;
    run_merge_pipeline(&long_opts.merge_config(
        Vec::new(),
        reg_long_store.clone(),
        None,
        Some(store_long),
        None,
        Some(long_target.clone()),
    ))?;

    let base_long_s1 = dir.path().join("base_long_s1.bcf");
    run_merge_pipeline(&long_opts.merge_config(
        vec![long_gvcfs[1].clone()],
        base_long_s1.clone(),
        None,
        None,
        None,
        None,
    ))?;
    let full_long_pvcf_rev = dir.path().join("full_long_pvcf_rev.bcf");
    let reg_long_pvcf_rev = dir.path().join("reg_long_pvcf_rev.bcf");
    run_merge_pipeline(&long_opts.merge_config(
        vec![long_gvcfs[0].clone()],
        full_long_pvcf_rev.clone(),
        Some(base_long_s1.clone()),
        None,
        None,
        None,
    ))?;
    run_merge_pipeline(&long_opts.merge_config(
        vec![long_gvcfs[0].clone()],
        reg_long_pvcf_rev.clone(),
        Some(base_long_s1),
        None,
        None,
        Some(long_target),
    ))?;

    assert_records_identical("long_del_fresh_vs_store", &reg_long_fresh, &reg_long_store)?;
    let (_, full_long_recs) = read_canonical_records(&full_long)?;
    let (_, reg_long_recs) = read_canonical_records(&reg_long_fresh)?;
    let expected_long_subset: Vec<String> = full_long_recs
        .into_iter()
        .filter(|l| {
            let pos = l.split('\t').nth(1).unwrap().parse::<u32>().unwrap();
            pos == 811 || pos == 2_490
        })
        .collect();
    assert_eq!(reg_long_recs, expected_long_subset);
    for rec in &reg_long_recs {
        assert!(
            rec.split('\t').nth(10).unwrap().starts_with("0/0:"),
            "S1 must remain 0/0 across >1 Kbp boundary-crossing deletion: {rec}"
        );
    }
    let (_, full_long_pvcf_recs) = read_canonical_records(&full_long_pvcf_rev)?;
    let (_, reg_long_pvcf_recs) = read_canonical_records(&reg_long_pvcf_rev)?;
    let expected_long_pvcf_subset: Vec<String> = full_long_pvcf_recs
        .into_iter()
        .filter(|l| {
            let pos = l.split('\t').nth(1).unwrap().parse::<u32>().unwrap();
            pos == 811 || pos == 2_490
        })
        .collect();
    assert_eq!(reg_long_pvcf_recs, expected_long_pvcf_subset);

    // Part B: `--store -r` when `store.tile_size (500) < merge.window_size (1_000)`.
    let del_ref_21: String = std::iter::repeat_n('G', 21).collect();
    let del_ref_16: String = std::iter::repeat_n('T', 16).collect();
    let s0_tile = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=484\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t485\t.\t{del_ref_21}\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t506\t.\tA\t<*>\t0\t.\tEND=1494\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t1495\t.\t{del_ref_16}\tT,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t1511\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0", 2_000),
    );
    let s1_tile = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=500\tGT:GQ:MIN_DP:DP:PL\t0/0:45:25:25:0,50,500\n\
chr1\t501\t.\tA\t<*>\t0\t.\tEND=1500\tGT:GQ:MIN_DP:DP:PL\t0/0:46:26:26:0,52,520\n\
chr1\t1501\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:47:27:27:0,54,540\n",
        hdr = hdr("S1", 2_000),
    );
    let s0_tile_path = dir.path().join("S0_tile.g.vcf.gz");
    let s1_tile_path = dir.path().join("S1_tile.g.vcf.gz");
    write_indexed_gvcf(&s0_tile_path, &s0_tile)?;
    write_indexed_gvcf(&s1_tile_path, &s1_tile)?;
    let tile_gvcfs = vec![s0_tile_path, s1_tile_path];

    let build_opts = ParityOpts {
        local_alleles: false,
        use_bcf: true,
        spanning_deletions: true,
        window_size: 500,
        mismatched_store_window: None,
        check_stateless_pvcf: false,
        haploid_contigs: "",
    };
    let tile_store = dir.path().join("tile_500.glst");
    let full_tile_500 = dir.path().join("full_tile_500.bcf");
    run_merge_pipeline(&build_opts.merge_config(
        tile_gvcfs.clone(),
        full_tile_500,
        None,
        None,
        Some(tile_store.clone()),
        None,
    ))?;

    let read_opts = ParityOpts {
        window_size: 1_000,
        ..build_opts
    };
    let full_1000 = dir.path().join("full_1000.bcf");
    run_merge_pipeline(&read_opts.merge_config(
        tile_gvcfs.clone(),
        full_1000.clone(),
        None,
        None,
        None,
        None,
    ))?;
    let (_, full_1000_recs) = read_canonical_records(&full_1000)?;

    for (tag, iv_start, iv_end, expected_pos) in [
        ("right_tile_edge", 480u32, 490u32, 485u32),
        ("left_tile_edge", 1_505u32, 1_515u32, 1_495u32),
    ] {
        let mut t = TargetRegions::new();
        t.add_interval("chr1", iv_start, iv_end)?;
        let out_fresh = dir.path().join(format!("tile_fresh_{tag}.bcf"));
        let out_store = dir.path().join(format!("tile_store_{tag}.bcf"));
        run_merge_pipeline(&read_opts.merge_config(
            tile_gvcfs.clone(),
            out_fresh.clone(),
            None,
            None,
            None,
            Some(t.clone()),
        ))?;
        run_merge_pipeline(&read_opts.merge_config(
            Vec::new(),
            out_store.clone(),
            None,
            Some(tile_store.clone()),
            None,
            Some(t),
        ))?;
        assert_records_identical(&format!("mismatched_store_tile/{tag}"), &out_fresh, &out_store)?;
        let (_, reg_tile_recs) = read_canonical_records(&out_store)?;
        let expected_tile_subset: Vec<String> = full_1000_recs
            .iter()
            .filter(|l| l.split('\t').nth(1).unwrap().parse::<u32>().unwrap() == expected_pos)
            .cloned()
            .collect();
        assert_eq!(reg_tile_recs, expected_tile_subset);
        assert_eq!(reg_tile_recs.len(), 1);
        assert!(
            reg_tile_recs[0].split('\t').nth(10).unwrap().starts_with("0/0:"),
            "S1 must remain 0/0 across mismatched store tile boundary ({tag}): {}",
            reg_tile_recs[0]
        );
    }

    Ok(())
}

#[test]
fn test_window_boundary_warnings_right_clamp_and_left_omitted() -> Result<()> {
    let dir = tempdir()?;
    let hdr = |sample: &str| {
        format!(
            concat!(
                "##fileformat=VCFv4.2\n",
                "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
                "##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n",
                "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Min DP\">\n",
                "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n",
                "##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"VAF\">\n",
                "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n",
                "##contig=<ID=chr1,length=2000>\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
            ),
            sample = sample,
        )
    };

    // Both S0 and S2 carry the 16-bp deletion at chr1:495..=510 crossing window 0/1 (500/501)
    // to verify deduplicated left_omitted_sites counting across multiple carriers.
    let del_ref_16 = "ACGTACGTACGTACGT";
    let s0_text = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=494\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t495\t.\t{del_ref_16}\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t511\t.\tA\t<*>\t0\t.\tEND=599\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t600\t.\tC\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n\
chr1\t601\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0")
    );
    let s1_text = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:25:25:0,50,500\n",
        hdr = hdr("S1")
    );
    let s2_text = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=494\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t495\t.\t{del_ref_16}\tA,<*>\t48.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:480,0,480,520,520,990\n\
chr1\t511\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S2")
    );

    let s0_path = dir.path().join("S0.g.vcf.gz");
    let s1_path = dir.path().join("S1.g.vcf.gz");
    let s2_path = dir.path().join("S2.g.vcf.gz");
    write_indexed_gvcf(&s0_path, &s0_text)?;
    write_indexed_gvcf(&s1_path, &s1_text)?;
    write_indexed_gvcf(&s2_path, &s2_text)?;
    let gvcfs = vec![s0_path.clone(), s1_path.clone(), s2_path.clone()];

    let opts = ParityOpts {
        local_alleles: false,
        use_bcf: true,
        spanning_deletions: true,
        window_size: 500,
        mismatched_store_window: None,
        check_stateless_pvcf: false,
        haploid_contigs: "",
    };

    // 1. Whole-contig merge across fresh, --store, and --pvcf: right_clamped_sites == 1.
    let store_path = dir.path().join("cohort.glst");
    let full_stats = run_merge_pipeline(&opts.merge_config(
        gvcfs.clone(),
        dir.path().join("full.bcf"),
        None,
        None,
        Some(store_path.clone()),
        None,
    ))?;
    assert_eq!(full_stats.boundary_warnings.right_clamped_sites, 1);
    assert_eq!(full_stats.boundary_warnings.max_right_overhang_bp, 10);
    assert_eq!(
        full_stats.boundary_warnings.max_right_example,
        Some((String::from("chr1"), 495, 510, 500))
    );
    assert_eq!(full_stats.boundary_warnings.left_omitted_sites, 0);

    let store_full_stats = run_merge_pipeline(&opts.merge_config(
        Vec::new(),
        dir.path().join("store_full.bcf"),
        None,
        Some(store_path.clone()),
        None,
        None,
    ))?;
    assert_eq!(
        store_full_stats.boundary_warnings,
        full_stats.boundary_warnings
    );

    let base_s0 = dir.path().join("base_s0.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![s0_path],
        base_s0.clone(),
        None,
        None,
        None,
        None,
    ))?;
    let pvcf_full_stats = run_merge_pipeline(&opts.merge_config(
        vec![s1_path.clone(), s2_path],
        dir.path().join("pvcf_full.bcf"),
        Some(base_s0.clone()),
        None,
        None,
        None,
    ))?;
    assert_eq!(pvcf_full_stats.boundary_warnings, full_stats.boundary_warnings);

    // 2. Targeted -r chr1:501-1000 across fresh, --store, and --pvcf: left_omitted_sites == 1.
    let mut win1_target = TargetRegions::new();
    win1_target.add_interval("chr1", 501, 1000)?;
    for (label, stats) in [
        (
            "fresh",
            run_merge_pipeline(&opts.merge_config(
                gvcfs.clone(),
                dir.path().join("reg_win1_fresh.bcf"),
                None,
                None,
                None,
                Some(win1_target.clone()),
            ))?,
        ),
        (
            "store",
            run_merge_pipeline(&opts.merge_config(
                Vec::new(),
                dir.path().join("reg_win1_store.bcf"),
                None,
                Some(store_path),
                None,
                Some(win1_target.clone()),
            ))?,
        ),
        (
            "pvcf_homref_new",
            // Even when Window 1 has no owned sites and no dirty sites (base_s0 only at 600? Here 600 is in base_s0;
            // also check pure empty-window-records below).
            run_merge_pipeline(&opts.merge_config(
                vec![s1_path.clone()],
                dir.path().join("reg_win1_pvcf.bcf"),
                Some(base_s0),
                None,
                None,
                Some(win1_target.clone()),
            ))?,
        ),
    ] {
        assert_eq!(
            stats.boundary_warnings.right_clamped_sites, 0,
            "[{label}] unexpected right clamp"
        );
        assert_eq!(
            stats.boundary_warnings.left_omitted_sites, 1,
            "[{label}] expected 1 deduplicated left-omitted site"
        );
        assert_eq!(
            stats.boundary_warnings.left_omitted_example,
            Some((String::from("chr1"), 495, 510, 501)),
            "[{label}] unexpected left-omitted example"
        );
    }

    // 2b. --pvcf where target window has NO owned base sites and NO dirty sites, only spanning record.
    let s0_only_del = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=494\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t495\t.\t{del_ref_16}\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t511\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0")
    );
    let s0_only_del_path = dir.path().join("S0_only_del.g.vcf.gz");
    write_indexed_gvcf(&s0_only_del_path, &s0_only_del)?;
    let base_only_del = dir.path().join("base_only_del.bcf");
    run_merge_pipeline(&opts.merge_config(
        vec![s0_only_del_path],
        base_only_del.clone(),
        None,
        None,
        None,
        None,
    ))?;
    let pvcf_empty_win_stats = run_merge_pipeline(&opts.merge_config(
        vec![s1_path.clone()],
        dir.path().join("pvcf_empty_win.bcf"),
        Some(base_only_del),
        None,
        None,
        Some(win1_target),
    ))?;
    assert_eq!(pvcf_empty_win_stats.boundary_warnings.left_omitted_sites, 1);

    // 3. No false positive when upstream deletion enters window via window expansion (495..=510)
    //    but does NOT overlap the actual target [520, 1000].
    let mut far_target = TargetRegions::new();
    far_target.add_interval("chr1", 520, 1000)?;
    let far_stats = run_merge_pipeline(&opts.merge_config(
        gvcfs.clone(),
        dir.path().join("reg_far.bcf"),
        None,
        None,
        None,
        Some(far_target),
    ))?;
    assert_eq!(far_stats.boundary_warnings.left_omitted_sites, 0);
    assert_eq!(far_stats.boundary_warnings.right_clamped_sites, 0);

    // 4. No false positive for left_omitted_sites when owning window 0 WAS active (-r chr1:480-1020).
    let mut span_both_target = TargetRegions::new();
    span_both_target.add_interval("chr1", 480, 1020)?;
    let both_stats = run_merge_pipeline(&opts.merge_config(
        gvcfs,
        dir.path().join("reg_both.bcf"),
        None,
        None,
        None,
        Some(span_both_target),
    ))?;
    assert_eq!(both_stats.boundary_warnings.right_clamped_sites, 1);
    assert_eq!(both_stats.boundary_warnings.left_omitted_sites, 0);

    // 5. No false positive for DeepVariant right-padded multiallelic SNPs where only the
    //    trimmed 1-bp SNP is called and the uncalled candidate deletion is pruned.
    let s0_padded_snp = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=494\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t495\t.\tACGTACGTACGTACGT\tTCGTACGTACGTACGT,A,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0,0:0.5,0,0:450,0,450,500,500,990,500,500,990,990\n\
chr1\t511\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0")
    );
    let s0_padded_snp_path = dir.path().join("S0_padded_snp.g.vcf.gz");
    write_indexed_gvcf(&s0_padded_snp_path, &s0_padded_snp)?;
    let mut win1_only = TargetRegions::new();
    win1_only.add_interval("chr1", 501, 1000)?;
    let padded_snp_stats = run_merge_pipeline(&opts.merge_config(
        vec![s0_padded_snp_path, s1_path.clone()],
        dir.path().join("padded_snp.bcf"),
        None,
        None,
        None,
        Some(win1_only),
    ))?;
    assert_eq!(padded_snp_stats.boundary_warnings.left_omitted_sites, 0);

    // 6. Deterministic earliest `win_start` tie-breaking when one deletion spans 2+ active windows.
    let long_del_516: String = std::iter::repeat_n('A', 516).collect();
    let s0_multi_win = format!(
        "{hdr}\
chr1\t1\t.\tA\t<*>\t0\t.\tEND=494\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n\
chr1\t495\t.\t{long_del_516}\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:50:30:0,30,0:1.0,0:900,90,0,900,90,990\n\
chr1\t1011\t.\tA\t<*>\t0\t.\tEND=2000\tGT:GQ:MIN_DP:DP:PL\t0/0:50:30:30:0,60,600\n",
        hdr = hdr("S0")
    );
    let s0_multi_win_path = dir.path().join("S0_multi_win.g.vcf.gz");
    write_indexed_gvcf(&s0_multi_win_path, &s0_multi_win)?;
    let mut win1_2_target = TargetRegions::new();
    win1_2_target.add_interval("chr1", 501, 1500)?;
    let multi_win_stats = run_merge_pipeline(&opts.merge_config(
        vec![s0_multi_win_path, s1_path],
        dir.path().join("multi_win_span.bcf"),
        None,
        None,
        None,
        Some(win1_2_target),
    ))?;
    assert_eq!(multi_win_stats.boundary_warnings.left_omitted_sites, 1);
    assert_eq!(
        multi_win_stats.boundary_warnings.left_omitted_example,
        Some((String::from("chr1"), 495, 1010, 501))
    );

    Ok(())
}
