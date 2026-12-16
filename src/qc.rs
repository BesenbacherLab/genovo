//! Checks of transcripts' gene models against the genome (`--transcript-qc`,
//! `--drop-failed-transcripts`).
//!
//! An annotation lifted over to another assembly (e.g. with Liftoff), or an
//! assembly error in a gene, can leave a transcript whose coding sequence is
//! no longer an open reading frame. genovo would still classify its mutations
//! by codon, so a frame shifted by one base turns synonymous sites into
//! missense ones. The checks of a transcript's coding sequence (the CDS rows,
//! which include the stop codon as in GENCODE's GFF3), read 5' to 3' from the
//! genome:
//!
//! * `no_cds`: no CDS;
//! * `not_in_genome`: the chromosome is not in the genome, or the transcript
//!   extends past its end;
//! * `cds_outside_exons`: a CDS that is not inside an exon;
//! * `N`: a base other than A, C, G or T;
//! * `start`: the first codon is not ATG (or the first CDS has phase 1 or 2,
//!   an incomplete 5' end);
//! * `frame`: the length is not a multiple of 3;
//! * `stop`: the last codon is not a stop codon (TAA, TAG, TGA);
//! * `internal_stop`: a stop codon before the last codon. Selenoproteins
//!   (GENCODE tag `seleno`) have one by nature.
//!
//! Introns whose ends are not GT-AG, GC-AG or AT-AC (or shorter than 4 bases)
//! are counted as non-canonical; they don't make a transcript fail.

use std::collections::HashMap;
use std::io::{BufWriter, Write};

use anyhow::{Context, Result};
use mutexpect::{Interval, Phase, SeqAnnotation, Strand};
use twobit::TwoBitFile;

use crate::io::get_writer;

/// The order the failed checks are listed in.
pub const CHECKS: [&str; 8] = [
    "no_cds",
    "not_in_genome",
    "cds_outside_exons",
    "N",
    "start",
    "frame",
    "stop",
    "internal_stop",
];

const STOP_CODONS: [&[u8]; 3] = [b"TAA", b"TAG", b"TGA"];
const CANONICAL_INTRONS: [&str; 3] = ["GTAG", "GCAG", "ATAC"];

/// Sequence for the checks: the 2bit genome, or a map in tests.
pub trait Genome {
    /// The length of a chromosome, if the genome has it.
    fn length(&self, chr: &str) -> Option<usize>;
    /// The bases `start..stop` (0-based, end-exclusive) in upper case.
    fn sequence(&self, chr: &str, start: usize, stop: usize) -> Result<String>;
}

/// A 2bit genome with its chromosome lengths.
pub struct TwoBitGenome<'a> {
    genome: &'a TwoBitFile,
    lengths: HashMap<String, usize>,
}

impl<'a> TwoBitGenome<'a> {
    pub fn new(genome: &'a TwoBitFile) -> Self {
        let lengths = genome
            .chroms()
            .into_iter()
            .map(|(c, l)| (c, l as usize))
            .collect();
        TwoBitGenome { genome, lengths }
    }
}

impl Genome for TwoBitGenome<'_> {
    fn length(&self, chr: &str) -> Option<usize> {
        self.lengths.get(chr).copied()
    }

    fn sequence(&self, chr: &str, start: usize, stop: usize) -> Result<String> {
        Ok(self.genome.sequence(chr, start, stop)?.to_ascii_uppercase())
    }
}

impl Genome for HashMap<String, String> {
    fn length(&self, chr: &str) -> Option<usize> {
        self.get(chr).map(|s| s.len())
    }

    fn sequence(&self, chr: &str, start: usize, stop: usize) -> Result<String> {
        Ok(self[chr][start..stop].to_ascii_uppercase())
    }
}

/// The result of the checks of one transcript.
#[derive(Debug, PartialEq)]
pub struct TranscriptQc {
    pub cds_length: usize,
    /// The failed checks, in the order of [`CHECKS`].
    pub failed: Vec<&'static str>,
    pub noncanonical_introns: usize,
}

impl TranscriptQc {
    pub fn passed(&self) -> bool {
        self.failed.is_empty()
    }
}

fn reverse_complement(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

/// The sequence of `range` on the transcript's strand.
fn stranded(genome: &impl Genome, anno: &SeqAnnotation, range: &Interval) -> Result<String> {
    let seq = genome.sequence(&anno.chr, range.start, range.stop)?;
    Ok(match anno.strand {
        Strand::Plus => seq,
        Strand::Minus => reverse_complement(&seq),
    })
}

/// Check a transcript (see the module description).
pub fn check_transcript(anno: &SeqAnnotation, genome: &impl Genome) -> Result<TranscriptQc> {
    let cds_length = anno.coding_sequences.iter().map(|c| c.range.len()).sum();
    let mut failed = Vec::new();
    let qc = |failed: Vec<&'static str>, noncanonical_introns| TranscriptQc {
        cds_length,
        failed,
        noncanonical_introns,
    };
    if anno.coding_sequences.is_empty() {
        return Ok(qc(vec!["no_cds"], 0));
    }
    let end = anno
        .exons
        .iter()
        .map(|e| e.stop)
        .chain(anno.coding_sequences.iter().map(|c| c.range.stop))
        .chain(std::iter::once(anno.range.stop))
        .max()
        .expect("has a CDS");
    match genome.length(&anno.chr) {
        Some(length) if end <= length => {}
        _ => return Ok(qc(vec!["not_in_genome"], 0)),
    }
    if anno.coding_sequences.iter().any(|c| {
        !anno
            .exons
            .iter()
            .any(|e| e.start <= c.range.start && c.range.stop <= e.stop)
    }) {
        failed.push("cds_outside_exons");
    }

    // The coding sequence, 5' to 3'.
    let mut pieces: Vec<_> = anno.coding_sequences.iter().collect();
    pieces.sort();
    if anno.strand == Strand::Minus {
        pieces.reverse();
    }
    let mut seq = String::with_capacity(cds_length);
    for piece in &pieces {
        seq.push_str(&stranded(genome, anno, &piece.range)?);
    }
    let bytes = seq.as_bytes();
    if bytes
        .iter()
        .any(|b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        failed.push("N");
    }
    if pieces[0].phase != Phase::Zero || !bytes.starts_with(b"ATG") {
        failed.push("start");
    }
    if bytes.len() % 3 != 0 {
        failed.push("frame");
    }
    let codons: Vec<&[u8]> = bytes.chunks_exact(3).collect();
    match codons.last() {
        Some(last) if STOP_CODONS.contains(last) => {}
        _ => failed.push("stop"),
    }
    if codons.len() > 1
        && codons[..codons.len() - 1]
            .iter()
            .any(|c| STOP_CODONS.contains(c))
    {
        failed.push("internal_stop");
    }

    // Introns: the 2 bases at each end, on the transcript's strand.
    let mut noncanonical_introns = 0;
    for intron in anno.get_introns() {
        if intron.len() < 4 {
            noncanonical_introns += 1;
            continue;
        }
        let first = Interval::new(intron.start, intron.start + 2)?;
        let last = Interval::new(intron.stop - 2, intron.stop)?;
        let (five, three) = match anno.strand {
            Strand::Plus => (first, last),
            Strand::Minus => (last, first),
        };
        let ends = stranded(genome, anno, &five)? + &stranded(genome, anno, &three)?;
        if !CANONICAL_INTRONS.contains(&ends.as_str()) {
            noncanonical_introns += 1;
        }
    }
    Ok(qc(failed, noncanonical_introns))
}

/// Check the transcripts, write the report if asked for, and leave out the
/// transcripts that fail if asked to.
pub fn transcript_qc(
    regions: Vec<SeqAnnotation>,
    report: Option<&str>,
    drop_failed: bool,
    genome: &Option<TwoBitFile>,
) -> Result<Vec<SeqAnnotation>> {
    if report.is_none() && !drop_failed {
        return Ok(regions);
    }
    let genome = genome
        .as_ref()
        .context("--transcript-qc and --drop-failed-transcripts need --genome")?;
    let genome = TwoBitGenome::new(genome);
    let mut results = Vec::with_capacity(regions.len());
    for anno in &regions {
        results.push(
            check_transcript(anno, &genome)
                .with_context(|| format!("failed to check transcript {}", anno.name))?,
        );
    }
    if let Some(path) = report {
        write_report(path, &regions, &results)?;
    }
    let failed = results.iter().filter(|r| !r.passed()).count();
    let mut counts: Vec<String> = Vec::new();
    for check in CHECKS {
        let n = results.iter().filter(|r| r.failed.contains(&check)).count();
        if n > 0 {
            counts.push(format!("{} {}", check, n));
        }
    }
    let noncanonical = results
        .iter()
        .filter(|r| r.noncanonical_introns > 0)
        .count();
    let details = if counts.is_empty() {
        String::new()
    } else {
        format!(" ({})", counts.join(", "))
    };
    eprintln!(
        "[INFO] transcript checks: {} of {} transcripts failed{}; {} with non-canonical introns",
        failed,
        regions.len(),
        details,
        noncanonical
    );
    if !drop_failed {
        return Ok(regions);
    }
    if failed > 0 {
        eprintln!(
            "[INFO] {} transcripts that failed a check are left out",
            failed
        );
    }
    Ok(regions
        .into_iter()
        .zip(results)
        .filter(|(_, r)| r.passed())
        .map(|(anno, _)| anno)
        .collect())
}

/// One row per transcript: transcript, chromosome, strand, cds_length, checks
/// (pass, or the failed checks separated by commas) and noncanonical_introns.
pub fn write_report(path: &str, regions: &[SeqAnnotation], results: &[TranscriptQc]) -> Result<()> {
    let writer =
        get_writer(path).with_context(|| format!("failed to open file {} for writing", path))?;
    let mut out = BufWriter::new(writer);
    writeln!(
        out,
        "transcript\tchromosome\tstrand\tcds_length\tchecks\tnoncanonical_introns"
    )?;
    for (anno, r) in regions.iter().zip(results) {
        let checks = if r.passed() {
            "pass".to_string()
        } else {
            r.failed.join(",")
        };
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}",
            anno.name, anno.chr, anno.strand, r.cds_length, checks, r.noncanonical_introns
        )?;
    }
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use mutexpect::CDS;

    // A plus-strand gene on chr1: exon 1 = 10..30 (CDS 15..30), intron
    // 30..40 (GT...AG), exon 2 = 40..60 (CDS 40..49 ends with the stop TAA).
    // Coding sequence: ATG AAA CCC GGG TTT AAA CCC TAA = 15 + 9 bases.
    fn plus_genome() -> HashMap<String, String> {
        let exon1 = "ccccc".to_string() + "ATGAAACCCGGGTTT";
        let intron = "GTcccccc".to_string() + "AG";
        let exon2 = "AAACCCTAA".to_string() + "ccccccccccc";
        let chrom = "n".repeat(10) + &exon1 + &intron + &exon2 + &"n".repeat(10);
        let mut genome = HashMap::new();
        genome.insert("chr1".to_string(), chrom.to_uppercase());
        genome
    }

    fn plus_transcript(cds2_stop: usize, phase: Phase) -> SeqAnnotation {
        SeqAnnotation::new(
            "t1".to_string(),
            "chr1".to_string(),
            Interval::new(10, 60).unwrap(),
            Strand::Plus,
            vec![
                Interval::new(10, 30).unwrap(),
                Interval::new(40, 60).unwrap(),
            ],
            vec![
                CDS::new(Interval::new(15, 30).unwrap(), phase),
                CDS::new(Interval::new(40, cds2_stop).unwrap(), Phase::Zero),
            ],
        )
    }

    fn minus(genome: &HashMap<String, String>) -> HashMap<String, String> {
        // the same gene on the minus strand of chr2
        let mut result = HashMap::new();
        result.insert("chr2".to_string(), reverse_complement(&genome["chr1"]));
        result
    }

    fn mirrored(anno: &SeqAnnotation, length: usize) -> SeqAnnotation {
        let flip = |i: &Interval| Interval::new(length - i.stop, length - i.start).unwrap();
        SeqAnnotation::new(
            anno.name.clone(),
            "chr2".to_string(),
            flip(&anno.range),
            Strand::Minus,
            anno.exons.iter().rev().map(flip).collect(),
            anno.coding_sequences
                .iter()
                .rev()
                .map(|c| CDS::new(flip(&c.range), c.phase))
                .collect(),
        )
    }

    #[test]
    fn a_good_transcript_passes_on_both_strands() {
        let genome = plus_genome();
        let anno = plus_transcript(49, Phase::Zero);
        let expected = TranscriptQc {
            cds_length: 24,
            failed: vec![],
            noncanonical_introns: 0,
        };
        assert_eq!(check_transcript(&anno, &genome).unwrap(), expected);
        let length = genome["chr1"].len();
        assert_eq!(
            check_transcript(&mirrored(&anno, length), &minus(&genome)).unwrap(),
            expected
        );
    }

    #[test]
    fn failures() {
        let mut genome = plus_genome();
        // CDS one base short: frame, and no stop at the end
        let r = check_transcript(&plus_transcript(48, Phase::Zero), &genome).unwrap();
        assert_eq!(r.failed, vec!["frame", "stop"]);
        // CDS ending one codon early: the last codon is CCC
        let r = check_transcript(&plus_transcript(46, Phase::Zero), &genome).unwrap();
        assert_eq!(r.failed, vec!["stop"]);
        // an incomplete 5' end
        let r = check_transcript(&plus_transcript(49, Phase::One), &genome).unwrap();
        assert_eq!(r.failed, vec!["start"]);
        // an internal stop (codon 3: CCC -> TAG), an N in codon 4, and a non-canonical intron
        let mut chrom = genome["chr1"].clone();
        chrom.replace_range(21..24, "TAG");
        chrom.replace_range(25..26, "N");
        chrom.replace_range(30..32, "CT");
        genome.insert("chr1".to_string(), chrom);
        let anno = plus_transcript(49, Phase::Zero);
        let r = check_transcript(&anno, &genome).unwrap();
        assert_eq!(r.failed, vec!["N", "internal_stop"]);
        assert_eq!(r.noncanonical_introns, 1);
        let length = genome["chr1"].len();
        let r = check_transcript(&mirrored(&anno, length), &minus(&genome)).unwrap();
        assert_eq!(
            (r.failed, r.noncanonical_introns),
            (vec!["N", "internal_stop"], 1)
        );
    }

    #[test]
    fn structure_failures() {
        let genome = plus_genome();
        let mut anno = plus_transcript(49, Phase::Zero);
        anno.chr = "chrX".to_string();
        assert_eq!(
            check_transcript(&anno, &genome).unwrap().failed,
            vec!["not_in_genome"]
        );
        let mut anno = plus_transcript(49, Phase::Zero);
        anno.exons[1] = Interval::new(40, 200).unwrap();
        assert_eq!(
            check_transcript(&anno, &genome).unwrap().failed,
            vec!["not_in_genome"]
        );
        let mut anno = plus_transcript(49, Phase::Zero);
        anno.exons[1] = Interval::new(42, 60).unwrap();
        assert_eq!(
            check_transcript(&anno, &genome).unwrap().failed,
            vec!["cds_outside_exons"]
        );
        let mut anno = plus_transcript(49, Phase::Zero);
        anno.coding_sequences.clear();
        let r = check_transcript(&anno, &genome).unwrap();
        assert_eq!((r.cds_length, r.failed), (0, vec!["no_cds"]));
        // a 2-base gap between exons counts as a non-canonical intron
        let mut anno = plus_transcript(49, Phase::Zero);
        anno.exons = vec![
            Interval::new(10, 30).unwrap(),
            Interval::new(32, 60).unwrap(),
        ];
        anno.coding_sequences[1] = CDS::new(Interval::new(32, 41).unwrap(), Phase::Zero);
        assert_eq!(
            check_transcript(&anno, &genome)
                .unwrap()
                .noncanonical_introns,
            1
        );
    }
}
