use std::collections::HashSet;
use std::convert::TryInto;
use std::io::{BufRead, BufReader, BufWriter, Write};

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};

use mutexpect::{Interval, Phase, SeqAnnotation, Strand, CDS};

use crate::io::{get_reader, get_writer};

#[derive(Debug, Serialize, Deserialize)]
struct GFF3Record {
    seq_id: String,
    source: String,
    seq_type: String,
    start: usize,
    end: usize,
    _score: String, // might be a "." or a floating point number. But we don't care about it anyway
    strand: char,   // either + or -
    phase: char,    // 0, 1 or 2
    attributes: Option<String>,
}

/// Which transcripts of a GFF3 file transform keeps.
#[derive(Default)]
pub struct TranscriptSelection<'a> {
    /// `--id`: only this transcript (kept even without CDS).
    pub id: Option<&'a str>,
    /// `--required-tag`: transcripts that have all these tags.
    pub required_tags: Option<Vec<&'a str>>,
    /// `--transcripts`: exactly the listed transcripts (by their ID), whatever
    /// their gene_type and transcript_type, which then need not be there.
    pub transcripts: Option<&'a HashSet<String>>,
}

/// The transcript whose rows are being read.
struct Current {
    name: String,
    chr: String,
    range: Interval,
    strand: Strand,
    exons: Vec<Interval>,
    cdss: Vec<CDS>,
}

impl Current {
    fn new(name: &str, row: &GFF3Record) -> Result<Self> {
        Ok(Current {
            name: name.to_string(),
            chr: row.seq_id.clone(),
            range: Interval::new(row.start - 1, row.end)?, // from 1-based to 0-based. End-exclusive
            strand: row.strand.try_into()?,
            exons: Vec::new(),
            cdss: Vec::new(),
        })
    }

    /// Add an exon or CDS row (`kind`), which must belong to this transcript.
    fn add(&mut self, kind: &str, row: &GFF3Record, id: &str, parent: &str) -> Result<()> {
        if parent != self.name {
            return Err(anyhow::anyhow!(
                "The gff3 file is not an ordered tree structure: {} {} has parent {}",
                if kind == "exon" { "Exon" } else { "CDS" },
                id,
                parent
            ));
        }
        let range = Interval::new(row.start - 1, row.end)?;
        if kind == "exon" {
            self.exons.push(range);
        } else {
            let phase: Phase = row
                .phase
                .try_into()
                .context("CDS region without a proper phase")?;
            self.cdss.push(CDS::new(range, phase));
        }
        Ok(())
    }
}

/// The annotation of a finished transcript, if it is kept: with `--id` the
/// transcript of that ID, otherwise every transcript with a CDS.
fn finish(current: Option<Current>, id: Option<&str>, without_cds: &mut usize) -> Option<SeqAnnotation> {
    let mut c = current?;
    match id {
        Some(id) if id != c.name => return None,
        None if c.cdss.is_empty() => {
            // Ignore transcripts with no CDS
            *without_cds += 1;
            return None;
        }
        _ => {}
    }
    c.cdss.sort();
    c.exons.sort();
    Some(SeqAnnotation::new(c.name, c.chr, c.range, c.strand, c.exons, c.cdss))
}

/// Whether a row's `tag` attribute has all required tags.
fn has_tags(attributes: &str, required_tags: &Option<Vec<&str>>) -> bool {
    match required_tags {
        None => true,
        Some(req_tags) => match get_attribute(attributes, "tag") {
            Some(tag) => {
                let tags: Vec<&str> = tag.split(',').collect();
                req_tags.iter().all(|req_tag| tags.contains(req_tag))
            }
            None => false,
        },
    }
}

/// The transcript IDs of a `--transcripts` file: the first word of each line
/// (empty lines and text after a '#' are ignored).
pub fn read_transcript_ids(path: &str) -> Result<HashSet<String>> {
    let reader = get_reader(path).with_context(|| format!("failed to open file {} for reading", path))?;
    let mut ids = HashSet::new();
    for line in BufReader::new(reader).lines() {
        let line = line.with_context(|| format!("failed to read {}", path))?;
        let content = line.split('#').next().unwrap_or("");
        if let Some(id) = content.split_whitespace().next() {
            ids.insert(id.to_string());
        }
    }
    if ids.is_empty() {
        return Err(anyhow::anyhow!("no transcript IDs in --transcripts file {}", path));
    }
    Ok(ids)
}

/// Report on STDERR how many of the `--transcripts` were found.
pub fn report_listed(listed: &HashSet<String>, found: &HashSet<String>, kept: usize, details: &str) {
    let mut missing: Vec<&String> = listed.iter().filter(|id| !found.contains(*id)).collect();
    missing.sort();
    let examples: Vec<&str> = missing.iter().take(5).map(|s| s.as_str()).collect();
    eprintln!(
        "[INFO] --transcripts: {} of {} listed transcripts kept{}; {} not found{}",
        kept,
        listed.len(),
        details,
        missing.len(),
        if missing.is_empty() {
            String::new()
        } else {
            format!(" (e.g. {})", examples.join(", "))
        }
    );
}

pub fn transform_gff3_annotations(
    annotations_file: &str,
    selection: &TranscriptSelection,
) -> Result<Vec<SeqAnnotation>> {
    let mut result = Vec::new();
    let mut current: Option<Current> = None;
    // With --transcripts: the ID of the last transcript row (kept or not) and
    // the counts for the report.
    let mut last_transcript = String::new();
    let mut found = HashSet::new();
    let mut without_tags = 0;
    let mut without_cds = 0;

    let reader = get_reader(annotations_file)
        .with_context(|| format!("failed to open file {} for reading", annotations_file))?;
    let buf_reader = BufReader::new(reader);
    let mut csv_reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .comment(Some(b'#'))
        .has_headers(false)
        .from_reader(buf_reader);
    for row_result in csv_reader.deserialize() {
        let row: GFF3Record = row_result?;
        let attributes = row.attributes.as_deref().context("Missing attributes in GFF3 file")?;
        let kind = row.seq_type.as_str();
        if kind == "gene" {
            continue;
        }
        if let Some(listed) = selection.transcripts {
            // Select by ID: the listed transcripts and their exons and CDS.
            match kind {
                "transcript" => {
                    if let Some(anno) = finish(current.take(), selection.id, &mut without_cds) {
                        result.push(anno);
                    }
                    let id = get_attribute(attributes, "ID").context("missing ID attribute")?;
                    last_transcript = id.to_string();
                    if listed.contains(id) {
                        found.insert(id.to_string());
                        if has_tags(attributes, &selection.required_tags) {
                            current = Some(Current::new(id, &row)?);
                        } else {
                            without_tags += 1;
                        }
                    }
                }
                "exon" | "CDS" => {
                    let id = get_attribute(attributes, "ID").context("missing ID attribute")?;
                    let parent = get_attribute(attributes, "Parent").context("missing Parent attribute")?;
                    match current.as_mut() {
                        Some(c) if parent == c.name => c.add(kind, &row, id, parent)?,
                        _ if parent != last_transcript && listed.contains(parent) => {
                            return Err(anyhow::anyhow!(
                                "The gff3 file is not an ordered tree structure: {} {} has parent {}",
                                kind,
                                id,
                                parent
                            ));
                        }
                        _ => {}
                    }
                }
                _ => {}
            }
            continue;
        }
        let transcript_type = get_attribute(attributes, "transcript_type").context("missing transcript_type attribute")?;
        let gene_type = get_attribute(attributes, "gene_type").context("missing gene_type attribute")?;
        if transcript_type != "protein_coding" || gene_type != "protein_coding" {
            continue;
        }
        if !has_tags(attributes, &selection.required_tags) {
            continue;
        }
        match kind {
            "transcript" => {
                if let Some(anno) = finish(current.take(), selection.id, &mut without_cds) {
                    result.push(anno);
                }
                let id = get_attribute(attributes, "ID").context("missing ID attribute")?;
                current = Some(Current::new(id, &row)?);
            }
            "exon" | "CDS" => {
                let id = get_attribute(attributes, "ID").context("missing ID attribute in GFF3 file")?;
                let parent = get_attribute(attributes, "Parent").context("missing Parent attribute in GFF3 file")?;
                match current.as_mut() {
                    Some(c) => c.add(kind, &row, id, parent)?,
                    None => {
                        return Err(anyhow::anyhow!(
                            "The gff3 file is not an ordered tree structure: {} {} has parent {}",
                            kind,
                            id,
                            parent
                        ))
                    }
                }
            }
            _ => {}
        }
    }
    // finish off the last entry
    if let Some(anno) = finish(current.take(), selection.id, &mut without_cds) {
        result.push(anno);
    }
    if let Some(listed) = selection.transcripts {
        let mut details = String::new();
        if without_tags > 0 {
            details.push_str(&format!(", {} without the required tags", without_tags));
        }
        if without_cds > 0 {
            details.push_str(&format!(", {} without CDS", without_cds));
        }
        report_listed(listed, &found, result.len(), &details);
    }

    Ok(result)
}

fn get_attribute<'a>(attr_str: &'a str, attribute_name: &str) -> Option<&'a str> {
    for attribute in attr_str.split(';') {
        if attribute.starts_with(attribute_name) {
            let key_value: Vec<&str> = attribute.split('=').collect();
            if key_value.len() != 2 || key_value[0] != attribute_name {
                // make sure the attribute name is not just a prefix
                continue;
            }
            return Some(key_value[1]);
        }
    }
    None
}

// this is not the best place to put it semantically, but the read() function is in the other crate
// and this uses some utility functions from *this* crate.
pub fn write_sequence_annotations_to_file(
    out_path: &str,
    sequence_annotations: &[SeqAnnotation],
) -> Result<()> {
    let writer = get_writer(out_path)
        .with_context(|| format!("failed to open file {} for writing", out_path))?;
    let mut buf_writer = BufWriter::new(writer);
    for anno in sequence_annotations {
        let mut exons_str = String::with_capacity(anno.exons.len() * 10); // 10 is a guestimate
        for exon in &anno.exons {
            if !exons_str.is_empty() {
                exons_str.push(';')
            }
            exons_str.push_str(&exon.to_string())
        }
        let mut cds_str = String::with_capacity(anno.coding_sequences.len() * 10);
        let mut cds_phase_str = String::with_capacity(anno.coding_sequences.len() * 2); // that should be accurate
        for cds in &anno.coding_sequences {
            if !cds_str.is_empty() {
                cds_str.push(';');
                cds_phase_str.push(';');
            }
            cds_str.push_str(&cds.range.to_string());
            cds_phase_str.push(cds.phase.into());
        }
        buf_writer.write_all(
            format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                anno.name, anno.chr, anno.strand, anno.range, exons_str, cds_str, cds_phase_str
            )
            .as_bytes(),
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gff3_io() {
        let file = "/tmp/unit_test.transform_annotations.gff3";
        let anno_str = "# some coment
# another comment
chr1	test	gene	1	100	.	+	.	attrs
chr1	test	gene	1	100	.	+	.	attrs
chr1	test	gene	1	100	.	+	.	attrs
chr1	test	transcript	10	90	.	+	.	foo=bar;ID=transcript1;baz=quux;gene_type=protein_coding;transcript_type=protein_coding
chr1	test	exon	20	30	.	+	.	ID=ex1;Parent=transcript1;gene_type=protein_coding;transcript_type=protein_coding
chr1	test	exon	35	40	.	+	.	ID=ex2;Parent=transcript1;gene_type=protein_coding;transcript_type=protein_coding
chr1	test	CDS	20	25	.	+	2	Parent=transcript1;ID=cds1;bla=bla;gene_type=protein_coding;transcript_type=protein_coding
chr1	test	CDS	38	40	.	+	1	bla=bla;Parent=transcript1;ID=cds2;gene_type=protein_coding;transcript_type=protein_coding
chr2	test	transcript	10	90	.	+	.	foo=bar;ID=transcript2;baz=quux;gene_type=protein_coding;transcript_type=protein_coding
chr2	test	exon	20	30	.	+	.	ID=ex3;Parent=transcript2;gene_type=protein_coding;transcript_type=protein_coding
chr2	test	exon	35	40	.	+	.	ID=ex4;Parent=transcript2;gene_type=protein_coding;transcript_type=protein_coding
chr2	test	CDS	20	25	.	+	2	Parent=transcript2;ID=cds2;bla=bla;gene_type=protein_coding;transcript_type=protein_coding
chr2	test	CDS	38	40	.	+	1	bla=bla;Parent=transcript2;ID=cds3;gene_type=protein_coding;transcript_type=protein_coding
";
        let mut fd = std::fs::File::create(file).unwrap();
        fd.write_all(anno_str.as_bytes()).unwrap();
        drop(fd);

        let annos = transform_gff3_annotations(file, &TranscriptSelection::default()).unwrap();
        assert_eq!(annos.len(), 2);
        let a = &annos[0];
        assert_eq!(a.name, "transcript1");
        assert_eq!(a.chr, "chr1");
        assert_eq!(a.range, Interval::new(9, 90).unwrap());
        assert_eq!(a.exons.len(), 2);
        assert_eq!(a.exons[0], Interval::new(19, 30).unwrap());
        assert_eq!(a.exons[1], Interval::new(34, 40).unwrap());
        assert_eq!(a.coding_sequences.len(), 2);
        assert_eq!(a.coding_sequences[0].range, Interval::new(19, 25).unwrap());
        assert_eq!(a.coding_sequences[0].phase, Phase::Two);
        assert_eq!(a.coding_sequences[1].range, Interval::new(37, 40).unwrap());
        assert_eq!(a.coding_sequences[1].phase, Phase::One);

        let a = &annos[1];
        assert_eq!(a.name, "transcript2");
        assert_eq!(a.chr, "chr2");
        assert_eq!(a.range, Interval::new(9, 90).unwrap());
        assert_eq!(a.exons.len(), 2);
        assert_eq!(a.exons[0], Interval::new(19, 30).unwrap());
        assert_eq!(a.exons[1], Interval::new(34, 40).unwrap());
        assert_eq!(a.coding_sequences.len(), 2);
        assert_eq!(a.coding_sequences[0].range, Interval::new(19, 25).unwrap());
        assert_eq!(a.coding_sequences[0].phase, Phase::Two);
        assert_eq!(a.coding_sequences[1].range, Interval::new(37, 40).unwrap());
        assert_eq!(a.coding_sequences[1].phase, Phase::One);
    }

    #[test]
    fn transcripts_without_cds_are_left_out_also_at_the_end() {
        let file = "/tmp/unit_test.transform_no_cds.gff3";
        let types = "gene_type=protein_coding;transcript_type=protein_coding";
        let text = format!(
            "chr1\tt\ttranscript\t10\t90\t.\t+\t.\tID=t1;{types}\n\
             chr1\tt\texon\t20\t30\t.\t+\t.\tID=e1;Parent=t1;{types}\n\
             chr1\tt\tCDS\t20\t28\t.\t+\t0\tID=c1;Parent=t1;{types}\n\
             chr1\tt\ttranscript\t10\t90\t.\t+\t.\tID=t2;{types}\n\
             chr1\tt\texon\t20\t30\t.\t+\t.\tID=e2;Parent=t2;{types}\n",
            types = types
        );
        std::fs::write(file, text).unwrap();
        let annos = transform_gff3_annotations(file, &TranscriptSelection::default()).unwrap();
        assert_eq!(annos.iter().map(|a| a.name.as_str()).collect::<Vec<_>>(), vec!["t1"]);
        // with --id, a transcript is kept even without CDS (as before)
        let selection = TranscriptSelection { id: Some("t2"), ..Default::default() };
        let annos = transform_gff3_annotations(file, &selection).unwrap();
        assert_eq!(annos.len(), 1);
        assert!(annos[0].coding_sequences.is_empty());
    }

    #[test]
    fn required_tags() {
        let tags = Some(vec!["basic", "CCDS"]);
        assert!(has_tags("ID=t;tag=basic,CCDS,MANE_Select", &tags));
        assert!(!has_tags("ID=t;tag=basic", &tags));
        assert!(!has_tags("ID=t", &tags));
        assert!(has_tags("ID=t", &None));
    }

    #[test]
    fn test_region_file_io() {
        let file = "/tmp/unit_test.transform_annotations.regions";

        let annos = vec![
            SeqAnnotation::new(
                "transcript1".to_string(),
                "chr1".to_string(),
                Interval::new(1, 100).unwrap(),
                Strand::Plus,
                vec![
                    // exons
                    Interval::new(10, 20).unwrap(),
                    Interval::new(30, 40).unwrap(),
                ],
                vec![
                    // CDS
                    CDS::new(Interval::new(15, 20).unwrap(), Phase::Two),
                    CDS::new(Interval::new(32, 40).unwrap(), Phase::One),
                ],
            ),
            SeqAnnotation::new(
                "transcript2".to_string(),
                "chr2".to_string(),
                Interval::new(1, 100).unwrap(),
                Strand::Plus,
                vec![
                    // exons
                    Interval::new(10, 20).unwrap(),
                    Interval::new(30, 40).unwrap(),
                ],
                vec![
                    // CDS
                    CDS::new(Interval::new(15, 20).unwrap(), Phase::Two),
                    CDS::new(Interval::new(32, 40).unwrap(), Phase::One),
                ],
            ),
        ];

        write_sequence_annotations_to_file(file, &annos).unwrap();
        let annos2 = mutexpect::read_sequence_annotations_from_file(file, None).unwrap();
        assert_eq!(annos, annos2);
    }
}
