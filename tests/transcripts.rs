//! `--transcripts`, `--transcript-qc` and `--drop-failed-transcripts` on the
//! chr22 test data.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::Once;

/// Plus strand with observed LoF mutations, and two minus-strand transcripts.
const IDS: [&str; 3] = [
    "ENST00000263253.7",
    "ENST00000215862.4",
    "ENST00000343518.6",
];
/// A transcript of a protein-coding gene whose transcript_type is
/// nonsense_mediated_decay (left out by transform without --transcripts).
const NMD: &str = "ENST00000329620.5";
const GFF3: &str = "gencode.v19.CCDS.annotation.protein_coding_chr22.gff3.gz";
const GENOME: &str = "hg19_chr22.2bit";
const OBSERVED: &str = "observed_mutations_DDD_2017_chr22.txt";

fn test_data() -> PathBuf {
    static UNPACK: Once = Once::new();
    // not shared with the other test files, which may unpack at the same time
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("genovo_test_data_transcripts");
    UNPACK.call_once(|| {
        if !dir.join(GENOME).exists() {
            fs::create_dir_all(&dir).unwrap();
            let tarball = Path::new(env!("CARGO_MANIFEST_DIR")).join("test_data/test_data.tar.gz");
            let ok = Command::new("tar")
                .arg("xzf")
                .arg(&tarball)
                .arg("-C")
                .arg(&dir)
                .status()
                .expect("run tar")
                .success();
            assert!(ok, "unpacking {}", tarball.display());
        }
    });
    dir
}

fn out_dir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_genovo"))
        .current_dir(test_data())
        .args(args)
        .output()
        .expect("run genovo")
}

/// Run genovo, which must succeed; returns STDERR.
fn ok(args: &[&str]) -> String {
    let out = run(args);
    assert!(
        out.status.success(),
        "genovo {:?} failed:\n{}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stderr).unwrap()
}

fn p(path: &Path) -> &str {
    path.to_str().unwrap()
}

/// The first column of each line.
fn names(text: &str) -> BTreeSet<String> {
    text.lines()
        .map(|l| l.split('\t').next().unwrap().to_string())
        .collect()
}

/// The test annotation without gene_type and transcript_type.
fn untyped_gff3(dir: &Path) -> PathBuf {
    let regions = dir.join("all.txt");
    ok(&[
        "--action",
        "transform",
        "--gff3",
        GFF3,
        "--genomic-regions",
        p(&regions),
    ]);
    let out = Command::new("sh")
        .arg("-c")
        .arg(format!(
            "gzip -dc {} | sed -E 's/;(gene_type|transcript_type)=[^;]*//g'",
            test_data().join(GFF3).display()
        ))
        .output()
        .unwrap();
    assert!(out.status.success());
    let path = dir.join("untyped.gff3");
    fs::write(&path, out.stdout).unwrap();
    path
}

#[test]
fn listed_transcripts_from_any_gff3() {
    let dir = out_dir("genovo_transcripts_list");
    let all = dir.join("all_regions.txt");
    ok(&[
        "--action",
        "transform",
        "--gff3",
        GFF3,
        "--genomic-regions",
        p(&all),
    ]);
    let all = fs::read_to_string(all).unwrap();
    assert!(!all.contains(NMD));
    let untyped = untyped_gff3(&dir);

    // without the type attributes, transform fails unless the transcripts are listed
    let o = run(&[
        "--action",
        "transform",
        "--gff3",
        p(&untyped),
        "--genomic-regions",
        p(&dir.join("x.txt")),
    ]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("missing transcript_type attribute"));

    let list = dir.join("list.txt.gz");
    let text = format!(
        "# chosen\n{}\tEP300\n\n{} # minus\n{}\n{}\nENST99999999999.1\n",
        IDS[0], IDS[1], IDS[2], NMD
    );
    let mut gz = Command::new("gzip")
        .arg("-c")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    use std::io::Write;
    gz.stdin.take().unwrap().write_all(text.as_bytes()).unwrap();
    fs::write(&list, gz.wait_with_output().unwrap().stdout).unwrap();

    let regions = dir.join("regions.txt");
    let err = ok(&[
        "--action",
        "transform",
        "--gff3",
        p(&untyped),
        "--transcripts",
        p(&list),
        "--genomic-regions",
        p(&regions),
    ]);
    assert!(
        err.contains("4 of 5 listed transcripts kept; 1 not found (e.g. ENST99999999999.1)"),
        "{}",
        err
    );
    let regions = fs::read_to_string(regions).unwrap();
    let mut expected: BTreeSet<String> = IDS.iter().map(|s| s.to_string()).collect();
    expected.insert(NMD.to_string());
    assert_eq!(names(&regions), expected);
    // the protein-coding transcripts get the same regions as without --transcripts
    for line in regions.lines().filter(|l| !l.starts_with(NMD)) {
        assert!(all.lines().any(|a| a == line), "{}", line);
    }

    // --required-tag applies to the listed transcripts
    let err = ok(&[
        "--action",
        "transform",
        "--gff3",
        p(&untyped),
        "--transcripts",
        p(&list),
        "--required-tag",
        "appris_principal",
        "--genomic-regions",
        p(&dir.join("y.txt")),
    ]);
    assert!(
        err.contains("2 of 5 listed transcripts kept, 2 without the required tags"),
        "{}",
        err
    );

    // from a regions file, in another action
    let all_regions = dir.join("all_regions.txt");
    let possible = dir.join("possible.txt");
    let err = ok(&[
        "--action",
        "enumerate",
        "--genomic-regions",
        p(&all_regions),
        "--transcripts",
        p(&list),
        "--genome",
        GENOME,
        "--point-mutation-probabilities",
        "SNV_mutation_rate_model.txt",
        "--possible-mutations",
        p(&possible),
    ]);
    assert!(
        err.contains("3 of 5 listed transcripts kept; 2 not found"),
        "{}",
        err
    );
    let possible = fs::read_to_string(possible).unwrap();
    let transcripts: BTreeSet<&str> = possible
        .lines()
        .filter_map(|l| l.strip_prefix('#'))
        .collect();
    assert_eq!(transcripts, IDS.iter().copied().collect());
}

#[test]
fn listed_transcripts_must_follow_their_exons() {
    let dir = out_dir("genovo_transcripts_order");
    let gff3 = dir.join("bad.gff3");
    fs::write(
        &gff3,
        "chr1\tt\ttranscript\t1\t100\t.\t+\t.\tID=t1\n\
                      chr1\tt\ttranscript\t1\t100\t.\t+\t.\tID=t2\n\
                      chr1\tt\texon\t1\t100\t.\t+\t.\tID=e1;Parent=t1\n",
    )
    .unwrap();
    let list = dir.join("list.txt");
    fs::write(&list, "t1\n").unwrap();
    let o = run(&[
        "--action",
        "transform",
        "--gff3",
        p(&gff3),
        "--transcripts",
        p(&list),
        "--genomic-regions",
        p(&dir.join("r.txt")),
    ]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("not an ordered tree structure"));
    // exons of transcripts that are not listed may be anywhere
    fs::write(&list, "t2\n").unwrap();
    let err = ok(&[
        "--action",
        "transform",
        "--gff3",
        p(&gff3),
        "--transcripts",
        p(&list),
        "--genomic-regions",
        p(&dir.join("r.txt")),
    ]);
    assert!(
        err.contains("0 of 1 listed transcripts kept, 1 without CDS"),
        "{}",
        err
    );
    fs::write(&list, "# nothing\n").unwrap();
    let o = run(&[
        "--action",
        "transform",
        "--gff3",
        p(&gff3),
        "--transcripts",
        p(&list),
        "--genomic-regions",
        p(&dir.join("r.txt")),
    ]);
    assert!(String::from_utf8_lossy(&o.stderr).contains("no transcript IDs"));
}

/// The chr22 transcripts that fail a check: selenoproteins (internal TGA),
/// non-ATG starts and incomplete 5' ends, and two whose stop codon is split
/// over two exons, with the part in the last exon not marked as CDS in
/// GENCODE's GFF3.
const FAILED: [(&str, &str); 9] = [
    ("ENST00000333039.2", "start"),         // KIAA1644
    ("ENST00000380903.2", "internal_stop"), // SELO
    ("ENST00000381176.4", "frame,stop"),    // KIAA1644, split stop codon
    ("ENST00000381982.3", "frame,stop"),    // SEC14L4, split stop codon
    ("ENST00000396821.3", "start"),         // DDX17
    ("ENST00000400299.2", "internal_stop"), // SELM
    ("ENST00000400521.1", "internal_stop"), // TXNRD2
    ("ENST00000402395.1", "internal_stop"), // SELM
    ("ENST00000403230.1", "start"),         // DDX17, mRNA_start_NF
];

#[test]
fn transcript_checks() {
    let dir = out_dir("genovo_transcripts_qc");
    let report = dir.join("qc.tsv");
    let regions = dir.join("regions.txt");
    let bed = dir.join("needed.bed");
    let err = ok(&[
        "--action",
        "transform",
        "--gff3",
        GFF3,
        "--genome",
        GENOME,
        "--transcript-qc",
        p(&report),
        "--drop-failed-transcripts",
        "--genomic-regions",
        p(&regions),
        "--regions-bed",
        p(&bed),
    ]);
    assert!(
        err.contains("9 of 814 transcripts failed (start 3, frame 2, stop 2, internal_stop 4)"),
        "{}",
        err
    );
    let report = fs::read_to_string(report).unwrap();
    let mut lines = report.lines();
    assert_eq!(
        lines.next(),
        Some("transcript\tchromosome\tstrand\tcds_length\tchecks\tnoncanonical_introns")
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 814);
    let failed: BTreeSet<(&str, &str)> = rows
        .iter()
        .filter(|r| r[4] != "pass")
        .map(|r| (r[0], r[4]))
        .collect();
    assert_eq!(failed, FAILED.iter().copied().collect());
    assert!(rows
        .iter()
        .all(|r| r[4] != "pass" || r[3].parse::<usize>().unwrap() % 3 == 0));
    let ep300 = rows.iter().find(|r| r[0] == IDS[0]).unwrap();
    assert_eq!(ep300[1..], ["chr22", "+", "7245", "pass", "0"]);

    // the failed transcripts are left out of the regions and the BED file
    let kept = names(&fs::read_to_string(&regions).unwrap());
    assert_eq!(kept.len(), 805);
    assert!(FAILED.iter().all(|(t, _)| !kept.contains(*t)));
    let all_bed = dir.join("all.bed");
    ok(&[
        "--action",
        "transform",
        "--gff3",
        GFF3,
        "--regions-bed",
        p(&all_bed),
    ]);
    assert!(fs::metadata(&bed).unwrap().len() < fs::metadata(&all_bed).unwrap().len());

    // the report alone, from a regions file
    let again = dir.join("again.tsv");
    ok(&[
        "--action",
        "transform",
        "--genomic-regions",
        p(&regions),
        "--genome",
        GENOME,
        "--transcript-qc",
        p(&again),
    ]);
    assert!(fs::read_to_string(again)
        .unwrap()
        .lines()
        .skip(1)
        .all(|l| l.split('\t').nth(4) == Some("pass")));

    // in another action: classify leaves out the failed transcripts (SELO has
    // 3 observed mutations)
    let classify = |out: &Path, extra: &[&str]| -> String {
        let mut args = vec![
            "--action",
            "classify",
            "--gff3",
            GFF3,
            "--genome",
            GENOME,
            "--observed-mutations",
            OBSERVED,
            "--classified-mutations",
            p(out),
        ];
        args.extend(extra);
        ok(&args);
        fs::read_to_string(out).unwrap()
    };
    let all = classify(&dir.join("all_classified.txt"), &[]);
    assert_eq!(all.matches("ENST00000380903.2").count(), 3);
    let kept = classify(&dir.join("classified.txt"), &["--drop-failed-transcripts"]);
    assert!(FAILED.iter().all(|(t, _)| !kept.contains(*t)));
    assert_eq!(kept.lines().count(), all.lines().count() - 3);
}

#[test]
fn transcript_check_errors() {
    for args in [
        vec![
            "--action",
            "transform",
            "--gff3",
            GFF3,
            "--transcript-qc",
            "/dev/null",
        ],
        vec![
            "--action",
            "transform",
            "--gff3",
            GFF3,
            "--drop-failed-transcripts",
            "--genomic-regions",
            "/dev/null",
        ],
    ] {
        let o = run(&args);
        assert!(!o.status.success());
        assert!(
            String::from_utf8_lossy(&o.stderr).contains("need --genome"),
            "{:?}",
            args
        );
    }
}
