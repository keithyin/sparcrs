//! Minimal FASTA/FASTQ reader (no external deps; plain text only).

use std::fs::File;
use std::io::{BufRead, BufReader};

#[derive(Debug, Clone)]
pub struct FastxRecord {
    /// record name without the leading `>`/`@` and without comment
    pub name: String,
    pub seq: String,
    /// only for FASTQ; raw phred+33 values (kept for future quality-aware
    /// filtering, mirroring smicing's `Subread::qual`)
    #[allow(dead_code)]
    pub qual: Option<Vec<u8>>,
}

pub fn is_fastq(path: &str) -> bool {
    let lower = path.to_lowercase();
    lower.ends_with(".fq") || lower.ends_with(".fastq")
}

pub fn read_fastx(path: &str) -> std::io::Result<Vec<FastxRecord>> {
    let reader = BufReader::new(File::open(path)?);
    if is_fastq(path) {
        read_fastq(reader)
    } else {
        read_fasta(reader)
    }
}

fn read_fasta(reader: impl BufRead) -> std::io::Result<Vec<FastxRecord>> {
    let mut records = vec![];
    let mut name: Option<String> = None;
    let mut seq = String::new();

    for line in reader.lines() {
        let line = line?;
        if let Some(stripped) = line.strip_prefix('>') {
            if let Some(name) = name.take() {
                records.push(FastxRecord {
                    name,
                    seq: std::mem::take(&mut seq),
                    qual: None,
                });
            }
            let header = stripped.trim();
            let name_end = header
                .find(|c: char| c.is_whitespace())
                .unwrap_or(header.len());
            name = Some(header[..name_end].to_string());
        } else if name.is_some() {
            seq.push_str(line.trim());
        }
    }
    if let Some(name) = name.take() {
        records.push(FastxRecord {
            name,
            seq,
            qual: None,
        });
    }
    Ok(records)
}

fn read_fastq(reader: impl BufRead) -> std::io::Result<Vec<FastxRecord>> {
    let mut records = vec![];
    let mut lines = reader.lines();

    while let Some(header) = lines.next() {
        let header = header?;
        if header.is_empty() {
            continue;
        }
        assert!(header.starts_with('@'), "invalid fastq header: {header}");
        let header = header.trim();
        let name_end = header
            .find(|c: char| c.is_whitespace())
            .unwrap_or(header.len());
        let name = header[1..name_end].to_string();

        let seq = lines
            .next()
            .expect("truncated fastq record")?
            .trim()
            .to_string();
        let plus = lines.next().expect("truncated fastq record")?;
        assert!(plus.starts_with('+'), "invalid fastq separator: {plus}");
        let qual_line = lines.next().expect("truncated fastq record")?;
        let qual = qual_line.trim().as_bytes().to_vec();
        assert_eq!(
            qual.len(),
            seq.len(),
            "fastq qual length mismatch for record {name}"
        );

        records.push(FastxRecord {
            name,
            seq,
            qual: Some(qual),
        });
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_fasta() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fa");
        std::fs::write(&path, ">r1 comment\nACGT\nTT\n>r2\nGG\n").unwrap();
        let records = read_fastx(path.to_str().unwrap()).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].name, "r1");
        assert_eq!(records[0].seq, "ACGTTT");
        assert_eq!(records[1].name, "r2");
        assert_eq!(records[1].seq, "GG");
    }

    #[test]
    fn test_read_fastq() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        std::fs::write(&path, "@r1\nACGT\n+\nIIII\n@r2 cmt\nGG\n+\n!!\n").unwrap();
        let records = read_fastx(path.to_str().unwrap()).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].name, "r1");
        assert_eq!(records[0].seq, "ACGT");
        assert_eq!(records[0].qual.as_deref(), Some(b"IIII".as_slice()));
        assert_eq!(records[1].name, "r2");
    }
}
