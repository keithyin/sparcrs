//! Streaming BAM subread reader using noodles-bam, mirroring smicing's
//! `io::sbr_reader`:
//!
//! - records are grouped by their `ch` (ZMW/channel) aux tag; same-channel
//!   records must be contiguous in the file (smicing asserts the same);
//! - each record must carry `ch` and `cx`; `rq` and `RG` are optional;
//! - a channel is named `{rg_name}/{ch}` where `rg_name` resolves the
//!   record's `RG` tag through the header's @RG lines (`ID` -> `RN`/`rn`,
//!   falling back to `ID`), like smicing's `get_rg_rn_mapping`.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::BufReader;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam as sam;
use sam::alignment::record::data::field::{Tag, Value};

use crate::pipeline::Read;

/// one ZMW channel worth of subreads
#[derive(Debug, Clone)]
pub struct BamChannel {
    pub ch: usize,
    /// `{rg_name}/{ch}` (smicing's channel qname)
    pub name: String,
    pub subreads: Vec<Read>,
}

/// concrete reader type produced by `bam::io::Reader::new` (bgzf-wrapped)
pub type BamReader = bam::io::Reader<bgzf::io::reader::Reader<BufReader<File>>>;

/// streaming iterator over channels; holds one channel in memory at a time
pub struct BamChannelReader {
    reader: BamReader,
    rg_rn_mapping: HashMap<String, String>,
    /// channel being accumulated, plus the RG tag of its first record
    pending: Option<(BamChannel, Option<String>)>,
    sealed: HashSet<usize>,
    finished: bool,
    /// cap on subreads per channel (smicing `max_passes`)
    max_passes: Option<usize>,
}

pub fn open_bam_channel_reader(
    path: &str,
    max_passes: Option<usize>,
) -> std::io::Result<BamChannelReader> {
    let file = File::open(path)?;
    let mut reader = bam::io::Reader::new(BufReader::new(file));
    let header = reader.read_header()?;
    let rg_rn_mapping = parse_rg_rn_mapping(&header);
    Ok(BamChannelReader {
        reader,
        rg_rn_mapping,
        pending: None,
        sealed: HashSet::new(),
        finished: false,
        max_passes,
    })
}

impl Iterator for BamChannelReader {
    type Item = std::io::Result<BamChannel>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }

        loop {
            let record = match self.reader.records().next() {
                Some(Ok(record)) => record,
                Some(Err(err)) => {
                    self.finished = true;
                    return Some(Err(err));
                }
                None => {
                    self.finished = true;
                    return self.pending.take().map(|(channel, _)| Ok(channel));
                }
            };

            let parsed = match parse_record(&record) {
                Ok(parsed) => parsed,
                Err(err) => {
                    self.finished = true;
                    return Some(Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        err,
                    )));
                }
            };
            let ch = parsed.ch;
            let rg = parsed.rg;

            if let Some((pending, _)) = &mut self.pending {
                if pending.ch == ch {
                    if self
                        .max_passes
                        .is_none_or(|max| pending.subreads.len() < max)
                    {
                        pending.subreads.push(parsed.read);
                    }
                    continue;
                }
                // channel switch: seal the pending channel
                assert!(
                    !self.sealed.contains(&pending.ch),
                    "channel subreads are not grouped together (ch {})",
                    pending.ch
                );
                let (done, done_rg) = self.pending.take().unwrap();
                self.sealed.insert(done.ch);
                let name = self.channel_name(done.ch, done_rg.as_deref());
                self.pending = Some((
                    BamChannel {
                        ch,
                        name: self.channel_name(ch, rg.as_deref()),
                        subreads: vec![parsed.read],
                    },
                    rg,
                ));
                return Some(Ok(BamChannel { name, ..done }));
            }

            self.pending = Some((
                BamChannel {
                    ch,
                    name: String::new(), // named when the channel is sealed
                    subreads: vec![parsed.read],
                },
                rg,
            ));
        }
    }
}

impl BamChannelReader {
    fn channel_name(&self, ch: usize, rg: Option<&str>) -> String {
        match rg {
            None => format!("{ch}"),
            Some("") => format!("{ch}"),
            Some(rg) => {
                let rg_name = self
                    .rg_rn_mapping
                    .get(rg)
                    .cloned()
                    .unwrap_or_else(|| rg.to_string());
                format!("{rg_name}/{ch}")
            }
        }
    }
}

struct ParsedRecord {
    read: Read,
    ch: usize,
    rg: Option<String>,
}

fn get_int(record: &bam::Record, tag: Tag) -> Option<i64> {
    record
        .data()
        .get(&tag)
        .and_then(|v| v.ok())
        .and_then(|v| v.as_int())
}

fn get_f32(record: &bam::Record, tag: Tag) -> Option<f32> {
    record
        .data()
        .get(&tag)
        .and_then(|v| v.ok())
        .and_then(|v| match v {
            Value::Float(f) => Some(f),
            _ => None,
        })
}

fn get_string(record: &bam::Record, tag: Tag) -> Option<String> {
    record
        .data()
        .get(&tag)
        .and_then(|v| v.ok())
        .and_then(|v| match v {
            Value::String(s) => Some(String::from_utf8_lossy(s.as_ref()).into_owned()),
            _ => None,
        })
}

fn tag(tag2: [u8; 2]) -> Tag {
    Tag::new(tag2[0], tag2[1])
}

/// parse one BAM record into a pipeline `Read`; errors mirror smicing's
/// `TryFrom<&Record> for Subread` (missing ch/cx).
fn parse_record(record: &bam::Record) -> Result<ParsedRecord, String> {
    let qname = record
        .name()
        .map(|n| String::from_utf8_lossy(n.as_ref()).into_owned())
        .unwrap_or_default();

    let ch = get_int(record, tag(*b"ch")).ok_or("ch not found")? as usize;
    let cx = get_int(record, tag(*b"cx")).ok_or_else(|| format!("no cx found. qname: {qname}"))?
        as usize;
    let rq = get_f32(record, tag(*b"rq"));
    let rg = get_string(record, Tag::READ_GROUP);

    let qual = {
        let qs = record.quality_scores();
        if qs.is_empty() {
            None
        } else {
            Some(qs.as_ref().to_vec())
        }
    };

    // lazy Sequence::as_ref returns the 4-bit packed bytes; use iter() to
    // get the decoded bases
    let seq: String = record.sequence().iter().map(|b| b as char).collect();

    Ok(ParsedRecord {
        read: Read {
            name: qname,
            seq,
            qual,
            cx,
            rq,
            status: Default::default(),
        },
        ch,
        rg,
    })
}

/// smicing `BamHeaderExt::get_rg_rn_mapping` equivalent: @RG lines, `ID` ->
/// `RN`/`rn`, falling back to `ID` when no RN tag exists.
pub fn parse_rg_rn_mapping(header: &sam::Header) -> HashMap<String, String> {
    let mut map = HashMap::new();
    for (id, read_group) in header.read_groups().iter() {
        let id = String::from_utf8_lossy(id.as_ref()).into_owned();
        let mut rn: Option<String> = None;
        for (tag, value) in read_group.other_fields().iter() {
            if matches!(tag.as_ref(), b"RN" | b"rn") {
                rn = Some(String::from_utf8_lossy(value).into_owned());
            }
        }
        map.insert(id.clone(), rn.unwrap_or(id));
    }
    map
}

#[cfg(test)]
mod tests {
    use super::*;
    use sam::alignment::RecordBuf;
    use sam::alignment::io::Write as _;
    use sam::alignment::record_buf::data::field::Value as BufValue;

    fn write_test_bam(path: &std::path::Path) {
        // header with one @RG line carrying an RN tag
        let header_text = "@HD\tVN:1.6\tSO:unsorted\n@RG\tID:rg1\tRN:movie1\n";

        let mut records = vec![];
        let mut push = |name: &str, ch: i64, cx: i64, rq: f32, seq: &str| {
            let mut record = RecordBuf::builder()
                .set_name(name)
                .set_sequence(seq.as_bytes().into())
                .build();
            record
                .data_mut()
                .insert(tag(*b"ch"), BufValue::Int32(ch as i32));
            record
                .data_mut()
                .insert(tag(*b"cx"), BufValue::Int32(cx as i32));
            record.data_mut().insert(tag(*b"rq"), BufValue::Float(rq));
            record
                .data_mut()
                .insert(Tag::READ_GROUP, BufValue::from("rg1"));
            records.push(record);
        };

        // channel 1: 3 identical 64bp subreads
        let seq1 = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG";
        push("1/0", 1, 3, 0.99, seq1);
        push("1/1", 1, 3, 0.98, seq1);
        push("1/2", 1, 3, 0.97, seq1);
        // channel 2: only 1 subread (falls back via too-few-passes)
        let seq2 = "TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAA";
        push("2/0", 2, 3, 0.99, seq2);

        let header = header_text.parse::<sam::Header>().unwrap();
        let file = File::create(path).unwrap();
        let mut writer = bam::io::Writer::new(file); // wraps in bgzf itself
        writer.write_alignment_header(&header).unwrap();
        for record in &records {
            writer.write_alignment_record(&header, record).unwrap();
        }
        // bgzf EOF block is written on drop
    }

    #[test]
    fn test_read_bam_channels() {
        let dir = tempfile::tempdir().unwrap();
        let bam_path = dir.path().join("subreads.bam");
        write_test_bam(&bam_path);

        let mut reader = open_bam_channel_reader(bam_path.to_str().unwrap(), None).unwrap();

        // rg rn mapping parsed from the header
        let header_map = reader.rg_rn_mapping.clone();
        assert_eq!(header_map.get("rg1").map(String::as_str), Some("movie1"));

        let ch1 = reader.next().unwrap().unwrap();
        assert_eq!(ch1.ch, 1);
        assert_eq!(ch1.name, "movie1/1");
        assert_eq!(ch1.subreads.len(), 3);
        assert_eq!(ch1.subreads[0].cx, 3);
        assert_eq!(ch1.subreads[0].rq, Some(0.99));
        assert_eq!(ch1.subreads[0].seq.len(), 63);
        assert_eq!(ch1.subreads[0].name, "1/0");

        let ch2 = reader.next().unwrap().unwrap();
        assert_eq!(ch2.ch, 2);
        assert_eq!(ch2.name, "movie1/2");
        assert_eq!(ch2.subreads.len(), 1);

        assert!(reader.next().is_none());
    }

    #[test]
    fn test_parse_rg_rn_mapping_fallback_to_id() {
        let header_text = "@HD\tVN:1.6\n@RG\tID:only-id\n";
        let header = header_text.parse::<sam::Header>().unwrap();
        let map = parse_rg_rn_mapping(&header);
        assert_eq!(map.get("only-id").map(String::as_str), Some("only-id"));
    }
}
