//! Browser-local research tool for detecting statistical hypermutation signatures.
//! The statistical test follows the default context model of LANL Hypermut 2.0:
//! https://www.hiv.lanl.gov/content/sequence/HYPERMUT/background.html
//! The Fisher alternative is enrichment, as in Hypermut 3.
//! Alignment is heuristic global affine-gap alignment rather than MSA.
use block_aligner::{
    cigar::{Cigar, Operation},
    scan_block::{Block, PaddedBytes},
    scores::{Gaps, NucMatrix},
};
use wasm_bindgen::prelude::*;

const MAX_LENGTH: usize = 100_000;
const MATRIX: NucMatrix = NucMatrix::new_simple(2, -3);
const GAPS: Gaps = Gaps {
    open: -5,
    extend: -1,
};

#[derive(Debug)]
struct Record {
    id: String,
    bases: Vec<u8>,
}

fn parse_fasta(input: &str) -> Result<Vec<Record>, String> {
    let mut records: Vec<Record> = Vec::new();
    for (line_index, line) in input.trim_start_matches('\u{feff}').lines().enumerate() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(header) = line.strip_prefix('>') {
            let id = header
                .split_whitespace()
                .next()
                .ok_or_else(|| format!("Missing FASTA identifier on line {}", line_index + 1))?;
            records.push(Record {
                id: id.to_owned(),
                bases: Vec::new(),
            });
        } else {
            let record = records
                .last_mut()
                .ok_or_else(|| format!("Expected FASTA header before line {}", line_index + 1))?;
            for byte in line.bytes().filter(|b| !b.is_ascii_whitespace()) {
                let b = byte.to_ascii_uppercase();
                match b {
                    b'A' | b'C' | b'G' | b'T' => record.bases.push(b),
                    b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V' | b'N' => {
                        record.bases.push(b'N')
                    }
                    b'U' => record.bases.push(b'T'),
                    b'-' => (), // Discard input alignment gaps before realignment.
                    _ => return Err(format!("Invalid nucleotide on line {}", line_index + 1)),
                }
                if record.bases.len() > MAX_LENGTH {
                    return Err(format!(
                        "Sequence {} exceeds {} nucleotides",
                        record.id, MAX_LENGTH
                    ));
                }
            }
        }
    }
    if records.len() < 2 {
        return Err("FASTA must contain a reference and at least one query sequence".into());
    }
    for r in &records {
        if r.bases.is_empty() {
            return Err(format!("Empty sequence: {}", r.id));
        }
    }
    Ok(records)
}

#[derive(Default, Debug, PartialEq, Eq)]
struct Counts {
    target_sites: usize,
    target_mutations: usize,
    control_sites: usize,
    control_mutations: usize,
}

impl Counts {
    fn observe(&mut self, ancestor: u8, query: &[u8], i: usize) {
        if ancestor != b'G' || i + 2 >= query.len() {
            return;
        }
        let [center, next, after] = [query[i], query[i + 1], query[i + 2]];
        if ![center, next, after]
            .iter()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        {
            return;
        }
        let mutated = usize::from(center == b'A');
        // The two downstream nucleotides are from the ungapped query sequence.
        // Target and control contexts partition the unambiguous possibilities.
        if matches!(next, b'A' | b'G') && after != b'C' {
            self.target_sites += 1;
            self.target_mutations += mutated;
        } else {
            self.control_sites += 1;
            self.control_mutations += mutated;
        }
    }

    fn pvalue(&self) -> Option<f64> {
        let n = self.target_sites + self.control_sites;
        if self.target_sites == 0 || self.control_sites == 0 {
            return None;
        }
        let m = self.target_mutations + self.control_mutations;
        // Feasible maximum number of mutations in target contexts, conditional
        // on the margins. Work in log space to avoid integer overflow and underflow.
        let lo = m.saturating_sub(self.control_sites);
        if self.target_mutations == lo {
            return Some(1.0);
        }
        let hi = self.target_sites.min(m);
        let mut log_factorials = Vec::with_capacity(n + 1);
        log_factorials.push(0.0);
        for k in 1..=n {
            log_factorials.push(log_factorials[k - 1] + (k as f64).ln());
        }
        let log_choose =
            |a: usize, b: usize| log_factorials[a] - log_factorials[b] - log_factorials[a - b];
        let denom = log_choose(n, m);
        let mut log_sum = f64::NEG_INFINITY;
        for k in self.target_mutations..=hi {
            let x =
                log_choose(self.target_sites, k) + log_choose(self.control_sites, m - k) - denom;
            let max = log_sum.max(x);
            log_sum = max + ((log_sum - max).exp() + (x - max).exp()).ln();
        }
        Some(log_sum.exp().clamp(0.0, 1.0))
    }
}

struct Aligner {
    reference: PaddedBytes,
    query: PaddedBytes,
    block: Block<true, false>,
    cigar: Cigar,
    min_size: usize,
    max_size: usize,
}

impl Aligner {
    fn new(reference: &[u8], max_query_len: usize) -> Self {
        let max_len = reference.len().max(max_query_len);
        let min_size = block_aligner::percent_len(max_len, 0.01).min(128);
        let max_size = block_aligner::percent_len(max_len, 0.10).clamp(256, 2048);
        Self {
            reference: PaddedBytes::from_bytes::<NucMatrix>(reference, max_size),
            query: PaddedBytes::new::<NucMatrix>(max_query_len, max_size),
            block: Block::new(max_query_len, reference.len(), max_size),
            cigar: Cigar::new(max_query_len, reference.len()),
            min_size,
            max_size,
        }
    }

    fn count(&mut self, reference: &[u8], query: &[u8]) -> Result<Counts, String> {
        self.query.set_bytes::<NucMatrix>(query, self.max_size);
        self.block.align(
            &self.query,
            &self.reference,
            &MATRIX,
            GAPS,
            self.min_size..=self.max_size,
            0,
        );
        let res = self.block.res();
        if res.query_idx != query.len() || res.reference_idx != reference.len() {
            return Err("Global alignment did not consume both sequences".into());
        }
        self.block.trace().cigar_eq(
            &self.query,
            &self.reference,
            res.query_idx,
            res.reference_idx,
            &mut self.cigar,
        );
        let (mut qi, mut ri) = (0usize, 0usize);
        let mut counts = Counts::default();
        for index in 0..self.cigar.len() {
            let item = self.cigar.get(index);
            match item.op {
                Operation::M | Operation::Eq | Operation::X => {
                    if qi + item.len > query.len() || ri + item.len > reference.len() {
                        return Err("Invalid alignment traceback".into());
                    }
                    for k in 0..item.len {
                        counts.observe(reference[ri + k], query, qi + k);
                    }
                    qi += item.len;
                    ri += item.len;
                }
                Operation::I => qi += item.len,
                Operation::D => ri += item.len,
                Operation::Sentinel => return Err("Invalid alignment traceback operation".into()),
            }
        }
        if qi != query.len() || ri != reference.len() {
            return Err("Incomplete alignment traceback".into());
        }
        Ok(counts)
    }
}

fn csv_field(value: &str) -> String {
    if value.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}

/// Analyze records independently against the first FASTA record, in input order.
/// A comparison lacking either class of evaluable site has blank result fields.
/// P-values are unadjusted, and significance is p < alpha.
pub fn analyze(input: &str, alpha: f64) -> Result<String, String> {
    if !alpha.is_finite() || alpha <= 0.0 || alpha > 1.0 {
        return Err("Significance threshold must be greater than zero and at most one".into());
    }
    let records = parse_fasta(input)?;
    let reference = &records[0].bases;
    let max_query_len = records[1..].iter().map(|r| r.bases.len()).max().unwrap();
    let mut aligner = Aligner::new(reference, max_query_len);
    let mut output = String::from("seqid,is_hypermutated,pvalue\n");
    use std::fmt::Write;
    for record in &records[1..] {
        let id = csv_field(&record.id);
        let p = aligner.count(reference, &record.bases)?.pvalue();
        match p {
            Some(p) => writeln!(&mut output, "{id},{},{p:.15e}", p < alpha).unwrap(),
            None => writeln!(&mut output, "{id},,").unwrap(),
        }
    }
    Ok(output)
}

#[wasm_bindgen]
pub fn analyze_fasta(input: &str, alpha: f64) -> Result<String, JsValue> {
    analyze(input, alpha).map_err(|e| JsValue::from_str(&e))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fisher_known_table() {
        let c = Counts {
            target_sites: 10,
            target_mutations: 8,
            control_sites: 10,
            control_mutations: 1,
        };
        assert!((c.pvalue().unwrap() - 0.0027387473207906646).abs() < 1e-12);
        let reversed = Counts {
            target_sites: 10,
            target_mutations: 1,
            control_sites: 10,
            control_mutations: 8,
        };
        assert!(reversed.pvalue().unwrap() > 0.99);
        let c = Counts {
            target_sites: 5,
            ..Default::default()
        };
        assert_eq!(c.pvalue(), None);
    }

    #[test]
    fn context_and_ambiguity() {
        let mut c = Counts::default();
        c.observe(b'G', b"AAA", 0);
        c.observe(b'G', b"ACC", 0);
        c.observe(b'G', b"GAT", 0);
        c.observe(b'G', b"ANX", 0);
        c.observe(b'G', b"AG", 0);
        assert_eq!(
            c,
            Counts {
                target_sites: 2,
                target_mutations: 1,
                control_sites: 1,
                control_mutations: 1
            }
        );
    }

    #[test]
    fn fasta_and_csv() {
        let s =
            ">ref description\nGAAGCC\n>same\ngaa-gcc\n>empty-stat\nNNNNNN\n>id,quote\"\nGAAGCC\n";
        let csv = analyze(s, 0.05).unwrap();
        assert_eq!(csv, "seqid,is_hypermutated,pvalue\nsame,false,1.000000000000000e0\nempty-stat,,\n\"id,quote\"\"\",false,1.000000000000000e0\n");
        assert!(analyze(">ref\nA", 0.05).is_err());
        assert!(analyze(">ref\nA\n>q\n!", 0.05).is_err());
        assert!(analyze(s, 0.0).is_err());
    }

    #[test]
    fn alignment_consumes_insertions_and_deletions() {
        let r = b"ATGACCTAGTACGGATCA";
        let q = b"ATGACCCTAGTACGATCA";
        let mut a = Aligner::new(r, q.len());
        assert!(a.count(r, q).is_ok());
        assert!(a.count(r, b"A").is_ok());
    }
}
