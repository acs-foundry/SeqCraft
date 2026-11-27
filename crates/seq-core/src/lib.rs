#![forbid(unsafe_code)]

//! `seq-core` — Layer 0 Sequence IR, Parsers (FASTA / A3M / Clustal), Biophysical Calculator
//! (`MW`, Henderson-Hasselbalch `pI`, `ε280`, GRAVY, Aliphatic Index, Wilkinson-Harrison /
//! CamSol-style Solubility & Expression Predictor), and PTM/Developability Motif Scanner.

use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Safety cap for sequence length to prevent hostile memory allocations.
pub const MAX_SEQ_LEN: usize = 200_000;

#[derive(Debug, Error)]
pub enum SeqError {
    #[error("empty sequence input")]
    EmptyInput,
    #[error("sequence exceeds safety cap of {MAX_SEQ_LEN} residues (got {0})")]
    TooLong(usize),
    #[error("parse error: {0}")]
    Parse(String),
    #[error("invalid argument: {0}")]
    InvalidArg(String),
}

/// Sequence alphabet classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Alphabet {
    Protein,
    Dna,
    Rna,
}

/// Single FASTA/MSA biological sequence record.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeqRecord {
    pub id: String,
    pub description: String,
    pub sequence: String,
    pub alphabet: Alphabet,
}

/// Detected PTM or chemical stability motif along a protein sequence.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequenceLiability {
    pub kind: String,
    pub position_1based: usize,
    pub motif: String,
    pub severity: String,
    pub mitigation: String,
}

/// Comprehensive biophysical, solubility, and expression profile of a protein sequence.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProteinBiophysicsReport {
    pub id: String,
    pub length: usize,
    pub molecular_weight_da: f64,
    pub isoelectric_point_pi: f64,
    pub net_charge_ph74: f64,
    pub ext_coeff_reduced_m1cm1: f64,
    pub ext_coeff_oxidized_m1cm1: f64,
    pub abs_01pct_reduced: f64,
    pub gravy: f64,
    pub aliphatic_index: f64,
    pub aromaticity_pct: f64,
    pub charge_positive_count: usize,
    pub charge_negative_count: usize,
    pub cys_count: usize,
    /// Wilkinson-Harrison / CamSol-style composite solubility probability (`0.0..=1.0`).
    pub solubility_score_0_1: f64,
    pub solubility_verdict: String,
    pub recommended_expression_host: String,
    pub liabilities: Vec<SequenceLiability>,
}

/// Sanitize a raw protein sequence keeping uppercase IUPAC letters (and optional gaps `-`).
#[must_use]
pub fn sanitize_protein(raw: &str, keep_gaps: bool) -> String {
    raw.chars()
        .filter_map(|c| {
            let u = c.to_ascii_uppercase();
            if "ACDEFGHIKLMNPQRSTVWYBZX".contains(u) {
                Some(u)
            } else if keep_gaps && u == '-' {
                Some('-')
            } else {
                None
            }
        })
        .collect()
}

/// Sanitize a DNA sequence keeping only `A`, `C`, `G`, `T` (converting `U -> T`).
#[must_use]
pub fn sanitize_dna(raw: &str) -> String {
    raw.chars()
        .filter_map(|c| match c.to_ascii_uppercase() {
            'A' | 'C' | 'G' | 'T' => Some(c.to_ascii_uppercase()),
            'U' => Some('T'),
            _ => None,
        })
        .collect()
}

/// Parse one or more FASTA/A3M records (accepts raw headerless sequences as a single record).
pub fn parse_fasta_records(text: &str, keep_gaps: bool) -> Result<Vec<SeqRecord>, SeqError> {
    let mut out = Vec::new();
    let mut cur_id = String::new();
    let mut cur_desc = String::new();
    let mut cur_seq = String::new();
    let mut saw_header = false;

    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with(';') || t.starts_with('#') {
            continue;
        }
        if let Some(hdr) = t.strip_prefix('>') {
            if saw_header && !cur_seq.is_empty() {
                if cur_seq.len() > MAX_SEQ_LEN {
                    return Err(SeqError::TooLong(cur_seq.len()));
                }
                let alpha = infer_alphabet(&cur_seq);
                out.push(SeqRecord {
                    id: cur_id,
                    description: cur_desc,
                    sequence: cur_seq,
                    alphabet: alpha,
                });
                cur_seq = String::new();
            }
            saw_header = true;
            let mut parts = hdr.splitn(2, char::is_whitespace);
            cur_id = parts.next().unwrap_or("seq").trim().to_string();
            cur_desc = parts.next().unwrap_or("").trim().to_string();
        } else {
            for ch in t.chars() {
                if ch.is_ascii_alphabetic() || (keep_gaps && ch == '-') {
                    cur_seq.push(ch.to_ascii_uppercase());
                }
            }
        }
    }
    if !cur_seq.is_empty() {
        if cur_seq.len() > MAX_SEQ_LEN {
            return Err(SeqError::TooLong(cur_seq.len()));
        }
        let alpha = infer_alphabet(&cur_seq);
        out.push(SeqRecord {
            id: if saw_header && !cur_id.is_empty() {
                cur_id
            } else {
                "query".to_string()
            },
            description: cur_desc,
            sequence: cur_seq,
            alphabet: alpha,
        });
    }
    if out.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    Ok(out)
}

#[must_use]
pub fn infer_alphabet(seq: &str) -> Alphabet {
    let letters: Vec<char> = seq.chars().filter(char::is_ascii_alphabetic).collect();
    if letters.is_empty() {
        return Alphabet::Protein;
    }
    let dna_cnt = letters
        .iter()
        .filter(|&&c| matches!(c, 'A' | 'C' | 'G' | 'T' | 'N'))
        .count();
    let rna_cnt = letters
        .iter()
        .filter(|&&c| matches!(c, 'A' | 'C' | 'G' | 'U' | 'N'))
        .count();
    let frac_dna = dna_cnt as f64 / letters.len() as f64;
    let frac_rna = rna_cnt as f64 / letters.len() as f64;
    if frac_dna > 0.95 && letters.len() >= 12 {
        Alphabet::Dna
    } else if frac_rna > 0.95 && letters.contains(&'U') && letters.len() >= 12 {
        Alphabet::Rna
    } else {
        Alphabet::Protein
    }
}

/// Translate a DNA coding sequence (frame 0) into a protein sequence (stopping at `*`).
#[must_use]
pub fn translate_dna(dna: &str) -> String {
    let clean = sanitize_dna(dna);
    let b = clean.as_bytes();
    let mut out = String::with_capacity(b.len() / 3);
    for chunk in b.as_chunks::<3>().0 {
        let aa = codon_to_aa(chunk);
        if aa == '*' {
            break;
        }
        out.push(aa);
    }
    out
}

/// Reverse-complement a DNA string (`5'->3'`).
#[must_use]
pub fn reverse_complement(dna: &str) -> String {
    sanitize_dna(dna)
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            other => other,
        })
        .collect()
}

#[must_use]
pub fn codon_to_aa(codon: &[u8]) -> char {
    match codon {
        b"TTT" | b"TTC" => 'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => 'L',
        b"ATT" | b"ATC" | b"ATA" => 'I',
        b"ATG" => 'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => 'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => 'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => 'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => 'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => 'A',
        b"TAT" | b"TAC" => 'Y',
        b"TAA" | b"TAG" | b"TGA" => '*',
        b"CAT" | b"CAC" => 'H',
        b"CAA" | b"CAG" => 'Q',
        b"AAT" | b"AAC" => 'N',
        b"AAA" | b"AAG" => 'K',
        b"GAT" | b"GAC" => 'D',
        b"GAA" | b"GAG" => 'E',
        b"TGT" | b"TGC" => 'C',
        b"TGG" => 'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => 'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => 'G',
        _ => 'X',
    }
}

fn residue_mw(aa: char) -> f64 {
    match aa {
        'A' => 71.0788,
        'R' => 156.1875,
        'N' => 114.1038,
        'D' => 115.0886,
        'C' => 103.1388,
        'E' => 129.1155,
        'Q' => 128.1307,
        'G' => 57.0519,
        'H' => 137.1411,
        'I' => 113.1594,
        'L' => 113.1594,
        'K' => 128.1741,
        'M' => 131.1926,
        'F' => 147.1766,
        'P' => 97.1167,
        'S' => 87.0782,
        'T' => 101.1051,
        'W' => 186.2132,
        'Y' => 163.1760,
        'V' => 99.1326,
        _ => 110.0,
    }
}

fn kyte_doolittle(aa: char) -> f64 {
    match aa {
        'I' => 4.5,
        'V' => 4.2,
        'L' => 3.8,
        'F' => 2.8,
        'C' => 2.5,
        'M' => 1.9,
        'A' => 1.8,
        'G' => -0.4,
        'T' => -0.7,
        'S' => -0.8,
        'W' => -0.9,
        'Y' => -1.3,
        'P' => -1.6,
        'H' => -3.2,
        'E' | 'Q' | 'D' | 'N' => -3.5,
        'K' => -3.9,
        'R' => -4.5,
        _ => 0.0,
    }
}

/// Net charge at a given pH via exact Henderson-Hasselbalch summation (EMBOSS/Bjellqvist pKa set).
#[must_use]
pub fn net_charge_at_ph(seq: &str, ph: f64) -> f64 {
    let mut n_d = 0.0;
    let mut n_e = 0.0;
    let mut n_c = 0.0;
    let mut n_y = 0.0;
    let mut n_h = 0.0;
    let mut n_k = 0.0;
    let mut n_r = 0.0;
    for ch in seq.chars() {
        match ch {
            'D' => n_d += 1.0,
            'E' => n_e += 1.0,
            'C' => n_c += 1.0,
            'Y' => n_y += 1.0,
            'H' => n_h += 1.0,
            'K' => n_k += 1.0,
            'R' => n_r += 1.0,
            _ => {}
        }
    }
    let pos = 1.0 / (1.0 + 10.0_f64.powf(ph - 8.0))
        + n_h / (1.0 + 10.0_f64.powf(ph - 6.0))
        + n_k / (1.0 + 10.0_f64.powf(ph - 10.5))
        + n_r / (1.0 + 10.0_f64.powf(ph - 12.5));
    let neg = 1.0 / (1.0 + 10.0_f64.powf(3.2 - ph))
        + n_d / (1.0 + 10.0_f64.powf(3.9 - ph))
        + n_e / (1.0 + 10.0_f64.powf(4.25 - ph))
        + n_c / (1.0 + 10.0_f64.powf(8.3 - ph))
        + n_y / (1.0 + 10.0_f64.powf(10.1 - ph));
    pos - neg
}

/// Analyze full protein sequence biophysics, solubility/expression score, and PTM liabilities.
pub fn analyze_protein_biophysics(
    id: &str,
    raw_seq: &str,
) -> Result<ProteinBiophysicsReport, SeqError> {
    let seq = sanitize_protein(raw_seq, false);
    if seq.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    let n = seq.len();
    let mw = 18.01528 + seq.chars().map(residue_mw).sum::<f64>();

    // Bisection for exact pI
    let mut lo = 0.0_f64;
    let mut hi = 14.0_f64;
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        if net_charge_at_ph(&seq, mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let pi = 0.5 * (lo + hi);
    let q74 = net_charge_at_ph(&seq, 7.4);

    let count = |c: char| seq.chars().filter(|&x| x == c).count();
    let n_w = count('W') as f64;
    let n_y = count('Y') as f64;
    let n_c = count('C');
    let ext_red = n_w * 5500.0 + n_y * 1490.0;
    let ext_ox = ext_red + ((n_c / 2) as f64) * 125.0;
    let abs01 = ext_red / mw.max(1.0);

    let gravy = seq.chars().map(kyte_doolittle).sum::<f64>() / (n as f64);
    let x_a = (count('A') as f64 / n as f64) * 100.0;
    let x_v = (count('V') as f64 / n as f64) * 100.0;
    let x_i = (count('I') as f64 / n as f64) * 100.0;
    let x_l = (count('L') as f64 / n as f64) * 100.0;
    let aliphatic = x_a + 2.9 * x_v + 3.9 * (x_i + x_l);
    let arom_pct = ((count('F') + count('W') + count('Y')) as f64 / n as f64) * 100.0;

    let pos_cnt = count('K') + count('R');
    let neg_cnt = count('D') + count('E');

    // Wilkinson-Harrison revised soluble expression model (cv = λ1*(N+G+P+S)/n + λ2*|(R+K)-(D+E)|/n)
    let turn_frac = (count('N') + count('G') + count('P') + count('S')) as f64 / (n as f64);
    let net_chg_frac = ((pos_cnt as f64) - (neg_cnt as f64)).abs() / (n as f64);
    let cv = 15.43 * turn_frac - 29.56 * (net_chg_frac - 0.03).abs();
    let wh_delta = 1.71 - cv; // negative -> soluble, positive -> insoluble
    let wh_prob = 1.0 / (1.0 + (wh_delta * 0.85).exp());
    // Blend with GRAVY solubility adjustment
    let gravy_adj = (-gravy * 0.18).clamp(-0.20, 0.18);
    let sol_score = (wh_prob + gravy_adj).clamp(0.05, 0.98);

    let solubility_verdict = if sol_score >= 0.65 {
        "High Soluble Expression Likely".to_string()
    } else if sol_score >= 0.42 {
        "Moderate Solubility (Consider SUMO/MBP Tag or 18°C Induction)".to_string()
    } else {
        "Inclusion-Body / Aggregation Risk (Redesign Hydrophobic Patches or Use Eukaryotic Host)"
            .to_string()
    };

    // Scan PTM & developability liabilities
    let bytes = seq.as_bytes();
    let mut liabilities = Vec::new();
    let mut nglyc_count = 0usize;
    for i in 0..bytes.len() {
        if i + 2 < bytes.len()
            && bytes[i] == b'N'
            && bytes[i + 1] != b'P'
            && matches!(bytes[i + 2], b'S' | b'T')
        {
            nglyc_count += 1;
            liabilities.push(SequenceLiability {
                kind: "N-Glycosylation Sequon".to_string(),
                position_1based: i + 1,
                motif: String::from_utf8_lossy(&bytes[i..i + 3]).to_string(),
                severity: "Medium".to_string(),
                mitigation: "Glycosylated in HEK293/CHO/Pichia (unglycosylated in E. coli); mutate N->Q if unwanted.".to_string(),
            });
        }
        if i + 1 < bytes.len() && bytes[i] == b'N' && matches!(bytes[i + 1], b'G' | b'S' | b'N') {
            liabilities.push(SequenceLiability {
                kind: "Deamidation Motif".to_string(),
                position_1based: i + 1,
                motif: String::from_utf8_lossy(&bytes[i..i + 2]).to_string(),
                severity: if bytes[i + 1] == b'G' { "High" } else { "Low" }.to_string(),
                mitigation: "Consider N->Q or G->A/S if solvent-exposed.".to_string(),
            });
        }
        if i + 1 < bytes.len() && bytes[i] == b'D' && matches!(bytes[i + 1], b'G' | b'S' | b'P') {
            liabilities.push(SequenceLiability {
                kind: "Asp Isomerization / Cleavage".to_string(),
                position_1based: i + 1,
                motif: String::from_utf8_lossy(&bytes[i..i + 2]).to_string(),
                severity: if bytes[i + 1] == b'G' {
                    "Medium"
                } else {
                    "Low"
                }
                .to_string(),
                mitigation: "Consider D->E if located in a flexible loop.".to_string(),
            });
        }
    }
    if n_c % 2 == 1 {
        liabilities.push(SequenceLiability {
            kind: "Unpaired Cysteine".to_string(),
            position_1based: seq.find('C').map_or(1, |i| i + 1),
            motif: format!("{n_c} Cys total (odd)"),
            severity: "High".to_string(),
            mitigation: "Risk of covalent dimerization/scrambling; mutate free Cys->Ser/Ala."
                .to_string(),
        });
    }

    let recommended_expression_host = if nglyc_count >= 2 || n_c >= 6 || mw > 70_000.0 {
        "Expi293F / CHO (Mammalian secretory for complex disulfides/glycosylation)".to_string()
    } else if n_c >= 2 && n_c % 2 == 0 {
        "E. coli SHuffle T7 / Origami (oxidizing cytoplasm) or Pichia pastoris".to_string()
    } else if sol_score < 0.45 {
        "E. coli BL21(DE3) with N-terminal His6-SUMO tag at 18°C".to_string()
    } else {
        "E. coli BL21(DE3) (pET-28a, standard soluble expression)".to_string()
    };

    let r2 = |x: f64| (x * 100.0).round() / 100.0;
    Ok(ProteinBiophysicsReport {
        id: id.to_string(),
        length: n,
        molecular_weight_da: r2(mw),
        isoelectric_point_pi: r2(pi),
        net_charge_ph74: r2(q74),
        ext_coeff_reduced_m1cm1: ext_red.round(),
        ext_coeff_oxidized_m1cm1: ext_ox.round(),
        abs_01pct_reduced: (abs01 * 1000.0).round() / 1000.0,
        gravy: r2(gravy),
        aliphatic_index: r2(aliphatic),
        aromaticity_pct: r2(arom_pct),
        charge_positive_count: pos_cnt,
        charge_negative_count: neg_cnt,
        cys_count: n_c,
        solubility_score_0_1: r2(sol_score),
        solubility_verdict,
        recommended_expression_host,
        liabilities,
    })
}

/// Render Markdown summary for protein biophysics and developability liabilities.
#[must_use]
pub fn render_biophysics_markdown(rep: &ProteinBiophysicsReport) -> String {
    let mut md = String::new();
    let _ = writeln!(
        md,
        "# SeqCraft Protein Biophysics & Expression Audit: {}\n",
        rep.id
    );
    let _ = writeln!(
        md,
        "- **Length:** `{} aa` | **MW:** `{:.2} Da` (`{:.2} kDa`) | **pI:** `{:.2}` | **Charge (pH 7.4):** `{:+.2}`",
        rep.length,
        rep.molecular_weight_da,
        rep.molecular_weight_da / 1000.0,
        rep.isoelectric_point_pi,
        rep.net_charge_ph74
    );
    let _ = writeln!(
        md,
        "- **ε280 (reduced / oxidized):** `{:.0}` / `{:.0} M⁻¹cm⁻¹` (`A280 0.1% = {:.3}`)",
        rep.ext_coeff_reduced_m1cm1, rep.ext_coeff_oxidized_m1cm1, rep.abs_01pct_reduced
    );
    let _ = writeln!(
        md,
        "- **GRAVY:** `{:+.2}` | **Aliphatic Index:** `{:.1}` | **Cys:** `{}`",
        rep.gravy, rep.aliphatic_index, rep.cys_count
    );
    let _ = writeln!(
        md,
        "- **Predicted Solubility:** **`{:.0}%`** ({}) | **Recommended Host:** {}",
        rep.solubility_score_0_1 * 100.0,
        rep.solubility_verdict,
        rep.recommended_expression_host
    );
    if !rep.liabilities.is_empty() {
        md.push_str("\n## Sequence Liabilities & PTM Motifs\n\n| Pos | Kind | Motif | Severity | Mitigation |\n|---:|---|---|---|---|\n");
        for l in &rep.liabilities {
            let _ = writeln!(
                md,
                "| {} | {} | `{}` | {} | {} |",
                l.position_1based, l.kind, l.motif, l.severity, l.mitigation
            );
        }
    }
    md
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn analyzes_mis1_socs1_kir_biophysics_and_dna_translation() -> Result<(), SeqError> {
        let rep = analyze_protein_biophysics("MiS1_KIR", "DTHFRTFRSHSDYRRI")?;
        assert_eq!(rep.length, 16);
        assert!(rep.isoelectric_point_pi > 9.5);
        assert!(rep.molecular_weight_da > 2050.0 && rep.molecular_weight_da < 2150.0);
        assert_eq!(translate_dna("ATGGATACGCATTTCCGC"), "MDTHFR");
        assert_eq!(reverse_complement("ATGGCT"), "AGCCAT");
        Ok(())
    }
}
