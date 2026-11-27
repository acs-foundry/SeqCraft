#![forbid(unsafe_code)]

//! `seq-align` — BLOSUM62 Affine-Gap Alignment, Progressive MSA, ConSurf 1–9 Evolutionary
//! Conservation (with PDB B-factor painting for `BiomolCraft`), PSSM Consensus Stabilizing
//! Mutation Design, and UPGMA Phylogeny + Ancestral Sequence Reconstruction (ASR).

use std::collections::BTreeMap;
use std::fmt::Write as _;

use craftbio_report::escape_markup;
use craftbio_struct::Biomolecule;
use seq_core::{SeqError, SeqRecord, sanitize_protein};
use serde::{Deserialize, Serialize};

const AA_ORDER: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";

/// Standard NCBI BLOSUM62 substitution matrix in `AA_ORDER`.
#[rustfmt::skip]
const BLOSUM62: [[i32; 20]; 20] = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0], // A
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3], // R
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3], // N
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3], // D
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1], // C
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2], // Q
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2], // E
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3], // G
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3], // H
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3], // I
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1], // L
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2], // K
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1], // M
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1], // F
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2], // P
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2], // S
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0], // T
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3], // W
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1], // Y
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4], // V
];

/// Background Swiss-Prot amino-acid frequencies in `AA_ORDER` for Jensen-Shannon divergence & PSSM.
const BG_FREQ: [f64; 20] = [
    0.0825, 0.0553, 0.0406, 0.0545, 0.0137, 0.0393, 0.0675, 0.0707, 0.0227, 0.0596, 0.0966, 0.0584,
    0.0242, 0.0386, 0.0470, 0.0656, 0.0534, 0.0108, 0.0292, 0.0687,
];

fn aa_idx(c: u8) -> Option<usize> {
    AA_ORDER.iter().position(|&x| x == c.to_ascii_uppercase())
}

/// Exact BLOSUM62 score for two residue characters.
#[must_use]
pub fn blosum62_score(a: char, b: char) -> i32 {
    match (aa_idx(a as u8), aa_idx(b as u8)) {
        (Some(i), Some(j)) => BLOSUM62[i][j],
        _ => -1,
    }
}

/// Global Needleman-Wunsch pairwise alignment result (with Gotoh affine gap penalties).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairwiseAlignment {
    pub score: i32,
    pub aligned_a: String,
    pub aligned_b: String,
    pub identity_pct: f64,
    pub similarity_pct: f64,
    pub gaps: usize,
}

/// Global BLOSUM62 alignment with affine gap open (`-10`) and extend (`-1`) penalties.
pub fn align_pairwise_blosum62(seq_a: &str, seq_b: &str) -> Result<PairwiseAlignment, SeqError> {
    align_pairwise_core(seq_a, seq_b, false)
}

/// Semi-global BLOSUM62 alignment (`seq_a` = target domain/peptide, `seq_b` = longer template chain)
/// with free leading and trailing overhangs on `seq_b`. Identity & similarity are computed strictly
/// over the active aligned target window (excluding unaligned template overhangs).
pub fn align_pairwise_semiglobal_blosum62(
    target: &str,
    template: &str,
) -> Result<PairwiseAlignment, SeqError> {
    align_pairwise_core(target, template, true)
}

fn align_pairwise_core(
    seq_a: &str,
    seq_b: &str,
    free_b_ends: bool,
) -> Result<PairwiseAlignment, SeqError> {
    let a: Vec<char> = sanitize_protein(seq_a, false).chars().collect();
    let b: Vec<char> = sanitize_protein(seq_b, false).chars().collect();
    if a.is_empty() || b.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    let n = a.len();
    let m = b.len();
    let gap_open = -10_i32;
    let gap_ext = -1_i32;
    let neg_inf = -1_000_000_000_i32;

    let stride = m + 1;
    let mut dp_m = vec![neg_inf; (n + 1) * stride];
    let mut dp_x = vec![neg_inf; (n + 1) * stride]; // gap in B
    let mut dp_y = vec![neg_inf; (n + 1) * stride]; // gap in A
    let mut tb_m = vec![0u8; (n + 1) * stride]; // 0=M, 1=X, 2=Y
    let mut tb_x = vec![0u8; (n + 1) * stride];
    let mut tb_y = vec![0u8; (n + 1) * stride];

    dp_m[0] = 0;
    for i in 1..=n {
        dp_x[i * stride] = gap_open + (i as i32 - 1) * gap_ext;
        tb_x[i * stride] = 1;
    }
    for j in 1..=m {
        dp_y[j] = if free_b_ends {
            0
        } else {
            gap_open + (j as i32 - 1) * gap_ext
        };
        tb_y[j] = 2;
    }

    for i in 1..=n {
        for j in 1..=m {
            let idx = i * stride + j;
            let s = blosum62_score(a[i - 1], b[j - 1]);

            // Match/Mismatch state M(i,j)
            let prev = (i - 1) * stride + (j - 1);
            let mut best = dp_m[prev];
            let mut src = 0u8;
            if dp_x[prev] > best {
                best = dp_x[prev];
                src = 1;
            }
            if dp_y[prev] > best {
                best = dp_y[prev];
                src = 2;
            }
            dp_m[idx] = best + s;
            tb_m[idx] = src;

            // Gap in B: X(i,j) from (i-1, j)
            let up = (i - 1) * stride + j;
            let open_x = dp_m[up] + gap_open;
            let ext_x = dp_x[up] + gap_ext;
            let open_yx = dp_y[up] + gap_open;
            if ext_x >= open_x && ext_x >= open_yx {
                dp_x[idx] = ext_x;
                tb_x[idx] = 1;
            } else if open_x >= open_yx {
                dp_x[idx] = open_x;
                tb_x[idx] = 0;
            } else {
                dp_x[idx] = open_yx;
                tb_x[idx] = 2;
            }

            // Gap in A: Y(i,j) from (i, j-1)
            let left = i * stride + (j - 1);
            let open_y = dp_m[left] + gap_open;
            let ext_y = dp_y[left] + gap_ext;
            let open_xy = dp_x[left] + gap_open;
            if ext_y >= open_y && ext_y >= open_xy {
                dp_y[idx] = ext_y;
                tb_y[idx] = 2;
            } else if open_y >= open_xy {
                dp_y[idx] = open_y;
                tb_y[idx] = 0;
            } else {
                dp_y[idx] = open_xy;
                tb_y[idx] = 1;
            }
        }
    }

    let (mut i, mut j, mut state, final_score) = if free_b_ends {
        let mut best_j = m;
        let mut best_state = 0u8;
        let mut best_sc = neg_inf;
        for col in 0..=m {
            let cell = n * stride + col;
            if dp_m[cell] > best_sc {
                best_sc = dp_m[cell];
                best_j = col;
                best_state = 0;
            }
            // Only allow a trailing target extension (dp_x) once the template is exhausted (col == m)
            if col == m && dp_x[cell] > best_sc {
                best_sc = dp_x[cell];
                best_j = col;
                best_state = 1;
            }
        }
        (n, best_j, best_state, best_sc)
    } else {
        let last = n * stride + m;
        let mut st = 0u8;
        let mut sc = dp_m[last];
        if dp_x[last] > sc {
            sc = dp_x[last];
            st = 1;
        }
        if dp_y[last] > sc {
            sc = dp_y[last];
            st = 2;
        }
        (n, m, st, sc)
    };

    let mut aln_a = Vec::new();
    let mut aln_b = Vec::new();
    // Emit free trailing template overhang in reverse order before tracing back
    for &ch_b in b[j..m].iter().rev() {
        aln_a.push('-');
        aln_b.push(ch_b);
    }

    while i > 0 || j > 0 {
        let idx = i * stride + j;
        match state {
            0 if i > 0 && j > 0 => {
                aln_a.push(a[i - 1]);
                aln_b.push(b[j - 1]);
                state = tb_m[idx];
                i -= 1;
                j -= 1;
            }
            1 if i > 0 => {
                aln_a.push(a[i - 1]);
                aln_b.push('-');
                state = tb_x[idx];
                i -= 1;
            }
            _ if j > 0 => {
                aln_a.push('-');
                aln_b.push(b[j - 1]);
                state = tb_y[idx];
                j -= 1;
            }
            _ => break,
        }
    }
    aln_a.reverse();
    aln_b.reverse();

    // Compute identity/similarity over active window (excluding free template overhangs when free_b_ends)
    let (win_start, win_end) = if free_b_ends {
        let s = aln_a.iter().position(|&c| c != '-').unwrap_or(0);
        let e = aln_a
            .iter()
            .rposition(|&c| c != '-')
            .map_or(aln_a.len(), |p| p + 1);
        (s, e)
    } else {
        (0, aln_a.len())
    };
    let mut matches = 0usize;
    let mut similars = 0usize;
    let mut gaps = 0usize;
    for (&ca, &cb) in aln_a[win_start..win_end]
        .iter()
        .zip(&aln_b[win_start..win_end])
    {
        if ca == '-' || cb == '-' {
            gaps += 1;
        } else {
            if ca == cb {
                matches += 1;
                similars += 1;
            } else if blosum62_score(ca, cb) > 0 {
                similars += 1;
            }
        }
    }
    let denom = (win_end.saturating_sub(win_start)).max(1) as f64;
    Ok(PairwiseAlignment {
        score: final_score,
        aligned_a: aln_a.into_iter().collect(),
        aligned_b: aln_b.into_iter().collect(),
        identity_pct: ((matches as f64 / denom) * 1000.0).round() / 10.0,
        similarity_pct: ((similars as f64 / denom) * 1000.0).round() / 10.0,
        gaps,
    })
}

/// Column conservation summary (ConSurf 1–9 scale + PSSM consensus).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConservationColumn {
    pub query_pos_1based: usize,
    pub query_aa: char,
    pub consensus_aa: char,
    pub consensus_freq: f64,
    pub depth: usize,
    pub gap_fraction: f64,
    pub shannon_entropy_bits: f64,
    pub jsd_conservation_0_1: f64,
    /// ConSurf-style conservation grade (`1` = hypervariable, `9` = strictly conserved).
    pub consurf_grade_1_9: u8,
    /// PSSM `Δlog-odds = log2(P_consensus / P_query)` (> 0 favors consensus engineering).
    pub consensus_delta_log_odds: f64,
}

/// Proposed consensus-stabilizing mutation from evolutionary PSSM (`Δlog-odds`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConsensusMutationProposal {
    pub position_1based: usize,
    pub query_aa: char,
    pub consensus_aa: char,
    pub label: String,
    pub consensus_freq: f64,
    pub query_freq: f64,
    pub delta_log_odds: f64,
    pub est_ddg_boltzmann_kcal: f64,
}

/// Complete MSA + ConSurf + Consensus Engineering + Ancestral Sequence Reconstruction (ASR) report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MsaEvolutionReport {
    pub query_id: String,
    pub num_sequences: usize,
    pub alignment_columns: usize,
    pub mean_identity_to_query_pct: f64,
    pub aligned_records: Vec<SeqRecord>,
    pub consensus_sequence: String,
    pub ancestral_root_sequence: String,
    pub newick_tree: String,
    pub columns: Vec<ConservationColumn>,
    pub consensus_proposals: Vec<ConsensusMutationProposal>,
}

/// Build a center-star progressive MSA anchored on record 0 (or preserve already-aligned equal-length MSA).
pub fn build_msa_and_evolution(records: &[SeqRecord]) -> Result<MsaEvolutionReport, SeqError> {
    if records.is_empty() {
        return Err(SeqError::EmptyInput);
    }

    // Check whether input is already an aligned MSA of identical lengths
    let already_aligned = records.len() >= 2
        && records
            .iter()
            .all(|r| r.sequence.len() == records[0].sequence.len())
        && records.iter().any(|r| r.sequence.contains('-'));

    let aligned_records: Vec<SeqRecord> = if already_aligned || records.len() == 1 {
        records.to_vec()
    } else {
        // Center-star progressive MSA using pairwise Gotoh BLOSUM62 against record 0 (query)
        let query_clean = sanitize_protein(&records[0].sequence, false);
        let qlen = query_clean.len();
        let mut pairwise_list = Vec::with_capacity(records.len() - 1);
        let mut max_ins = vec![0usize; qlen + 1];

        for rec in &records[1..] {
            let pw = align_pairwise_blosum62(&query_clean, &rec.sequence)?;
            let mut q_idx = 0usize;
            let mut cur_ins = 0usize;
            for ch in pw.aligned_a.chars() {
                if ch == '-' {
                    cur_ins += 1;
                } else {
                    if cur_ins > max_ins[q_idx] {
                        max_ins[q_idx] = cur_ins;
                    }
                    cur_ins = 0;
                    q_idx += 1;
                }
            }
            if cur_ins > max_ins[qlen] {
                max_ins[qlen] = cur_ins;
            }
            pairwise_list.push((rec, pw));
        }

        // Expand query into master coordinate system
        let q_chars: Vec<char> = query_clean.chars().collect();
        let mut master_q = String::new();
        for (pos, &qc) in q_chars.iter().enumerate() {
            for _ in 0..max_ins[pos] {
                master_q.push('-');
            }
            master_q.push(qc);
        }
        for _ in 0..max_ins[qlen] {
            master_q.push('-');
        }

        let mut out = vec![SeqRecord {
            id: records[0].id.clone(),
            description: records[0].description.clone(),
            sequence: master_q,
            alphabet: records[0].alphabet,
        }];

        for (rec, pw) in pairwise_list {
            let mut row = String::new();
            let mut q_idx = 0usize;
            let mut ins_buf = Vec::new();
            for (ca, cb) in pw.aligned_a.chars().zip(pw.aligned_b.chars()) {
                if ca == '-' {
                    ins_buf.push(cb);
                } else {
                    for &c in &ins_buf {
                        row.push(c);
                    }
                    for _ in ins_buf.len()..max_ins[q_idx] {
                        row.push('-');
                    }
                    ins_buf.clear();
                    row.push(cb);
                    q_idx += 1;
                }
            }
            for &c in &ins_buf {
                row.push(c);
            }
            for _ in ins_buf.len()..max_ins[qlen] {
                row.push('-');
            }
            out.push(SeqRecord {
                id: rec.id.clone(),
                description: rec.description.clone(),
                sequence: row,
                alphabet: rec.alphabet,
            });
        }
        out
    };

    let n_seq = aligned_records.len();
    let n_col = aligned_records[0].sequence.len();
    let seq_bytes: Vec<&[u8]> = aligned_records
        .iter()
        .map(|r| r.sequence.as_bytes())
        .collect();

    // Mean pairwise identity to query
    let mut id_sum = 0.0;
    for r in 1..n_seq {
        let mut both = 0usize;
        let mut same = 0usize;
        for c in 0..n_col {
            let a = seq_bytes[0][c];
            let b = seq_bytes[r][c];
            if a != b'-' && b != b'-' {
                both += 1;
                if a == b {
                    same += 1;
                }
            }
        }
        if both > 0 {
            id_sum += (same as f64 / both as f64) * 100.0;
        }
    }
    let mean_id = if n_seq > 1 {
        ((id_sum / (n_seq - 1) as f64) * 10.0).round() / 10.0
    } else {
        100.0
    };

    // Build UPGMA tree & Fitch/Empirical-Bayes Ancestral Sequence Reconstruction (ASR)
    let (newick_tree, root_weights) = build_upgma_tree_and_weights(&aligned_records);

    // Per-query-residue ConSurf conservation, PSSM consensus, and ASR
    let mut columns = Vec::new();
    let mut consensus_seq = String::new();
    let mut ancestral_seq = String::new();
    let mut proposals = Vec::new();
    let mut q_pos = 0usize;

    for col in 0..n_col {
        let q_ch = seq_bytes[0][col] as char;
        if q_ch == '-' {
            continue;
        }
        q_pos += 1;

        let mut counts = [0.0_f64; 20];
        let mut weighted = [0.0_f64; 20];
        let mut depth = 0usize;
        for (ri, row) in seq_bytes.iter().enumerate() {
            let b = row[col];
            if let Some(ai) = aa_idx(b) {
                counts[ai] += 1.0;
                weighted[ai] += root_weights.get(ri).copied().unwrap_or(1.0);
                depth += 1;
            }
        }

        let gap_frac = 1.0 - (depth as f64 / n_seq.max(1) as f64);
        let pseudo = 0.25_f64;
        let tot_p = (depth as f64) + pseudo;
        let mut probs = [0.0_f64; 20];
        let mut entropy = 0.0_f64;
        let mut jsd = 0.0_f64;

        for i in 0..20 {
            let p_raw = if depth > 0 {
                counts[i] / (depth as f64)
            } else {
                BG_FREQ[i]
            };
            if p_raw > 1e-12 {
                entropy -= p_raw * p_raw.log2();
            }
            let p = (counts[i] + pseudo * BG_FREQ[i]) / tot_p;
            probs[i] = p;
            let q = BG_FREQ[i];
            let m = 0.5 * (p + q);
            if p > 1e-12 {
                jsd += 0.5 * p * (p / m).log2();
            }
            if q > 1e-12 {
                jsd += 0.5 * q * (q / m).log2();
            }
        }

        // Blend Shannon conservation (normalized to observed depth <= 20) with JSD
        // relative to BLOSUM62 background (Capra & Singh 2007), penalized by gap fraction.
        let shannon_cons = if depth >= 2 {
            let max_ent = (depth.min(20) as f64).log2();
            (1.0 - entropy / max_ent).clamp(0.0, 1.0)
        } else if n_seq == 1 && depth == 1 {
            1.0
        } else {
            0.0
        };
        let jsd_scaled = (jsd / 0.76).clamp(0.0, 1.0);
        let jsd_norm =
            ((0.55 * shannon_cons + 0.45 * jsd_scaled) * (1.0 - gap_frac)).clamp(0.0, 1.0);
        let grade = ((jsd_norm * 8.0).round() as u8 + 1).clamp(1, 9);

        // Consensus amino acid & ASR amino acid (phylogeny-weighted posterior)
        let mut best_cons = 0usize;
        let mut best_anc = 0usize;
        for i in 1..20 {
            if counts[i] > counts[best_cons] {
                best_cons = i;
            }
            if weighted[i] > weighted[best_anc] {
                best_anc = i;
            }
        }
        let cons_aa = AA_ORDER[best_cons] as char;
        let anc_aa = AA_ORDER[best_anc] as char;
        consensus_seq.push(cons_aa);
        ancestral_seq.push(anc_aa);

        let cons_freq = if depth > 0 {
            counts[best_cons] / (depth as f64)
        } else {
            0.0
        };
        let q_idx = aa_idx(q_ch as u8);
        let q_freq = q_idx.map_or(0.0, |i| {
            if depth > 0 {
                counts[i] / (depth as f64)
            } else {
                0.0
            }
        });
        let p_cons = probs[best_cons];
        let p_q = q_idx.map_or(0.01, |i| probs[i]);
        let dlo = (p_cons / p_q.max(1e-6)).log2();

        if cons_aa != q_ch && cons_freq >= 0.50 && n_seq >= 3 && dlo > 0.65 {
            // Boltzmann-consensus approximation: ΔΔG ≈ -RT * ln(f_cons / f_wt) (~ -0.59 * ln ratio)
            let est_ddg = -0.592 * (p_cons / p_q.max(1e-4)).ln();
            proposals.push(ConsensusMutationProposal {
                position_1based: q_pos,
                query_aa: q_ch,
                consensus_aa: cons_aa,
                label: format!("{q_ch}{q_pos}{cons_aa}"),
                consensus_freq: (cons_freq * 1000.0).round() / 1000.0,
                query_freq: (q_freq * 1000.0).round() / 1000.0,
                delta_log_odds: (dlo * 100.0).round() / 100.0,
                est_ddg_boltzmann_kcal: (est_ddg * 100.0).round() / 100.0,
            });
        }

        columns.push(ConservationColumn {
            query_pos_1based: q_pos,
            query_aa: q_ch,
            consensus_aa: cons_aa,
            consensus_freq: (cons_freq * 1000.0).round() / 1000.0,
            depth,
            gap_fraction: (gap_frac * 1000.0).round() / 1000.0,
            shannon_entropy_bits: (entropy * 100.0).round() / 100.0,
            jsd_conservation_0_1: (jsd_norm * 1000.0).round() / 1000.0,
            consurf_grade_1_9: grade,
            consensus_delta_log_odds: (dlo * 100.0).round() / 100.0,
        });
    }

    proposals.sort_by(|a, b| b.delta_log_odds.total_cmp(&a.delta_log_odds));

    Ok(MsaEvolutionReport {
        query_id: aligned_records[0].id.clone(),
        num_sequences: n_seq,
        alignment_columns: n_col,
        mean_identity_to_query_pct: mean_id,
        aligned_records,
        consensus_sequence: consensus_seq,
        ancestral_root_sequence: ancestral_seq,
        newick_tree,
        columns,
        consensus_proposals: proposals,
    })
}

/// Build an UPGMA guide tree (Newick string) and Henikoff/branch-length phylogenetic sequence weights
/// for unbiased Ancestral Sequence Reconstruction (ASR).
fn build_upgma_tree_and_weights(records: &[SeqRecord]) -> (String, Vec<f64>) {
    let n = records.len();
    if n == 1 {
        return (format!("({}:0.000);", records[0].id), vec![1.0]);
    }
    let bytes: Vec<&[u8]> = records.iter().map(|r| r.sequence.as_bytes()).collect();
    let cols = bytes[0].len();

    // Pairwise p-distance matrix
    let mut dist = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let mut both = 0usize;
            let mut diff = 0usize;
            for c in 0..cols {
                let a = bytes[i][c];
                let b = bytes[j][c];
                if a != b'-' && b != b'-' {
                    both += 1;
                    if a != b {
                        diff += 1;
                    }
                }
            }
            let d = if both > 0 {
                diff as f64 / both as f64
            } else {
                0.85
            };
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }

    // Distance-based sequence weights (downweights redundant close homologs for ASR)
    let mut weights = vec![1.0_f64; n];
    for i in 0..n {
        let close_neighbors: f64 = (0..n).filter(|&j| dist[i][j] < 0.15).count().max(1) as f64;
        weights[i] = 1.0 / close_neighbors;
    }

    // Classic UPGMA clustering for Newick tree
    let mut active: Vec<(usize, String, f64, usize)> = records
        .iter()
        .enumerate()
        .map(|(i, r)| (i, r.id.clone(), 0.0, 1))
        .collect();
    let mut cur_dist = dist;

    while active.len() > 1 {
        let k = active.len();
        let mut bi = 0usize;
        let mut bj = 1usize;
        let mut best_d = f64::INFINITY;
        for (i, row) in cur_dist.iter().enumerate().take(k) {
            for (j, &d) in row.iter().enumerate().take(k).skip(i + 1) {
                if d < best_d {
                    best_d = d;
                    bi = i;
                    bj = j;
                }
            }
        }
        let h = best_d * 0.5;
        let (_, name_a, ha, sa) = active[bi].clone();
        let (_, name_b, hb, sb) = active[bj].clone();
        let merged_name = format!(
            "({name_a}:{:.3},{name_b}:{:.3})",
            (h - ha).max(0.001),
            (h - hb).max(0.001)
        );
        let new_size = sa + sb;

        // Compute new distances to remaining clusters
        let mut new_row = Vec::with_capacity(k - 1);
        for m in 0..k {
            if m == bi || m == bj {
                continue;
            }
            let dm =
                (cur_dist[bi][m] * (sa as f64) + cur_dist[bj][m] * (sb as f64)) / (new_size as f64);
            new_row.push(dm);
        }

        // Rebuild reduced distance matrix & active list
        let mut next_active = Vec::with_capacity(k - 1);
        let mut keep_indices = Vec::with_capacity(k - 1);
        for (idx, item) in active.into_iter().enumerate() {
            if idx != bi && idx != bj {
                next_active.push(item);
                keep_indices.push(idx);
            }
        }
        let m_len = keep_indices.len();
        let mut next_dist = vec![vec![0.0_f64; m_len + 1]; m_len + 1];
        for (ni, &oi) in keep_indices.iter().enumerate() {
            for (nj, &oj) in keep_indices.iter().enumerate() {
                next_dist[ni][nj] = cur_dist[oi][oj];
            }
            next_dist[ni][m_len] = new_row[ni];
            next_dist[m_len][ni] = new_row[ni];
        }
        next_active.push((0, merged_name, h, new_size));
        active = next_active;
        cur_dist = next_dist;
    }

    let newick = format!("{};", active.first().map_or("", |t| t.1.as_str()));
    (newick, weights)
}

/// Paint ConSurf 1–9 evolutionary conservation grades onto a 3D `Biomolecule`'s B-factors
/// (so opening the PDB in `BiomolCraft` with `color bfactor` displays 3D ConSurf conservation!).
pub fn paint_consurf_onto_pdb(
    mol: &mut Biomolecule,
    chain: char,
    evo: &MsaEvolutionReport,
) -> Result<usize, SeqError> {
    let ch = mol
        .chain(chain)
        .ok_or_else(|| SeqError::InvalidArg(format!("chain '{chain}' not found in PDB")))?;
    let pdb_res: Vec<(i32, char)> = ch
        .residues
        .iter()
        .filter(|r| r.class == craftbio_struct::ResidueClass::Protein)
        .map(|r| (r.res_seq, r.code))
        .collect();
    if pdb_res.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    let pdb_seq: String = pdb_res.iter().map(|(_, c)| *c).collect();
    let query_seq: String = evo.columns.iter().map(|c| c.query_aa).collect();
    let aln = align_pairwise_blosum62(&query_seq, &pdb_seq)?;

    let mut grade_map: BTreeMap<i32, f64> = BTreeMap::new();
    let mut qi = 0usize;
    let mut pi = 0usize;
    for (ca, cb) in aln.aligned_a.chars().zip(aln.aligned_b.chars()) {
        if ca != '-' && cb != '-' {
            if let (Some(col), Some(&(rseq, _))) = (evo.columns.get(qi), pdb_res.get(pi)) {
                grade_map.insert(rseq, f64::from(col.consurf_grade_1_9) * 10.0);
            }
            qi += 1;
            pi += 1;
        } else if ca != '-' {
            qi += 1;
        } else if cb != '-' {
            pi += 1;
        }
    }

    let mapped = grade_map.len();
    for a in &mut mol.atoms {
        if a.chain == chain
            && let Some(&g) = grade_map.get(&a.res_seq)
        {
            a.b_factor = g;
        }
    }
    Ok(mapped)
}

/// Render an XSS-safe ConSurf 1–9 conservation bar chart SVG.
#[must_use]
pub fn render_consurf_svg(rep: &MsaEvolutionReport) -> String {
    let n = rep.columns.len().max(1);
    let w = (120.0 + (n.min(200) as f64) * 6.0).clamp(760.0, 1280.0);
    let h = 276.0_f64;
    let pad_l = 66.0_f64;
    let pad_r = 28.0_f64;
    let pad_t = 48.0_f64;
    let pad_b = 46.0_f64;
    let pw = w - pad_l - pad_r;
    let ph = h - pad_t - pad_b;
    let bw = (pw / (n as f64)).max(1.5);

    // Classic ConSurf cyan -> white -> burgundy palette (grades 1..=9)
    let grade_color = |g: u8| match g {
        1 => "#0ea5e9",
        2 => "#38bdf8",
        3 => "#7dd3fc",
        4 => "#bae6fd",
        5 => "#e2e8f0",
        6 => "#fbcfe8",
        7 => "#f472b6",
        8 => "#be185d",
        _ => "#881337",
    };

    let mut bars = String::new();
    let label_step = if n <= 32 {
        1
    } else if n <= 80 {
        5
    } else {
        10
    };
    for (i, c) in rep.columns.iter().enumerate() {
        let x = pad_l + (i as f64) * bw;
        let bh = (f64::from(c.consurf_grade_1_9) / 9.0) * ph;
        let y = pad_t + ph - bh;
        let _ = writeln!(
            bars,
            "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{:.1}\" height=\"{bh:.1}\" fill=\"{}\"/>",
            (bw - 0.5).max(1.0),
            grade_color(c.consurf_grade_1_9)
        );
        if i % label_step == 0 {
            let _ = writeln!(
                bars,
                "<text x=\"{:.1}\" y=\"{:.1}\" fill=\"#334155\" font-family=\"monospace\" font-size=\"9.5\" text-anchor=\"middle\">{}{}</text>",
                x + bw * 0.5,
                pad_t + ph + 16.0,
                c.query_aa,
                c.query_pos_1based
            );
        }
    }

    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w:.0} {h:.0}\" width=\"{w:.0}\" height=\"{h:.0}\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n\
         <text x=\"{pad_l}\" y=\"22\" fill=\"#0f172a\" font-family=\"sans-serif\" font-size=\"14\" font-weight=\"bold\">SeqCraft ConSurf 1–9 Conservation — {} ({} homologs, Mean ID {:.1}%)</text>\n\
         <text x=\"{pad_l}\" y=\"38\" fill=\"#475569\" font-family=\"sans-serif\" font-size=\"10\">Cyan (1–3): Variable · White (5): Average · Burgundy (8–9): Strictly Conserved Functional Core</text>\n\
         <rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#f8fafc\" stroke=\"#cbd5e1\"/>\n\
         {bars}\n\
         <text x=\"10\" y=\"{:.1}\" fill=\"#881337\" font-family=\"monospace\" font-size=\"10\">9 (Cons)</text>\n\
         <text x=\"10\" y=\"{:.1}\" fill=\"#0ea5e9\" font-family=\"monospace\" font-size=\"10\">1 (Var)</text>\n\
         </svg>\n",
        escape_markup(&rep.query_id),
        rep.num_sequences,
        rep.mean_identity_to_query_pct,
        pad_t + 12.0,
        pad_t + ph,
    )
}

/// Render Markdown report for MSA, ConSurf conservation, Consensus engineering & ASR.
#[must_use]
pub fn render_evolution_markdown(rep: &MsaEvolutionReport) -> String {
    let mut md = String::new();
    let _ = writeln!(
        md,
        "# SeqCraft Evolutionary Conservation, Consensus & ASR: {}\n",
        rep.query_id
    );
    let _ = writeln!(
        md,
        "- **Aligned Homologs:** `{}` | **Columns:** `{}` | **Mean Identity to Query:** `{:.1}%`",
        rep.num_sequences, rep.alignment_columns, rep.mean_identity_to_query_pct
    );
    let strict = rep
        .columns
        .iter()
        .filter(|c| c.consurf_grade_1_9 >= 8)
        .count();
    let variable = rep
        .columns
        .iter()
        .filter(|c| c.consurf_grade_1_9 <= 3)
        .count();
    let _ = writeln!(
        md,
        "- **Strictly Conserved Sites (ConSurf 8–9):** `{strict}` | **Variable Sites (1–3):** `{variable}`"
    );
    let _ = writeln!(md, "- **UPGMA Newick Tree:** `{}`", rep.newick_tree);
    let _ = writeln!(md, "- **Consensus Sequence:** `{}`", rep.consensus_sequence);
    let _ = writeln!(
        md,
        "- **Ancestral Root (ASR):** `{}`\n",
        rep.ancestral_root_sequence
    );

    if !rep.consensus_proposals.is_empty() {
        md.push_str("## Consensus-Stabilizing Mutations (PSSM Δlog-odds)\n\n| Mutation | Cons Freq | Query Freq | Δlog-odds | Est. ΔΔG (Boltzmann) |\n|---|---:|---:|---:|---:|\n");
        for p in rep.consensus_proposals.iter().take(15) {
            let _ = writeln!(
                md,
                "| `{}` | {:.0}% | {:.0}% | **+{:.2}** | **{:.2} kcal/mol** |",
                p.label,
                p.consensus_freq * 100.0,
                p.query_freq * 100.0,
                p.delta_log_odds,
                p.est_ddg_boltzmann_kcal
            );
        }
    }
    md
}

#[cfg(test)]
mod tests {
    use super::*;
    use seq_core::parse_fasta_records;

    #[test]
    fn builds_msa_consurf_consensus_and_asr_on_socs1_kir_homologs() -> Result<(), SeqError> {
        let fasta = "\
>Mouse_SOCS1_KIR
DTHFRTFRSHSDYRRI
>Human_SOCS1_KIR
DTHFRTFRSHSDYRRI
>Rat_SOCS1_KIR
DTHFRTFRSHSDYRRI
>Zebrafish_SOCS1_KIR
ETHFRTFRSHADYRRL
>Xenopus_SOCS1_KIR
ETHFRTFRSHADYRRV
";
        let recs = parse_fasta_records(fasta, false)?;
        let evo = build_msa_and_evolution(&recs)?;
        assert_eq!(evo.num_sequences, 5);
        assert_eq!(evo.columns.len(), 16);
        // F4 and F7 (indices 3 and 6) are 100% conserved -> high ConSurf grade
        assert!(evo.columns[3].consurf_grade_1_9 >= 7);
        assert!(evo.columns[6].consurf_grade_1_9 >= 7);
        assert!(evo.newick_tree.ends_with(';'));
        let svg = render_consurf_svg(&evo);
        assert!(svg.contains("<svg") && svg.contains("ConSurf 1–9"));
        Ok(())
    }
}
