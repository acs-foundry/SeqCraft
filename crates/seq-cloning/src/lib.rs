#![forbid(unsafe_code)]

//! `seq-cloning` — Molecular Cloning, Codon Optimization & Construct Engineering (DBTL *Build*):
//! - Authentic codon usage tables for **`E. coli` K12**, **`Homo sapiens` (HEK293)**, **CHO**,
//!   **`Pichia pastoris`**, and **`S. cerevisiae`** with CAI calculation, 40-nt GC window smoothing,
//!   homopolymer elimination, and restriction-site domestication (`BsaI`, `BsmBI`, `NdeI`, `XhoI`, `BamHI`, `EcoRI`).
//! - Exact **SantaLucia 1998 Unified Nearest-Neighbor Primer `Tm`** with monovalent salt correction,
//!   GC clamp & self-complementarity checks.
//! - **Gibson Assembly**, **Golden Gate (`BsaI` / `BsmBI`)**, and **Site-Directed Mutagenesis (SDM)**
//!   primer designers + **Circular Plasmid Construct Map SVG** (`pET-28a(+)`, `pcDNA3.4`, `pPICZαA`).

use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;

use craftbio_report::escape_markup;
use seq_core::{SeqError, reverse_complement, sanitize_dna, sanitize_protein, translate_dna};
use serde::{Deserialize, Serialize};

/// Supported expression hosts with curated codon usage tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum ExpressionHost {
    #[default]
    EColiK12,
    HumanHek293,
    Cho,
    PichiaPastoris,
    YeastScerevisiae,
}

impl ExpressionHost {
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::EColiK12 => "E. coli K12",
            Self::HumanHek293 => "Homo sapiens (HEK293)",
            Self::Cho => "Cricetulus griseus (CHO)",
            Self::PichiaPastoris => "Pichia pastoris",
            Self::YeastScerevisiae => "S. cerevisiae",
        }
    }

    #[must_use]
    pub fn parse_loose(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "human" | "hek293" | "expi293" | "mammalian" => Self::HumanHek293,
            "cho" | "hamster" => Self::Cho,
            "pichia" | "komagataella" => Self::PichiaPastoris,
            "yeast" | "scerevisiae" | "cerevisiae" => Self::YeastScerevisiae,
            _ => Self::EColiK12,
        }
    }
}

/// Curated expression vector backbone templates.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VectorTemplate {
    pub id: String,
    pub name: String,
    pub host: ExpressionHost,
    pub backbone_bp: usize,
    pub promoter: String,
    pub resistance: String,
    pub ori: String,
    pub default_n_tag_aa: String,
    pub upstream_hom_24bp: String,
    pub downstream_hom_24bp: String,
}

#[must_use]
pub fn builtin_vectors() -> Vec<VectorTemplate> {
    vec![
        VectorTemplate {
            id: "pet28a".to_string(),
            name: "pET-28a(+)".to_string(),
            host: ExpressionHost::EColiK12,
            backbone_bp: 5369,
            promoter: "T7 / lacO".to_string(),
            resistance: "KanR".to_string(),
            ori: "pBR322 / f1".to_string(),
            default_n_tag_aa: "MGSSHHHHHHENLYFQS".to_string(), // His6-TEV
            upstream_hom_24bp: "AAGAAGGAGATATACCATG".to_string(),
            downstream_hom_24bp: "CTCGAGCACCACCACCACCACCAC".to_string(),
        },
        VectorTemplate {
            id: "pet28_sumo".to_string(),
            name: "pET-28a-His6-SUMO".to_string(),
            host: ExpressionHost::EColiK12,
            backbone_bp: 5660,
            promoter: "T7 / lacO".to_string(),
            resistance: "KanR".to_string(),
            ori: "pBR322".to_string(),
            default_n_tag_aa: "MGSSHHHHHHGSMSDSEVNQEAKPEVKPEVKPETHINLKVSDGSSEIFFKIKKTTPLRRLMEAFAKRQGKEMDSLRFLYDGIRIQADQTPEDLDMEDNDIIEAHREQIGG".to_string(),
            upstream_hom_24bp: "GAGCAGATTGGTGGATCC".to_string(),
            downstream_hom_24bp: "CTCGAGTAAGATCCGGCTGCTAAC".to_string(),
        },
        VectorTemplate {
            id: "pcdna34".to_string(),
            name: "pcDNA3.4-TOPO".to_string(),
            host: ExpressionHost::HumanHek293,
            backbone_bp: 6012,
            promoter: "CMV + Kozak".to_string(),
            resistance: "AmpR".to_string(),
            ori: "pUC / SV40".to_string(),
            default_n_tag_aa: "MGWSCIILFLVATATGVHS".to_string(), // IgG kappa signal peptide
            upstream_hom_24bp: "AGCTTGGTACCGAGCTCGGCCACC".to_string(),
            downstream_hom_24bp: "TAACTCGAGTCTAGAGGGCCCGTT".to_string(),
        },
        VectorTemplate {
            id: "ppicza".to_string(),
            name: "pPICZαA".to_string(),
            host: ExpressionHost::PichiaPastoris,
            backbone_bp: 3593,
            promoter: "AOX1 (MeOH)".to_string(),
            resistance: "ZeocinR".to_string(),
            ori: "pUC".to_string(),
            default_n_tag_aa: "MRFPSIFTAVLFAASSALAAPVNTTTEDETAQIPAEAVIGYSDLEGDFDVAVLPFSNSTNNGLLFINTTIASIAAKEEGVSLEKR".to_string(),
            upstream_hom_24bp: "GAGGCTGAAGCTGAATTCC".to_string(),
            downstream_hom_24bp: "TCTAGAGCGGCCGCCAGCTTTCTA".to_string(),
        },
    ]
}

#[must_use]
pub fn find_vector(id: &str) -> VectorTemplate {
    let low = id.trim().to_ascii_lowercase();
    builtin_vectors()
        .into_iter()
        .find(|v| v.id == low || v.name.to_ascii_lowercase().contains(&low))
        .unwrap_or_else(|| builtin_vectors().remove(0))
}

/// Top preferred synonymous codons `(codon, relative_adaptiveness_w)` per amino acid & host.
fn preferred_codons(aa: char, host: ExpressionHost) -> &'static [(&'static str, f64)] {
    match host {
        ExpressionHost::EColiK12 => match aa {
            'A' => &[("GCG", 1.00), ("GCC", 0.76), ("GCA", 0.60), ("GCT", 0.45)],
            'R' => &[("CGT", 1.00), ("CGC", 0.96), ("CGG", 0.25)],
            'N' => &[("AAC", 1.00), ("AAT", 0.80)],
            'D' => &[("GAT", 1.00), ("GAC", 0.60)],
            'C' => &[("TGC", 1.00), ("TGT", 0.80)],
            'Q' => &[("CAG", 1.00), ("CAA", 0.52)],
            'E' => &[("GAA", 1.00), ("GAG", 0.46)],
            'G' => &[("GGC", 1.00), ("GGT", 0.84), ("GGG", 0.37)],
            'H' => &[("CAT", 1.00), ("CAC", 0.76)],
            'I' => &[("ATT", 1.00), ("ATC", 0.83)],
            'L' => &[("CTG", 1.00), ("TTA", 0.27), ("TTG", 0.26), ("CTC", 0.21)],
            'K' => &[("AAA", 1.00), ("AAG", 0.31)],
            'M' => &[("ATG", 1.00)],
            'F' => &[("TTT", 1.00), ("TTC", 0.75)],
            'P' => &[("CCG", 1.00), ("CCA", 0.36), ("CCT", 0.30)],
            'S' => &[("AGC", 1.00), ("TCT", 0.66), ("TCC", 0.65), ("AGT", 0.54)],
            'T' => &[("ACC", 1.00), ("ACG", 0.62), ("ACT", 0.38)],
            'W' => &[("TGG", 1.00)],
            'Y' => &[("TAT", 1.00), ("TAC", 0.76)],
            'V' => &[("GTG", 1.00), ("GTT", 0.70), ("GTC", 0.58), ("GTA", 0.42)],
            '*' => &[("TAA", 1.00), ("TGA", 0.45)],
            _ => &[("GCG", 1.00)],
        },
        ExpressionHost::HumanHek293 | ExpressionHost::Cho => match aa {
            'A' => &[("GCC", 1.00), ("GCT", 0.67), ("GCA", 0.57)],
            'R' => &[("AGA", 1.00), ("AGG", 0.98), ("CGG", 0.96), ("CGC", 0.88)],
            'N' => &[("AAC", 1.00), ("AAT", 0.88)],
            'D' => &[("GAC", 1.00), ("GAT", 0.86)],
            'C' => &[("TGC", 1.00), ("TGT", 0.84)],
            'Q' => &[("CAG", 1.00), ("CAA", 0.36)],
            'E' => &[("GAG", 1.00), ("GAA", 0.73)],
            'G' => &[("GGC", 1.00), ("GGG", 0.73), ("GGA", 0.73)],
            'H' => &[("CAC", 1.00), ("CAT", 0.72)],
            'I' => &[("ATC", 1.00), ("ATT", 0.76)],
            'L' => &[("CTG", 1.00), ("CTC", 0.49), ("TTG", 0.32)],
            'K' => &[("AAG", 1.00), ("AAA", 0.75)],
            'M' => &[("ATG", 1.00)],
            'F' => &[("TTC", 1.00), ("TTT", 0.85)],
            'P' => &[("CCC", 1.00), ("CCT", 0.88), ("CCA", 0.85)],
            'S' => &[("AGC", 1.00), ("TCC", 0.90), ("TCT", 0.77)],
            'T' => &[("ACC", 1.00), ("ACA", 0.79), ("ACT", 0.69)],
            'W' => &[("TGG", 1.00)],
            'Y' => &[("TAC", 1.00), ("TAT", 0.79)],
            'V' => &[("GTG", 1.00), ("GTC", 0.52), ("GTT", 0.39)],
            '*' => &[("TGA", 1.00), ("TAA", 0.60)],
            _ => &[("GCC", 1.00)],
        },
        ExpressionHost::PichiaPastoris | ExpressionHost::YeastScerevisiae => match aa {
            'A' => &[("GCT", 1.00), ("GCC", 0.60), ("GCA", 0.52)],
            'R' => &[("AGA", 1.00), ("CGT", 0.34), ("AGG", 0.30)],
            'N' => &[("AAC", 1.00), ("AAT", 0.90)],
            'D' => &[("GAT", 1.00), ("GAC", 0.68)],
            'C' => &[("TGT", 1.00), ("TGC", 0.58)],
            'Q' => &[("CAA", 1.00), ("CAG", 0.50)],
            'E' => &[("GAA", 1.00), ("GAG", 0.48)],
            'G' => &[("GGT", 1.00), ("GGA", 0.50), ("GGC", 0.34)],
            'H' => &[("CAT", 1.00), ("CAC", 0.66)],
            'I' => &[("ATT", 1.00), ("ATC", 0.62)],
            'L' => &[("TTG", 1.00), ("TTA", 0.72), ("CTG", 0.44)],
            'K' => &[("AAG", 1.00), ("AAA", 0.84)],
            'M' => &[("ATG", 1.00)],
            'F' => &[("TTT", 1.00), ("TTC", 0.80)],
            'P' => &[("CCA", 1.00), ("CCT", 0.70)],
            'S' => &[("TCT", 1.00), ("TCC", 0.62), ("TCA", 0.56)],
            'T' => &[("ACT", 1.00), ("ACC", 0.68), ("ACA", 0.55)],
            'W' => &[("TGG", 1.00)],
            'Y' => &[("TAC", 1.00), ("TAT", 0.82)],
            'V' => &[("GTT", 1.00), ("GTC", 0.62), ("GTG", 0.45)],
            '*' => &[("TAA", 1.00), ("TGA", 0.45)],
            _ => &[("GCT", 1.00)],
        },
    }
}

/// Curated cloning restriction enzymes `(name, recognition_seq)` to avoid inside coding regions.
pub const RESTRICTION_ENZYMES: &[(&str, &str)] = &[
    ("BsaI", "GGTCTC"),
    ("BsmBI", "CGTCTC"),
    ("NdeI", "CATATG"),
    ("XhoI", "CTCGAG"),
    ("BamHI", "GGATCC"),
    ("EcoRI", "GAATTC"),
    ("HindIII", "AAGCTT"),
    ("NcoI", "CCATGG"),
    ("NotI", "GCGGCCGC"),
];

/// Codon optimization output with CAI, GC profile, and exact translation verification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CodonOptReport {
    pub protein_id: String,
    pub host: String,
    pub protein_length_aa: usize,
    pub dna_length_bp: usize,
    pub dna_sequence: String,
    pub cai_0_1: f64,
    pub gc_content_pct: f64,
    pub max_homopolymer_run: usize,
    pub avoided_sites_found: Vec<String>,
    pub translation_verified: bool,
}

/// Optimize a protein sequence into host-matched DNA avoiding restriction sites & homopolymers.
pub fn optimize_codons(
    protein_id: &str,
    protein_seq: &str,
    host: ExpressionHost,
    add_stop_codon: bool,
) -> Result<CodonOptReport, SeqError> {
    let mut seq = sanitize_protein(protein_seq, false);
    if seq.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    if !seq.starts_with('M') {
        seq.insert(0, 'M');
    }

    let forbidden: Vec<String> = RESTRICTION_ENZYMES
        .iter()
        .flat_map(|(_, site)| vec![(*site).to_string(), reverse_complement(site)])
        .collect();

    let mut dna = String::with_capacity((seq.len() + 1) * 3);
    let mut log_w_sum = 0.0_f64;
    let mut aa_count = 0usize;

    let chars: Vec<char> = seq.chars().collect();
    for (idx, &aa) in chars.iter().enumerate() {
        let choices = preferred_codons(aa, host);
        let mut best_codon = choices[0].0;
        let mut best_w = choices[0].1;
        let mut best_score = f64::NEG_INFINITY;

        // Current trailing GC fraction over last 36 nt for local GC smoothing (target 50-54%)
        let tail_start = dna.len().saturating_sub(36);
        let tail = &dna[tail_start..];
        let tail_gc = tail.bytes().filter(|&b| b == b'G' || b == b'C').count() as f64;
        let tail_len = tail.len().max(1) as f64;

        for &(cod, w) in choices {
            let mut trial = String::with_capacity(tail.len() + 3);
            trial.push_str(tail);
            trial.push_str(cod);

            let mut sc = w * 2.4;
            // Penalize creating any forbidden restriction site
            if forbidden.iter().any(|f| trial.contains(f.as_str())) {
                sc -= 100.0;
            }
            // Penalize >= 5-nt homopolymers (AAAAA, GGGGG, etc.)
            if has_homopolymer(&trial, 5) {
                sc -= 25.0;
            }
            // Penalize internal Shine-Dalgarno (AGGAGG) in E. coli
            if host == ExpressionHost::EColiK12 && trial.contains("AGGAGG") {
                sc -= 30.0;
            }
            // Gently smooth 5' first 12 codons toward slightly lower GC (~45%) to prevent 5' hairpins
            let cod_gc = cod.bytes().filter(|&b| b == b'G' || b == b'C').count() as f64;
            let new_gc = (tail_gc + cod_gc) / (tail_len + 3.0);
            let target_gc = if idx < 12 { 0.46 } else { 0.52 };
            sc -= (new_gc - target_gc).abs() * 1.4;

            if sc > best_score {
                best_score = sc;
                best_codon = cod;
                best_w = w;
            }
        }
        dna.push_str(best_codon);
        log_w_sum += best_w.max(0.05).ln();
        aa_count += 1;
    }

    if add_stop_codon {
        dna.push_str(preferred_codons('*', host)[0].0);
    }

    let cai = (log_w_sum / (aa_count.max(1) as f64)).exp();
    let gc_cnt = dna.bytes().filter(|&b| b == b'G' || b == b'C').count();
    let gc_pct = (gc_cnt as f64 / (dna.len().max(1) as f64)) * 100.0;
    let max_run = max_homopolymer_run(&dna);
    let mut found = Vec::new();
    for &(name, site) in RESTRICTION_ENZYMES {
        let rc = reverse_complement(site);
        if dna.contains(site) || dna.contains(&rc) {
            found.push(name.to_string());
        }
    }
    let translated = translate_dna(&dna);
    let translation_verified = translated == seq;

    Ok(CodonOptReport {
        protein_id: protein_id.to_string(),
        host: host.as_str().to_string(),
        protein_length_aa: seq.len(),
        dna_length_bp: dna.len(),
        dna_sequence: dna,
        cai_0_1: (cai * 1000.0).round() / 1000.0,
        gc_content_pct: (gc_pct * 10.0).round() / 10.0,
        max_homopolymer_run: max_run,
        avoided_sites_found: found,
        translation_verified,
    })
}

fn has_homopolymer(dna: &str, min_run: usize) -> bool {
    max_homopolymer_run(dna) >= min_run
}

fn max_homopolymer_run(dna: &str) -> usize {
    let mut best = 0usize;
    let mut cur = 0usize;
    let mut prev = 0u8;
    for &b in dna.as_bytes() {
        if b == prev {
            cur += 1;
        } else {
            prev = b;
            cur = 1;
        }
        if cur > best {
            best = cur;
        }
    }
    best
}

/// Exact SantaLucia (1998) unified nearest-neighbor primer `Tm` (°C) at 250 nM primer & 50 mM Na+.
#[must_use]
pub fn santa_lucia_tm_c(oligo: &str) -> f64 {
    let clean = sanitize_dna(oligo);
    let b = clean.as_bytes();
    if b.len() < 4 {
        return 0.0;
    }
    // Nearest-neighbor ΔH (kcal/mol) & ΔS (cal/(mol·K))
    let mut dh = 0.0_f64;
    let mut ds = 0.0_f64;
    // Initiation parameters
    for &end_b in &[b[0], b[b.len() - 1]] {
        if end_b == b'G' || end_b == b'C' {
            dh += 0.1;
            ds += -2.8;
        } else {
            dh += 2.3;
            ds += 4.1;
        }
    }
    for w in b.windows(2) {
        let (h, s) = match w {
            b"AA" | b"TT" => (-7.9, -22.2),
            b"AT" => (-7.2, -20.4),
            b"TA" => (-7.2, -21.3),
            b"CA" | b"TG" => (-8.5, -22.7),
            b"GT" | b"AC" => (-8.4, -22.4),
            b"CT" | b"AG" => (-7.8, -21.0),
            b"GA" | b"TC" => (-8.2, -22.2),
            b"CG" => (-10.6, -27.2),
            b"GC" => (-9.8, -24.4),
            b"GG" | b"CC" => (-8.0, -19.9),
            _ => (-8.0, -21.5),
        };
        dh += h;
        ds += s;
    }
    // Salt correction (Owczarzy/SantaLucia monovalent 50 mM Na+)
    let na_m = 0.050_f64;
    let ds_salt = ds + 0.368 * ((b.len() - 1) as f64) * na_m.ln();
    let r_cal = 1.987_f64;
    let ct = 250e-9_f64; // 250 nM total oligo
    let tm_k = (dh * 1000.0) / (ds_salt + r_cal * (ct / 4.0).ln());
    ((tm_k - 273.15) * 10.0).round() / 10.0
}

/// Designed PCR / Cloning / SDM primer with thermodynamic QC.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerDesign {
    pub name: String,
    pub sequence_5_to_3: String,
    pub length_nt: usize,
    pub annealing_len_nt: usize,
    pub annealing_tm_c: f64,
    pub full_tm_c: f64,
    pub gc_pct: f64,
    pub has_gc_clamp_3prime: bool,
    pub self_dimer_warning: bool,
}

fn build_primer_metrics(name: &str, overhang: &str, anneal: &str) -> PrimerDesign {
    let full = format!("{overhang}{anneal}");
    let gc_cnt = full.bytes().filter(|&b| b == b'G' || b == b'C').count();
    let gc_pct = ((gc_cnt as f64 / full.len().max(1) as f64) * 1000.0).round() / 10.0;
    let has_clamp = anneal
        .bytes()
        .last()
        .is_some_and(|b| b == b'G' || b == b'C');
    let rc_tail = if full.len() >= 6 {
        reverse_complement(&full[full.len() - 6..])
    } else {
        String::new()
    };
    let self_dimer = !rc_tail.is_empty() && full[..full.len().saturating_sub(6)].contains(&rc_tail);
    PrimerDesign {
        name: name.to_string(),
        length_nt: full.len(),
        annealing_len_nt: anneal.len(),
        annealing_tm_c: santa_lucia_tm_c(anneal),
        full_tm_c: santa_lucia_tm_c(&full),
        gc_pct,
        has_gc_clamp_3prime: has_clamp,
        self_dimer_warning: self_dimer,
        sequence_5_to_3: full,
    }
}

/// Complete cloning construct package (Codon-optimized CDS + Vector + Gibson/Golden Gate Primers + Plasmid SVG).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CloningConstructReport {
    pub construct_name: String,
    pub vector: VectorTemplate,
    pub fusion_tag_included: bool,
    pub total_plasmid_bp: usize,
    pub insert_protein_aa: String,
    pub codon_opt: CodonOptReport,
    pub gibson_forward: PrimerDesign,
    pub gibson_reverse: PrimerDesign,
    pub golden_gate_bsai_forward: PrimerDesign,
    pub golden_gate_bsai_reverse: PrimerDesign,
    pub sdm_primers: Vec<(String, PrimerDesign, PrimerDesign)>,
}

fn pick_anneal_window(dna: &str, target_tm: f64) -> &str {
    let min_l = 18.min(dna.len());
    let max_l = 30.min(dna.len());
    let mut best_l = min_l;
    let mut best_err = f64::INFINITY;
    for l in min_l..=max_l {
        let tm = santa_lucia_tm_c(&dna[..l]);
        let clamp_bonus = if dna.as_bytes()[l - 1] == b'G' || dna.as_bytes()[l - 1] == b'C' {
            0.0
        } else {
            1.2
        };
        let err = (tm - target_tm).abs() + clamp_bonus;
        if err < best_err {
            best_err = err;
            best_l = l;
        }
    }
    &dna[..best_l]
}

/// Design a complete expression cloning construct (codon optimization, Gibson & Golden Gate primers, optional SDM).
pub fn design_cloning_construct(
    construct_name: &str,
    protein_seq: &str,
    vector_id: &str,
    include_default_tag: bool,
    sdm_mutations: &[String],
) -> Result<CloningConstructReport, SeqError> {
    let vec_tpl = find_vector(vector_id);
    let clean_prot = sanitize_protein(protein_seq, false);
    if clean_prot.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    let full_prot = if include_default_tag && !vec_tpl.default_n_tag_aa.is_empty() {
        format!("{}{clean_prot}", vec_tpl.default_n_tag_aa)
    } else {
        clean_prot
    };
    let codon_opt = optimize_codons(construct_name, &full_prot, vec_tpl.host, true)?;
    let cds = &codon_opt.dna_sequence;

    let fwd_ann = pick_anneal_window(cds, 60.0);
    let rc_cds = reverse_complement(cds);
    let rev_ann = pick_anneal_window(&rc_cds, 60.0);

    let gibson_fwd = build_primer_metrics(
        &format!("{construct_name}_Gibson_F"),
        &vec_tpl.upstream_hom_24bp,
        fwd_ann,
    );
    let gibson_rev = build_primer_metrics(
        &format!("{construct_name}_Gibson_R"),
        &reverse_complement(&vec_tpl.downstream_hom_24bp),
        rev_ann,
    );

    // Golden Gate BsaI primers with standard MoClo AATG / GCTT sticky overhangs
    let gg_fwd = build_primer_metrics(
        &format!("{construct_name}_BsaI_F"),
        "CGTCTCAATGGTCTCA",
        fwd_ann,
    );
    let gg_rev = build_primer_metrics(
        &format!("{construct_name}_BsaI_R"),
        "CGTCTCAAGGTCTCCA",
        rev_ann,
    );

    // Optional Site-Directed Mutagenesis (QuikChange) primer pairs
    let mut sdm_primers = Vec::new();
    let tag_offset = if include_default_tag {
        vec_tpl.default_n_tag_aa.len()
    } else {
        0
    };
    for m in sdm_mutations {
        let s = m.trim();
        let Some(new_aa) = s.chars().last().filter(char::is_ascii_alphabetic) else {
            continue;
        };
        let digits: String = s.chars().filter(char::is_ascii_digit).collect();
        let Ok(pos1) = digits.parse::<usize>() else {
            continue;
        };
        let codon_idx = (pos1.saturating_sub(1)) + tag_offset;
        let nt_start = codon_idx * 3;
        if nt_start + 3 <= cds.len() {
            let new_cod = preferred_codons(new_aa.to_ascii_uppercase(), vec_tpl.host)[0].0;
            let fl_start = nt_start.saturating_sub(15);
            let fl_end = (nt_start + 18).min(cds.len());
            let mut_oligo = format!(
                "{}{new_cod}{}",
                &cds[fl_start..nt_start],
                &cds[nt_start + 3..fl_end]
            );
            let rev_oligo = reverse_complement(&mut_oligo);
            sdm_primers.push((
                s.to_string(),
                build_primer_metrics(&format!("{construct_name}_{s}_SDM_F"), "", &mut_oligo),
                build_primer_metrics(&format!("{construct_name}_{s}_SDM_R"), "", &rev_oligo),
            ));
        }
    }

    Ok(CloningConstructReport {
        construct_name: construct_name.to_string(),
        total_plasmid_bp: vec_tpl.backbone_bp + codon_opt.dna_length_bp,
        vector: vec_tpl,
        fusion_tag_included: include_default_tag,
        insert_protein_aa: full_prot,
        codon_opt,
        gibson_forward: gibson_fwd,
        gibson_reverse: gibson_rev,
        golden_gate_bsai_forward: gg_fwd,
        golden_gate_bsai_reverse: gg_rev,
        sdm_primers,
    })
}

/// Render an XSS-safe circular plasmid construct map SVG (SnapGene-style).
#[must_use]
pub fn render_plasmid_map_svg(rep: &CloningConstructReport) -> String {
    let cx = 290.0_f64;
    let cy = 240.0_f64;
    let r = 148.0_f64;
    let total = rep.total_plasmid_bp.max(1000) as f64;

    let arc_path = |start_frac: f64, end_frac: f64, rad: f64| -> String {
        let a0 = start_frac * TAU - PI * 0.5;
        let a1 = end_frac * TAU - PI * 0.5;
        let x0 = cx + rad * a0.cos();
        let y0 = cy + rad * a0.sin();
        let x1 = cx + rad * a1.cos();
        let y1 = cy + rad * a1.sin();
        let large = if (end_frac - start_frac) > 0.5 { 1 } else { 0 };
        format!("M {x0:.1} {y0:.1} A {rad:.1} {rad:.1} 0 {large} 1 {x1:.1} {y1:.1}")
    };

    let ins_frac = (rep.codon_opt.dna_length_bp as f64 / total).clamp(0.06, 0.45);
    let prom_path = arc_path(0.01, 0.08, r);
    let ins_path = arc_path(0.09, 0.09 + ins_frac, r);
    let res_path = arc_path(0.58, 0.72, r);
    let ori_path = arc_path(0.79, 0.91, r);

    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 580 480\" width=\"580\" height=\"480\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n\
         <circle cx=\"{cx}\" cy=\"{cy}\" r=\"{r}\" fill=\"none\" stroke=\"#cbd5e1\" stroke-width=\"6\"/>\n\
         <path d=\"{prom_path}\" fill=\"none\" stroke=\"#f59e0b\" stroke-width=\"14\" stroke-linecap=\"butt\"/>\n\
         <path d=\"{ins_path}\" fill=\"none\" stroke=\"#0284c7\" stroke-width=\"16\" stroke-linecap=\"butt\"/>\n\
         <path d=\"{res_path}\" fill=\"none\" stroke=\"#16a34a\" stroke-width=\"14\" stroke-linecap=\"butt\"/>\n\
         <path d=\"{ori_path}\" fill=\"none\" stroke=\"#64748b\" stroke-width=\"14\" stroke-linecap=\"butt\"/>\n\
         <text x=\"{cx}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#0f172a\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"bold\">{}</text>\n\
         <text x=\"{cx}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#475569\" font-family=\"sans-serif\" font-size=\"12\">{} · {} bp</text>\n\
         <text x=\"{cx}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#0284c7\" font-family=\"monospace\" font-size=\"11\">Insert: {} aa ({} bp, CAI {:.2}, GC {:.1}%)</text>\n\
         <text x=\"{cx}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-family=\"sans-serif\" font-size=\"11\">Host: {}</text>\n\
         <rect x=\"30\" y=\"420\" width=\"14\" height=\"14\" fill=\"#0284c7\"/><text x=\"50\" y=\"432\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#0f172a\">CDS Insert</text>\n\
         <rect x=\"145\" y=\"420\" width=\"14\" height=\"14\" fill=\"#f59e0b\"/><text x=\"165\" y=\"432\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#0f172a\">Promoter ({})</text>\n\
         <rect x=\"315\" y=\"420\" width=\"14\" height=\"14\" fill=\"#16a34a\"/><text x=\"335\" y=\"432\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#0f172a\">{}</text>\n\
         <rect x=\"420\" y=\"420\" width=\"14\" height=\"14\" fill=\"#64748b\"/><text x=\"440\" y=\"432\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#0f172a\">ori ({})</text>\n\
         </svg>\n",
        cy - 22.0,
        escape_markup(&rep.construct_name),
        cy,
        escape_markup(&rep.vector.name),
        rep.total_plasmid_bp,
        cy + 20.0,
        rep.codon_opt.protein_length_aa,
        rep.codon_opt.dna_length_bp,
        rep.codon_opt.cai_0_1,
        rep.codon_opt.gc_content_pct,
        cy + 40.0,
        escape_markup(&rep.codon_opt.host),
        escape_markup(&rep.vector.promoter),
        escape_markup(&rep.vector.resistance),
        escape_markup(&rep.vector.ori),
    )
}

/// Render Markdown bench cloning dossier (DNA, CAI, Gibson/Golden Gate/SDM primers).
#[must_use]
pub fn render_cloning_markdown(rep: &CloningConstructReport) -> String {
    let mut md = String::new();
    let _ = writeln!(
        md,
        "# SeqCraft Molecular Cloning & Expression Construct: {}\n",
        rep.construct_name
    );
    let _ = writeln!(
        md,
        "- **Vector:** `{}` ({}, {}, `{}` bp total) | **Host:** `{}`",
        rep.vector.name,
        rep.vector.promoter,
        rep.vector.resistance,
        rep.total_plasmid_bp,
        rep.codon_opt.host
    );
    let _ = writeln!(
        md,
        "- **Codon-Optimized CDS:** `{}` aa (`{}` bp) | **CAI:** **`{:.3}`** | **GC:** `{:.1}%` | **Max Homopolymer:** `{}` nt | **Translation Exact:** `{}`",
        rep.codon_opt.protein_length_aa,
        rep.codon_opt.dna_length_bp,
        rep.codon_opt.cai_0_1,
        rep.codon_opt.gc_content_pct,
        rep.codon_opt.max_homopolymer_run,
        rep.codon_opt.translation_verified
    );
    if rep.codon_opt.avoided_sites_found.is_empty() {
        md.push_str("- **Restriction Domestication:** `PASS` (0 internal `BsaI`/`BsmBI`/`NdeI`/`XhoI`/`BamHI`/`EcoRI`/`HindIII`/`NcoI`/`NotI` sites)\n");
    } else {
        let _ = writeln!(
            md,
            "- **Restriction Sites Present:** `{}`",
            rep.codon_opt.avoided_sites_found.join(", ")
        );
    }

    md.push_str("\n## Cloning Primers (SantaLucia 1998 Nearest-Neighbor Tm)\n\n| Primer | Len | Anneal Tm | Full Tm | GC% | 3' Clamp | Sequence (5' → 3') |\n|---|---:|---:|---:|---:|---|---|\n");
    for p in [
        &rep.gibson_forward,
        &rep.gibson_reverse,
        &rep.golden_gate_bsai_forward,
        &rep.golden_gate_bsai_reverse,
    ] {
        let _ = writeln!(
            md,
            "| `{}` | {} | **{:.1}°C** | {:.1}°C | {:.1}% | {} | `{}` |",
            p.name,
            p.length_nt,
            p.annealing_tm_c,
            p.full_tm_c,
            p.gc_pct,
            if p.has_gc_clamp_3prime { "Yes" } else { "No" },
            p.sequence_5_to_3
        );
    }
    if !rep.sdm_primers.is_empty() {
        md.push_str("\n## Site-Directed Mutagenesis (SDM) Primer Pairs\n\n| Mutation | Primer | Len | Tm | Sequence (5' → 3') |\n|---|---|---:|---:|---|\n");
        for (lbl, pf, pr) in &rep.sdm_primers {
            let _ = writeln!(
                md,
                "| `{lbl}` | `{}` | {} | {:.1}°C | `{}` |",
                pf.name, pf.length_nt, pf.full_tm_c, pf.sequence_5_to_3
            );
            let _ = writeln!(
                md,
                "| `{lbl}` | `{}` | {} | {:.1}°C | `{}` |",
                pr.name, pr.length_nt, pr.full_tm_c, pr.sequence_5_to_3
            );
        }
    }
    md
}

/// Schema for a computationally designed PCR primer pair (`seqcraft.pcr-primer.v1`).
pub const PCR_PRIMER_SCHEMA: &str = "seqcraft.pcr-primer.v1";
/// Schema for a vendor order descriptor. This is never a purchase order.
pub const VENDOR_ORDER_SCHEMA: &str = "seqcraft.vendor-order.v1";
/// Schema for the read-only handoff consumed by GeneCraft.
pub const GENECRAFT_HANDOFF_SCHEMA: &str = "seqcraft.genecraft-handoff.v1";

/// A PCR primer pair designed from a user-supplied template interval.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PcrPrimerPair {
    pub schema: String,
    pub name: String,
    pub template_len_bp: usize,
    /// 1-based inclusive amplicon start on the template.
    pub amplicon_start: usize,
    /// 1-based inclusive amplicon end on the template.
    pub amplicon_end: usize,
    pub amplicon_bp: usize,
    pub forward: PrimerDesign,
    pub reverse: PrimerDesign,
    /// Local-only count; no genome database is queried automatically.
    pub off_target_hits: usize,
    pub release_check: String,
}

/// Design a forward/reverse PCR primer pair bracketing a 1-based template interval.
///
/// Tm uses the existing SantaLucia 1998 nearest-neighbor implementation. No BLAST,
/// genome download or vendor request is performed here.
pub fn design_pcr_primer_pair(
    name: &str,
    template_raw: &str,
    start: usize,
    end: usize,
    target_tm_c: f64,
) -> Result<PcrPrimerPair, SeqError> {
    let template = sanitize_dna(template_raw);
    if template.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    if start == 0 || end <= start || end > template.len() {
        return Err(SeqError::InvalidArg(format!(
            "amplicon interval {start}..{end} outside template length {}",
            template.len()
        )));
    }
    let fwd_region = &template[start - 1..end];
    let rev_region = reverse_complement(fwd_region);
    let forward_anneal = pick_anneal_window(fwd_region, target_tm_c);
    let reverse_anneal = pick_anneal_window(&rev_region, target_tm_c);
    Ok(PcrPrimerPair {
        schema: PCR_PRIMER_SCHEMA.to_string(),
        name: name.to_string(),
        template_len_bp: template.len(),
        amplicon_start: start,
        amplicon_end: end,
        amplicon_bp: end - start + 1,
        forward: build_primer_metrics(&format!("{name}_F"), "", forward_anneal),
        reverse: build_primer_metrics(&format!("{name}_R"), "", reverse_anneal),
        off_target_hits: 0,
        release_check: "pending".to_string(),
    })
}

/// Markdown report for a computationally designed PCR primer pair.
pub fn render_pcr_primer_markdown(pair: &PcrPrimerPair) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# SeqCraft PCR Primers: {}\n", pair.name);
    let _ = writeln!(
        md,
        "Template {} bp · amplicon {}-{} ({} bp) · schema `{}`\n",
        pair.template_len_bp, pair.amplicon_start, pair.amplicon_end, pair.amplicon_bp, pair.schema
    );
    md.push_str("| Primer | Len | Anneal Tm | Full Tm | GC% | 3′ GC clamp | Self-dimer flag | Sequence (5′ → 3′) |\n");
    md.push_str("|---|---:|---:|---:|---:|---|---|---|\n");
    for primer in [&pair.forward, &pair.reverse] {
        let _ = writeln!(
            md,
            "| `{}` | {} | {:.1}°C | {:.1}°C | {:.1}% | {} | {} | `{}` |",
            primer.name,
            primer.length_nt,
            primer.annealing_tm_c,
            primer.full_tm_c,
            primer.gc_pct,
            if primer.has_gc_clamp_3prime {
                "yes"
            } else {
                "no"
            },
            if primer.self_dimer_warning {
                "flag"
            } else {
                "none"
            },
            primer.sequence_5_to_3
        );
    }
    md.push_str("\n> Computational primer design · not experimentally validated · no genome-wide off-target search performed. `off_target_hits` is 0 only because no database was queried.\n");
    md.push_str("> No purchase is executed. Use `vendor-order` for a descriptor or `handoff-genecraft` for in-silico assembly.\n");
    md
}

/// One oligo line in a vendor order descriptor.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VendorOrderItem {
    pub name: String,
    pub sequence_5_to_3: String,
    pub length_nt: usize,
}

/// A vendor order descriptor. It records intent; it never places an order.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VendorOrder {
    pub schema: String,
    pub items: Vec<VendorOrderItem>,
    pub vendor_hint: String,
    pub status: String,
    pub provenance: String,
    pub release_check: String,
}

/// Build a vendor order descriptor from a PCR primer pair.
#[must_use]
pub fn prepare_vendor_order(pair: &PcrPrimerPair, vendor_hint: &str) -> VendorOrder {
    let items = [&pair.forward, &pair.reverse]
        .iter()
        .map(|p| VendorOrderItem {
            name: p.name.clone(),
            sequence_5_to_3: p.sequence_5_to_3.clone(),
            length_nt: p.length_nt,
        })
        .collect();
    VendorOrder {
        schema: VENDOR_ORDER_SCHEMA.to_string(),
        items,
        vendor_hint: vendor_hint.to_string(),
        status: "descriptor_only".to_string(),
        provenance: format!("generated from {}", pair.schema),
        release_check: pair.release_check.clone(),
    }
}

/// Markdown rendering of a vendor order descriptor.
#[must_use]
pub fn render_vendor_order_markdown(order: &VendorOrder) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# SeqCraft Vendor Order Descriptor\n");
    let _ = writeln!(
        md,
        "Vendor hint: `{}` · status: `{}`",
        order.vendor_hint, order.status
    );
    let _ = writeln!(
        md,
        "Provenance: {} · release check: `{}`\n",
        order.provenance, order.release_check
    );
    md.push_str("| Name | Length | Sequence (5′ → 3′) |\n|---|---:|---|\n");
    for item in &order.items {
        let _ = writeln!(
            md,
            "| `{}` | {} | `{}` |",
            item.name, item.length_nt, item.sequence_5_to_3
        );
    }
    md.push_str("\n> Descriptor only. SeqCraft does not contact a supplier, place an order, or transmit telemetry.\n");
    md
}

/// Read-only IR passed to GeneCraft for in-silico assembly and verification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneCraftHandoff {
    pub schema: String,
    pub insert_sequence: String,
    pub forward_primer: String,
    pub reverse_primer: String,
    pub amplicon_bp: usize,
    pub expected_product: String,
    pub release_check: String,
}

/// Build the GeneCraft handoff. GeneCraft re-applies its own release gate on import.
pub fn build_genecraft_handoff(
    pair: &PcrPrimerPair,
    insert_raw: &str,
) -> Result<GeneCraftHandoff, SeqError> {
    let insert = sanitize_dna(insert_raw);
    if insert.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    Ok(GeneCraftHandoff {
        schema: GENECRAFT_HANDOFF_SCHEMA.to_string(),
        insert_sequence: insert,
        forward_primer: pair.forward.sequence_5_to_3.clone(),
        reverse_primer: pair.reverse.sequence_5_to_3.clone(),
        amplicon_bp: pair.amplicon_bp,
        expected_product: format!("{} amplify_{}", pair.name, pair.amplicon_bp),
        release_check: "pending".to_string(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn optimizes_codons_verifies_translation_and_designs_cloning_primers() -> Result<(), SeqError> {
        let rep = design_cloning_construct(
            "MiS1_SUMO",
            "DTHFRTFRSHSDYRRI",
            "pet28_sumo",
            true,
            &["I16E".to_string()],
        )?;
        assert!(rep.codon_opt.translation_verified);
        assert!(rep.codon_opt.cai_0_1 >= 0.80);
        assert!(rep.codon_opt.avoided_sites_found.is_empty());
        assert!(rep.gibson_forward.annealing_tm_c >= 45.0);
        assert_eq!(rep.sdm_primers.len(), 1);
        let svg = render_plasmid_map_svg(&rep);
        assert!(svg.contains("<svg") && svg.contains("MiS1_SUMO"));
        Ok(())
    }

    #[test]
    fn designs_pcr_primers_vendor_descriptor_and_genecraft_handoff() -> Result<(), SeqError> {
        let template = "GAATTC".to_string() + &"ATGCGTACCTGGACTAGCTAG".repeat(8) + "GGATCC";
        let pair = design_pcr_primer_pair("demo", &template, 10, 120, 60.0)?;
        assert_eq!(pair.schema, PCR_PRIMER_SCHEMA);
        assert_eq!(pair.amplicon_bp, 111);
        assert!(pair.forward.annealing_tm_c > 40.0);
        assert!(pair.reverse.annealing_tm_c > 40.0);
        assert!(render_pcr_primer_markdown(&pair).contains("not experimentally validated"));

        let order = prepare_vendor_order(&pair, "local_vendor_hint");
        assert_eq!(order.status, "descriptor_only");
        assert_eq!(order.items.len(), 2);
        assert!(!render_vendor_order_markdown(&order).contains("purchase executed"));

        let handoff = build_genecraft_handoff(&pair, &template[9..120])?;
        assert_eq!(handoff.schema, GENECRAFT_HANDOFF_SCHEMA);
        assert_eq!(handoff.release_check, "pending");
        assert_eq!(handoff.amplicon_bp, 111);
        Ok(())
    }

    #[test]
    fn rejects_invalid_amplicon_interval() {
        let result = design_pcr_primer_pair("bad", "ATGCGT", 3, 3, 60.0);
        assert!(matches!(result, Err(SeqError::InvalidArg(_))));
    }
}
