#![forbid(unsafe_code)]

//! `seq-design` — capa L1 de SeqCraft: diseño computacional de oligos y guías.
//!
//! Sin red, sin bases de datos externas y sin afirmaciones de actividad biológica.
//! El off-target es un escaneo local sobre FASTA aportado por el usuario; un
//! `off_target_hits = 0` solo significa que no se encontró coincidencia en esa
//! entrada, no que no existan dianas en un transcriptoma/genoma completo.

use std::fmt::Write as _;

use seq_core::{SeqError, parse_fasta_records, reverse_complement, sanitize_dna};
use serde::{Deserialize, Serialize};

/// IR de candidato oligo (`seqcraft.oligo.v1`).
pub const OLIGO_SCHEMA: &str = "seqcraft.oligo.v1";
/// IR de guía CRISPR (`seqcraft.guide.v1`).
pub const GUIDE_SCHEMA: &str = "seqcraft.guide.v1";
/// IR de pegRNA (`seqcraft.pegrna.v1`).
pub const PEGRNA_SCHEMA: &str = "seqcraft.pegrna.v1";
/// IR de auditoría de off-target (`seqcraft.offtarget-audit.v1`).
pub const OFFTARGET_SCHEMA: &str = "seqcraft.offtarget-audit.v1";

const MAX_HITS: usize = 200;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OligoModality {
    Sirna,
    Aso,
    MirnaMimic,
    MirnaAntagomir,
    Shrna,
}

impl OligoModality {
    pub fn parse(raw: &str) -> Result<Self, SeqError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "sirna" | "sirna_duplex" => Ok(Self::Sirna),
            "aso" | "gapmer" => Ok(Self::Aso),
            "mirna_mimic" | "mimic" => Ok(Self::MirnaMimic),
            "mirna_antagomir" | "antagomir" => Ok(Self::MirnaAntagomir),
            "shrna" | "hairpin" => Ok(Self::Shrna),
            other => Err(SeqError::InvalidArg(format!(
                "unsupported oligo modality '{other}' (use sirna, aso, mirna_mimic, mirna_antagomir or shrna)"
            ))),
        }
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Sirna => "sirna",
            Self::Aso => "aso",
            Self::MirnaMimic => "mirna_mimic",
            Self::MirnaAntagomir => "mirna_antagomir",
            Self::Shrna => "shrna",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MirnaMode {
    Mimic,
    Antagomir,
}

impl MirnaMode {
    pub fn parse(raw: &str) -> Result<Self, SeqError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "mimic" | "mirna_mimic" => Ok(Self::Mimic),
            "antagomir" | "inhibitor" | "mirna_antagomir" => Ok(Self::Antagomir),
            other => Err(SeqError::InvalidArg(format!(
                "unsupported miRNA mode '{other}' (use mimic or antagomir)"
            ))),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Nuclease {
    SpCas9,
    Cas12a,
}

impl Nuclease {
    pub fn parse(raw: &str) -> Result<Self, SeqError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "spcas9" | "cas9" | "ngg" => Ok(Self::SpCas9),
            "cas12a" | "cpf1" | "tttv" => Ok(Self::Cas12a),
            other => Err(SeqError::InvalidArg(format!(
                "unsupported nuclease '{other}' (use spcas9 or cas12a)"
            ))),
        }
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::SpCas9 => "spcas9",
            Self::Cas12a => "cas12a",
        }
    }

    #[must_use]
    pub fn pam_pattern(self) -> &'static str {
        match self {
            Self::SpCas9 => "NGG",
            Self::Cas12a => "TTTV",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Forward => "forward",
            Self::Reverse => "reverse",
        }
    }
}

/// Métricas computacionales locales; no son predicciones de eficacia.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CandidateScores {
    pub length_nt: usize,
    pub gc_pct: f64,
    pub max_homopolymer: usize,
    pub poly_t_run: usize,
    pub self_complementarity_nt: usize,
    pub seed_offtarget_hits: usize,
}

impl CandidateScores {
    #[must_use]
    pub fn from_sequence(seq: &str) -> Self {
        Self {
            length_nt: seq.len(),
            gc_pct: gc_pct(seq),
            max_homopolymer: max_homopolymer(seq),
            poly_t_run: max_run_of(seq, b'T'),
            self_complementarity_nt: self_complementarity_nt(seq),
            seed_offtarget_hits: 0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OligoCandidate {
    pub schema: String,
    pub name: String,
    pub modality: OligoModality,
    /// Hebra guía en notación ADN (5′ → 3′); sustituir T por U para ARN.
    pub guide_sequence: String,
    /// Hebra pasajera en notación ADN; vacía en diseños de hebra única.
    pub passenger_sequence: String,
    /// Descriptores in-silico de química; no indican síntesis ni actividad.
    pub modifications: Vec<String>,
    pub target: Option<String>,
    pub hairpin_loop: Option<String>,
    pub scores: CandidateScores,
    pub notes: Vec<String>,
    pub release_check: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GuideCandidate {
    pub schema: String,
    pub name: String,
    pub nuclease: Nuclease,
    pub pam_pattern: String,
    pub pam: String,
    pub spacer: String,
    pub strand: Strand,
    pub target_start_1based: usize,
    pub target_end_1based: usize,
    pub gc_pct: f64,
    pub max_homopolymer: usize,
    pub poly_t_run: usize,
    pub design_score: f64,
    pub off_target_hits: usize,
    pub release_check: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PegRnaCandidate {
    pub schema: String,
    pub name: String,
    pub nuclease: Nuclease,
    pub spacer: String,
    pub pbs: String,
    pub rt_template: String,
    pub total_nt: usize,
    pub release_check: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OfftargetHit {
    pub record_id: String,
    pub position_1based: usize,
    pub strand: Strand,
    pub mismatches: usize,
    pub sequence: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OfftargetAudit {
    pub schema: String,
    pub query: String,
    pub records_scanned: usize,
    pub seed_start_0based: usize,
    pub seed_end_0based: usize,
    pub max_mismatches: usize,
    pub pam_filter: String,
    pub hits: Vec<OfftargetHit>,
    pub hits_truncated: bool,
    pub release_check: String,
}

#[must_use]
pub fn gc_pct(seq: &str) -> f64 {
    let bytes = seq.as_bytes();
    if bytes.is_empty() {
        return 0.0;
    }
    let gc = bytes.iter().filter(|&&b| b == b'G' || b == b'C').count();
    ((gc as f64 / bytes.len() as f64) * 1000.0).round() / 10.0
}

#[must_use]
pub fn max_homopolymer(seq: &str) -> usize {
    longest_run(seq.as_bytes(), None)
}

#[must_use]
pub fn max_run_of(seq: &str, base: u8) -> usize {
    longest_run(seq.as_bytes(), Some(base))
}

fn longest_run(bytes: &[u8], only: Option<u8>) -> usize {
    let mut best = 0;
    let mut current = 0;
    let mut previous: Option<u8> = None;
    for &b in bytes {
        if only.is_some_and(|want| want != b) {
            previous = None;
            current = 0;
            continue;
        }
        current = if previous == Some(b) { current + 1 } else { 1 };
        previous = Some(b);
        best = best.max(current);
    }
    best
}

fn is_complementary(a: u8, b: u8) -> bool {
    matches!(
        (a, b),
        (b'A', b'T') | (b'T', b'A') | (b'G', b'C') | (b'C', b'G')
    )
}

/// Longest local inverted-repeat stretch (heuristic only; no folding free energy).
#[must_use]
pub fn self_complementarity_nt(seq: &str) -> usize {
    let a = seq.as_bytes();
    let mut best = 0;
    let mut i = 0;
    while i < a.len() {
        let mut j = 0;
        while j < a.len() {
            let mut k = 0;
            while i + k < a.len() && j + k < a.len() && is_complementary(a[i + k], a[j + k]) {
                k += 1;
            }
            best = best.max(k);
            j += 1;
        }
        i += 1;
    }
    best
}

/// Diseña un candidato miRNA (mímico o antagomir) a partir del maduro aportado.
pub fn design_mirna(
    name: &str,
    mature_raw: &str,
    mode: MirnaMode,
    target: Option<&str>,
) -> Result<OligoCandidate, SeqError> {
    let mature = sanitize_dna(mature_raw);
    if !(18..=25).contains(&mature.len()) {
        return Err(SeqError::InvalidArg(format!(
            "mature miRNA length {} nt outside 18..25",
            mature.len()
        )));
    }
    let (guide, passenger, modifications, note) = match mode {
        MirnaMode::Mimic => (
            mature.clone(),
            reverse_complement(&mature),
            vec!["5'-phosphate (guide strand)".to_string()],
            "Duplex descriptor; strand asymmetry not experimentally assessed.",
        ),
        MirnaMode::Antagomir => (
            reverse_complement(&mature),
            String::new(),
            vec!["2'-O-methyl".to_string(), "phosphorothioate".to_string()],
            "Single-strand inhibitor descriptor; no uptake or potency claim.",
        ),
    };
    let mut scores = CandidateScores::from_sequence(&guide);
    scores.seed_offtarget_hits = 0;
    Ok(OligoCandidate {
        schema: OLIGO_SCHEMA.to_string(),
        name: name.to_string(),
        modality: match mode {
            MirnaMode::Mimic => OligoModality::MirnaMimic,
            MirnaMode::Antagomir => OligoModality::MirnaAntagomir,
        },
        guide_sequence: guide,
        passenger_sequence: passenger,
        modifications,
        target: target.map(str::to_string),
        hairpin_loop: None,
        scores,
        notes: vec![
            note.to_string(),
            "Sequences in DNA notation; replace T with U for RNA notation.".to_string(),
        ],
        release_check: "pending".to_string(),
    })
}

/// Diseña un candidato siRNA (duplex 19–21 nt) a partir de la hebra guía.
pub fn design_sirna(
    name: &str,
    guide_raw: &str,
    target: Option<&str>,
) -> Result<OligoCandidate, SeqError> {
    let guide = sanitize_dna(guide_raw);
    if !(19..=21).contains(&guide.len()) {
        return Err(SeqError::InvalidArg(format!(
            "siRNA guide length {} nt outside 19..21",
            guide.len()
        )));
    }
    Ok(OligoCandidate {
        schema: OLIGO_SCHEMA.to_string(),
        name: name.to_string(),
        modality: OligoModality::Sirna,
        passenger_sequence: reverse_complement(&guide),
        modifications: Vec::new(),
        target: target.map(str::to_string),
        hairpin_loop: None,
        scores: CandidateScores::from_sequence(&guide),
        notes: vec![
            "Computational duplex descriptor; seed 2-8 audit available via `audit_offtarget`."
                .to_string(),
            "Sequences in DNA notation; replace T with U for RNA notation.".to_string(),
        ],
        guide_sequence: guide,
        release_check: "pending".to_string(),
    })
}

/// Diseña un candidato ASO gapmer de hebra única (descriptor de química in-silico).
pub fn design_aso(
    name: &str,
    target_raw: &str,
    target: Option<&str>,
) -> Result<OligoCandidate, SeqError> {
    let oligo = sanitize_dna(target_raw);
    if !(16..=24).contains(&oligo.len()) {
        return Err(SeqError::InvalidArg(format!(
            "ASO length {} nt outside 16..24",
            oligo.len()
        )));
    }
    let scores = CandidateScores::from_sequence(&oligo);
    Ok(OligoCandidate {
        schema: OLIGO_SCHEMA.to_string(),
        name: name.to_string(),
        modality: OligoModality::Aso,
        guide_sequence: oligo,
        passenger_sequence: String::new(),
        modifications: vec![
            "2'-O-methoxyethyl wings".to_string(),
            "phosphorothioate backbone".to_string(),
        ],
        target: target.map(str::to_string),
        hairpin_loop: None,
        scores,
        notes: vec![
            "Gapmer descriptor; wing/gap lengths are not optimized here.".to_string(),
            "No RNase H recruitment, uptake, toxicity or potency is asserted.".to_string(),
            "Sequences in DNA notation; chemistry is recorded as descriptors only.".to_string(),
        ],
        release_check: "pending".to_string(),
    })
}

/// Convierte un siRNA en descriptor de hairpin shRNA con loop validado.
pub fn design_shrna(
    name: &str,
    guide_raw: &str,
    loop_raw: &str,
) -> Result<OligoCandidate, SeqError> {
    let guide = sanitize_dna(guide_raw);
    if !(19..=23).contains(&guide.len()) {
        return Err(SeqError::InvalidArg(format!(
            "shRNA arm length {} nt outside 19..23",
            guide.len()
        )));
    }
    let loop_seq = sanitize_dna(loop_raw);
    if !(5..=9).contains(&loop_seq.len()) {
        return Err(SeqError::InvalidArg(format!(
            "shRNA loop length {} nt outside 5..9",
            loop_seq.len()
        )));
    }
    let antisense = reverse_complement(&guide);
    let hairpin = format!("{guide}{loop_seq}{antisense}");
    let mut candidate = OligoCandidate {
        schema: OLIGO_SCHEMA.to_string(),
        name: name.to_string(),
        modality: OligoModality::Shrna,
        guide_sequence: hairpin,
        passenger_sequence: antisense,
        modifications: Vec::new(),
        target: None,
        hairpin_loop: Some(loop_seq.clone()),
        scores: CandidateScores::from_sequence(&guide),
        notes: vec![
            format!(
                "Hairpin descriptor: sense {}-nt arm / {}-nt loop / antisense arm.",
                guide.len(),
                loop_seq.len()
            ),
            "No secondary-structure free energy or knockdown efficacy is asserted.".to_string(),
        ],
        release_check: "pending".to_string(),
    };
    candidate.scores.length_nt = guide.len();
    Ok(candidate)
}

fn guide_score(guide: &GuideCandidate) -> f64 {
    let gc_penalty = (guide.gc_pct - 50.0).abs() / 50.0;
    let homo_penalty = guide.max_homopolymer.saturating_sub(3) as f64 * 0.15;
    let poly_penalty = guide.poly_t_run.saturating_sub(3) as f64 * 0.20;
    (1.0 - gc_penalty - homo_penalty - poly_penalty).clamp(0.0, 1.0)
}

fn scan_strand(seq: &str, nuclease: Nuclease, strand: Strand) -> Vec<GuideCandidate> {
    let bytes = seq.as_bytes();
    let pam_len = match nuclease {
        Nuclease::SpCas9 => 3,
        Nuclease::Cas12a => 4,
    };
    let mut out = Vec::new();
    for (i, window) in bytes.windows(pam_len).enumerate() {
        let (spacer, pam, start, end) = match nuclease {
            Nuclease::SpCas9 if i >= 20 && window[1] == b'G' && window[2] == b'G' => {
                (&seq[i - 20..i], &seq[i..i + 3], i - 19, i)
            }
            Nuclease::Cas12a
                if i + 4 + 23 <= seq.len()
                    && window[0] == b'T'
                    && window[1] == b'T'
                    && window[2] == b'T'
                    && matches!(window[3], b'A' | b'C' | b'G') =>
            {
                (&seq[i + 4..i + 27], &seq[i..i + 4], i + 5, i + 27)
            }
            _ => continue,
        };
        let mut guide = GuideCandidate {
            schema: GUIDE_SCHEMA.to_string(),
            name: String::new(),
            nuclease,
            pam_pattern: nuclease.pam_pattern().to_string(),
            pam: pam.to_string(),
            spacer: spacer.to_string(),
            strand,
            target_start_1based: start,
            target_end_1based: end,
            gc_pct: gc_pct(spacer),
            max_homopolymer: max_homopolymer(spacer),
            poly_t_run: max_run_of(spacer, b'T'),
            design_score: 0.0,
            off_target_hits: 0,
            release_check: "pending".to_string(),
        };
        guide.design_score = guide_score(&guide);
        out.push(guide);
    }
    out
}

/// Escanea PAM en ambas hebras de un genoma/plantilla aportado por el usuario.
pub fn design_guide(
    name: &str,
    template_raw: &str,
    nuclease: Nuclease,
    max_guides: usize,
) -> Result<Vec<GuideCandidate>, SeqError> {
    let template = sanitize_dna(template_raw);
    if template.len() < 30 {
        return Err(SeqError::InvalidArg(
            "template must be at least 30 nt for guide scanning".to_string(),
        ));
    }
    let mut forward = scan_strand(&template, nuclease, Strand::Forward);
    let reverse_template = reverse_complement(&template);
    let mut reverse = scan_strand(&reverse_template, nuclease, Strand::Reverse);
    for guide in &mut reverse {
        let start = template.len() - guide.target_end_1based + 1;
        let end = template.len() - guide.target_start_1based + 1;
        guide.target_start_1based = start;
        guide.target_end_1based = end;
    }
    forward.append(&mut reverse);
    forward.sort_by(|a, b| {
        b.design_score
            .total_cmp(&a.design_score)
            .then_with(|| a.target_start_1based.cmp(&b.target_start_1based))
            .then_with(|| a.strand.as_str().cmp(b.strand.as_str()))
    });
    forward.truncate(max_guides);
    for (idx, guide) in forward.iter_mut().enumerate() {
        guide.name = format!("{name}_{}_{}", nuclease.as_str(), idx + 1);
    }
    Ok(forward)
}

/// Descriptor in-silico de pegRNA: spacer + PBS + RT-template. Sin eficiencia declarada.
pub fn design_pegrna(
    name: &str,
    spacer_raw: &str,
    pbs_raw: &str,
    rt_template_raw: &str,
    nuclease: Nuclease,
) -> Result<PegRnaCandidate, SeqError> {
    let spacer = sanitize_dna(spacer_raw);
    let pbs = sanitize_dna(pbs_raw);
    let rt_template = sanitize_dna(rt_template_raw);
    if !(18..=24).contains(&spacer.len()) {
        return Err(SeqError::InvalidArg(format!(
            "pegRNA spacer length {} nt outside 18..24",
            spacer.len()
        )));
    }
    if !(8..=20).contains(&pbs.len()) {
        return Err(SeqError::InvalidArg(format!(
            "pegRNA PBS length {} nt outside 8..20",
            pbs.len()
        )));
    }
    if !(8..=40).contains(&rt_template.len()) {
        return Err(SeqError::InvalidArg(format!(
            "pegRNA RT-template length {} nt outside 8..40",
            rt_template.len()
        )));
    }
    let total_nt = spacer.len() + pbs.len() + rt_template.len();
    Ok(PegRnaCandidate {
        schema: PEGRNA_SCHEMA.to_string(),
        name: name.to_string(),
        nuclease,
        spacer,
        pbs,
        rt_template,
        total_nt,
        release_check: "pending".to_string(),
    })
}

fn pam_matches(scan: &[u8], pos: usize, window_len: usize, nuclease: Nuclease) -> bool {
    match nuclease {
        Nuclease::SpCas9 => {
            let pam_start = pos + window_len;
            pam_start + 3 <= scan.len()
                && scan[pam_start + 1] == b'G'
                && scan[pam_start + 2] == b'G'
        }
        Nuclease::Cas12a => {
            pos >= 4
                && scan[pos - 4] == b'T'
                && scan[pos - 3] == b'T'
                && scan[pos - 2] == b'T'
                && matches!(scan[pos - 1], b'A' | b'C' | b'G')
        }
    }
}

/// Escaneo local de off-target sobre FASTA del usuario. Nunca consulta bases de datos externas.
pub fn audit_offtarget(
    query_raw: &str,
    fasta_text: &str,
    seed_start_0based: usize,
    seed_end_0based: usize,
    max_mismatches: usize,
    pam_filter: Option<Nuclease>,
) -> Result<OfftargetAudit, SeqError> {
    let query = sanitize_dna(query_raw);
    if query.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    if seed_start_0based >= seed_end_0based || seed_end_0based > query.len() {
        return Err(SeqError::InvalidArg(format!(
            "seed interval {seed_start_0based}..{seed_end_0based} invalid for query length {}",
            query.len()
        )));
    }
    let records = parse_fasta_records(fasta_text, false)?;
    let mut hits = Vec::new();
    let mut truncated = false;
    let query_bytes = query.as_bytes();
    let seed = &query_bytes[seed_start_0based..seed_end_0based];

    for record in &records {
        let dna = sanitize_dna(&record.sequence);
        if dna.len() < query.len() {
            continue;
        }
        let reverse = reverse_complement(&dna);
        for (strand, scan) in [
            (Strand::Forward, dna.as_str()),
            (Strand::Reverse, reverse.as_str()),
        ] {
            let bytes = scan.as_bytes();
            for pos in 0..=bytes.len() - query.len() {
                let window = &bytes[pos..pos + query.len()];
                if &window[seed_start_0based..seed_end_0based] != seed {
                    continue;
                }
                let mismatches = query_bytes
                    .iter()
                    .zip(window.iter())
                    .filter(|(a, b)| a != b)
                    .count();
                if mismatches > max_mismatches {
                    continue;
                }
                if let Some(nuclease) = pam_filter
                    && !pam_matches(bytes, pos, query.len(), nuclease)
                {
                    continue;
                }
                let position_1based = match strand {
                    Strand::Forward => pos + 1,
                    Strand::Reverse => dna.len() - pos - query.len() + 1,
                };
                hits.push(OfftargetHit {
                    record_id: record.id.replace('|', "/"),
                    position_1based,
                    strand,
                    mismatches,
                    sequence: std::str::from_utf8(window).unwrap_or("").to_string(),
                });
                if hits.len() >= MAX_HITS {
                    truncated = true;
                    break;
                }
            }
            if truncated {
                break;
            }
        }
        if truncated {
            break;
        }
    }

    Ok(OfftargetAudit {
        schema: OFFTARGET_SCHEMA.to_string(),
        query,
        records_scanned: records.len(),
        seed_start_0based,
        seed_end_0based,
        max_mismatches,
        pam_filter: pam_filter.map_or_else(|| "none".to_string(), |n| n.pam_pattern().to_string()),
        hits,
        hits_truncated: truncated,
        release_check: "pending".to_string(),
    })
}

/// Asigna el número de hits locales a un candidato ya diseñado.
pub fn attach_offtarget_count(candidate: &mut OligoCandidate, audit: &OfftargetAudit) {
    candidate.scores.seed_offtarget_hits = audit.hits.len();
    candidate.notes.push(format!(
        "Local seed audit: {} hit(s) in {} user-supplied record(s); no external database queried.",
        audit.hits.len(),
        audit.records_scanned
    ));
}

/// Asigna el número de hits locales a una guía ya diseñada.
pub fn attach_guide_offtarget_count(guide: &mut GuideCandidate, audit: &OfftargetAudit) {
    guide.off_target_hits = audit.hits.len();
}

#[must_use]
pub fn render_oligo_markdown(candidate: &OligoCandidate) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# SeqCraft Oligo Candidate: {}\n", candidate.name);
    let _ = writeln!(
        md,
        "Schema `{}` · modality `{}` · release `{}`\n",
        candidate.schema,
        candidate.modality.as_str(),
        candidate.release_check
    );
    let _ = writeln!(
        md,
        "Guide (5′→3′): `{}`\nPassenger (5′→3′): `{}`",
        candidate.guide_sequence, candidate.passenger_sequence
    );
    if let Some(loop_seq) = &candidate.hairpin_loop {
        let _ = writeln!(md, "Hairpin loop: `{loop_seq}`");
    }
    if let Some(target) = &candidate.target {
        let _ = writeln!(md, "Target label (user-supplied): `{target}`");
    }
    let _ = writeln!(
        md,
        "\n| Length | GC% | Max homopolymer | Poly-T | Self-comp. | Seed hits |\n|---:|---:|---:|---:|---:|---:|\n| {} | {:.1} | {} | {} | {} | {} |",
        candidate.scores.length_nt,
        candidate.scores.gc_pct,
        candidate.scores.max_homopolymer,
        candidate.scores.poly_t_run,
        candidate.scores.self_complementarity_nt,
        candidate.scores.seed_offtarget_hits
    );
    if !candidate.modifications.is_empty() {
        let _ = writeln!(
            md,
            "\nModification descriptors: {}",
            candidate.modifications.join(", ")
        );
    }
    md.push_str("\n## Notas\n\n");
    for note in &candidate.notes {
        let _ = writeln!(md, "- {note}");
    }
    md.push_str("\n> Computational design only. No biological activity, potency or synthesis success is asserted.\n");
    md
}

#[must_use]
pub fn render_guides_markdown(guides: &[GuideCandidate]) -> String {
    let mut md = String::new();
    md.push_str("# SeqCraft CRISPR Guide Candidates\n\n");
    md.push_str("| Name | Nuclease | PAM | Strand | Start | End | Spacer (5′→3′) | GC% | Score | Off-target |\n");
    md.push_str("|---|---|---|---|---:|---:|---|---:|---:|---:|\n");
    for guide in guides {
        let _ = writeln!(
            md,
            "| `{}` | {} | `{}` | {} | {} | {} | `{}` | {:.1} | {:.3} | {} |",
            guide.name,
            guide.nuclease.as_str(),
            guide.pam,
            guide.strand.as_str(),
            guide.target_start_1based,
            guide.target_end_1based,
            guide.spacer,
            guide.gc_pct,
            guide.design_score,
            guide.off_target_hits
        );
    }
    md.push_str("\n> PAM scan over the supplied template. Off-target column is 0 unless a local FASTA audit was run; no cleavage efficiency is asserted.\n");
    md
}

#[must_use]
pub fn render_pegrna_markdown(peg: &PegRnaCandidate) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# SeqCraft pegRNA Candidate: {}\n", peg.name);
    let _ = writeln!(
        md,
        "Schema `{}` · nuclease `{}` · total {} nt · release `{}`\n",
        peg.schema,
        peg.nuclease.as_str(),
        peg.total_nt,
        peg.release_check
    );
    let _ = writeln!(md, "- Spacer: `{}`", peg.spacer);
    let _ = writeln!(md, "- PBS: `{}`", peg.pbs);
    let _ = writeln!(md, "- RT-template: `{}`", peg.rt_template);
    md.push_str("\n> Structural descriptor only. No editing outcome, efficiency or product purity is asserted.\n");
    md
}

#[must_use]
pub fn render_offtarget_markdown(audit: &OfftargetAudit) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# SeqCraft Local Off-target Audit\n");
    let _ = writeln!(
        md,
        "Query `{}` · seed {}-{} (0-based) · max mismatches {} · PAM `{}`\n",
        audit.query,
        audit.seed_start_0based,
        audit.seed_end_0based,
        audit.max_mismatches,
        audit.pam_filter
    );
    let _ = writeln!(
        md,
        "Records scanned: {} · hits: {}",
        audit.records_scanned,
        audit.hits.len()
    );
    if !audit.hits.is_empty() {
        md.push_str("\n| Record | Position (1-based) | Strand | Mismatches | Window |\n|---|---:|---|---:|---|\n");
        for hit in &audit.hits {
            let _ = writeln!(
                md,
                "| `{}` | {} | {} | {} | `{}` |",
                hit.record_id,
                hit.position_1based,
                hit.strand.as_str(),
                hit.mismatches,
                hit.sequence
            );
        }
    }
    if audit.hits_truncated {
        md.push_str(&format!(
            "\n> Hits truncated at {MAX_HITS}; this is not an exhaustive result.\n"
        ));
    }
    md.push_str("\n> Local scan over user-supplied FASTA only. No genome/transcriptome database was queried; zero hits does not prove absence of off-targets.\n");
    md
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn designs_mirna_shrna_and_sirna_candidates() -> Result<(), SeqError> {
        let mature = "UAGCAGCACGUAAAUAUUGG";
        let mimic = design_mirna("mir21", mature, MirnaMode::Mimic, Some("MIR21"))?;
        assert_eq!(mimic.schema, OLIGO_SCHEMA);
        assert_eq!(mimic.modality, OligoModality::MirnaMimic);
        assert_eq!(mimic.guide_sequence.len(), 20);
        assert_eq!(
            mimic.passenger_sequence,
            reverse_complement(&mimic.guide_sequence)
        );

        let antagomir = design_mirna("mir21i", mature, MirnaMode::Antagomir, None)?;
        assert_eq!(antagomir.modality, OligoModality::MirnaAntagomir);
        assert_eq!(antagomir.modifications.len(), 2);

        let sirna = design_sirna("sirna_demo", mature, None)?;
        assert_eq!(sirna.modality, OligoModality::Sirna);
        assert!(render_oligo_markdown(&sirna).contains("Computational design only"));

        let shrna = design_shrna("sh_demo", mature, "TTCGAAT")?;
        assert_eq!(shrna.hairpin_loop.as_deref(), Some("TTCGAAT"));
        assert_eq!(shrna.guide_sequence.len(), 20 + 7 + 20);

        let aso = design_aso("aso_demo", "ACGTACGTACGTACGTACGT", None)?;
        assert_eq!(aso.modality, OligoModality::Aso);
        assert_eq!(aso.modifications.len(), 2);
        assert!(aso.passenger_sequence.is_empty());
        assert_eq!(OligoModality::parse("gapmer")?, OligoModality::Aso);
        Ok(())
    }

    #[test]
    fn rejects_invalid_arms_and_loops() {
        assert!(design_sirna("bad", "ACGT", None).is_err());
        assert!(design_shrna("bad", "UAGCAGCACGUAAAUAUUGG", "AAAA").is_err());
        assert!(design_mirna("bad", "ACGT", MirnaMode::Mimic, None).is_err());
    }

    #[test]
    fn scans_both_strands_for_pam_and_ranks_guides() -> Result<(), SeqError> {
        let template = "ACGTACGTACGTACGTACGTACGGTTAACCGGTACCGTACGTACGTACGTACGTAAA";
        let guides = design_guide("demo", template, Nuclease::SpCas9, 8)?;
        assert!(!guides.is_empty());
        assert!(guides.iter().all(|g| g.spacer.len() == 20));
        assert!(guides.iter().all(|g| g.pam.ends_with("GG")));
        assert!(guides.iter().any(|g| g.strand == Strand::Reverse));
        assert!(render_guides_markdown(&guides).contains("CRISPR Guide Candidates"));

        let cas12 = design_guide(
            "demo",
            "TTTAACGTACGTACGTACGTACGTACGTACGTACGTACGT",
            Nuclease::Cas12a,
            4,
        )?;
        assert!(!cas12.is_empty());
        assert!(cas12.iter().all(|g| g.spacer.len() == 23));
        assert!(cas12.iter().all(|g| g.pam.starts_with("TTT")));
        Ok(())
    }

    #[test]
    fn audits_seed_hits_on_user_fasta_only() -> Result<(), SeqError> {
        let fasta = ">dna1\nACGTACGTACGTACGTACGT\n>dna2\nTTTTTTTTTTTTTTTTTTTT\n";
        let audit = audit_offtarget("ACGTACGTACGTACGTACGT", fasta, 0, 8, 0, None)?;
        assert_eq!(audit.records_scanned, 2);
        assert!(audit.hits.iter().any(|h| h.record_id == "dna1"));
        assert!(!audit.hits.iter().any(|h| h.record_id == "dna2"));
        assert!(render_offtarget_markdown(&audit).contains("No genome/transcriptome database"));
        Ok(())
    }

    #[test]
    fn pam_filter_limits_local_hits() -> Result<(), SeqError> {
        let fasta = ">pam_hit\nACGTACGTACGTACGTACGT TGG\n".replace(' ', "");
        let query = "ACGTACGTACGTACGTACGT";
        let filtered = audit_offtarget(query, &fasta, 0, 8, 0, Some(Nuclease::SpCas9))?;
        assert_eq!(filtered.pam_filter, "NGG");
        assert!(filtered.hits.iter().any(|h| h.record_id == "pam_hit"));
        let unfiltered = audit_offtarget(query, &fasta, 0, 8, 0, None)?;
        assert!(unfiltered.hits.iter().any(|h| h.record_id == "pam_hit"));
        Ok(())
    }

    #[test]
    fn designs_pegrna_descriptor() -> Result<(), SeqError> {
        let peg = design_pegrna(
            "peg_demo",
            "ACGTACGTACGTACGTACGT",
            "ACGTACGTAC",
            "ACGTACGTACGTACGT",
            Nuclease::SpCas9,
        )?;
        assert_eq!(peg.schema, PEGRNA_SCHEMA);
        assert_eq!(peg.total_nt, 20 + 10 + 16);
        assert!(render_pegrna_markdown(&peg).contains("RT-template"));
        Ok(())
    }
}
