#![forbid(unsafe_code)]

//! `seq-fetch` — capa L2 de SeqCraft: adaptadores de NCBI/UniProt/Ensembl **bajo demanda explícita**.
//!
//! No hay red en arranque, telemetría ni descarga automática. El llamador debe
//! activar `allow_network` o `fetch_external_record(..., true)`; si solo quiere
//! reproducibilidad, puede pasar un payload local a `parse_payload`. Cada
//! resultado es un IR con procedencia (endpoint, hash SHA-256 del payload y
//! marca de tiempo unix) y `release_check: "pending"`.

use std::fmt::Write as _;
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use reqwest::blocking::Client;
use seq_core::{MAX_SEQ_LEN, SeqError, parse_fasta_records, sanitize_dna, sanitize_protein};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

/// IR de procedencia de un registro externo (`seqcraft.external-record.v1`).
pub const EXTERNAL_RECORD_SCHEMA: &str = "seqcraft.external-record.v1";

const NETWORK_DISABLED: &str =
    "network disabled: pass --allow-network (CLI) or allow_network: true (MCP)";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExternalSource {
    NcbiNuccore,
    UniProt,
    Ensembl,
}

impl ExternalSource {
    pub fn parse(raw: &str) -> Result<Self, SeqError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "ncbi" | "ncbi_nuccore" | "ncbi-nuccore" => Ok(Self::NcbiNuccore),
            "uniprot" | "uniprotkb" => Ok(Self::UniProt),
            "ensembl" => Ok(Self::Ensembl),
            other => Err(SeqError::InvalidArg(format!(
                "unsupported external source '{other}' (use ncbi, uniprot or ensembl)"
            ))),
        }
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NcbiNuccore => "ncbi",
            Self::UniProt => "uniprot",
            Self::Ensembl => "ensembl",
        }
    }

    #[must_use]
    pub fn molecule(self) -> &'static str {
        match self {
            Self::UniProt => "protein",
            Self::NcbiNuccore | Self::Ensembl => "dna",
        }
    }

    /// Endpoint HTTPS publicado por el proveedor; el acceso solo ocurre si el llamador lo habilita.
    pub fn endpoint(self, accession: &str) -> Result<String, SeqError> {
        let acc = validate_accession(accession)?;
        Ok(match self {
            Self::NcbiNuccore => format!(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
            ),
            Self::UniProt => format!("https://rest.uniprot.org/uniprotkb/{acc}.fasta"),
            Self::Ensembl => {
                format!("https://rest.ensembl.org/sequence/id/{acc}?content-type=text/plain")
            }
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExternalRecord {
    pub schema: String,
    pub source: String,
    pub accession: String,
    pub source_record_id: String,
    pub molecule: String,
    pub sequence: String,
    pub source_format: String,
    pub endpoint: String,
    pub network_used: bool,
    pub fetched_unix_s: u64,
    pub content_sha256: String,
    pub notes: Vec<String>,
    pub release_check: String,
}

fn validate_accession(raw: &str) -> Result<&str, SeqError> {
    let acc = raw.trim();
    if acc.is_empty()
        || acc.len() > 128
        || !acc
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'|'))
    {
        return Err(SeqError::InvalidArg(format!(
            "unsafe accession '{raw}': use only ASCII letters, digits, '-', '_', '.' or '|'"
        )));
    }
    Ok(acc)
}

fn sha256_hex(text: &str) -> String {
    let digest = Sha256::digest(text.as_bytes());
    let mut out = String::with_capacity(64);
    for byte in digest {
        let _ = write!(out, "{byte:02x}");
    }
    out
}

fn now_unix_s() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs()
}

fn first_fasta_record(text: &str) -> Result<(String, String), SeqError> {
    let records = parse_fasta_records(text, false)?;
    let first = records.first().ok_or(SeqError::EmptyInput)?;
    Ok((first.id.clone(), first.sequence.clone()))
}

fn build_record(
    source: ExternalSource,
    accession: &str,
    text: &str,
    network_used: bool,
    fetched_unix_s: u64,
) -> Result<ExternalRecord, SeqError> {
    let acc = validate_accession(accession)?;
    let endpoint = source.endpoint(acc)?;
    let (source_record_id, raw_sequence, source_format) = match source {
        ExternalSource::NcbiNuccore | ExternalSource::UniProt => {
            let (id, seq) = first_fasta_record(text)?;
            (id, seq, "fasta")
        }
        ExternalSource::Ensembl => {
            let trimmed = text.trim();
            if trimmed.starts_with('>') {
                let (id, seq) = first_fasta_record(trimmed)?;
                (id, seq, "fasta")
            } else {
                (acc.to_string(), trimmed.to_string(), "raw")
            }
        }
    };
    let sequence = match source {
        ExternalSource::UniProt => sanitize_protein(&raw_sequence, false),
        ExternalSource::NcbiNuccore | ExternalSource::Ensembl => sanitize_dna(&raw_sequence),
    };
    if sequence.is_empty() {
        return Err(SeqError::EmptyInput);
    }
    if sequence.len() > MAX_SEQ_LEN {
        return Err(SeqError::TooLong(sequence.len()));
    }

    let source_record_id = if source_record_id.trim().is_empty() {
        acc.to_string()
    } else {
        source_record_id
    };
    let mut notes = vec![
        "Sequence captured from an external payload; no functional annotation or experimental validation is asserted."
            .to_string(),
    ];
    if network_used {
        notes.push(
            "Network access happened only because the caller explicitly enabled it; no startup or background request was made."
                .to_string(),
        );
    } else {
        notes.push(
            "Parsed from a user-supplied local payload; no network access was performed."
                .to_string(),
        );
    }

    Ok(ExternalRecord {
        schema: EXTERNAL_RECORD_SCHEMA.to_string(),
        source: source.as_str().to_string(),
        accession: acc.to_string(),
        source_record_id,
        molecule: source.molecule().to_string(),
        sequence,
        source_format: source_format.to_string(),
        endpoint,
        network_used,
        fetched_unix_s,
        content_sha256: sha256_hex(text),
        notes,
        release_check: "pending".to_string(),
    })
}

/// Parsea un payload local sin abrir red. Útil para reproducir una respuesta guardada.
pub fn parse_payload(
    source: ExternalSource,
    accession: &str,
    text: &str,
) -> Result<ExternalRecord, SeqError> {
    build_record(source, accession, text, false, 0)
}

/// Consulta un proveedor **solo** si `allow_network` es `true`.
pub fn fetch_external_record(
    source: ExternalSource,
    accession: &str,
    allow_network: bool,
) -> Result<ExternalRecord, SeqError> {
    if !allow_network {
        return Err(SeqError::InvalidArg(NETWORK_DISABLED.to_string()));
    }
    let acc = validate_accession(accession)?;
    let endpoint = source.endpoint(acc)?;
    let client = Client::builder()
        .timeout(Duration::from_secs(15))
        .build()
        .map_err(|e| SeqError::InvalidArg(format!("HTTP client error: {e}")))?;
    let response = client
        .get(&endpoint)
        .send()
        .map_err(|e| SeqError::InvalidArg(format!("HTTP request failed: {e}")))?;
    if !response.status().is_success() {
        return Err(SeqError::InvalidArg(format!(
            "HTTP {} from {}",
            response.status().as_u16(),
            source.as_str()
        )));
    }
    let text = response
        .text()
        .map_err(|e| SeqError::InvalidArg(format!("HTTP body error: {e}")))?;
    build_record(source, acc, &text, true, now_unix_s())
}

#[must_use]
pub fn render_external_markdown(record: &ExternalRecord) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# SeqCraft External Record: {}\n", record.accession);
    let _ = writeln!(
        md,
        "Schema `{}` · release `{}` · network `{}`\n",
        record.schema,
        record.release_check,
        if record.network_used {
            "on_demand_explicit"
        } else {
            "not_used"
        }
    );
    let _ = writeln!(
        md,
        "| Source | Record ID | Molecule | Format | Length | SHA-256 |\n|---|---|---|---|---:|---|\n| {} | `{}` | {} | {} | {} | `{}` |",
        record.source,
        record.source_record_id,
        record.molecule,
        record.source_format,
        record.sequence.len(),
        record.content_sha256
    );
    let _ = writeln!(md, "\nEndpoint: `{}`", record.endpoint);
    if record.network_used {
        let _ = writeln!(md, "Fetched at unix `{}`.", record.fetched_unix_s);
    }
    let _ = writeln!(md, "\nSequence (5′ → 3′): `{}`", record.sequence);
    md.push_str("\n## Procedencia\n\n");
    for note in &record.notes {
        let _ = writeln!(md, "- {note}");
    }
    md.push_str("\n> This is a captured sequence descriptor, not a biological claim. GeneCraft re-applies its own release gate before any downstream assembly.\n");
    md
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_uniprot_fasta_offline_with_provenance() -> Result<(), SeqError> {
        let payload = ">sp|P0DTC2|SPIKE_SARS2 Spike glycoprotein\nACDEFGHIKLMNPQRSTVWY\n";
        let rec = parse_payload(ExternalSource::UniProt, "P0DTC2", payload)?;
        assert_eq!(rec.schema, EXTERNAL_RECORD_SCHEMA);
        assert_eq!(rec.source, "uniprot");
        assert_eq!(rec.molecule, "protein");
        assert_eq!(rec.sequence.len(), 20);
        assert!(!rec.network_used);
        assert_eq!(rec.fetched_unix_s, 0);
        assert_eq!(rec.content_sha256.len(), 64);
        assert!(rec.content_sha256.bytes().all(|b| b.is_ascii_hexdigit()));
        assert!(rec.notes.iter().any(|n| n.contains("no network")));
        assert!(!render_external_markdown(&rec).contains("on_demand_explicit"));
        Ok(())
    }

    #[test]
    fn parses_ncbi_fasta_and_ensembl_raw_payloads() -> Result<(), SeqError> {
        let ncbi = parse_payload(
            ExternalSource::NcbiNuccore,
            "NM_000546",
            ">NM_000546.6 Homo sapiens TP53\nACGTACGTACGT\n",
        )?;
        assert_eq!(ncbi.molecule, "dna");
        assert_eq!(ncbi.source_format, "fasta");
        assert_eq!(ncbi.sequence, "ACGTACGTACGT");

        let ensembl = parse_payload(
            ExternalSource::Ensembl,
            "ENST00000269305",
            " ACGTACGTACGT \n",
        )?;
        assert_eq!(ensembl.molecule, "dna");
        assert_eq!(ensembl.source_format, "raw");
        assert_eq!(ensembl.sequence, "ACGTACGTACGT");
        assert!(ensembl.endpoint.contains("rest.ensembl.org"));
        Ok(())
    }

    #[test]
    fn network_requires_explicit_opt_in() {
        let result = fetch_external_record(ExternalSource::UniProt, "P0DTC2", false);
        assert!(result.is_err());
        if let Err(err) = result {
            assert!(err.to_string().contains("network disabled"));
        }
    }

    #[test]
    fn rejects_unsafe_accession_before_any_request() {
        assert!(ExternalSource::UniProt.endpoint("P0DTC2&db=x").is_err());
        assert!(parse_payload(ExternalSource::UniProt, "", ">x\nACGT\n").is_err());
    }
}
