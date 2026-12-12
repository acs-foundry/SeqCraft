#![forbid(unsafe_code)]

//! `seqcraft-cli` — Headless Sequence, Evolution (MSA/ConSurf/ASR), Comparative Homology Modeling,
//! Molecular Cloning/Codon Optimization, Oligo/Guide Design, Craft Link v1 Handoff & MCP Server CLI.

mod mcp;

use std::path::PathBuf;

use clap::{Parser, Subcommand};
use craftbio_sandbox::{DEFAULT_MAX_FILE_BYTES, PathSandbox};
use craftbio_struct::{parse_structure_auto, write_pdb};
use seq_align::{
    build_msa_and_evolution, paint_consurf_onto_pdb, render_consurf_svg, render_evolution_markdown,
};
use seq_cloning::{
    ExpressionHost, PcrPrimerPair, build_genecraft_handoff, design_cloning_construct,
    design_pcr_primer_pair, optimize_codons, prepare_vendor_order, render_cloning_markdown,
    render_pcr_primer_markdown, render_plasmid_map_svg, render_vendor_order_markdown,
    santa_lucia_tm_c,
};
use seq_core::{analyze_protein_biophysics, parse_fasta_records, render_biophysics_markdown};
use seq_design::{
    MirnaMode, Nuclease, OligoModality, audit_offtarget, design_aso, design_guide, design_mirna,
    design_pegrna, design_shrna, design_sirna, render_guides_markdown, render_offtarget_markdown,
    render_oligo_markdown, render_pegrna_markdown,
};
use seq_fetch::{ExternalSource, fetch_external_record, parse_payload, render_external_markdown};
use seq_homology::{build_homology_model, render_homology_markdown};

#[derive(Parser)]
#[command(
    name = "seqcraft-cli",
    version,
    about = "SeqCraft: Pure-Rust Sequence Biophysics, MSA/ConSurf/ASR, Homology Modeling, Cloning, Oligo/Guide Design, Explicit External Fetch & Handoff (CraftBio Suite)"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Analyze protein biophysics (MW, pI, ε280, GRAVY, soluble expression probability & PTM liabilities).
    Analyze {
        #[arg(long, help = "Raw amino-acid sequence or path to FASTA file")]
        seq: String,
        #[arg(long, default_value = "query")]
        id: String,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Run BLOSUM62 MSA, ConSurf 1-9 evolutionary conservation, PSSM consensus mutations & Ancestral Sequence Reconstruction (ASR).
    Msa {
        #[arg(long, help = "Multi-FASTA input file of homologs")]
        fasta: PathBuf,
        #[arg(
            long,
            help = "Optional template PDB/mmCIF to paint ConSurf 1-9 onto B-factors"
        )]
        map_pdb: Option<PathBuf>,
        #[arg(long, default_value_t = 'A')]
        chain: char,
        #[arg(
            long,
            help = "Output PDB with ConSurf conservation painted onto B-factors"
        )]
        out_pdb: Option<PathBuf>,
        #[arg(long)]
        out_svg: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Build a 3D comparative homology model from target sequence + template PDB/mmCIF with QMEAN QC.
    Homology {
        #[arg(long, help = "Target amino-acid sequence or path to FASTA file")]
        target: String,
        #[arg(long, default_value = "target_model")]
        id: String,
        #[arg(long, help = "Template PDB or mmCIF structure")]
        template: PathBuf,
        #[arg(long, default_value_t = 'A')]
        chain: char,
        #[arg(long)]
        out_pdb: PathBuf,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Codon-optimize a protein sequence for E. coli / HEK293 / CHO / Pichia / Yeast.
    Optimize {
        #[arg(long, help = "Protein amino-acid sequence or path to FASTA file")]
        seq: String,
        #[arg(long, default_value = "cds")]
        id: String,
        #[arg(
            long,
            default_value = "ecoli",
            help = "ecoli | hek293 | cho | pichia | yeast"
        )]
        host: String,
        #[arg(long)]
        out_fasta: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Design complete cloning construct (codon opt + vector + Gibson/Golden Gate/SDM primers + plasmid SVG).
    Clone {
        #[arg(long, help = "Protein amino-acid sequence or path to FASTA file")]
        seq: String,
        #[arg(long, default_value = "Construct")]
        name: String,
        #[arg(
            long,
            default_value = "pet28a",
            help = "pet28a | pet28_sumo | pcdna34 | ppicza"
        )]
        vector: String,
        #[arg(long, help = "Omit the vector default N-terminal tag")]
        no_tag: bool,
        #[arg(long, help = "Comma-separated SDM mutations (e.g. I16E,F4A)")]
        sdm: Option<String>,
        #[arg(long)]
        out_svg: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Compute exact SantaLucia 1998 nearest-neighbor melting temperature (Tm) for a DNA oligo.
    Tm {
        #[arg(long)]
        oligo: String,
    },
    /// Design forward/reverse PCR primers for a 1-based template interval (computational only).
    Primers {
        #[arg(long, help = "Raw DNA sequence or path to a FASTA file")]
        template: String,
        #[arg(long, default_value_t = 1, help = "1-based inclusive amplicon start")]
        start: usize,
        #[arg(long, help = "1-based inclusive amplicon end")]
        end: usize,
        #[arg(long, default_value_t = 60.0, help = "Target annealing Tm in °C")]
        target_tm: f64,
        #[arg(long, default_value = "primer_pair")]
        name: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Build a vendor order descriptor from a primer-pair JSON. No order is placed.
    VendorOrder {
        #[arg(long, help = "Path to a seqcraft.pcr-primer.v1 JSON artifact")]
        primers: PathBuf,
        #[arg(long, default_value = "unspecified", help = "Non-binding vendor hint")]
        vendor_hint: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Build the read-only IR consumed by GeneCraft for in-silico assembly.
    HandoffGenecraft {
        #[arg(long, help = "Path to a seqcraft.pcr-primer.v1 JSON artifact")]
        primers: PathBuf,
        #[arg(long, help = "Insert DNA sequence or path to a FASTA file")]
        insert: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Design an oligo candidate: sirna | aso | mirna_mimic | mirna_antagomir | shrna.
    Oligo {
        #[arg(long, help = "sirna | aso | mirna_mimic | mirna_antagomir | shrna")]
        modality: String,
        #[arg(long, help = "Guide/mature/target sequence or path to a FASTA file")]
        sequence: String,
        #[arg(long, help = "Hairpin loop (5..9 nt), required for shrna")]
        loop_seq: Option<String>,
        #[arg(long, help = "Optional user-supplied target label")]
        target: Option<String>,
        #[arg(long, default_value = "oligo")]
        name: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Scan both strands for CRISPR guide candidates (PAM only; no efficacy claim).
    Guides {
        #[arg(long, help = "Raw DNA template or path to a FASTA file")]
        template: String,
        #[arg(long, default_value = "spcas9", help = "spcas9 | cas12a")]
        nuclease: String,
        #[arg(long, default_value_t = 10, help = "Maximum number of candidates")]
        max: usize,
        #[arg(long, default_value = "guide")]
        name: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Build an in-silico pegRNA descriptor: spacer + PBS + RT-template.
    #[command(name = "pegrna")]
    PegRna {
        #[arg(long, help = "Guide spacer (18..24 nt)")]
        spacer: String,
        #[arg(long, help = "Primer binding site (8..20 nt)")]
        pbs: String,
        #[arg(long, help = "RT template (8..40 nt)")]
        rt_template: String,
        #[arg(long, default_value = "spcas9", help = "spcas9 | cas12a")]
        nuclease: String,
        #[arg(long, default_value = "pegrna")]
        name: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Local off-target audit over a user-supplied FASTA; no external database is queried.
    Offtarget {
        #[arg(long, help = "Query sequence or path to a FASTA file")]
        query: String,
        #[arg(long, help = "Multi-FASTA file to scan locally")]
        fasta: PathBuf,
        #[arg(long, default_value_t = 2, help = "Seed start, 0-based inclusive")]
        seed_start: usize,
        #[arg(long, default_value_t = 8, help = "Seed end, 0-based exclusive")]
        seed_end: usize,
        #[arg(
            long,
            default_value_t = 0,
            help = "Maximum mismatches over the whole query"
        )]
        max_mismatches: usize,
        #[arg(long, default_value = "none", help = "none | spcas9 | cas12a")]
        pam_filter: String,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Fetch a public record from NCBI/UniProt/Ensembl only with explicit opt-in.
    Fetch {
        #[arg(long, help = "ncbi | uniprot | ensembl")]
        source: String,
        #[arg(
            long,
            help = "Public accession (letters, digits, '-', '_', '.' or '|')"
        )]
        accession: String,
        #[arg(long, help = "Explicit opt-in: allow one HTTPS request for this call")]
        allow_network: bool,
        #[arg(long, help = "Parse a saved payload instead of opening the network")]
        payload_file: Option<PathBuf>,
        #[arg(long)]
        out_json: Option<PathBuf>,
        #[arg(long)]
        out_md: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Query CraftBio KB Layer 1/2 overlays for species/ortholog & isoform guidance prior to siRNA/ASO/CRISPR design.
    KbTarget {
        /// Target HGNC/UniProt symbol (e.g. `STAT3`, `JAK2`, `SLC22A6`).
        #[arg(long)]
        symbol: String,
        /// Optional `BiologicalContext v2` JSON file (falls back to active suite session if omitted).
        #[arg(long)]
        context_json: Option<PathBuf>,
        /// Optional `.kbpack.zip` overlay path(s); defaults to `$CRAFT_DATA_DIR/knowledge/overlays/`.
        #[arg(long)]
        kb_overlay: Vec<PathBuf>,
    },
    /// Start the hardened SeqCraft MCP server over stdio (`storytold/craft-mcp-server`).
    /// Sandbox roots: `--read-root`/`--write-root`, then SEQCRAFT_READ_ROOT/SEQCRAFT_WRITE_ROOT,
    /// then SEQCRAFT_SANDBOX_ROOT, then `--workspace` (default `.`).
    Mcp {
        #[arg(long)]
        workspace: Option<PathBuf>,
        #[arg(long)]
        read_root: Option<PathBuf>,
        #[arg(long)]
        write_root: Option<PathBuf>,
    },
}

fn load_seq_or_fasta(input: &str) -> Result<(String, String), String> {
    let p = PathBuf::from(input);
    if p.is_file() {
        let raw = std::fs::read_to_string(&p).map_err(|e| e.to_string())?;
        let recs = parse_fasta_records(&raw, false).map_err(|e| e.to_string())?;
        Ok((recs[0].id.clone(), recs[0].sequence.clone()))
    } else {
        Ok(("query".to_string(), input.to_string()))
    }
}

fn load_primer_pair(path: &PathBuf) -> Result<PcrPrimerPair, String> {
    let raw = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    serde_json::from_str(&raw).map_err(|e| e.to_string())
}

fn load_dna_or_fasta(input: &str) -> Result<(String, String), String> {
    let path = PathBuf::from(input);
    if path.is_file() {
        let raw = std::fs::read_to_string(&path).map_err(|e| e.to_string())?;
        let records = parse_fasta_records(&raw, false).map_err(|e| e.to_string())?;
        let first = records
            .first()
            .ok_or_else(|| format!("no FASTA record in {}", path.display()))?;
        Ok((first.id.clone(), first.sequence.clone()))
    } else {
        Ok(("query".to_string(), input.to_string()))
    }
}

fn run() -> Result<(), String> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Analyze {
            seq,
            id,
            out_md,
            json,
        } => {
            let (fid, raw_seq) = load_seq_or_fasta(&seq)?;
            let use_id = if id == "query" { fid } else { id };
            let rep = analyze_protein_biophysics(&use_id, &raw_seq).map_err(|e| e.to_string())?;
            let md = render_biophysics_markdown(&rep);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::Msa {
            fasta,
            map_pdb,
            chain,
            out_pdb,
            out_svg,
            out_md,
            out_json,
            json,
        } => {
            let raw = std::fs::read_to_string(&fasta).map_err(|e| e.to_string())?;
            let recs = parse_fasta_records(&raw, false).map_err(|e| e.to_string())?;
            let evo = build_msa_and_evolution(&recs).map_err(|e| e.to_string())?;
            if let (Some(pdb_in), Some(pdb_out)) = (map_pdb, out_pdb) {
                let raw_pdb = std::fs::read_to_string(&pdb_in).map_err(|e| e.to_string())?;
                let pid = pdb_in
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("template");
                let mut mol = parse_structure_auto(pid, &raw_pdb).map_err(|e| e.to_string())?;
                let mapped =
                    paint_consurf_onto_pdb(&mut mol, chain, &evo).map_err(|e| e.to_string())?;
                std::fs::write(&pdb_out, write_pdb(&mol)).map_err(|e| e.to_string())?;
                if !json {
                    eprintln!(
                        "Painted ConSurf 1-9 onto {mapped} residues of chain {chain} -> {}",
                        pdb_out.display()
                    );
                }
            }
            if let Some(sp) = out_svg {
                std::fs::write(&sp, render_consurf_svg(&evo)).map_err(|e| e.to_string())?;
            }
            let md = render_evolution_markdown(&evo);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&evo).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&evo).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::Homology {
            target,
            id,
            template,
            chain,
            out_pdb,
            out_md,
            out_json,
            json,
        } => {
            let (fid, tgt_seq) = load_seq_or_fasta(&target)?;
            let use_id = if id == "target_model" && fid != "query" {
                fid
            } else {
                id
            };
            let tpl_raw = std::fs::read_to_string(&template).map_err(|e| e.to_string())?;
            let tpl_id = template
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("template");
            let tpl_mol = parse_structure_auto(tpl_id, &tpl_raw).map_err(|e| e.to_string())?;
            let rep = build_homology_model(&use_id, &tgt_seq, &tpl_mol, chain)
                .map_err(|e| e.to_string())?;
            std::fs::write(&out_pdb, &rep.model_pdb).map_err(|e| e.to_string())?;
            let md = render_homology_markdown(&rep);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}\nSaved 3D homology model PDB -> {}", out_pdb.display());
            }
        }
        Commands::Optimize {
            seq,
            id,
            host,
            out_fasta,
            json,
        } => {
            let (fid, raw_seq) = load_seq_or_fasta(&seq)?;
            let use_id = if id == "cds" && fid != "query" {
                fid
            } else {
                id
            };
            let h = ExpressionHost::parse_loose(&host);
            let rep = optimize_codons(&use_id, &raw_seq, h, true).map_err(|e| e.to_string())?;
            if let Some(fp) = out_fasta {
                let txt = format!(
                    ">{use_id} host={} cai={:.3} gc={:.1}%\n{}\n",
                    rep.host, rep.cai_0_1, rep.gc_content_pct, rep.dna_sequence
                );
                std::fs::write(&fp, txt).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?
                );
            } else {
                println!(
                    "Optimized '{use_id}' for {}: {} bp | CAI={:.3} | GC={:.1}% | Homopolymer={} | Translation OK={}\n{}",
                    rep.host,
                    rep.dna_length_bp,
                    rep.cai_0_1,
                    rep.gc_content_pct,
                    rep.max_homopolymer_run,
                    rep.translation_verified,
                    rep.dna_sequence
                );
            }
        }
        Commands::Clone {
            seq,
            name,
            vector,
            no_tag,
            sdm,
            out_svg,
            out_md,
            out_json,
            json,
        } => {
            let (_, raw_seq) = load_seq_or_fasta(&seq)?;
            let sdm_list: Vec<String> = sdm.map_or_else(Vec::new, |s| {
                s.split(',')
                    .map(str::trim)
                    .filter(|t| !t.is_empty())
                    .map(String::from)
                    .collect()
            });
            let rep = design_cloning_construct(&name, &raw_seq, &vector, !no_tag, &sdm_list)
                .map_err(|e| e.to_string())?;
            if let Some(sp) = out_svg {
                std::fs::write(&sp, render_plasmid_map_svg(&rep)).map_err(|e| e.to_string())?;
            }
            let md = render_cloning_markdown(&rep);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::Tm { oligo } => {
            println!(
                "SantaLucia 1998 Tm (250 nM, 50 mM Na+): {:.1} °C",
                santa_lucia_tm_c(&oligo)
            );
        }
        Commands::Primers {
            template,
            start,
            end,
            target_tm,
            name,
            out_json,
            out_md,
            json,
        } => {
            let (_, dna) = load_seq_or_fasta(&template)?;
            let pair = design_pcr_primer_pair(&name, &dna, start, end, target_tm)
                .map_err(|e| e.to_string())?;
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&pair).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_pcr_primer_markdown(&pair);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&pair).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::VendorOrder {
            primers,
            vendor_hint,
            out_json,
            out_md,
            json,
        } => {
            let pair = load_primer_pair(&primers)?;
            let order = prepare_vendor_order(&pair, &vendor_hint);
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&order).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_vendor_order_markdown(&order);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&order).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::HandoffGenecraft {
            primers,
            insert,
            out_json,
            json,
        } => {
            let pair = load_primer_pair(&primers)?;
            let (_, dna) = load_seq_or_fasta(&insert)?;
            let handoff = build_genecraft_handoff(&pair, &dna).map_err(|e| e.to_string())?;
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&handoff).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&handoff).map_err(|e| e.to_string())?
                );
            } else {
                println!(
                    "Handoff IR `{}` · {} bp · release_check `{}` · expected_product `{}`",
                    handoff.schema,
                    handoff.amplicon_bp,
                    handoff.release_check,
                    handoff.expected_product
                );
            }
        }
        Commands::Oligo {
            modality,
            sequence,
            loop_seq,
            target,
            name,
            out_json,
            out_md,
            json,
        } => {
            let modality = OligoModality::parse(&modality).map_err(|e| e.to_string())?;
            let (_, seq) = load_dna_or_fasta(&sequence)?;
            let candidate = match modality {
                OligoModality::Sirna => design_sirna(&name, &seq, target.as_deref()),
                OligoModality::Aso => design_aso(&name, &seq, target.as_deref()),
                OligoModality::MirnaMimic => {
                    design_mirna(&name, &seq, MirnaMode::Mimic, target.as_deref())
                }
                OligoModality::MirnaAntagomir => {
                    design_mirna(&name, &seq, MirnaMode::Antagomir, target.as_deref())
                }
                OligoModality::Shrna => {
                    let loop_seq = loop_seq
                        .ok_or_else(|| "shrna requires --loop-seq (5..9 nt)".to_string())?;
                    design_shrna(&name, &seq, &loop_seq)
                }
            }
            .map_err(|e| e.to_string())?;
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&candidate).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_oligo_markdown(&candidate);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&candidate).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::Guides {
            template,
            nuclease,
            max,
            name,
            out_json,
            out_md,
            json,
        } => {
            let nuclease = Nuclease::parse(&nuclease).map_err(|e| e.to_string())?;
            let (_, dna) = load_dna_or_fasta(&template)?;
            let guides = design_guide(&name, &dna, nuclease, max).map_err(|e| e.to_string())?;
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&guides).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_guides_markdown(&guides);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&guides).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::PegRna {
            spacer,
            pbs,
            rt_template,
            nuclease,
            name,
            out_json,
            out_md,
            json,
        } => {
            let nuclease = Nuclease::parse(&nuclease).map_err(|e| e.to_string())?;
            let peg = design_pegrna(&name, &spacer, &pbs, &rt_template, nuclease)
                .map_err(|e| e.to_string())?;
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&peg).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_pegrna_markdown(&peg);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&peg).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::Offtarget {
            query,
            fasta,
            seed_start,
            seed_end,
            max_mismatches,
            pam_filter,
            out_json,
            out_md,
            json,
        } => {
            let (_, dna) = load_dna_or_fasta(&query)?;
            let fasta_text = std::fs::read_to_string(&fasta).map_err(|e| e.to_string())?;
            let pam = match pam_filter.trim().to_ascii_lowercase().as_str() {
                "none" => None,
                other => Some(Nuclease::parse(other).map_err(|e| e.to_string())?),
            };
            let audit =
                audit_offtarget(&dna, &fasta_text, seed_start, seed_end, max_mismatches, pam)
                    .map_err(|e| e.to_string())?;
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&audit).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_offtarget_markdown(&audit);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&audit).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::Fetch {
            source,
            accession,
            allow_network,
            payload_file,
            out_json,
            out_md,
            json,
        } => {
            let source = ExternalSource::parse(&source).map_err(|e| e.to_string())?;
            let record = match (allow_network, payload_file) {
                (true, Some(_)) => {
                    return Err(
                        "use either --allow-network or --payload-file, not both".to_string()
                    );
                }
                (false, None) => {
                    return Err(
                        "network disabled: pass --allow-network or --payload-file".to_string()
                    );
                }
                (true, None) => {
                    fetch_external_record(source, &accession, true).map_err(|e| e.to_string())?
                }
                (false, Some(path)) => {
                    let text = std::fs::read_to_string(&path).map_err(|e| e.to_string())?;
                    parse_payload(source, &accession, &text).map_err(|e| e.to_string())?
                }
            };
            if let Some(jp) = out_json {
                let s = serde_json::to_string_pretty(&record).map_err(|e| e.to_string())?;
                std::fs::write(&jp, s).map_err(|e| e.to_string())?;
            }
            let md = render_external_markdown(&record);
            if let Some(mp) = out_md {
                std::fs::write(&mp, &md).map_err(|e| e.to_string())?;
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&record).map_err(|e| e.to_string())?
                );
            } else {
                println!("{md}");
            }
        }
        Commands::KbTarget {
            symbol,
            context_json,
            kb_overlay,
        } => {
            let cwd = std::env::current_dir().map_err(|e| e.to_string())?;
            let sb = PathSandbox::new(Some(cwd), None, DEFAULT_MAX_FILE_BYTES)
                .map_err(|e| e.to_string())?;
            let ctx = craftbio_kb::load_context_or_session(&sb, context_json.as_deref())
                .map_err(|e| e.to_string())?;
            let (kb, warnings) = craftbio_kb::mount_kb_overlays_or_default(&sb, &kb_overlay)
                .map_err(|e| e.to_string())?;
            let brief = craftbio_kb::kb_sequence_target_brief(&kb, &symbol, ctx.as_ref());
            println!(
                "{}",
                serde_json::to_string_pretty(&serde_json::json!({
                    "kb_target_brief": brief,
                    "mount_warnings": warnings,
                }))
                .map_err(|e| e.to_string())?
            );
        }
        Commands::Mcp {
            workspace,
            read_root,
            write_root,
        } => {
            let (eff_read, eff_write) =
                craftbio_sandbox::resolve_sandbox_roots("SEQCRAFT", read_root, write_root);
            let fallback = workspace.unwrap_or_else(|| PathBuf::from("."));
            let sb = PathSandbox::new(
                Some(eff_read.unwrap_or_else(|| fallback.clone())),
                Some(eff_write.unwrap_or(fallback)),
                DEFAULT_MAX_FILE_BYTES,
            )
            .map_err(|e| e.to_string())?;
            mcp::run_mcp_stdio(sb)?;
        }
    }
    Ok(())
}

fn main() -> std::process::ExitCode {
    match run() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(msg) => {
            eprintln!("seqcraft-cli error: {msg}");
            std::process::ExitCode::FAILURE
        }
    }
}
