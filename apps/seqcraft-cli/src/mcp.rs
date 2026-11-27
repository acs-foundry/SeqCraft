#![forbid(unsafe_code)]

//! Hardened MCP Server for `SeqCraft` built directly on `storytold/craft-libs::craft-mcp-server`
//! and `craftbio-sandbox::PathSandbox`.

use std::path::Path;

use craft_mcp_server::{Effect, Info, Options, Server, Tools, object, string, text_result, tool};
use craftbio_sandbox::PathSandbox;
use craftbio_struct::parse_structure_auto;
use seq_align::{build_msa_and_evolution, render_evolution_markdown};
use seq_cloning::{
    PcrPrimerPair, build_genecraft_handoff, design_cloning_construct, design_pcr_primer_pair,
    prepare_vendor_order, render_cloning_markdown, render_pcr_primer_markdown,
    render_plasmid_map_svg, render_vendor_order_markdown,
};
use seq_core::{analyze_protein_biophysics, parse_fasta_records, render_biophysics_markdown};
use seq_design::{
    MirnaMode, Nuclease, OligoModality, audit_offtarget, design_aso, design_guide, design_mirna,
    design_pegrna, design_shrna, design_sirna, render_guides_markdown, render_offtarget_markdown,
    render_oligo_markdown, render_pegrna_markdown,
};
use seq_fetch::{ExternalSource, fetch_external_record, parse_payload, render_external_markdown};
use seq_homology::{build_homology_model, render_homology_markdown};
use serde_json::{Value, json};

pub struct SeqTools {
    sandbox: PathSandbox,
}

impl SeqTools {
    #[must_use]
    pub fn new(sandbox: PathSandbox) -> Self {
        Self { sandbox }
    }

    fn read_primer_pair(&self, rel: &str) -> Result<PcrPrimerPair, String> {
        let raw = self
            .sandbox
            .read_string(Path::new(rel))
            .map_err(|e| format!("sandbox read rejected: {e}"))?;
        serde_json::from_str(&raw).map_err(|e| format!("invalid primer-pair JSON: {e}"))
    }

    fn write_text(&self, rel: Option<&str>, text: &str) -> Result<(), String> {
        let Some(rel) = rel else {
            return Ok(());
        };
        self.sandbox
            .write_bytes(Path::new(rel), text.as_bytes())
            .map(|_| ())
            .map_err(|e| format!("sandbox write rejected: {e}"))
    }
}

impl Tools for SeqTools {
    fn instructions(&self) -> String {
        "SeqCraft MCP Server (CraftBio Suite): analyze protein biophysics & soluble expression, run BLOSUM62 MSA + ConSurf 1-9 conservation + consensus mutations + ASR, build comparative 3D homology models, design host-optimized cloning constructs with plasmid SVG maps, design computational PCR primer pairs, design siRNA/ASO/miRNA/shRNA candidates, CRISPR guide and pegRNA descriptors, run a local FASTA off-target audit (no external database), fetch NCBI/UniProt/Ensembl records only when allow_network is explicitly true, prepare vendor order descriptors (no purchase executed), and emit read-only GeneCraft handoff IR."
            .to_string()
    }

    fn list(&mut self) -> Vec<Value> {
        vec![
            tool(
                "analyze_sequence",
                "Analyze Protein Sequence Biophysics & Expression",
                "Compute MW, pI, ε280, GRAVY, aliphatic index, solubility/expression probability, recommended host, and PTM liabilities.",
                object(
                    json!({
                        "id": string("Protein identifier"),
                        "sequence": string("Single-letter amino-acid sequence")
                    }),
                    &["sequence"],
                ),
                Effect::ReadOnly,
            ),
            tool(
                "msa_consurf_asr",
                "MSA, ConSurf 1-9 Conservation, Consensus & ASR",
                "Align homolog sequences (FASTA text), compute ConSurf 1-9 grades, PSSM consensus mutations, UPGMA tree, and ancestral root sequence.",
                object(
                    json!({
                        "fasta": string("Multi-FASTA text with >= 2 protein homologs")
                    }),
                    &["fasta"],
                ),
                Effect::ReadOnly,
            ),
            tool(
                "homology_model",
                "Comparative 3D Homology Modeling",
                "Build a 3D comparative homology model PDB from a target sequence and a template PDB/mmCIF inside the sandbox.",
                object(
                    json!({
                        "target_id": string("Target model name"),
                        "target_sequence": string("Target protein amino-acid sequence"),
                        "template_path": string("Relative sandbox path to template .pdb or .cif"),
                        "template_chain": string("Single-letter chain ID (default A)"),
                        "out_pdb": string("Relative sandbox output .pdb path")
                    }),
                    &["target_sequence", "template_path", "out_pdb"],
                ),
                Effect::Files,
            ),
            tool(
                "design_cloning",
                "Codon Optimization, Cloning Primers & Plasmid Map",
                "Optimize codons for E. coli / HEK293 / CHO / Pichia, design Gibson, Golden Gate (BsaI) & SDM primers, and write a plasmid SVG inside the sandbox.",
                object(
                    json!({
                        "name": string("Construct name"),
                        "sequence": string("Protein amino-acid sequence"),
                        "vector": string("pet28a | pet28_sumo | pcdna34 | ppicza"),
                        "include_tag": { "type": "boolean", "description": "Include vector default N-terminal tag (default true)" },
                        "out_svg": string("Optional relative sandbox path to write circular plasmid SVG")
                    }),
                    &["sequence"],
                ),
                Effect::Files,
            ),
            tool(
                "design_pcr_primers",
                "Design Computational PCR Primer Pair",
                "Design forward/reverse primers for a 1-based template interval using SantaLucia 1998 Tm. No BLAST, genome download or vendor request.",
                object(
                    json!({
                        "template": string("Raw DNA template or FASTA text"),
                        "start": { "type": "integer", "description": "1-based inclusive amplicon start (default 1)" },
                        "end": { "type": "integer", "description": "1-based inclusive amplicon end" },
                        "target_tm_c": { "type": "number", "description": "Target annealing Tm in °C (default 60)" },
                        "name": string("Primer pair name"),
                        "out_json": string("Optional relative sandbox path for seqcraft.pcr-primer.v1 JSON"),
                        "out_md": string("Optional relative sandbox path for Markdown report")
                    }),
                    &["template", "end"],
                ),
                Effect::Files,
            ),
            tool(
                "prepare_vendor_order",
                "Prepare Vendor Order Descriptor",
                "Build a descriptor-only order from a primer-pair JSON. It never contacts a supplier or places an order.",
                object(
                    json!({
                        "primers_path": string("Relative sandbox path to a seqcraft.pcr-primer.v1 JSON artifact"),
                        "vendor_hint": string("Non-binding vendor hint"),
                        "out_json": string("Optional relative sandbox path for the descriptor JSON"),
                        "out_md": string("Optional relative sandbox path for the descriptor Markdown")
                    }),
                    &["primers_path"],
                ),
                Effect::Files,
            ),
            tool(
                "handoff_to_genecraft",
                "Emit GeneCraft Handoff IR",
                "Emit read-only seqcraft.genecraft-handoff.v1 IR for in-silico assembly in GeneCraft. GeneCraft re-applies its own release gate.",
                object(
                    json!({
                        "primers_path": string("Relative sandbox path to a seqcraft.pcr-primer.v1 JSON artifact"),
                        "insert_sequence": string("Insert DNA sequence"),
                        "out_json": string("Optional relative sandbox path for the handoff JSON")
                    }),
                    &["primers_path", "insert_sequence"],
                ),
                Effect::Files,
            ),
            tool(
                "design_oligo",
                "Design siRNA / ASO / miRNA / shRNA Candidate",
                "Build an in-silico oligo descriptor with local GC/homopolymer/self-complementarity scores. No activity, uptake or synthesis claim.",
                object(
                    json!({
                        "modality": string("sirna | aso | mirna_mimic | mirna_antagomir | shrna"),
                        "sequence": string("Guide, mature miRNA or ASO sequence (DNA/RNA notation)"),
                        "loop_seq": string("Hairpin loop (5..9 nt), required for shrna"),
                        "target": string("Optional user-supplied target label"),
                        "name": string("Candidate name"),
                        "out_json": string("Optional relative sandbox path for seqcraft.oligo.v1 JSON"),
                        "out_md": string("Optional relative sandbox path for Markdown report")
                    }),
                    &["modality", "sequence"],
                ),
                Effect::Files,
            ),
            tool(
                "design_guides",
                "Design CRISPR Guide Candidates",
                "Scan both strands of the supplied DNA for SpCas9 NGG or Cas12a TTTV PAMs and rank by local composition heuristics. No cleavage efficiency or genome-wide off-target claim.",
                object(
                    json!({
                        "template": string("Raw DNA template or FASTA text"),
                        "nuclease": string("spcas9 | cas12a (default spcas9)"),
                        "max": { "type": "integer", "description": "Maximum number of candidates (default 10)" },
                        "name": string("Candidate name prefix"),
                        "out_json": string("Optional relative sandbox path for seqcraft.guide.v1 JSON"),
                        "out_md": string("Optional relative sandbox path for Markdown report")
                    }),
                    &["template"],
                ),
                Effect::Files,
            ),
            tool(
                "design_pegrna",
                "Design pegRNA Descriptor",
                "Assemble a spacer + PBS + RT-template structural descriptor. No editing outcome or efficiency is asserted.",
                object(
                    json!({
                        "spacer": string("Guide spacer (18..24 nt)"),
                        "pbs": string("Primer binding site (8..20 nt)"),
                        "rt_template": string("RT template (8..40 nt)"),
                        "nuclease": string("spcas9 | cas12a (default spcas9)"),
                        "name": string("Candidate name"),
                        "out_json": string("Optional relative sandbox path for seqcraft.pegrna.v1 JSON"),
                        "out_md": string("Optional relative sandbox path for Markdown report")
                    }),
                    &["spacer", "pbs", "rt_template"],
                ),
                Effect::Files,
            ),
            tool(
                "audit_offtarget",
                "Local Off-target Audit",
                "Scan a user-supplied multi-FASTA for seed matches with an optional adjacent PAM filter. It never queries an external database; zero hits does not prove absence of off-targets.",
                object(
                    json!({
                        "query": string("Guide/oligo query sequence"),
                        "fasta": string("Multi-FASTA text supplied by the user"),
                        "seed_start": { "type": "integer", "description": "Seed start, 0-based inclusive (default 2)" },
                        "seed_end": { "type": "integer", "description": "Seed end, 0-based exclusive (default 8)" },
                        "max_mismatches": { "type": "integer", "description": "Max mismatches over full query (default 0)" },
                        "pam_filter": string("none | spcas9 | cas12a (default none)"),
                        "out_json": string("Optional relative sandbox path for seqcraft.offtarget-audit.v1 JSON"),
                        "out_md": string("Optional relative sandbox path for Markdown report")
                    }),
                    &["query", "fasta"],
                ),
                Effect::Files,
            ),
            tool(
                "fetch_external_record",
                "Fetch Public Sequence Record (Explicit Opt-in)",
                "Fetch one public record from NCBI, UniProt or Ensembl. Network access happens only when allow_network is explicitly true; otherwise supply payload_text to parse a saved response offline.",
                object(
                    json!({
                        "source": string("ncbi | uniprot | ensembl"),
                        "accession": string("Public accession (letters, digits, '-', '_', '.' or '|')"),
                        "allow_network": { "type": "boolean", "description": "Explicit opt-in for one HTTPS request (default false)" },
                        "payload_text": string("Saved payload to parse offline instead of using the network"),
                        "out_json": string("Optional relative sandbox path for seqcraft.external-record.v1 JSON"),
                        "out_md": string("Optional relative sandbox path for Markdown report")
                    }),
                    &["source", "accession"],
                ),
                Effect::Files,
            ),
        ]
    }

    fn call(&mut self, name: &str, args: &Value) -> Value {
        match name {
            "analyze_sequence" => {
                let id = args.get("id").and_then(Value::as_str).unwrap_or("query");
                let Some(seq) = args.get("sequence").and_then(Value::as_str) else {
                    return text_result("missing 'sequence'".to_string(), true);
                };
                match analyze_protein_biophysics(id, seq) {
                    Ok(rep) => text_result(render_biophysics_markdown(&rep), false),
                    Err(e) => text_result(e.to_string(), true),
                }
            }
            "msa_consurf_asr" => {
                let Some(fasta) = args.get("fasta").and_then(Value::as_str) else {
                    return text_result("missing 'fasta'".to_string(), true);
                };
                match parse_fasta_records(fasta, false).and_then(|r| build_msa_and_evolution(&r)) {
                    Ok(evo) => text_result(render_evolution_markdown(&evo), false),
                    Err(e) => text_result(e.to_string(), true),
                }
            }
            "homology_model" => {
                let tgt_id = args
                    .get("target_id")
                    .and_then(Value::as_str)
                    .unwrap_or("homology_model");
                let Some(tgt_seq) = args.get("target_sequence").and_then(Value::as_str) else {
                    return text_result("missing 'target_sequence'".to_string(), true);
                };
                let Some(tpl_rel) = args.get("template_path").and_then(Value::as_str) else {
                    return text_result("missing 'template_path'".to_string(), true);
                };
                let chain = args
                    .get("template_chain")
                    .and_then(Value::as_str)
                    .and_then(|s| s.chars().next())
                    .unwrap_or('A');
                let Some(out_rel) = args.get("out_pdb").and_then(Value::as_str) else {
                    return text_result("missing 'out_pdb'".to_string(), true);
                };

                let raw = match self.sandbox.read_string(Path::new(tpl_rel)) {
                    Ok(s) => s,
                    Err(e) => return text_result(format!("sandbox read rejected: {e}"), true),
                };
                let tpl_mol = match parse_structure_auto(tpl_rel, &raw) {
                    Ok(m) => m,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let rep = match build_homology_model(tgt_id, tgt_seq, &tpl_mol, chain) {
                    Ok(r) => r,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Err(e) = self
                    .sandbox
                    .write_bytes(Path::new(out_rel), rep.model_pdb.as_bytes())
                {
                    return text_result(format!("sandbox write rejected: {e}"), true);
                }
                text_result(render_homology_markdown(&rep), false)
            }
            "design_cloning" => {
                let cname = args
                    .get("name")
                    .and_then(Value::as_str)
                    .unwrap_or("Construct");
                let Some(seq) = args.get("sequence").and_then(Value::as_str) else {
                    return text_result("missing 'sequence'".to_string(), true);
                };
                let vec_id = args
                    .get("vector")
                    .and_then(Value::as_str)
                    .unwrap_or("pet28a");
                let include_tag = args
                    .get("include_tag")
                    .and_then(Value::as_bool)
                    .unwrap_or(true);
                let rep = match design_cloning_construct(cname, seq, vec_id, include_tag, &[]) {
                    Ok(r) => r,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Some(svg_rel) = args.get("out_svg").and_then(Value::as_str) {
                    let svg = render_plasmid_map_svg(&rep);
                    if let Err(e) = self.sandbox.write_bytes(Path::new(svg_rel), svg.as_bytes()) {
                        return text_result(format!("sandbox write rejected: {e}"), true);
                    }
                }
                text_result(render_cloning_markdown(&rep), false)
            }
            "design_pcr_primers" => {
                let Some(template) = args.get("template").and_then(Value::as_str) else {
                    return text_result("missing 'template'".to_string(), true);
                };
                let start = args.get("start").and_then(Value::as_u64).unwrap_or(1) as usize;
                let Some(end) = args.get("end").and_then(Value::as_u64) else {
                    return text_result("missing 'end'".to_string(), true);
                };
                let target_tm_c = args
                    .get("target_tm_c")
                    .and_then(Value::as_f64)
                    .unwrap_or(60.0);
                let name = args
                    .get("name")
                    .and_then(Value::as_str)
                    .unwrap_or("primer_pair");
                let pair = match design_pcr_primer_pair(
                    name,
                    template,
                    start,
                    end as usize,
                    target_tm_c,
                ) {
                    Ok(p) => p,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Some(rel) = args.get("out_json").and_then(Value::as_str) {
                    let json = match serde_json::to_string_pretty(&pair) {
                        Ok(s) => s,
                        Err(e) => return text_result(e.to_string(), true),
                    };
                    if let Err(e) = self.sandbox.write_bytes(Path::new(rel), json.as_bytes()) {
                        return text_result(format!("sandbox write rejected: {e}"), true);
                    }
                }
                if let Some(rel) = args.get("out_md").and_then(Value::as_str) {
                    let md = render_pcr_primer_markdown(&pair);
                    if let Err(e) = self.sandbox.write_bytes(Path::new(rel), md.as_bytes()) {
                        return text_result(format!("sandbox write rejected: {e}"), true);
                    }
                }
                text_result(render_pcr_primer_markdown(&pair), false)
            }
            "prepare_vendor_order" => {
                let Some(rel) = args.get("primers_path").and_then(Value::as_str) else {
                    return text_result("missing 'primers_path'".to_string(), true);
                };
                let pair = match self.read_primer_pair(rel) {
                    Ok(p) => p,
                    Err(e) => return text_result(e, true),
                };
                let hint = args
                    .get("vendor_hint")
                    .and_then(Value::as_str)
                    .unwrap_or("unspecified");
                let order = prepare_vendor_order(&pair, hint);
                if let Some(out) = args.get("out_json").and_then(Value::as_str) {
                    let json = match serde_json::to_string_pretty(&order) {
                        Ok(s) => s,
                        Err(e) => return text_result(e.to_string(), true),
                    };
                    if let Err(e) = self.sandbox.write_bytes(Path::new(out), json.as_bytes()) {
                        return text_result(format!("sandbox write rejected: {e}"), true);
                    }
                }
                if let Some(out) = args.get("out_md").and_then(Value::as_str) {
                    let md = render_vendor_order_markdown(&order);
                    if let Err(e) = self.sandbox.write_bytes(Path::new(out), md.as_bytes()) {
                        return text_result(format!("sandbox write rejected: {e}"), true);
                    }
                }
                text_result(render_vendor_order_markdown(&order), false)
            }
            "handoff_to_genecraft" => {
                let Some(rel) = args.get("primers_path").and_then(Value::as_str) else {
                    return text_result("missing 'primers_path'".to_string(), true);
                };
                let pair = match self.read_primer_pair(rel) {
                    Ok(p) => p,
                    Err(e) => return text_result(e, true),
                };
                let Some(insert) = args.get("insert_sequence").and_then(Value::as_str) else {
                    return text_result("missing 'insert_sequence'".to_string(), true);
                };
                let handoff = match build_genecraft_handoff(&pair, insert) {
                    Ok(h) => h,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Some(out) = args.get("out_json").and_then(Value::as_str) {
                    let json = match serde_json::to_string_pretty(&handoff) {
                        Ok(s) => s,
                        Err(e) => return text_result(e.to_string(), true),
                    };
                    if let Err(e) = self.sandbox.write_bytes(Path::new(out), json.as_bytes()) {
                        return text_result(format!("sandbox write rejected: {e}"), true);
                    }
                }
                let text = match serde_json::to_string_pretty(&handoff) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                text_result(text, false)
            }
            "design_oligo" => {
                let Some(modality_raw) = args.get("modality").and_then(Value::as_str) else {
                    return text_result("missing 'modality'".to_string(), true);
                };
                let modality = match OligoModality::parse(modality_raw) {
                    Ok(m) => m,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let Some(seq) = args.get("sequence").and_then(Value::as_str) else {
                    return text_result("missing 'sequence'".to_string(), true);
                };
                let name = args.get("name").and_then(Value::as_str).unwrap_or("oligo");
                let target = args.get("target").and_then(Value::as_str);
                let candidate = match modality {
                    OligoModality::Sirna => design_sirna(name, seq, target),
                    OligoModality::Aso => design_aso(name, seq, target),
                    OligoModality::MirnaMimic => design_mirna(name, seq, MirnaMode::Mimic, target),
                    OligoModality::MirnaAntagomir => {
                        design_mirna(name, seq, MirnaMode::Antagomir, target)
                    }
                    OligoModality::Shrna => {
                        let Some(loop_seq) = args.get("loop_seq").and_then(Value::as_str) else {
                            return text_result("missing 'loop_seq' for shrna".to_string(), true);
                        };
                        design_shrna(name, seq, loop_seq)
                    }
                };
                let candidate = match candidate {
                    Ok(c) => c,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let json = match serde_json::to_string_pretty(&candidate) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Err(e) = self.write_text(args.get("out_json").and_then(Value::as_str), &json)
                {
                    return text_result(e, true);
                }
                let md = render_oligo_markdown(&candidate);
                if let Err(e) = self.write_text(args.get("out_md").and_then(Value::as_str), &md) {
                    return text_result(e, true);
                }
                text_result(md, false)
            }
            "design_guides" => {
                let Some(template) = args.get("template").and_then(Value::as_str) else {
                    return text_result("missing 'template'".to_string(), true);
                };
                let nuclease = match Nuclease::parse(
                    args.get("nuclease")
                        .and_then(Value::as_str)
                        .unwrap_or("spcas9"),
                ) {
                    Ok(n) => n,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let max = args.get("max").and_then(Value::as_u64).unwrap_or(10) as usize;
                let name = args.get("name").and_then(Value::as_str).unwrap_or("guide");
                let guides = match design_guide(name, template, nuclease, max) {
                    Ok(g) => g,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let json = match serde_json::to_string_pretty(&guides) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Err(e) = self.write_text(args.get("out_json").and_then(Value::as_str), &json)
                {
                    return text_result(e, true);
                }
                let md = render_guides_markdown(&guides);
                if let Err(e) = self.write_text(args.get("out_md").and_then(Value::as_str), &md) {
                    return text_result(e, true);
                }
                text_result(md, false)
            }
            "design_pegrna" => {
                let Some(spacer) = args.get("spacer").and_then(Value::as_str) else {
                    return text_result("missing 'spacer'".to_string(), true);
                };
                let Some(pbs) = args.get("pbs").and_then(Value::as_str) else {
                    return text_result("missing 'pbs'".to_string(), true);
                };
                let Some(rt_template) = args.get("rt_template").and_then(Value::as_str) else {
                    return text_result("missing 'rt_template'".to_string(), true);
                };
                let nuclease = match Nuclease::parse(
                    args.get("nuclease")
                        .and_then(Value::as_str)
                        .unwrap_or("spcas9"),
                ) {
                    Ok(n) => n,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let name = args.get("name").and_then(Value::as_str).unwrap_or("pegrna");
                let peg = match design_pegrna(name, spacer, pbs, rt_template, nuclease) {
                    Ok(p) => p,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let json = match serde_json::to_string_pretty(&peg) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Err(e) = self.write_text(args.get("out_json").and_then(Value::as_str), &json)
                {
                    return text_result(e, true);
                }
                let md = render_pegrna_markdown(&peg);
                if let Err(e) = self.write_text(args.get("out_md").and_then(Value::as_str), &md) {
                    return text_result(e, true);
                }
                text_result(md, false)
            }
            "audit_offtarget" => {
                let Some(query) = args.get("query").and_then(Value::as_str) else {
                    return text_result("missing 'query'".to_string(), true);
                };
                let Some(fasta) = args.get("fasta").and_then(Value::as_str) else {
                    return text_result("missing 'fasta'".to_string(), true);
                };
                let seed_start =
                    args.get("seed_start").and_then(Value::as_u64).unwrap_or(2) as usize;
                let seed_end = args.get("seed_end").and_then(Value::as_u64).unwrap_or(8) as usize;
                let max_mismatches = args
                    .get("max_mismatches")
                    .and_then(Value::as_u64)
                    .unwrap_or(0) as usize;
                let pam_raw = args
                    .get("pam_filter")
                    .and_then(Value::as_str)
                    .unwrap_or("none")
                    .trim()
                    .to_ascii_lowercase();
                let pam = match pam_raw.as_str() {
                    "none" => None,
                    other => match Nuclease::parse(other) {
                        Ok(n) => Some(n),
                        Err(e) => return text_result(e.to_string(), true),
                    },
                };
                let audit = match audit_offtarget(
                    query,
                    fasta,
                    seed_start,
                    seed_end,
                    max_mismatches,
                    pam,
                ) {
                    Ok(a) => a,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let json = match serde_json::to_string_pretty(&audit) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Err(e) = self.write_text(args.get("out_json").and_then(Value::as_str), &json)
                {
                    return text_result(e, true);
                }
                let md = render_offtarget_markdown(&audit);
                if let Err(e) = self.write_text(args.get("out_md").and_then(Value::as_str), &md) {
                    return text_result(e, true);
                }
                text_result(md, false)
            }
            "fetch_external_record" => {
                let Some(source_raw) = args.get("source").and_then(Value::as_str) else {
                    return text_result("missing 'source'".to_string(), true);
                };
                let source = match ExternalSource::parse(source_raw) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                let Some(accession) = args.get("accession").and_then(Value::as_str) else {
                    return text_result("missing 'accession'".to_string(), true);
                };
                let allow_network = args
                    .get("allow_network")
                    .and_then(Value::as_bool)
                    .unwrap_or(false);
                let payload = args.get("payload_text").and_then(Value::as_str);
                let record = match (allow_network, payload) {
                    (true, Some(_)) => {
                        return text_result(
                            "use either allow_network or payload_text, not both".to_string(),
                            true,
                        );
                    }
                    (false, None) => {
                        return text_result(
                            "network disabled: pass allow_network: true or payload_text"
                                .to_string(),
                            true,
                        );
                    }
                    (true, None) => match fetch_external_record(source, accession, true) {
                        Ok(r) => r,
                        Err(e) => return text_result(e.to_string(), true),
                    },
                    (false, Some(text)) => match parse_payload(source, accession, text) {
                        Ok(r) => r,
                        Err(e) => return text_result(e.to_string(), true),
                    },
                };
                let json = match serde_json::to_string_pretty(&record) {
                    Ok(s) => s,
                    Err(e) => return text_result(e.to_string(), true),
                };
                if let Err(e) = self.write_text(args.get("out_json").and_then(Value::as_str), &json)
                {
                    return text_result(e, true);
                }
                let md = render_external_markdown(&record);
                if let Err(e) = self.write_text(args.get("out_md").and_then(Value::as_str), &md) {
                    return text_result(e, true);
                }
                text_result(md, false)
            }
            other => text_result(format!("unknown SeqCraft MCP tool '{other}'"), true),
        }
    }
}

pub fn run_mcp_stdio(sandbox: PathSandbox) -> Result<(), String> {
    let info = Info {
        name: "seqcraft-mcp",
        title: "SeqCraft MCP",
        version: env!("CARGO_PKG_VERSION"),
        max_line: 1024 * 1024,
    };
    let mut srv = Server::new(info, SeqTools::new(sandbox)).with_options(Options {
        tool_errors_as_results: true,
        strict_request_ids: true,
        ..Options::default()
    });
    let stdin = std::io::stdin();
    let stdout = std::io::stdout();
    srv.serve(stdin.lock(), stdout.lock())
        .map_err(|e| format!("MCP stdio error: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use craftbio_sandbox::DEFAULT_MAX_FILE_BYTES;

    #[test]
    fn mcp_lists_12_tools_and_blocks_traversal() -> Result<(), Box<dyn std::error::Error>> {
        let root = std::env::temp_dir().join(format!("seqcraft_mcp_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root)?;
        let sb = PathSandbox::new(
            Some(root.clone()),
            Some(root.clone()),
            DEFAULT_MAX_FILE_BYTES,
        )?;
        let mut t = SeqTools::new(sb);
        assert_eq!(t.list().len(), 12);
        let ok = t.call(
            "analyze_sequence",
            &json!({"id": "MiS1", "sequence": "DTHFRTFRSHSDYRRI"}),
        );
        assert!(ok.to_string().contains("MiS1"));
        assert!(!ok.to_string().contains("\"isError\":true"));

        let primers = t.call(
            "design_pcr_primers",
            &json!({
                "template": "GAATTCATGCGTACCTGGACTAGCTAGGCCTTAAGGATCC",
                "start": 6,
                "end": 32,
                "target_tm_c": 60.0,
                "name": "mcp_demo",
                "out_json": "primers.json"
            }),
        );
        assert!(primers.to_string().contains("mcp_demo"));
        assert!(!primers.to_string().contains("\"isError\":true"));
        let vendor = t.call(
            "prepare_vendor_order",
            &json!( {"primers_path": "primers.json", "vendor_hint": "local", "out_json": "order.json"} ),
        );
        assert!(vendor.to_string().contains("descriptor_only"));
        assert!(!vendor.to_string().contains("\"isError\":true"));
        let handoff = t.call(
            "handoff_to_genecraft",
            &json!({
                "primers_path": "primers.json",
                "insert_sequence": "ATGCGTACCTGGACTAGCTAG",
                "out_json": "handoff.json"
            }),
        );
        assert!(
            handoff
                .to_string()
                .contains("seqcraft.genecraft-handoff.v1")
        );
        assert!(!handoff.to_string().contains("\"isError\":true"));

        let oligo = t.call(
            "design_oligo",
            &json!({
                "modality": "mirna_mimic",
                "sequence": "UAGCAGCACGUAAAUAUUGG",
                "name": "mcp_mir21",
                "out_json": "mirna.json"
            }),
        );
        assert!(oligo.to_string().contains("mirna_mimic"));
        assert!(!oligo.to_string().contains("\"isError\":true"));
        let shrna = t.call(
            "design_oligo",
            &json!({
                "modality": "shrna",
                "sequence": "UAGCAGCACGUAAAUAUUGG",
                "loop_seq": "TTCGAAT",
                "name": "mcp_sh"
            }),
        );
        assert!(shrna.to_string().contains("Hairpin loop"));
        assert!(!shrna.to_string().contains("\"isError\":true"));
        let guides = t.call(
            "design_guides",
            &json!({
                "template": "ACGTACGTACGTACGTACGTACGGTTAACCGGTACCGTACGTACGTACGTACGTAAA",
                "nuclease": "spcas9",
                "max": 4,
                "out_json": "guides.json"
            }),
        );
        assert!(guides.to_string().contains("CRISPR Guide Candidates"));
        assert!(!guides.to_string().contains("\"isError\":true"));
        let peg = t.call(
            "design_pegrna",
            &json!({
                "spacer": "ACGTACGTACGTACGTACGT",
                "pbs": "ACGTACGTAC",
                "rt_template": "ACGTACGTACGTACGT",
                "out_json": "peg.json"
            }),
        );
        assert!(peg.to_string().contains("pegRNA Candidate"));
        assert!(!peg.to_string().contains("\"isError\":true"));
        let audit = t.call(
            "audit_offtarget",
            &json!({
                "query": "ACGTACGTACGTACGTACGT",
                "fasta": ">local\nACGTACGTACGTACGTACGT\n",
                "seed_start": 0,
                "seed_end": 8,
                "out_json": "audit.json"
            }),
        );
        assert!(audit.to_string().contains("Local Off-target Audit"));
        assert!(!audit.to_string().contains("\"isError\":true"));

        let external = t.call(
            "fetch_external_record",
            &json!({
                "source": "uniprot",
                "accession": "P0DTC2",
                "payload_text": ">sp|P0DTC2|SPIKE_SARS2\nACDEFGHIKLMNPQRSTVWY\n",
                "out_json": "external.json"
            }),
        );
        assert!(external.to_string().contains("External Record"));
        assert!(!external.to_string().contains("\"isError\":true"));
        let denied = t.call(
            "fetch_external_record",
            &json!({"source": "uniprot", "accession": "P0DTC2"}),
        );
        assert!(denied.to_string().contains("\"isError\":true"));
        assert!(denied.to_string().contains("network disabled"));

        let bad = t.call(
            "homology_model",
            &json!({"target_sequence": "ACDE", "template_path": "../../etc/passwd", "out_pdb": "x.pdb"}),
        );
        assert!(bad.to_string().contains("\"isError\":true"));
        let _ = std::fs::remove_dir_all(&root);
        Ok(())
    }
}
