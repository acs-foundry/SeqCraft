#![forbid(unsafe_code)]

//! Hardened MCP Server for `SeqCraft` built directly on `storytold/craft-libs::craft-mcp-server`
//! and `craftbio-sandbox::PathSandbox`.

use std::path::Path;

use craft_mcp_server::{Effect, Info, Options, Server, Tools, object, string, text_result, tool};
use craftbio_sandbox::PathSandbox;
use craftbio_struct::parse_structure_auto;
use seq_align::{build_msa_and_evolution, render_evolution_markdown};
use seq_cloning::{design_cloning_construct, render_cloning_markdown, render_plasmid_map_svg};
use seq_core::{analyze_protein_biophysics, parse_fasta_records, render_biophysics_markdown};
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
}

impl Tools for SeqTools {
    fn instructions(&self) -> String {
        "SeqCraft MCP Server (CraftBio Suite): analyze protein biophysics & soluble expression, run BLOSUM62 MSA + ConSurf 1-9 conservation + consensus mutations + Ancestral Sequence Reconstruction (ASR), build comparative 3D homology models from template PDB/mmCIF, and design host-optimized cloning constructs (E. coli/HEK293/CHO/Pichia) with SantaLucia primers & plasmid SVG maps."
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
    fn mcp_lists_4_tools_and_blocks_traversal() -> Result<(), Box<dyn std::error::Error>> {
        let root = std::env::temp_dir().join(format!("seqcraft_mcp_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root)?;
        let sb = PathSandbox::new(Some(root.clone()), Some(root.clone()), DEFAULT_MAX_FILE_BYTES)?;
        let mut t = SeqTools::new(sb);
        assert_eq!(t.list().len(), 4);
        let ok = t.call(
            "analyze_sequence",
            &json!({"id": "MiS1", "sequence": "DTHFRTFRSHSDYRRI"}),
        );
        assert!(ok.to_string().contains("MiS1"));
        assert!(!ok.to_string().contains("\"isError\":true"));
        let bad = t.call(
            "homology_model",
            &json!({"target_sequence": "ACDE", "template_path": "../../etc/passwd", "out_pdb": "x.pdb"}),
        );
        assert!(bad.to_string().contains("\"isError\":true"));
        let _ = std::fs::remove_dir_all(&root);
        Ok(())
    }
}
