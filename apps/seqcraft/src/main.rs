#![forbid(unsafe_code)]

//! `seqcraft` — Pure-Rust `egui` Studio for Sequence Biophysics, MSA / ConSurf 1–9 / ASR,
//! Comparative Homology Modeling, Molecular Cloning & Codon Optimization, with Craft Link v1
//! handoff straight into `BiomolCraft`.

use std::path::PathBuf;

use craftbio_scene::{CraftBioLinkServer, discover_craft_instances, send_dsl_via_craft_link};
use craftbio_struct::parse_structure_auto;
use eframe::egui;
use seq_align::{MsaEvolutionReport, build_msa_and_evolution, render_evolution_markdown};
use seq_cloning::{
    CloningConstructReport, builtin_vectors, design_cloning_construct, render_cloning_markdown,
    render_plasmid_map_svg,
};
use seq_core::{
    ProteinBiophysicsReport, analyze_protein_biophysics, parse_fasta_records,
    render_biophysics_markdown,
};
use seq_homology::{HomologyModelReport, build_homology_model, render_homology_markdown};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SeqTab {
    Biophysics,
    MsaEvolution,
    Homology,
    Cloning,
}

struct SeqCraftApp {
    tab: SeqTab,
    _link_server: Option<CraftBioLinkServer>,
    status_line: String,

    // Tab 1: Sequence & Solubility
    seq_id: String,
    seq_input: String,
    biophys_report: Option<ProteinBiophysicsReport>,

    // Tab 2: MSA / ConSurf / ASR
    msa_fasta: String,
    evo_report: Option<MsaEvolutionReport>,

    // Tab 3: Homology Modeling
    template_pdb_path: String,
    template_chain: String,
    out_model_pdb: String,
    homology_report: Option<HomologyModelReport>,

    // Tab 4: Codon Opt & Cloning
    construct_name: String,
    vector_id: String,
    include_tag: bool,
    sdm_input: String,
    cloning_report: Option<CloningConstructReport>,
}

impl Default for SeqCraftApp {
    fn default() -> Self {
        let link = CraftBioLinkServer::start("seqcraft", env!("CARGO_PKG_VERSION"), None).ok();
        let default_seq = "DTHFRTFRSHSDYRRI".to_string();
        let default_msa = "\
>Mouse_SOCS1_KIR
DTHFRTFRSHSDYRRI
>Human_SOCS1_KIR
DTHFRTFRSHSDYRRI
>Rat_SOCS1_KIR
DTHFRTFRSHSDYRRI
>Zebrafish_SOCS1_KIR
ETHFRTFRSHADYRRL
>Xenopus_SOCS1_KIR
ETHFRTFRSHADYRRV"
            .to_string();

        Self {
            tab: SeqTab::Biophysics,
            _link_server: link,
            status_line: "SeqCraft v1.0.0 ready (PathCraft → SeqCraft → BiomolCraft DBTL bridge)."
                .to_string(),
            seq_id: "MiS1_SOCS1_KIR".to_string(),
            seq_input: default_seq,
            biophys_report: None,
            msa_fasta: default_msa,
            evo_report: None,
            template_pdb_path: String::new(),
            template_chain: "B".to_string(),
            out_model_pdb: "/tmp/seqcraft_homology_model.pdb".to_string(),
            homology_report: None,
            construct_name: "MiS1_SUMO".to_string(),
            vector_id: "pet28_sumo".to_string(),
            include_tag: true,
            sdm_input: "I16E".to_string(),
            cloning_report: None,
        }
    }
}

impl eframe::App for SeqCraftApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        egui::TopBottomPanel::top("seq_top").show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.heading("SeqCraft v1.0.0");
                ui.separator();
                ui.selectable_value(&mut self.tab, SeqTab::Biophysics, "1. Biophysics & Solubility");
                ui.selectable_value(&mut self.tab, SeqTab::MsaEvolution, "2. MSA · ConSurf · ASR");
                ui.selectable_value(&mut self.tab, SeqTab::Homology, "3. Homology Modeling");
                ui.selectable_value(&mut self.tab, SeqTab::Cloning, "4. Codon Opt & Cloning");
            });
        });

        egui::TopBottomPanel::bottom("seq_bot").show(ctx, |ui| {
            ui.small(&self.status_line);
        });

        egui::CentralPanel::default().show(ctx, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| match self.tab {
                SeqTab::Biophysics => {
                    ui.heading("Protein Biophysics, Soluble Expression & PTM Liabilities");
                    ui.horizontal(|ui| {
                        ui.label("ID:");
                        ui.add(egui::TextEdit::singleline(&mut self.seq_id).desired_width(180.0));
                        if ui.button("Analyze Sequence").clicked() {
                            match analyze_protein_biophysics(&self.seq_id, &self.seq_input) {
                                Ok(r) => {
                                    self.status_line = format!(
                                        "{}: {} aa, MW {:.1} Da, pI {:.2}, Solubility {:.0}%",
                                        r.id,
                                        r.length,
                                        r.molecular_weight_da,
                                        r.isoelectric_point_pi,
                                        r.solubility_score_0_1 * 100.0
                                    );
                                    self.biophys_report = Some(r);
                                }
                                Err(e) => self.status_line = e.to_string(),
                            }
                        }
                    });
                    ui.add(
                        egui::TextEdit::multiline(&mut self.seq_input)
                            .desired_rows(4)
                            .desired_width(f32::INFINITY)
                            .code_editor(),
                    );
                    if let Some(ref r) = self.biophys_report {
                        ui.separator();
                        ui.monospace(render_biophysics_markdown(r));
                    }
                }
                SeqTab::MsaEvolution => {
                    ui.heading("Progressive BLOSUM62 MSA · ConSurf 1–9 · Consensus · ASR");
                    if ui.button("Run MSA + ConSurf + ASR").clicked() {
                        match parse_fasta_records(&self.msa_fasta, false)
                            .and_then(|recs| build_msa_and_evolution(&recs))
                        {
                            Ok(evo) => {
                                self.status_line = format!(
                                    "MSA aligned {} homologs ({} cols, mean ID {:.1}%, {} consensus proposals).",
                                    evo.num_sequences,
                                    evo.alignment_columns,
                                    evo.mean_identity_to_query_pct,
                                    evo.consensus_proposals.len()
                                );
                                self.evo_report = Some(evo);
                            }
                            Err(e) => self.status_line = e.to_string(),
                        }
                    }
                    ui.add(
                        egui::TextEdit::multiline(&mut self.msa_fasta)
                            .desired_rows(7)
                            .desired_width(f32::INFINITY)
                            .code_editor(),
                    );
                    if let Some(ref evo) = self.evo_report {
                        ui.separator();
                        // Interactive ConSurf 1-9 color strip
                        ui.horizontal_wrapped(|ui| {
                            for c in evo.columns.iter().take(120) {
                                let col = match c.consurf_grade_1_9 {
                                    1..=2 => egui::Color32::from_rgb(14, 165, 233),
                                    3..=4 => egui::Color32::from_rgb(125, 211, 252),
                                    5 => egui::Color32::LIGHT_GRAY,
                                    6..=7 => egui::Color32::from_rgb(244, 114, 182),
                                    _ => egui::Color32::from_rgb(190, 24, 93),
                                };
                                ui.colored_label(col, format!("{}", c.query_aa));
                            }
                        });
                        ui.separator();
                        ui.monospace(render_evolution_markdown(evo));
                    }
                }
                SeqTab::Homology => {
                    ui.heading("Comparative 3D Homology Modeling (Template → Alignment → 3D PDB → QMEAN)");
                    ui.horizontal(|ui| {
                        ui.label("Template PDB/mmCIF:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.template_pdb_path)
                                .desired_width(280.0),
                        );
                        ui.label("Chain:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.template_chain)
                                .desired_width(30.0),
                        );
                    });
                    ui.horizontal(|ui| {
                        ui.label("Output PDB:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.out_model_pdb)
                                .desired_width(280.0),
                        );
                        if ui.button("Build 3D Homology Model").clicked() {
                            let ch = self.template_chain.trim().chars().next().unwrap_or('A');
                            match std::fs::read_to_string(self.template_pdb_path.trim())
                                .map_err(|e| e.to_string())
                                .and_then(|raw| {
                                    parse_structure_auto("template", &raw)
                                        .map_err(|e| e.to_string())
                                })
                                .and_then(|tpl| {
                                    build_homology_model(&self.seq_id, &self.seq_input, &tpl, ch)
                                        .map_err(|e| e.to_string())
                                }) {
                                Ok(rep) => {
                                    let _ = std::fs::write(&self.out_model_pdb, &rep.model_pdb);
                                    self.status_line = format!(
                                        "Homology model saved -> {} (ID {:.1}%, QMEAN {:.3})",
                                        self.out_model_pdb,
                                        rep.sequence_identity_pct,
                                        rep.qmean_score_0_1
                                    );
                                    self.homology_report = Some(rep);
                                }
                                Err(e) => self.status_line = e,
                            }
                        }
                        if self.homology_report.is_some()
                            && ui.button("Send Model → BiomolCraft 3D").clicked()
                        {
                            let p = PathBuf::from(&self.out_model_pdb);
                            match discover_craft_instances(None, Some("biomolcraft")) {
                                Ok(peers) if !peers.is_empty() => {
                                    match send_dsl_via_craft_link(
                                        &peers[0],
                                        &format!("open {}", p.display()),
                                        "seqcraft",
                                    ) {
                                        Ok(_) => {
                                            self.status_line =
                                                "Sent homology model to live BiomolCraft via Craft Link v1."
                                                    .to_string();
                                        }
                                        Err(e) => {
                                            self.status_line =
                                                format!("Craft Link handoff note: {e}");
                                        }
                                    }
                                }
                                Ok(_) => {
                                    self.status_line =
                                        "No running BiomolCraft peer detected (open BiomolCraft first)."
                                            .to_string();
                                }
                                Err(e) => {
                                    self.status_line = format!("Craft Link discovery error: {e}");
                                }
                            }
                        }
                    });
                    if let Some(ref rep) = self.homology_report {
                        ui.separator();
                        ui.monospace(render_homology_markdown(rep));
                    }
                }
                SeqTab::Cloning => {
                    ui.heading("Codon Optimization, Vector Cloning & Primer Design (DBTL Build)");
                    ui.horizontal(|ui| {
                        ui.label("Construct:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.construct_name)
                                .desired_width(140.0),
                        );
                        ui.label("Vector:");
                        egui::ComboBox::from_id_salt("vec_combo")
                            .selected_text(&self.vector_id)
                            .show_ui(ui, |ui| {
                                for v in builtin_vectors() {
                                    ui.selectable_value(
                                        &mut self.vector_id,
                                        v.id.clone(),
                                        format!("{} ({})", v.name, v.host.as_str()),
                                    );
                                }
                            });
                        ui.checkbox(&mut self.include_tag, "Include Default Tag");
                    });
                    ui.horizontal(|ui| {
                        ui.label("SDM Mutations:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.sdm_input).desired_width(140.0),
                        );
                        if ui.button("Optimize Codons & Design Cloning Primers").clicked() {
                            let sdm: Vec<String> = self
                                .sdm_input
                                .split(',')
                                .map(str::trim)
                                .filter(|s| !s.is_empty())
                                .map(String::from)
                                .collect();
                            match design_cloning_construct(
                                &self.construct_name,
                                &self.seq_input,
                                &self.vector_id,
                                self.include_tag,
                                &sdm,
                            ) {
                                Ok(rep) => {
                                    let svg_path =
                                        format!("/tmp/{}_plasmid.svg", self.construct_name);
                                    let _ = std::fs::write(&svg_path, render_plasmid_map_svg(&rep));
                                    self.status_line = format!(
                                        "Construct {} ({} bp, CAI {:.3}, GC {:.1}%) — plasmid map -> {svg_path}",
                                        rep.construct_name,
                                        rep.total_plasmid_bp,
                                        rep.codon_opt.cai_0_1,
                                        rep.codon_opt.gc_content_pct
                                    );
                                    self.cloning_report = Some(rep);
                                }
                                Err(e) => self.status_line = e.to_string(),
                            }
                        }
                    });
                    if let Some(ref rep) = self.cloning_report {
                        ui.separator();
                        ui.monospace(render_cloning_markdown(rep));
                    }
                }
            });
        });
    }
}

fn main() -> eframe::Result<()> {
    let opts = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1160.0, 780.0])
            .with_title("SeqCraft v1.0.0 — CraftBio Sequence, Evolution, Homology & Cloning Studio"),
        ..Default::default()
    };
    eframe::run_native(
        "SeqCraft",
        opts,
        Box::new(|_cc| Ok(Box::<SeqCraftApp>::default())),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seqcraft_gui_state_initializes_cleanly() {
        let app = SeqCraftApp::default();
        assert_eq!(app.seq_id, "MiS1_SOCS1_KIR");
        assert!(!app.msa_fasta.is_empty());
    }
}
