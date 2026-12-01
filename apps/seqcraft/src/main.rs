#![forbid(unsafe_code)]

//! `seqcraft` — Pure-Rust `egui` Studio for Sequence Biophysics, MSA / ConSurf 1–9 / ASR,
//! Comparative Homology Modeling, Molecular Cloning & Codon Optimization, with Interactive
//! Tutorials, Movable/Expandable Floating Mini-Apps, Candidate Design (primers, oligos,
//! guides, pegRNA, local off-target, vendor descriptor, GeneCraft handoff and explicit fetch),
//! and Craft Link v1 handoff into `BiomolCraft`.

mod design;
mod miniapps;
mod tutorials;

use std::path::{Path, PathBuf};
use std::time::Instant;

use craftbio_kb::kb_sequence_target_brief;
use craftbio_scene::{CraftBioLinkServer, discover_craft_instances, send_dsl_via_craft_link};
use craftbio_struct::parse_structure_auto;
use craftbio_ui::craft_dialogs::{Answer, Dialogs};
use craftbio_ui::craft_settings::{Location, Settings, SettingsStore};
use craftbio_ui::{
    AppAccent, CommonUiPrefs, CraftBioTheme, KbRuntimeCache, ThemeMode, WindowConfig,
    build_viewport, dialogs_for_egui, launch_suite_tool, open_sequence_file, open_settings,
    open_structure_file, render_kb_sequence_brief, render_suite_ribbon_with_actions, save_file,
    status_bar, theme_toggle_button, titlebar_pref,
};
use design::DesignStudio;
use eframe::egui;
use miniapps::{ALL_MINI_APPS, MiniAppId, WorkspaceWindows, mini_app_meta, render_mini_app_header};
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
use serde::{Deserialize, Serialize};
use tutorials::{TutorialAction, TutorialState, built_in_tutorials};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
struct SeqPrefs {
    ui: CommonUiPrefs,
    classic_tab_mode: bool,
    vector_id: String,
    include_tag: bool,
    last_dir: String,
}

impl Default for SeqPrefs {
    fn default() -> Self {
        Self {
            ui: CommonUiPrefs::default(),
            classic_tab_mode: false,
            vector_id: "pet28_sumo".to_string(),
            include_tag: true,
            last_dir: String::new(),
        }
    }
}

impl Settings for SeqPrefs {
    const APP_ID: &'static str = "seqcraft";
    const SCHEMA_VERSION: u32 = 1;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SeqDialogAction {
    OpenFastaBiophysics,
    OpenFastaMsa,
    OpenTemplatePdb,
    SaveModelPdb,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SeqTab {
    Biophysics,
    MsaEvolution,
    Homology,
    Cloning,
    Design,
    KbTarget,
}

struct SeqCraftApp {
    tab: SeqTab,
    workspace: WorkspaceWindows,
    tutorial_state: TutorialState,
    design: DesignStudio,
    settings: SettingsStore<SeqPrefs>,
    dialogs: Dialogs<SeqDialogAction>,
    kb_cache: KbRuntimeCache,
    kb_target_query: String,
    dark_mode: bool,
    use_system_titlebar: bool,
    applied_theme: Option<ThemeMode>,
    last_dir: String,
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
        let ctx = egui::Context::default();
        let (settings, _report) = SettingsStore::<SeqPrefs>::open(Location::Memory);
        Self::new(&ctx, settings)
    }
}

impl SeqCraftApp {
    fn new(ctx: &egui::Context, settings: SettingsStore<SeqPrefs>) -> Self {
        let saved = settings.get().clone();
        let initial_mode = ThemeMode::from_dark(saved.ui.dark_mode);
        CraftBioTheme::new(initial_mode, AppAccent::SEQ_INDIGO).apply(ctx);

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

        let workspace = WorkspaceWindows {
            classic_tab_mode: saved.classic_tab_mode,
            ..Default::default()
        };

        let kb_cache = KbRuntimeCache::load_local();
        let kb_target_query = kb_cache
            .shared_context
            .as_ref()
            .and_then(|s| s.active_target.clone())
            .unwrap_or_else(|| "SOCS1".to_string());

        Self {
            tab: SeqTab::Biophysics,
            workspace,
            tutorial_state: TutorialState::default(),
            design: DesignStudio::default(),
            settings,
            dialogs: dialogs_for_egui(ctx),
            kb_cache,
            kb_target_query,
            dark_mode: saved.ui.dark_mode,
            use_system_titlebar: saved.ui.use_system_titlebar,
            applied_theme: Some(initial_mode),
            last_dir: saved.last_dir,
            _link_server: link,
            status_line: format!(
                "SeqCraft v{} listo — diseña candidatos aquí; construye en GeneCraft; estructura en BiomolCraft.",
                env!("CARGO_PKG_VERSION")
            ),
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
            vector_id: if saved.vector_id.is_empty() {
                "pet28_sumo".to_string()
            } else {
                saved.vector_id
            },
            include_tag: saved.include_tag,
            sdm_input: "I16E".to_string(),
            cloning_report: None,
        }
    }

    fn start_dir(&self) -> Option<&Path> {
        let trimmed = self.last_dir.trim();
        (!trimmed.is_empty()).then(|| Path::new(trimmed))
    }

    fn remember_parent_dir(&mut self, path: &Path) {
        if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            self.last_dir = parent.display().to_string();
        }
    }

    fn process_dialog_answers(&mut self) {
        for (action, answer) in self.dialogs.take_answers() {
            match (action, answer) {
                (SeqDialogAction::OpenFastaBiophysics, Answer::Paths(paths)) => {
                    if let Some(path) = paths.into_iter().next() {
                        self.remember_parent_dir(&path);
                        match std::fs::read_to_string(&path)
                            .map_err(|e| e.to_string())
                            .and_then(|raw| {
                                parse_fasta_records(&raw, false).map_err(|e| e.to_string())
                            }) {
                            Ok(recs) if !recs.is_empty() => {
                                self.seq_id.clone_from(&recs[0].id);
                                self.seq_input.clone_from(&recs[0].sequence);
                                self.run_biophysics_now();
                            }
                            Ok(_) => {
                                self.status_line =
                                    format!("Sin secuencias FASTA en {}", path.display());
                            }
                            Err(e) => {
                                self.status_line = format!("Error leyendo FASTA: {e}");
                            }
                        }
                    }
                }
                (SeqDialogAction::OpenFastaMsa, Answer::Paths(paths)) => {
                    if let Some(path) = paths.into_iter().next() {
                        self.remember_parent_dir(&path);
                        match std::fs::read_to_string(&path) {
                            Ok(raw) => {
                                self.msa_fasta = raw;
                                self.run_msa_evolution_now();
                            }
                            Err(e) => {
                                self.status_line = format!("Error leyendo multi-FASTA: {e}");
                            }
                        }
                    }
                }
                (SeqDialogAction::OpenTemplatePdb, Answer::Paths(paths)) => {
                    if let Some(path) = paths.into_iter().next() {
                        self.remember_parent_dir(&path);
                        self.template_pdb_path = path.display().to_string();
                        self.status_line =
                            format!("Plantilla 3D seleccionada -> {}", self.template_pdb_path);
                    }
                }
                (SeqDialogAction::SaveModelPdb, Answer::Saved { path, .. }) => {
                    self.remember_parent_dir(&path);
                    self.out_model_pdb = path.display().to_string();
                    self.status_line = format!("PDB de salida -> {}", self.out_model_pdb);
                }
                (SeqDialogAction::SaveModelPdb, Answer::Paths(paths)) => {
                    if let Some(path) = paths.into_iter().next() {
                        self.remember_parent_dir(&path);
                        self.out_model_pdb = path.display().to_string();
                        self.status_line = format!("PDB de salida -> {}", self.out_model_pdb);
                    }
                }
                (_, Answer::Cancelled) => {
                    self.status_line = "Selector de archivo cancelado.".to_string();
                }
                (_, Answer::Unavailable(why)) => {
                    self.status_line = format!("Diálogo nativo no disponible: {why}");
                }
                (_, Answer::Message(_) | Answer::Saved { .. }) => {}
            }
        }
    }

    fn sync_theme_and_prefs(&mut self, ctx: &egui::Context) {
        let mode = ThemeMode::from_dark(self.dark_mode);
        if self.applied_theme != Some(mode) {
            CraftBioTheme::new(mode, AppAccent::SEQ_INDIGO).apply(ctx);
            self.applied_theme = Some(mode);
        }
        self.settings.update(|prefs| {
            prefs.ui.dark_mode = self.dark_mode;
            prefs.ui.use_system_titlebar = self.use_system_titlebar;
            prefs.classic_tab_mode = self.workspace.classic_tab_mode;
            prefs.vector_id.clone_from(&self.vector_id);
            prefs.include_tag = self.include_tag;
            prefs.last_dir.clone_from(&self.last_dir);
        });
        let now = Instant::now();
        let tick = self.settings.tick(now);
        if let Some(due) = tick.next_deadline {
            ctx.request_repaint_after(due.saturating_duration_since(now));
        }
    }
    fn run_biophysics_now(&mut self) {
        match analyze_protein_biophysics(&self.seq_id, &self.seq_input) {
            Ok(r) => {
                self.status_line = format!(
                    "{}: {} aa, MW {:.1} Da, pI {:.2}, Solubilidad {:.0}%",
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

    fn run_msa_evolution_now(&mut self) {
        match parse_fasta_records(&self.msa_fasta, false)
            .and_then(|recs| build_msa_and_evolution(&recs))
        {
            Ok(evo) => {
                self.status_line = format!(
                    "MSA alineó {} homólogos ({} cols, ID medio {:.1}%, {} propuestas consenso).",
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

    fn run_cloning_now(&mut self) {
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
                let svg_path = format!("/tmp/{}_plasmid.svg", self.construct_name);
                let _ = std::fs::write(&svg_path, render_plasmid_map_svg(&rep));
                self.status_line = format!(
                    "Constructo {} ({} bp, CAI {:.3}, GC {:.1}%) — mapa plásmido -> {svg_path}",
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

    fn run_tutorial_action(&mut self, track_idx: usize, step_idx: usize, action: TutorialAction) {
        match action {
            TutorialAction::RunBiophysicsAnalysis => {
                self.workspace.open(MiniAppId::Biophysics);
                self.tab = SeqTab::Biophysics;
                self.run_biophysics_now();
                self.tutorial_state.mark_completed(
                    track_idx,
                    step_idx,
                    "Biofísica calculada: inspecciona MW, pI, solubilidad y alertas PTM en la mini-app flotante.".to_string(),
                );
            }
            TutorialAction::RunMsaConSurfAsr => {
                self.workspace.open(MiniAppId::MsaEvolution);
                self.tab = SeqTab::MsaEvolution;
                self.run_msa_evolution_now();
                self.tutorial_state.mark_completed(
                    track_idx,
                    step_idx,
                    "MSA progresivo, conservación ConSurf 1–9 y propuestas consenso/ASR calculados.".to_string(),
                );
            }
            TutorialAction::OpenHomologyStudio => {
                self.workspace.open(MiniAppId::Homology3D);
                self.tab = SeqTab::Homology;
                self.tutorial_state.mark_completed(
                    track_idx,
                    step_idx,
                    "Abierta la mini-app 'Homología 3D'. Carga una plantilla PDB/mmCIF para construir el modelo y enviarlo a BiomolCraft.".to_string(),
                );
            }
            TutorialAction::RunCodonCloningDemo => {
                self.workspace.open(MiniAppId::CloningBuild);
                self.tab = SeqTab::Cloning;
                self.run_cloning_now();
                self.tutorial_state.mark_completed(
                    track_idx,
                    step_idx,
                    "Constructo optimizado, primers SDM diseñados y mapa de plásmido SVG generado en /tmp.".to_string(),
                );
            }
        }
    }

    fn ui_tutorials_miniapp(&mut self, ui: &mut egui::Ui) {
        let tracks = built_in_tutorials();
        if tracks.is_empty() {
            return;
        }
        if self.tutorial_state.active_track_idx >= tracks.len() {
            self.tutorial_state.active_track_idx = 0;
        }
        let t_idx = self.tutorial_state.active_track_idx;

        ui.strong("Elige un tutorial interactivo de SeqCraft:");
        ui.horizontal_wrapped(|ui| {
            for (idx, tr) in tracks.iter().enumerate() {
                let done = self.tutorial_state.completed_in_track(idx, tr.steps.len());
                let lbl = format!("{} ({}/{})", tr.title, done, tr.steps.len());
                if ui
                    .selectable_label(idx == t_idx, lbl)
                    .on_hover_text(format!("Tutorial [{}]: {}", tr.id, tr.summary))
                    .clicked()
                {
                    self.tutorial_state.active_track_idx = idx;
                    self.tutorial_state.active_step_idx = 0;
                }
            }
        });

        let track = &tracks[self.tutorial_state.active_track_idx];
        let total_steps = track.steps.len();
        if self.tutorial_state.active_step_idx >= total_steps {
            self.tutorial_state.active_step_idx = 0;
        }
        let s_idx = self.tutorial_state.active_step_idx;
        let done_count = self
            .tutorial_state
            .completed_in_track(self.tutorial_state.active_track_idx, total_steps);
        let progress = (done_count as f32) / (total_steps.max(1) as f32);

        ui.separator();
        ui.horizontal(|ui| {
            ui.strong(track.title);
            ui.small(format!("(~{} min)", track.duration_min));
        });
        ui.small(track.summary);
        ui.add(
            egui::ProgressBar::new(progress)
                .text(format!("Progreso: {done_count} / {total_steps} pasos")),
        );

        let step = track.steps[s_idx].clone();
        ui.add_space(6.0);
        egui::Frame::group(ui.style())
            .corner_radius(egui::CornerRadius::same(8))
            .inner_margin(egui::Margin::symmetric(12, 10))
            .show(ui, |ui| {
                ui.heading(format!(
                    "Paso {} de {}: {}",
                    s_idx + 1,
                    total_steps,
                    step.title
                ));
                ui.add_space(4.0);
                ui.label(egui::RichText::new("Objetivo:").strong());
                ui.label(step.objective);
                ui.add_space(4.0);
                ui.label(egui::RichText::new("Qué observar en pantalla:").strong());
                ui.label(step.what_to_look_at);
                ui.add_space(8.0);
                ui.horizontal_wrapped(|ui| {
                    let run_btn = egui::Button::new(
                        egui::RichText::new(step.action_label)
                            .strong()
                            .color(egui::Color32::WHITE),
                    )
                    .fill(egui::Color32::from_rgb(4, 120, 87));
                    if ui.add(run_btn).clicked() {
                        self.run_tutorial_action(
                            self.tutorial_state.active_track_idx,
                            s_idx,
                            step.action,
                        );
                    }
                    if let Some(app_id) = step.related_app
                        && ui
                            .button(format!("Abrir {}", mini_app_meta(app_id).short_label))
                            .clicked()
                    {
                        self.workspace.open(app_id);
                    }
                });
            });

        ui.add_space(6.0);
        ui.colored_label(
            egui::Color32::from_rgb(52, 211, 153),
            &self.tutorial_state.last_feedback,
        );
    }

    fn ui_biophysics_section(&mut self, ui: &mut egui::Ui) {
        ui.heading("Biofísica Proteica, Solubilidad y Riesgos PTM");
        ui.horizontal_wrapped(|ui| {
            ui.label("ID:");
            ui.add(egui::TextEdit::singleline(&mut self.seq_id).desired_width(180.0));
            if ui.button("▶ Analizar Secuencia").clicked() {
                self.run_biophysics_now();
            }
            if ui.button("Abrir FASTA...").clicked() {
                self.dialogs.ask(
                    open_sequence_file(self.start_dir()),
                    SeqDialogAction::OpenFastaBiophysics,
                );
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

    fn ui_msa_evolution_section(&mut self, ui: &mut egui::Ui) {
        ui.heading("MSA Progresivo BLOSUM62 · ConSurf 1–9 · Consenso · ASR");
        ui.horizontal_wrapped(|ui| {
            if ui.button("▶ Ejecutar MSA + ConSurf + ASR").clicked() {
                self.run_msa_evolution_now();
            }
            if ui.button("Cargar multi-FASTA...").clicked() {
                self.dialogs.ask(
                    open_sequence_file(self.start_dir()),
                    SeqDialogAction::OpenFastaMsa,
                );
            }
        });
        ui.add(
            egui::TextEdit::multiline(&mut self.msa_fasta)
                .desired_rows(7)
                .desired_width(f32::INFINITY)
                .code_editor(),
        );
        if let Some(ref evo) = self.evo_report {
            ui.separator();
            ui.small("Conservación ConSurf (cian = variable 1–2 → magenta oscuro = ultraconservado 8–9):");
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

    fn ui_homology_section(&mut self, ui: &mut egui::Ui) {
        ui.heading("Modelado Comparativo 3D (Plantilla → Alineamiento → PDB 3D → QMEAN)");
        ui.horizontal_wrapped(|ui| {
            ui.label("Plantilla PDB/mmCIF:");
            ui.add(egui::TextEdit::singleline(&mut self.template_pdb_path).desired_width(240.0));
            if ui.button("Elegir...").clicked() {
                self.dialogs.ask(
                    open_structure_file(self.start_dir()),
                    SeqDialogAction::OpenTemplatePdb,
                );
            }
            ui.label("Cadena:");
            ui.add(egui::TextEdit::singleline(&mut self.template_chain).desired_width(36.0));
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("PDB de salida:");
            ui.add(egui::TextEdit::singleline(&mut self.out_model_pdb).desired_width(240.0));
            if ui.button("Guardar en...").clicked() {
                self.dialogs.ask(
                    save_file(
                        "Guardar modelo 3D PDB",
                        "seqcraft_homology_model.pdb",
                        "PDB files",
                        &["pdb"],
                        self.start_dir(),
                    ),
                    SeqDialogAction::SaveModelPdb,
                );
            }
            if ui.button("▶ Construir Modelo 3D").clicked() {
                let ch = self.template_chain.trim().chars().next().unwrap_or('A');
                match std::fs::read_to_string(self.template_pdb_path.trim())
                    .map_err(|e| e.to_string())
                    .and_then(|raw| {
                        parse_structure_auto("template", &raw).map_err(|e| e.to_string())
                    })
                    .and_then(|tpl| {
                        build_homology_model(&self.seq_id, &self.seq_input, &tpl, ch)
                            .map_err(|e| e.to_string())
                    }) {
                    Ok(rep) => {
                        let _ = std::fs::write(&self.out_model_pdb, &rep.model_pdb);
                        self.status_line = format!(
                            "Modelo guardado -> {} (ID {:.1}%, QMEAN {:.3})",
                            self.out_model_pdb, rep.sequence_identity_pct, rep.qmean_score_0_1
                        );
                        self.homology_report = Some(rep);
                    }
                    Err(e) => self.status_line = e,
                }
            }
            if self.homology_report.is_some()
                && ui.button("Enviar Modelo → BiomolCraft 3D").clicked()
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
                                    "Modelo enviado a BiomolCraft en vivo vía Craft Link v1."
                                        .to_string();
                            }
                            Err(e) => {
                                self.status_line = format!("Nota Craft Link: {e}");
                            }
                        }
                    }
                    Ok(_) => {
                        self.status_line =
                            "No se detectó BiomolCraft abierto (ábrelo primero para Craft Link)."
                                .to_string();
                    }
                    Err(e) => {
                        self.status_line = format!("Error buscando Craft Link: {e}");
                    }
                }
            }
        });
        if let Some(ref rep) = self.homology_report {
            ui.separator();
            ui.monospace(render_homology_markdown(rep));
        }
    }

    fn ui_cloning_section(&mut self, ui: &mut egui::Ui) {
        ui.heading("Optimización de Codones, Clonación en Vector y Primers SDM (DBTL Build)");
        ui.horizontal_wrapped(|ui| {
            ui.label("Constructo:");
            ui.add(egui::TextEdit::singleline(&mut self.construct_name).desired_width(140.0));
            ui.label("Vector:");
            egui::ComboBox::from_id_salt("vec_combo_seq")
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
            ui.checkbox(&mut self.include_tag, "Incluir Tag por defecto");
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("Mutaciones SDM:");
            ui.add(egui::TextEdit::singleline(&mut self.sdm_input).desired_width(140.0));
            if ui.button("▶ Optimizar Codones y Diseñar Primers").clicked() {
                self.run_cloning_now();
            }
        });
        if let Some(ref rep) = self.cloning_report {
            ui.separator();
            ui.monospace(render_cloning_markdown(rep));
        }
    }

    fn ui_overview_dashboard(&mut self, ui: &mut egui::Ui) {
        ui.heading("Mesa de Trabajo SeqCraft — Secuencia → Evolución → 3D → Clonación DBTL");
        ui.label("Abre cualquiera de las mini-aplicaciones flotantes desde la barra superior o desde las tarjetas inferiores. Todas se pueden mover, estirar y ampliar a pantalla casi completa.");
        ui.add_space(6.0);

        egui::Frame::group(ui.style())
            .corner_radius(egui::CornerRadius::same(8))
            .inner_margin(egui::Margin::symmetric(12, 8))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.strong(format!("Secuencia activa: {}", self.seq_id));
                    ui.separator();
                    ui.label(format!("{} aa", self.seq_input.trim().len()));
                    if let Some(ref b) = self.biophys_report {
                        ui.separator();
                        ui.colored_label(
                            egui::Color32::from_rgb(56, 189, 248),
                            format!(
                                "MW {:.1} Da | pI {:.2} | Solubilidad {:.0}%",
                                b.molecular_weight_da,
                                b.isoelectric_point_pi,
                                b.solubility_score_0_1 * 100.0
                            ),
                        );
                    }
                    if let Some(ref c) = self.cloning_report {
                        ui.separator();
                        ui.colored_label(
                            egui::Color32::from_rgb(251, 191, 36),
                            format!(
                                "Plásmido {} bp | CAI {:.3}",
                                c.total_plasmid_bp, c.codon_opt.cai_0_1
                            ),
                        );
                    }
                });
            });

        ui.add_space(8.0);
        ui.horizontal_wrapped(|ui| {
            for meta in ALL_MINI_APPS {
                let [r, g, b] = meta.accent_rgb;
                let accent = egui::Color32::from_rgb(r, g, b);
                egui::Frame::group(ui.style())
                    .stroke(egui::Stroke::new(1.2_f32, accent))
                    .corner_radius(egui::CornerRadius::same(8))
                    .inner_margin(egui::Margin::symmetric(10, 8))
                    .show(ui, |ui| {
                        ui.set_width(320.0);
                        ui.colored_label(accent, egui::RichText::new(meta.short_label).strong());
                        ui.small(meta.what_it_does);
                        ui.add_space(4.0);
                        let is_open = self.workspace.open_apps.contains(&meta.id);
                        let btn_lbl = if is_open {
                            "Enfocar / Cerrar ventana"
                        } else {
                            "Abrir Mini-App flotante"
                        };
                        if ui.button(btn_lbl).clicked() {
                            self.workspace.toggle(meta.id);
                        }
                    });
            }
        });
    }

    fn render_floating_mini_apps(&mut self, ctx: &egui::Context) {
        let open_list: Vec<MiniAppId> = self.workspace.open_apps.iter().copied().collect();
        let screen = ctx.content_rect();

        for id in open_list {
            let meta = mini_app_meta(id);
            let mut is_open = true;
            let is_expanded = self.workspace.expanded_apps.contains(&id);
            let mut toggle_expand = false;

            let default_x = (screen.left() + meta.default_offset[0]).clamp(
                screen.left() + 24.0,
                (screen.right() - 420.0).max(screen.left() + 24.0),
            );
            let default_y = (screen.top() + meta.default_offset[1]).clamp(
                screen.top() + 72.0,
                (screen.bottom() - 320.0).max(screen.top() + 72.0),
            );

            let mut win = egui::Window::new(meta.window_title)
                .id(egui::Id::unique(("seqcraft_miniapp", id)))
                .open(&mut is_open)
                .movable(true)
                .resizable(true)
                .collapsible(true)
                .min_size(egui::vec2(380.0, 280.0))
                .default_pos(egui::pos2(default_x, default_y))
                .default_size(egui::vec2(meta.default_size[0], meta.default_size[1]));

            if is_expanded {
                win = win.fixed_size(egui::vec2(
                    (screen.width() * 0.86).max(640.0),
                    (screen.height() * 0.80).max(480.0),
                ));
            }

            win.show(ctx, |ui| {
                if render_mini_app_header(ui, meta, is_expanded) {
                    toggle_expand = true;
                }
                egui::ScrollArea::vertical()
                    .id_salt(("seqcraft_miniapp_scroll", id))
                    .show(ui, |ui| match id {
                        MiniAppId::Tutorials => self.ui_tutorials_miniapp(ui),
                        MiniAppId::Biophysics => self.ui_biophysics_section(ui),
                        MiniAppId::MsaEvolution => self.ui_msa_evolution_section(ui),
                        MiniAppId::Homology3D => self.ui_homology_section(ui),
                        MiniAppId::CloningBuild => self.ui_cloning_section(ui),
                        MiniAppId::Design => self.design.ui(ui, &mut self.status_line),
                    });
            });

            if toggle_expand {
                self.workspace.toggle_expand(id);
            }
            if !is_open {
                self.workspace.close(id);
            }
        }
    }
}

impl eframe::App for SeqCraftApp {
    fn ui(&mut self, ui: &mut egui::Ui, frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.process_dialog_answers();
        self.sync_theme_and_prefs(&ctx);

        egui::Panel::top("craftbio_suite_ribbon").show(ui, |ui| {
            let act = render_suite_ribbon_with_actions(ui, "seqcraft", &self.kb_cache.ribbon);
            if act.refresh_requested {
                self.kb_cache.reload();
                self.status_line = "CraftBio Suite registry & KB overlays recargados.".to_string();
            }
            if let Some(tool_id) = act.clicked_tool {
                match launch_suite_tool(&tool_id) {
                    Ok(msg) => self.status_line = msg,
                    Err(err) => self.status_line = format!("Suite launcher: {err}"),
                }
            }
        });

        egui::Panel::top("seq_top").show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    egui::RichText::new(format!("SeqCraft v{}", env!("CARGO_PKG_VERSION")))
                        .heading()
                        .strong()
                        .color(AppAccent::SEQ_INDIGO.color32()),
                );
                ui.separator();
                ui.strong("Mini-Apps:");
                for meta in ALL_MINI_APPS {
                    let is_open = self.workspace.open_apps.contains(&meta.id);
                    if ui
                        .selectable_label(is_open, meta.short_label)
                        .on_hover_text(format!(
                            "{}\n\nCuándo usarla: {}",
                            meta.what_it_does, meta.when_to_use
                        ))
                        .clicked()
                    {
                        self.workspace.toggle(meta.id);
                    }
                }
                ui.separator();
                ui.checkbox(
                    &mut self.workspace.classic_tab_mode,
                    "Modo pestañas clásico",
                );
                if !self.workspace.open_apps.is_empty()
                    && ui.small_button("Cerrar ventanas").clicked()
                {
                    self.workspace.open_apps.clear();
                    self.workspace.expanded_apps.clear();
                }
                ui.separator();
                let mut mode = ThemeMode::from_dark(self.dark_mode);
                if theme_toggle_button(ui, &mut mode) {
                    self.dark_mode = mode.is_dark();
                }
                if ui
                    .checkbox(&mut self.use_system_titlebar, "Barra sistema")
                    .on_hover_text("Usa la barra de título nativa del gestor (requiere reinicio)")
                    .changed()
                {
                    self.status_line =
                        "Preferencia de marco de ventana guardada (reinicia para aplicar)."
                            .to_string();
                }
            });
            if self.workspace.classic_tab_mode {
                ui.separator();
                ui.horizontal(|ui| {
                    ui.selectable_value(
                        &mut self.tab,
                        SeqTab::Biophysics,
                        "1. Biophysics & Solubility",
                    );
                    ui.selectable_value(
                        &mut self.tab,
                        SeqTab::MsaEvolution,
                        "2. MSA · ConSurf · ASR",
                    );
                    ui.selectable_value(&mut self.tab, SeqTab::Homology, "3. Homology Modeling");
                    ui.selectable_value(&mut self.tab, SeqTab::Cloning, "4. Codon Opt & Cloning");
                    ui.selectable_value(&mut self.tab, SeqTab::Design, "5. Candidatos & Pedido");
                    ui.selectable_value(&mut self.tab, SeqTab::KbTarget, "6. KB Target Brief");
                });
            }
        });

        status_bar(
            ui,
            "seq_bot",
            |ui| {
                ui.small(&self.status_line);
            },
            |ui| {
                if ui.small_button("📚 Tutoriales").clicked() {
                    self.workspace.open(MiniAppId::Tutorials);
                }
            },
        );

        egui::CentralPanel::default().show(ui, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| {
                if self.workspace.classic_tab_mode {
                    match self.tab {
                        SeqTab::Biophysics => self.ui_biophysics_section(ui),
                        SeqTab::MsaEvolution => self.ui_msa_evolution_section(ui),
                        SeqTab::Homology => self.ui_homology_section(ui),
                        SeqTab::Cloning => self.ui_cloning_section(ui),
                        SeqTab::Design => self.design.ui(ui, &mut self.status_line),
                        SeqTab::KbTarget => {
                            ui.horizontal(|ui| {
                                ui.label("Target symbol:");
                                ui.add(
                                    egui::TextEdit::singleline(&mut self.kb_target_query)
                                        .desired_width(140.0)
                                        .hint_text("e.g. SOCS1, KL, STAT3"),
                                );
                            });
                            let brief = kb_sequence_target_brief(
                                &self.kb_cache.kb,
                                &self.kb_target_query,
                                self.kb_cache.active_context(),
                            );
                            render_kb_sequence_brief(ui, &brief, AppAccent::SEQ_INDIGO.color32());
                        }
                    }
                } else {
                    self.ui_overview_dashboard(ui);
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        ui.label("KB Target Ortholog / Isoform Brief:");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.kb_target_query)
                                .desired_width(140.0)
                                .hint_text("e.g. SOCS1, KL, STAT3"),
                        );
                    });
                    let brief = kb_sequence_target_brief(
                        &self.kb_cache.kb,
                        &self.kb_target_query,
                        self.kb_cache.active_context(),
                    );
                    render_kb_sequence_brief(ui, &brief, AppAccent::SEQ_INDIGO.color32());
                }
            });
        });

        self.render_floating_mini_apps(&ctx);
        self.dialogs.show_pending(Some(frame));
    }

    fn on_exit(&mut self) {
        let _ = self.settings.flush();
    }
}

fn main() -> eframe::Result<()> {
    let (settings, _load_report) = open_settings::<SeqPrefs>();
    let use_system_titlebar = settings.get().ui.use_system_titlebar;
    let title = format!(
        "SeqCraft v{} — CraftBio Sequence, Evolution, Homology & Cloning Studio",
        env!("CARGO_PKG_VERSION")
    );
    let win_cfg = WindowConfig::new(&title, "SeqCraft", "SEQCRAFT")
        .with_size([1240.0, 820.0], [920.0, 620.0])
        .with_titlebar_pref(titlebar_pref(use_system_titlebar));
    let (viewport, _decision) = build_viewport(&win_cfg);
    let opts = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };
    eframe::run_native(
        "SeqCraft",
        opts,
        Box::new(move |cc| Ok(Box::new(SeqCraftApp::new(&cc.egui_ctx, settings)))),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seqcraft_gui_state_initializes_and_runs_tutorial_actions() {
        let mut app = SeqCraftApp::default();
        assert_eq!(app.seq_id, "MiS1_SOCS1_KIR");
        assert!(!app.msa_fasta.is_empty());
        assert!(app.workspace.open_apps.contains(&MiniAppId::Tutorials));

        app.run_tutorial_action(0, 0, TutorialAction::RunBiophysicsAnalysis);
        assert!(app.biophys_report.is_some());
        app.run_tutorial_action(1, 0, TutorialAction::RunMsaConSurfAsr);
        assert!(app.evo_report.is_some());
        app.run_tutorial_action(3, 0, TutorialAction::RunCodonCloningDemo);
        assert!(app.cloning_report.is_some());
    }

    #[test]
    fn seq_prefs_store_updates_in_memory() {
        let (mut store, _report) = SettingsStore::<SeqPrefs>::open(Location::Memory);
        assert!(!store.get().ui.dark_mode);
        assert_eq!(store.get().vector_id, "pet28_sumo");
        assert!(store.update(|p| {
            p.ui.dark_mode = true;
            p.classic_tab_mode = true;
            p.vector_id = "pcDNA3_1".to_string();
        }));
        assert!(store.get().ui.dark_mode);
        assert!(store.get().classic_tab_mode);
        assert_eq!(store.get().vector_id, "pcDNA3_1");
    }
}
