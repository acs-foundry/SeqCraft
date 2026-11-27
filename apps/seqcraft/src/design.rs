#![forbid(unsafe_code)]

//! Panel F4 de SeqCraft: primers de PCR, oligos, guías, pegRNA, auditoría local,
//! descriptor de pedido, handoff a GeneCraft y fetch externo bajo opt-in explícito.
//!
//! Toda la lógica es in-silico. No se contacta a proveedores, no se ejecuta ninguna
//! compra y no se afirma actividad biológica, eficacia de corte ni éxito de síntesis.
//! Los artefactos conservan `release_check: "pending"` para que GeneCraft reaplique
//! su `ComplianceGate`.

use eframe::egui;
use seq_cloning::{
    GeneCraftHandoff, PcrPrimerPair, VendorOrder, build_genecraft_handoff, design_pcr_primer_pair,
    prepare_vendor_order, render_pcr_primer_markdown, render_vendor_order_markdown,
};
use seq_design::{
    GuideCandidate, MirnaMode, Nuclease, OfftargetAudit, OligoCandidate, OligoModality,
    PegRnaCandidate, audit_offtarget, design_aso, design_guide, design_mirna, design_pegrna,
    design_shrna, design_sirna, render_guides_markdown, render_offtarget_markdown,
    render_oligo_markdown, render_pegrna_markdown,
};
use seq_fetch::{ExternalRecord, ExternalSource, fetch_external_record, parse_payload};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DesignSubTab {
    #[default]
    Primers,
    Oligos,
    Guides,
    Offtarget,
    Fetch,
}

const DEMO_TEMPLATE: &str = "GAATTCCCCGGGATCCAAACTCTAGAAAGGCCTTAA";
const DEMO_OLIGO: &str = "TAGCAGCACGTAAATATTGG";

fn demo_template() -> String {
    DEMO_TEMPLATE.repeat(4)
}

fn parse_usize_or(raw: &str, fallback: usize) -> usize {
    raw.trim().parse::<usize>().unwrap_or(fallback)
}

fn parse_usize_f64(raw: &str, fallback: f64) -> f64 {
    raw.trim().parse::<f64>().unwrap_or(fallback)
}

/// Estado de la mesa de diseño. Se guarda en memoria; la GUI no escribe ficheros
/// salvo que el usuario pulse explícitamente «Guardar JSON».
#[derive(Debug, Clone)]
pub struct DesignStudio {
    pub subtab: DesignSubTab,
    pub out_json_path: String,

    primer_name: String,
    primer_template: String,
    primer_start: String,
    primer_end: String,
    primer_tm: String,
    primer_pair: Option<PcrPrimerPair>,
    vendor_hint: String,
    vendor_order: Option<VendorOrder>,
    handoff_insert: String,
    handoff: Option<GeneCraftHandoff>,

    oligo_modality: String,
    oligo_name: String,
    oligo_seq: String,
    oligo_target: String,
    oligo_loop: String,
    oligo: Option<OligoCandidate>,

    guide_name: String,
    guide_template: String,
    guide_nuclease: String,
    guide_max: String,
    guides: Vec<GuideCandidate>,
    peg_name: String,
    peg_spacer: String,
    peg_pbs: String,
    peg_rt: String,
    peg_nuclease: String,
    peg: Option<PegRnaCandidate>,

    offtarget_query: String,
    offtarget_fasta: String,
    seed_start: String,
    seed_end: String,
    max_mismatches: String,
    pam_filter: String,
    audit: Option<OfftargetAudit>,

    fetch_source: String,
    fetch_accession: String,
    fetch_payload: String,
    fetch_allow_network: bool,
    fetch_record: Option<ExternalRecord>,
}

impl Default for DesignStudio {
    fn default() -> Self {
        Self {
            subtab: DesignSubTab::Primers,
            out_json_path: "/tmp/seqcraft_design.json".to_string(),

            primer_name: "demo_amplicon".to_string(),
            primer_template: demo_template(),
            primer_start: "10".to_string(),
            primer_end: "140".to_string(),
            primer_tm: "60".to_string(),
            primer_pair: None,
            vendor_hint: "proveedor_local".to_string(),
            vendor_order: None,
            handoff_insert: DEMO_TEMPLATE.to_string(),
            handoff: None,

            oligo_modality: "sirna".to_string(),
            oligo_name: "candidato_oligo".to_string(),
            oligo_seq: DEMO_OLIGO.to_string(),
            oligo_target: String::new(),
            oligo_loop: "TTCGAAT".to_string(),
            oligo: None,

            guide_name: "demo_guide".to_string(),
            guide_template: demo_template(),
            guide_nuclease: "spcas9".to_string(),
            guide_max: "8".to_string(),
            guides: Vec::new(),
            peg_name: "demo_pegrna".to_string(),
            peg_spacer: DEMO_OLIGO.to_string(),
            peg_pbs: "ACGTACGTAC".to_string(),
            peg_rt: "ACGTACGTACGTACGT".to_string(),
            peg_nuclease: "spcas9".to_string(),
            peg: None,

            offtarget_query: DEMO_OLIGO.to_string(),
            offtarget_fasta: format!(
                ">pam_hit\n{}TGG\n>no_hit\n{}\n",
                DEMO_OLIGO, "ACGTACGTACGTACGTACGT"
            ),
            seed_start: "2".to_string(),
            seed_end: "8".to_string(),
            max_mismatches: "0".to_string(),
            pam_filter: "spcas9".to_string(),
            audit: None,

            fetch_source: "uniprot".to_string(),
            fetch_accession: "P0DTC2".to_string(),
            fetch_payload: String::new(),
            fetch_allow_network: false,
            fetch_record: None,
        }
    }
}

impl DesignStudio {
    fn run_primers(&mut self, status: &mut String) {
        match design_pcr_primer_pair(
            &self.primer_name,
            &self.primer_template,
            parse_usize_or(&self.primer_start, 1),
            parse_usize_or(&self.primer_end, 0),
            parse_usize_f64(&self.primer_tm, 60.0),
        ) {
            Ok(pair) => {
                *status = format!(
                    "Primers {} listos: amplicón {} bp, F {} nt / R {} nt. Sin búsqueda genómica.",
                    pair.name, pair.amplicon_bp, pair.forward.length_nt, pair.reverse.length_nt
                );
                self.vendor_order = None;
                self.handoff = None;
                self.primer_pair = Some(pair);
            }
            Err(e) => *status = e.to_string(),
        }
    }

    fn run_vendor_order(&mut self, status: &mut String) {
        let Some(ref pair) = self.primer_pair else {
            *status = "Diseña primero un par de primers.".to_string();
            return;
        };
        self.vendor_order = Some(prepare_vendor_order(pair, &self.vendor_hint));
        *status =
            "Descriptor de pedido creado (descriptor_only): no se contacta ni compra.".to_string();
    }

    fn run_handoff(&mut self, status: &mut String) {
        let Some(ref pair) = self.primer_pair else {
            *status = "Diseña primero un par de primers.".to_string();
            return;
        };
        match build_genecraft_handoff(pair, &self.handoff_insert) {
            Ok(handoff) => {
                *status = format!(
                    "Handoff listo: {} bp, release_check='{}'. GeneCraft volverá a aplicar su gate.",
                    handoff.amplicon_bp, handoff.release_check
                );
                self.handoff = Some(handoff);
            }
            Err(e) => *status = e.to_string(),
        }
    }

    fn run_oligo(&mut self, status: &mut String) {
        let target = if self.oligo_target.trim().is_empty() {
            None
        } else {
            Some(self.oligo_target.trim())
        };
        let parsed = match OligoModality::parse(&self.oligo_modality) {
            Ok(m) => m,
            Err(e) => {
                *status = e.to_string();
                return;
            }
        };
        let result = match parsed {
            OligoModality::Sirna => design_sirna(&self.oligo_name, &self.oligo_seq, target),
            OligoModality::Aso => design_aso(&self.oligo_name, &self.oligo_seq, target),
            OligoModality::MirnaMimic => {
                design_mirna(&self.oligo_name, &self.oligo_seq, MirnaMode::Mimic, target)
            }
            OligoModality::MirnaAntagomir => design_mirna(
                &self.oligo_name,
                &self.oligo_seq,
                MirnaMode::Antagomir,
                target,
            ),
            OligoModality::Shrna => {
                design_shrna(&self.oligo_name, &self.oligo_seq, &self.oligo_loop)
            }
        };
        match result {
            Ok(oligo) => {
                *status = format!(
                    "Oligo {} ({}) preparado: {} nt, GC {:.1}%. Sin afirmación de actividad.",
                    oligo.name,
                    oligo.modality.as_str(),
                    oligo.scores.length_nt,
                    oligo.scores.gc_pct
                );
                self.oligo = Some(oligo);
            }
            Err(e) => *status = e.to_string(),
        }
    }

    fn run_guides(&mut self, status: &mut String) {
        let nuclease = match Nuclease::parse(&self.guide_nuclease) {
            Ok(n) => n,
            Err(e) => {
                *status = e.to_string();
                return;
            }
        };
        match design_guide(
            &self.guide_name,
            &self.guide_template,
            nuclease,
            parse_usize_or(&self.guide_max, 8),
        ) {
            Ok(guides) => {
                *status = format!(
                    "{} guías {} localizadas (PAM {}). No se afirma eficiencia de corte.",
                    guides.len(),
                    nuclease.as_str(),
                    nuclease.pam_pattern()
                );
                self.guides = guides;
            }
            Err(e) => *status = e.to_string(),
        }
    }

    fn run_pegrna(&mut self, status: &mut String) {
        let nuclease = match Nuclease::parse(&self.peg_nuclease) {
            Ok(n) => n,
            Err(e) => {
                *status = e.to_string();
                return;
            }
        };
        match design_pegrna(
            &self.peg_name,
            &self.peg_spacer,
            &self.peg_pbs,
            &self.peg_rt,
            nuclease,
        ) {
            Ok(peg) => {
                *status = format!(
                    "pegRNA {} descriptor: {} nt totales. Sin predicción de edición.",
                    peg.name, peg.total_nt
                );
                self.peg = Some(peg);
            }
            Err(e) => *status = e.to_string(),
        }
    }

    fn run_offtarget(&mut self, status: &mut String) {
        let pam = match self.pam_filter.trim().to_ascii_lowercase().as_str() {
            "none" | "" | "ninguno" => None,
            raw => match Nuclease::parse(raw) {
                Ok(n) => Some(n),
                Err(e) => {
                    *status = e.to_string();
                    return;
                }
            },
        };
        match audit_offtarget(
            &self.offtarget_query,
            &self.offtarget_fasta,
            parse_usize_or(&self.seed_start, 2),
            parse_usize_or(&self.seed_end, 8),
            parse_usize_or(&self.max_mismatches, 0),
            pam,
        ) {
            Ok(audit) => {
                *status = format!(
                    "Auditoría local: {} registros, {} hits. 0 hits solo significa 0 coincidencias en esta FASTA.",
                    audit.records_scanned,
                    audit.hits.len()
                );
                self.audit = Some(audit);
            }
            Err(e) => *status = e.to_string(),
        }
    }

    fn run_fetch(&mut self, status: &mut String) {
        let source = match ExternalSource::parse(&self.fetch_source) {
            Ok(s) => s,
            Err(e) => {
                *status = e.to_string();
                return;
            }
        };
        let payload = if self.fetch_payload.trim().is_empty() {
            None
        } else {
            Some(self.fetch_payload.as_str())
        };
        let record = match (self.fetch_allow_network, payload) {
            (true, Some(_)) => {
                *status = "Usa payload_text O opt-in de red, no ambos.".to_string();
                return;
            }
            (false, None) => {
                *status =
                    "Sin red: pega un payload guardado o marca el opt-in explícito.".to_string();
                return;
            }
            (true, None) => fetch_external_record(source, &self.fetch_accession, true),
            (false, Some(text)) => parse_payload(source, &self.fetch_accession, text),
        };
        match record {
            Ok(rec) => {
                *status = format!(
                    "Registro {} de {}: {} nt/aa, network_used={}, sha256={}…",
                    rec.accession,
                    rec.source,
                    rec.sequence.len(),
                    rec.network_used,
                    &rec.content_sha256[..12]
                );
                self.fetch_record = Some(rec);
            }
            Err(e) => *status = e.to_string(),
        }
    }

    /// Serializa el artefacto visible en la pestaña activa. Nunca se llama automáticamente.
    pub fn save_current_json(&self, status: &mut String) {
        let payload = match self.subtab {
            DesignSubTab::Primers => match (&self.vendor_order, &self.handoff, &self.primer_pair) {
                (Some(o), _, _) => serde_json::to_string_pretty(o),
                (_, Some(h), _) => serde_json::to_string_pretty(h),
                (_, _, Some(p)) => serde_json::to_string_pretty(p),
                _ => {
                    *status = "No hay ningún artefacto de primers para guardar.".to_string();
                    return;
                }
            },
            DesignSubTab::Oligos => match &self.oligo {
                Some(o) => serde_json::to_string_pretty(o),
                None => {
                    *status = "No hay ningún oligo para guardar.".to_string();
                    return;
                }
            },
            DesignSubTab::Guides => {
                if let Some(peg) = &self.peg {
                    serde_json::to_string_pretty(peg)
                } else if !self.guides.is_empty() {
                    serde_json::to_string_pretty(&self.guides)
                } else {
                    *status = "No hay guías ni pegRNA para guardar.".to_string();
                    return;
                }
            }
            DesignSubTab::Offtarget => match &self.audit {
                Some(a) => serde_json::to_string_pretty(a),
                None => {
                    *status = "No hay auditoría para guardar.".to_string();
                    return;
                }
            },
            DesignSubTab::Fetch => match &self.fetch_record {
                Some(r) => serde_json::to_string_pretty(r),
                None => {
                    *status = "No hay registro externo para guardar.".to_string();
                    return;
                }
            },
        };
        let result = payload
            .map_err(|e| e.to_string())
            .and_then(|s| std::fs::write(&self.out_json_path, s).map_err(|e| e.to_string()));
        match result {
            Ok(()) => {
                *status = format!("Artefacto guardado -> {}", self.out_json_path);
            }
            Err(e) => *status = format!("No se pudo guardar: {e}"),
        }
    }

    fn ui_tabs(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(
                &mut self.subtab,
                DesignSubTab::Primers,
                "🧵 Primers & Pedido",
            );
            ui.selectable_value(&mut self.subtab, DesignSubTab::Oligos, "🧬 Oligos");
            ui.selectable_value(&mut self.subtab, DesignSubTab::Guides, "✂️ Guías & pegRNA");
            ui.selectable_value(
                &mut self.subtab,
                DesignSubTab::Offtarget,
                "🔎 Off-target local",
            );
            ui.selectable_value(
                &mut self.subtab,
                DesignSubTab::Fetch,
                "🌐 Fetch bajo demanda",
            );
        });
        ui.separator();
    }

    fn ui_primers(&mut self, ui: &mut egui::Ui, status: &mut String) {
        ui.heading("Primers de PCR → Pedido / Handoff");
        ui.horizontal_wrapped(|ui| {
            ui.label("Nombre:");
            ui.add(egui::TextEdit::singleline(&mut self.primer_name).desired_width(130.0));
            ui.label("Inicio 1-based:");
            ui.add(egui::TextEdit::singleline(&mut self.primer_start).desired_width(56.0));
            ui.label("Fin:");
            ui.add(egui::TextEdit::singleline(&mut self.primer_end).desired_width(56.0));
            ui.label("Tm objetivo °C:");
            ui.add(egui::TextEdit::singleline(&mut self.primer_tm).desired_width(56.0));
        });
        ui.add(
            egui::TextEdit::multiline(&mut self.primer_template)
                .desired_rows(3)
                .desired_width(f32::INFINITY)
                .code_editor(),
        );
        if ui.button("▶ Diseñar primers (Tm SantaLucia)").clicked() {
            self.run_primers(status);
        }
        if let Some(ref pair) = self.primer_pair {
            ui.small(format!(
                "Amplicón {}-{} ({} bp) · release_check='{}'",
                pair.amplicon_start, pair.amplicon_end, pair.amplicon_bp, pair.release_check
            ));
            ui.monospace(render_pcr_primer_markdown(pair));
            ui.separator();
        }
        ui.horizontal_wrapped(|ui| {
            ui.label("Hint proveedor (no vinculante):");
            ui.add(egui::TextEdit::singleline(&mut self.vendor_hint).desired_width(160.0));
            if ui.button("🧾 Crear descriptor de pedido").clicked() {
                self.run_vendor_order(status);
            }
        });
        if let Some(ref order) = self.vendor_order {
            ui.monospace(render_vendor_order_markdown(order));
        }
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.label("Insert para GeneCraft:");
            ui.add(egui::TextEdit::singleline(&mut self.handoff_insert).desired_width(260.0));
            if ui.button("🔗 Emitir handoff a GeneCraft").clicked() {
                self.run_handoff(status);
            }
        });
        if let Some(ref handoff) = self.handoff {
            ui.monospace(format!(
                "# seqcraft.genecraft-handoff.v1\n\nInsert {} nt · {} bp · primers {} / {} · release_check='{}'\n\nGeneCraft reaplica su ComplianceGate; aquí solo se describe el ensamblaje in-silico.",
                handoff.insert_sequence.len(),
                handoff.amplicon_bp,
                handoff.forward_primer,
                handoff.reverse_primer,
                handoff.release_check
            ));
        }
    }

    fn ui_oligos(&mut self, ui: &mut egui::Ui, status: &mut String) {
        ui.heading("Oligos: siRNA · ASO · miRNA · shRNA");
        ui.horizontal_wrapped(|ui| {
            ui.label("Modalidad:");
            egui::ComboBox::from_id_salt("oligo_modality_f4")
                .selected_text(&self.oligo_modality)
                .show_ui(ui, |ui| {
                    for m in ["sirna", "aso", "mirna_mimic", "mirna_antagomir", "shrna"] {
                        ui.selectable_value(&mut self.oligo_modality, m.to_string(), m);
                    }
                });
            ui.label("Nombre:");
            ui.add(egui::TextEdit::singleline(&mut self.oligo_name).desired_width(130.0));
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("Secuencia (ADN; T→U para ARN):");
            ui.add(egui::TextEdit::singleline(&mut self.oligo_seq).desired_width(260.0));
            ui.label("Diana:");
            ui.add(egui::TextEdit::singleline(&mut self.oligo_target).desired_width(110.0));
            ui.label("Loop shRNA:");
            ui.add(egui::TextEdit::singleline(&mut self.oligo_loop).desired_width(90.0));
        });
        if ui.button("▶ Diseñar oligo candidato").clicked() {
            self.run_oligo(status);
        }
        if let Some(ref oligo) = self.oligo {
            ui.monospace(render_oligo_markdown(oligo));
        }
    }

    fn ui_guides(&mut self, ui: &mut egui::Ui, status: &mut String) {
        ui.heading("Guías CRISPR y pegRNA (descriptores locales)");
        ui.horizontal_wrapped(|ui| {
            ui.label("Nucleasa:");
            egui::ComboBox::from_id_salt("guide_nuclease_f4")
                .selected_text(&self.guide_nuclease)
                .show_ui(ui, |ui| {
                    ui.selectable_value(
                        &mut self.guide_nuclease,
                        "spcas9".to_string(),
                        "spcas9 · NGG",
                    );
                    ui.selectable_value(
                        &mut self.guide_nuclease,
                        "cas12a".to_string(),
                        "cas12a · TTTV",
                    );
                });
            ui.label("Nombre:");
            ui.add(egui::TextEdit::singleline(&mut self.guide_name).desired_width(130.0));
            ui.label("Máx:");
            ui.add(egui::TextEdit::singleline(&mut self.guide_max).desired_width(48.0));
        });
        ui.add(
            egui::TextEdit::multiline(&mut self.guide_template)
                .desired_rows(3)
                .desired_width(f32::INFINITY)
                .code_editor(),
        );
        if ui.button("▶ Escanear guías en ambas hebras").clicked() {
            self.run_guides(status);
        }
        if !self.guides.is_empty() {
            ui.monospace(render_guides_markdown(&self.guides));
        }
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.label("pegRNA — spacer:");
            ui.add(egui::TextEdit::singleline(&mut self.peg_spacer).desired_width(200.0));
            ui.label("PBS:");
            ui.add(egui::TextEdit::singleline(&mut self.peg_pbs).desired_width(110.0));
            ui.label("RT-template:");
            ui.add(egui::TextEdit::singleline(&mut self.peg_rt).desired_width(190.0));
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("Nombre:");
            ui.add(egui::TextEdit::singleline(&mut self.peg_name).desired_width(130.0));
            ui.label("Nucleasa:");
            egui::ComboBox::from_id_salt("peg_nuclease_f4")
                .selected_text(&self.peg_nuclease)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.peg_nuclease, "spcas9".to_string(), "spcas9");
                    ui.selectable_value(&mut self.peg_nuclease, "cas12a".to_string(), "cas12a");
                });
            if ui.button("▶ Describir pegRNA").clicked() {
                self.run_pegrna(status);
            }
        });
        if let Some(ref peg) = self.peg {
            ui.monospace(render_pegrna_markdown(peg));
        }
    }

    fn ui_offtarget(&mut self, ui: &mut egui::Ui, status: &mut String) {
        ui.heading("Auditoría local de off-target sobre tu FASTA");
        ui.horizontal_wrapped(|ui| {
            ui.label("Consulta:");
            ui.add(egui::TextEdit::singleline(&mut self.offtarget_query).desired_width(210.0));
            ui.label("Seed (0-based):");
            ui.add(egui::TextEdit::singleline(&mut self.seed_start).desired_width(48.0));
            ui.add(egui::TextEdit::singleline(&mut self.seed_end).desired_width(48.0));
            ui.label("Mismatches:");
            ui.add(egui::TextEdit::singleline(&mut self.max_mismatches).desired_width(48.0));
            ui.label("PAM:");
            egui::ComboBox::from_id_salt("offtarget_pam_f4")
                .selected_text(&self.pam_filter)
                .show_ui(ui, |ui| {
                    for p in ["spcas9", "cas12a", "none"] {
                        ui.selectable_value(&mut self.pam_filter, p.to_string(), p);
                    }
                });
        });
        ui.add(
            egui::TextEdit::multiline(&mut self.offtarget_fasta)
                .desired_rows(4)
                .desired_width(f32::INFINITY)
                .code_editor(),
        );
        if ui.button("▶ Auditar contra esta FASTA").clicked() {
            self.run_offtarget(status);
        }
        if let Some(ref audit) = self.audit {
            ui.monospace(render_offtarget_markdown(audit));
        }
        ui.colored_label(
            egui::Color32::from_rgb(251, 191, 36),
            "0 hits significa solo 0 coincidencias en la FASTA aportada, no ausencia de dianas en un genoma.",
        );
    }

    fn ui_fetch(&mut self, ui: &mut egui::Ui, status: &mut String) {
        ui.heading("Registros públicos: NCBI · UniProt · Ensembl (bajo demanda)");
        ui.horizontal_wrapped(|ui| {
            ui.label("Fuente:");
            egui::ComboBox::from_id_salt("fetch_source_f4")
                .selected_text(&self.fetch_source)
                .show_ui(ui, |ui| {
                    for s in ["ncbi", "uniprot", "ensembl"] {
                        ui.selectable_value(&mut self.fetch_source, s.to_string(), s);
                    }
                });
            ui.label("Accession:");
            ui.add(egui::TextEdit::singleline(&mut self.fetch_accession).desired_width(170.0));
        });
        ui.label("Payload guardado (opcional; se parsea sin abrir red):");
        ui.add(
            egui::TextEdit::multiline(&mut self.fetch_payload)
                .desired_rows(3)
                .desired_width(f32::INFINITY)
                .code_editor(),
        );
        ui.checkbox(
            &mut self.fetch_allow_network,
            "Autorizo explícitamente UNA petición HTTPS para esta consulta",
        );
        ui.colored_label(
            egui::Color32::from_rgb(251, 191, 36),
            "Sin este opt-in no hay red. No hay descarga en arranque, telemetría ni consulta automática.",
        );
        if ui.button("▶ Obtener registro").clicked() {
            self.run_fetch(status);
        }
        if let Some(ref rec) = self.fetch_record {
            ui.monospace(format!(
                "# seqcraft.external-record.v1\n\nFuente `{}` · accession `{}` · ID `{}` · {} {}\n\nnetwork_used: `{}` · sha256: `{}`\n\nEndpoint: `{}`\n\nSecuencia: `{}`\n\n> Captura con procedencia; no es una anotación validada ni una afirmación funcional.",
                rec.source,
                rec.accession,
                rec.source_record_id,
                rec.sequence.len(),
                rec.molecule,
                rec.network_used,
                rec.content_sha256,
                rec.endpoint,
                rec.sequence
            ));
        }
    }

    /// Dibuja el panel completo dentro de una ventana flotante o pestaña clásica.
    pub fn ui(&mut self, ui: &mut egui::Ui, status: &mut String) {
        self.ui_tabs(ui);
        egui::ScrollArea::vertical()
            .id_salt("seqcraft_design_inner_scroll")
            .show(ui, |ui| match self.subtab {
                DesignSubTab::Primers => self.ui_primers(ui, status),
                DesignSubTab::Oligos => self.ui_oligos(ui, status),
                DesignSubTab::Guides => self.ui_guides(ui, status),
                DesignSubTab::Offtarget => self.ui_offtarget(ui, status),
                DesignSubTab::Fetch => self.ui_fetch(ui, status),
            });
        ui.add_space(6.0);
        ui.horizontal_wrapped(|ui| {
            ui.label("Guardar JSON:");
            ui.add(egui::TextEdit::singleline(&mut self.out_json_path).desired_width(260.0));
            if ui.small_button("💾 Guardar artefacto visible").clicked() {
                self.save_current_json(status);
            }
        });
        ui.colored_label(
            egui::Color32::from_rgb(148, 163, 184),
            "Predicciones computacionales · release_check pendiente · sin compra, fabricación ni protocolo húmedo.",
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn f4_starts_offline_and_denies_fetch_without_opt_in() {
        let mut studio = DesignStudio::default();
        let mut status = String::new();
        assert!(!studio.fetch_allow_network);
        studio.run_fetch(&mut status);
        assert!(status.contains("Sin red"));
        assert!(studio.fetch_record.is_none());
    }

    #[test]
    fn f4_builds_primers_vendor_order_and_handoff() {
        let mut studio = DesignStudio::default();
        let mut status = String::new();
        studio.run_primers(&mut status);
        let pair = studio.primer_pair.as_ref();
        assert!(pair.is_some());
        assert_eq!(pair.map(|p| p.amplicon_bp), Some(131));
        studio.run_vendor_order(&mut status);
        assert_eq!(
            studio.vendor_order.as_ref().map(|o| o.status.as_str()),
            Some("descriptor_only")
        );
        studio.run_handoff(&mut status);
        assert_eq!(
            studio.handoff.as_ref().map(|h| h.release_check.as_str()),
            Some("pending")
        );
    }

    #[test]
    fn f4_builds_oligos_guides_pegrna_and_offtarget() {
        let mut studio = DesignStudio::default();
        let mut status = String::new();
        studio.run_oligo(&mut status);
        assert!(studio.oligo.is_some());
        studio.run_guides(&mut status);
        assert!(!studio.guides.is_empty());
        studio.run_pegrna(&mut status);
        assert!(studio.peg.is_some());
        studio.run_offtarget(&mut status);
        let audit = studio.audit.as_ref();
        assert!(audit.is_some());
        assert!(audit.map(|a| a.hits.len()) == Some(1));
    }

    #[test]
    fn f4_parses_saved_payload_without_network() {
        let mut studio = DesignStudio::default();
        let mut status = String::new();
        studio.fetch_payload = ">sp|P0DTC2|SPIKE_SARS2\nACDEFGHIKLMNPQRSTVWY\n".to_string();
        studio.run_fetch(&mut status);
        let rec = studio.fetch_record.as_ref();
        assert!(rec.is_some());
        assert!(!rec.map(|r| r.network_used).unwrap_or(true));
        assert_eq!(rec.map(|r| r.sequence.len()), Some(20));
    }
}
