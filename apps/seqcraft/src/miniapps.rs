//! Floating, movable, resizable & expandable Mini-Applications for SeqCraft.

use std::collections::BTreeSet;

use eframe::egui;

/// Identifier of each floating Mini-Application inside SeqCraft.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MiniAppId {
    Tutorials,
    Biophysics,
    MsaEvolution,
    Homology3D,
    CloningBuild,
    Design,
}

/// Descriptive metadata and plain-Spanish didactic documentation for each SeqCraft Mini-App.
#[derive(Debug, Clone, Copy)]
pub struct MiniAppMeta {
    pub id: MiniAppId,
    pub short_label: &'static str,
    pub window_title: &'static str,
    pub what_it_does: &'static str,
    pub when_to_use: &'static str,
    pub io_summary: &'static str,
    pub default_size: [f32; 2],
    pub default_offset: [f32; 2],
    pub accent_rgb: [u8; 3],
}

pub const ALL_MINI_APPS: &[MiniAppMeta] = &[
    MiniAppMeta {
        id: MiniAppId::Tutorials,
        short_label: "📚 Tutoriales",
        window_title: "📚 Tutoriales Interactivos de SeqCraft",
        what_it_does: "Guías paso a paso en español con ejecución en vivo sobre la secuencia activa y sus homólogos evolutivos.",
        when_to_use: "Ideal al iniciar SeqCraft o al explorar Biofísica, MSA/ConSurf/ASR, Modelado 3D y Clonación DBTL.",
        io_summary: "Entrada: secuencia demo o propia → Salida: práctica guiada en vivo y seguimiento de progreso.",
        default_size: [540.0, 520.0],
        default_offset: [36.0, 90.0],
        accent_rgb: [16, 185, 129],
    },
    MiniAppMeta {
        id: MiniAppId::Biophysics,
        short_label: "🧪 Biofísica & Solubilidad",
        window_title: "🧪 Biofísica Proteica, Solubilidad y Riesgos PTM",
        what_it_does: "Calcula peso molecular, punto isoeléctrico (pI), GRAVY, predicción de solubilidad en expresión recombinante y motivos de degradación/PTM (deamidación, oxidación, glicosilación).",
        when_to_use: "Como primer chequeo tras diseñar un binder, péptido o variante proteica antes de clonar o sintetizar.",
        io_summary: "Entrada: secuencia de aminoácidos → Salida: informe cuantitativo biofísico y alertas PTM.",
        default_size: [560.0, 540.0],
        default_offset: [84.0, 108.0],
        accent_rgb: [59, 130, 246],
    },
    MiniAppMeta {
        id: MiniAppId::MsaEvolution,
        short_label: "🧬 MSA · ConSurf · ASR",
        window_title: "🧬 Alineamiento MSA (BLOSUM62), ConSurf 1–9 y ASR",
        what_it_does: "Alinea homólogos proteicos, colorea conservación evolutiva ConSurf (1 variable → 9 ultraconservado), propone mutaciones consenso estabilizadoras y reconstruye secuencias ancestrales (ASR).",
        when_to_use: "Para detectar residuos críticos inmutables frente a posiciones tolerantes a ingeniería o termoestabilización.",
        io_summary: "Entrada: multi-FASTA de homólogos → Salida: tira interactiva ConSurf 1–9, propuestas consenso y ASR.",
        default_size: [620.0, 580.0],
        default_offset: [130.0, 122.0],
        accent_rgb: [168, 85, 247],
    },
    MiniAppMeta {
        id: MiniAppId::Homology3D,
        short_label: "🧊 Homología 3D",
        window_title: "🧊 Modelado Comparativo por Homología 3D y Puente a BiomolCraft",
        what_it_does: "Construye modelos 3D atómicos a partir de un molde PDB/mmCIF, evalúa calidad estructural QMEAN y transfiere el modelo en vivo al visor 3D de BiomolCraft vía Craft Link v1.",
        when_to_use: "Cuando dispones de una secuencia sin estructura cristalográfica y necesitas un modelo 3D rápido para inspección o docking.",
        io_summary: "Entrada: secuencia + plantilla PDB/mmCIF → Salida: modelo 3D (.pdb), QMEAN y envío a BiomolCraft.",
        default_size: [580.0, 520.0],
        default_offset: [176.0, 136.0],
        accent_rgb: [6, 182, 212],
    },
    MiniAppMeta {
        id: MiniAppId::CloningBuild,
        short_label: "🧫 Codones & Clonación",
        window_title: "🧫 Optimización de Codones, Clonación, Plásmido SVG y Primers SDM",
        what_it_does: "Optimiza codones (CAI, GC%) para el huésped del vector seleccionado, diseña constructos con tags de fusión (p. ej. pET28-SUMO), primers de mutagénesis dirigida (SDM) y mapa de plásmido SVG.",
        when_to_use: "En la etapa final DBTL (Build): para pasar del diseño in silico a la orden de síntesis genética o PCR en laboratorio.",
        io_summary: "Entrada: secuencia + vector + mutaciones SDM → Salida: ADN optimizado, primers, informe y mapa SVG.",
        default_size: [620.0, 560.0],
        default_offset: [222.0, 150.0],
        accent_rgb: [245, 158, 11],
    },
    MiniAppMeta {
        id: MiniAppId::Design,
        short_label: "🎯 Candidatos & Pedido",
        window_title: "🎯 Candidatos: Primers, Oligos, Guías, Off-target y Pedido",
        what_it_does: "Diseña primers de PCR, oligos (siRNA/ASO/miRNA/shRNA), guías CRISPR y pegRNA; audita off-target sobre tu FASTA; prepara descriptor de pedido y handoff a GeneCraft; consulta registros públicos solo con opt-in explícito.",
        when_to_use: "Cuando necesitas decidir QUÉ secuencia candidata sintetizar o pedir, antes de construir el constructo en GeneCraft.",
        io_summary: "Entrada: plantilla ADN / secuencia / FASTA local → Salida: IR JSON, informes Markdown, descriptor de pedido y handoff con release_check pendiente.",
        default_size: [680.0, 620.0],
        default_offset: [268.0, 164.0],
        accent_rgb: [239, 68, 68],
    },
];

/// Look up static metadata for a given SeqCraft Mini-App.
#[must_use]
pub fn mini_app_meta(id: MiniAppId) -> &'static MiniAppMeta {
    for m in ALL_MINI_APPS {
        if m.id == id {
            return m;
        }
    }
    &ALL_MINI_APPS[0]
}

/// Manages floating mini-app windows and optional classic tabbed layout in SeqCraft.
#[derive(Debug, Clone)]
pub struct WorkspaceWindows {
    pub open_apps: BTreeSet<MiniAppId>,
    pub expanded_apps: BTreeSet<MiniAppId>,
    pub classic_tab_mode: bool,
}

impl Default for WorkspaceWindows {
    fn default() -> Self {
        let mut open_apps = BTreeSet::new();
        open_apps.insert(MiniAppId::Tutorials);
        Self {
            open_apps,
            expanded_apps: BTreeSet::new(),
            classic_tab_mode: false,
        }
    }
}

impl WorkspaceWindows {
    pub fn open(&mut self, id: MiniAppId) {
        self.open_apps.insert(id);
    }

    pub fn close(&mut self, id: MiniAppId) {
        self.open_apps.remove(&id);
        self.expanded_apps.remove(&id);
    }

    pub fn toggle(&mut self, id: MiniAppId) {
        if self.open_apps.contains(&id) {
            self.close(id);
        } else {
            self.open(id);
        }
    }

    pub fn toggle_expand(&mut self, id: MiniAppId) {
        if self.expanded_apps.contains(&id) {
            self.expanded_apps.remove(&id);
        } else {
            self.expanded_apps.insert(id);
        }
    }
}

/// Paint a crisp plain-Spanish educational banner at the top of each floating mini-app.
pub fn render_mini_app_header(ui: &mut egui::Ui, meta: &MiniAppMeta, is_expanded: bool) -> bool {
    let mut toggle_expand_clicked = false;
    let [r, g, b] = meta.accent_rgb;
    let accent = egui::Color32::from_rgb(r, g, b);
    let bg = egui::Color32::from_rgba_unmultiplied(r, g, b, 24);

    egui::Frame::group(ui.style())
        .fill(bg)
        .stroke(egui::Stroke::new(1.2_f32, accent))
        .corner_radius(egui::CornerRadius::same(8))
        .inner_margin(egui::Margin::symmetric(10, 7))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.colored_label(
                    accent,
                    egui::RichText::new(meta.short_label).strong().size(13.5),
                );
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let lbl = if is_expanded {
                        "🗗 Tamaño normal"
                    } else {
                        "🗖 Ampliar ventana"
                    };
                    if ui
                        .small_button(lbl)
                        .on_hover_text(
                            "Alterna entre tamaño normal y ventana ampliada (también puedes arrastrar y estirar cualquier borde)",
                        )
                        .clicked()
                    {
                        toggle_expand_clicked = true;
                    }
                });
            });
            ui.label(egui::RichText::new(meta.what_it_does).size(12.0));
            ui.small(format!("Cuándo usarla: {}", meta.when_to_use));
            ui.small(format!("Flujo I/O: {}", meta.io_summary));
        });
    ui.add_space(4.0);
    toggle_expand_clicked
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seqcraft_workspace_windows_manages_open_and_expand() {
        let mut ws = WorkspaceWindows::default();
        assert!(ws.open_apps.contains(&MiniAppId::Tutorials));
        ws.open(MiniAppId::MsaEvolution);
        ws.toggle_expand(MiniAppId::MsaEvolution);
        assert!(ws.expanded_apps.contains(&MiniAppId::MsaEvolution));
        ws.toggle(MiniAppId::MsaEvolution);
        assert!(!ws.open_apps.contains(&MiniAppId::MsaEvolution));
        assert!(!ws.expanded_apps.contains(&MiniAppId::MsaEvolution));
    }

    #[test]
    fn all_seqcraft_miniapps_are_unique_and_documented() {
        let mut ids = BTreeSet::new();
        for m in ALL_MINI_APPS {
            assert!(ids.insert(m.id));
            assert!(!m.what_it_does.is_empty());
            assert!(!m.when_to_use.is_empty());
            assert!(!m.io_summary.is_empty());
        }
        assert_eq!(ids.len(), 6);
    }
}
