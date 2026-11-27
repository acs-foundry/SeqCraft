//! Interactive In-App Guided Tutorials for SeqCraft.

use std::collections::BTreeSet;

use crate::miniapps::MiniAppId;

/// Live action triggered when clicking "▶ Ejecutar este paso ahora" inside a tutorial step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TutorialAction {
    RunBiophysicsAnalysis,
    RunMsaConSurfAsr,
    OpenHomologyStudio,
    RunCodonCloningDemo,
}

/// One guided tutorial step.
#[derive(Debug, Clone)]
pub struct TutorialStep {
    pub title: &'static str,
    pub objective: &'static str,
    pub what_to_look_at: &'static str,
    pub action_label: &'static str,
    pub action: TutorialAction,
    pub related_app: Option<MiniAppId>,
}

/// Complete multi-step interactive tutorial track.
#[derive(Debug, Clone)]
pub struct TutorialTrack {
    pub id: &'static str,
    pub title: &'static str,
    pub duration_min: u8,
    pub summary: &'static str,
    pub steps: Vec<TutorialStep>,
}

/// Runtime state of SeqCraft's Interactive Tutorials mini-app.
#[derive(Debug, Clone)]
pub struct TutorialState {
    pub active_track_idx: usize,
    pub active_step_idx: usize,
    pub completed_steps: BTreeSet<(usize, usize)>,
    pub last_feedback: String,
}

impl Default for TutorialState {
    fn default() -> Self {
        Self {
            active_track_idx: 0,
            active_step_idx: 0,
            completed_steps: BTreeSet::new(),
            last_feedback: "Selecciona un tutorial y pulsa '▶ Ejecutar este paso ahora' para probar SeqCraft en vivo.".to_string(),
        }
    }
}

impl TutorialState {
    pub fn mark_completed(&mut self, track_idx: usize, step_idx: usize, feedback: String) {
        self.completed_steps.insert((track_idx, step_idx));
        self.last_feedback = feedback;
    }

    #[must_use]
    pub fn completed_in_track(&self, track_idx: usize, total_steps: usize) -> usize {
        (0..total_steps)
            .filter(|&s| self.completed_steps.contains(&(track_idx, s)))
            .count()
    }
}

/// Build the 4 curated interactive tutorials covering SeqCraft's complete DBTL sequence pipeline.
#[must_use]
pub fn built_in_tutorials() -> Vec<TutorialTrack> {
    vec![
        TutorialTrack {
            id: "biophysics_solubility",
            title: "1. Biofísica, Solubilidad y Riesgos PTM",
            duration_min: 2,
            summary: "Evalúa en segundos peso molecular, punto isoeléctrico (pI), solubilidad recombinante y motivos de inestabilidad química sobre el péptido/proteína activo.",
            steps: vec![TutorialStep {
                title: "Analizar la secuencia demo SOCS1-KIR",
                objective: "Abre la mini-app flotante 'Biofísica & Solubilidad' y ejecuta el análisis completo de propiedades físico-químicas y alertas PTM.",
                what_to_look_at: "Observa MW, pI, porcentaje de solubilidad y la tabla detallada en Markdown. Puedes arrastrar la ventana o pulsar '🗖 Ampliar ventana'.",
                action_label: "▶ Analizar Biofísica ahora",
                action: TutorialAction::RunBiophysicsAnalysis,
                related_app: Some(MiniAppId::Biophysics),
            }],
        },
        TutorialTrack {
            id: "msa_consurf_asr",
            title: "2. Evolución: MSA BLOSUM62, ConSurf 1–9 y ASR",
            duration_min: 3,
            summary: "Alinea ortólogos evolutivos, identifica posiciones ultraconservadas frente a variables y genera propuestas consenso y ancestrales (ASR).",
            steps: vec![TutorialStep {
                title: "Ejecutar MSA progresivo y mapa ConSurf 1–9",
                objective: "Alinea las 5 secuencias homólogas de SOCS1-KIR, calcula grados ConSurf 1–9 y reconstruye consenso/ancestro.",
                what_to_look_at: "En la mini-app 'MSA · ConSurf · ASR' verás la tira coloreada (cian = variable, magenta oscuro = ultraconservado grado 8–9) y las mutaciones consenso propuestas.",
                action_label: "▶ Ejecutar MSA + ConSurf + ASR",
                action: TutorialAction::RunMsaConSurfAsr,
                related_app: Some(MiniAppId::MsaEvolution),
            }],
        },
        TutorialTrack {
            id: "homology_3d_bridge",
            title: "3. Modelado por Homología 3D y Puente BiomolCraft",
            duration_min: 3,
            summary: "Aprende a generar un modelo 3D a partir de una plantilla PDB/mmCIF con evaluación QMEAN y enviarlo al visor 3D de BiomolCraft vía Craft Link v1.",
            steps: vec![TutorialStep {
                title: "Abrir el taller flotante de Homología 3D",
                objective: "Abre la mini-app 'Homología 3D' para configurar la plantilla PDB/mmCIF, la cadena de referencia y la ruta de salida del modelo 3D.",
                what_to_look_at: "Una vez generado el modelo con QMEAN, el botón 'Send Model → BiomolCraft 3D' lo abrirá automáticamente si BiomolCraft está abierto.",
                action_label: "▶ Abrir Mini-App Homología 3D",
                action: TutorialAction::OpenHomologyStudio,
                related_app: Some(MiniAppId::Homology3D),
            }],
        },
        TutorialTrack {
            id: "codon_cloning_dbtl",
            title: "4. Optimización de Codones, Clonación y Primers SDM",
            duration_min: 3,
            summary: "Cierra la fase Build (DBTL): optimiza codones para expresión (CAI/GC%), selecciona vector con tag SUMO, diseña primers de mutagénesis I16E y genera mapa de plásmido SVG.",
            steps: vec![TutorialStep {
                title: "Diseñar constructo MiS1_SUMO en pET28-SUMO + primer I16E",
                objective: "Ejecuta la optimización de codones, diseño de oligos/primers de clonación y exportación automática del mapa de plásmido SVG.",
                what_to_look_at: "Revisa longitud total en bp, índice CAI, GC%, tabla de primers y la ruta del mapa SVG generado en la mini-app 'Codones & Clonación'.",
                action_label: "▶ Optimizar Codones y Diseñar Clonación",
                action: TutorialAction::RunCodonCloningDemo,
                related_app: Some(MiniAppId::CloningBuild),
            }],
        },
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seqcraft_tutorials_cover_four_tracks() {
        let tracks = built_in_tutorials();
        assert_eq!(tracks.len(), 4);
        for t in &tracks {
            assert!(!t.id.is_empty());
            assert!(!t.steps.is_empty());
        }
        let mut st = TutorialState::default();
        st.mark_completed(0, 0, "ok".to_string());
        assert_eq!(st.completed_in_track(0, tracks[0].steps.len()), 1);
    }
}
