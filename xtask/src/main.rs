#![forbid(unsafe_code)]

//! `xtask` — barandillas arquitectónicas de SeqCraft (`cargo xtask layers`).
//!
//! Comprueba que el workspace declara los lints obligatorios, que cada crate
//! hereda `[lints] workspace = true`, que prohibe `unsafe` y que las
//! dependencias internas respetan la capa (una capa solo depende de capas
//! inferiores). No compila código de dominio ni accede a la red.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::ExitCode;

#[derive(Debug, Clone, Copy)]
struct LayerSpec {
    name: &'static str,
    rel_dir: &'static str,
    layer: u8,
    role: &'static str,
}

const WORKSPACE_LAYERS: &[LayerSpec] = &[
    LayerSpec {
        name: "seq-core",
        rel_dir: "crates/seq-core",
        layer: 0,
        role: "IR y primitivas de secuencia",
    },
    LayerSpec {
        name: "seq-align",
        rel_dir: "crates/seq-align",
        layer: 1,
        role: "MSA, ConSurf y ASR",
    },
    LayerSpec {
        name: "seq-homology",
        rel_dir: "crates/seq-homology",
        layer: 2,
        role: "modelado comparativo 3D",
    },
    LayerSpec {
        name: "seq-design",
        rel_dir: "crates/seq-design",
        layer: 1,
        role: "oligos, guías y auditoría local",
    },
    LayerSpec {
        name: "seq-fetch",
        rel_dir: "crates/seq-fetch",
        layer: 2,
        role: "adaptadores externos bajo demanda",
    },
    LayerSpec {
        name: "seq-cloning",
        rel_dir: "crates/seq-cloning",
        layer: 2,
        role: "codones, primers y destino",
    },
    LayerSpec {
        name: "seqcraft-cli",
        rel_dir: "apps/seqcraft-cli",
        layer: 3,
        role: "CLI y MCP",
    },
    LayerSpec {
        name: "seqcraft",
        rel_dir: "apps/seqcraft",
        layer: 3,
        role: "GUI egui/eframe",
    },
    LayerSpec {
        name: "xtask",
        rel_dir: "xtask",
        layer: 4,
        role: "verificación arquitectónica",
    },
];

const REQUIRED_LINT_LINES: &[&str] = &[
    "unsafe_code = \"forbid\"",
    "unwrap_used = \"deny\"",
    "expect_used = \"deny\"",
    "panic = \"deny\"",
    "unimplemented = \"deny\"",
    "todo = \"deny\"",
    "unreachable = \"deny\"",
];

fn read(path: &Path) -> Result<String, String> {
    fs::read_to_string(path).map_err(|e| format!("no se puede leer {}: {e}", path.display()))
}

fn section_keys(manifest: &str, section: &str) -> Vec<String> {
    let mut inside = false;
    let mut keys = Vec::new();
    for raw in manifest.lines() {
        let line = raw.trim();
        if line.starts_with('[') {
            inside = line == section;
            continue;
        }
        if inside
            && !line.is_empty()
            && !line.starts_with('#')
            && let Some((key, _)) = line.split_once('=')
        {
            keys.push(key.trim().to_string());
        }
    }
    keys
}

fn inherits_workspace_lints(manifest: &str) -> bool {
    let mut inside = false;
    for raw in manifest.lines() {
        let line = raw.trim();
        if line.starts_with('[') {
            inside = line == "[lints]";
            continue;
        }
        if inside && line.replace(' ', "") == "workspace=true" {
            return true;
        }
    }
    false
}

fn forbids_unsafe(source: &str) -> bool {
    source
        .lines()
        .take(10)
        .any(|line| line.trim() == "#![forbid(unsafe_code)]")
}

fn check_layers() -> Result<(), String> {
    let workspace = read(Path::new("Cargo.toml"))?;
    let mut errors = Vec::new();

    for required in REQUIRED_LINT_LINES {
        if !workspace.lines().any(|line| line.trim() == *required) {
            errors.push(format!(
                "lint obligatorio ausente en Cargo.toml: {required}"
            ));
        }
    }

    let specs: BTreeMap<&str, &LayerSpec> = WORKSPACE_LAYERS
        .iter()
        .map(|spec| (spec.name, spec))
        .collect();

    println!("| Crate | Capa | Rol | Dependencias internas |");
    println!("|---|---:|---|---|");

    for spec in WORKSPACE_LAYERS {
        let dir = Path::new(spec.rel_dir);
        let manifest = match read(&dir.join("Cargo.toml")) {
            Ok(text) => text,
            Err(e) => {
                errors.push(e);
                continue;
            }
        };
        if !inherits_workspace_lints(&manifest) {
            errors.push(format!("{}: falta `[lints] workspace = true`", spec.name));
        }

        let source_name = if spec.rel_dir.starts_with("apps/") || spec.name == "xtask" {
            "src/main.rs"
        } else {
            "src/lib.rs"
        };
        match read(&dir.join(source_name)) {
            Ok(source) => {
                if !forbids_unsafe(&source) {
                    errors.push(format!("{}: falta `#![forbid(unsafe_code)]`", spec.name));
                }
            }
            Err(e) => errors.push(e),
        }

        let mut internal = Vec::new();
        for key in section_keys(&manifest, "[dependencies]") {
            let dep = key.split('.').next().unwrap_or(&key).trim_matches('"');
            if let Some(dep_spec) = specs.get(dep) {
                internal.push(dep.to_string());
                if dep_spec.layer >= spec.layer {
                    errors.push(format!(
                        "{} (L{}) no puede depender de {} (L{})",
                        spec.name, spec.layer, dep, dep_spec.layer
                    ));
                }
            }
        }
        let deps = if internal.is_empty() {
            "—".to_string()
        } else {
            internal.join(", ")
        };
        println!(
            "| `{}` | L{} | {} | {} |",
            spec.name, spec.layer, spec.role, deps
        );
    }

    if errors.is_empty() {
        println!(
            "\nOK: {} crates, 0 violaciones de capa.",
            WORKSPACE_LAYERS.len()
        );
        Ok(())
    } else {
        Err(errors.join("\n"))
    }
}

fn main() -> ExitCode {
    let result = match std::env::args().nth(1).as_deref() {
        None | Some("layers") | Some("check") => check_layers(),
        Some(other) => Err(format!(
            "comando xtask desconocido '{other}' (usa `layers`)"
        )),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}
