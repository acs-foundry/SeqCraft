# SeqCraft — Plan de construcción (esquema CraftBio)

Estado: **F0/F1 entregados localmente**, 2026-11-27.
Repo: `/home/acs/Datos/Projects/dev/data/SeqCraft` · `v1.0.0` · `MIT OR Apache-2.0` · Rust `edition 2024`.

## 0. Punto de partida real

SeqCraft ya existía como app CraftBio con un commit inicial (`3b1e09d`, `v1.0.0`) y los crates `seq-core`, `seq-align`, `seq-homology`, `seq-cloning`, `apps/seqcraft-cli` y `apps/seqcraft`. No se creó un repo nuevo: se amplió el existente sin duplicar `design-oligo`, MSA ni clonación.

## 1. Propósito

SeqCraft es la capa de **diseño de candidatos de ácidos nucleicos y primers**: responde a *qué secuencia se diseña, con qué modificaciones, con qué score y con qué destino* (proveedor o GeneCraft). No fabrica físicamente, no compra, no ejecuta protocolos húmedos y no afirma éxito biológico.

## 2. Frontera con las apps hermanas

| Capacidad | Dueño | Nota |
|---|---|---|
| Primers de PCR (forward/reverse, Tm, GC, clamp 3′, amplicón) | **SeqCraft** | `seqcraft.pcr-primer.v1` |
| siRNA/ASO/miRNA/shRNA/guide/pegRNA y auditoría off-target | **SeqCraft** (F2) | reutiliza el primitive oligo de `biomol-rna` |
| Descriptor de pedido a proveedor | **SeqCraft** | `seqcraft.vendor-order.v1`; nunca transacción |
| IR para fabricación in-house | **SeqCraft** | `seqcraft.genecraft-handoff.v1` |
| PCR simulada, gel virtual, clonación, vector map, historial, `.dna` | **GeneCraft** | consume el IR; no rediseña primers |
| `ComplianceGate` | **GeneCraft** | SeqCraft marca `pending_release` |
| Folding 2D/3D y termodinámica interna | **BiomolCraft** | SeqCraft consume su librería pública |

Dependencias: `GeneCraft (privado) → SeqCraft (público) → BiomolCraft (público)`. Sin ciclo y sin dependencia inversa.

## 3. Esquemas IR

- `seqcraft.pcr-primer.v1` ✅ — `{schema, name, template_len_bp, amplicon_start, amplicon_end, amplicon_bp, forward, reverse, off_target_hits, release_check}`.
- `seqcraft.vendor-order.v1` ✅ — `{schema, items[], vendor_hint, status: "descriptor_only", provenance, release_check}`.
- `seqcraft.genecraft-handoff.v1` ✅ — `{schema, insert_sequence, forward_primer, reverse_primer, amplicon_bp, expected_product, release_check: "pending"}`.
- `seqcraft.oligo.v1` y `seqcraft.guide.v1` — F2.

Todos los artefactos son JSON/Markdown/CSV/SVG autocontenido, sin scripts, sin `href` remoto y sin datos externos.

## 4. CLI y MCP

CLI ya implementado: `biophys`, `msa`, `homology`, `codon`, `clone`, `tm`, **`primers`**, **`vendor-order`**, **`handoff-genecraft`**, `mcp`.

MCP (7 tools): `analyze_biophysics`, `build_msa_evolution`, `build_homology_model`, `design_cloning`, **`design_pcr_primers`**, **`prepare_vendor_order`**, **`handoff_to_genecraft`**. Sin tool que compre ni abra red automáticamente.

## 5. Fases

- **F0 — Esqueleto CraftBio ✅:** workspace con `xtask`, `packaging/`, CI, licencias, README/CHANGELOG/ATTRIBUTION/AGENTS y cápsula externa.
- **F1 — Primers y destino ✅:** Tm SantaLucia reutilizado, par forward/reverse, descriptor de pedido y handoff a GeneCraft; 2 tests nuevos y 3 tools MCP nuevos.
- **F2 — Oligos y guías (pendiente):** miRNA, shRNA, CRISPR guide/gDNA, pegRNA y auditoría de off-target ampliada sobre FASTA del usuario.
- **F3 — API bajo demanda (pendiente):** NCBI/UniProt/Ensembl y servicios web detrás de flag explícito, con procedencia y sin descarga en arranque.
- **F4 — GUI (pendiente):** panel de primers/pedido/handoff. La GUI actual tiene trabajo concurrente no incluido en este commit (`miniapps.rs`, `tutorials.rs`).

## 6. Verificación obligatoria

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
env -u CRAFT_DATA_DIR cargo test --workspace
cargo xtask layers
```

`CRAFT_DATA_DIR` se anula en tests. `#![forbid(unsafe_code)]` y los seis lints clippy denegados en todo el workspace.

## 7. Gobernanza

Commits locales en `main`; sin push, PR ni tags sin petición explícita. Sin tocar PathCraft ni ChemCraft. Lenguaje neutro: sin fabricación física, compra ejecutada ni afirmaciones de éxito.
