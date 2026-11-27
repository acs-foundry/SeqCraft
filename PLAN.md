# SeqCraft — Plan de construcción (esquema CraftBio)

Estado: **F0/F1/F2/F3/F4 entregados localmente**, 2026-11-27.
Repo: `/home/acs/Datos/Projects/dev/data/SeqCraft` · `v1.0.0` · `MIT OR Apache-2.0` · Rust `edition 2024`.

## 0. Punto de partida real

SeqCraft ya existía como app CraftBio con un commit inicial (`3b1e09d`, `v1.0.0`) y los crates `seq-core`, `seq-align`, `seq-homology`, `seq-cloning`, `apps/seqcraft-cli` y `apps/seqcraft`. No se creó un repo nuevo: se amplió el existente sin duplicar MSA, modelado ni clonación. En F2 se añadió `crates/seq-design` (L1); en F3, `crates/seq-fetch` (L2).

## 1. Propósito

SeqCraft es la capa de **diseño de candidatos de ácidos nucleicos, primers, oligos y guías**: responde a *qué secuencia se diseña, con qué modificaciones descriptivas, con qué score local, con qué procedencia y con qué destino* (proveedor o GeneCraft). No fabrica físicamente, no compra, no ejecuta protocolos húmedos y no afirma éxito biológico.

## 2. Frontera con las apps hermanas

| Capacidad | Dueño | Nota |
|---|---|---|
| Primers de PCR (forward/reverse, Tm, GC, clamp 3′, amplicón) | **SeqCraft** | `seqcraft.pcr-primer.v1` |
| siRNA/ASO/miRNA/shRNA/guide/pegRNA y auditoría off-target local | **SeqCraft** | `seq-design` (L1); scores propios, sin base de datos externa |
| Registros públicos NCBI/UniProt/Ensembl | **SeqCraft** | `seq-fetch` (L2); solo con opt-in explícito |
| Descriptor de pedido a proveedor | **SeqCraft** | `seqcraft.vendor-order.v1`; nunca transacción |
| IR para ensamblaje in-house | **SeqCraft** | `seqcraft.genecraft-handoff.v1` |
| PCR simulada, gel virtual, clonación, vector map, historial, `.dna` | **GeneCraft** | consume el IR; no rediseña primers |
| `ComplianceGate` | **GeneCraft** | SeqCraft marca `release_check: "pending"` |
| Folding 2D/3D y termodinámica interna | **BiomolCraft** | SeqCraft no reimplementa su motor de estructura |

Dependencias: `GeneCraft (privado) → SeqCraft (público) → BiomolCraft (público)`. Sin ciclo y sin dependencia inversa.

## 3. Esquemas IR

- `seqcraft.pcr-primer.v1` ✅ — `{schema, name, template_len_bp, amplicon_start, amplicon_end, amplicon_bp, forward, reverse, off_target_hits, release_check}`.
- `seqcraft.vendor-order.v1` ✅ — `{schema, items[], vendor_hint, status: "descriptor_only", provenance, release_check}`.
- `seqcraft.genecraft-handoff.v1` ✅ — `{schema, insert_sequence, forward_primer, reverse_primer, amplicon_bp, expected_product, release_check: "pending"}`.
- `seqcraft.oligo.v1` ✅ — `{schema, name, modality, guide_sequence, passenger_sequence, modifications, target, hairpin_loop, scores, notes, release_check}`.
- `seqcraft.guide.v1` ✅ — `{schema, name, nuclease, pam_pattern, pam, spacer, strand, target_start_1based, target_end_1based, gc_pct, max_homopolymer, poly_t_run, design_score, off_target_hits, release_check}`.
- `seqcraft.pegrna.v1` ✅ — `{schema, name, nuclease, spacer, pbs, rt_template, total_nt, release_check}`.
- `seqcraft.offtarget-audit.v1` ✅ — `{schema, query, records_scanned, seed_start_0based, seed_end_0based, max_mismatches, pam_filter, hits[], hits_truncated, release_check}`.
- `seqcraft.external-record.v1` ✅ — `{schema, source, accession, source_record_id, molecule, sequence, source_format, endpoint, network_used, fetched_unix_s, content_sha256, notes, release_check}`.

Todos los artefactos son JSON/Markdown/CSV/SVG autocontenido, sin scripts, sin `href` remoto y sin datos externos incrustados. La única salida con red es una respuesta capturada bajo opt-in; no se descarga nada en arranque.

## 4. CLI y MCP

CLI implementado: `biophys`, `msa`, `homology`, `optimize`, `clone`, `tm`, `primers`, `vendor-order`, `handoff-genecraft`, `oligo`, `guides`, `pegrna`, `offtarget`, **`fetch`**, `mcp`.

MCP (12 tools): `analyze_sequence`, `msa_consurf_asr`, `homology_model`, `design_cloning`, `design_pcr_primers`, `prepare_vendor_order`, `handoff_to_genecraft`, `design_oligo`, `design_guides`, `design_pegrna`, `audit_offtarget`, **`fetch_external_record`**. `allow_network` es `false` por defecto. Sin tool que compre ni que abra red automáticamente. Toda E/S de archivos pasa por `PathSandbox`.

## 5. Fases

- **F0 — Esqueleto CraftBio ✅:** workspace con `xtask`, `packaging/`, CI, licencias, README/CHANGELOG/ATTRIBUTION/AGENTS y cápsula externa.
- **F1 — Primers y destino ✅:** Tm SantaLucia reutilizado, par forward/reverse, descriptor de pedido y handoff a GeneCraft; 3 tools MCP nuevos.
- **F2 — Oligos y guías ✅:** `seq-design` L1 con siRNA, ASO gapmer, miRNA mímico/antagomir, shRNA, guías SpCas9 NGG y Cas12a TTTV en ambas hebras, pegRNA y auditoría local de seed+PAM sobre FASTA del usuario; 6 tests nuevos y 4 tools MCP nuevos.
- **F3 — API bajo demanda ✅:** `seq-fetch` L2 con adaptadores NCBI/UniProt/Ensembl, validación de accession, `allow_network` explícito, parseo offline de payloads guardados, SHA-256 del payload, timestamp unix y `network_used`; 4 tests nuevos y 1 tool MCP nuevo.
- **F4 — Panel GUI ✅:** `apps/seqcraft/src/design.rs` añade la mini-app «🎯 Candidatos & Pedido» con cinco subpestañas (primers/pedido/handoff, oligos, guías/pegRNA, off-target local y fetch con opt-in) y quinta pestaña clásica. Guardado JSON solo bajo pulsación explícita. La GUI conserva los tutoriales y mini-apps del commit concurrente (`e68eb17`).

## 6. Verificación obligatoria

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
env -u CRAFT_DATA_DIR cargo test --workspace
cargo xtask layers
```

Última pasada: 25 tests en verde y 9 crates con 0 violaciones de capa. La GUI arranca sin errores (arranque de 6 s con timeout, sin stderr). `CRAFT_DATA_DIR` se anula en tests. `#![forbid(unsafe_code)]` y los seis lints clippy denegados en todo el workspace.

## 7. Gobernanza

Commits locales en `main`; sin push, PR ni tags sin petición explícita. Sin tocar PathCraft ni ChemCraft. Lenguaje neutro: sin fabricación física, compra ejecutada ni afirmaciones de éxito. `off_target_hits = 0` significa que no se consultó una base de datos; en la auditoría local significa que no hubo coincidencias en la FASTA aportada, no ausencia de dianas. Un registro externo es una captura con procedencia, no una anotación validada.
