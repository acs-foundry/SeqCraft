# SeqCraft

**Estado:** construcción inicial de la capa de diseño (`v1.0.0`, trabajo sin publicar).

SeqCraft es la aplicación pública de CraftBio que responde a **qué secuencia candidata se diseña y con qué destino**. Cubre biofísica de secuencia, evolución (MSA/ConSurf/ASR), modelado comparativo, optimización de codones y —nuevo en esta entrega— **primers de PCR, descriptor de pedido a proveedor y handoff a GeneCraft**.

Es un modelo computacional. No ejecuta compras, no fabrica físicamente, no genera protocolos húmedos y no afirma actividad biológica ni éxito experimental.

## Frontera con las hermanas

| App | Dueño de |
|---|---|
| **SeqCraft** | diseño de candidatos y primers, scoring local, descriptor de pedido, IR de handoff |
| **GeneCraft** (privado) | PCR *in silico*, gel virtual, clonación, vector map, historial y `ComplianceGate` |
| **BiomolCraft** (público) | plegado 2D/3D y estructura molecular |

Dependencia: `GeneCraft → SeqCraft → BiomolCraft`. SeqCraft nunca depende de GeneCraft; no hay red en arranque ni telemetría.

## Layout

| Capa | Crate | Rol |
|---|---|---|
| L0 | `crates/seq-core` | IR de secuencia, FASTA/A3M/Clustal, biofísica y traducción |
| L1 | `crates/seq-align` | MSA BLOSUM62, ConSurf 1–9, consenso y ASR |
| L2 | `crates/seq-homology` | modelado comparativo y QC estadístico |
| L2 | `crates/seq-cloning` | codones, Tm SantaLucia 1998, primers, pedido y handoff |
| L3 | `apps/seqcraft-cli` | CLI headless y servidor MCP con `PathSandbox` |
| L3 | `apps/seqcraft` | GUI `egui`/`eframe` |
| L4 | `xtask` | `cargo xtask layers` |

## Verificar

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
env -u CRAFT_DATA_DIR cargo test --workspace
cargo xtask layers
```

`CRAFT_DATA_DIR` se anula en los tests porque una variable externa rompe una prueba de sandbox. Todo el workspace usa `#![forbid(unsafe_code)]` y deniega `unwrap`, `expect`, `panic`, `todo`, `unimplemented` y `unreachable` en producción.

## CLI

```bash
cargo run -p seqcraft-cli -- tm --oligo ACGTACGTACGTACGTACGT

# Primers de PCR sobre un intervalo 1-based del template.
cargo run -p seqcraft-cli -- primers \
  --template templates/demo.fasta --start 10 --end 120 \
  --name demo --out-json out/primers.json --out-md out/primers.md

# Descriptor de pedido: registra intención, nunca compra.
cargo run -p seqcraft-cli -- vendor-order \
  --primers out/primers.json --vendor-hint "proveedor_local" \
  --out-json out/order.json --out-md out/order.md

# Handoff leído por GeneCraft para ensamblaje in-silico.
cargo run -p seqcraft-cli -- handoff-genecraft \
  --primers out/primers.json --insert templates/insert.fasta --out-json out/handoff.json

cargo run -p seqcraft-cli -- mcp --workspace ./data
```

`vendor-order` emite `seqcraft.vendor-order.v1` con `status: "descriptor_only"`: no contacta al proveedor, no envía telemetría y no ejecuta la compra. `handoff-genecraft` emite `seqcraft.genecraft-handoff.v1` con `release_check: "pending"`; GeneCraft vuelve a aplicar su gate antes de escribir artefactos.

## MCP tools

`analyze_biophysics`, `build_msa_evolution`, `build_homology_model`, `design_cloning`, `design_pcr_primers`, `prepare_vendor_order`, `handoff_to_genecraft`.

Todas las lecturas y escrituras pasan por `craftbio_sandbox::PathSandbox`. La herramienta de pedido solo produce un descriptor; no hay tool que compre ni que abra red.

## Esquemas IR

- `seqcraft.pcr-primer.v1` — par forward/reverse con Tm, GC, clamp 3′ y flag de dímero.
- `seqcraft.vendor-order.v1` — lista de oligos, hint no vinculante y procedencia.
- `seqcraft.genecraft-handoff.v1` — insert, primers, producto esperado y `release_check`.

## Desktop e instalación local

```bash
./packaging/install.sh
seqcraft              # GUI
seqcraft-cli --help   # CLI
```

## Procedencia y licencia

`MIT OR Apache-2.0`. Ver `ATTRIBUTION.md`, `CHANGELOG.md`, `LICENSE-MIT` y `LICENSE-APACHE`. Estado de proyecto fuera del repo: `~/Datos/Projects/dev/💻 DevForge/020 PROYECTOS/SeqCraft/CURRENT_STATE.md`.

## Alcance científico

Todo resultado es una predicción computacional. `off_target_hits` es 0 solo cuando no se consultó ninguna base de datos; no implica ausencia de off-targets. La validación experimental, la síntesis física y la compra quedan fuera de la aplicación y deben decidirse por el usuario.
