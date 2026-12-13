# SeqCraft v1.1.0

**Estado:** F0–F4 publicados (`v1.1.0`, alineado con `craftbio-libs v2.5.0`).

SeqCraft es la aplicación pública de CraftBio que responde a **qué secuencia candidata se diseña y con qué destino**. Cubre biofísica de secuencia, evolución (MSA/ConSurf/ASR), modelado comparativo, optimización de codones, primers de PCR, **oligos y guías (siRNA, ASO, miRNA, shRNA, CRISPR, pegRNA)**, auditoría local de off-target, adaptadores públicos bajo demanda, descriptor de pedido a proveedor y handoff a GeneCraft.

Es un modelo computacional. No ejecuta compras, no fabrica físicamente, no genera protocolos húmedos y no afirma actividad biológica ni éxito experimental.

## Frontera con las hermanas

| App | Dueño de |
|---|---|
| **SeqCraft** | diseño de candidatos, primers, oligos y guías; scoring local; adaptadores externos explícitos; descriptor de pedido; IR de handoff |
| **GeneCraft** (privado) | PCR *in silico*, gel virtual, clonación, vector map, historial y `ComplianceGate` |
| **BiomolCraft** (público) | plegado 2D/3D y estructura molecular |

Dependencia: `GeneCraft → SeqCraft → BiomolCraft`. SeqCraft nunca depende de GeneCraft; no hay red en arranque ni telemetría.

## Layout

| Capa | Crate | Rol |
|---|---|---|
| L0 | `crates/seq-core` | IR de secuencia, FASTA/A3M/Clustal, biofísica y traducción |
| L1 | `crates/seq-align` | MSA BLOSUM62, ConSurf 1–9, consenso y ASR |
| L1 | `crates/seq-design` | siRNA/ASO/miRNA/shRNA, guías CRISPR, pegRNA y off-target local |
| L2 | `crates/seq-fetch` | NCBI/UniProt/Ensembl solo bajo demanda, con procedencia |
| L2 | `crates/seq-homology` | modelado comparativo y QC estadístico |
| L2 | `crates/seq-cloning` | codones, Tm SantaLucia 1998, primers, pedido y handoff |
| L3 | `apps/seqcraft-cli` | CLI headless y servidor MCP con `PathSandbox` |
| L3 | `apps/seqcraft` | GUI `egui`/`eframe` con panel flotante «🎯 Candidatos & Pedido» (F4) |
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

# F2: oligos, guías, pegRNA y auditoría local.
cargo run -p seqcraft-cli -- oligo --modality mirna_mimic \
  --sequence UAGCAGCACGUAAAUAUUGG --name mir21 --out-json out/mirna.json
cargo run -p seqcraft-cli -- oligo --modality shrna \
  --sequence UAGCAGCACGUAAAUAUUGG --loop-seq TTCGAAT --out-json out/shrna.json
cargo run -p seqcraft-cli -- guides --template templates/demo.fasta \
  --nuclease spcas9 --max 10 --out-json out/guides.json --out-md out/guides.md
cargo run -p seqcraft-cli -- pegrna --spacer ACGTACGTACGTACGTACGT \
  --pbs ACGTACGTAC --rt-template ACGTACGTACGTACGT --out-json out/pegrna.json
cargo run -p seqcraft-cli -- offtarget --query ACGTACGTACGTACGTACGT \
  --fasta targets.fasta --seed-start 2 --seed-end 8 --pam-filter spcas9 \
  --out-json out/offtarget.json --out-md out/offtarget.md

# F3: parsear una respuesta guardada sin abrir red.
cargo run -p seqcraft-cli -- fetch --source uniprot --accession P0DTC2 \
  --payload-file saved/uniprot.fasta --out-json out/external.json --out-md out/external.md

# F3: una única petición HTTPS, solo porque se pide explícitamente.
cargo run -p seqcraft-cli -- fetch --source ncbi --accession NM_000546 \
  --allow-network --out-json out/external.json

cargo run -p seqcraft-cli -- mcp --workspace ./data
```

`vendor-order` emite `seqcraft.vendor-order.v1` con `status: "descriptor_only"`: no contacta al proveedor, no envía telemetría y no ejecuta la compra. `handoff-genecraft` emite `seqcraft.genecraft-handoff.v1` con `release_check: "pending"`; GeneCraft vuelve a aplicar su gate antes de escribir artefactos.

Las modalidades de `oligo` son `sirna`, `aso`, `mirna_mimic`, `mirna_antagomir` y `shrna`. Las nucleasas son `spcas9` (PAM `NGG`) y `cas12a` (PAM `TTTV`). Las secuencias se guardan en notación ADN; sustituye `T` por `U` si las vas a usar como ARN.

`fetch` exige **una** de estas dos vías: `--payload-file` (sin red) o `--allow-network` (una petición HTTPS para esa llamada). Sin ninguna, falla; con ambas, falla. Nunca hay descarga en arranque, en tests ni en background.

## MCP tools

`analyze_sequence`, `msa_consurf_asr`, `homology_model`, `design_cloning`, `design_pcr_primers`, `prepare_vendor_order`, `handoff_to_genecraft`, `design_oligo`, `design_guides`, `design_pegrna`, `audit_offtarget`, `fetch_external_record`.

Todas las lecturas y escrituras pasan por `craftbio_sandbox::PathSandbox`. La herramienta de pedido solo produce un descriptor; no hay tool que compre ni que abra red. `audit_offtarget` solo lee la FASTA que le pasas como argumento. `fetch_external_record` tiene `allow_network: false` por defecto: sin ese flag explícito, solo puede usar `payload_text`.

## Esquemas IR

- `seqcraft.pcr-primer.v1` — par forward/reverse con Tm, GC, clamp 3′ y flag de dímero.
- `seqcraft.vendor-order.v1` — lista de oligos, hint no vinculante y procedencia.
- `seqcraft.genecraft-handoff.v1` — insert, primers, producto esperado y `release_check`.
- `seqcraft.oligo.v1` — modalidad, hebras, modificaciones descriptivas y scores locales.
- `seqcraft.guide.v1` — nuclease, PAM, spacer, hebra, coordenadas 1-based y score heurístico.
- `seqcraft.pegrna.v1` — spacer, PBS, RT-template y longitud total.
- `seqcraft.offtarget-audit.v1` — consulta, registros escaneados, seed, tolerancia, PAM y hits.
- `seqcraft.external-record.v1` — fuente, acceso, endpoint, SHA-256 del payload, marca de tiempo y `network_used`.

## Panel GUI (F4)

La GUI incluye la mini-app flotante **🎯 Candidatos & Pedido**, movible, redimensionable y ampliable como las demás. También está como pestaña clásica «5. Candidatos & Pedido». Sus cinco subpestañas son:

- **Primers & Pedido:** par forward/reverse con Tm SantaLucia, descriptor `descriptor_only` y handoff a GeneCraft con `release_check: "pending"`.
- **Oligos:** siRNA, ASO gapmer, miRNA mímico/antagomir y shRNA.
- **Guías & pegRNA:** escaneo SpCas9/Cas12a en ambas hebras y descriptor de pegRNA.
- **Off-target local:** auditoría sobre la FASTA pegada, sin base de datos externa.
- **Fetch bajo demanda:** NCBI/UniProt/Ensembl solo si marcas el opt-in «Autorizo explícitamente UNA petición HTTPS»; si no, se parsea un payload guardado sin abrir red.

El botón «Guardar artefacto visible» escribe el IR de la subpestaña activa en la ruta indicada; no hay escritura ni petición automática en arranque.

## Desktop e instalación local

```bash
./packaging/install.sh
seqcraft              # GUI
seqcraft-cli --help   # CLI
```

## Procedencia, licencia y marcas

`MIT OR Apache-2.0`. Ver `ATTRIBUTION.md`, `CHANGELOG.md`, `LICENSE-MIT` y `LICENSE-APACHE`.

*Todos los nombres de productos, bases de datos o software de terceros (incluidos NCBI, UniProt, Ensembl, BLOSUM y ConSurf) son propiedad de sus respectivos titulares; SeqCraft es un proyecto independiente sin afiliación ni respaldo.*

## Alcance científico

Todo resultado es una predicción computacional. En los diseños, `off_target_hits` es 0 solo cuando no se ejecutó una búsqueda; en la auditoría local, 0 hits significa únicamente que no hubo coincidencias en la FASTA aportada. Ninguno de los dos casos demuestra ausencia de off-targets en un genoma o transcriptoma completo. Un registro externo es una captura con procedencia, no una anotación validada. La validación experimental, la síntesis física y la compra quedan fuera de la aplicación y deben decidirse por el usuario.
