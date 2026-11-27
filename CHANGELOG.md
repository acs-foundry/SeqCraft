# Changelog

Cambios notables de **SeqCraft**.

## [Unreleased]

### Added
- `seqcraft.pcr-primer.v1`: `design_pcr_primer_pair`, `render_pcr_primer_markdown` y Tm SantaLucia 1998 reutilizado del módulo de clonación.
- `seqcraft.vendor-order.v1`: `prepare_vendor_order` y `render_vendor_order_markdown`. Descriptor únicamente; la app no compra ni contacta proveedores.
- `seqcraft.genecraft-handoff.v1`: `build_genecraft_handoff` con `release_check: "pending"` para ensamblaje in-silico en GeneCraft.
- CLI `primers`, `vendor-order` y `handoff-genecraft`.
- MCP `design_pcr_primers`, `prepare_vendor_order` y `handoff_to_genecraft` (catálogo 4 → 7 tools).
- `xtask layers`, `packaging/`, CI y documentación de procedencia.

### Changed
- El catálogo MCP usa tipos `integer`/`number` para los parámetros numéricos de primers.

### Added (F2)
- `crates/seq-design` (L1): `seqcraft.oligo.v1`, `seqcraft.guide.v1`, `seqcraft.pegrna.v1` y `seqcraft.offtarget-audit.v1`.
- `design_sirna`, `design_aso`, `design_mirna`, `design_shrna`, `design_guide`, `design_pegrna` y `audit_offtarget` con scores puramente locales y `release_check: "pending"`.
- Guías en ambas hebras para SpCas9 (`NGG`) y Cas12a (`TTTV`), ordenadas por heurística de composición; sin afirmación de eficiencia de corte.
- Auditoría de off-target sobre FASTA del usuario con seed exacto, tolerancia de mismatches y filtro PAM opcional; sin bases de datos externas.
- CLI `oligo`, `guides`, `pegrna` y `offtarget`; MCP `design_oligo`, `design_guides`, `design_pegrna` y `audit_offtarget` (catálogo 7 → 11 tools).
- `cargo xtask layers` incorpora `seq-design` como L1: 8 crates, 0 violaciones.

### Changed (F2)
- La heurística de complementariedad interna compara la secuencia consigo misma para detectar repeticiones invertidas; no calcula energía de plegamiento.
- Los informes Markdown declaran explícitamente que 0 hits no prueba ausencia de off-targets y que no se afirma actividad ni éxito de síntesis.

### Added (F3)
- `crates/seq-fetch` (L2): `seqcraft.external-record.v1` con fuente, accession, endpoint, SHA-256 del payload, `fetched_unix_s`, `network_used` y `release_check: "pending"`.
- Adaptadores para NCBI Nuccore, UniProt KB y Ensembl con validación de accession y una sola petición HTTPS por llamada.
- Parseo offline de payloads guardados (`parse_payload`, CLI `--payload-file`, MCP `payload_text`) para reproducir respuestas sin abrir red.
- CLI `fetch` y MCP `fetch_external_record` (catálogo 11 → 12 tools). `allow_network` es `false` por defecto: sin opt-in explícito no se contacta a ningún proveedor.
- `cargo xtask layers` incorpora `seq-fetch` como L2: 9 crates, 0 violaciones.

### Changed (F3)
- El arranque, los tests y el cobre MCP siguen sin red; solo la llamada explícita con `--allow-network` o `allow_network: true` abre una conexión.
- La documentación declara que un registro externo es una captura con procedencia, no una anotación validada.

### Added (F4)
- `apps/seqcraft/src/design.rs`: panel «🎯 Candidatos & Pedido» con cinco subpestañas (primers/pedido/handoff, oligos, guías/pegRNA, off-target local y fetch bajo demanda).
- Nueva mini-app flotante `MiniAppId::Design`, movible/redimensionable/ampliable, y quinta pestaña en modo clásico.
- Botón explícito «Guardar artefacto visible»: serializa el IR activo a la ruta indicada; sin escritura automática.
- Fetch solo con checkbox de opt-in; sin red en arranque, telemetría ni descarga automática.
- 4 tests nuevos del panel; total 25 tests en verde y 9 crates con 0 violaciones de capa.

### Changed (F4)
- La GUI usa `seq-design`, `seq-fetch` y `serde_json`; el estado del panel vive en memoria y no modifica los flujos de tutoriales ya existentes.
- Los informes de la GUI repiten la salvaguarda: `release_check` pendiente, sin compra ni afirmación de eficacia.

## [1.0.0] — 2026-11-25

### Added
- Versión inicial: IR de secuencia, parsers FASTA/A3M/Clustal, biofísica, MSA/ConSurf/ASR, modelado comparativo, optimización de codones, clonación y GUI/CFG/MCP.
