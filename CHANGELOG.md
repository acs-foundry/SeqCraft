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

## [1.0.0] — 2026-11-25

### Added
- Versión inicial: IR de secuencia, parsers FASTA/A3M/Clustal, biofísica, MSA/ConSurf/ASR, modelado comparativo, optimización de codones, clonación y GUI/CFG/MCP.
