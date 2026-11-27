# Attribution y licencias de terceros

SeqCraft se distribuye bajo **MIT OR Apache-2.0** (`LICENSE-MIT`, `LICENSE-APACHE`).

| Componente | Origen | Licencia |
|---|---|---|
| `craft-mcp-server` | `storytold/craft-libs` @ `52d2560c183b2df8b1ffc25ca2078683af146fd6` | MIT OR Apache-2.0 |
| `craftbio-sandbox`, `craftbio-struct`, `craftbio-scene`, `craftbio-report` | `acs-foundry/craftbio-libs` @ `v1.3.0` | MIT OR Apache-2.0 |
| `eframe`, `egui` | `emilk/egui` 0.31 | MIT OR Apache-2.0 |
| `clap`, `serde`, `serde_json`, `thiserror` | crates.io | MIT OR Apache-2.0 |
| `reqwest` (blocking, rustls) y `sha2` | crates.io | MIT OR Apache-2.0 |

SeqCraft no incorpora código de ViennaRNA, NUPACK, Primer3, Cas-OFFinder ni de proveedores comerciales. Las tablas de Tm son implementación propia basada en SantaLucia 1998; los resultados se reportan como predicciones computacionales, no como datos experimentales.

`reqwest` se usa únicamente desde `seq-fetch` y solo cuando el llamador activa explícitamente `allow_network`. No hay red en arranque, telemetría ni descarga automática; NCBI, UniProt y Ensembl se consultan bajo demanda y la respuesta se guarda como IR con SHA-256 y marca de tiempo.
