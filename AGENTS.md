# AGENTS.md — SeqCraft Rust House Rules

1. **Nunca crashear:** `#![forbid(unsafe_code)]` en cada raíz de crate y lints `unwrap_used`, `expect_used`, `panic`, `unimplemented`, `todo` y `unreachable` en `deny` a nivel de workspace.
2. **Clean room:** Rust nativo con `egui`/`eframe`; sin Electron, Tauri ni JS. Sin red en arranque, sin telemetría y sin descarga automática.
3. **Frontera de dominio:** SeqCraft diseña candidatos y primers; GeneCraft construye y verifica el constructo; BiomolCraft posee folding y estructura. La dependencia va siempre de privado a público: `GeneCraft → SeqCraft → BiomolCraft`.
4. **Honestidad científica:** los scores, Tm, off-targets y productos esperados son predicciones con procedencia declarada. `off_target_hits = 0` solo significa que no se consultó base de datos.
5. **Comercio:** los pedidos a proveedor son descriptores (`status: "descriptor_only"`). SeqCraft no ejecuta compras ni afirma fabricación física.
6. **Verificación obligatoria:** `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `env -u CRAFT_DATA_DIR cargo test --workspace` y `cargo xtask layers`.
