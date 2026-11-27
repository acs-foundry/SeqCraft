#!/usr/bin/env bash
set -euo pipefail

PREFIX="${PREFIX:-$HOME/.local}"
DATA_DIR="${XDG_DATA_HOME:-$HOME/.local/share}"
BIN_DIR="$PREFIX/bin"
APP_DIR="$DATA_DIR/applications"
ICON_DIR="$DATA_DIR/icons/hicolor/scalable/apps"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

echo "Building SeqCraft (release)..."
cargo build --release --locked --workspace

for binary in seqcraft seqcraft-cli; do
  if [ ! -x "target/release/$binary" ]; then
    echo "error: missing target/release/$binary" >&2
    exit 1
  fi
done

mkdir -p "$BIN_DIR" "$APP_DIR" "$ICON_DIR"
install -m 755 target/release/seqcraft "$BIN_DIR/seqcraft"
install -m 755 target/release/seqcraft-cli "$BIN_DIR/seqcraft-cli"
install -m 644 "$SCRIPT_DIR/seqcraft.desktop" "$APP_DIR/seqcraft.desktop"
install -m 644 "$SCRIPT_DIR/seqcraft.svg" "$ICON_DIR/seqcraft.svg"

if command -v update-desktop-database >/dev/null 2>&1; then
  update-desktop-database "$APP_DIR" 2>/dev/null || true
fi

echo "SeqCraft installed to $BIN_DIR"
