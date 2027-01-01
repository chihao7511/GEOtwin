#!/bin/sh
# Download the GEOtwin fingerprint index (about 264 MB after decompression) and verify it.
set -e
V=v1.0.0
F=geotwin_index_2026-12.sqlite.gz
URL=https://github.com/chihao7511/GEOtwin/releases/download/$V/$F
curl -L --fail -o "$F" "$URL"
curl -L --fail -o "$F.sha256" "$URL.sha256"
if command -v sha256sum >/dev/null 2>&1; then sha256sum -c "$F.sha256"; else shasum -a 256 -c "$F.sha256"; fi
gunzip -c "$F" > geotwin.sqlite
echo "index written to geotwin.sqlite"
