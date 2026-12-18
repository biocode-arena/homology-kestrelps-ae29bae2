#!/bin/sh
# Build KestrelPS. Compiles for the host ISA when safe, with a runtime-checked
# fallback so the produced binary always runs on the scoring node.
set -e
d=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CC=${CXX:-g++}
warn=$(mktemp 2>/dev/null || echo /tmp/nrp.warn)

# 1) Try a host-optimised build.
if "$CC" -O3 -march=native -mtune=native -pthread -std=c++17 -o "$d/nrpsearch" "$d/main.cpp" 2>"$warn"; then
  # 2) Smoke-test it on a two-record problem. SIGILL / crash -> fall back.
  tmp=$(mktemp -d 2>/dev/null || echo /tmp/nrp.smoke.$$)
  mkdir -p "$tmp"
  printf '>a\nMKVLAHCPLWQAIVKTFGEYYEIISKCGNVTTDFPIRDLKLAIIIAKYTKEG\n' > "$tmp/q.faa"
  printf '>b\nMKVLAHCPLWQAIVKTFGEYYEIISKCGNVTTDFPIRDLKLAIIIAKYTKEG\n>c\nTTGKYYEIISKGNVTTDFPIRDLKLAIIIAKYTKEGMKVLAHCPLWQAIVKT\n' > "$tmp/d.faa"
  if "$d/nrpsearch" "$tmp/q.faa" "$tmp/d.faa" "$tmp/o.tsv" 2 >/dev/null 2>&1 && [ -s "$tmp/o.tsv" ]; then
    echo "built $d/nrpsearch (host-optimised, smoke-tested)"
    rm -rf "$tmp" "$warn"
    exit 0
  fi
  rm -rf "$tmp"
  echo "host-optimised build failed its smoke test; using portable baseline build" >&2
fi

# 3) Portable x86-64 baseline (SSE2); banded SW still dispatches AVX2 at runtime.
"$CC" -O3 -mtune=generic -pthread -std=c++17 -o "$d/nrpsearch" "$d/main.cpp"
echo "built $d/nrpsearch (portable baseline)"
rm -f "$warn"
