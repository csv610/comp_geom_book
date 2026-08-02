#!/usr/bin/env bash
#
# Reproducible book build.
#   Usage: ./book-build.sh [--clean] [--tex-only] [--check]
#
# The compiled LaTeX chapters in this directory (chNN-*.tex) are the
# authoritative, edited source of the book; main.tex includes them all.
# This script compiles them into book/main.pdf.
#
# Flags:
#   --tex-only   regenerate a missing ''.tex'' chapter from its markdown
#                (only for chapters that have no .tex yet; does not clobber
#                existing authored chapters)
#   --check      stop after pdflatex if any \include file is missing
#   --validate   run the C++ test-suite as a sanity gate

set -euo pipefail
cd "$(dirname "$0")"

BOOK_DIR="$(pwd)"
MAIN="main"

missing_chapters=()

for md in chapters/*/ch[0-9][0-9]-*.md; do
  base="$(basename -- "$md" .md)"
  if [[ ! -f "$base.tex" ]]; then
    missing_chapters+=("$md")
  fi
done

if [[ "${1:-}" == "--tex-only" && ${#missing_chapters[@]} -gt 0 ]]; then
  echo "== Regenerating missing .tex chapters from markdown =="
  for md in "${missing_chapters[@]}"; do
    base="$(basename -- "$md" .md)"
    echo "  -> $base.tex"
    pandoc "$md" -t latex \
      --top-level-division=chapter \
      --filter=./lstlisting-filter.lua \
      -o "$base.tex"
  done
fi

if [[ "${1:-}" == "--check" && ${#missing_chapters[@]} -gt 0 ]]; then
  echo "ERROR: missing (run --tex-only to generate):"
  printf '   %s\n' "${missing_chapters[@]}"
  exit 1
fi

if [[ "${1:-}" == "--validate" ]]; then
  echo "== Building + running C++ tests =="
  cmake --preset default --build --preset default >/dev/null
  ctest --preset default --output-on-failure
fi

echo "== Compiling book ($PWD/main.tex) =="
latexmk -pdf -interaction=nonstopmode -halt-on-error "main.tex" \
  -outdir="$PWD" >/tmp/book-build.log 2>&1 || {
    echo "LaTeX build failed; tail of log:"
    tail -n 40 /tmp/book-build.log
    exit 1
}
echo "== done: $PWD/main.pdf =="