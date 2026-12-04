#!/bin/sh
# Build the Owl-themed Beamer deck (16:9). Works with MacTeX or TinyTeX.
set -eu
cd "$(dirname "$0")"

# find a LaTeX engine
FOUND=""
for d in /Library/TeX/texbin "$HOME/Library/TinyTeX/bin/universal-darwin" /usr/local/texlive/*/bin/universal-darwin; do
  if [ -x "$d/pdflatex" ]; then PATH="$d:$PATH"; FOUND=1; break; fi
done
command -v pdflatex >/dev/null 2>&1 || { echo "pdflatex not found (install MacTeX/BasicTeX/TinyTeX)"; exit 1; }

export TEXINPUTS="theme:${TEXINPUTS:-}"
# two passes for page totals / outlines
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
echo "built: $(pwd)/main.pdf"
