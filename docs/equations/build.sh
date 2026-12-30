#!/usr/bin/env bash
# Typesets the equations of the README in Computer Modern as SVG, for the light and dark themes of GitHub.
# Requires pdflatex and pdftocairo. Usage: docs/equations/build.sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
for src in *.tex; do
  name=${src%.tex}
  for theme in light dark; do
    [ "$theme" = light ] && color=1F2328 || color=F0F6FC
    { printf '%s\n' '\documentclass[12pt,border=3pt]{standalone}' '\usepackage[T1]{fontenc}\usepackage{amsmath,bm,xcolor,array}' \
        "\\definecolor{fg}{HTML}{$color}" '\begin{document}\color{fg}'; cat "$src"; echo '\end{document}'; } > "$tmp/$name.tex"
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory "$tmp" "$tmp/$name.tex" > "$tmp/log" || { tail -20 "$tmp/log"; exit 1; }
    pdftocairo -svg "$tmp/$name.pdf" "$name-$theme.svg"
  done
done
rm -r "$tmp"
