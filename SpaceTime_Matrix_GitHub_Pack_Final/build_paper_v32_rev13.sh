#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT/paper"
NAME=SpaceTime_Matrix_Framework_v32_rev13
if ! kpsewhich article.cls >/dev/null 2>&1 && [[ -d /usr/share/texlive/texmf-dist/tex ]]; then
  export TEXINPUTS=".:/usr/share/texlive/texmf-dist/tex//:${TEXINPUTS:-}"
  export BSTINPUTS=".:/usr/share/texlive/texmf-dist/bibtex/bst//:${BSTINPUTS:-}"
  export TFMFONTS=".:/usr/share/texlive/texmf-dist/fonts/tfm//:${TFMFONTS:-}"
  export T1FONTS=".:/usr/share/texlive/texmf-dist/fonts/type1//:${T1FONTS:-}"
  export VFFONTS=".:/usr/share/texlive/texmf-dist/fonts/vf//:${VFFONTS:-}"
  export ENCFONTS=".:/usr/share/texlive/texmf-dist/fonts/enc//:${ENCFONTS:-}"
fi
FORMAT_DIR="$(printenv TEXFMT_DIR || true)"
if [[ -n "$FORMAT_DIR" ]]; then
  FORMAT_DIR="$(cd "$FORMAT_DIR" && pwd)"
  export TEXFONTMAPS="$FORMAT_DIR:$FORMAT_DIR//:"
fi
run_latex() {
  if [[ -n "$FORMAT_DIR" ]]; then
    pdftex "-fmt=$FORMAT_DIR/pdflatex.fmt" -progname=pdflatex \
      -interaction=nonstopmode -halt-on-error "$NAME.tex" >/dev/null
  else
    pdflatex -interaction=nonstopmode -halt-on-error "$NAME.tex" >/dev/null
  fi
}
run_latex
if kpsewhich hdsr.cls >/dev/null 2>&1; then
  biber "$NAME"
else
  bibtex "$NAME"
fi
run_latex
run_latex
run_latex
