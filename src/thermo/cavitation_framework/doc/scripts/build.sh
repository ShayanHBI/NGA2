#!/bin/bash
# Assemble doc/parts into cavitation.tex, compile in a scratch directory, copy the PDF back. Usage: doc/scripts/build.sh <scratch dir>
set -e
R=$(cd "$(dirname "$0")/../.." && pwd); S=${1:?scratch dir}; cd $R/doc
{ echo '% Assembled by doc/scripts/build.sh from doc/parts; edit the parts.'; for f in front intro physics solvers model impl valid end app; do cat parts/$f.tex; echo; done; printf '\\bibliographystyle{plainnat}\n\\bibliography{cavitation}\n\\end{document}\n'; } > ../cavitation.tex
mkdir -p $S/figs; cp ../cavitation.tex ../cavitation.bib $S/; cp figs/*.pdf $S/figs/; cd $S
pdflatex -interaction=nonstopmode cavitation >/dev/null || true; bibtex cavitation >/dev/null || true
pdflatex -interaction=nonstopmode cavitation >/dev/null || true; pdflatex -interaction=nonstopmode cavitation >/dev/null || true
grep -n '^!' cavitation.log || true; grep -i undefined cavitation.log | sort -u || true; grep 'Overfull\|Output written' cavitation.log; cp cavitation.pdf $R/
