# The manuscript as a LaTeX project

- `main.tex`: the manuscript, written by `paper/build.py` from `paper/src/05_manuscript.tex`,
  with every number filled in from the result files. Edit the source, not this file.
- `references.bib`: the works cited, written by `paper/build.py` from `paper/literature/references.json`.
- `figures/`: the figures that `main.tex` uses, copied by `paper/build.py` from `paper/figures/out/`.
- `latexmkrc`: compile with XeLaTeX; latexmk runs BibTeX by itself.

Build, from the project folder:

```
python -B paper/build.py           # renders paper/latex/main.tex and references.bib, copies the figures
cd paper/latex && latexmk          # main.pdf: XeLaTeX, BibTeX, XeLaTeX, XeLaTeX
```

Without latexmk: `xelatex main && bibtex main && xelatex main && xelatex main`.
On Overleaf, upload this folder (with `figures/`); the latexmkrc selects XeLaTeX.

Citations are numbered in the order of first citation (natbib, `unsrtnat`), and citations,
figure, table and section references are links. Figures are numbered by LaTeX in the order in
which they stand, and `paper/build.py` checks that each stands after its first callout, so the
numbers follow the order of first citation. The text font is FreeSerif, or DejaVu Serif where
FreeSerif is missing; either covers the Greek letters and subscripts that the text uses.
