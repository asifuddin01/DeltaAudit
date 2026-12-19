# The provenance study: how to regenerate its results

This folder holds the registered study *When does biological knowledge help predict unseen gene
perturbations?* (Uddin and Akter): its plans, code, gate files, figures and manuscript. The rest of
the repository is the DeltaAudit package that it reuses. Every decision, with its date and reason, is
in `docs/DECISIONS.md`.

## Layout

| Path | What it holds |
|---|---|
| `00_review_protocol.md` … `04_addendum.md` | The review protocol, Stages 1 to 3 and the addendum (step 2 of the registration), rendered by `build.py` |
| `src/` | The sources of those documents and of the manuscript (`05_manuscript.tex`). Edit these, never the rendered files |
| `analysis/` | The analysis code, the pilot plan and its ten amendments, the secondary plan, and `gates/` (gate scripts' outputs, logs and hash lists) |
| `analysis/results/` | The outputs of the primary, secondary and post hoc analyses, with their logs (released with the paper) |
| `figures/` | One script per figure; `figures/out/` holds the drawn figures |
| `literature/` | The review's search, screening and evidence files, and the reference list (`references.json`) |
| `latex/` | The manuscript as a LaTeX project, written by `build.py` (see `latex/README.md`) |

## Steps, from the raw files to the manuscript

Use a git clone, not an archive: the primary analysis checks that the release tag `v1.2.1` (step 2 of
the registration) exists and that the analysis code still matches its hashes
(`analysis/gates/HASHES_step2.sha256`).

1. **Environment.** `make env` creates `.venv` with Python 3.11 and the package versions of `uv.lock`.
2. **Data.** `.venv/bin/deltaaudit download replogle_rpe1 replogle_k562_gwps replogle_k562_essential_bulk nadig_hepg2 nadig_jurkat go go_archive corum`
   downloads the inputs into `data/raw/`, where they must not be changed; `data/SOURCES.md` lists each
   address, licence and citation. Add `replogle_k562` only to rerun gate G3, which reads the design
   screen. `.venv/bin/deltaaudit verify` checks every file against `data/checksums.sha256`, and the
   registered inputs are listed with their SHA-256 in `analysis/gates/INPUTS_step2.sha256`.
3. **Analysis.** `bash paper/analysis/reproduce.sh` (from the repository root, in a fresh clone; it
   refuses to overwrite existing results) runs, in this order:
   `analysis/nadig.py` (the pseudobulks of HepG2 and Jurkat), `analysis/confirmatory.py primary` (the
   primary analysis), the eleven items of `analysis/secondary.py` in two parallel streams, the post hoc
   check `analysis/posthoc_least_reliable.py`, the gates other than G3 (with `WITH_G3=1`, G3 too), and
   the tests. The gates run last, so that the analyses read the registered gate files; the gates
   rewrite those files in place, and `git diff` shows any difference. On the authors' laptop (Apple M1, 8 GB) the primary analysis took about three hours and
   the secondary items about four more (`analysis/results/logs/`). Two guards of the secondary
   code are adjusted for a rerun, and no computation: see `analysis/reproduce_secondary.py`.
4. **Figures.** `PYTHONPATH=src:paper/analysis .venv/bin/python -m paper.figures.fig01_framework`, and
   likewise for each script in `figures/`; they read only the result, gate and control files.
5. **Manuscript.** `.venv/bin/python -B paper/build.py` renders every number of the documents from the
   result files, checks the sentences that a changed result would make false, and writes
   `latex/main.tex`; then `cd paper/latex && latexmk` (XeLaTeX and BibTeX).

## Checks

`make test` runs the unit tests; `make lint` runs black and ruff. The build stops if a registered file
has changed (unless the change is a logged deviation, `analysis/gates/DEVIATIONS.sha256`), if the
primary output differs from the one whose hash the run printed, or if a sentence no longer matches the
results.
