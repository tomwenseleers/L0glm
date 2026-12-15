# L0glm — Journal of Statistical Software Manuscript

This directory contains the reproducible \proglang{R}/\LaTeX{} (\pkg{knitr}) manuscript describing the **`L0glm`** R package, formatted using the official *Journal of Statistical Software* (`jss.cls`, `jss.bst`) template and style guide.

## Contents

- `L0glm.Rnw` — Primary `knitr` R/LaTeX manuscript source.
- `L0glm.tex` — Knitted LaTeX source generated from `L0glm.Rnw`.
- `L0glm.pdf` — Compiled manuscript PDF.
- `L0glm.bib` — BibTeX bibliography formatted according to JSS style conventions.
- `jss.cls`, `jss.bst`, `jsslogo.jpg` — Official JSS LaTeX class and bibliography style files.
- `data/` — Self-contained CSV benchmark summary tables referenced by the paper.
- `figures/` — Publication figures (live-generated vector PDFs and high-resolution multichannel deconvolution heatmaps).
- `build.R` — One-command reproducible build script.

## Rebuilding the PDF

Ensure `L0glm`, `knitr`, `mgcv`, `survival`, `Matrix`, and `glmnet` are installed in R, together with a standard LaTeX installation (`pdflatex`, `bibtex`, `booktabs`, `algorithmicx`, `thumbpdf`, `orcidlink`), then run:

```sh
Rscript build.R
```
