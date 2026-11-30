# Figures and source data of the scPrior and scPFN paper

Code and source data for the figures of the paper *scPrior: a domain-specific prior boosts single-cell analysis from
few labels across studies and species*. The simulator scPrior, the model scPFN, their weights and the training and
evaluation code are in [gigcell/scpfn](https://github.com/gigcell/scpfn).

## Contents

| Figure | Code | Source data |
|---|---|---|
| Fig. 1 | `scpfn_figures/fig1.py` | `source_data/Fig1/` |
| Fig. 2 | `scpfn_figures/fig2.py` | `source_data/Fig2/` |
| Fig. 3 | `scpfn_figures/fig3.py` | `source_data/Fig3/` |
| Fig. 4 | `scpfn_figures/fig4.py` | `source_data/Fig4/` |
| Fig. 5 | `scpfn_figures/fig5.py` | `source_data/Fig5/` |
| Extended Data Fig. 1 | `scpfn_figures/ed1.py`, `tikz/` | `source_data/ExtendedDataFig1/` |
| Extended Data Figs 2 to 10 | `scpfn_figures/ed2.py` to `ed10.py` | `source_data/ExtendedDataFig2/` to `ExtendedDataFig10/` |
| Supplementary Fig. 1 (two pages) | `scpfn_figures/supp1.py` | `source_data/SupplementaryFig1/` |

- [`source_data/README.md`](source_data/README.md) describes every file and every column. There is one CSV per panel or
  group of panels. `<figure>_values.csv` holds numbers that a figure prints in labels or titles, or that set its
  layout.
- Panel a of Fig. 1 is an illustration. It is part of the paper, not of this repository, so its place stays empty
  here.
- Extended Data Fig. 1 is a schematic drawn in TikZ (`tikz/`). Its CSVs list what the schematic shows.

## Drawing the figures

```bash
conda env create -f environment.yml
conda activate scpfn-figures
python make_figures.py                          # every figure, into output/
python make_figures.py Fig2 ExtendedDataFig6    # the named figures
```

- Each figure is written as PDF and SVG and as PNG at 300 dpi.
- The figures use the font Liberation Sans (Debian and Ubuntu: `fonts-liberation`). Supplementary Fig. 1 uses
  DejaVu Sans, which comes with matplotlib. Without Liberation Sans, matplotlib falls back to Arial or DejaVu Sans,
  and text widths change slightly.
- Extended Data Fig. 1 needs pdflatex with the LaTeX packages standalone, TikZ, helvet and newtxsf (TeX Live), and
  pdftoppm and pdftocairo (poppler) for its PNG and SVG. Without them, the other figures are still drawn, and the
  script ends by naming the figure it could not draw.

## Licences

- Code: BSD-3-Clause ([`LICENSE`](LICENSE)).
- Source data: CC BY 4.0 ([`LICENSE-DATA`](LICENSE-DATA)).

## Citation

Philipp Flotho, Moritz Piening, Pirya Rani, Matthias Flotho, Andreas Keller. scPrior: a domain-specific prior boosts
single-cell analysis from few labels across studies and species. bioRxiv 2026.11.29.770017 (2026).
https://doi.org/10.64898/2026.11.29.770017

```bibtex
@article{flotho2026scprior,
  title   = {{scPrior}: a domain-specific prior boosts single-cell analysis from few labels across studies and species},
  author  = {Flotho, Philipp and Piening, Moritz and Rani, Pirya and Flotho, Matthias and Keller, Andreas},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.29.770017}
}
```
