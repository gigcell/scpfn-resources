"""Figures of the paper 'scPrior: a domain-specific prior improves single-cell analysis from few labels across studies
and species', drawn from the source data in source_data/."""

# figure name: module of this package; each module has build(out) and writes <figure>.pdf, .svg and .png
FIGURES = {
    'Fig1': 'fig1', 'Fig2': 'fig2', 'Fig3': 'fig3', 'Fig4': 'fig4', 'Fig5': 'fig5',
    **{f'ExtendedDataFig{n}': f'ed{n}' for n in range(1, 11)},
    'SupplementaryFig1': 'supp1',
}
