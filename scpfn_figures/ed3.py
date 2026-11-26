"""Extended Data Fig. 3: core panels and kidney.

a  Mean balanced accuracy over 20 support draws on the four core panels (PBMCs with coarse and fine labels, human
   cortex development and held-out studies) per model and budget.
b  Kidney panel with 100 labelled cells per class (five and nine cell types, proximal-tubule cells by donor sex) for
   the models that were run on it.
c  Cortex development query cells with ten labelled cells per class, coloured by reference label and by prediction
   error.
Grey marks a model whose pretraining corpus contains query cells of the panel.
"""
import matplotlib
import numpy as np

from . import data, style

FOLDER = 'ExtendedDataFig3'
B3 = ['1', '10', '100']
MODELS = ['G1v2p', 'tabpfn35', 'tabicl_v2', 'c2b40k', 'kumo_large', 'k2b_l40k', 'lr', 'knn', 'celltypist', 'singler',
          'seurat', 'scanvi'] + style.FMS
PANELS = [('pbmc_l1', 'PBMC coarse'), ('pbmc_l2', 'PBMC fine'), ('zebra_dev', 'Cortex development'),
          ('zebra_ood', 'Cortex held-out studies')]
TASKS = ['core5', 'core9', 'pt_sex']


def name(model):
    return style.NAMES.get(model, model)


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}', dtype={'budget': str})


def build(out):
    core = read('a_core_panels.csv')
    cols = [(pn, b) for pn, _ in PANELS for b in B3]
    mat = np.full((len(MODELS), len(cols)), np.nan)
    gray = np.zeros_like(mat, dtype=bool)
    for i, m in enumerate(MODELS):
        for j, (pn, b) in enumerate(cols):
            r = core[(core.model == m) & (core.panel == pn) & (core.budget == b)]
            if len(r) and np.isfinite(r.mean_ba.iloc[0]):
                mat[i, j] = r.mean_ba.iloc[0]
                gray[i, j] = r.seen.iloc[0]
    kidney = read('b_kidney.csv')
    kmodels = list(kidney.model)
    kmat = kidney[TASKS].to_numpy(dtype=float)
    kgray = np.array([[bool(seen)] * len(TASKS) for seen in kidney.seen])
    cx = read('c_cortex_development_map.csv')

    H = 150
    fig = style.figure(H)
    ax = style.axes_mm(fig, 36, 16, 100, 74)
    style.heatgrid(ax, mat, [name(m) for m in MODELS], [b for _, b in cols], fmt='{:.0f}',
                   cmap=matplotlib.colormaps['YlGnBu'], vmin=30, vmax=100, gray=gray, size=5)
    for k, (pn, title) in enumerate(PANELS):
        ax.text(k * 3 + 1, -1.0, title, ha='center', va='bottom', fontsize=5)
        if k:
            ax.axvline(k * 3 - 0.5, color='white', lw=2)
    ax.set_xlabel('Labelled cells per class')
    style.label_at(fig, 1, 3, 'a')
    ax = style.axes_mm(fig, 160, 16, 18, 3.1 * len(kmodels))
    style.heatgrid(ax, kmat, [name(m) for m in kmodels], ['5\ntypes', '9\ntypes', 'PT\nsex'], fmt='{:.0f}',
                   cmap=matplotlib.colormaps['YlGnBu'], vmin=30, vmax=100, gray=kgray, size=5)
    ax.set_title('Kidney, 100 cells', fontsize=5.5)
    style.label_at(fig, 140, 3, 'b')
    for k, (title, colorize) in enumerate((('Cortex development: reference labels', True), (None, False))):
        ax = style.axes_mm(fig, 36 + k * 40, 104, 36, 36)
        if colorize:
            for lab, color in zip(sorted(cx.true_label.unique()), ['#826199', '#167C80', '#E9A03B', '#3F69A5']):
                sub = cx[cx.true_label == lab]
                ax.scatter(sub.umap1, sub.umap2, s=0.5, color=color, lw=0, label=lab, rasterized=True)
            ax.legend(fontsize=5, markerscale=4, loc='upper left', bbox_to_anchor=(-0.32, 1.0), handletextpad=0.2,
                      borderaxespad=0)
        else:
            ok, bad = cx[cx.correct], cx[~cx.correct]
            ax.scatter(ok.umap1, ok.umap2, s=0.5, color='#CFCFCF', lw=0, rasterized=True)
            ax.scatter(bad.umap1, bad.umap2, s=0.7, color='#B5472F', lw=0, rasterized=True)
            title = f'Errors: {len(bad):,} of {len(cx):,} cells (ten cells per class)'
        ax.set_title(title, fontsize=5)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
    style.label_at(fig, 1, 98, 'c')
    fig.text(120 / 180, 1 - 104 / H, 'Grey: the model\'s corpus contains\nquery cells of the panel '
             '(held-out cortex\nstudies: up to 93%, Geneformer V2).', fontsize=5, color=style.MUTED, va='top')
    return style.save(fig, FOLDER, out)
