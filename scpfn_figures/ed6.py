"""Extended Data Fig. 6: inputs, operator and comparator fairness.

a  Mean balanced accuracy on S1 of scPFN on all genes and on 2,000 or 8,192 highly variable genes, and of TabPFN-3.5
   on 2,000 highly variable genes (as compared), all variable genes and all genes, with TabPFN-Wide and GeneICL on all
   genes.
b  scPFN on all genes minus scPFN on highly variable genes, without the gene-gene operator, with a diagonal operator,
   after 88,000 instead of 96,000 updates, and without the operator in the base configuration. Differences are paired
   over S1 tasks with 95% cluster-bootstrap intervals.
c  Input views for the general-purpose PFNs on the fairness subset of S1 (mean balanced accuracy). Bold marks the best
   input for each model.
"""
import matplotlib
import numpy as np

from . import data, style

FOLDER = 'ExtendedDataFig6'
B3 = ['1', '10', '100']


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}', dtype={'budget': str})


def forest_budgets(fig, x, y, w, h, frame, rows, labels, *, gap=3.0, title_fmt='{b} cell{s}',
                   xlabel='scPFN − variant (points)', budgets=B3):
    """One axes per budget; frame has columns label, budget, estimate, lo, hi; rows lists labels in order."""
    lim = (np.floor(np.nanmin(frame.lo) / 2) * 2 - 1, np.ceil(np.nanmax(frame.hi) / 2) * 2 + 1)
    width = (w - gap * (len(budgets) - 1)) / len(budgets)
    axes = []
    for j, b in enumerate(budgets):
        ax = style.axes_mm(fig, x + j * (width + gap), y, width, h)
        sub = frame[frame.budget == b]
        for i, key in enumerate(rows):
            r = sub[sub.label == key]
            if r.empty:
                continue
            r = r.iloc[0]
            c = style.SCPFN
            if np.isfinite(r.lo):
                ax.plot([r.lo, r.hi], [i, i], color=c, lw=0.8)
            ax.plot(r.estimate, i, 'o', ms=3, color=c, mec='white', mew=0.3, zorder=3)
        style.zero_line(ax)
        style.tidy_rows(ax, labels if j == 0 else [''] * len(rows))
        ax.set_xlim(*lim)
        ax.set_title(title_fmt.format(b=b, s='s' if b != '1' else ''), fontsize=5.5)
        if j == len(budgets) // 2:
            ax.set_xlabel(xlabel)
        axes.append(ax)
    return axes


def build(out):
    tab = read('a_mean_balanced_accuracy_by_input.csv')
    frame = read('b_scpfn_inputs_and_variants.csv')
    inputs = read('c_input_views.csv')

    def line(model, view):
        return [tab[(tab.model == model) & (tab.view == view) & (tab.budget == b)].mean_ba.iloc[0] for b in B3]

    H = 132
    fig = style.figure(H)
    # a: inputs
    ax = style.axes_mm(fig, 14, 10, 40, 40)
    for (view, label), ls in zip([('hvg2000', '2,000 HVGs (as compared)'), ('allvar', 'all variable genes'),
                                  ('all', 'all genes')], ['-', '--', ':']):
        ax.plot(range(3), line('tabpfn35', view), ls, color=style.TABPFN, marker='s', ms=2.6, lw=0.9,
                label=f'TabPFN-3.5, {label}')
    for model, view, label, ls in (('tabpfn_wide', 'all', 'TabPFN-Wide, all genes', '-.'),
                                   ('geneicl', 'all_log1pcpm', 'GeneICL, all genes', ':')):
        ax.plot(range(3), line(model, view), ls, color=style.MUTED, marker='^', ms=2.4, lw=0.8, label=label)
    for view, label, ls in (('all', 'all genes', '-'), ('hvg2000', '2,000 HVGs', '--'), ('hvg8192', '8,192 HVGs', ':')):
        ax.plot(range(3), line('G1v2p', view), ls, color=style.SCPFN, marker='o', ms=2.6, lw=0.9,
                label=f'scPFN, {label}')
    style.budgets(ax, [1, 10, 100])
    ax.set_ylabel('Mean balanced accuracy on S1 (%)')
    ax.set_ylim(25, 90)
    ax.legend(loc='upper left', bbox_to_anchor=(-0.25, -0.2), ncol=2, fontsize=5, handlelength=2.0, borderaxespad=0,
              columnspacing=0.8)
    style.label_at(fig, 1, 3, 'a')
    # b: scPFN inputs and variants, paired
    labels = list(dict.fromkeys(frame.label))
    forest_budgets(fig, 96, 10, 80, 40, frame, labels, labels)
    style.label_at(fig, 60, 3, 'b')
    # c: input views of the general-purpose PFNs
    models = [m for m in ['tabpfn35', 'tabicl_v2', 'c2b40k', 'kumo_large', 'k2b_l40k'] if m in set(inputs.model)]
    views = [vw for vw in ['hvg2000', 'hvg8192', 'all', 'pca100'] if vw in set(inputs.view)]
    for k, b in enumerate(['10', '100']):
        ax = style.axes_mm(fig, 30 + k * 40, 76, 33, 40)
        mat = np.full((len(models), len(views)), np.nan)
        for i, m in enumerate(models):
            for j, vw in enumerate(views):
                r = inputs[(inputs.model == m) & (inputs.view == vw) & (inputs.budget == b)]
                if len(r) and np.isfinite(r.mean_ba.iloc[0]):
                    mat[i, j] = r.mean_ba.iloc[0]
        best = np.zeros_like(mat, dtype=bool)
        for i in range(len(models)):
            if np.isfinite(mat[i]).any():
                best[i] = mat[i] == np.nanmax(mat[i])
        style.heatgrid(ax, mat, [style.NAMES[m] for m in models],
                       ['2,000\nHVGs', '8,192\nHVGs', 'all\ngenes', 'PCA\n100'][:len(views)],
                       fmt='{:.1f}', cmap=matplotlib.colormaps['YlGnBu'], vmin=50, vmax=90, bold=best,
                       row_labels=k == 0)
        ax.set_title(f'{b} cells per class', fontsize=5.5)
    fig.text(30 / 180, 1 - 126 / H, 'Fairness subset of S1; bold, best input for the model', fontsize=5,
             color=style.MUTED, va='top')
    style.label_at(fig, 1, 69, 'c')
    return style.save(fig, FOLDER, out)
