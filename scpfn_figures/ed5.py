"""Extended Data Fig. 5: S1, every model and budget.

a  Mean balanced accuracy on S1 per model and budget. scPFN reads all genes, the general-purpose PFNs, logistic
   regression, kNN and low-rank LDA read 2,000 highly variable genes, and other models their declared inputs. Daggers
   mark means over a subset of the tasks, and grey marks a model that saw query cells of at least one task.
b  scPFN minus each general-purpose PFN and classical model, paired over tasks, with 95% cluster-bootstrap intervals
   over query collections.
c  scPFN minus each foundation model on the tasks whose query cells the model saw and on those it did not see (means
   over tasks).
"""
import matplotlib
import matplotlib.lines as mlines
import numpy as np

from . import data, style

FOLDER = 'ExtendedDataFig5'
B3 = ['1', '10', '100']
TABULAR = [('tabpfn35', 'hvg2000'), ('tabicl_v2', 'hvg2000'), ('c2b40k', 'hvg2000'), ('kumo_large', 'hvg2000'),
           ('k2b_l40k', 'hvg2000'), ('kumo_medium', 'hvg2000'), ('tabpfn_wide', 'all'), ('geneicl', 'all_log1pcpm')]
CLASSICAL = [('lr', 'hvg2000'), ('knn', 'hvg2000'), ('celltypist', 'all'), ('singler', 'all'), ('seurat', 'transfer'),
             ('scanvi', 'hvg2000_counts'), ('sctop', 'pipeline_r'), ('lda_lowrank', 'hvg2000')]
EXTRA_NAMES = {'kumo_medium': 'Kumo-M', 'tabpfn_wide': 'TabPFN-Wide', 'geneicl': 'GeneICL'}


def name(model):
    return EXTRA_NAMES.get(model) or style.NAMES.get(model, model)


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}', dtype={'budget': str})


def build(out):
    mean = read('a_mean_balanced_accuracy.csv').set_index(['model', 'view', 'budget'])
    rows = [('G1v2p', 'all')] + TABULAR + CLASSICAL + [(m, 'embedding') for m in style.FMS]
    vals = np.full((len(rows), 3), np.nan)
    gray = np.zeros_like(vals, dtype=bool)
    partial = np.zeros_like(vals, dtype=bool)
    for i, (m, v) in enumerate(rows):
        for j, b in enumerate(B3):
            r = mean.loc[(m, v, b)]
            if np.isfinite(r.mean_ba):
                vals[i, j] = r.mean_ba
                partial[i, j] = r.n_tasks < r.tasks_in_suite
            gray[i, j] = m in style.FMS and r.seen_tasks > 0
    dframe = read('b_paired_differences.csv')
    d_rows = TABULAR + CLASSICAL
    sframe = read('c_foundation_models_seen_unseen.csv')

    H = 158
    fig = style.figure(H)
    ax = style.axes_mm(fig, 38, 10, 30, 120)
    labels = [name(m) + ('†' if partial[i].any() else '') for i, (m, _) in enumerate(rows)]
    style.heatgrid(ax, vals, labels, B3, fmt='{:.1f}', cmap=matplotlib.colormaps['YlGnBu'], vmin=25, vmax=95,
                   gray=gray)
    for y in (0.5, 0.5 + len(TABULAR), 0.5 + len(TABULAR) + len(CLASSICAL)):
        ax.axhline(y, color='white', lw=2.0)
    ax.set_xlabel('Labelled cells per class')
    ax.set_title('Mean balanced accuracy (%)', fontsize=5.5)
    style.label_at(fig, 1, 3, 'a')

    lim = (np.floor(dframe.lo.min() / 5) * 5, np.ceil(dframe.hi.max() / 5) * 5)
    for j, b in enumerate(B3):
        ax = style.axes_mm(fig, 108 + j * 24, 10, 21, 62)
        sub = dframe[dframe.budget == b].copy()
        sub['row'] = [d_rows.index((m, v)) for m, v in zip(sub.model, sub.view)]
        color = [style.TABICL if (m, v) in TABULAR else style.CLASSICAL for m, v in zip(sub.model, sub.view)]
        for (_, r), c in zip(sub.iterrows(), color):
            ax.plot([r.lo, r.hi], [r.row, r.row], color=c, lw=0.8)
            ax.plot(r.estimate, r.row, 'o', ms=3, color=c, mec='white', mew=0.3)
        style.zero_line(ax)
        style.tidy_rows(ax, [name(m) for m, _ in d_rows] if j == 0 else [''] * len(d_rows))
        ax.set_xlim(*lim)
        ax.set_title(f'{b} cell{"s" if b != "1" else ""}', fontsize=5.5)
        if j == 1:
            ax.set_xlabel('scPFN − model (points)')
    style.label_at(fig, 75, 3, 'b')

    for j, b in enumerate(B3):
        ax = style.axes_mm(fig, 108 + j * 24, 88, 21, 40)
        sub = sframe[sframe.budget == b]
        for i, m in enumerate(style.FMS):
            for exposure, color, off in (('seen', style.SEEN, -0.15), ('unseen', style.FM, 0.15)):
                r = sub[(sub.model == m) & (sub.exposure == exposure)]
                if len(r):
                    ax.plot(r.mean_difference.iloc[0], i + off, 'o', ms=2.8, color=color, mec='white', mew=0.3)
        style.zero_line(ax)
        style.tidy_rows(ax, [style.NAMES[m] for m in style.FMS] if j == 0 else [''] * len(style.FMS))
        ax.set_title(f'{b} cell{"s" if b != "1" else ""}', fontsize=5.5)
        if j == 1:
            ax.set_xlabel('scPFN − model (points)')
    handles = [mlines.Line2D([], [], color=c, marker='o', ms=3, lw=0) for c in (style.SEEN, style.FM)]
    fig.legend(handles, ['tasks whose query cells the model saw', 'tasks it did not see'], loc='upper left',
               bbox_to_anchor=(108 / 180, 1 - 146 / H), ncol=2, fontsize=5, handlelength=0.8, borderaxespad=0)
    style.label_at(fig, 75, 81, 'c')
    fig.text(4 / 180, 1 - 146 / H, '† mean over a subset of the planned tasks. Grey: the model saw query '
             'cells of at least one task', fontsize=5, color=style.MUTED, va='top')
    return style.save(fig, FOLDER, out)
