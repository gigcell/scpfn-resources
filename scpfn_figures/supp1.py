"""Supplementary Fig. 1: expanded biological maps (page 1, panels a-h) and expression and signed deletion attribution
in the same cells (page 2, panels i-p).

a-c   Fine-PBMC reference labels, scPFN predictions and errors for all 800 query cells at ten labelled cells per
      class. Grey points in the error panels are correct predictions, red points errors.
d-f   The same views for all 7,163 held-study cortex query cells, also at ten labelled cells per class.
g, h  Coarse-PBMC donor context (320 query cells, 100 labelled cells per class) and development-cortex study context
      (7,769 query cells, ten labelled cells per class). No batch integration is applied.
i-l   IL7R and NKG7 query expression and corrected DS-LOO attribution in coarse PBMC.
m-p   PLP1 and CLDN5 query expression and attribution in development cortex.
Each case's RNA geometry (UMAP) was fitted once from its support and query cells without labels, and overlays within
a case share it. Expression colours span each gene's observed range; attribution colours are symmetric around zero,
and pale-grey backgrounds mark query cells without an explanation.

The two pages are written as SupplementaryFig1_page1 and SupplementaryFig1_page2.
"""
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize, TwoSlopeNorm, to_hex
from matplotlib.lines import Line2D

from . import data, style

FOLDER = 'SupplementaryFig1'
# This figure has its own type settings (DejaVu Sans, 6 to 9 pt), applied over the matplotlib defaults.
RC = {'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
      'font.size': 7, 'axes.titlesize': 7, 'axes.labelsize': 7,
      'xtick.labelsize': 6, 'ytick.labelsize': 6, 'legend.fontsize': 6,
      'axes.linewidth': .6, 'lines.linewidth': 1.1,
      'axes.spines.top': False, 'axes.spines.right': False,
      'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.hashsalt': 'scpfn-figures',
      'savefig.facecolor': 'white', 'figure.facecolor': 'white'}
TEAL, BLUE, PURPLE = '#167C80', '#3F69A5', '#826199'
CORTEX_COLORS = {'Glia': '#826199', 'Immune cell': '#CC6E3B', 'Neural': '#167C80', 'Vascular cell': '#3F69A5'}
FINE_LABELS = ['B intermediate', 'B memory', 'B naive', 'CD14 Mono', 'CD16 Mono',
               'CD4 Naive', 'CD4 TCM', 'CD4 TEM', 'CD8 Naive', 'CD8 TCM', 'CD8 TEM',
               'MAIT', 'NK', 'NK Proliferating', 'NK_CD56bright', 'Platelet', 'Treg', 'cDC2', 'gdT', 'pDC']
FINE_COLORS = {label: to_hex(plt.get_cmap('tab20')(i)) for i, label in enumerate(FINE_LABELS)}


def read(name):
    return data.read(FOLDER, name)


def coords(ax, d):
    x = d.umap1.to_numpy()
    y = d.umap2.to_numpy()
    xr = max(np.ptp(x), 1e-6)
    yr = max(np.ptp(y), 1e-6)
    ax.set_xlim(x.min() - .06 * xr, x.max() + .06 * xr)
    ax.set_ylim(y.min() - .06 * yr, y.max() + .06 * yr)
    ax.set_aspect('equal', adjustable='box')
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def tag(ax, letter, title):
    ax.set_title(title, fontsize=7, loc='left', pad=5)
    ax.annotate(letter, (0, 1), xycoords='axes fraction', xytext=(-12, 5), textcoords='offset points',
                fontweight='bold', fontsize=8, ha='left', va='bottom', annotation_clip=False)


def category(ax, d, col, palette):
    # A fixed permutation avoids a class-ordered draw stack without dropping cells.
    order = np.random.default_rng(42).permutation(len(d))
    q = d.iloc[order]
    colors = [palette[x] for x in q[col]]
    ax.scatter(q.umap1, q.umap2, s=5 if len(d) < 1000 else .65, c=colors, linewidths=0, rasterized=True)
    coords(ax, d)


def errors(ax, d):
    q = d[d.correct]
    e = d[~d.correct]
    ax.scatter(q.umap1, q.umap2, s=5 if len(d) < 1000 else .6, color='#D5D9DB', linewidths=0, rasterized=True)
    ax.scatter(e.umap1, e.umap2, s=9 if len(d) < 1000 else 2.2, color='#B44742', linewidths=0, rasterized=True)
    coords(ax, d)
    ax.text(.01, -.065, f'{len(e):,} / {len(d):,} errors', transform=ax.transAxes, fontsize=6, color='#444444',
            ha='left', va='bottom', clip_on=False)


def handles(palette):
    return [Line2D([], [], marker='o', linestyle='none', markerfacecolor=c, markeredgewidth=0, markersize=3.4,
                   label=k) for k, c in palette.items()]


def maps(out):
    cases = {'pbmc_fine': read('SupplementaryFig1abc_fine_pbmc_map.csv'),
             'cortex_held': read('SupplementaryFig1def_held_study_cortex_map.csv'),
             'pbmc_main': read('SupplementaryFig1g_coarse_pbmc_donors.csv'),
             'cortex_main': read('SupplementaryFig1h_development_cortex_studies.csv')}
    fig = plt.figure(figsize=(180 / 25.4, 180 / 25.4))
    fig.text(.055, .982, 'Biological context across annotation and cohort shifts', fontsize=9, fontweight='bold',
             va='top')
    lefts = [.055, .375, .695]
    width = .265
    for case, bottom, letters, title in [('pbmc_fine', .655, 'abc', 'Fine PBMC · 10 supports/class · 800 query cells'),
                                         ('cortex_held', .355, 'def',
                                          'Held-study cortex · 10 supports/class · 7,163 query cells')]:
        d = cases[case]
        palette = FINE_COLORS if case == 'pbmc_fine' else CORTEX_COLORS
        fig.text(.055, bottom + .272, title, fontsize=7.5, fontweight='bold', va='bottom')
        for col, (variable, label) in enumerate([('true_label', 'Reference labels'),
                                                 ('predicted_label', 'scPFN predictions'),
                                                 ('correct', 'Prediction errors')]):
            ax = fig.add_axes([lefts[col], bottom, width, .235])
            if variable == 'correct':
                errors(ax, d)
            else:
                category(ax, d, variable, palette)
            tag(ax, letters[col], label)
        if case == 'cortex_held':
            fig.legend(handles=handles(palette), loc='upper left', bbox_to_anchor=(.05, bottom - .012), ncol=4,
                       frameon=False, fontsize=6, handlelength=.7, handletextpad=.3, columnspacing=1.5)
    for i, (case, var, letter, title) in enumerate([('pbmc_main', 'donor', 'g', 'PBMC coarse: donor'),
                                                    ('cortex_main', 'study', 'h', 'Development cortex: study')]):
        d = cases[case]
        labs = sorted(d[var].dropna().unique())
        palette = {lab: c for lab, c in zip(labs, [BLUE, TEAL, PURPLE, '#CC6E3B'])}
        ax = fig.add_axes([lefts[i], .075, width, .205])
        category(ax, d, var, palette)
        ax.set_title(title, visible=False)
        fig.text(lefts[i] - .025, .293, letter, fontsize=8, fontweight='bold', va='bottom')
        fig.text(lefts[i], .293, title, fontsize=7, va='bottom')
        fig.legend(handles=handles(palette), loc='upper left', bbox_to_anchor=(lefts[i] - .007, .061), ncol=2,
                   frameon=False, fontsize=6, handlelength=.7, handletextpad=.3, columnspacing=.8)
    # the categorical legend of the fine PBMC classes, in its own area outside the data panels
    legend_ax = fig.add_axes([.695, .015, .285, .27])
    legend_ax.axis('off')
    legend_ax.text(0, 1, 'Fine PBMC classes', fontsize=7, fontweight='bold', va='top')
    legend_ax.legend(handles=handles(FINE_COLORS), loc='upper left', bbox_to_anchor=(-.04, .92), ncol=2,
                     frameon=False, fontsize=6, handlelength=.55, handletextpad=.25, columnspacing=.45,
                     labelspacing=.52, borderaxespad=0)
    return style.save(fig, 'SupplementaryFig1_page1', out)


def markers(out):
    cases = {'pbmc_main': read('SupplementaryFig1ijkl_coarse_pbmc_markers.csv'),
             'cortex_main': read('SupplementaryFig1mnop_development_cortex_markers.csv')}
    fig = plt.figure(figsize=(180 / 25.4, 150 / 25.4))
    fig.text(.055, .985, 'Expression and signed deletion attribution in the same cells', fontsize=9, fontweight='bold',
             va='top')
    xleft = [.055, .29, .525, .76]
    width = .205
    for row, (case, genes, letters, title) in enumerate([
            ('pbmc_main', ['IL7R', 'NKG7'], 'ijkl', 'PBMC coarse · 100 supports/class · 191 / 320 queries explained'),
            ('cortex_main', ['PLP1', 'CLDN5'], 'mnop',
             'Development cortex · 10 supports/class · 96 / 7,769 queries explained')]):
        d = cases[case]
        bottom = .62 if row == 0 else .21
        fig.text(.055, bottom + .29, title, fontsize=7.5, fontweight='bold', va='bottom')
        for gi, gene in enumerate(genes):
            for kind in ['expression', 'attribution']:
                ci = gi * 2 + (kind == 'attribution')
                letter = letters[ci]
                col = kind + '_' + gene
                ax = fig.add_axes([xleft[ci], bottom, width, .245])
                values = pd.to_numeric(d[col], errors='raise')
                if kind == 'expression':
                    order = np.random.default_rng(42).permutation(len(d))
                    q = d.iloc[order]
                    im = ax.scatter(q.umap1, q.umap2, c=values.iloc[order], cmap='YlGnBu',
                                    norm=Normalize(vmin=0, vmax=float(values.max())), s=6 if len(d) < 1000 else .8,
                                    linewidths=0, rasterized=True)
                    scale_label = 'log1p CP10k' if case == 'pbmc_main' else 'Processed expression'
                    ticks = [0, float(values.max())]
                else:
                    # Grey includes every query cell. All explained cells, including exact zeros, are overlaid.
                    ax.scatter(d.umap1, d.umap2, color='#DDDFE1', s=6 if len(d) < 1000 else .8, linewidths=0,
                               rasterized=True)
                    q = d[d.explained]
                    v = values[d.explained]
                    limit = float(np.max(np.abs(v)))
                    im = ax.scatter(q.umap1, q.umap2, c=v, cmap='RdBu_r',
                                    norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit),
                                    s=10 if len(d) < 1000 else 6, edgecolors='#333333', linewidths=.12,
                                    rasterized=True)
                    scale_label = 'Signed margin change'
                    ticks = [-limit, 0, limit]
                coords(ax, d)
                tag(ax, letter, f'{gene}: ' + ('expression' if kind == 'expression' else 'attribution'))
                cax = fig.add_axes([xleft[ci] + .012, bottom - .027, width - .024, .012])
                cb = fig.colorbar(im, cax=cax, orientation='horizontal', ticks=ticks)
                cb.ax.tick_params(labelsize=6, length=2, pad=2)
                cb.ax.set_xticklabels([format(x, '.2g') for x in ticks])
                cb.set_label(scale_label, fontsize=6, labelpad=1)
    fig.text(.055, .075, 'All query cells are retained. Gray attribution backgrounds mark cells without explanations; '
             'outlined points mark explained cells.\nColor limits span observed values (symmetric around zero for '
             'attribution), independently per gene. RNA geometry is fixed within a case.\nPositive attribution '
             'supports the predicted class over its fixed runner-up; expression direction and causality are not '
             'inferred.', fontsize=6, color='#444444', va='top', linespacing=1.35)
    return style.save(fig, 'SupplementaryFig1_page2', out)


def build(out):
    with plt.style.context('default'), matplotlib.rc_context(RC):
        return maps(out) + markers(out)
