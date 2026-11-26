"""Extended Data Fig. 4: pretraining exposure, S2 and sequencing chemistry.

a  scPFN minus each model on the tasks whose query cells no foundation model of the panel saw in pretraining (three
   S1 tasks, the S2 tasks from collections released after every corpus cutoff and the four S3 tasks from species no
   model saw, pooled), with 95% cluster-bootstrap intervals over query collections.
b  Within-family corpus contrasts: difference in gain on the tasks that only the later model of a family saw, with 1,
   10 and 100 labelled cells per class. Open symbols mark single tasks without interval.
c  Mean balanced accuracy on new donors of a cohort (S2, Sound Life, one query collection) and on the S2 tasks from
   collections released after every corpus cutoff. Daggers mark means over a subset of the tasks, and dashes models
   that were not run.
d  PBMCs sequenced with 3′ and 5′ chemistry (Hao): accuracy on 3′ minus 5′ queries with bootstrap intervals.
"""
import re

import matplotlib
import numpy as np
import pandas as pd

from . import data, style

FOLDER = 'ExtendedDataFig4'
B3 = ['1', '10', '100']


def name(model):
    return style.NAMES.get(model, model)


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}', dtype={'budget': str})


def forest_budgets(fig, x, y, w, h, frame, rows, labels, *, gap=3.0, colors=None, title_fmt='{b} cell{s}',
                   xlabel='scPFN − variant (points)', budgets=B3, lim=None):
    """One axes per budget; frame has columns key, budget, estimate, lo, hi; rows lists keys in order."""
    lim = lim or (np.floor(np.nanmin(frame.lo) / 2) * 2 - 1, np.ceil(np.nanmax(frame.hi) / 2) * 2 + 1)
    width = (w - gap * (len(budgets) - 1)) / len(budgets)
    axes = []
    for j, b in enumerate(budgets):
        ax = style.axes_mm(fig, x + j * (width + gap), y, width, h)
        sub = frame[frame.budget == b]
        for i, key in enumerate(rows):
            r = sub[sub.key == key]
            if r.empty:
                continue
            r = r.iloc[0]
            c = (colors or {}).get(key, style.SCPFN)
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
    pooled = read('a_tasks_unseen_by_every_model.csv')
    wf = read('b_within_family_contrasts.csv')
    sound = read('c_s2_new_donors_sound_life.csv')
    unseen_means = read('c_s2_post_cutoff.csv')
    hao = read('d_chemistry_3p_minus_5p.csv')

    H = 150
    fig = style.figure(H)
    # a: pooled over tasks unseen by every panel model
    order = [m for m in ['tabpfn35', 'tabicl_v2', 'c2b40k', 'kumo_large', 'k2b_l40k', 'lr', 'knn', 'celltypist',
                         'singler'] + style.FMS if m in set(pooled.model)]
    rec = []
    for m in order:
        for b in B3:
            r = pooled[(pooled.model == m) & (pooled.budget == b)]
            if len(r) and np.isfinite(r.estimate.iloc[0]):
                rec.append({'key': m, 'budget': b, 'estimate': r.estimate.iloc[0], 'lo': r.lo.iloc[0],
                            'hi': r.hi.iloc[0]})
    frame = pd.DataFrame(rec)
    colors = {m: (style.FM if m in style.FMS else (style.CLASSICAL if m in ('lr', 'knn', 'celltypist', 'singler')
                                                   else style.TABICL))
              for m in order}
    forest_budgets(fig, 34, 12, 66, 56, frame, order, [name(m) for m in order], colors=colors,
                   xlabel='scPFN − model (points)')
    fig.text(34 / 180, 1 - 76 / H, 'tasks no panel model saw: 3 S1, S2 post cutoff, 4 S3 unseen species', fontsize=5,
             color=style.MUTED, va='top')
    style.label_at(fig, 1, 3, 'a')
    # b: within-family corpus contrasts
    ax = style.axes_mm(fig, 130, 12, 46, 30)
    pairs = list(dict.fromkeys(wf.pair))
    for i, pair in enumerate(pairs):
        for k, b in enumerate(B3):
            r = wf[(wf.pair == pair) & (wf.budget == b)]
            if r.empty:
                continue
            r = r.iloc[0]
            y = i + (k - 1) * 0.22
            no_interval = r.lo == r.hi
            if not no_interval:
                ax.plot([r.lo, r.hi], [y, y], color=style.FM, lw=0.8)
            ax.plot(r.estimate, y, 'o', ms=2.6, mfc='white' if no_interval else style.FM, mec=style.FM)
    style.zero_line(ax)
    style.tidy_rows(ax, [p.replace('scconcept_170m', 'scConcept 170M').replace('scconcept_30m', 'scConcept 30M')
                         .replace('geneformer_v2', 'Geneformer V2').replace('geneformer_v1', 'Geneformer V1')
                         .replace('tf_sapiens', 'TF-Sapiens').replace('tf_metazoa', 'TF-Metazoa') for p in pairs])
    ax.set_xlabel('Δ gain on tasks only the later model saw (points)')
    ax.set_title('Within-family corpus contrasts (1, 10, 100 cells)', fontsize=5)
    fig.text(130 / 180, 1 - 50 / H, 'open: one task, no interval', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 104, 3, 'b')
    # c: Sound Life and the post-cutoff tasks
    for k, (frame_, title) in enumerate(((sound, 'S2, new donors (Sound Life)'), (unseen_means, 'S2, post cutoff'))):
        models = [m for m in ['G1v2p', 'tabpfn35', 'tabicl_v2', 'c2b40k', 'kumo_large', 'k2b_l40k', 'lr', 'celltypist']
                  + style.FMS if m in set(frame_.model)]
        mat = np.full((len(models), 3), np.nan)
        for i, m in enumerate(models):
            for j, b in enumerate(B3):
                r = frame_[(frame_.model == m) & (frame_.budget == b)]
                if len(r) and np.isfinite(r.mean_ba.iloc[0]):
                    mat[i, j] = r.mean_ba.iloc[0]
        ax = style.axes_mm(fig, 36 + k * 48, 88, 16, 52)
        style.heatgrid(ax, mat, [name(m) for m in models], B3, fmt='{:.0f}', cmap=matplotlib.colormaps['YlGnBu'],
                       vmin=30, vmax=100, size=5, row_labels=True)
        for i, m in enumerate(models):  # dagger: mean over a subset of the tasks, from the '(n/N)' counts
            for j, b in enumerate(B3):
                r = frame_[(frame_.model == m) & (frame_.budget == b)]
                hit = re.search(r'\((\d+)/(\d+)\)', str(r.cell_text.iloc[0])) if len(r) else None
                if hit and np.isfinite(mat[i, j]) and int(hit.group(1)) < int(hit.group(2)):
                    ax.text(j + 0.47, i - 0.47, '†', fontsize=5, ha='right', va='top',
                            color='white' if mat[i, j] > 72 else style.INK)  # dark cells above ~72 on this scale
        ax.set_title(title, fontsize=5)
    style.label_at(fig, 1, 82, 'c')
    # d: 3' vs 5' chemistry
    rows_h = [(('G1v2p', 'all'), 'scPFN'), (('tabpfn35', 'hvg2000'), 'TabPFN-3.5'),
              (('lr', 'hvg2000'), 'Logistic regression'), (('lr', 'pca'), 'LR on PCA'),
              (('scgpt', 'embedding'), 'scGPT'), (('geneformer_v2', 'embedding'), 'Geneformer V2')]
    ax = style.axes_mm(fig, 136, 88, 40, 44)
    for i, ((model, view), label) in enumerate(rows_h):
        for k, (panel, b) in enumerate([(pn, bb) for pn in ('l1', 'l2s') for bb in B3]):
            r = hao[(hao.model == model) & (hao.view == view) & (hao.panel == panel) & (hao.budget == b)]
            if r.empty:
                continue
            r = r.iloc[0]
            y = i + (k - 2.5) * 0.11
            c = style.SCPFN if model == 'G1v2p' else ('#5D6B78' if model in ('lr', 'tabpfn35') else style.FM)
            ax.plot([r.boot_lo, r.boot_hi], [y, y], color=c, lw=0.6)
            ax.plot(r.delta, y, 'o' if panel == 'l1' else 's', ms=2.0, color=c)
    style.zero_line(ax)
    style.tidy_rows(ax, [label for _, label in rows_h])
    ax.set_xlabel('Δ = 3′ − 5′ balanced accuracy (points)')
    ax.set_title('PBMC 3′ vs 5′ (Hao)', fontsize=5.5)
    fig.text(136 / 180, 1 - 142 / H, 'circles: coarse labels, squares: fine labels\nper row from top: 1, 10, 100 cells '
             'per class', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 104, 82, 'd')
    return style.save(fig, FOLDER, out)
