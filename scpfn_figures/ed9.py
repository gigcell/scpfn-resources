"""Extended Data Fig. 9: beyond cell type in full.

a  mean donor AUROC x 100 (disease, age group, sex) or balanced accuracy (perturbation, stage) per model, S4 family and
   number of labelled donors or cells per class, including sex and perturbation with the decisive genes unmasked; bold,
   best in column; grey, a model that saw query cells of at least one task
b  disease prediction when donor sex is aligned with disease, balanced or reversed
c  interferon-beta-stimulated versus control cells (Kang): mean balanced accuracy
d  ROSMAP: donor AUROC x 100 by number of support donors per class, mean over nine tasks; band, scPFN's 95% interval;
   grey area, the range of the ten foundation models
"""
import matplotlib
import numpy as np

from . import data, style

FIG = 'ExtendedDataFig9'
H = 171
B3 = [1, 10, 100]
COLS = [('disease', ['k2', 'k4', 'k8']), ('age', ['k2', 'k4']), ('sex_masked', ['k2', 'k4', 'k8']),
        ('perturbation', ['b1', 'b10']), ('stage', ['b1', 'b10', 'b100']), ('sex_unmasked', ['k2', 'k4', 'k8']),
        ('pert_unmasked', ['b1', 'b10'])]
HEADS = {'disease': 'Disease', 'age': 'Age', 'sex_masked': 'Sex, masked', 'perturbation': 'Perturbation',
         'stage': 'Stage', 'sex_unmasked': 'Sex, unmasked', 'pert_unmasked': 'Pert., unmasked'}
ROSMAP_LEVELS = [('k2', '2'), ('k4', '4'), ('k8', '8'), ('large', '34–40')]
ROSMAP_LINES = [('G1v2p', style.SCPFN, '-', 1.3), ('C0', style.SCPFN_LIGHT, '-', 0.9), ('tabpfn35', style.TABPFN, '-', 0.8),
                ('c2b40k', style.TABICL, '-', 0.8), ('tabicl_v2', style.TABICL, '--', 0.7), ('k2b_l40k', style.KUMO, '-', 0.8),
                ('kumo_large', style.KUMO_S, '--', 0.7), ('lr', style.CLASSICAL, '-', 0.8), ('knn', style.CLASSICAL, '--', 0.7)]


def build(out):
    s4 = data.read(FIG, 'ExtendedDataFig9a_s4_means.csv')
    models = list(dict.fromkeys(s4.model))
    flat = [(f, lv) for f, lvs in COLS for lv in lvs]
    mat = np.full((len(models), len(flat)), np.nan)
    gray = np.zeros_like(mat, dtype=bool)
    for i, m in enumerate(models):
        for j, (f, lv) in enumerate(flat):
            r = s4[(s4.family == f) & (s4.model == m) & (s4.level == lv)]
            if len(r) and np.isfinite(r['mean'].iloc[0]):
                mat[i, j] = float(r['mean'].iloc[0])
                gray[i, j] = bool(r.seen.iloc[0])
    best = np.zeros_like(mat, dtype=bool)
    for j in range(len(flat)):
        if np.isfinite(mat[:, j]).any():
            best[:, j] = np.round(mat[:, j]) == np.nanmax(np.round(mat[:, j]))  # ties at displayed precision
    sc = data.read(FIG, 'ExtendedDataFig9b_sex_confound.csv')
    kang = data.read(FIG, 'ExtendedDataFig9c_kang.csv')

    fig = style.figure(H)
    ax = style.axes_mm(fig, 36, 14, 140, 52)
    style.heatgrid(ax, mat, [style.NAMES[m] for m in models], [lv.lstrip('kb') for _, lv in flat], fmt='{:.0f}',
                   cmap=matplotlib.colormaps['YlGnBu'], vmin=40, vmax=100, gray=gray, bold=best, size=5)
    x = 0
    for f, lvs in COLS:
        ax.text(x + (len(lvs) - 1) / 2, -1.0, HEADS[f], ha='center', va='bottom', fontsize=5)
        if x:
            ax.axvline(x - 0.5, color='white', lw=2)
        x += len(lvs)
    ax.axhline(0.5, color='white', lw=2)
    ax.axhline(6.5, color='white', lw=2)
    fig.text(36 / 180, 1 - 69 / H, 'donor AUROC × 100 (disease, age, sex) or balanced accuracy (perturbation, stage) by donors or cells per class. '
             'Bold: best in column.', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 1, 3, 'a')
    # b: sex-confound diagnostic
    ax = style.axes_mm(fig, 14, 84, 44, 30)
    strata = ['all|aligned', 'all|none', 'all|reversed']
    show = [('G1v2p', 'scPFN', style.SCPFN), ('k2b_l40k', 'Kumo-L + scPrior', style.KUMO),
            ('kumo_large', 'Kumo-L', style.KUMO_S), ('diag:lr_all', 'LR, all genes', style.CLASSICAL),
            ('diag:lr_all_nosex', 'LR, sex genes removed', '#A9B3BD')]
    for model, label, color in show:
        y = []
        for st in strata:
            r = sc[(sc.stratum == st) & (sc.model == model)]
            y.append(float(r.mean_donor_auroc.iloc[0]) if len(r) else np.nan)
        ax.plot(range(3), y, 'o-', ms=2.6, lw=0.9, color=color, label=label)
    ax.set_xticks(range(3))
    ax.set_xticklabels(['sex aligned\nwith disease', 'balanced', 'sex reversed'], fontsize=5)
    ax.set_ylabel('Donor AUROC × 100 (disease)')
    ax.legend(fontsize=5, loc='upper left', bbox_to_anchor=(0.0, -0.36), ncol=2, handlelength=1.2, borderaxespad=0,
              columnspacing=1.6)
    ax.set_title('Sex-confound diagnostic', fontsize=5.5)
    style.label_at(fig, 1, 77, 'b')
    # c: interferon-beta stimulation (Kang)
    models_k = [('G1v2p', 'all', 'scPFN', style.SCPFN), ('C0', 'all', 'scPFN, base configuration', style.SCPFN_LIGHT),
                ('tabpfn35', 'hvg2000', 'TabPFN-3.5', style.TABPFN), ('k2b_l40k', 'hvg2000', 'Kumo-L + scPrior', style.KUMO),
                ('lr', 'hvg2000', 'Logistic regression', style.CLASSICAL)]
    tasks = [('T1_all', 'all cells'), ('T2_mono', 'monocytes'), ('T3_cd4t', 'CD4 T cells')]
    for k, (task, title) in enumerate(tasks):
        ax = style.axes_mm(fig, 76 + k * 26, 84, 22, 30)
        for m, view, label, color in models_k:
            sub = kang[(kang.model == m) & (kang.task == task) & (kang.view == view)]
            y = [float(sub[sub.budget == b].mean_ba.iloc[0])
                 if (sub.budget == b).any() and np.isfinite(sub[sub.budget == b].mean_ba.iloc[0]) else np.nan
                 for b in B3]
            ax.plot(range(3), y, 'o-', ms=2.2, lw=0.8, color=color, label=label)
        style.budgets(ax, [1, 10, 100], 'Labelled cells per class' if k == 1 else '')
        ax.set_ylim(40, 101)
        ax.set_title(f'IFN-β vs control, {title}', fontsize=5)
        if k == 0:
            ax.set_ylabel('Balanced accuracy (%)')
        else:
            ax.set_yticklabels([])
    fig.axes[-1].legend(fontsize=5, loc='upper left', bbox_to_anchor=(-2.4, -0.31), ncol=3, handlelength=1.0, borderaxespad=0)
    style.label_at(fig, 66, 77, 'c')
    # d: ROSMAP benchmark summary: donor AUROC by support donors per class, mean over the nine tasks
    rs = data.read(FIG, 'ExtendedDataFig9d_rosmap_summary.csv')
    ax = style.axes_mm(fig, 14, 141, 60, 21)
    xs = np.arange(len(ROSMAP_LEVELS))
    fm = rs[~rs.model.isin([m for m, *_ in ROSMAP_LINES])]
    lo_fm = [fm[fm.level == lv]['mean'].min() for lv, _ in ROSMAP_LEVELS]
    hi_fm = [fm[fm.level == lv]['mean'].max() for lv, _ in ROSMAP_LEVELS]
    ax.fill_between(xs, lo_fm, hi_fm, color=style.SEEN_FILL, lw=0, label='ten foundation models (range)', zorder=0)
    for m, color, ls, lw in ROSMAP_LINES:
        sub = rs[rs.model == m].set_index('level').reindex([lv for lv, _ in ROSMAP_LEVELS])
        if m == 'G1v2p':
            ax.fill_between(xs, sub['lo'], sub['hi'], color=color, alpha=0.15, lw=0, zorder=1)
        ax.plot(xs, sub['mean'], ls, color=color, lw=lw, marker='o', ms=1.8, label=style.NAMES[m],
                zorder=3 if m == 'G1v2p' else 2)
    ax.axhline(50, color='#999999', lw=0.5, ls=':', zorder=0)
    ax.set_xticks(xs)
    ax.set_xticklabels([label for _, label in ROSMAP_LEVELS], fontsize=5)
    ax.set_xlabel('Support donors per class', fontsize=5)
    ax.set_ylabel('Donor AUROC × 100', fontsize=5)
    ax.set_title('ROSMAP neuropathology, nine tasks', fontsize=5.5)
    ax.legend(fontsize=5, loc='upper left', bbox_to_anchor=(1.04, 1.02), ncol=3, handlelength=1.6, borderaxespad=0,
              columnspacing=1.4)
    style.label_at(fig, 1, 136, 'd')
    return style.save(fig, 'ExtendedDataFig9', out)
