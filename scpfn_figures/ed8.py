"""Extended Data Fig. 8: controls, gene anonymity, calibration and compute.

a  Accuracy lost on S1 when gene identities are scrambled consistently in support and query cells, for each foundation
   model and for scPFN and TabPFN-3.5, which do not use gene identities. Bars are 95% cluster-bootstrap intervals.
b  Negative controls on S1 for every model: the upper 95% bound of the accuracy above chance when support labels are
   permuted or query genes are misaligned; the dashed line marks the prespecified 5-point margin.
c  Expected calibration error on S1 per model and budget (none for heads without probabilities).
d  Reliability of scPFN on S1.
e  Median seconds per S1 task with ten labelled cells per class, as run in the evaluation.
"""
import matplotlib
import numpy as np
import pandas as pd

from . import data, style

FOLDER = 'ExtendedDataFig8'
B3 = ['1', '10', '100']
SCRAMBLE = 'gene identities scrambled'


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}', dtype=str, keep_default_na=False)


def build(out):
    scramble = read('a_gene_scramble.csv')
    for c in ('mean', 'ci95_lo', 'ci95_hi'):
        scramble[c] = scramble[c].astype(float)
    g = scramble[scramble['head'] == 'embedding']
    ga = scramble[scramble['head'] != 'embedding']
    ctl = read('b_negative_controls.csv')
    for c in ('mean_excess_pp', 'upper95_pp', 'margin_pp'):
        ctl[c] = ctl[c].astype(float)
    cal = read('c_calibration.csv')
    bins = read('d_reliability_scpfn.csv')
    sec = read('e_seconds_per_task.csv')

    H = 150
    fig = style.figure(H)
    # a: gene scramble
    order = list(style.FMS)
    for k, b in enumerate(B3):
        ax = style.axes_mm(fig, 34 + k * 24, 10, 21, 44)
        sub = g[(g.budget == b) & (g.control == SCRAMBLE)]
        for i, m in enumerate(order):
            r = sub[sub.model == m]
            if len(r):
                r = r.iloc[0]
                ax.plot([r.ci95_lo, r.ci95_hi], [i, i], color=style.FM, lw=0.8)
                ax.plot(r['mean'], i, 'o', ms=2.8, color=style.FM, mec='white', mew=0.3)
        for i, m in enumerate(['G1v2p', 'tabpfn35']):
            r = ga[(ga.budget == b) & (ga.model == m)].iloc[0]
            y = len(order) + 0.4 + i
            c = style.SCPFN if m == 'G1v2p' else style.TABPFN
            ax.plot([r.ci95_lo, r.ci95_hi], [y, y], color=c, lw=0.8)
            ax.plot(r['mean'], y, 'o', ms=2.8, color=c, mec='white', mew=0.3)
        labels = [style.NAMES[m] for m in order] + ['scPFN', 'TabPFN-3.5']
        ax.set_yticks(list(range(len(order))) + [len(order) + 0.4, len(order) + 1.4])
        ax.set_yticklabels(labels if k == 0 else [], fontsize=5)
        ax.set_ylim(len(order) + 1.9, -0.5)
        ax.tick_params(axis='y', length=0)
        style.zero_line(ax)
        ax.set_xlim(-5, 60)
        ax.set_title(f'{b} cell{"s" if b != "1" else ""}', fontsize=5.5)
        if k == 1:
            ax.set_xlabel('Accuracy lost when gene identities are scrambled (points)')
    style.label_at(fig, 1, 3, 'a')
    # b: negative controls: every model's upper 95% bound against the margin
    kinds = [('support labels permuted', 'Support labels permuted'),
             ('query genes misaligned', 'Query genes misaligned')]
    ax = style.axes_mm(fig, 128, 14, 48, 22)
    for k, (kind, label) in enumerate(kinds):
        sub = ctl[ctl.control == kind]
        jitter = np.linspace(-0.22, 0.22, len(sub))
        for (_, r), dy in zip(sub.sort_values('upper95_pp').iterrows(), jitter):
            cell = r.model in ('G1v2p', 'C1v2p', 'C0')
            ax.plot(r.upper95_pp, k + dy, 'o', ms=2.6 if cell else 2.0,
                    color=style.SCPFN if r.model == 'G1v2p' else ('#9AA5B1' if not cell else style.SCPFN_LIGHT),
                    mec='white', mew=0.2, zorder=3 if r.model == 'G1v2p' else 2)
        ax.text(5.2, k - 0.3, f"{int((sub.passed == 'True').sum())}/{len(sub)} pass", fontsize=5, va='bottom')
    ax.axvline(float(ctl.margin_pp.iloc[0]), color=style.AMBER, lw=0.7, ls='--')
    style.zero_line(ax)
    style.tidy_rows(ax, [label for _, label in kinds])
    ax.set_xlim(-0.5, 6.5)
    ax.set_xlabel('Upper 95% bound of accuracy above chance (points)')
    ax.set_title('S1 negative controls, every model (teal, scPFN)', fontsize=5.5)
    style.label_at(fig, 92, 3, 'b')
    # c: calibration heatmap
    models_c = ['G1v2p', 'tabpfn35', 'tabicl_v2', 'c2b40k', 'kumo_large', 'k2b_l40k', 'lr', 'knn'] + style.FMS
    mat = np.full((len(models_c), 3), np.nan)
    for i, m in enumerate(models_c):
        for j, b in enumerate(B3):
            r = cal[(cal.model == m) & (cal.budget == b)]
            if len(r) and r.ece15.iloc[0]:
                mat[i, j] = float(r.ece15.iloc[0])
    ax = style.axes_mm(fig, 30, 72, 22, 66)
    style.heatgrid(ax, mat, [style.NAMES[m] for m in models_c], B3, fmt='{:.2f}',
                   cmap=matplotlib.colormaps['OrRd'], vmin=0, vmax=0.5, size=5)
    ax.set_title('Expected calibration error, S1', fontsize=5.5)
    ax.set_xlabel('Labelled cells per class')
    style.label_at(fig, 1, 65, 'c')
    # d: reliability of scPFN
    ax = style.axes_mm(fig, 72, 74, 32, 32)
    for b, color in zip(B3, ['#8CC5C2', '#2A9D8F', style.SCPFN]):
        sub = bins[bins.budget == b].copy()
        if sub.empty:
            continue
        sub = sub[pd.to_numeric(sub.n) > 0]
        ax.plot(pd.to_numeric(sub.conf), pd.to_numeric(sub.acc), 'o-', ms=2, lw=0.8, color=color,
                label=f'{b} cell{"s" if b != "1" else ""}')
    ax.plot([0, 1], [0, 1], color='#999999', lw=0.5, ls='--')
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel('Confidence')
    ax.set_ylabel('Accuracy')
    ax.set_title('scPFN reliability, S1', fontsize=5.5)
    ax.legend(fontsize=5, loc='upper left', handlelength=1.2)
    style.label_at(fig, 62, 65, 'd')
    # e: seconds per task
    sec['seconds_median'] = sec.seconds_median.astype(float)
    sec = sec.set_index('model').reindex([m for m in models_c if m in set(sec.model)])
    ax = style.axes_mm(fig, 136, 74, 40, 60)
    ax.barh(range(len(sec)), sec.seconds_median,
            color=[style.SCPFN if m.startswith('G1v2p') else '#8E9AA6' for m in sec.index], height=0.6)
    ax.set_xscale('log')
    style.plain_log_ticks(ax, 'x')
    style.tidy_rows(ax, ['scPFN, all genes' if m == 'G1v2p' else style.NAMES[m] for m in sec.index])
    ax.set_xlabel('Seconds per task, 10 cells per class (median)')
    style.label_at(fig, 110, 65, 'e')
    return style.save(fig, FOLDER, out)
