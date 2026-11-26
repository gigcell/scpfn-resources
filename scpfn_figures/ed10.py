"""Extended Data Fig. 10: explanation detail.

a  Agreement of scPFN's attributions with exact gene deletion per task, for the one sweep, its linearized and logit
   variants, gradient × input and integrated gradients.
b  Fraction of predictions that change as the top-ranked genes are deleted, for scPFN's one-sweep ranking and for
   random expressed genes (mean over tasks).
c  Overlap of the 20 top-ranked genes between support draws, per method.
d  Recovery of CRISPR-interference targets (average precision, grey points for tasks, dashed line for random
   rankings).
e  Expression and one-sweep attribution of IL7R and NKG7 in PBMCs and of PLP1 and CLDN5 in human cortex.
"""
import numpy as np
import pandas as pd

from . import data, style

FOLDER = 'ExtendedDataFig10'
# row labels of panel c, by model and attribution method
METHOD_NAMES = {('G1v2p', 'one sweep'): 'scPFN, one sweep', ('G1v2p', 'one sweep, linearized'): 'scPFN, linearized',
                ('G1v2p', 'one sweep, logit'): 'scPFN, logit', ('G1v2p', 'gradient × input'): 'scPFN, gradient × input',
                ('G1v2p', 'integrated gradients'): 'scPFN, integrated gradients',
                ('de', 'Wilcoxon test on support cells'): 'DE, support cells',
                ('k2b_l40k', 'exact deletion'): 'Kumo-L + prior, exact', ('lr', '|coefficient|'): 'LR, |coefficient|',
                ('lr', 'coefficient × expression'): 'LR, coefficient × expression',
                ('tabpfn35', 'exact deletion'): 'TabPFN-3.5, exact'}


def read(name, **kwargs):
    return data.read(FOLDER, f'{FOLDER}{name}', **kwargs)


def build(out):
    text = dict(dtype=str, keep_default_na=False)
    tm = read('a_agreement_with_exact_deletion.csv', **text)
    curves = read('b_deletion_curves.csv', **text)
    st = read('c_top20_stability.csv', **text)
    gt = read('d_crispri_recovery.csv', **text)
    gt['ap'] = gt.ap.astype(float)
    gt['prevalence'] = gt.prevalence.astype(float)
    cells = read('e_marker_overlays.csv')
    methods = [('one_sweep', 'one sweep'), ('one_sweep_linearized', 'one sweep, linearized'),
               ('one_sweep_logit', 'one sweep, logit'), ('gradient_x_input', 'gradient × input'),
               ('integrated_gradients', 'integrated gradients')]

    H = 118
    fig = style.figure(H)
    # a
    tasks = list(dict.fromkeys(tm.task))
    ax = style.axes_mm(fig, 40, 10, 44, 44)
    marks = ['o', 'D', 'v', '^', 's']
    for k, (method, label) in enumerate(methods):
        col = f'rho_{method}'
        vals = pd.to_numeric(tm.set_index('task').reindex(tasks)[col], errors='coerce')
        ax.plot(vals.values, np.arange(len(tasks)) + (k - 2) * 0.1, marks[k], ms=2.6,
                color=style.SCPFN if k == 0 else style.SCPFN_LIGHT, mec='white', mew=0.2, label=label)
    style.tidy_rows(ax, tasks, fontsize=5)
    ax.set_xlabel('Agreement with exact deletion (ρ per cell)')
    ax.set_xlim(0, 1.02)
    ax.legend(fontsize=5, loc='upper left', bbox_to_anchor=(-0.9, -0.16), ncol=3, handlelength=0.8, borderaxespad=0)
    style.label_at(fig, 1, 3, 'a')
    # b
    ax = style.axes_mm(fig, 96, 10, 26, 34)
    for ordering, label, color in (('one-sweep ranking', 'scPFN, one-sweep ranking', style.SCPFN),
                                   ('random expressed genes', 'random expressed genes', '#9A9A9A')):
        sub = curves[(curves.model == 'G1v2p') & (curves.ordering == ordering)].copy()
        sub['k'] = sub.k.astype(int)
        sub['flip_fraction'] = sub.flip_fraction.astype(float)
        mean = sub.groupby('k').flip_fraction.mean()
        ax.plot(mean.index, mean.values, '-', lw=1.0, color=color, label=label)
    ax.set_xlabel('Genes deleted (top-ranked first)')
    ax.set_ylabel('Predictions changed (fraction)')
    ax.legend(fontsize=5, loc='upper left', bbox_to_anchor=(0.0, -0.3), handlelength=1.2, borderaxespad=0)
    ax.set_title('Deletion curves, mean over tasks', fontsize=5.5)
    style.label_at(fig, 86, 3, 'b')
    # c
    ax = style.axes_mm(fig, 150, 10, 27, 36)
    meths = list(dict.fromkeys(zip(st.model, st.method)))
    values = [pd.to_numeric(st[(st.model == m) & (st.method == meth)].o20, errors='coerce').dropna().values
              for m, meth in meths]
    for i, ((m, _), d) in enumerate(zip(meths, values)):
        ax.plot(d, np.full(len(d), i) + np.linspace(-0.2, 0.2, len(d)), 'o', ms=1.8,
                color=style.SCPFN if m == 'G1v2p' else '#8E9AA6')
        if len(d):
            ax.plot(np.median(d), i, '|', ms=6, color=style.INK)
    style.tidy_rows(ax, [METHOD_NAMES.get(mm, ', '.join(mm)) for mm in meths], fontsize=5)
    ax.set_xlabel('Top-20 overlap across draws')
    ax.set_xlim(0, 1)
    style.label_at(fig, 124, 3, 'c')
    # d: CRISPRi
    rows = [('G1v2p', 'one sweep', 'scPFN, one sweep'),
            ('tabpfn35', 'exact deletion', 'TabPFN-3.5, exact deletion'),
            ('tabpfn35', 'KernelSHAP', 'TabPFN-3.5, KernelSHAP'),
            ('tabpfn35', 'permutation', 'TabPFN-3.5, permutation'),
            ('k2b_l40k', 'exact deletion', 'Kumo-L + prior, exact deletion'),
            ('k2b_l40k', 'KernelSHAP', 'Kumo-L + prior, KernelSHAP'),
            ('k2b_l40k', 'permutation', 'Kumo-L + prior, permutation'),
            ('lr', '|coefficient|', 'LR, |coefficient|'), ('de', 'Wilcoxon test on support cells', 'DE, support cells')]
    ax = style.axes_mm(fig, 40, 74, 44, 36)
    for i, (m, meth, label) in enumerate(rows):
        sub = gt[(gt.model == m) & (gt.method == meth)]
        if sub.empty:
            continue
        mean = sub.ap.mean()
        ax.plot(sub.ap, np.full(len(sub), i), 'o', ms=1.8, color='#BBBBBB')
        ax.plot(mean, i, 'o', ms=3.2, color=style.SCPFN if m == 'G1v2p' else ('#5D6B78' if m in ('lr', 'de') else
                                                                             (style.TABPFN if m == 'tabpfn35' else
                                                                              style.KUMO)))
    ax.axvline(gt.prevalence.mean(), color=style.MUTED, ls='--', lw=0.6)
    style.tidy_rows(ax, [label for _, _, label in rows])
    ax.set_xlabel('Average precision, CRISPRi targets')
    ax.set_xlim(0, None)
    style.label_at(fig, 1, 67, 'd')
    # e: marker overlays
    pb = cells[cells.dataset == 'PBMC'].reset_index(drop=True)
    cx = cells[cells.dataset == 'cortex'].reset_index(drop=True)
    panels = [(pb, 'IL7R', 'PBMC'), (pb, 'NKG7', 'PBMC'), (cx, 'PLP1', 'cortex'), (cx, 'CLDN5', 'cortex')]
    for k, (frame, gene, source) in enumerate(panels):
        for j, kind in enumerate(('expression', 'attribution')):
            ax = style.axes_mm(fig, 100 + k * 19.5, 72 + j * 21, 17, 17)
            ax.scatter(frame.umap1, frame.umap2, s=0.6, color='#E3E3E3', lw=0, rasterized=True)
            vals = pd.to_numeric(frame[f'{kind}_{gene}'], errors='coerce')
            ok = np.isfinite(vals)
            if kind == 'expression':
                ax.scatter(frame.umap1[ok], frame.umap2[ok], s=0.8, c=vals[ok], cmap='viridis', lw=0, rasterized=True)
            else:
                v = np.nanmax(np.abs(vals)) or 1
                ax.scatter(frame.umap1[ok], frame.umap2[ok], s=1.2, c=vals[ok], cmap='RdBu_r', vmin=-v, vmax=v, lw=0,
                           rasterized=True)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            if j == 0:
                ax.set_title(f'{gene} ({source})', fontsize=5, fontstyle='italic')
            if k == 0:
                ax.set_ylabel(kind, fontsize=5)
    style.label_at(fig, 90, 67, 'e')
    return style.save(fig, FOLDER, out)
