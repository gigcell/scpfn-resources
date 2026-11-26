"""Extended Data Fig. 7: transfer and prior-effect detail.

a  Kumo-S after 625 (open) or 2,500 (filled) updates of fine-tuning on all scPrior tasks, on cell-type and
   donor-identity tasks only, on difficulty-matched tasks or on generic synthetic tables, minus the released model, on
   a subset of S1.
b  Retention on TabArena: fine-tuned minus released model in balanced accuracy, AUROC over binary tasks and negative
   log-loss over multiclass tasks.
c  The prior effect within scPFN (full minus base configuration, matched variants without the operator) on the S4
   families.
d  The same on the core panels per input view. Bold marks t intervals over 20 draws that exclude zero.
e  The prior effect on S1 with all tasks and without the task on which one arm was defective (post hoc).
All intervals are 95%.
"""
import numpy as np

from . import data, style

FOLDER = 'ExtendedDataFig7'
B3 = ['1', '10', '100']
ALL_TASKS = 'all tasks'


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}', dtype={'budget': str, 'updates': str, 'level': str})


def build(out):
    arm_frame = read('a_kumo_s_fine_tuning.csv')
    ta = read('b_tabarena_retention.csv')
    s4 = read('c_prior_effect_s4.csv')
    core = read('d_prior_effect_core_panels.csv')
    sens = read('e_prior_effect_sensitivity.csv')
    arms = list(dict.fromkeys(arm_frame.label))

    H = 150
    fig = style.figure(H)
    # a
    for k, b in enumerate(('1', '10')):
        ax = style.axes_mm(fig, 30 + k * 30, 10, 26, 30)
        for i, label in enumerate(arms):
            for updates, off, face in (('625', -0.14, 'white'), ('2500', 0.14, None)):
                r = arm_frame[(arm_frame.label == label) & (arm_frame.updates == updates) &
                              (arm_frame.budget == b)].iloc[0]
                c = style.GENERIC if label == 'Generic tables' else style.KUMO_S
                ax.plot([r.lo, r.hi], [i + off] * 2, color=c, lw=0.8)
                ax.plot(r.estimate, i + off, 'o', ms=3, mfc=face or c, mec=c, mew=0.7)
        style.zero_line(ax)
        style.tidy_rows(ax, arms if k == 0 else [''] * 4)
        ax.set_title(f'{b} cell{"s" if b != "1" else ""} per class', fontsize=5.5)
        if k == 0:
            ax.set_xlabel('Change vs released Kumo-S (points)', fontsize=5.5, loc='left')
    fig.text(30 / 180, 1 - 47 / H, 'open: 625 updates, filled: 2,500 updates', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 1, 3, 'a')
    # b
    metrics = [('BA difference (pp)', 'Balanced accuracy\n(21 tasks, points)'),
               ('AUC difference (pp)', 'AUROC\n(15 binary, points)'),
               ('minus log-loss difference', '− log-loss\n(6 multiclass)')]
    rows = ['TabICLv2 + scPrior', 'Kumo-L + scPrior', 'Kumo-S, all scPrior tasks', 'Kumo-S, cell type and donor only',
            'Kumo-S, difficulty-matched', 'Kumo-S, generic tables']
    for k, (metric, title) in enumerate(metrics):
        ax = style.axes_mm(fig, 125 + k * 18.5, 10, 16, 30)
        sub = ta[ta.metric == metric]
        for i, label in enumerate(rows):
            r = sub[sub.label == label]
            if r.empty:
                continue
            r = r.iloc[0]
            c = style.GENERIC if 'generic' in label else (style.KUMO_S if 'Kumo-S' in label else
                                                          (style.TABICL if 'TabICL' in label else style.KUMO))
            ax.plot([r.lo, r.hi], [i, i], color=c, lw=0.8)
            ax.plot(r.estimate, i, 'o', ms=3, color=c, mec='white', mew=0.3)
        style.zero_line(ax)
        style.tidy_rows(ax, rows if k == 0 else [''] * len(rows))
        ax.set_title(title, fontsize=5)
    fig.text(125 / 180, 1 - 47 / H, 'TabArena: fine-tuned minus released model', fontsize=5, color=style.MUTED,
             va='top')
    style.label_at(fig, 90, 3, 'b')
    # c: prior effect on S4
    fams = [f for f in ['disease', 'age', 'sex_masked', 'donor_all', 'perturbation', 'pert_unmasked', 'sex_unmasked',
                        'stage'] if f in set(s4.family)]
    short = {'disease': 'Disease', 'age': 'Age group', 'sex_masked': 'Sex, masked', 'donor_all': 'Donor, pooled',
             'perturbation': 'Perturbation, masked', 'pert_unmasked': 'Perturbation, unmasked',
             'sex_unmasked': 'Sex, unmasked', 'stage': 'Stage'}
    ax = style.axes_mm(fig, 36, 62, 50, 40)
    ylabels = []
    y = 0
    for fam in fams:
        sub = s4[s4.family == fam]
        for _, r in sub.iterrows():
            if np.isfinite(r.lo):
                ax.plot([r.lo, r.hi], [y, y], color=style.SCPFN, lw=0.8)
            ax.plot(r.estimate, y, 'o', ms=2.8, color=style.SCPFN, mec='white', mew=0.3)
            unit = 'donors' if r.level.startswith('k') else 'cells'
            ylabels.append(f"{short.get(fam, fam)}, {r.level.lstrip('kb')} {unit}")
            y += 1
    style.zero_line(ax)
    style.tidy_rows(ax, ylabels, fontsize=5)
    ax.set_xlabel('Full − base configuration (points)')
    ax.set_title('S4 (donor AUROC or balanced accuracy)', fontsize=5.5)
    style.label_at(fig, 1, 55, 'c')
    # d: core panels by view and budget
    views = ['all', 'hvg2000', 'hvg8192', 'rand8192']
    panels = ['pbmc_l1', 'pbmc_l2', 'zebra_dev', 'zebra_ood']
    names = {'pbmc_l1': 'PBMC coarse', 'pbmc_l2': 'PBMC fine', 'zebra_dev': 'Cortex development',
             'zebra_ood': 'Cortex held-out studies'}
    mat = np.full((len(panels) * 3, len(views)), np.nan)
    rlabels = []
    for i, pn in enumerate(panels):
        for k, b in enumerate(B3):
            rlabels.append(f'{names[pn]}, {b}')
            for j, vw in enumerate(views):
                r = core[(core.panel == pn) & (core.budget == b) & (core.view == vw)]
                if len(r):
                    mat[i * 3 + k, j] = float(r.ba_mean.iloc[0])
    ax = style.axes_mm(fig, 128, 62, 32, 50)
    lo = np.zeros_like(mat, dtype=bool)
    for i, pn in enumerate(panels):
        for k, b in enumerate(B3):
            for j, vw in enumerate(views):
                r = core[(core.panel == pn) & (core.budget == b) & (core.view == vw)]
                if len(r):
                    lo[i * 3 + k, j] = float(r.ba_lo.iloc[0]) > 0 or float(r.ba_hi.iloc[0]) < 0
    style.heatgrid(ax, mat, rlabels, ['all', '2,000\nHVGs', '8,192\nHVGs', '8,192\nrandom'], fmt='{:.1f}', center=0,
                   bold=lo, size=5)
    ax.set_title('Core panels, full − base configuration', fontsize=5.5)
    style.label_at(fig, 92, 55, 'd')
    # e: sensitivity
    every = sens[sens.tasks == ALL_TASKS]
    posthoc = sens[sens.tasks != ALL_TASKS]
    ax = style.axes_mm(fig, 30, 118, 55, 22)
    prim = []
    for b in B3:
        r = every[every.budget == b].iloc[0]
        prim.append((b, r['mean'], r.ci95_lo, r.ci95_hi))
    for i, (b, m_, l_, h_) in enumerate(prim):
        ax.plot([l_, h_], [i - 0.15] * 2, color=style.SCPFN, lw=0.8)
        ax.plot(m_, i - 0.15, 'o', ms=3, color=style.SCPFN, mec='white', mew=0.3)
        r = posthoc[posthoc.budget == b].iloc[0]
        ax.plot([float(r.ci95_lo), float(r.ci95_hi)], [i + 0.15] * 2, color=style.SCPFN_LIGHT, lw=0.8)
        ax.plot(float(r['mean']), i + 0.15, 'o', ms=3, mfc='white', mec=style.SCPFN, mew=0.7)
    style.zero_line(ax)
    style.tidy_rows(ax, [f'{b} cell{"s" if b != "1" else ""}' for b in B3])
    ax.set_xlabel('Full − base configuration on S1 (points)')
    fig.text(88 / 180, 1 - 122 / H, 'filled: all tasks\nopen: without tasks with a defective arm', fontsize=5,
             color=style.MUTED, va='top')
    style.label_at(fig, 1, 112, 'e')
    return style.save(fig, FOLDER, out)
