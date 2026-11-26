"""Fig. 5: predictions follow Alzheimer's pathology beyond the labels, and explanations recover drug responses.

a  ROSMAP, CERAD 1 versus 4: recovery of the atlas genes higher in definite Alzheimer's disease by scPFN's attributions
   (average precision divided by that of random genes of matched detection, expression and variation) against labelled
   donors per class; dashed, the class-mean difference of the labelled donors; open symbols, supports with permuted
   labels; squares, every ROSMAP donor explained once by cross-fitting
b  donor AUROC of the same predictions
c  rank of microglial genes of the atlas analysis in scPFN's attributions; squares, the cohort; diamonds, Mount Sinai
   donors classified with ROSMAP supports
d  cohort scale, microglia: median margin of single nuclei towards CERAD 1 by supertype, in CERAD 1 and CERAD 4 donors
e  fraction of a donor's microglial nuclei called towards CERAD 1 against Braak stage, by class and bank
f  donor evidence of cognitively unimpaired donors and donors with dementia among donors with CERAD 1-2 and Braak
   stage IV or higher
g  sci-Plex3: recovery of held-out drug-response genes per drug (ticks, random genes)
h  CRISPR interference: recovery of the depleted target and of the downstream response (dashed, random genes)
"""
import matplotlib.lines as mlines
import numpy as np

from . import data, style

FIG = 'Fig5'
H = 146
CT_STYLE = {'micro': ('Microglia', style.SCPFN), 'l23it': ('L2/3 IT neurons', '#3F69A5'),
            'oligo': ('Oligodendrocytes', '#B5838D')}
LEVELS = [('2', 2), ('4', 4), ('8', 8), ('40', 40), ('112', 112)]
COHORT_X = np.log2(300)     # axis position of the cohort, labelled 'all'
GENES_G = [('PTPRG', '#167C80', 'ad'), ('DPYD', '#3F69A5', 'ad'), ('FKBP5', '#B5838D', 'ad'), ('CPM', '#8A9A5B', 'ad'),
           ('LPAR6', '#C8553D', 'nonad')]
SUPERTYPES = ['Micro-PVM_1', 'Micro-PVM_2', 'Micro-PVM_2_1-SEAAD', 'Micro-PVM_2_3-SEAAD', 'Micro-PVM_3-SEAAD',
              'Micro-PVM_4-SEAAD']
AD_COLOR, CTRL_COLOR = style.SCPFN, '#9A9A9A'


def rosmap_row(fig, y0):
    rec = data.read(FIG, 'Fig5a_gene_recovery.csv')
    auc = data.read(FIG, 'Fig5b_donor_auroc.csv')
    # a: recovery of the atlas genes higher in AD (AP / matched null) against donors per class
    ax = style.axes_mm(fig, 16, y0 + 6, 40, 24)
    for ct, (name, color) in CT_STYLE.items():
        sub = rec[rec.cell_type == ct]
        bench = sub[sub.ranking == 'scpfn']
        ax.plot(bench.x_log2_donors.to_numpy(), bench.recovery.to_numpy(), '-o', color=color, ms=2.6, lw=0.9,
                label=name)
        sd = sub[sub.ranking == 'support_mean_difference']
        if len(sd):
            ax.plot(sd.x_log2_donors.to_numpy(), sd.recovery.to_numpy(), '--', color=color, lw=0.7, alpha=0.8)
        perm = sub[sub.ranking == 'scpfn_permuted']
        if len(perm):
            ax.plot(perm.x_log2_donors.iloc[0], perm.recovery.iloc[0], 'o', mfc='white', mec=color, ms=2.6, mew=0.7)
        pc = sub[sub.ranking == 'scpfn_cohort']
        if len(pc):
            ax.plot(pc.x_log2_donors.iloc[0], pc.recovery.iloc[0], 's', color=color, ms=3.0)
        pp = sub[sub.ranking == 'scpfn_cohort_permuted']
        if len(pp):
            ax.plot(pp.x_log2_donors.iloc[0], pp.recovery.iloc[0], 's', mfc='white', mec=color, ms=3.0, mew=0.7)
    ax.axhline(1, color=style.MUTED, lw=0.5, ls=':')
    ax.set_ylim(0.85, 3.95)
    ticks = [np.log2(n) for _, n in LEVELS] + [COHORT_X]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(n) for _, n in LEVELS] + ['all'], fontsize=5)
    ax.set_xlabel('Donors per class in the support', fontsize=5)
    ax.set_ylabel('Recovery of genes higher in AD\n(AP / matched null)', fontsize=5)
    handles = [mlines.Line2D([], [], color=c, marker='o', ms=2.6, lw=0.9, label=n) for n, c in CT_STYLE.values()]
    handles += [mlines.Line2D([], [], color=style.MUTED, ls='--', lw=0.7, label='support mean difference'),
                mlines.Line2D([], [], color=style.MUTED, marker='o', mfc='white', ls='none', ms=2.6,
                              label='permuted labels')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(-0.02, 1.06), fontsize=5, frameon=False,
              handlelength=1.6, labelspacing=0.3)
    # b: donor AUROC against donors per class
    ax2 = style.axes_mm(fig, 72, y0 + 6, 32, 24)
    for ct, (name, color) in CT_STYLE.items():
        sub = auc[auc.cell_type == ct]
        bench = sub[sub.predictions == 'scpfn']
        if len(bench):
            ax2.plot(bench.x_log2_donors.to_numpy(), bench.auroc.to_numpy(), '-o', color=color, ms=2.6, lw=0.9)
        pa = sub[sub.predictions == 'scpfn_cohort']
        if len(pa):
            ax2.plot(pa.x_log2_donors.iloc[0], pa.auroc.iloc[0], 's', color=color, ms=3.0)
        pp = sub[sub.predictions == 'scpfn_cohort_permuted']
        if len(pp):
            ax2.plot(pp.x_log2_donors.iloc[0], pp.auroc.iloc[0], 's', mfc='white', mec=color, ms=3.0, mew=0.7)
    ax2.axhline(0.5, color=style.MUTED, lw=0.5, ls=':')
    ax2.set_xticks(ticks)
    ax2.set_xticklabels([str(n) for _, n in LEVELS] + ['all'], fontsize=5)
    ax2.set_xlabel('Donors per class in the support', fontsize=5)
    ax2.set_ylabel('Donor AUROC', fontsize=5)
    style.label_at(fig, 1, y0, 'a')
    style.label_at(fig, 60, y0, 'b')


def rank_panel(fig, y0):
    """c: microglial genes of the atlas analysis climb scPFN's ranking as donors per class grow (AD side: genes higher
    in CERAD 1; non-AD side: homeostatic genes lower in it), with permuted labels, the cohort and the Mount Sinai donors."""
    nr = data.read(FIG, 'Fig5c_gene_ranks.csv')
    ax = style.axes_mm(fig, 124, y0 + 6, 34, 24)
    for gene, color, side in GENES_G:
        sub = nr[nr.gene == gene]
        bench = sub[sub.source == 'benchmark']
        ls = '-' if side == 'ad' else '--'
        ax.plot(bench.x_log2_donors.to_numpy(), bench.median_rank.to_numpy(), ls, marker='o', color=color, ms=2.4,
                lw=0.8, label=gene)
        perm = sub[sub.source == 'benchmark, permuted labels']
        if len(perm):
            ax.plot(perm.x_log2_donors.iloc[0], perm.median_rank.iloc[0], 'o', mfc='white', mec=color, ms=2.4,
                    mew=0.6)
        for source, mk in (('cohort', 's'), ('Mount Sinai donors, ROSMAP supports', 'D')):
            q = sub[sub.source == source]
            if len(q):
                ax.plot(q.x_log2_donors.iloc[0], q.median_rank.iloc[0], mk, color=color, ms=2.8)
    ax.set_yscale('log')
    ax.set_ylim(2e4, 0.7)
    ax.set_yticks([1, 10, 100, 1000, 10000])
    ax.set_yticklabels(['1', '10', '100', '1,000', '10,000'], fontsize=5)
    ax.minorticks_off()
    ax.set_xticks([np.log2(n) for _, n in LEVELS] + [COHORT_X])
    ax.set_xticklabels([str(n) for _, n in LEVELS] + ['all'], fontsize=5)
    ax.set_xlabel('Donors per class in the support', fontsize=5)
    ax.set_ylabel('Rank among microglial genes', fontsize=5)
    handles = [mlines.Line2D([], [], color=c, marker='o', ms=2.4, lw=0.8, ls='-' if sd == 'ad' else '--', label=g)
               for g, c, sd in GENES_G]
    handles += [mlines.Line2D([], [], color=style.MUTED, marker='s', ls='none', ms=2.6, label='cohort'),
                mlines.Line2D([], [], color=style.MUTED, marker='D', ls='none', ms=2.6, label='Mount Sinai')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=5, frameon=False,
              handlelength=1.6)
    style.label_at(fig, 112, y0, 'c')


def sciplex_panel(fig, y0):
    """g: average precision of the held-out response genes per drug and ranking; ticks, random genes."""
    rec = data.read(FIG, 'Fig5g_sciplex_recovery.csv')
    drugs = rec[rec.method == 'scpfn_ovr'].sort_values(['line', 'ap'])[['line', 'drug', 'mechanism']].values.tolist()
    ax = style.axes_mm(fig, 40, y0 + 6, 50, 46)
    methods = [('scpfn_ovr', style.SCPFN, 'o', 'scPFN, one sweep'), ('k2b_ovr', style.KUMO, 'D', 'Kumo-L + scPrior'),
               ('support_wilcoxon', style.CLASSICAL, 's', 'Differential expression,\nsupport cells'),
               ('mean_expression', '#B8B8B8', 'v', 'Mean expression')]
    for i, (line, drug, mech) in enumerate(drugs):
        for m, color, mk, _ in methods:
            r = rec[(rec.line == line) & (rec.drug == drug) & (rec.method == m)]
            if len(r):
                v = float(r.ap.iloc[0])
                ax.plot(v, i, mk, color=color, ms=2.8 if m == 'scpfn_ovr' else 2.4, mec='white', mew=0.3, zorder=3)
        prev = float(rec[(rec.line == line) & (rec.drug == drug) & (rec.method == 'random_genes')].ap.iloc[0])
        ax.plot(prev, i, '|', color=style.MUTED, ms=4, mew=0.6)
        ax.axhline(i, color='#F0F0F0', lw=0.4, zorder=0)
    ax.set_xscale('log')
    ax.set_xticks([0.001, 0.01, 0.1])
    ax.set_xticklabels(['0.001', '0.01', '0.1'], fontsize=5)
    ax.minorticks_off()
    ax.set_yticks(range(len(drugs)))
    ax.set_yticklabels([f"{line} {drug.split(' (')[0]} ({mech.replace('Microtubule Associated', 'microtubule').replace('Aurora kinase', 'Aurora').replace('Histone methyltransferase', 'HMT')})"
                        for line, drug, mech in drugs], fontsize=5)
    ax.tick_params(axis='y', length=0)
    ax.set_ylim(len(drugs) - 0.5, -0.5)
    ax.set_xlabel('Average precision, held-out response genes', fontsize=5)
    style.label_at(fig, 1, y0, 'g')


def supertype_panel(fig, y0):
    """d: per-nucleus margin by microglial supertype, CERAD 1 vs 4 donors, ROSMAP and Mount Sinai."""
    df = data.read(FIG, 'Fig5d_supertype_margins.csv')
    banks = [('ROSMAP', 'o', -0.17), ('Mount Sinai', 'D', 0.17)]
    ax = style.axes_mm(fig, 16, y0 + 6, 46, 24)
    for i, st in enumerate(SUPERTYPES):
        for bank, mk, dx in banks:
            r = df[(df.bank == bank) & (df.supertype == st)]
            if r.empty:
                continue
            m1, m0 = float(r.median_margin_cerad1.iloc[0]), float(r.median_margin_cerad4.iloc[0])
            ax.plot([i + dx, i + dx], [m0, m1], '-', color='#CFCFCF', lw=0.7, zorder=1)
            ax.plot(i + dx, m1, mk, color=AD_COLOR, ms=2.6, mec='white', mew=0.3, zorder=3)
            ax.plot(i + dx, m0, mk, color=CTRL_COLOR, ms=2.6, mec='white', mew=0.3, zorder=3)
    ax.axhline(0, color=style.MUTED, lw=0.5, ls=':')
    ax.set_ylim(-0.1, 0.33)
    ax.set_xticks(range(len(SUPERTYPES)))
    ax.set_xticklabels([s.replace('Micro-PVM_', '').replace('-SEAAD', '') for s in SUPERTYPES], fontsize=5)
    ax.set_xlabel('Microglial supertype (Micro-PVM_)', fontsize=5)
    ax.set_ylabel('Median nucleus margin\n(towards CERAD 1)', fontsize=5)
    handles = [mlines.Line2D([], [], color=AD_COLOR, marker='o', ls='none', ms=2.6, label='CERAD 1 donors'),
               mlines.Line2D([], [], color=CTRL_COLOR, marker='o', ls='none', ms=2.6, label='CERAD 4 donors'),
               mlines.Line2D([], [], color=style.MUTED, marker='o', mfc='white', ls='none', ms=2.6, label='ROSMAP'),
               mlines.Line2D([], [], color=style.MUTED, marker='D', mfc='white', ls='none', ms=2.6,
                             label='Mount Sinai')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(-0.02, 1.04), fontsize=5, frameon=False,
              handlelength=1.0, ncol=2, columnspacing=0.8, labelspacing=0.3)
    style.label_at(fig, 1, y0, 'd')


def braak_panel(fig, y0):
    """e: fraction of a donor's microglial nuclei with margin > 0 against Braak stage, by CERAD class and bank
    (mean and s.e.m. over donors, stages with at least five donors)."""
    d = data.read(FIG, 'Fig5e_braak_fraction.csv')
    ax = style.axes_mm(fig, 80, y0 + 6, 40, 24)
    for bank, ls, mk, dx in (('ROSMAP', '-', 'o', -0.09), ('Mount Sinai', '--', 'D', 0.09)):
        for cerad, color in ((1, AD_COLOR), (4, CTRL_COLOR)):
            g = d[(d.bank == bank) & (d.cerad == cerad)]
            if g.empty:
                continue
            ax.errorbar(g.braak + dx, g['mean_fraction'], yerr=g['sem'], fmt=mk + ls, color=color, ms=2.4, lw=0.8,
                        elinewidth=0.5, capsize=0, mfc=color if bank == 'ROSMAP' else 'white', mec=color, mew=0.6)
    ax.set_xticks(range(7))
    ax.set_xticklabels(['0', 'I', 'II', 'III', 'IV', 'V', 'VI'], fontsize=5)
    ax.set_xlabel('Braak stage', fontsize=5)
    ax.set_ylabel('Microglial nuclei called\ntowards CERAD 1 (fraction)', fontsize=5)
    handles = [mlines.Line2D([], [], color=style.MUTED, marker='o', ls='-', ms=2.4, lw=0.8, label='ROSMAP'),
               mlines.Line2D([], [], color=style.MUTED, marker='D', mfc='white', ls='--', ms=2.4, lw=0.8,
                             label='Mount Sinai')]
    ax.legend(handles=handles, loc='lower right', fontsize=5, frameon=False, handlelength=1.8)
    style.label_at(fig, 66, y0, 'e')


def resilience_panel(fig, y0):
    """f: donor evidence (mean predicted probability of CERAD 1-2) of cognitively unimpaired donors and donors with
    dementia among donors with CERAD 1-2 and Braak stage IV or higher, ROSMAP and Mount Sinai."""
    d = data.read(FIG, 'Fig5f_donor_scores.csv')
    ax = style.axes_mm(fig, 140, y0 + 6, 34, 24)
    rng = np.random.default_rng(0)
    pos = {('ROSMAP', 'cognitively unimpaired'): 0, ('ROSMAP', 'dementia'): 1,
           ('Mount Sinai', 'cognitively unimpaired'): 2.4, ('Mount Sinai', 'dementia'): 3.4}
    for (bank, group), x in pos.items():
        v = d[(d.bank == bank) & (d.group == group)].donor_score.to_numpy()
        if v.size == 0:
            continue
        color = AD_COLOR if group == 'dementia' else CTRL_COLOR
        ax.boxplot([v], positions=[x], widths=0.5, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor='white', edgecolor=color, lw=0.6), medianprops=dict(color=color, lw=0.9),
                   whiskerprops=dict(color=color, lw=0.6), capprops=dict(color=color, lw=0.6))
        ax.plot(x + rng.uniform(-0.16, 0.16, v.size), v, '.', color=color, ms=1.2, alpha=0.6, zorder=3)
    ax.set_xticks([0, 1, 2.4, 3.4])
    ax.set_xticklabels(['NCI', 'AD', 'CDR 0', 'CDR ≥ 1'], fontsize=5)
    ax.text(0.5, -0.17, 'ROSMAP', transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=5)
    ax.text(2.9, -0.17, 'Mount Sinai', transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=5)
    ax.set_xlim(-0.6, 4.0)
    ax.set_ylabel('Donor evidence\n(mean probability, CERAD 1–2)', fontsize=5)
    style.label_at(fig, 128, y0, 'f')


def crispri_panel(fig, y0):
    """h: average precision of the depleted target and of the downstream response per ranking; dashed, random genes."""
    rec = data.read(FIG, 'Fig5h_crispri_recovery.csv')
    groups = ['Target', 'Downstream', 'Downstream, target masked']
    methods = [('scpfn_zero', style.SCPFN, 'o', 'scPFN, deletion'),
               ('scpfn_knockin', style.SCPFN_LIGHT, 'o', 'scPFN, knock-in'),
               ('k2b_exact', style.KUMO, 'D', 'Kumo-L + scPrior'),
               ('support_wilcoxon', style.CLASSICAL, 's', 'Differential expression'),
               ('mean_expression', '#B8B8B8', 'v', 'Mean expression'),
               ('depletion', '#E9A03B', '^', 'Depletion (query labels)')]
    ax = style.axes_mm(fig, 140, y0 + 6, 38, 40)
    for gi, group in enumerate(groups):
        for mi, (m, color, mk, _) in enumerate(methods):
            r = rec[(rec.group == group) & (rec.method == m)]
            if len(r):
                v = float(r.value.iloc[0])
                x = gi + (mi - (len(methods) - 1) / 2) * 0.13
                ax.plot(x, v, mk, color=color, ms=2.8, mec='white', mew=0.3, zorder=3)
        prev = float(rec[(rec.group == group) & (rec.method == 'random_genes')].value.iloc[0])
        ax.plot([gi - 0.42, gi + 0.42], [prev, prev], '--', color=style.MUTED, lw=0.6)
    ax.set_yscale('log')
    ax.set_yticks([0.0001, 0.001, 0.01, 0.1])
    ax.set_yticklabels(['0.0001', '0.001', '0.01', '0.1'], fontsize=5)
    ax.minorticks_off()
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(['Target', 'Downstream', 'Downstream,\nmasked'], fontsize=5)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel('Average precision', fontsize=5)
    handles = [mlines.Line2D([], [], color=c, marker=mk, ls='none', ms=2.8, label=n.replace('scPFN, deletion',
               'scPFN, one sweep (deletion)')) for _, c, mk, n in methods]
    handles.append(mlines.Line2D([], [], color=style.MUTED, ls='--', lw=0.6, marker='|', ms=4, label='random genes'))
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(94 / 180, 1 - (y0 + 6) / H), fontsize=5,
               frameon=False, handlelength=1.4)
    style.label_at(fig, 128, y0, 'h')


def build(out):
    fig = style.figure(H)
    rosmap_row(fig, 3)
    rank_panel(fig, 3)
    for panel in (supertype_panel, braak_panel, resilience_panel):
        panel(fig, 44)
    sciplex_panel(fig, 86)
    crispri_panel(fig, 86)
    return style.save(fig, 'Fig5', out)
