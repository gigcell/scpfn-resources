"""Fig. 2: a network trained on simulated tasks alone matches general-purpose PFNs, and the same prior improves them.

a  mean balanced accuracy of scPFN (all genes) and of TabPFN-3.5, TabICLv2 and Kumo-L (2,000 highly variable genes)
   with 1, 10 and 100 labelled cells per class on S1 and S3, with the pretraining scale that each developer reports
b  fine-tuning on scPrior: released (open) and prior-trained (filled) TabICLv2 and Kumo-L per budget on S1, S3 and the
   four tasks from species that no foundation model has seen; dashed line: scPFN
c  cellular versus generic tasks: Kumo-S after fine-tuning on scPrior tasks (all, cell-type and donor-identity tasks
   only, or difficulty-matched) or on generic synthetic tables, relative to the released model
d  the prior within scPFN: matched variants finished in the full or the base configuration, per budget on S1, an S3
   subset and the core panels
e  dice plot of all comparisons between the models trained on the prior and the best other model: one die per task
   family (columns) and number of labelled cells or donors per class (rows); its colour gives the verdict for the best
   model trained on the prior, one pip per prior-trained model marks where that model is ahead or level, and a corner
   gives the verdict with foundation models that saw the query cells set aside, where it differs
"""
import matplotlib
import numpy as np

from . import data, style

FOLDER = 'Fig2'
B3 = ['1', '10', '100']
H = 162
# pretraining scale as reported by the model developers
SCALE = {'tabicl_v2': '~35 million synthetic datasets', 'kumo_large': '~137 million synthetic tables',
         'tabpfn35': 'pretraining size not reported'}
SCPFN_TASKS = '384,000 simulated tasks'
MODELS_A = [('G1v2p', 'all', style.SCPFN, 'o'), ('tabpfn35', 'hvg2000', style.TABPFN, 's'),
            ('tabicl_v2', 'hvg2000', style.TABICL, 'D'), ('kumo_large', 'hvg2000', style.KUMO, '^')]
PAIRS = [('tabicl_v2', 'c2b40k', style.TABICL, 'D'), ('kumo_large', 'k2b_l40k', style.KUMO, '^')]
SCOPES = [('s1', 'S1, human\n(72 tasks, 43 with 100 cells)', B3),
          ('s3', 'S3, species\n(37 tasks, 21 with 100 cells)', B3),
          ('unseen', 'Species no model saw\n(4 tasks)', B3[:2])]
ARMS = [('all_tasks', 'All scPrior tasks', 'o'), ('l', 'Cell type and donor only', 's'), ('d', 'Difficulty-matched', 'D'),
        ('g', 'Generic tables', 'x')]
CORE = [('pbmc_l1', 'PBMC coarse', 'o'), ('pbmc_l2', 'PBMC fine', 's'), ('zebra_dev', 'Cortex development', '^'),
        ('zebra_ood', 'Cortex held-out studies', 'D')]

DICE_ROWS = ['1 cell or 2 donors', '10 cells or 4 donors', '100 cells or 8 donors', '34–40 donors', '112 donors']
# (group header, column label)
DICE_COLUMNS = [('Cell type, human', 'Across studies (S1)'), ('Cell type, human', 'After cutoff (S2)'),
                ('Cell type, human', 'New donors (S2)'),
                ('Cell type, species', '12 species (S3)'), ('Cell type, species', 'Unseen species'),
                ('Other targets (S4)', 'Disease'), ('Other targets (S4)', 'Age group'),
                ('Other targets (S4)', 'Sex'), ('Other targets (S4)', 'Perturbation'),
                ('Other targets (S4)', 'Stage'),
                ('Development panels', 'PBMC, coarse'), ('Development panels', 'PBMC, fine'),
                ('Development panels', 'Cortex development'),
                ('Development panels', 'Cortex, held-out'),
                ('Development panels', 'Kidney, 5 types'),
                ('Development panels', 'Kidney, 9 types'),
                ('Development panels', 'Kidney, sex'),
                ("Alzheimer's cohort", 'Pathology')]
DICE_BENCHMARK = ('Cell type, human', 'Cell type, species', 'Other targets (S4)')      # the suites S1 to S4
# (model key, colour, pip position on the die)
DICE_MODELS = [('G1v2p', style.SCPFN, (-1.35, -1.35)), ('c2b40k', style.TABICL, (0.0, 0.0)),
               ('k2b_l40k', style.KUMO, (1.35, 1.35))]
DICE_FACE = {'ahead': '#8CC5C2', 'level': '#F7F7F7', 'behind': '#E9A58F', 'no interval': 'white'}
DICE_SIDE = 5.0


def die(ax, x, y, verdict, pips=(), corner=None, side=DICE_SIDE):
    """A die centred at (x, y) in mm: face colour = verdict; one pip per prior-trained model at its fixed position,
    filled when the model is ahead and open when it is level; corner = the verdict with seen models set aside."""
    from matplotlib.patches import Circle, FancyBboxPatch, Polygon
    dashed = verdict == 'no interval'
    ax.add_patch(FancyBboxPatch((x - side / 2, y - side / 2), side, side, boxstyle='round,pad=0,rounding_size=0.85',
                                fc=DICE_FACE[verdict], ec='#8A8A8A' if dashed else '#4F5B66', lw=0.45,
                                ls=(0, (2, 1.5)) if dashed else '-', zorder=2))
    if corner:
        c = side / 2
        ax.add_patch(Polygon([(x + c - 2.1, y - c), (x + c - 0.85, y - c), (x + c, y - c + 0.85), (x + c, y - c + 2.1)],
                             closed=True, fc=DICE_FACE[corner], ec='#222222', lw=0.45, zorder=4))
    for color, (dx, dy), state in pips:
        if state in ('ahead', 'level'):
            ax.add_patch(Circle((x + dx * side / 5.0, y + dy * side / 5.0), 0.62 * side / 5.0,
                                fc=color if state == 'ahead' else 'white', ec=color, lw=0.7, zorder=3))


def dice(fig, frame):
    """Panel e."""
    pitch, row, x0, y0 = 6.0, 6.0, 31.0, 22.5
    ax = style.canvas(fig, 2, 107, 176, 55)
    ax.text(x0 - 4.4, y0 - 4.6, 'Labelled per class', fontsize=5, ha='right', va='center', color=style.MUTED)
    for i, label in enumerate(DICE_ROWS[:3]):
        ax.text(x0 - 4.4, y0 + i * row, label, fontsize=5, ha='right', va='center')
    last_x = x0 + (len(DICE_COLUMNS) - 1) * pitch
    for i, label in enumerate(DICE_ROWS[3:], start=3):       # levels that only the cohort has, next to its dice
        ax.text(last_x - 4.0, y0 + i * row, label, fontsize=5, ha='right', va='center')
    start = 0
    for col, (group, label) in enumerate(DICE_COLUMNS):
        ax.text(x0 + col * pitch, y0 - 3.4, label, fontsize=5, rotation=90, ha='center', va='bottom')
        if col == len(DICE_COLUMNS) - 1 or DICE_COLUMNS[col + 1][0] != group:    # group bracket and header below the grid
            xa, xb = x0 + start * pitch - 2.6, x0 + col * pitch + 2.6
            yb = y0 + (4 if group.startswith('Alz') else 2) * row + 4.1
            ax.plot([xa, xa, xb, xb], [yb - 0.8, yb, yb, yb - 0.8], color='#6B6B6B', lw=0.5)
            ax.text((xa + xb) / 2 - (5.0 if group.startswith('Dev') else 0.0), yb + 0.9, group, fontsize=5, ha='center',
                    va='top', color=style.INK)
            start = col + 1
    bench = frame[frame.group.isin(DICE_BENCHMARK)].verdict.value_counts()        # second bracket: the benchmark and its counts
    cols = [c for c, (group, _) in enumerate(DICE_COLUMNS) if group in DICE_BENCHMARK]
    xa, xb, yb = x0 + min(cols) * pitch - 2.6, x0 + max(cols) * pitch + 2.6, y0 + 2 * row + 8.9
    ax.plot([xa, xa, xb, xb], [yb - 0.8, yb, yb, yb - 0.8], color='#6B6B6B', lw=0.5)
    ax.text((xa + xb) / 2, yb + 0.9, f"Benchmark: ahead {bench['ahead']}, level {bench['level']}, behind {bench['behind']}, "
            f"no interval {bench['no interval']}", fontsize=5, ha='center', va='top', color=style.INK)
    for _, r in frame.iterrows():
        pips = [(color, off, r[f'{key}_verdict']) for key, color, off in DICE_MODELS]
        changed = r.verdict_seen_set_aside if r.verdict_seen_set_aside != r.verdict else None
        die(ax, x0 + r.column * pitch, y0 + r.row * row, r.verdict, pips, changed, side=4.8)
    # legend
    from matplotlib.patches import Circle
    lx, ly = 144.5, 16.0
    counts = frame.verdict.value_counts()
    ax.text(lx - 2.1, ly - 6.3, 'Best model trained on the prior', fontsize=5, va='center', fontweight='bold')
    ax.text(lx - 2.1, ly - 4.1, 'against the best other model', fontsize=5, va='center', fontweight='bold')
    for k, verdict in enumerate(('ahead', 'level', 'behind', 'no interval')):
        die(ax, lx - 0.6, ly + k * 3.5, verdict, side=3.0)
        ax.text(lx + 2.2, ly + k * 3.5, f'{verdict} ({counts[verdict]})', fontsize=5, va='center')
    py = ly + 4 * 3.5 + 3.6
    ax.text(lx - 2.1, py - 3.3, 'Pips: each model trained on the prior', fontsize=5, va='center', fontweight='bold')
    ax.text(lx - 2.1, py - 1.1, 'against the best other model', fontsize=5, va='center', fontweight='bold')
    die(ax, lx + 0.3, py + 4.0, 'level', [(color, off, 'ahead') for _, color, off in DICE_MODELS], side=4.8)
    for k, (key, color, _) in enumerate(DICE_MODELS):
        ax.text(lx + 4.2, py + 1.7 + k * 2.3, style.NAMES[key], fontsize=5, va='center', color=color)
    fy = py + 9.6
    ax.add_patch(Circle((lx - 1.4, fy), 0.6, fc='#555555', ec='#555555', lw=0.7))
    ax.text(lx - 0.2, fy, 'ahead', fontsize=5, va='center')
    ax.add_patch(Circle((lx + 7.0, fy), 0.6, fc='white', ec='#555555', lw=0.7))
    ax.text(lx + 8.2, fy, 'level', fontsize=5, va='center')
    ax.text(lx + 13.6, fy, 'no pip: behind', fontsize=5, va='center')
    die(ax, lx - 0.6, fy + 4.6, 'behind', corner='ahead', side=3.0)
    ax.text(lx + 2.2, fy + 3.5, 'corner: verdict without foundation', fontsize=5, va='center')
    ax.text(lx + 2.2, fy + 5.7, 'models that saw the query cells', fontsize=5, va='center')
    style.label_at(fig, 1, 108, 'e')


def build(out):
    values = data.values(FOLDER)
    m = data.read(FOLDER, 'Fig2ab_mean_balanced_accuracy.csv', dtype={'budget': str})
    a = data.read(FOLDER, 'Fig2c_kumo_s_fine_tuning.csv')
    p = data.read(FOLDER, 'Fig2d_full_vs_base_configuration.csv', dtype={'budget': str})
    w = data.read(FOLDER, 'Fig2e_prior_trained_vs_best_other.csv')
    fig = style.figure(H)
    table = m.set_index(['scope', 'model', 'budget'])

    # a: matching (S1, S3)
    for j, (scope, title, budgets) in enumerate(SCOPES[:2]):
        ax = style.axes_mm(fig, 13 + j * 36, 9, 30, 35)
        for model, view, color, marker in MODELS_A:
            y = [table.loc[(scope, model, b), 'mean_ba'] for b in budgets]
            lw, ms = (1.6, 3.6) if model == 'G1v2p' else (0.9, 3.0)
            ax.plot(range(len(budgets)), y, '-', color=color, lw=lw, zorder=3 if model == 'G1v2p' else 2)
            ax.plot(range(len(budgets)), y, marker, color=color, ms=ms, mec='white', mew=0.3,
                    zorder=4 if model == 'G1v2p' else 2)
        style.budgets(ax, [int(b) for b in budgets], 'Labelled cells per class' if j == 0 else '')
        ax.set_ylim(20, 95)
        ax.set_title(title, fontsize=5.5)
        if j == 0:
            ax.set_ylabel('Balanced accuracy (%)')
        else:
            ax.set_yticklabels([])
    fig.axes[-1].xaxis.set_label_coords(-0.1, -0.13)
    L2D = matplotlib.lines.Line2D
    handles = [L2D([], [], color=c, marker=mk, ms=3, lw=1.4 if k == 'G1v2p' else 0.9, mec='white', mew=0.3)
               for k, _, c, mk in MODELS_A]
    names = [f"scPFN ({values['scpfn_parameters_millions']:.1f}M parameters, {SCPFN_TASKS})"] + \
            [f'{style.NAMES[k]} ({SCALE[k]})' for k, _, _, _ in MODELS_A[1:]]
    fig.legend(handles, names, loc='upper left', bbox_to_anchor=(13 / 180, 1 - 53 / H), ncol=1, handlelength=1.6,
               fontsize=5, borderaxespad=0)
    style.label_at(fig, 1, 3, 'a')

    # b: transfer (S1, S3, unseen species)
    x0 = 95
    widths = [27, 27, 18]
    for j, (scope, title, budgets) in enumerate(SCOPES):
        ax = style.axes_mm(fig, x0, 9, widths[j], 35)
        xs = np.arange(len(budgets))
        cell = [table.loc[(scope, 'G1v2p', b), 'mean_ba'] for b in budgets]
        ax.plot(xs, cell, '--', color=style.SCPFN, lw=1.0, zorder=1)
        for k, (released, adapted, color, marker) in enumerate(PAIRS):
            off = -0.13 if k == 0 else 0.13
            for i, b in enumerate(budgets):
                y0 = table.loc[(scope, released, b), 'mean_ba']
                y1 = table.loc[(scope, adapted, b), 'mean_ba']
                ax.annotate('', xy=(i + off, y1), xytext=(i + off, y0),
                            arrowprops=dict(arrowstyle='-|>', color=color, lw=0.7, mutation_scale=5,
                                            shrinkA=1.6, shrinkB=1.8))
                ax.plot(i + off, y0, marker, ms=3.0, mfc='white', mec=color, mew=0.7, zorder=3)
                ax.plot(i + off, y1, marker, ms=3.0, color=color, mec='white', mew=0.3, zorder=3)
        style.budgets(ax, [int(b) for b in budgets], 'Labelled cells per class' if j == 1 else '')
        ax.set_xlim(-0.45, len(budgets) - 0.55)
        ax.set_ylim(20, 95)
        ax.set_title(title, fontsize=5.5)
        if j == 0:
            ax.set_ylabel('Balanced accuracy (%)')
        else:
            ax.set_yticklabels([])
        x0 += widths[j] + 4
    handles = [L2D([], [], color=style.TABICL, marker='D', ms=3, mfc='white', lw=0),
               L2D([], [], color=style.TABICL, marker='D', ms=3, lw=0),
               L2D([], [], color=style.KUMO, marker='^', ms=3, mfc='white', lw=0),
               L2D([], [], color=style.KUMO, marker='^', ms=3, lw=0),
               L2D([], [], color=style.SCPFN, ls='--', lw=1.0)]
    labels = ['TabICLv2, released', 'TabICLv2 + scPrior', 'Kumo-L, released', 'Kumo-L + scPrior', 'scPFN']
    fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(95 / 180, 1 - 53 / H), ncol=3, fontsize=5,
               handlelength=1.4, columnspacing=1.0, borderaxespad=0)
    style.label_at(fig, 84, 3, 'b')

    # c: Kumo-S arms against the generic-table control
    ax = style.axes_mm(fig, 13, 73, 50, 26)
    for k, (arm, name, marker) in enumerate(ARMS):
        sub = a[a.arm == arm]
        off = (k - 1.5) * 0.12
        color = style.GENERIC if arm == 'g' else style.KUMO_S
        for i, (_, r) in enumerate(sub.iterrows()):
            ax.plot([i + off, i + off], [r.lo, r.hi], color=color, lw=0.9)
            ax.plot(i + off, r.estimate, marker, ms=3.2 if arm != 'g' else 3.6, color=color,
                    mec='white' if arm != 'g' else color, mew=0.3 if arm != 'g' else 1.0, zorder=3)
    style.zero_line(ax, 'y')
    style.budgets(ax, [1, 10])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel('Change vs released Kumo-S\n(percentage points)')
    ax.set_title(f"Kumo-S, {int(a.n_tasks.max())} S1 tasks, 2,500 updates", fontsize=5.5)
    handles = [L2D([], [], color=style.GENERIC if arm == 'g' else style.KUMO_S, marker=mk, ms=3, lw=0,
                   mec='white' if arm != 'g' else style.GENERIC) for arm, _, mk in ARMS]
    ax.legend(handles, [n for _, n, _ in ARMS], loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=5,
              handlelength=1.0, borderaxespad=0)
    style.label_at(fig, 1, 66, 'c')

    # d: prior effect within scPFN
    x0 = 108
    for j, (scope, title) in enumerate([('s1', f"S1 ({int(values['full_vs_base_s1_tasks'])} tasks)"),
                                         ('s3_subset', f"S3 subset ({int(values['full_vs_base_s3_subset_tasks'])} tasks)"),
                                         ('core', 'Core panels')]):
        ax = style.axes_mm(fig, x0, 73, 21, 26)
        sub = p[p.scope == scope]
        if scope == 'core':
            for k, (panel, _, marker) in enumerate(CORE):
                rows = sub[sub.panel == panel].set_index('budget')
                for i, b in enumerate(B3):
                    r = rows.loc[b]
                    off = (k - 1.5) * 0.16
                    ax.plot([i + off, i + off], [r.lo, r.hi], color=style.SCPFN_LIGHT, lw=0.8)
                    ax.plot(i + off, r.estimate, marker, ms=3.0, color=style.SCPFN, mec='white', mew=0.3, zorder=3)
        else:
            sub = sub.set_index('budget')
            for i, b in enumerate(B3):
                r = sub.loc[b]
                ax.plot([i, i], [r.lo, r.hi], color=style.SCPFN, lw=1.0)
                ax.plot(i, r.estimate, 'o', ms=3.4, color=style.SCPFN, mec='white', mew=0.3, zorder=3)
        style.zero_line(ax, 'y')
        style.budgets(ax, [1, 10, 100], 'Labelled cells per class' if j == 1 else '')
        ax.set_ylim(np.floor(p.lo.min()) - 1, np.ceil(p.hi.max()) + 1)
        ax.set_title(title, fontsize=5.5)
        if j == 0:
            ax.set_ylabel('Full − base configuration\n(percentage points)')
        else:
            ax.set_yticklabels([])
        x0 += 21 + 3.5
    handles = [L2D([], [], color=style.SCPFN, marker=mk, ms=3.2, lw=0, mec='white') for _, _, mk in CORE]
    fig.legend(handles, [n for _, n, _ in CORE], loc='upper left', bbox_to_anchor=(108 / 180, 1 - 105.3 / H), ncol=4,
               fontsize=5, handlelength=0.8, columnspacing=0.8, borderaxespad=0)
    style.label_at(fig, 95, 66, 'd')
    dice(fig, w)
    return style.save(fig, 'Fig2', out)
