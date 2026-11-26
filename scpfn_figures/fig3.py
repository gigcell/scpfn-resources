"""Fig. 3: from ten labelled cells per class, scPFN outperforms most single-cell foundation models across studies and
species.

a  scPFN minus each of ten single-cell foundation models in balanced accuracy on S1 with 1, 10 and 100 labelled cells
   per class. Points show means over tasks and bars 95% cluster-bootstrap intervals over query collections, in red for
   models that saw none of the query cells.
b  The same comparison on S3 by species group, on the tasks each model could be applied to. Numbers give mean
   differences in percentage points, bold marks 95% intervals that exclude zero, and the box marks species that no
   foundation model has seen.
c  S1 tasks whose query cells each model saw in pretraining, S3 tasks it could be applied to and, of these, the four
   from species that no model has seen. A dot marks the model trained with cell-type labels.
d  Beyond cell type: scPFN minus each foundation model, general-purpose PFN and classical model in S4 donor phenotypes
   (donor AUROC x 100), perturbation identity and zebrafish developmental stage (balanced accuracy). Bold marks 95%
   intervals that exclude zero and is shown only for families with at least three query collections.
In all panels, grey marks a model that saw query cells of at least one task in pretraining, and dashes mark
comparisons that were not applicable or not run.
"""
import matplotlib.patches as mpatches
import numpy as np

from . import data, style

FOLDER = 'Fig3'
BUDGETS = ['1', '10', '100']
GROUPS = [('all', 'All tasks'), ('vertebrate', 'Vertebrates'), ('invertebrate_or_plant', 'Invertebrates, plant'),
          ('cross_species', 'Across species'), ('unseen_by_all', 'Species no model saw')]
S4_COLUMNS = [('disease', 'Disease', ['k2', 'k4', 'k8']), ('age', 'Age group', ['k2', 'k4']),
              ('sex_masked', 'Sex (masked)', ['k2', 'k4', 'k8']), ('perturbation', 'Perturbation', ['b1', 'b10']),
              ('stage', 'Stage', ['b1', 'b10', 'b100'])]
S4_ROWS = style.FMS + ['tabicl_v2', 'c2b40k', 'kumo_large', 'k2b_l40k', 'lr', 'knn']
LIMIT = 25.0
SEEN_POINT = '#A3A3A3'
H = 174


def heat_cell(ax, x, y, value, lo, hi, seen, interval_ok=True, size=5.0):
    if value is None or not np.isfinite(value):
        ax.text(x, y, '–', ha='center', va='center', fontsize=size, color=style.MUTED)
        return
    if seen:
        face, color = style.SEEN_FILL, '#6E6E6E'
    else:
        face = style.DIVERGING(0.5 + np.clip(value, -LIMIT, LIMIT) / (2 * LIMIT))
        color = 'white' if abs(value) > 0.62 * LIMIT else style.INK
    ax.add_patch(mpatches.Rectangle((x - 0.5, y - 0.5), 1, 1, facecolor=face, edgecolor='white', lw=0.6))
    excludes = interval_ok and np.isfinite(lo) and np.isfinite(hi) and (lo > 0 or hi < 0)
    text = f'{value:.1f}'.replace('-', '−')
    ax.text(x, y, text, ha='center', va='center', fontsize=size, color=color,
            fontweight='bold' if excludes else 'normal')


def block_positions(columns):
    xs, x, prev = [], 0.0, None
    for group, _ in columns:
        if prev is not None and group != prev:
            x += 0.45
        xs.append(x)
        x += 1
        prev = group
    return xs


def heat_axes(ax, ys, labels, xs, ticklabels):
    ax.set_xlim(-0.6, xs[-1] + 0.6)
    ax.set_ylim(ys[-1] + 0.5, -0.5)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_xticks(xs)
    ax.set_xticklabels(ticklabels, fontsize=5)
    ax.tick_params(axis='both', length=0)
    for side in ('left', 'bottom'):
        ax.spines[side].set_visible(False)


def build(out):
    s1 = data.read(FOLDER, 'Fig3a_s1_paired_differences.csv', dtype={'budget': str})
    s3 = data.read(FOLDER, 'Fig3b_s3_paired_differences_by_species_group.csv', dtype={'budget': str})
    strip = data.read(FOLDER, 'Fig3c_exposure_and_applicability.csv')
    s4 = data.read(FOLDER, 'Fig3d_s4_paired_differences.csv')
    tasks = data.values(FOLDER)

    fig = style.figure(H)
    names = [style.NAMES[m] for m in style.FMS]

    # a: S1 forest, one axes per budget
    xlim = (np.floor(s1.lo.min() / 5) * 5 - 1, np.ceil(s1.hi.max() / 5) * 5 + 1)
    for j, b in enumerate(BUDGETS):
        ax = style.axes_mm(fig, 36 + j * 47, 9, 42, 47)
        sub = s1[s1.budget == b].set_index('model')
        for i, m in enumerate(style.FMS):
            r = sub.loc[m]
            color = SEEN_POINT if r.seen_tasks > 0 else style.FM
            ax.plot([r.lo, r.hi], [i, i], color=color, lw=0.9, solid_capstyle='butt')
            ax.plot(r.estimate, i, 'o', ms=3.2, color=color, mec='white', mew=0.3, zorder=3)
        style.zero_line(ax)
        ax.set_ylim(len(style.FMS) - 0.5, -0.5)
        ax.set_xlim(*xlim)
        ax.set_yticks(range(len(style.FMS)))
        ax.set_yticklabels(names if j == 0 else [])
        if j:
            ax.tick_params(axis='y', length=0)
        ax.set_title(f'{b} labelled cell{"s" if b != "1" else ""} per class ({int(sub.n_tasks.max())} tasks)')
        ax.set_xlabel('scPFN − model (percentage points)' if j == 1 else '')
        ax.spines['left'].set_visible(j == 0)
    fig.text(36 / 180, 1 - 62 / H, '← model better', fontsize=5, color=style.MUTED, ha='left', va='top')
    fig.text(172 / 180, 1 - 62 / H, 'scPFN better →', fontsize=5, color=style.MUTED, ha='right', va='top')
    style.label_at(fig, 1, 3, 'a')

    # b: S3 heatmap (groups x budgets)
    ax = style.axes_mm(fig, 36, 73, 102, 42)
    cols = [(g, b) for g, _ in GROUPS for b in BUDGETS if not (g == 'unseen_by_all' and b == '100')]
    xs = block_positions(cols)
    table = s3.set_index(['group', 'model', 'budget'])
    for i, m in enumerate(style.FMS):
        for (g, b), x in zip(cols, xs):
            if (g, m, b) in table.index:
                r = table.loc[(g, m, b)]
                heat_cell(ax, x, i, r.estimate, r.lo, r.hi, r.seen_tasks > 0)
            else:
                heat_cell(ax, x, i, None, None, None, False)
    heat_axes(ax, list(range(len(style.FMS))), names, xs, [b for _, b in cols])
    for g, title in GROUPS:
        gx = [x for (gg, _), x in zip(cols, xs) if gg == g]
        ax.text(np.mean(gx), -0.95, f'{title}\n({int(tasks[f"s3_tasks_{g}"])} tasks)', ha='center', va='bottom',
                fontsize=5, fontweight='bold' if g == 'unseen_by_all' else 'normal')
    ux = [x for (gg, _), x in zip(cols, xs) if gg == 'unseen_by_all']
    ax.add_patch(mpatches.Rectangle((ux[0] - 0.55, -0.55), ux[-1] - ux[0] + 1.1, len(style.FMS) + 0.1, fill=False,
                                    lw=0.8, edgecolor=style.SCPFN, clip_on=False))
    ax.set_xlabel('Labelled cells per class')
    style.label_at(fig, 1, 64, 'b')

    # c: exposure, applicability and supervision (rows aligned with b)
    ax = style.axes_mm(fig, 143, 73, 36, 42)
    ax.set_xlim(0, 4)
    ax.set_ylim(len(style.FMS) - 0.5, -0.5)
    ax.axis('off')
    for k, head in enumerate(['S1 tasks\nseen', 'S3 tasks\napplied', 'Unseen\nspecies', 'Cell-type\nlabels']):
        ax.text(k + 0.5, -0.95, head, ha='center', va='bottom', fontsize=5)
    for i, r in strip.iterrows():
        seen = r.s1_seen_tasks > 0
        if seen:
            ax.add_patch(mpatches.Rectangle((0.08, i - 0.36), 0.84, 0.72, facecolor=style.SEEN_FILL,
                                            edgecolor='none'))
        ax.text(0.5, i, f'{r.s1_seen_tasks}/{r.s1_tasks}', ha='center', va='center',
                fontsize=5, color='#6E6E6E' if seen else style.INK)
        ax.text(1.5, i, f'{r.s3_applicable_tasks}/{r.s3_tasks}', ha='center', va='center', fontsize=5,
                color=style.INK)
        ok = r.unseen_species_applicable_tasks
        ax.text(2.5, i, f'{ok}/{r.unseen_species_tasks}', ha='center', va='center', fontsize=5,
                color=style.INK if ok else style.MUTED)
        if r.cell_type_labels_in_pretraining:
            ax.plot(3.5, i, 'o', ms=2.6, color=style.INK)
    style.label_at(fig, 141, 64, 'c')

    # d: S4 heatmap
    ax = style.axes_mm(fig, 36, 128, 142, 42)
    dcols = [(fam, lv) for fam, _, levels in S4_COLUMNS for lv in levels]
    xs = block_positions(dcols)
    ys = [i + (0.45 if i >= len(style.FMS) else 0) for i in range(len(S4_ROWS))]
    table = s4.set_index(['family', 'model', 'level'])
    for m, y in zip(S4_ROWS, ys):
        for (fam, lv), x in zip(dcols, xs):
            if (fam, m, lv) in table.index:
                r = table.loc[(fam, m, lv)]
                heat_cell(ax, x, y, r.estimate, r.lo, r.hi, r.seen_tasks > 0, interval_ok=r.n_clusters >= 3)
            elif not (fam == 'stage' and m in style.FMS):
                heat_cell(ax, x, y, None, None, None, False)
    heat_axes(ax, ys, [style.NAMES[m] for m in S4_ROWS], xs, [lv.lstrip('kb') for _, lv in dcols])
    for fam, title, _ in S4_COLUMNS:
        fx = [x for (ff, _), x in zip(dcols, xs) if ff == fam]
        unit = 'donors' if fam in ('disease', 'age', 'sex_masked') else 'cells'
        ax.text(np.mean(fx), -0.9, f'{title}\n({unit} per class)', ha='center', va='bottom', fontsize=5)
    sx = [x for (ff, _), x in zip(dcols, xs) if ff == 'stage']
    ax.text(np.mean(sx), 0.2, 'no foundation model applied', ha='center', va='center', fontsize=5,
            color=style.MUTED)
    style.label_at(fig, 1, 119, 'd')

    # colour scale and key, in the empty stage x foundation-model block of d
    cax = style.axes_mm(fig, 152, 136.5, 24, 1.6)
    grad = np.linspace(-LIMIT, LIMIT, 256)[None, :]
    cax.imshow(grad, aspect='auto', cmap=style.DIVERGING, extent=(-LIMIT, LIMIT, 0, 1))
    cax.set_yticks([])
    cax.set_xticks([-LIMIT, 0, LIMIT])
    cax.set_xticklabels([f'−{LIMIT:.0f}', '0', f'{LIMIT:.0f}'], fontsize=5)
    cax.tick_params(axis='x', length=1.5, pad=1)
    for spine in cax.spines.values():
        spine.set_visible(False)
    cax.set_title('scPFN − model (points)', fontsize=5, pad=1.5)
    key = style.axes_mm(fig, 150, 142, 28, 11)
    key.axis('off')
    key.text(0, 0.95, 'bold: 95% interval excludes 0', fontsize=5, fontweight='bold', va='top')
    key.add_patch(mpatches.Rectangle((0, 0.42), 0.12, 0.28, facecolor=style.SEEN_FILL, edgecolor='none',
                                     transform=key.transAxes))
    key.text(0.16, 0.56, 'saw query cells', fontsize=5, va='center')
    key.text(0, 0.17, '–: not applicable or not run', fontsize=5, va='center', color=style.MUTED)
    return style.save(fig, 'Fig3', out)
