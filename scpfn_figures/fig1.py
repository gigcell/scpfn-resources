"""Fig. 1: a simulator of single-cell experiments provides a prior for prior-data fitted networks.

a  an illustration of scPrior and scPFN, which this repository does not include: its slot stays empty, and the panels
   below are placed from its size (Fig1_values.csv)
b  one simulated dataset (UMAP), coloured by cell type and by donor
c  requirements met natively by scPrior and five published simulators; R10 (speed) from the throughput of panel d
d  datasets of 16,384 cells and 8,192 genes generated per hour on one CPU core and with 16 cores, against the datasets
   per hour that training consumed (shaded band)
e  atlas plausibility against five held-out atlases: classifier two-sample AUROC, nearest-neighbour recall and
   library-size distance, with reference levels for two halves of the same atlas and for Poisson resamples of it
f  the held-out atlas with scPrior's median separability (grey), with simulated cells overlaid, on the first two
   principal components of per-cell features without gene identities
"""
import matplotlib
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import numpy as np

from . import data, style

FOLDER = 'Fig1'
LAYOUT = data.values(FOLDER)
A_Y, A_H = LAYOUT['slot_y_mm'], LAYOUT['slot_height_mm']   # mm: top edge and height of the slot of panel a
Y0 = round(A_Y + A_H + 3.0, 1)                  # top of panels b-f, below the slot
H = Y0 + 99                                     # panels b-f take 99 mm
SIMULATORS = ['scPrior', 'Splat', 'splatPop', 'scDesign3', 'SymSim', 'SERGIO']
MODES = [('scprior_full', f'{style.SIM}, full configuration', style.SCPFN, False),
         ('scprior_base', f'{style.SIM}, base configuration', style.SCPFN_LIGHT, False),
         ('splat_default', 'Splat', '#C8553D', False), ('splatpop_default', 'splatPop', '#D98B5F', False),
         ('symsim_default', 'SymSim', '#B5838D', False), ('sergio_default', 'SERGIO', '#8A6E4B', False),
         ('splat_estimate', 'Splat, fitted', '#C8553D', True), ('scdesign3_fit', 'scDesign3, fitted', '#7B4F9D', True)]
METRICS = [('c2st_auroc_mean', 'Classifier AUROC\n(0.5 = indistinguishable)', (0.45, 1.02)),
           ('knn_recall_mean', 'Nearest-neighbour recall', (0, 1)),
           ('ks_log_libsize_mean', 'Library-size distance (KS)', (0, 1.02))]


def illustration(fig):
    """a: the slot of the illustration stays empty; only the panel letter is drawn."""
    style.label_at(fig, 1, 1.6, 'a')


def synthetic_maps(fig):
    cells = data.read(FOLDER, 'Fig1b_simulated_dataset.csv')
    for k, (col, title) in enumerate((('cell_type', 'Cell type'), ('donor', 'Donor'))):
        ax = style.axes_mm(fig, 4 + k * 27, Y0 + 7, 24, 24)
        values = sorted(cells[col].unique())
        cmap = matplotlib.colormaps['tab10' if col == 'cell_type' else 'Set2']
        for i, v in enumerate(values):
            sub = cells[cells[col] == v]
            ax.scatter(sub.umap_1, sub.umap_2, s=0.6, color=cmap(i % 10), lw=0, rasterized=True)
        ax.set_title(f'{title} ({len(values)})', fontsize=5.5)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
    n = len(cells)
    fig.text(4 / 180, 1 - (Y0 + 33) / H, f'one simulated dataset, {n:,} cells', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 1, Y0, 'b')


def capability(fig):
    c = data.read(FOLDER, 'Fig1c_simulator_requirements.csv', dtype=str, keep_default_na=False)
    reqs = sorted(c.requirement_id.unique(), key=lambda r: int(r[1:]))
    ax = style.axes_mm(fig, 88, Y0 + 12, 30, 30)
    for i, rid in enumerate(reqs):
        for j, sim in enumerate(SIMULATORS):
            glyph = c.loc[(c.requirement_id == rid) & (c.simulator == sim), 'drawn'].iloc[0]
            if glyph == '✓':
                ax.add_patch(mpatches.Circle((j, i), 0.3, fc=style.SCPFN if j == 0 else '#5D6B78', ec='none'))
            elif glyph == '◐':
                ax.add_patch(mpatches.Wedge((j, i), 0.3, 90, 270, fc='#5D6B78', ec='none'))
                ax.add_patch(mpatches.Circle((j, i), 0.3, fc='none', ec='#5D6B78', lw=0.5))
            elif glyph == '✗':
                ax.add_patch(mpatches.Circle((j, i), 0.3, fc='white', ec='#B0B0B0', lw=0.5))
            else:      # the legend explains three glyphs only
                raise ValueError(f'capability {rid} of {sim}: glyph {glyph!r} has no drawing')
    labels = {'R1': 'R1 reference-free', 'R2': 'R2 hyper-prior', 'R3': 'R3 hierarchy, subtypes',
              'R4': 'R4 programs, markers', 'R5': 'R5 donor-varying programs', 'R6': 'R6 donors, covariates',
              'R7': 'R7 study, batch, donor', 'R8': 'R8 UMI count model', 'R9': 'R9 four task families',
              'R10': 'R10 training-size speed'}
    ax.set_xlim(-0.5, len(SIMULATORS) - 0.5)
    ax.set_ylim(len(reqs) - 0.5, -0.5)
    ax.set_yticks(range(len(reqs)))
    ax.set_yticklabels([labels[r] for r in reqs], fontsize=5)
    ax.set_xticks(range(len(SIMULATORS)))
    ax.set_xticklabels(SIMULATORS, rotation=90, ha='center', fontsize=5)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=1)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_aspect('equal', adjustable='box')
    counts = [int((c.loc[c.simulator == s, 'drawn'] == '✓').sum()) for s in SIMULATORS]   # requirements met natively
    for j, n in enumerate(counts):
        ax.text(j, len(reqs) - 0.1, str(n), fontsize=5, ha='center', va='top',
                color=style.SCPFN if j == 0 else style.INK, fontweight='bold' if j == 0 else 'normal')
    ax.text(-0.75, len(reqs) - 0.1, 'met natively', fontsize=5, ha='right', va='top')
    style.label_at(fig, 61, Y0, 'c')
    return counts


def throughput(fig):
    """d: datasets per hour that each simulator generates on one core and with 16 cores, against the datasets per hour
    that training consumed."""
    frame = data.read(FOLDER, 'Fig1d_datasets_per_hour.csv')
    lo, hi = frame.training_consumed_per_h_last_stage.iloc[0], frame.training_consumed_per_h_first_stage.iloc[0]
    ax = style.axes_mm(fig, 143, Y0 + 14, 34, 25)
    ax.axvspan(lo, hi, color='#C77C02', alpha=0.16, lw=0)
    for i, r in frame.iterrows():
        color = style.SCPFN if r.tool == style.SIM else '#5D6B78'
        if np.isfinite(r.per_h_16_cores):
            ax.plot([r.per_h_one_core, r.per_h_16_cores], [i, i], color=color, lw=0.7, zorder=2)
            ax.plot(r.per_h_16_cores, i, 'D', ms=3.6, mfc=color if r.kind_16 == 'measured' else 'white', mec=color, mew=0.7,
                    zorder=3)
        ax.plot(r.per_h_one_core, i, 'o', ms=3.4, mfc=color if r.kind == 'measured' else 'white', mec=color, mew=0.7, zorder=3)
    ax.set_xscale('log')
    ax.set_xlim(0.03, 4000)
    ax.set_xticks([0.1, 1, 10, 100, 1000])
    ax.set_xticklabels(['0.1', '1', '10', '100', '1,000'])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(len(frame) - 0.5, -0.5)
    ax.set_yticks(range(len(frame)))
    ax.set_yticklabels([f"{r.tool}  {r.seconds:,.0f} s" if r.seconds >= 100 else f"{r.tool}  {r.seconds:.1f} s"
                        for _, r in frame.iterrows()], fontsize=5)
    ax.tick_params(axis='y', length=0)
    ax.set_xlabel('Datasets per hour')
    key = dict(transform=ax.transAxes, clip_on=False, color='#5D6B78', mec='#5D6B78', mew=0.7, ls='none')
    ax.plot([0.02], [1.345], 'o', ms=3.4, **key)
    ax.text(0.06, 1.30, 'one core', transform=ax.transAxes, fontsize=5, ha='left', va='bottom')
    ax.plot([0.36], [1.345], 'D', ms=3.4, **key)
    ax.text(0.40, 1.30, '16 cores', transform=ax.transAxes, fontsize=5, ha='left', va='bottom')
    ax.plot([0.02], [1.205], 'o', ms=3.4, mfc='white', **key)
    ax.text(0.06, 1.16, 'extrapolated or bound', transform=ax.transAxes, fontsize=5, ha='left', va='bottom')
    ax.text(0.0, 1.02, f'shaded: consumed by training ({lo:.0f} to {hi:.0f})', transform=ax.transAxes, fontsize=5,
            ha='left', va='bottom', color='#C77C02')
    style.label_at(fig, 121, Y0, 'd')
    return frame


def plausibility(fig):
    frame = data.read(FOLDER, 'Fig1e_atlas_plausibility.csv')
    anchors = data.read(FOLDER, 'Fig1e_reference_levels.csv')
    for k, (metric, title, lims) in enumerate(METRICS):
        ax = style.axes_mm(fig, 33 + k * 30.5, Y0 + 55, 25, 32)
        ceiling = anchors.loc[anchors['mode'] == 'anchor_ceiling_real_halves', metric].mean()
        floor = anchors.loc[anchors['mode'] == 'anchor_floor_poisson', metric].mean()
        ax.axvline(ceiling, color='#2A9D8F', lw=0.7, ls='-')
        ax.axvline(floor, color='#9A9A9A', lw=0.7, ls='--')
        for i, (mode, name, color, fitted) in enumerate(MODES):
            sub = frame[frame['mode'] == mode]
            jitter = np.linspace(-0.18, 0.18, len(sub))
            ax.scatter(sub[metric], i + jitter, s=4, color=color, alpha=0.55, lw=0, zorder=2)
            mean = sub[metric].mean()
            ax.plot(mean, i, 'o', ms=3.6, mfc='white' if fitted else color, mec=color, mew=0.9, zorder=3)
        ax.set_ylim(len(MODES) - 0.5, -0.5)
        ax.set_yticks(range(len(MODES)))
        ax.set_yticklabels([n for _, n, _, _ in MODES] if k == 0 else [], fontsize=5)
        ax.tick_params(axis='y', length=0)
        ax.set_xlim(*lims)
        ax.set_xticks([0.5, 0.75, 1.0] if metric.startswith('c2st') else [0, 0.5, 1.0])
        ax.set_xticklabels(['0.5', '0.75', '1'] if metric.startswith('c2st') else ['0', '0.5', '1'])
        ax.set_title(title, fontsize=5.2)
        for i in range(len(MODES)):
            ax.axhline(i, color='#F0F0F0', lw=0.4, zorder=0)
    handles = [mlines.Line2D([], [], color='#2A9D8F', lw=0.7), mlines.Line2D([], [], color='#9A9A9A', lw=0.7, ls='--'),
               mlines.Line2D([], [], color=style.INK, marker='o', ms=3, lw=0, mfc='white')]
    fig.legend(handles, ['two halves of the same atlas', 'Poisson resample of the atlas', 'fitted to one atlas'],
               loc='upper left', bbox_to_anchor=(33 / 180, 1 - (Y0 + 94) / H), ncol=3, fontsize=5, handlelength=1.5,
               columnspacing=1.2, borderaxespad=0)
    style.label_at(fig, 1, Y0 + 46, 'e')
    return frame


def maps(fig, plaus):
    m = data.read(FOLDER, 'Fig1f_held_out_atlas_map.csv')
    per_atlas = plaus[plaus['mode'] == 'scprior_full'].sort_values('c2st_auroc_mean')
    atlas = per_atlas.atlas.iloc[len(per_atlas) // 2]  # the atlas of scPrior's median separability
    real = m[(m['mode'] == 'real_atlas') & (m.atlas == atlas)]
    shown = [('scprior_full', style.SIM, style.SCPFN), ('splat_default', 'Splat', '#C8553D'),
             ('scdesign3_fit', 'scDesign3, fitted', '#7B4F9D')]
    xs = real.pc1
    ys = real.pc2
    for k, (mode, name, color) in enumerate(shown):
        sim = m[m['mode'] == mode]          # a random sample of as many cells as the atlas shows
        ax = style.axes_mm(fig, 125 + k * 18.5, Y0 + 57, 16.5, 16.5)
        ax.scatter(xs, ys, s=0.4, color='#BDBDBD', lw=0, rasterized=True)
        ax.scatter(sim.pc1, sim.pc2, s=0.4, color=color, lw=0, alpha=0.5, rasterized=True)
        lo = np.percentile(np.r_[xs, sim.pc1], [0.5, 99.5])
        hi = np.percentile(np.r_[ys, sim.pc2], [0.5, 99.5])
        ax.set_xlim(*lo)
        ax.set_ylim(*hi)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_linewidth(0.4)
            spine.set_visible(True)
        ax.set_title(name, fontsize=5.2, color=color)
        if k == 0:
            ax.set_ylabel('PC 2', fontsize=5)
        ax.set_xlabel('PC 1', fontsize=5)
    fig.text(125 / 180, 1 - (Y0 + 79) / H, f'grey: held-out atlas {atlas.split("-")[0]} (median {style.SIM} AUROC);\n'
             'features without gene identities', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 121, Y0 + 46, 'f')
    return atlas


def build(out):
    fig = style.figure(H)
    illustration(fig)
    synthetic_maps(fig)
    capability(fig)
    throughput(fig)
    plaus = plausibility(fig)
    maps(fig, plaus)
    return style.save(fig, 'Fig1', out)
