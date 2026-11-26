"""Extended Data Fig. 2: the prior in detail and technical artefacts.

a  Nine plausibility statistics for every simulator setting against five held-out atlases (means over atlases, 2,048
   genes, SERGIO 1,200). Numbers give the statistic, and colour gives its distance from two halves of the same atlas,
   from close (blue) to the farthest simulator (red). The bottom rows show two halves of one atlas and a Poisson
   resample of it.
b  Seconds to generate one dataset on one core against its number of cells (left, at 8,192 genes) and against its
   number of genes (right, at 16,384 cells, for scPrior and Splat). Open symbols are extrapolated from smaller runs
   (for scDesign3 from 2,048 to 8,192 genes, a lower bound), and the dashed line marks the 2-h cap.
c  The package's technical-noise stack calibrated on ten further atlases or left at its defaults. Bars give the change
   in each statistic on the five held-out atlases relative to scPrior without technical noise, divided by the
   tolerance derived from two halves of the same atlas; bars beyond the dashed line fail.
d  Minutes to stream one million cells (62 simulated datasets of 16,384 cells and 8,192 genes) with single-thread CPU
   workers for scPrior and Splat (filled symbols). Open symbols show streams of ten million cells with 16, 32 and 64
   workers, as minutes per million cells generated. The note below the panel gives the peak memory per worker.
e  Change in balanced accuracy on the core panels with ten labelled cells per class when query cells receive ambient
   RNA, doublets or fewer reads.
f  Training with ambient-RNA or doublet noise added to the prior: gains in two training arms (points) against the
   noise band of the comparison (grey).
g  scPFN finished on scPrior with the calibrated technical-noise stack minus the same model without it, on clean and
   perturbed core panels (means and 95% intervals over panels, budgets and draws). The grey band marks ±1 point.
"""
import matplotlib
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from . import data, style

FOLDER = 'ExtendedDataFig2'
STATS = [('c2st_auroc', 'C2ST AUROC'), ('knn_precision', 'kNN precision'), ('knn_recall', 'kNN recall'),
         ('ks_log_libsize', 'KS library size'), ('ks_detection_rate', 'KS detection'), ('ks2d_mean_var', 'KS mean–variance'),
         ('ks2d_mean_detection', 'KS mean–detection'), ('ks_cellcell_corr', 'KS cell–cell correlation'),
         ('spectrum_distance', 'spectrum distance')]
MODES = [('scprior_full', f'{style.SIM}, full configuration'),
         ('scprior_full_ambient', f'{style.SIM}, full configuration + ambient RNA'),
         ('scprior_technical_noise_defaults', f'{style.SIM} + technical noise, defaults'),
         ('scprior_technical_noise_calibrated', f'{style.SIM} + technical noise, calibrated'),
         ('scprior_base', f'{style.SIM}, base configuration'), ('splat_default', 'Splat'), ('splatpop_default', 'splatPop'),
         ('symsim_default', 'SymSim'), ('sergio_default', 'SERGIO'), ('splat_estimate', 'Splat, fitted'),
         ('scdesign3_fit', 'scDesign3, fitted'), ('anchor_ceiling_real_halves', 'two halves of the same atlas'),
         ('anchor_floor_poisson', 'Poisson resample of the atlas')]


def read(name):
    return data.read(FOLDER, f'{FOLDER}{name}')


def build(out):
    plaus = read('a_plausibility_statistics.csv').set_index(['mode', 'statistic'])
    vals = np.array([[plaus.loc[(m, s), 'mean_over_atlases'] for s, _ in STATS] for m, _ in MODES])
    score = np.array([[plaus.loc[(m, s), 'distance_scaled'] for s, _ in STATS] for m, _ in MODES])
    thr = read('b_seconds_per_dataset.csv')
    grid = read('b_scaling_scprior_splat.csv')
    gate = read('c_technical_noise_tolerance.csv')
    runs = read('d_streams_million_cells.csv')
    streams = read('d_streams_more_workers.csv')
    w = read('e_robustness_to_artefacts.csv')
    conds = [('amb005', 'ambient 5%'), ('amb010', 'ambient 10%'), ('amb020', 'ambient 20%'), ('dbl005', 'doublets 5%'),
             ('dbl010', 'doublets 10%'), ('thin050', 'depth 50%'), ('thin025', 'depth 25%')]
    models = [m for m in dict.fromkeys(w.model) if w.loc[w.model == m, [f'{c}_mean_pp' for c, _ in conds]].notna().any().any()]
    mat = np.array([[w.loc[w.model == m, f'{c}_mean_pp'].mean() for c, _ in conds] for m in models])
    noise = read('f_noise_priors.csv')
    agg = read('g_calibrated_noise_training.csv')

    H = 159
    fig = style.figure(H)
    # a
    ax = style.axes_mm(fig, 50, 22.5, 96, 34)
    style.heatgrid(ax, np.clip(score, 0, 1), [l for _, l in MODES], [l for _, l in STATS], fmt='{:.2f}',
                   cmap=matplotlib.colormaps['RdYlBu_r'], vmin=0, vmax=1, size=5, col_rotation=90)
    for t in list(ax.texts):  # print the raw statistic; the colour encodes the distance from the two-halves reference
        t.remove()
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            if np.isfinite(vals[i, j]):
                ax.text(j, i, f'{vals[i, j]:.2f}', ha='center', va='center', fontsize=5,
                        color='white' if score[i, j] > 0.8 or score[i, j] < 0.12 else style.INK)
    ax.xaxis.tick_top()
    ax.axhline(10.5, color='white', lw=2)
    fig.text(50 / 180, 1 - 58 / H, 'Numbers: statistic, mean over five held-out atlases. Colour: distance from two halves of the '
             'same atlas, from close (blue) to farthest (red).', fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 1, 3, 'a')
    # b: seconds per dataset on one core by the cells and by the genes of a dataset
    ax = style.axes_mm(fig, 14, 70.5, 25, 24)
    colors = {'scPrior': style.SCPFN, 'Splat': '#C8553D', 'splatPop': '#D98B5F', 'SymSim': '#B5838D',
              'SERGIO': '#8A6E4B', 'scDesign3 (fit + simulate)': '#7B4F9D'}
    scaling_runs = {'scPrior': 'scprior', 'Splat': 'splat'}
    for tool, sub in thr.groupby('tool'):
        label = tool.replace(' (fit + simulate)', '')
        if tool in scaling_runs:      # measured over a wider range of sizes
            g = grid[(grid.tool == scaling_runs[tool]) & (grid.genes == 8192)].sort_values('cells')
            ax.plot(g.cells, g.seconds, 'o-', ms=2.6, lw=0.9, color=colors[tool], label=label)
            continue
        if tool.startswith('scDesign3'):  # measured at 2,048 genes only; 8,192 genes is an extrapolated lower bound
            sub = sub[sub.measured_or_extrapolated != 'capped']
        else:
            sub = sub[sub.ngenes == sub.ngenes.max()] if tool != 'SERGIO' else sub[sub.ngenes == 1200]
        meas = sub[sub.measured_or_extrapolated == 'measured'].sort_values('ncells')
        extra = sub[sub.measured_or_extrapolated.str.startswith('extrapolated')]
        ax.plot(meas.ncells, meas.seconds, 'o-', ms=2.6, lw=0.9, color=colors.get(tool, style.INK), label=label)
        if len(extra) and len(meas):
            ax.plot([meas.ncells.iloc[-1], extra.ncells.iloc[0]], [meas.seconds.iloc[-1], extra.seconds.iloc[0]], ':',
                    lw=0.8, color=colors.get(tool, style.INK))
            ax.plot(extra.ncells, extra.seconds, 'o', ms=2.6, mfc='white', mec=colors.get(tool, style.INK))
    ax.axhline(7200, color=style.AMBER, lw=0.6, ls='--')
    ax.text(1100, 7200 * 1.15, '2 h cap', fontsize=5, color=style.AMBER)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xticks([1e3, 1e4, 1e5])
    ax.set_xticklabels(['1,000', '10,000', '100,000'])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    style.plain_log_ticks(ax, 'y')
    ax.set_xlabel('Cells per dataset')
    ax.set_ylabel('Seconds (one core)')
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(n) for n in (style.SIM, 'Splat', 'splatPop', 'SymSim', 'scDesign3', 'SERGIO') if n in labels]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], fontsize=5, loc='upper left',
               bbox_to_anchor=(8 / 180, 1 - 100.5 / H), ncol=3, handlelength=1.4, columnspacing=1.0, borderaxespad=0)
    ax = style.axes_mm(fig, 49, 70.5, 19, 24)
    for tool, key in scaling_runs.items():
        g = grid[(grid.tool == key) & (grid.cells == 16384)].sort_values('genes')
        ax.plot(g.genes, g.seconds, 'o-', ms=2.6, lw=0.9, color=colors[tool])
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xticks([2048, 8192, 32768])
    ax.set_xticklabels(['2,048', '8,192', '32,768'])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks([10, 30, 100, 300])
    ax.set_yticklabels(['10', '30', '100', '300'])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(8, 400)
    ax.set_xlabel('Genes per dataset')
    fig.text(8 / 180, 1 - 106.3 / H, 'Open: extrapolated. Left: 8,192 genes (SERGIO 1,200, scDesign3\nmeasured at 2,048). Right: 16,384 cells.',
             fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 1, 63, 'b')
    # c
    ax = style.axes_mm(fig, 100, 70.5, 30, 24)
    stats = [st for st, _ in STATS]
    for k, (mode, label, color) in enumerate((('scprior_technical_noise_calibrated', 'calibrated', style.SCPFN),
                                              ('scprior_technical_noise_defaults', 'defaults', '#C8553D'))):
        sub = gate[gate['mode'] == mode].set_index('statistic').reindex(stats)
        ratio = sub.degradation / sub.tolerance
        ax.barh(np.arange(len(stats)) + (k - 0.5) * 0.36, ratio, height=0.34, color=color, label=label)
    ax.axvline(1, color=style.AMBER, lw=0.7, ls='--')
    ax.axvline(0, color='#999999', lw=0.5)
    style.tidy_rows(ax, [l for _, l in STATS])
    ax.set_xlabel('Degradation / tolerance (gate at 1)')
    ax.set_title('Technical-noise stack,\nfive held-out atlases', fontsize=5.5)
    ax.legend(fontsize=5, loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=2, handlelength=0.9, columnspacing=1.4,
              borderaxespad=0)
    style.label_at(fig, 72, 63, 'c')
    # d: streaming with more workers. Filled: streams of one million cells (all datasets generated). Open: streams of
    # ten million cells with 16, 32 and 64 workers, in which one dataset draw failed a construction check and stopped
    # its worker; minutes per million cells generated.
    ax = style.axes_mm(fig, 148, 70.5, 28, 24)
    one_m = runs[(runs.datasets == 62) & (runs.completed)]
    for tool, color, marker in (('scprior', style.SCPFN, 'o'), ('splat', '#C8553D', 's')):
        sub = one_m[one_m.tool == tool]
        if sub.empty:
            continue
        more = streams[(streams.tool == tool) & (streams.datasets == 62) & streams.completed.astype(str).eq('True')]
        xs = list(sub.workers) + list(more.workers)
        ys = list(sub.wall_s / 60) + list(more.wall_s / 60)
        med = pd.Series(ys, index=xs).groupby(level=0).median().sort_index()
        ax.plot(med.index, med.values, '-', color=color, lw=0.9)
        ax.plot(xs, ys, marker, ms=2.8, color=color, mec='white', mew=0.3, label=style.SIM if tool == 'scprior' else 'Splat')
    ten = runs[(runs.tool == 'scprior') & (runs.datasets == 611)]
    ten_streams = streams[(streams.tool == 'scprior') & (streams.datasets == 611)]
    ten_x = list(ten.workers) + list(ten_streams.workers)
    ten_y = list(ten.wall_s / 60 / (ten.cells_done / 1e6)) + list(ten_streams.min_per_million)
    ten_done = list(ten.datasets_done) + list(ten_streams.datasets_done)
    order = np.argsort(ten_x)
    ax.plot(np.array(ten_x)[order], np.array(ten_y)[order], '--', color=style.SCPFN, lw=0.7)
    ax.plot(ten_x, ten_y, 'o', ms=2.8, mfc='white', mec=style.SCPFN, mew=0.7)
    ticks = [1, 8, 16, 32, 64]
    assert set(int(w) for w in ten_x) | set(int(w) for w in one_m.workers) | set(int(w) for w in streams.workers) <= set(ticks)
    ax.set_xscale('log', base=2)
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_yscale('log')
    ax.set_ylim(0.6, 80)
    ax.set_yticks([1, 3, 10, 30])
    ax.set_yticklabels(['1', '3', '10', '30'])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel('CPU workers')
    ax.set_ylabel('Minutes per million cells')
    ax.legend(fontsize=5, loc='upper right', handlelength=1.0)
    rss = one_m.groupby('tool').peak_rss_gb_max.agg(['min', 'max'])
    counted = ', '.join(str(int(n)) for n in np.array(ten_done)[order])
    note = (f"Open: ten million cells; one dataset draw failed a\nconstruction check and stopped its worker ({counted}\n"
            f"of {int(ten.datasets.iloc[0])} datasets counted). Peak memory per worker:\n"
            f"{style.SIM} {rss.loc['scprior', 'max']:.1f} GiB, Splat {rss.loc['splat', 'min']:.1f}–{rss.loc['splat', 'max']:.1f} GiB.")
    fig.text(177 / 180, 1 - 102 / H, note, fontsize=5, color=style.MUTED, va='top', ha='right', multialignment='left')
    style.label_at(fig, 134, 63, 'd')
    # e: robustness of the models to artefacts in the query cells
    ax = style.axes_mm(fig, 40, 127, 56, 3.2 * len(models))
    e_names = {'G1v2p': 'scPFN', 'C1v2p': 'scPFN without operator', 'C0': 'scPFN, base configuration',
               'k2b_l40k': 'Kumo-L + scPrior', 'lr': 'Logistic regression', 'tabpfn35': 'TabPFN-3.5', 'knn': 'kNN'}
    style.heatgrid(ax, mat, [e_names.get(m, m) for m in models], [l for _, l in conds], fmt='{:.1f}',
                   center=0, size=5, col_rotation=90)
    ax.xaxis.tick_top()
    fig.text(40 / 180, 1 - (128.5 + 3.2 * len(models)) / H, 'change in balanced accuracy (points), core panels, ten cells per class',
             fontsize=5, color=style.MUTED, va='top')
    style.label_at(fig, 1, 112.5, 'e')
    # f: training with noise priors
    ax = style.axes_mm(fig, 111, 125.5, 28, 23.5)
    rows = [(r.variant, float(r.band), float(r.gain_arm1), float(r.gain_arm2)) for _, r in noise.iterrows()]
    lim = max(b for _, b, _, _ in rows) * 1.08
    for i, (variant, band, g1, g2) in enumerate(rows):
        ax.add_patch(mpatches.Rectangle((-band, i - 0.35), 2 * band, 0.7, color='#EEEEEE', lw=0))
    ax.set_xlim(-lim, lim)
    for i, (variant, band, g1, g2) in enumerate(rows):
        ax.plot([g1, g2], [i, i], 'o', ms=2.6, color=style.SCPFN)
    style.zero_line(ax)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([v.replace('amb', 'ambient ').replace('dbl', 'doublets ').replace('005', '5%').replace('010q', '10%')
                        .replace('010', '10%').replace('015', '15%') for v, *_ in rows], fontsize=5)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.tick_params(axis='y', length=0)
    ax.set_xlabel('Gain from the noise prior (points)')
    ax.set_title('Noise priors: gains within\nthe noise band (grey)', fontsize=5)
    style.label_at(fig, 101, 112.5, 'f')
    # g: the calibrated technical-noise stack in training
    ax = style.axes_mm(fig, 154, 125.5, 23, 23.5)
    order = ['clean', 'amb005', 'amb010', 'amb020', 'dbl005', 'dbl010', 'thin050', 'thin025']
    agg = agg.set_index('variant').reindex([o for o in order if o in set(agg.variant)])
    ax.axvspan(-1, 1, color='#EEEEEE', lw=0)
    for i, (v, r) in enumerate(agg.iterrows()):
        ax.plot([r.lo, r.hi], [i, i], color=style.SCPFN, lw=0.8)
        ax.plot(r['mean'], i, 'o', ms=2.6, color=style.SCPFN)
    style.zero_line(ax)
    variant_names = {'clean': 'clean', 'amb005': 'ambient 5%', 'amb010': 'ambient 10%', 'amb020': 'ambient 20%',
                     'dbl005': 'doublets 5%', 'dbl010': 'doublets 10%', 'thin050': 'depth 50%', 'thin025': 'depth 25%'}
    style.tidy_rows(ax, [variant_names.get(v, v) for v in agg.index])
    ax.set_xlabel('+ calibrated noise − control\n(points)')
    style.label_at(fig, 144, 112.5, 'g')
    return style.save(fig, FOLDER, out)
