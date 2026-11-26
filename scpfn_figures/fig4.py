"""Fig. 4: one sweep attributes a prediction to every gene of a cell.

a  scPFN compares each query cell with summaries of the labelled support cells and pools per-gene relations
   symmetrically. Deleting a gene therefore changes the pooled summaries in a way that can be evaluated for all genes
   of a cell in one sweep.
b  Seconds to explain one cell over every gene of the model's input on one GPU, and agreement with the model's own
   exact gene deletion (rho, median per-cell Spearman correlation, 'exact' for the deletion itself). Open symbols mark
   times extrapolated from the measured time per gene.
c  PBMC query cells (100 labelled cells per class) coloured by reference label and by prediction error.
d  Canonical PBMC markers, grouped by the class they mark: expression and detection in the support cells and scPFN
   attribution.
e  Recovery of genes with known ground truth (average precision) for interferon-stimulated genes after
   interferon-beta stimulation and sex-chromosome genes in unmasked sex prediction, over all genes and over the genes
   that foundation models read. Circles mark deletion, diamonds KernelSHAP, triangles permutation importance and
   dashed lines random rankings; a differential-expression test on the support cells serves as reference.
"""
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.ticker
import numpy as np

from . import data, style

FOLDER = 'Fig4'
H = 174
CLASS_COLORS = {'B': '#3F69A5', 'CD4 T': '#2A9D8F', 'CD8 T': '#D1495B', 'DC': '#B5838D', 'Mono': '#826199',
                'NK': '#E9A03B', 'other': '#8A9A5B', 'other T': '#5FA8D3'}
METHOD_MARK = {'dsloo_corrected_margin': 'o', 'exact_query_gene_deletion_margin': 'o', 'insilico_deletion_margin': 'o',
               'exact_deletion_all_genes_extrapolated': 'o', 'kernelshap_margin': 'D', 'permutation_margin': 'v',
               'gxi_margin': '^', 'ig64_margin': 's'}
# colour of each point in b, by model and method
POINT_COLORS = {('G1v2p', 'dsloo_corrected_margin'): style.SCPFN, ('G1v2p', 'gxi_margin'): style.SCPFN_LIGHT,
                ('G1v2p', 'ig64_margin'): style.SCPFN_LIGHT,
                ('G1v2p', 'exact_deletion_all_genes_extrapolated'): style.SCPFN,
                ('tabpfn35', 'exact_query_gene_deletion_margin'): style.TABPFN,
                ('tabpfn35', 'kernelshap_margin'): style.TABPFN, ('tabpfn35', 'permutation_margin'): style.TABPFN,
                ('k2b_l40k', 'exact_query_gene_deletion_margin'): style.KUMO,
                ('k2b_l40k', 'kernelshap_margin'): style.KUMO, ('k2b_l40k', 'permutation_margin'): style.KUMO,
                ('scgpt', 'insilico_deletion_margin'): style.FM, ('tf_sapiens', 'insilico_deletion_margin'): style.FM,
                ('uce_33l', 'insilico_deletion_margin'): style.FM,
                ('geneformer_v2', 'insilico_deletion_margin'): style.FM}
# rows of e: model, methods, colour, label
REC_ROWS = [('G1v2p', ['dsloo_corrected_margin'], style.SCPFN, 'scPFN, one sweep'),
            ('tabpfn35', ['exact_query_gene_deletion_margin', 'kernelshap_margin', 'permutation_margin'], style.TABPFN,
             'TabPFN-3.5'),
            ('k2b_l40k', ['exact_query_gene_deletion_margin', 'kernelshap_margin', 'permutation_margin'], style.KUMO,
             'Kumo-L + scPrior'),
            ('tf_sapiens', ['insilico_deletion_margin'], style.FM, 'TranscriptFormer Sapiens'),
            ('scgpt', ['insilico_deletion_margin'], style.FM, 'scGPT'),
            ('geneformer_v2', ['insilico_deletion_margin'], style.FM, 'Geneformer V2'),
            ('uce_33l', ['insilico_deletion_margin'], style.FM, 'UCE'),
            ('de', ['support_wilcoxon_max_abs_z'], style.CLASSICAL, 'Differential expression,\nsupport cells')]
FAMILIES = [('isg', 'Interferon-stimulated genes'), ('sex', 'Sex-chromosome genes')]


def schematic(fig):
    ax = style.canvas(fig, 4, 6, 100, 56)
    # support and query
    style.box(ax, 0, 2, 26, 11, 'Labelled support cells\n(classes × genes)', fc='#EEF6F6', ec=style.SCPFN_LIGHT)
    style.box(ax, 0, 17, 26, 8, 'Query cell', fc='white')
    style.box(ax, 32, 2, 30, 11, 'Per-gene class summaries\n(learned prototypes, mean,\ndetection, spread)',
              fc='#EEF6F6', ec=style.SCPFN_LIGHT)
    style.arrow(ax, (26, 7.5), (32, 7.5))
    # per-gene relation tokens
    ax.text(32, 18.0, 'Per-gene relation tokens', fontsize=5.5, va='center')
    genes = 12
    for g in range(genes):
        x = 32 + g * 2.5
        ax.add_patch(mpatches.Rectangle((x, 21), 2.0, 4.2, fc=style.SCPFN if g != 7 else 'white',
                                        ec=style.SCPFN, lw=0.5, ls='-' if g != 7 else '--',
                                        alpha=0.85 if g != 7 else 1))
    ax.text(32 + genes * 2.5 + 0.5, 23.1, '…', fontsize=6, va='center')
    ax.text(32 + 7 * 2.5 + 1.0, 27.2, 'gene g', fontsize=5, ha='center', va='top', color=style.MUTED)
    style.arrow(ax, (26, 21), (31.5, 23))
    style.arrow(ax, (59, 13), (59, 20.6))
    # pooling and head
    style.box(ax, 32, 30, 30, 7, 'Symmetric pooling over genes', fc='white')
    style.arrow(ax, (47, 25.4), (47, 30))
    style.box(ax, 32, 41, 30, 7, 'Transformer → class logits', fc='white')
    style.arrow(ax, (47, 37), (47, 41))
    # the sweep
    style.box(ax, 67, 17, 33, 31, '', fc='#FFF8EC', ec='#E3C489', ls='--')
    ax.text(83.5, 20.5, 'One sweep', fontsize=6, fontweight='bold', ha='center', va='center')
    ax.text(69, 31.5, 'Deleting gene g removes\nits term from the pooled\nsummary. The head is\nre-evaluated for every\n'
            'gene at once: all genes\nof a cell in about ten\nforward passes.', fontsize=5.2, va='center', linespacing=1.2)
    style.arrow(ax, (51.5, 25.5), (66.8, 31), ls='--', rad=-0.2)
    ax.text(0, 52, 'Genes carry no identity: the same network reads 8,600 to 32,000 genes per task.', fontsize=5.2,
            color=style.MUTED)
    style.label_at(fig, 1, 3, 'a')


def speed_panel(fig, table):
    """Ranked dot plot: seconds per cell (log), agreement with the model's own exact deletion as a column."""
    order = table.sort_values('seconds_per_cell').reset_index(drop=True)
    ax = style.axes_mm(fig, 141, 10, 26, 46)
    labels = []
    for i, r in order.iterrows():
        color = POINT_COLORS.get((r.model, r.method), style.INK)
        face = 'white' if r.time_extrapolated else color
        star = r.method == 'dsloo_corrected_margin'
        ax.plot([0.01, r.seconds_per_cell], [i, i], color='#EBEBEB', lw=0.5, zorder=0)
        ax.plot(r.seconds_per_cell, i, 'o', ms=4.2 if star else 3.2, mfc=face, mec=color,
                mew=0.8 if r.time_extrapolated else 0.3, zorder=3)
        labels.append(r.label)
        rho = 'exact' if r.exact_by_construction else f'{r.rho_cell_vs_exact_deletion:.2f}'
        if star:
            rho = f'{r.rho_cell_vs_exact_deletion:.3f}'
        ax.text(1.06, i, rho, transform=ax.get_yaxis_transform(), fontsize=5, va='center', ha='left',
                color=style.SCPFN if star else style.INK, fontweight='bold' if star else 'normal')
    ax.text(1.06, -1.1, 'ρ', transform=ax.get_yaxis_transform(), fontsize=5.5, va='center', ha='left',
            fontstyle='italic')
    ax.set_xscale('log')
    ax.set_xlim(0.01, 300)
    style.plain_log_ticks(ax, 'x')
    ax.set_ylim(len(order) - 0.5, -0.6)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(labels, fontsize=5)
    for tick, (_, r) in zip(ax.get_yticklabels(), order.iterrows()):
        if r.method == 'dsloo_corrected_margin':
            tick.set_color(style.SCPFN)
            tick.set_fontweight('bold')
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Seconds to explain one cell\n(all input genes, one GPU)')
    style.label_at(fig, 106, 3, 'b')


def pbmc_maps(fig, cells):
    for k, (title, colorize) in enumerate((('Reference labels', True), (None, False))):
        ax = style.axes_mm(fig, 4 + k * 38, 72, 35, 33)
        if colorize:
            for lab, color in CLASS_COLORS.items():
                sub = cells[cells.true_label == lab]
                ax.scatter(sub.umap1, sub.umap2, s=2.2, c=color, lw=0, label=lab, rasterized=True)
        else:
            ok = cells[cells.correct]
            bad = cells[~cells.correct]
            ax.scatter(ok.umap1, ok.umap2, s=2.2, c='#CFCFCF', lw=0, rasterized=True)
            ax.scatter(bad.umap1, bad.umap2, s=3.0, c='#B5472F', lw=0, rasterized=True)
            title = f'Errors: {len(bad)} of {len(cells)} cells'
        ax.set_title(title, fontsize=5.5)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
    handles = [mlines.Line2D([], [], color=c, marker='o', ms=2.6, lw=0) for c in CLASS_COLORS.values()]
    fig.legend(handles, list(CLASS_COLORS), loc='upper left', bbox_to_anchor=(4 / 180, 1 - 106.5 / H), ncol=4,
               fontsize=5, handlelength=0.6, columnspacing=0.8, handletextpad=0.3, borderaxespad=0)
    # balanced accuracy: mean over reference labels of the fraction of correctly predicted cells
    balanced_accuracy = cells.groupby('true_label').correct.mean().mean() * 100
    ax = fig.axes[-1]
    ax.text(0.5, -0.02, f'balanced accuracy {balanced_accuracy:.1f}%, 100 labelled cells per class',
            transform=ax.transAxes, fontsize=5, ha='center', va='top', color=style.MUTED)
    style.label_at(fig, 1, 66, 'c')


def marker_panel(fig, g):
    classes = list(CLASS_COLORS)
    top = g.loc[g.groupby('gene').dsloo_corr_margin.idxmax(), ['gene', 'class_label', 'dsloo_corr_margin']]
    expressed = g.loc[g.groupby('gene').mean_log_expression.idxmax()].set_index('gene').class_label
    weak = top.dsloo_corr_margin < 0.05  # genes without a clear attribution are grouped by expression
    top.loc[weak, 'class_label'] = top.loc[weak, 'gene'].map(expressed)
    top['order'] = top.class_label.map(classes.index)
    genes = top.sort_values(['order', 'dsloo_corr_margin'], ascending=[True, False]).gene.tolist()
    specs = [('mean_log_expression', 'Support expression\n(mean log1p CP10k)', 'viridis', None),
             ('detected_fraction', 'Support detection\n(fraction of cells)', 'Blues', (0, 1)),
             ('dsloo_corr_margin', 'scPFN attribution\n(one sweep, margin)', 'RdBu_r', 'sym')]
    for k, (col, title, cmap, lim) in enumerate(specs):
        mat = g.pivot(index='gene', columns='class_label', values=col).loc[genes, classes]
        ax = style.axes_mm(fig, 104 + k * 25, 78.5, 20, 37)
        if lim == 'sym':
            v = float(np.abs(mat.values).max())
            vmin, vmax = -v, v
        elif lim:
            vmin, vmax = lim
        else:
            vmin, vmax = 0, float(mat.values.max())
        im = ax.imshow(mat.values, aspect='auto', cmap=cmap, vmin=vmin, vmax=vmax, interpolation='nearest')
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes if k == 0 else [], fontsize=5, fontstyle='italic')
        ax.set_xticks(range(len(classes)))
        ax.set_xticklabels(classes, rotation=90, fontsize=5)
        ax.tick_params(length=0, pad=1)
        for spine in ax.spines.values():
            spine.set_visible(False)
        cax = style.axes_mm(fig, 104 + k * 25 + 1.5, 74.6, 17, 1.3)
        cb = fig.colorbar(im, cax=cax, orientation='horizontal')
        cb.ax.tick_params(labelsize=5, length=1.2, pad=0.8)
        cb.outline.set_linewidth(0.3)
        cb.locator = matplotlib.ticker.MaxNLocator(3)
        cb.update_ticks()
        cax.set_title(title, fontsize=5, pad=1.5)
    style.label_at(fig, 87, 66, 'd')


def recovery_panel(fig, table):
    rows = [r for r in REC_ROWS]
    for f, (fam, title) in enumerate(FAMILIES):
        for u, universe in enumerate(('all', 'fm_genes')):
            ax = style.axes_mm(fig, 36 + f * 72 + u * 34, 133, 29, 35)
            sub = table[(table.family == fam) & (table.universe == universe)]
            for i, (model, methods, color, name) in enumerate(rows):
                for method in methods:
                    r = sub[(sub.model == model) & (sub.method == method)]
                    if r.empty:
                        continue
                    ax.plot(float(r.mean_ap.iloc[0]), i, METHOD_MARK.get(method, 'o'),
                            ms=3.2 if model != 'G1v2p' else 3.8, color=color, mec='white', mew=0.3, zorder=3)
            ax.axvline(float(sub.random_ap.iloc[0]), color=style.MUTED, ls='--', lw=0.6)
            ax.set_ylim(len(rows) - 0.5, -0.5)
            ax.set_yticks(range(len(rows)))
            ax.set_yticklabels([n for _, _, _, n in rows] if (f == 0 and u == 0) else [], fontsize=5)
            ax.tick_params(axis='y', length=0)
            ax.set_xlim(0, 1.12 * max(float(sub.mean_ap.max()), float(sub.random_ap.iloc[0])))
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
            ax.set_title(f"{title}\n{'all genes' if universe == 'all' else 'genes foundation models read'}",
                         fontsize=5)
            ax.set_xlabel('Average precision', fontsize=5)
            for i in range(len(rows)):
                ax.axhline(i, color='#F0F0F0', lw=0.4, zorder=0)
    style.label_at(fig, 1, 124, 'e')


def build(out):
    speed = data.read(FOLDER, 'Fig4b_explanation_time_and_agreement.csv')
    cells = data.read(FOLDER, 'Fig4c_pbmc_query_map.csv')
    genes = data.read(FOLDER, 'Fig4d_pbmc_marker_matrix.csv')
    recovery = data.read(FOLDER, 'Fig4e_ground_truth_recovery.csv')
    fig = style.figure(H)
    schematic(fig)
    speed_panel(fig, speed)
    pbmc_maps(fig, cells)
    marker_panel(fig, genes)
    recovery_panel(fig, recovery)
    return style.save(fig, 'Fig4', out)
