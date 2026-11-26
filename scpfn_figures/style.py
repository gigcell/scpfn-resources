"""Shared style of the figures: colours, fonts, model names and layout helpers.

Figures are 180 mm wide with Liberation Sans at 5 to 7 pt and panel letters at 8 pt bold. Each model family has one
hue. Grey marks results of a foundation model on cells that it saw in pretraining.
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

MM = 1 / 25.4
WIDTH = 180 * MM

SCPFN = '#167C80'
SCPFN_LIGHT = '#8CC5C2'
TABPFN = '#8C5A3C'
TABICL = '#3F69A5'
KUMO = '#7B4F9D'
KUMO_S = '#B79DC8'
GENERIC = '#333333'
CLASSICAL = '#65717B'
FM = '#C8553D'
SEEN = '#B8B8B8'
SEEN_FILL = '#E6E6E6'
AMBER = '#C77C02'
INK = '#222222'
MUTED = '#6B6B6B'

SIM = 'scPrior'
# Model keys as in the source data. The keys of the models trained in this work are those of the weights table in
# the README of the scpfn repository.
NAMES = {
    'G1v2p': 'scPFN', 'C1v2p': 'scPFN, full configuration', 'C0': 'scPFN, base configuration',
    'tabpfn35': 'TabPFN-3.5', 'tabicl_v2': 'TabICLv2', 'c2b40k': 'TabICLv2 + scPrior', 'kumo_large': 'Kumo-L',
    'k2b_l40k': 'Kumo-L + scPrior', 'kumo_small_ref': 'Kumo-S',
    'uce_33l': 'UCE', 'tf_metazoa': 'TranscriptFormer Metazoa', 'tf_sapiens': 'TranscriptFormer Sapiens',
    'scimilarity': 'SCimilarity', 'scconcept_170m': 'scConcept 170M', 'scconcept_30m': 'scConcept 30M',
    'scgpt': 'scGPT', 'geneformer_v2': 'Geneformer V2', 'geneformer_v1': 'Geneformer V1', 'scprint2': 'scPRINT-2',
    'lr': 'Logistic regression', 'knn': 'kNN', 'celltypist': 'CellTypist', 'singler': 'SingleR',
    'seurat': 'Seurat', 'scanvi': 'scANVI', 'sctop': 'scTOP', 'lda_lowrank': 'Low-rank LDA',
}
# single-cell foundation models, in the order of the paper's tables
FMS = ['uce_33l', 'tf_metazoa', 'tf_sapiens', 'scimilarity', 'scconcept_170m', 'scconcept_30m', 'scgpt',
       'geneformer_v2', 'geneformer_v1', 'scprint2']
LABEL_SUPERVISED = {'scimilarity'}  # pretrained with cell-type labels

DIVERGING = LinearSegmentedColormap.from_list('scpfn_div', ['#B5472F', '#E9A58F', '#F7F7F7', '#8CC5C2', '#0E5E61'])

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
    'font.size': 6, 'axes.titlesize': 6, 'axes.labelsize': 6, 'xtick.labelsize': 5.5, 'ytick.labelsize': 5.5,
    'legend.fontsize': 5.5, 'legend.frameon': False, 'axes.linewidth': 0.5, 'lines.linewidth': 1.0,
    'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2, 'ytick.major.size': 2,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlepad': 3, 'axes.labelpad': 2,
    'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.hashsalt': 'scpfn-figures',
    'savefig.facecolor': 'white', 'figure.facecolor': 'white', 'hatch.linewidth': 0.4,
})


def num(values):
    return pd.to_numeric(values, errors='coerce')


def figure(height_mm, width_mm=180):
    return plt.figure(figsize=(width_mm * MM, height_mm * MM))


def label(fig, ax, letter, dx=-8, dy=2):
    """Panel letter at the top-left corner of an axes, offset in points."""
    ax.annotate(letter, xy=(0, 1), xycoords='axes fraction', xytext=(dx, dy), textcoords='offset points',
                fontsize=8, fontweight='bold', ha='left', va='bottom', annotation_clip=False)


def label_at(fig, x_mm, y_mm, letter):
    """Panel letter at an absolute position (mm from the figure's top-left corner)."""
    w, h = fig.get_size_inches() / MM
    fig.text(x_mm / w, 1 - y_mm / h, letter, fontsize=8, fontweight='bold', ha='left', va='top')


def axes_mm(fig, x, y, w, h):
    """Axes placed in mm from the figure's top-left corner."""
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def budgets(ax, values=(1, 10, 100), label_text='Labelled cells per class'):
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels([str(v) for v in values])
    ax.set_xlim(-0.4, len(values) - 0.6)
    if label_text:
        ax.set_xlabel(label_text)


def zero_line(ax, axis='x', **kw):
    style = dict(color='#999999', lw=0.5, zorder=0)
    style.update(kw)
    (ax.axvline if axis == 'x' else ax.axhline)(0, **style)


def save(fig, stem, out):
    """Write <stem>.pdf and <stem>.svg (vector) and <stem>.png (300 dpi) into the folder out; return the paths."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for suffix, dpi, metadata in (('pdf', 600, {'CreationDate': None}), ('svg', 600, {'Date': None}),
                                  ('png', 300, None)):
        path = out / f'{stem}.{suffix}'
        fig.savefig(path, dpi=dpi, metadata=metadata)
        paths.append(path)
    plt.close(fig)
    return paths


# ---------------------------------------------------------------------------------------------- schematic helpers
def canvas(fig, x, y, w, h):
    """Axes whose data coordinates are millimetres within the panel, origin top-left, y downwards."""
    ax = axes_mm(fig, x, y, w, h)
    ax.set_xlim(0, w)
    ax.set_ylim(h, 0)
    ax.axis('off')
    return ax


def box(ax, x, y, w, h, text='', fc='white', ec='#B9C3CC', lw=0.6, size=5.5, color=INK, weight='normal',
        radius=1.2, ls='-', align='center', pad=1.2, zorder=2):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0,rounding_size={radius}', fc=fc, ec=ec, lw=lw,
                                ls=ls, zorder=zorder))
    if text:
        tx = x + w / 2 if align == 'center' else x + pad
        ax.text(tx, y + h / 2, text, ha=align, va='center', fontsize=size, color=color, fontweight=weight,
                zorder=zorder + 1, linespacing=1.15)


def arrow(ax, start, end, color='#6B7785', lw=0.7, style='-|>', ls='-', rad=0.0, zorder=1):
    ax.annotate('', xy=end, xytext=start, zorder=zorder,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, ls=ls, mutation_scale=5,
                                shrinkA=0, shrinkB=0, connectionstyle=f'arc3,rad={rad}'))


# ------------------------------------------------------------------------------------------------- data plots
def heatgrid(ax, values, rows, cols, *, fmt='{:.1f}', cmap=None, vmin=None, vmax=None, center=None, size=5.0,
             gray=None, bold=None, missing='–', col_rotation=0, row_labels=True):
    """Annotated heatmap. values: 2-D array (rows x cols, NaN = missing); gray/bold: boolean arrays of the same shape."""
    from matplotlib.patches import Rectangle
    values = np.asarray(values, dtype=float)
    cmap = cmap or DIVERGING
    finite = values[np.isfinite(values)]
    if center is not None:
        span = float(np.nanmax(np.abs(finite - center))) if finite.size else 1.0
        vmin, vmax = center - span, center + span
    vmin = float(np.nanmin(finite)) if vmin is None and finite.size else vmin
    vmax = float(np.nanmax(finite)) if vmax is None and finite.size else vmax
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            v = values[i, j]
            if not np.isfinite(v):
                ax.text(j, i, missing, ha='center', va='center', fontsize=size, color=MUTED)
                continue
            is_gray = gray is not None and gray[i, j]
            frac = 0.5 if vmax == vmin else (np.clip(v, vmin, vmax) - vmin) / (vmax - vmin)
            face = SEEN_FILL if is_gray else cmap(frac)
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=face, edgecolor='white', lw=0.5))
            rgb = matplotlib.colors.to_rgb(face)
            dark = not is_gray and (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.5
            text = fmt.format(v).replace('-', '−')      # grey marks cells that the model saw in pretraining
            ax.text(j, i, text, ha='center', va='center', fontsize=size,
                    color='#6E6E6E' if is_gray else ('white' if dark else INK),
                    fontweight='bold' if bold is not None and bold[i, j] else 'normal')
    ax.set_xlim(-0.5, values.shape[1] - 0.5)
    ax.set_ylim(values.shape[0] - 0.5, -0.5)
    ax.set_xticks(range(values.shape[1]))
    ax.set_xticklabels(cols, fontsize=5, rotation=col_rotation, ha='left' if col_rotation else 'center')
    ax.set_yticks(range(values.shape[0]))
    ax.set_yticklabels(rows if row_labels else [], fontsize=5)
    ax.tick_params(length=0, pad=1.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return vmin, vmax


def intervals(ax, frame, *, y='row', x='estimate', lo='lo', hi='hi', color=INK, marker='o', ms=3.2, offset=0.0,
              label=None, gray_col=None, open_col=None):
    """Point and interval per row (rows are integer positions in column y)."""
    for _, r in frame.iterrows():
        c = SEEN if gray_col and r[gray_col] else color
        if np.isfinite(r[lo]) and np.isfinite(r[hi]):
            ax.plot([r[lo], r[hi]], [r[y] + offset] * 2, color=c, lw=0.8, solid_capstyle='butt')
        face = 'white' if open_col and r[open_col] else c
        ax.plot(r[x], r[y] + offset, marker, ms=ms, mfc=face, mec=c, mew=0.6, zorder=3)
    if label:
        ax.plot([], [], marker, ms=ms, color=color, label=label)


def tidy_rows(ax, labels, fontsize=5):
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=fontsize)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.tick_params(axis='y', length=0)
    for i in range(len(labels)):
        ax.axhline(i, color='#F2F2F2', lw=0.4, zorder=0)


def plain_log_ticks(ax, axis='x'):
    """Log-axis tick labels as plain text at full size (mathtext superscripts would shrink below 5 pt)."""
    from matplotlib.ticker import FuncFormatter, LogLocator
    sup = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')

    def fmt(value, _):
        if value <= 0:
            return ''
        exp = int(round(np.log10(value)))
        if not np.isclose(value, 10.0 ** exp):
            return ''
        return f'{value:g}' if -2 <= exp <= 3 else '10' + str(exp).translate(sup)
    target = ax.xaxis if axis == 'x' else ax.yaxis
    target.set_major_locator(LogLocator(base=10, numticks=12))
    target.set_major_formatter(FuncFormatter(fmt))
