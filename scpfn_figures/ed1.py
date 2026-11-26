"""Extended Data Fig. 1: scPrior and scPFN, a schematic with toy values.

a  scPrior draws an experiment design once per dataset, samples every cell from it and returns counts, with the labels
   and latent variables of every cell kept apart; dots mark what is new or stronger than in the base configuration
b  the three mechanisms that encode a class
c  task construction: each simulated dataset is reused for 32 training tasks with anonymous genes
d  scPFN: from the support cells to class summaries, a gene-by-gene comparison with each query cell and one logit per
   class, with output shapes and learned parameters
e  the gene-gene operator, fitted to the support cells without gradients, and its two learned paths into the network

The figure is drawn in TikZ: tikz/ed1.tex, with the toy values of the glyphs and the parameter labels in
tikz/ed1_data.tex. It is compiled with pdflatex in a temporary folder; the PNG (300 dpi) and the SVG are rendered from
the PDF with poppler.
"""
import shutil
import subprocess
import tempfile
from pathlib import Path

TIKZ = Path(__file__).resolve().parents[1] / 'tikz'
NEEDS = ('Extended Data Fig. 1 is drawn in TikZ and needs pdflatex (for example from TeX Live) with the standalone '
         'class and the packages tikz (libraries arrows.meta and calc), helvet, newtxsf, amsmath and fontenc (T1), '
         'and pdftoppm and pdftocairo (poppler) for the PNG and the SVG.')


def run(cmd, cwd=None, note=''):
    done = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, cwd=cwd)
    if done.returncode:
        tail = '\n'.join((done.stdout + done.stderr).splitlines()[-30:])
        raise SystemExit(f'{" ".join(str(c) for c in cmd)} failed:\n{tail}\n{note}'.rstrip())
    return done.stdout


def build(out):
    missing = [tool for tool in ('pdflatex', 'pdftoppm', 'pdftocairo') if shutil.which(tool) is None]
    if missing:
        raise SystemExit(f'Not found: {", ".join(missing)}. {NEEDS}')
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    pdf, svg, png = (out / f'ExtendedDataFig1.{suffix}' for suffix in ('pdf', 'svg', 'png'))
    with tempfile.TemporaryDirectory() as tmp:
        for name in ('ed1.tex', 'ed1_data.tex'):
            shutil.copyfile(TIKZ / name, Path(tmp) / name)
        run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'ed1.tex'], cwd=tmp, note=NEEDS)
        # a missing glyph or an overfull box would change the drawing
        log = (Path(tmp) / 'ed1.log').read_text(errors='replace')
        bad = [line for line in log.splitlines() if 'Overfull' in line or 'Missing character' in line]
        if bad:
            raise SystemExit('LaTeX warnings that change the drawing:\n  ' + '\n  '.join(bad[:10]))
        shutil.copyfile(Path(tmp) / 'ed1.pdf', pdf)
    run(['pdftocairo', '-svg', pdf, svg])
    run(['pdftoppm', '-r', '300', '-png', '-singlefile', pdf, png.with_suffix('')])
    return [pdf, svg, png]
