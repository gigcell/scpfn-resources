#!/usr/bin/env python3
"""Draw the figures of the paper from the source data in source_data/.

    python make_figures.py                         every figure
    python make_figures.py Fig2 ExtendedDataFig6   the named figures
    python make_figures.py --out <folder>          another output folder (default: output/)

Each figure is written as PDF and SVG (vector) and PNG (300 dpi). Supplementary Fig. 1 has two pages, written as
SupplementaryFig1_page1 and SupplementaryFig1_page2. Extended Data Fig. 1 is a TikZ drawing and needs pdflatex.
"""
import argparse
import importlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from scpfn_figures import FIGURES  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description='Draw the figures of the paper from source_data/.')
    parser.add_argument('figures', nargs='*', metavar='FIGURE', help=f'any of: {", ".join(FIGURES)}')
    parser.add_argument('--out', default=str(HERE / 'output'), help='output folder (default: output/)')
    args = parser.parse_args()
    unknown = [name for name in args.figures if name not in FIGURES]
    if unknown:
        parser.error(f'unknown figure(s): {", ".join(unknown)}; choose from {", ".join(FIGURES)}')
    failed = []
    for name in args.figures or list(FIGURES):
        module = importlib.import_module(f'scpfn_figures.{FIGURES[name]}')
        try:
            paths = module.build(Path(args.out))
        except SystemExit as stop:        # a missing tool (pdflatex for Extended Data Fig. 1) stops one figure only
            print(f'{name} not drawn: {stop}', file=sys.stderr)
            failed.append(name)
            continue
        for path in paths:
            print(path)
    if failed:
        sys.exit(f'not drawn: {", ".join(failed)}')


if __name__ == '__main__':
    main()
