"""Reading the source data in source_data/<figure>/."""
from pathlib import Path

import pandas as pd

SOURCE = Path(__file__).resolve().parents[1] / 'source_data'


def path(folder, name):
    return SOURCE / folder / name


def read(folder, name, **kwargs):
    """One source-data table, for example read('Fig2', 'Fig2e_prior_trained_vs_best_other.csv').

    Numbers are parsed exactly as written (float_precision='round_trip'), unless kwargs say otherwise."""
    kwargs.setdefault('float_precision', 'round_trip')
    return pd.read_csv(path(folder, name), **kwargs)


def values(folder):
    """Numbers that a figure prints in its labels, as {key: value}, from <folder>/<folder>_values.csv."""
    frame = pd.read_csv(path(folder, f'{folder}_values.csv'), dtype=str, keep_default_na=False)
    found = {}
    for key, value in zip(frame['key'], frame['value']):
        try:
            found[key] = float(value)
        except ValueError:
            found[key] = value
    return found
