import argparse
import json
from pathlib import Path


def config_for(section):
    parser = argparse.ArgumentParser()
    parser.add_argument('config', nargs='?', default='config/python.json')
    args = parser.parse_args()
    with open(args.config, encoding='utf-8') as handle:
        config = json.load(handle)[section]
    output = Path(config['output'])
    output.mkdir(parents=True, exist_ok=True)
    return config, output


def unique_axes(adata):
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError('Cell and feature names must be unique.')


def dense(matrix):
    return matrix.toarray() if hasattr(matrix, 'toarray') else matrix
