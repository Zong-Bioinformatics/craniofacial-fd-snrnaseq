import numpy as np
import pandas as pd
from scipy import sparse
from common import config_for, unique_axes


def barcode(name, sample):
    core = str(name).rsplit(':', 1)[-1].removesuffix('x')
    if not core.endswith('-1'):
        core += '-1'
    return f'{sample}_{core}'


def transfer_layers(adata, looms):
    layers = {key: sparse.csr_matrix(adata.shape, dtype=np.float32)
              for key in ('spliced', 'unspliced', 'ambiguous')}
    covered = np.zeros(adata.n_obs, dtype=bool)
    for sample, loom in looms:
        unique_axes(loom)
        loom.obs_names = [barcode(name, sample) for name in loom.obs_names]
        unique_axes(loom)
        cells = adata.obs_names.intersection(loom.obs_names, sort=False)
        if not len(cells):
            raise ValueError(f'No matching velocity barcodes for sample {sample}.')
        rows = adata.obs_names.get_indexer(cells)
        if covered[rows].any():
            raise ValueError('A cell matched multiple velocity samples.')
        genes = adata.var_names.intersection(loom.var_names, sort=False)
        if not len(genes):
            raise ValueError('No shared velocity features.')
        columns = adata.var_names.get_indexer(genes)
        sub = loom[cells, genes]
        for key in layers:
            if key not in sub.layers:
                if key != 'ambiguous':
                    raise ValueError(f'Missing velocity layer: {key}')
                continue
            block = sparse.coo_matrix(sub.layers[key])
            layers[key] += sparse.csr_matrix((block.data, (rows[block.row], columns[block.col])),
                                             shape=adata.shape)
        covered[rows] = True
    if not covered.all():
        raise ValueError(f'{int((~covered).sum())} cells lack matching velocity counts.')
    adata.layers.update(layers)
    return adata


def cluster_transitions(transition, labels):
    labels = pd.Categorical(labels)
    membership = sparse.csr_matrix((np.ones(len(labels)),
        (np.arange(len(labels)), labels.codes)), shape=(len(labels), len(labels.categories)))
    matrix = membership.T @ sparse.csr_matrix(transition) @ membership
    matrix = matrix.toarray() / np.asarray(membership.sum(axis=0)).ravel()[:, None]
    return pd.DataFrame(matrix, index=labels.categories, columns=labels.categories)


def infer_fates(adata, config, pseudotime, output):
    from cellrank.kernels import VelocityKernel, PseudotimeKernel
    from cellrank.estimators import GPCCA

    pt = pd.read_csv(pseudotime, index_col=0)['pseudotime'].reindex(adata.obs_names)
    potency = adata.obs[config['potency_key']].astype(float)
    if not np.isfinite(pt).all() or not np.isfinite(potency).all() or potency.max() == potency.min():
        raise ValueError('Finite pseudotime and variable potency scores are required.')
    adata.obs['mono_pt'] = pt
    adata.obs['ct_pseudotime'] = 1 - (potency - potency.min()) / (potency.max() - potency.min())
    vk = VelocityKernel(adata).compute_transition_matrix()
    pk = PseudotimeKernel(adata, time_key='mono_pt').compute_transition_matrix()
    ck = PseudotimeKernel(adata, time_key='ct_pseudotime').compute_transition_matrix()
    combined = (0.6 * vk + 0.2 * pk + 0.2 * ck).compute_transition_matrix()
    estimator = GPCCA(combined)
    estimator.fit(n_states=6, cluster_key='clusters')
    terminals = {}
    for name, selection in config['terminals'].items():
        cells = adata.obs_names[adata.obs[selection['column']].isin(selection['values'])]
        if not len(cells):
            raise ValueError(f'No cells for terminal state {name}.')
        terminals[name] = cells
    estimator.set_terminal_states(terminals)
    estimator.compute_fate_probabilities()
    fates = pd.DataFrame(np.asarray(estimator.fate_probabilities), index=adata.obs_names,
                         columns=estimator.fate_probabilities.names)
    fates.to_csv(output / 'cellrank_fate_probabilities.csv', index_label='cell_id')
    estimator.compute_lineage_drivers(use_raw=False).to_csv(output / 'lineage_drivers.csv')
    cluster_transitions(combined.transition_matrix, adata.obs['clusters']).to_csv(
        output / 'cluster_transitions.csv')
    sparse.save_npz(output / 'transition_matrix.npz', sparse.csr_matrix(combined.transition_matrix))
    estimator.to_adata(keep="all").write_h5ad(output / 'cellrank.h5ad')


def main():
    config, output = config_for('velocity')
    import scanpy as sc
    import scvelo as scv
    import subprocess

    sc.settings.seed = config['seed']
    np.random.seed(config['seed'])
    manifest = pd.read_csv(config['samples'], sep='\t', dtype=str)
    if manifest['sample'].duplicated().any():
        raise ValueError('Velocity sample IDs must be unique.')
    if config['run_velocyto']:
        for row in manifest.itertuples(index=False):
            subprocess.run(['velocyto', 'run10x', row.cellranger_dir, config['gtf']], check=True)
    for dataset in config['datasets']:
        destination = output / dataset['name']
        destination.mkdir(parents=True, exist_ok=True)
        adata = sc.read_h5ad(dataset['h5ad'])
        unique_axes(adata)
        if not np.isfinite(adata.obsm['X_umap']).all():
            raise ValueError('UMAP coordinates must be finite.')
        looms = ((row.sample, sc.read_loom(row.loom, sparse=True, cleanup=True,
                  validate=False)) for row in manifest.itertuples(index=False))
        adata = transfer_layers(adata, looms)
        scv.pp.normalize_per_cell(adata)
        sc.pp.neighbors(adata, n_pcs=30, n_neighbors=30, random_state=config['seed'])
        scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
        if config['mode'] == 'dynamical':
            scv.tl.recover_dynamics(adata, n_jobs=config['workers'])
        scv.tl.velocity(adata, mode=config['mode'])
        scv.tl.velocity_graph(adata, n_jobs=config['workers'])
        scv.tl.velocity_embedding(adata, basis='umap')
        scv.tl.terminal_states(adata)
        scv.tl.velocity_pseudotime(adata)
        adata.write_h5ad(destination / 'velocity.h5ad')
        infer_fates(adata, {**config, **dataset}, dataset['pseudotime'], destination)


if __name__ == '__main__':
    main()
