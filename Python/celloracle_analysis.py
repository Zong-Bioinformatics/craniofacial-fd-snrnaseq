import ast
import numpy as np
import pandas as pd
from common import config_for, unique_axes


def tf_dictionary(motifs, features):
    features = set(features)
    network = {}
    for row in motifs.itertuples(index=False):
        if row.TF not in features:
            continue
        for target, _ in ast.literal_eval(row.TargetGenes):
            if target in features:
                network.setdefault(target, set()).add(row.TF)
    return {target: sorted(tfs) for target, tfs in network.items()}


def compare_vectors(simulated, baseline):
    denominator = np.linalg.norm(simulated, axis=1) * np.linalg.norm(baseline, axis=1)
    score = np.zeros(len(simulated))
    np.divide(np.sum(simulated * baseline, axis=1), denominator,
              out=score, where=denominator > 0)
    return np.clip(score, -1, 1)


def main():
    config, output = config_for('celloracle')
    import scanpy as sc
    import celloracle as co

    target = config['target_gene']
    if not target:
        raise ValueError('Configure the knockout target gene.')
    np.random.seed(config['seed'])
    adata = sc.read_h5ad(config['h5ad'])
    unique_axes(adata)
    if target not in adata.var_names:
        raise ValueError('Knockout target is absent from the expression matrix.')
    adata.layers['raw_count'] = adata.layers['counts'].copy()
    hvg = sc.AnnData(X=adata.layers['counts'].copy(), var=adata.var.copy())
    sc.pp.normalize_total(hvg, target_sum=1e4)
    sc.pp.log1p(hvg)
    sc.pp.highly_variable_genes(hvg, n_top_genes=3000, flavor='seurat')
    motifs = pd.read_csv(config['motifs'])
    features = set(hvg.var_names[hvg.var['highly_variable']]) | set(motifs['TF']) | {target}
    adata = adata[:, adata.var_names.isin(features)].copy()
    adata.obs['clusters'] = adata.obs['clusters'].astype('category')
    oracle = co.Oracle()
    oracle.import_anndata_as_normalized_count(adata, cluster_column_name='clusters',
                                              embedding_name='X_umap')
    oracle.import_TF_data(TFdict=tf_dictionary(motifs, adata.var_names))
    oracle.perform_PCA()
    oracle.knn_imputation(n_pca_dims=50, k=50, balanced=True,
                          b_sight=400, b_maxl=200, n_jobs=config['workers'])
    links = oracle.get_links(cluster_name_for_GRN_unit='clusters', alpha=10,
                              verbose_level=0, n_jobs=config['workers'])
    links.filter_links(p=0.001, weight='coef_abs', threshold_number=2000)
    links.to_hdf5(file_path=str(output / 'network.celloracle.links'))
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=True)
    oracle.simulate_shift(perturb_condition={target: 0.0}, n_propagation=3)
    oracle.estimate_transition_prob(n_neighbors=200, knn_random=True, sampled_fraction=1)
    oracle.calculate_embedding_shift(sigma_corr=0.05)
    velocity = sc.read_h5ad(config['velocity'])
    ids = oracle.adata.obs_names
    if not ids.isin(velocity.obs_names).all():
        raise ValueError('Velocity data do not cover the perturbation cells.')
    velocity = velocity[ids]
    if not np.allclose(velocity.obsm['X_umap'], oracle.adata.obsm['X_umap']):
        raise ValueError('Velocity and perturbation vectors must share the same embedding.')
    baseline = np.asarray(velocity.obsm['velocity_umap'])
    simulated = np.asarray(oracle.delta_embedding)
    if not np.isfinite(baseline).all() or not np.isfinite(simulated).all():
        raise ValueError('Velocity and perturbation vectors must be finite.')
    results = oracle.adata.obs[['clusters']].copy()
    results['shift_magnitude'] = np.linalg.norm(simulated, axis=1)
    results['velocity_cosine'] = compare_vectors(simulated, baseline)
    results.to_csv(output / 'perturbation.csv', index_label='cell_id')
    results.groupby('clusters', observed=True)[['shift_magnitude', 'velocity_cosine']].mean().to_csv(
        output / 'cluster_summary.csv')
    pd.DataFrame(simulated, index=ids).to_csv(output / 'perturbation_vectors.csv', index_label='cell_id')
    oracle.to_hdf5(file_path=str(output / 'knockout.celloracle.oracle'))


if __name__ == '__main__':
    main()
