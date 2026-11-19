import gc
import numpy as np
from common import config_for, dense, unique_axes


def guided_labels(counts, gene_index, quantile, target, unknown='Unknown'):
    raw = np.asarray(dense(counts[:, [gene_index]])).ravel()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    relative = raw / (totals + 1e-9) * 10000
    labels = np.full(counts.shape[0], unknown, dtype=object)
    expressed = relative[raw > 0]
    if expressed.size:
        labels[(raw > 0) & (relative >= np.percentile(expressed, quantile))] = target
    return labels


def main():
    config, output = config_for('scarches')
    import scanpy as sc
    import scvi
    import pandas as pd

    scvi.settings.seed = config['seed']
    reference = sc.read_h5ad(config['reference'])
    unique_axes(reference)
    key = config['labels_key']
    reference = reference[~reference.obs[key].isin(config['exclude_clusters'])].copy()
    if 'counts' not in reference.layers:
        raise ValueError('Reference requires a counts layer.')
    gene = config['anchor_gene']
    if config['guided_query'] and (not gene or gene not in reference.var_names):
        raise ValueError('Configure the marker gene used by guided query labeling.')
    sc.pp.highly_variable_genes(reference, n_top_genes=3000, layer='counts',
                               flavor='seurat_v3', batch_key=config['batch_key'])
    if gene:
        reference.var.loc[gene, 'highly_variable'] = True
    reference = reference[:, reference.var['highly_variable']].copy()
    scvi.model.SCVI.setup_anndata(reference, layer='counts', batch_key=config['batch_key'])
    vae = scvi.model.SCVI(reference, n_latent=30, n_layers=2)
    hardware = dict(accelerator=config['accelerator'], devices=1)
    vae.train(max_epochs=400, early_stopping=True, **hardware)
    model = scvi.model.SCANVI.from_scvi_model(vae, labels_key=key, unlabeled_category='Unknown')
    model.train(max_epochs=20, early_stopping=True, batch_size=128, **hardware)
    model_dir = output / 'reference_model'
    model.save(str(model_dir), save_anndata=True, overwrite=False)
    queries = pd.read_csv(config['queries'], sep='\t', dtype=str)
    if queries['sample'].duplicated().any():
        raise ValueError('Query sample IDs must be unique.')
    for row in queries.itertuples(index=False):
        query = sc.read_h5ad(row.h5ad)
        unique_axes(query)
        if 'counts' not in query.layers:
            raise ValueError('Each query requires a counts layer.')
        scvi.model.SCANVI.prepare_query_anndata(query, str(model_dir))
        query.obs[key] = 'Unknown'
        if config['guided_query']:
            query.obs[key] = guided_labels(query.layers['counts'], query.var_names.get_loc(gene),
                config['anchor_quantile'], config['anchor_label'])
        query_model = scvi.model.SCANVI.load_query_data(query, str(model_dir))
        query_model.train(max_epochs=config['query_epochs'], plan_kwargs={'weight_decay': 0.0}, **hardware)
        predictions = query_model.predict(soft=True)
        query.obs['predicted_scArches_id'] = query_model.predict()
        query.obs['prediction_score_max'] = predictions.max(axis=1).to_numpy()
        query.obs[['predicted_scArches_id', 'prediction_score_max']].to_csv(
            output / f'{row.sample}_predictions.csv', index_label='cell_id')
        query.obsm['X_scANVI'] = query_model.get_latent_representation()
        query.write_h5ad(output / f'{row.sample}_mapped.h5ad')
        query_model.save(str(output / f'{row.sample}_model'), overwrite=False)
        del query, query_model, predictions
        gc.collect()


if __name__ == '__main__':
    main()
