import numpy as np
import pandas as pd
from common import config_for, dense, unique_axes


def main():
    config, output = config_for('pyscenic')
    import scanpy as sc
    from arboreto.utils import load_tf_names
    from arboreto.algo import grnboost2
    from pyscenic.utils import modules_from_adjacencies
    from pyscenic.prune import prune2df, df2regulons
    from pyscenic.aucell import aucell
    from ctxcore.rnkdb import FeatherRankingDatabase
    from dask.distributed import Client, LocalCluster

    adata = sc.read_h5ad(config['h5ad'])
    unique_axes(adata)
    expression = pd.DataFrame(np.asarray(dense(adata.layers['counts']), dtype=np.float32),
                               index=adata.obs_names, columns=adata.var_names)
    tfs = load_tf_names(config['tf_list'])
    with LocalCluster(n_workers=config['workers'], threads_per_worker=1,
                      memory_limit=config['memory_per_worker']) as cluster, Client(cluster) as client:
        adjacency = grnboost2(expression_data=expression, tf_names=tfs,
                               client_or_address=client, seed=config['seed'])
        adjacency.to_csv(output / 'adjacencies.tsv', sep='\t', index=False)
        modules = list(modules_from_adjacencies(adjacency, expression))
        databases = [FeatherRankingDatabase(fname=path, name=f'db_{i}')
                     for i, path in enumerate(config['rankings'])]
        motifs = prune2df(databases, modules, config['motif_annotations'], num_workers=config['workers'])
        regulons = df2regulons(motifs)
        flat = motifs.copy()
        flat.columns = flat.columns.droplevel(0)
        flat.reset_index().to_csv(output / 'motifs.csv', index=False)
        aucell(expression, regulons, num_workers=config['workers'], seed=config['seed']).to_csv(
            output / 'auc_matrix.csv', index_label='cell_id')


if __name__ == '__main__':
    main()
