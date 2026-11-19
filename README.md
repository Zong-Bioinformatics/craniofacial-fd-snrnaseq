# Craniofacial fibrous dysplasia: analysis workflows

Analysis workflows for **Single-Nucleus Transcriptomics Reveals Disease-Enriched Stromal Cells in Human Craniofacial Fibrous Dysplasia**.

## Structure

| Path | Purpose |
| --- | --- |
| `R/`, `run.R` | QC, annotation, differential expression, pathways, trajectories, communication and regulatory analyses |
| `Python/` | scArches, velocity/CellRank, pySCENIC and CellOracle |
| `config/` | R/Python parameters, sample manifests and annotation tables |
| `renv.lock`, `environment/` | R dependency records and three Python environment specifications |
| `inputs/`, `outputs/` | Local inputs and generated files; excluded from Git |
| `results/` | Selected, de-identified intermediate outputs for the manuscript release |

## Environment

With R 4.6.0, run once from the repository root:

```r
install.packages("renv")
renv::restore(lockfile = "renv.lock")
```

The R entry point loads the restored project library when present. Create Python environments separately:

```sh
conda env create -f environment/mapping_velocity.yml
conda env create -f environment/regulation.yml
conda env create -f environment/perturbation.yml
```

Mapping/velocity uses Python 3.13.5; regulation and perturbation use Python 3.10.20. R package versions and source revisions are recorded in `renv.lock`.

## Configure and run

Edit `config/analysis.R`, `config/parameters.R` and `config/python.json`. Supply:

- 10x matrices, sample-specific QC limits and the appropriate Seurat RDS object. Use the atlas, stromal or lineage annotation table for the corresponding clustering; inspect cluster IDs before annotation. Sample-level differential expression requires the retained `raw_counts` assay.
- AnnData with log-normalized `X`, a `counts` layer, sample/group/cluster labels and PCA/UMAP coordinates. Velocity also requires sample-matched loom files, barcode prefixes, cell-indexed pseudotime and imported differentiation scores.
- GMT gene sets, ligand/TF priors, TF lists and motif-ranking databases. Configure their locations and all blank gene/ligand/TF parameters explicitly.

From the repository root:

```sh
Rscript run.R --help
Rscript run.R markers
conda run -n mapping_velocity python Python/scarches.py
conda run -n mapping_velocity python Python/velocity_cellrank.py
conda run -n regulation python Python/pyscenic_analysis.py
conda run -n perturbation python Python/celloracle_analysis.py
```

R stages are independent entry points: update the input object and selections between stages. Python writes CSV/H5AD outputs; R accepts CSV regulon activities, fate probabilities and query predictions. scArches retains marker-guided query labeling. CellRank weights velocity, Monocle pseudotime and differentiation-score pseudotime kernels by 0.6/0.2/0.2.

## Data and release

Manuscript accessions: [GSE341935](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE341935), [GSE263294](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263294), [GSE301458](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301458) and [PRJNA1066058](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1066058).

Citation metadata are in `CITATION.cff`. The manuscript release is identified by its GitHub tag, such as `v1.0.0`. `results/` contains 10 intermediate tables covering differential expression, pathways, trajectories, communication and regulatory analysis; checksums are in `results/manifest.tsv`. Discovery-cell sample prefixes use the sample IDs in `config/samples.tsv`.
