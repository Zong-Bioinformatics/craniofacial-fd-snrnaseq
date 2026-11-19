# Run from this directory: Rscript run.R <stage>
if (dir.exists("renv/library") && requireNamespace("renv", quietly = TRUE)) renv::load()
source("config/analysis.R")
for (file in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(file)
args <- commandArgs(trailingOnly = TRUE)
stages <- c("preprocess", "annotate", "recluster", "markers", "composition", "cycle",
  "expression", "enrichment", "ucell", "gsva", "trajectory", "network", "cellchat",
  "nichenet", "regulons", "mediation", "knockout", "reference", "regression", "export")
if (length(args) == 1L && args[1] %in% c("--help", "-h")) {
  cat("Usage: Rscript run.R <stage>\nStages: ", paste(stages, collapse = ", "), "\n", sep = "")
  quit(status = 0)
}
if (length(args) != 1L || !args[1] %in% stages) stop("Choose a stage listed by Rscript run.R --help.")
stage <- args[1]
set.seed(config$seed)
dir.create(config$output, recursive = TRUE, showWarnings = FALSE)
object <- if (stage != "preprocess") readRDS(config$object) else NULL
source(config$parameters)
result <- switch(stage,
  preprocess = {
    x <- preprocess_samples(read_table(config$samples), config$seed)
    write_table(x$qc, file.path(config$output, "qc.csv"))
    cluster_object(x$object, seed = config$seed)
  },
  annotate = annotate(object, read_table(config$annotation)),
  recluster = cluster_object(select_cells(object, p$column, p$values),
    dims = p$dims, resolution = p$resolution, normalize = TRUE, seed = config$seed),
  markers = cluster_markers(object),
  composition = composition(object),
  cycle = cell_cycle_summary(object),
  expression = compare_populations(object, p$populations,
    read_gene_sets(config$gene_sets), config$groups),
  enrichment = {
    markers <- readRDS(p$markers)
    go_markers(if (is.data.frame(markers)) markers else markers$all)
  },
  ucell = ucell_scores(object, read_gene_sets(config$gene_sets)),
  gsva = gsva_cells(object, read_gene_sets(config$gene_sets)),
  trajectory = list(
    monocle = monocle_trajectory(object, p$root_cells, p$close_loop, config$seed),
    slingshot = slingshot_trajectory(object, p$start_cluster, p$end_clusters),
    cytotrace = cytotrace_scores(object)),
  network = coexpression_network(object, p$target_cluster, soft_power = p$soft_power,
    gene_pair = p$gene_pair, tom_name = file.path(config$output, "network"), seed = config$seed),
  cellchat = cellchat_groups(object, config$groups),
  nichenet = ligand_activities(object, p$sender_clusters, p$receiver_clusters,
    readRDS(p$de), readRDS(p$ligand_target), readRDS(p$lr_network), p$ligand),
  regulons = regulon_analysis(object, read_result(p$auc), readRDS(p$ligand_tf), p$ligands, config$groups),
  mediation = mediation_analysis(object, read_result(p$auc), read_result(p$fate_probabilities),
    ligand_footprint(object, readRDS(p$ligand_target), p$ligand, config$seed),
    p$cluster, p$tf, p$lineage, config$seed),
  knockout = virtual_knockout(object, p$group, p$target_gene, p$retain_genes),
  reference = attach_predictions(object, read_result(p$predictions)),
  regression = age_regression(sample_expression(readRDS(p$objects), p$gene), read_table(p$metadata)),
  export = { export_h5ad(object, file.path(config$output, "expression.h5ad")); NULL },
  stop("Unknown analysis stage: ", stage))
if (!is.null(result)) save_result(result, file.path(config$output, paste0(stage, ".rds")))
writeLines(capture.output(sessionInfo()), file.path(config$output, "sessionInfo.txt"))
