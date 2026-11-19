p <- list(
  column = "celltype", values = "Mesenchymal stromal cells", dims = 1:15, resolution = 0.5,
  populations = list(), root_cells = character(), close_loop = TRUE,
  start_cluster = "Common mesenchymal progenitors", end_clusters = character(),
  target_cluster = "Target mesenchymal cells", soft_power = 12, gene_pair = character(),
  sender_clusters = "Target mesenchymal cells", receiver_clusters = c("Osteoblasts 1", "Osteoblasts 2"),
  ligand = "", ligands = character(), tf = "", target_gene = "", retain_genes = character(),
  gene = "", group = "case", cluster = "Immature osteoblasts", lineage = "Matrix-secreting osteoblasts",
  de = "inputs/de.rds", ligand_target = "inputs/ligand_target.rds",
  lr_network = "inputs/lr_network.rds", ligand_tf = "inputs/ligand_tf.rds",
  auc = "results/regulation/regulon_activity.csv", fate_probabilities = "results/trajectories/fate_probabilities.csv",
  predictions = "inputs/predictions.csv", objects = "inputs/cohorts.rds",
  metadata = "inputs/cohorts.tsv", markers = "inputs/markers.rds"
)
