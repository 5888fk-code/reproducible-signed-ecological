# 03_mechanism_directions.R - Phase I: predefine biological mechanism directions
source("R/00_shared.R")
log_msg("START 03 mechanism directions")

elig <- fread(file.path(ROOT, "data", "03_backbone", "eligible_genes_200.tsv"))
setnames(elig, old = c("gene", "axis"), new = c("gene", "axis"))
stopifnot(uniqueN(elig$gene) == nrow(elig))

# Direction -> paper1 frozen axes mapping (protocol section 7.1)
dir_axes <- list(
  VASCULAR = c("endothelial_BBB", "pericyte_stromal"),
  HYPOXIA  = c("hypoxia_metabolism"),
  IMMUNE   = c("myeloid_immune"),
  ECM      = c("ECM_matrisome", "mechanics_adhesion"),
  NEURAL   = c("neural_white_matter"),
  REACTIVE = c("astro_water_reactive")
)

gene_sets <- list()
rows <- list()
for (dname in names(dir_axes)) {
  genes <- elig[axis %in% dir_axes[[dname]]]$gene
  gene_sets[[dname]] <- genes
  rows[[dname]] <- data.table(direction = dname, gene = genes, weight = 1.0)
}
gene_set_tab <- rbindlist(rows)
gene_set_tab[, source_axes := paste(dir_axes[[direction]], collapse = ";"), by = direction]
fwrite(gene_set_tab, file.path(ROOT, "02_freeze", "mechanism_direction_gene_sets.tsv"), sep = "\t")

# weights (equal within direction, biologically intended sign +1)
weight_rows <- lapply(names(dir_axes), function(dname)
  data.table(direction = dname, gene = gene_sets[[dname]], weight = 1.0))
weight_tab <- rbindlist(weight_rows)
fwrite(weight_tab, file.path(ROOT, "02_freeze", "mechanism_direction_weights.tsv"), sep = "\t")

# gene-level vector m_j in the 201-gene frozen space (full vector, zeros elsewhere)
gene_space <- elig$gene
m_vectors <- matrix(0, length(gene_space), length(dir_axes),
                    dimnames = list(gene_space, names(dir_axes)))
for (dname in names(dir_axes)) m_vectors[gene_sets[[dname]], dname] <- 1
saveRDS(m_vectors, file.path(ROOT, "02_freeze", "mechanism_direction_vectors.rds"))

# rationale
n_genes <- sapply(gene_sets, length)
rationale <- c(
  "# Mechanism direction freeze rationale",
  paste0("Frozen: ", Sys.time()),
  "",
  "Gene space: paper1 frozen 201-gene eligible space (eligible_genes_200.tsv).",
  "Axes are paper1 frozen ecological annotations (ten-axis annotation).",
  "Genes present only in the 250-gene pool but outside the 201-gene frozen residual space",
  "are excluded because the frozen residual subspace (F0 + U_d) is defined over the 201-gene space.",
  "",
  "Directions and source axes:",
  "  VASCULAR = endothelial_BBB + pericyte_stromal",
  "  HYPOXIA  = hypoxia_metabolism",
  "  IMMUNE   = myeloid_immune",
  "  ECM      = ECM_matrisome + mechanics_adhesion",
  "  NEURAL   = neural_white_matter",
  "  REACTIVE = astro_water_reactive",
  "",
  "Weights: equal gene weight (+1) within each direction; biologically intended sign",
  "positive (higher expression of the mechanism's gene set = higher mechanism score).",
  "No MRI-derived weights. No validation-derived weights.",
  "",
  paste0("Gene counts: ", paste(names(n_genes), n_genes, sep = "=", collapse = "; "))
)
writeLines(rationale, file.path(ROOT, "02_freeze", "mechanism_direction_rationale.md"))

# also export SM2/SM5 exemplars (frozen historical micro-module exemplars)
sm2 <- data.table(exemplar = "SM2", gene = c("MMP9", "COL1A1", "FN1"))
sm5 <- data.table(exemplar = "SM5", gene = c("TNC", "CHI3L1", "CCL2"))
sm_tab <- rbindlist(list(sm2, sm5))
fwrite(sm_tab, file.path(ROOT, "02_freeze", "historical_SM2_SM5_exemplars.tsv"), sep = "\t")

writeLines(paste0("MECHANISM_DIRECTIONS_LOCKED ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(ROOT, "02_freeze", "MECHANISM_DIRECTIONS_LOCKED.flag"))
log_msg("COMPLETE 03: six mechanism directions frozen; n_genes=", paste(names(n_genes), n_genes, sep = ":", collapse = ","))
