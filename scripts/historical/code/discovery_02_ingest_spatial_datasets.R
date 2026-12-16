# 02_ingest_spatial_datasets.R
# Ingests all spatial datasets into a unified per-section structure.
# Output per section: expression matrix (genes x spots, raw counts) restricted
# to the canonical 250-gene pool, and coordinate data.table.
# No normalization or QC here -- Step 03 does hard QC on raw per-section data.
suppressPackageStartupMessages({
  library(Matrix)
  library(hdf5r)
  library(data.table)
  library(Seurat)
  library(SeuratObject)
})
source("R/00_environment.R")

# ---- Low-level readers ----
read_h5_10x <- function(h5_path) {
  h5_path <- normalizePath(h5_path, winslash = "/", mustWork = TRUE)
  m <- Seurat::Read10X_h5(h5_path, use.names = TRUE)
  m <- as(m, "CsparseMatrix")
  m
}

read_mtx_10x <- function(dir_path) {
  barcodes <- fread(cmd = paste("gzip -dc", shQuote(file.path(dir_path, "barcodes.tsv.gz"))), header = FALSE)$V1
  features <- fread(cmd = paste("gzip -dc", shQuote(file.path(dir_path, "features.tsv.gz"))), header = FALSE)
  gene_names <- features[[2]]  # feature name column
  mm <- readMM(file.path(dir_path, "matrix.mtx.gz"))
  m <- as(mm, "CsparseMatrix")
  rownames(m) <- make.unique(gene_names)
  colnames(m) <- barcodes
  m
}

read_tissue_positions <- function(path) {
  # standard 6-column Space Ranger tissue_positions_list.csv
  if (grepl("\\.gz$", path)) {
    dt <- fread(path, header = FALSE, fill = TRUE)
  } else {
    dt <- fread(path, header = FALSE, fill = TRUE)
  }
  if (ncol(dt) == 6) {
    setnames(dt, c("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"))
  } else {
    # some versions have header row
    dt <- fread(path, header = TRUE)
    setnames(dt, tolower(names(dt)))
  }
  dt
}

# ---- Section ingester ----
# Returns list(cohort, patient, section, mat, coords)
ingest_section <- function(cohort, patient, section, kind, src) {
  if (kind == "h5") {
    h5file <- file.path(src$root, paste0(src$prefix, "_filtered_feature_bc_matrix.h5"))
    pos_prefix <- if (!is.null(src$pos_prefix)) src$pos_prefix else src$prefix
    posfile <- file.path(src$root, paste0(pos_prefix, "_tissue_positions_list.csv.gz"))
    mat <- read_h5_10x(h5file)
    if (file.exists(posfile)) {
      coords <- read_tissue_positions(posfile)
    } else {
      coords <- read_tissue_positions(file.path(src$root, paste0(pos_prefix, "_tissue_positions_list.csv")))
    }
  } else if (kind == "mtx") {
    mat <- read_mtx_10x(file.path(src$root, src$folder))
    coords <- read_tissue_positions(file.path(src$root, src$folder, "spatial", "tissue_positions_list.csv"))
  } else if (kind == "seurat_rds") {
    # double-gzipped Seurat RDS (GSE242352); mat/coords filled by caller-level
    # caching that splits by sample (see ingest_gse242352). We read it here only
    # when the caller passes a pre-loaded sobj via src$sobj.
    sobj <- src$sobj
    sample_label <- src$sample
    # expression from Spatial assay counts
    expr <- SeuratObject::GetAssayData(sobj, assay = "Spatial", layer = "counts")
    mat <- as(expr, "CsparseMatrix")
    # cells belonging to this sample
    md <- sobj@meta.data
    cells_keep <- rownames(md)[md$sample == sample_label]
    mat <- mat[, cells_keep, drop = FALSE]
    # coordinates for this image
    cd <- SeuratObject::GetTissueCoordinates(sobj, image = sample_label, scale = NULL)
    coords <- data.table(barcode = rownames(cd), pxl_row = cd$x, pxl_col = cd$y,
                         in_tissue = 1L, array_row = NA_integer_, array_col = NA_integer_)
  } else if (kind == "spaceranger_dir") {
    d <- file.path(src$root, src$folder)
    h5file <- file.path(d, "filtered_feature_bc_matrix.h5")
    posfile <- file.path(d, "spatial", "tissue_positions_list.csv")
    mat <- read_h5_10x(h5file)
    coords <- read_tissue_positions(posfile)
  } else {
    stop("Unknown kind: ", kind)
  }

  list(cohort = cohort, patient = patient, section = section, mat = mat, coords = coords)
}

# ---- Registry of all sections ----
build_registry <- function() {
  reg <- list()
  # GSE235672 (h5)
  for (pt in names(GSE235672$sections)) {
    reg[[length(reg)+1]] <- list(cohort="GSE235672", patient=pt, section=pt,
                                 kind="h5", src=list(root=GSE235672$root, prefix=GSE235672$sections[[pt]],
                                                     pos_prefix=GSE235672$position_prefix[[pt]]))
  }
  # GSE237183 (h5)
  for (sec in names(GSE237183$sections)) {
    reg[[length(reg)+1]] <- list(cohort="GSE237183", patient=GSE237183_patient[[sec]], section=sec,
                                 kind="h5", src=list(root=GSE237183$root, prefix=GSE237183$sections[[sec]]))
  }
  # internal_discovery (mtx)
  for (sec in names(internal_discovery$sections)) {
    reg[[length(reg)+1]] <- list(cohort="internal_discovery", patient=internal_discovery_patient[[sec]], section=sec,
                                 kind="mtx", src=list(root=internal_discovery$root, folder=internal_discovery$sections[[sec]]))
  }
#  GSE242352 (Seurat RDS): 6 patients, one section each (sample label = section)
  for (i in seq_along(GSE242352$sections)) {
    pt <- GSE242352$sections[[i]]
    reg[[length(reg)+1]] <- list(cohort="GSE242352", patient=pt, section=pt,
                                 kind="seurat_rds", src=list(rds=GSE242352$rds, sample=pt, sobj=NULL))
  }
  reg
}

# ---- Main ingest ----
log_msg("Building section registry...")
registry <- build_registry()

# Pre-load GSE242352 Seurat object once and inject into its registry entries
if (any(vapply(registry, function(x) x$kind == "seurat_rds", logical(1)))) {
  log_msg("Loading GSE242352 Seurat object (double-gzipped RDS)...")
  con1 <- gzfile(GSE242352$rds, open = "rb")
  con2 <- gzcon(con1)
  gse242352_sobj <- readRDS(con2)
  close(con1)
  for (i in seq_along(registry)) {
    if (registry[[i]]$kind == "seurat_rds") registry[[i]]$src$sobj <- gse242352_sobj
  }
  log_msg("GSE242352 loaded.")
}

# Gene pool
gene_pool <- readRDS(file.path(DATA_DIR, "metadata", "gene_pool_250.rds"))
genes250 <- gene_pool$gene

outdir <- file.path(DATA_DIR, "processed"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ingest in parallel if many cores available; fallback to sequential
use_parallel <- FALSE
plan(sequential)
if (use_parallel) {
  plan(multisession, workers = min(6, parallel::detectCores()))
}

ingest_one <- function(spec) {
  dat <- ingest_section(spec$cohort, spec$patient, spec$section, spec$kind, spec$src)
  # subset to 250 genes present
  g_avail <- intersect(genes250, rownames(dat$mat))
  mat <- dat$mat[g_avail, , drop = FALSE]
  coords <- dat$coords
  if (nrow(mat) < 200) {
    log_msg("WARN: section", spec$cohort, spec$section, "has only", nrow(mat), "of 250 genes")
  }
  list(cohort=spec$cohort, patient=spec$patient, section=spec$section,
       genes_available=g_avail, mat=mat, coords=coords)
}

if (use_parallel) {
  secs <- future_lapply(registry, ingest_one)
} else {
  secs <- lapply(registry, ingest_one)
}

names(secs) <- vapply(secs, function(s) paste(s$cohort, s$section, sep="::"), character(1))

# Save each section as RDS
for (nm in names(secs)) {
  s <- secs[[nm]]
  saveRDS(list(cohort=s$cohort, patient=s$patient, section=s$section,
               genes_available=s$genes_available, mat=s$mat, coords=s$coords),
          file.path(outdir, paste0("section_", gsub("[^A-Za-z0-9_.-]","_", nm), ".rds")))
}

# Save registry table
reg_tab <- data.table(
  section_key = names(secs),
  cohort = vapply(secs, function(s) s$cohort, character(1)),
  patient = vapply(secs, function(s) s$patient, character(1)),
  section = vapply(secs, function(s) s$section, character(1)),
  genes_available = vapply(secs, function(s) length(s$genes_available), integer(1)),
  n_spots_raw = vapply(secs, function(s) ncol(s$mat), integer(1))
)
fwrite(reg_tab, file.path(outdir, "section_registry.csv"))

log_msg("Ingested", length(secs), "sections across",
        length(unique(reg_tab$cohort)), "cohorts")
log_msg("Total spots (raw):", sum(reg_tab$n_spots_raw))
