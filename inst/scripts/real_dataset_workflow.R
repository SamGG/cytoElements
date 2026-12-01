# Real-dataset workflow with cytoElements
#
# audit FCS files -> create a flowBunch -> add pheno columns -> compute the
# sampling counts -> draw, compensate and export the cells with the 4 modes
# (all, batch, condition, file) -> check the exports.
#
# Run it section by section in an interactive session. Edit the CONFIGURATION
# block only. Nothing is written inside the FCS folder: everything goes to
# `work_dir`. The installed cytoElements is used (devtools::install first).

library(cytoElements)

# ---- CONFIGURATION ---------------------------------------------------------
fcs_dir    <- "path/to/fcs"          # folder holding the FCS files
work_dir   <- "path/to/work"         # existing folder, receives everything
fb_name    <- "myproject"            # name (prefix) of the flowBunch
cytometer  <- "flow"                 # "mass", "flow", "spectral", "transformed"
cofactor   <- NA                     # NA = default of the cytometer

# How batch and condition are found. Either capture them from sample_id with
# regular expressions (first capture group), or give a table with the columns
# sample_id, batch, condition (set `design_table` to its path, CSV).
design_table  <- NULL                # e.g. "path/to/design.csv"
batch_regex   <- "^(B[0-9]+)_"       # applied to sample_id
cond_regex    <- "_(ctrl|treated)_"  # applied to sample_id

n_total    <- 1e6                    # cells wanted over all files
suffix     <- "1M"                   # column: sampling_counts_<suffix>
seed       <- 42                     # same seed = same cells
transform  <- FALSE                  # TRUE: write transformed values

stopifnot(dir.exists(fcs_dir), dir.exists(work_dir))
fb_dir <- file.path(work_dir, fb_name)
dir.create(fb_dir, showWarnings = FALSE)

# ---- 1. Audit the FCS files -------------------------------------------------
# Reads the header and the first events of each file: number of events,
# number of parameters, cytometer, dates, and whether the channels agree.
scan <- fb_scan_files(
  dirname = fcs_dir, outfile = file.path(work_dir, "audit_fcs_files.xlsx")
)
cat("Files:", nrow(scan), "\n")
cat("Channels identical in all files:", attr(scan, "is_compliant"), "\n")
tot <- as.numeric(scan$TOT)
print(summary(tot))
cat("Empty or unreadable files:", sum(is.na(tot) | tot <= 0), "\n")
dup <- duplicated(basename(scan$file_fullname))
cat("Duplicated file names:", sum(dup), "\n")
# files with a compensation matrix in their header
has_spill <- vapply(scan$file_fullname, function(f) {
  d <- flowCore::read.FCS(f, which.lines = 1, transformation = FALSE)@description
  is.matrix(d[["SPILL"]]) || is.matrix(d[["$SPILLOVER"]]) ||
    is.matrix(d[["SPILLOVER"]])
}, logical(1))
cat("Files with a compensation matrix:", sum(has_spill), "of", length(has_spill), "\n")
if (!attr(scan, "is_compliant"))
  stop("Fix the files listed above before creating the flowBunch.")

# ---- 2. Create the flowBunch -------------------------------------------------
fb <- fb_initiate(
  project_name = fb_name, project_dir = fb_dir, fcs_dir = fcs_dir,
  cytometer = cytometer, cofactor = cofactor
)
fb_print(fb)
print(head(fb@pheno))
print(fb@panel[, c("fcs_colname", "antigen")])

# ---- 3. Add columns to pheno ---------------------------------------------------
if (!is.null(design_table)) {
  design <- utils::read.csv(design_table, stringsAsFactors = FALSE)
  stopifnot(all(c("sample_id", "batch", "condition") %in% colnames(design)))
  idx <- match(fb@pheno$sample_id, design$sample_id)
  if (anyNA(idx))
    stop("Not in the design table: ",
         paste(head(fb@pheno$sample_id[is.na(idx)]), collapse = ", "))
  batch <- design$batch[idx]
  condition <- design$condition[idx]
} else {
  capture <- function(x, regex) {
    m <- regmatches(x, regexec(regex, x))
    vapply(m, function(v) if (length(v) > 1) v[2] else NA_character_, "")
  }
  batch <- capture(fb@pheno$sample_id, batch_regex)
  condition <- capture(fb@pheno$sample_id, cond_regex)
}
fb <- fb_add_pheno_col(fb, "batch", batch)
fb <- fb_add_pheno_col(fb, "condition", condition)
print(table(batch = fb@pheno$batch, condition = fb@pheno$condition, useNA = "ifany"))
if (anyNA(fb@pheno$batch) || anyNA(fb@pheno$condition))
  stop("Some files have no batch or condition: adjust the regular expressions.")

# the design: balanced? enough files? comparable counts?
print(fb_design_check(fb))

# save, and freeze file_no (the file number used in the exported channels)
fb <- fb_freeze_file_no(fb)
fb_write(fb)

# ---- 4. Sampling counts ------------------------------------------------------------
# Adds the pheno column sampling_counts_<suffix>: how many cells to draw in each
# file. Equal share per batch and condition; a file never gives more than TOT.
fb <- fb_alloc_files(
  fb, N = n_total, n_col = "TOT", batch_col = "batch", cond_col = "condition",
  suffix = suffix, seed = seed, details = TRUE
)
counts_col <- paste0("sampling_counts_", suffix)
cat("Planned cells:", sum(fb@pheno[[counts_col]]), "of", n_total, "\n")
print(aggregate(fb@pheno[[counts_col]],
                list(batch = fb@pheno$batch, condition = fb@pheno$condition), sum))
fb_write(fb)

# ---- 5. Sample, compensate and export with the 4 modes --------------------------------
# The same counts and seed give the same cells whatever the mode; only the
# grouping of the cells in files changes. The returned flowBunch carries the
# dictionary (codes of batch_no, condition_no...), so it is passed on to keep
# the codes identical in all the modes.
export_dir <- file.path(work_dir, "export")
dir.create(export_dir, showWarnings = FALSE)
results <- list()
for (mode in c("all", "batch", "condition", "file")) {
  message("---- mode: ", mode)
  results[[mode]] <- fb_export_fcs(
    fb,
    counts_col = counts_col,
    outdir = file.path(export_dir, mode),
    by = mode,
    batch_col = "batch",
    condition_col = "condition",
    annotate = c("batch", "condition"),
    seed = seed,
    transform = transform,
    astrolabe_dir = file.path(export_dir, "astrolabe"),
    name = fb_name,
    verbose = 1
  )
  fb <- results[[mode]]$fb
}
fb_write(fb)    # keeps file_no and the dictionary

for (mode in names(results)) {
  r <- results[[mode]]
  cat(sprintf("%-10s %2d FCS file(s), %s cells\n", mode, length(r$files),
              format(sum(r$manifest$obtained), big.mark = ",")))
}
print(table(results$all$manifest$compensation))   # applied / no matrix ...
print(results$all$dictionary)
utils::write.csv(results$all$manifest, file.path(export_dir, "manifest.csv"),
                 row.names = FALSE)

# ---- 6. Check the exports -----------------------------------------------------------------
read_cells <- function(files) {
  do.call(rbind, lapply(files, function(f) {
    m <- flowCore::exprs(flowCore::read.FCS(f, transformation = FALSE))
    m[, c("file_no", "cell_no"), drop = FALSE]
  }))
}
key <- function(m) sort(paste(m[, "file_no"], m[, "cell_no"]))
ref <- key(read_cells(results$all$files))
for (mode in setdiff(names(results), "all")) {
  same <- identical(key(read_cells(results[[mode]]$files)), ref)
  cat(sprintf("%-10s same cells as 'all': %s\n", mode, same))
}
# planned == obtained for each file
stopifnot(all(results$all$manifest$planned == results$all$manifest$obtained))
cat("Done. Outputs in", export_dir, "\n")
