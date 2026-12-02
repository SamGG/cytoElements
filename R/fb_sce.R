# Conversion between a flowBunch and a SingleCellExperiment laid out as
# CATALYST::prepData() does: markers in rows, cells in columns, assays
# `counts` and `exprs`, rowData (channel_name, marker_name, marker_class),
# colData (sample_id, condition, patient_id as factors), experiment_info.

# ---- channels -------------------------------------------------------------

# The channels that become the rows of the object: the markers given by the
# user (names of antigens or channels), or a panel column, or the markers
# guessed from the panel. Returns channel, marker (unique names), class.
.fb_select_channels <- function(
    fb,
    markers = NULL,
    marker_col = NULL,
    marker_names = c("antigen", "guess_antigen", "fcs_colname"),
    keep_other = FALSE
) {
  marker_names <- match.arg(marker_names)
  if (!is.null(markers) && !is.null(marker_col))
    stop("Give 'markers' or 'marker_col', not both.", call. = FALSE)
  panel <- as.data.frame(fb@panel)
  if (!"fcs_colname" %in% colnames(panel))
    stop("The panel has no 'fcs_colname' column.", call. = FALSE)
  fcs <- as.character(panel$fcs_colname)
  antigen <- if ("antigen" %in% colnames(panel)) {
    as.character(panel$antigen)
  } else {
    fcs
  }
  antigen[is.na(antigen)] <- fcs[is.na(antigen)]
  # columns of the cells that are not channels
  labels <- fb@label
  tech <- c("file_no", "cell_no", if (
    is.data.frame(labels) && "fcs_colname" %in% colnames(labels)
  ) labels$fcs_colname)
  available <- !is.na(fcs) & fcs %in% colnames(fb@exprs) & !fcs %in% tech

  class <- rep("none", nrow(panel))
  if (!is.null(markers)) {
    markers <- as.character(markers)
    for (m in markers) {
      hit <- which(antigen == m)
      if (length(hit) == 0) hit <- which(fcs == m)
      if (length(hit) != 1)
        stop("Marker '", m, "' ", if (length(hit)) "is ambiguous" else
          "is not in the panel", " (antigen or fcs_colname).", call. = FALSE)
      class[hit] <- "type"
    }
  } else if (!is.null(marker_col)) {
    if (!marker_col %in% colnames(panel))
      stop("The panel has no column '", marker_col, "'.", call. = FALSE)
    v <- tolower(fb_text(panel[[marker_col]]))
    known <- c("type", "state", "none")
    if (any(v %in% known) && all(is.na(v) | v %in% known)) {
      class <- ifelse(is.na(v), "none", v)
    } else {
      class <- ifelse(fb_is_marked(v), "type", "none")
    }
  } else {
    class[which_is_marker(antigen)] <- "type"
  }
  explicit <- !is.null(markers) || !is.null(marker_col)
  bad <- class != "none" & !available
  if (explicit && any(bad))
    stop("Channel(s) not in the loaded cells: ",
         fb_first(fcs[bad], n = 8), call. = FALSE)
  rows <- which(available & (class != "none" | keep_other))
  if (!any(class[rows] != "none"))
    stop("No marker selected.", call. = FALSE)

  # names of the rows: the antigen, else the channel; duplicates are numbered
  src <- if (marker_names %in% colnames(panel)) {
    fb_text(panel[[marker_names]])
  } else {
    fb_text(fcs)
  }
  name <- src[rows]
  name[is.na(name)] <- fcs[rows][is.na(name)]
  dup <- name %in% name[duplicated(name)]
  if (any(dup)) {
    warning("Duplicated marker names are numbered: ",
            fb_first(unique(name[dup]), n = 8), call. = FALSE)
    name[dup] <- paste(name[dup], ave(seq_along(name), name, FUN = seq_along)[dup],
                       sep = ".")
  }
  data.frame(channel = fcs[rows], marker = name, class = class[rows],
             stringsAsFactors = FALSE)
}


# apply a list of functions named by channel to the columns of a data.frame
.fb_apply_funs <- function(
    x,
    funs
) {
  for (j in intersect(colnames(x), names(funs)))
    x[[j]] <- funs[[j]](x[[j]])
  x
}


# a factor whose levels follow the order of the pheno table
.fb_as_factor <- function(
    x
) {
  if (is.factor(x)) return(x)
  x <- fb_text(x)
  factor(x, levels = unique(x[!is.na(x)]))
}


# ---- fb_as_sce -------------------------------------------------------------

#' @title fb_as_sce
#'
#' @description Convert a flowBunch with cells loaded to a
#'   SingleCellExperiment laid out as `CATALYST::prepData()` does, so that the
#'   CATALYST functions can be used on it.
#'
#'   * assays: `counts` (not transformed) and `exprs` (transformed with the
#'     transformations of the panel). When the cells were loaded not
#'     transformed, `counts` is `fb@exprs`; when they were transformed at
#'     loading, `counts` is recovered with the reverse transformations, which is
#'     correct only if the transformations of the panel did not change since the
#'     cells were loaded (the values are those after compensation).
#'   * rows: the markers (see `markers`), named by antigen.
#'   * `rowData`: `channel_name` (FCS column), `marker_name`, `marker_class`
#'     (factor: "type", "state", "none").
#'   * `colData`: `sample_id`, `condition` and `patient_id` (factors, levels in
#'     the order of the pheno table), the `design_cols`, `file_no`, `cell_no`.
#'     The columns are named after the cells, `<sample_id>_<cell_no>`.
#'   * `metadata`: `experiment_info` (one row per sample, with `n_cells`) and
#'     `transform_table` (the transformation of each row).
#'
#' @param fb A flowBunch with cells loaded (`fb_load_cells()`).
#' @param markers Character. The markers to use as rows (antigens or FCS column
#'   names), all of class "type". Exclusive with `marker_col`. Without both, the
#'   markers guessed by `which_is_marker()` are used.
#' @param marker_col Character. A column of the panel that identifies the
#'   markers: either the classes "type", "state" and "none", or a mark (1, TRUE,
#'   yes, x...) on the "type" markers.
#' @param marker_names Which column of the panel names the rows.
#' @param keep_other Logical. Also keep the other channels (scatter, time...) as
#'   rows of class "none".
#' @param sample_col Character. The pheno column that identifies a file (one
#'   sample per file); it becomes `sample_id`.
#' @param condition_col,patient_col Character. The pheno columns that become
#'   `condition` and `patient_id`. `condition_col = NULL` leaves the condition
#'   out; `patient_col` is `sample_col` by default.
#' @param design_cols Character. Other pheno columns to copy as factors (for
#'   instance "batch"). Keep only the columns of the design: every non-numeric
#'   column is listed in `experiment_info`.
#' @param counts Logical. Fill the `counts` assay when it can be recovered.
#'
#' @return A SingleCellExperiment object.
#' @importFrom checkmate assertClass assertFlag assertString assertCharacter
#' @importFrom S4Vectors DataFrame
#' @importFrom SingleCellExperiment SingleCellExperiment
#' @importFrom stats ave
#' @export
#'
#' @examples
#' # sce <- fb_as_sce(fb, markers = c("CD3", "CD4"), design_cols = "batch")
fb_as_sce <- function(
    fb,
    markers = NULL,
    marker_col = NULL,
    marker_names = c("antigen", "guess_antigen", "fcs_colname"),
    keep_other = FALSE,
    sample_col = "sample_id",
    condition_col = "condition",
    patient_col = sample_col,
    design_cols = NULL,
    counts = TRUE
) {
  assertClass(fb, "flowBunch")
  assertString(sample_col)
  assertFlag(keep_other)
  assertFlag(counts)
  if (!is.null(condition_col)) assertString(condition_col)
  if (!is.null(patient_col)) assertString(patient_col)
  if (!is.null(design_cols)) assertCharacter(design_cols, any.missing = FALSE)
  xprs <- fb@exprs
  if (is.null(xprs) || nrow(xprs) == 0)
    stop("No cells in the flowBunch: run fb_load_cells() first.", call. = FALSE)
  xprs <- as.data.frame(xprs)
  if (!all(c("file_no", "cell_no") %in% colnames(xprs)))
    stop("The cells have no file_no / cell_no: load them with fb_load_cells().",
         call. = FALSE)
  pheno <- as.data.frame(fb@pheno)
  if (!"file_no" %in% colnames(pheno))
    stop("The pheno table has no file_no: run fb_freeze_file_no().",
         call. = FALSE)

  # ---- rows ----
  sel <- .fb_select_channels(fb, markers, marker_col, marker_names, keep_other)

  # ---- cells: the sample, condition... of each cell ----
  idx <- match(xprs$file_no, pheno$file_no)
  if (anyNA(idx))
    stop("Some cells have a file_no that is not in the pheno table.",
         call. = FALSE)
  wanted <- c(sample_col, condition_col, patient_col, design_cols)
  absent <- setdiff(wanted, colnames(pheno))
  if (length(absent))
    stop("Column(s) not in the pheno table: ", paste(absent, collapse = ", "),
         if ("condition" %in% absent) " (use condition_col = NULL for none)",
         call. = FALSE)
  sample <- fb_text(pheno[[sample_col]])
  used <- which(pheno$file_no %in% unique(xprs$file_no))
  if (anyNA(sample[used]))
    stop("Files without a value in '", sample_col, "': ",
         fb_first(pheno$file_no[used][is.na(sample[used])]), call. = FALSE)
  if (anyDuplicated(sample[used]))
    stop("'", sample_col, "' must identify one file: duplicated ",
         fb_first(sample[used][duplicated(sample[used])]), call. = FALSE)
  design <- data.frame(
    sample_id = factor(sample[idx], levels = sample[used]),
    row.names = NULL
  )
  add <- function(name, col) {
    if (name %in% colnames(design))
      stop("Column '", name, "' is given twice.", call. = FALSE)
    design[[name]] <<- droplevels(.fb_as_factor(pheno[[col]])[idx])
  }
  if (!is.null(condition_col)) add("condition", condition_col)
  if (!is.null(patient_col)) {
    if (identical(patient_col, sample_col)) {
      design$patient_id <- design$sample_id
    } else {
      add("patient_id", patient_col)
    }
  }
  for (col in design_cols) add(col, col)

  # ---- intensities ----
  x <- xprs[, sel$channel, drop = FALSE]
  if (!isTRUE(fb@options$transformed)) {
    if (is.null(fb@options$transforms))
      stop("The cells are not transformed and the flowBunch has no ",
           "transformations: run fb_tr_update_from_panel().", call. = FALSE)
    counts_df <- x
    exprs_df <- .fb_apply_funs(x, fb@options$transforms)
  } else {
    exprs_df <- x
    counts_df <- NULL
    if (counts) {
      if (is.null(fb@options$revtransforms)) {
        warning("No reverse transformations: the 'counts' assay is not filled.",
                call. = FALSE)
      } else {
        counts_df <- .fb_apply_funs(x, fb@options$revtransforms)
      }
    }
  }
  ids <- paste(design$sample_id, xprs$cell_no, sep = "_")
  if (anyDuplicated(ids))
    stop("Duplicated cell IDs: cell_no must be unique in a file.", call. = FALSE)
  as_assay <- function(d) {
    m <- t(as.matrix(d))
    dimnames(m) <- list(sel$marker, ids)
    m
  }
  assays <- list()
  if (counts && !is.null(counts_df)) assays$counts <- as_assay(counts_df)
  assays$exprs <- as_assay(exprs_df)

  # ---- annotation ----
  row_df <- DataFrame(
    channel_name = sel$channel, marker_name = sel$marker,
    marker_class = factor(sel$class, levels = c("type", "state", "none")),
    row.names = sel$marker
  )
  col_df <- DataFrame(
    design, file_no = xprs$file_no, cell_no = xprs$cell_no,
    row.names = ids, check.names = FALSE
  )
  ei <- design[match(levels(design$sample_id), design$sample_id), , drop = FALSE]
  ei$n_cells <- as.integer(table(design$sample_id)[levels(design$sample_id)])
  rownames(ei) <- NULL
  tr <- fb_tr_get_table(fb, markers_only = FALSE)
  tr <- tr[match(sel$channel, tr$channel), , drop = FALSE]
  rownames(tr) <- NULL

  SingleCellExperiment(
    assays = assays, colData = col_df, rowData = row_df,
    metadata = list(
      experiment_info = ei, transform_table = tr,
      flowBunch = list(name = fb@storage$basen,
                       cells_transformed = isTRUE(fb@options$transformed))
    )
  )
}


# ---- sce_as_fb -------------------------------------------------------------

#' @title sce_as_fb
#'
#' @description Convert a SingleCellExperiment (for instance one made by
#'   `fb_as_sce()` and analysed with CATALYST) back to a flowBunch: the cells
#'   of one assay become `@exprs`.
#'
#'   With `fb`, the pheno table, the panel and the options of that flowBunch
#'   are kept, and only the cells are replaced (`file_no` of the cells must be
#'   in its pheno table). Without, a pheno table with one row per sample and a
#'   panel are made from the `colData` and the `rowData`.
#'
#' @param sce a SingleCellExperiment.
#' @param fb a flowBunch (if NULL, a new one is created).
#' @param assay_name string, name of the assay to extract. The cells are
#'   flagged as transformed unless it is "counts".
#' @param sample_id_col string, name of the sample_id column in colData.
#' @param cell_no_col string, name of the cell_no column in colData; the
#'   position in the sample when absent.
#'
#' @return A flowBunch.
#' @importFrom checkmate assertClass assertString
#' @importFrom stats ave
#' @export
#'
#' @examples
#' # fb <- sce_as_fb(sce, fb)
sce_as_fb <- function(
    sce,
    fb = NULL,
    assay_name = "exprs",
    sample_id_col = "sample_id",
    cell_no_col = "cell_no"
) {
  assertClass(sce, "SingleCellExperiment")
  assertString(assay_name)
  if (!assay_name %in% SummarizedExperiment::assayNames(sce))
    stop("No assay '", assay_name, "' in the object.", call. = FALSE)
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  if (!sample_id_col %in% colnames(cd))
    stop("Cannot find '", sample_id_col, "' in colData.", call. = FALSE)
  sample <- as.character(cd[[sample_id_col]])
  sample_levels <- if (is.factor(cd[[sample_id_col]])) {
    levels(droplevels(cd[[sample_id_col]]))
  } else {
    unique(sample)
  }

  # ---- cells ----
  channels <- if ("channel_name" %in% colnames(rd)) {
    as.character(rd$channel_name)
  } else {
    rownames(sce)
  }
  cells <- as.data.frame(t(SummarizedExperiment::assay(sce, assay_name)),
                         stringsAsFactors = FALSE)
  colnames(cells) <- channels
  rownames(cells) <- NULL
  cell_no <- if (cell_no_col %in% colnames(cd)) {
    as.integer(cd[[cell_no_col]])
  } else {
    ave(seq_along(sample), sample, FUN = seq_along)
  }

  if (is.null(fb)) fb <- flowBunch()
  if (nrow(as.data.frame(fb@pheno)) == 0) {
    # pheno: one row per sample, with the columns that are constant in a sample
    first <- match(sample_levels, sample)
    keep <- setdiff(colnames(cd), c(cell_no_col, "file_no", sample_id_col))
    constant <- vapply(keep, function(col) {
      v <- as.character(cd[[col]])
      all(ave(v, sample, FUN = function(z) length(unique(z))) == "1")
    }, logical(1))
    pheno <- data.frame(
      file_no = seq_along(sample_levels), file_name = paste0(sample_levels, ".fcs"),
      row.names = NULL, stringsAsFactors = FALSE
    )
    pheno[[sample_id_col]] <- sample_levels
    for (col in keep[constant])
      pheno[[col]] <- as.character(cd[[col]])[first]
    fb@pheno <- pheno
    file_no <- match(sample, sample_levels)
    mk <- if ("marker_name" %in% colnames(rd)) {
      as.character(rd$marker_name)
    } else {
      rownames(sce)
    }
    panel <- data.frame(fcs_colname = channels, antigen = mk,
                        stringsAsFactors = FALSE)
    if ("marker_class" %in% colnames(rd))
      panel$marker_class <- as.character(rd$marker_class)
    fb@panel <- panel
  } else {
    pheno <- as.data.frame(fb@pheno)
    file_no <- if ("file_no" %in% colnames(cd)) {
      as.integer(cd$file_no)
    } else if (sample_id_col %in% colnames(pheno)) {
      pheno$file_no[match(sample, as.character(pheno[[sample_id_col]]))]
    } else {
      stop("Cannot match the cells to the files of the flowBunch.",
           call. = FALSE)
    }
    if (anyNA(file_no) || !all(file_no %in% pheno$file_no))
      stop("Some cells have a file_no that is not in the pheno table.",
           call. = FALSE)
  }
  cells$file_no <- file_no
  cells$cell_no <- cell_no
  fb@exprs <- cells
  fb@options$transformed <- assay_name != "counts"
  fb@histo <- c(fb@histo, list(paste0(
    Sys.time(), " Cells taken from a SingleCellExperiment (assay ", assay_name, ")"
  )))
  fb
}
