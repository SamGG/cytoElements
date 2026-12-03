# Helpers shared by the conversions of a flowBunch with cells loaded
# (fb_as_sce, fb_as_fcd): which channels become columns, the intensities of the
# cells, and the sample, condition... of each cell.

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


# TRUE for the scatter channels (FSC, SSC) among names
.fb_is_scatter <- function(
    x
) {
  seq_along(x) %in% which_are_scatter(as.character(x))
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


# ---- cells -----------------------------------------------------------------

# The loaded cells and the pheno table, checked: list(xprs, pheno)
.fb_cells <- function(
    fb
) {
  assertClass(fb, "flowBunch")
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
  list(xprs = xprs, pheno = pheno)
}


# The intensities of the channels: `counts` (not transformed, NULL when they
# cannot be recovered or counts = FALSE) and `exprs` (transformed with the
# transformations of the panel).
.fb_cell_intensities <- function(
    fb,
    cells,
    channels,
    counts = TRUE
) {
  x <- cells$xprs[, channels, drop = FALSE]
  if (!isTRUE(fb@options$transformed)) {
    if (is.null(fb@options$transforms))
      stop("The cells are not transformed and the flowBunch has no ",
           "transformations: run fb_tr_update_from_panel().", call. = FALSE)
    return(list(
      counts = if (counts) x,
      exprs = .fb_apply_funs(x, fb@options$transforms)
    ))
  }
  raw <- NULL
  if (counts) {
    if (is.null(fb@options$revtransforms)) {
      warning("No reverse transformations: the 'counts' assay is not filled.",
              call. = FALSE)
    } else {
      raw <- .fb_apply_funs(x, fb@options$revtransforms)
    }
  }
  list(counts = raw, exprs = x)
}


# The sample, condition... of each cell, as factors in the order of the pheno
# table. Returns list(design, idx (pheno row of each cell), used (pheno rows
# that have cells), ids (cell IDs)).
.fb_cell_design <- function(
    fb,
    cells,
    sample_col,
    condition_col,
    patient_col,
    design_cols
) {
  pheno <- cells$pheno
  xprs <- cells$xprs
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
  ids <- paste(design$sample_id, xprs$cell_no, sep = "_")
  if (anyDuplicated(ids))
    stop("Duplicated cell IDs: cell_no must be unique in a file.", call. = FALSE)
  list(design = design, idx = idx, used = used, ids = ids)
}
