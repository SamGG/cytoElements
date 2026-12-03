# Conversion of a flowBunch into a cyCONDOR flow cytometry dataframe (fcd), the
# object returned by cyCONDOR::prep_fcd():
#   fcd$expr$orig            cells x markers, transformed, rownames = cell IDs
#   fcd$anno$cell_anno       per-cell annotation, same rownames, `expfcs_filename`
#                            (factor), `sample_ID`, `group`...
#   fcd$extras$prep_param    provenance of the import
#   class "flow_cytometry_dataframe"
# The channels and the annotation of the cells are selected as in fb_as_sce
# (see fb_cells.R).

#' @title fb_as_fcd
#'
#' @description Convert a flowBunch with cells loaded to a cyCONDOR
#'   (`cyCONDOR::prep_fcd()`) flow cytometry dataframe, so that the cyCONDOR
#'   analysis and visualisation functions can be used on it. The cyCONDOR
#'   package is not needed to make the object.
#'
#'   * `expr$orig`: the intensities transformed with the transformations of the
#'     panel, one column per marker (named by antigen), one row per cell. The
#'     row names are the cell IDs, `<sample_id>_<cell_no>`, where `cell_no` is
#'     the position of the event in its FCS file.
#'   * `anno$cell_anno`: `expfcs_filename` (factor, the file names in the order of
#'     the pheno table), `sample_ID` (the sample, as cyCONDOR names it),
#'     `condition` and `group` (the same values: `group` is the name used by the
#'     cyCONDOR plots), `patient_id` when `patient_col` is given, the
#'     `design_cols`, `file_no` and `cell_no`.
#'   * `extras$prep_param`: the fields of `prep_fcd()`, plus the transformation
#'     table, the channel map and the history of the flowBunch.
#'
#' @param fb A flowBunch with cells loaded (`fb_load_cells()`).
#' @param markers,marker_col,marker_names Which channels are the markers and
#'   how they are named, as in [fb_as_sce()]. Channels given in `markers` are
#'   kept whatever `scatter` says.
#' @param scatter What to do with the scatter channels (FSC, SSC) when they are
#'   not selected as markers: "drop" (default: not in the object, as they
#'   dominate a PCA), "keep" (as they are in the cells), or "scale" (the
#'   channels without transformation are linearly rescaled to the range of the
#'   transformed markers).
#' @param sample_col Character. The pheno column that identifies a file (one
#'   sample per file); it becomes `sample_ID`.
#' @param condition_col Character. The pheno column that becomes `condition`
#'   and `group`; `NULL` for none.
#' @param patient_col Character. A pheno column that becomes `patient_id`;
#'   `NULL` (default) for none.
#' @param design_cols Character. Other pheno columns to copy as factors (for
#'   instance "batch").
#' @param verbose Logical. Report the size of the object.
#'
#' @return An object of class "flow_cytometry_dataframe".
#' @importFrom checkmate assertClass assertFlag assertString assertCharacter
#' @importFrom stats quantile
#' @export
#'
#' @examples
#' # fcd <- fb_as_fcd(fb, markers = c("CD3", "CD4"), design_cols = "batch")
fb_as_fcd <- function(
    fb,
    markers = NULL,
    marker_col = NULL,
    marker_names = c("antigen", "guess_antigen", "fcs_colname"),
    scatter = c("drop", "keep", "scale"),
    sample_col = "sample_id",
    condition_col = "condition",
    patient_col = NULL,
    design_cols = NULL,
    verbose = TRUE
) {
  assertClass(fb, "flowBunch")
  assertString(sample_col)
  assertFlag(verbose)
  if (!is.null(condition_col)) assertString(condition_col)
  if (!is.null(patient_col)) assertString(patient_col)
  if (!is.null(design_cols)) assertCharacter(design_cols, any.missing = FALSE)
  marker_names <- match.arg(marker_names)
  scatter <- match.arg(scatter)
  cells <- .fb_cells(fb)

  # ---- channels ----
  sel <- .fb_select_channels(fb, markers, marker_col, marker_names,
                             keep_other = scatter != "drop")
  is_scatter <- .fb_is_scatter(sel$channel) | .fb_is_scatter(sel$marker)
  if (scatter != "drop") {
    # the other channels (time...) are not wanted: only the scatter ones
    keep <- sel$class != "none" | is_scatter
    sel <- sel[keep, , drop = FALSE]
    is_scatter <- is_scatter[keep]
  }
  tr <- fb_tr_get_table(fb, markers_only = FALSE)
  tr <- tr[match(sel$channel, tr$channel), , drop = FALSE]
  method <- tr$method
  method[is.na(method)] <- "none"
  rownames(tr) <- NULL
  linear <- method == "none"

  # ---- intensities ----
  expr <- .fb_cell_intensities(fb, cells, sel$channel, counts = FALSE)$exprs
  scale_ch <- sel$channel[is_scatter & linear]
  if (scatter == "scale" && length(scale_ch)) {
    ref <- unlist(expr[, setdiff(sel$channel, scale_ch), drop = FALSE],
                  use.names = FALSE)
    if (length(ref) > 1e5)       # a regular subset: the random numbers are kept
      ref <- ref[unique(round(seq(1, length(ref), length.out = 1e5)))]
    hi <- if (length(ref)) unname(quantile(ref, 0.995, na.rm = TRUE)) else 1
    for (ch in scale_ch) {
      q <- quantile(expr[[ch]], c(0.005, 0.995), na.rm = TRUE)
      expr[[ch]] <- (expr[[ch]] - q[[1]]) / max(q[[2]] - q[[1]], .Machine$double.eps) * hi
    }
  }
  other_linear <- sel$channel[sel$class != "none" & linear & !is_scatter]
  if (length(other_linear))
    warning("Channel(s) kept on a linear scale (no transformation in the panel): ",
            fb_first(other_linear, n = 8),
            ". Set one with fb_tr_set_table() before converting.", call. = FALSE)
  colnames(expr) <- sel$marker

  # ---- per-cell annotation ----
  des <- .fb_cell_design(fb, cells, sample_col, condition_col, patient_col,
                         design_cols)
  d <- des$design
  fname <- basename(as.character(cells$pheno$file_name))
  if (anyNA(fname[des$used]))
    stop("Files without a file_name in the pheno table.", call. = FALSE)
  if (anyDuplicated(fname[des$used]))
    stop("Files with the same name in different folders: ",
         fb_first(fname[des$used][duplicated(fname[des$used])]),
         ". cyCONDOR identifies a file by its name.", call. = FALSE)
  anno <- data.frame(
    expfcs_filename = factor(fname[des$idx], levels = fname[des$used]),
    sample_ID = d$sample_id, row.names = NULL
  )
  if ("condition" %in% colnames(d)) {
    anno$condition <- d$condition
    anno$group <- d$condition
  }
  rest <- setdiff(colnames(d), c("sample_id", "condition"))
  for (col in rest) anno[[col]] <- d[[col]]
  anno$file_no <- cells$xprs$file_no
  anno$cell_no <- cells$xprs$cell_no
  if (anyDuplicated(colnames(anno)))
    stop("Annotation column(s) given twice: ",
         fb_first(colnames(anno)[duplicated(colnames(anno))]), call. = FALSE)
  clash <- intersect(colnames(anno), colnames(expr))
  if (length(clash))
    stop("Annotation and marker names collide: ",
         paste(clash, collapse = ", "), call. = FALSE)
  rownames(expr) <- des$ids
  rownames(anno) <- des$ids
  stopifnot(identical(rownames(expr), rownames(anno)))

  # ---- provenance ----
  load <- .fb_last_load(fb@histo)
  dirs <- unique(dirname(as.character(cells$pheno$file_name[des$used])))
  safe_version <- function(pkg) {
    tryCatch(as.character(utils::packageVersion(pkg)),
             error = function(e) NA_character_)
  }
  fcd <- list(
    expr = list(orig = expr),
    anno = list(cell_anno = anno),
    extras = list(prep_param = list(
      prep_function = "fb_as_fcd",
      data_path = if (length(dirs) == 1) dirs else NA_character_,
      max_cell = load$n_cells,
      anno_table = NA_character_,
      filename_col = "expfcs_filename",
      transformation = "flowBunch panel",
      remove_param = setdiff(as.character(fb@panel$fcs_colname), sel$channel),
      seed = NA_integer_,
      sampling = load$sampling,
      file_seeds = load$seeds,
      transform_table = tr,
      channel_map = data.frame(fcs_colname = sel$channel, marker = sel$marker,
                               stringsAsFactors = FALSE),
      scatter = scatter,
      compensate_option = isTRUE(fb@options$do_compensate),
      flowBunch = if (is.null(fb@storage$basen)) NA_character_ else fb@storage$basen,
      flowBunch_histo = fb@histo,
      version = safe_version("cyCONDOR"),
      cytoElements = safe_version("cytoElements")
    ))
  )
  class(fcd) <- "flow_cytometry_dataframe"
  if (verbose)
    message(sprintf("fcd: %d cells x %d markers from %d files (scatter: %s).",
                    nrow(expr), ncol(expr), length(des$used), scatter))
  fcd
}


# The sampling arguments of the last fb_load_cells*() call, read from the
# history, where they are stored as consecutive elements: the tag, the sample
# ids, the sampling, the number of cells, the seeds and the columns.
.fb_last_load <- function(
    histo
) {
  none <- list(sampling = NA_character_, n_cells = NA_real_, seeds = NA_real_)
  tags <- vapply(histo, function(h) {
    is.character(h) && length(h) == 1 && h %in% c("read_fcs", "read_fcs_parallel")
  }, logical(1))
  if (!any(tags)) return(none)
  k <- max(which(tags))
  get <- function(i, default) {
    if (k + i <= length(histo) && !is.null(histo[[k + i]])) histo[[k + i]] else default
  }
  list(sampling = get(2, none$sampling), n_cells = get(3, none$n_cells),
       seeds = get(4, none$seeds))
}
