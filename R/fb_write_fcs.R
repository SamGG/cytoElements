#' @title fb_write_fcs
#'
#' @description Write the cells loaded in a flowBunch (slot \code{exprs}) back
#'   to FCS files, one per source file. Each file is made from the header of
#'   its source FCS file, with the loaded cells of that file only (rows whose
#'   \code{file_no} is the number of the file). When the flowBunch is
#'   compensated, the values are decompensated with the matrix of the source
#'   file. The files go to the output folder of the flowBunch (slot
#'   \code{output}), named \code{<prefix><file name><suffix>.fcs}. For cells
#'   drawn with a number planned per file, compensated and annotated, see
#'   \code{\link{fb_export_fcs}}.
#'
#' @param fb a flowBunch with loaded cells (see \code{\link{fb_load_cells}}).
#' @param file_ids integers, file descriptors from file_no column in pheno
#'   table. By default, the files that have loaded cells.
#' @param fcs_colnames strings, the channels written. By default the channels
#'   of the panel. The channels \code{file_no} and \code{cell_no} are never
#'   written.
#' @param verbose integer, verbosity level.
#'
#' @return the paths of the files written, invisibly.
#'
#' @importFrom flowCore read.FCS write.FCS
#' @importClassesFrom flowCore flowFrame
#' @importMethodsFrom flowCore exprs exprs<-
#' @importFrom checkmate assertClass assertIntegerish assertString
#' @export

fb_write_fcs <- function(
  fb,
  file_ids,
  fcs_colnames,
  verbose = 1
) {
  assertClass(fb, "flowBunch")
  assertIntegerish(verbose)
  # check arguments
  if (verbose) message("Writing FCS from Bunch")
  if (is.null(fb@exprs) || nrow(fb@exprs) == 0)
    stop("No cells loaded in the flowBunch: use fb_load_cells first.",
         call. = FALSE)
  # set defaults
  if (missing(fcs_colnames)) fcs_colnames <- fb@panel$fcs_colname
  fcs_colnames <- setdiff(fcs_colnames, c("file_no", "cell_no"))
  absent <- setdiff(fcs_colnames, colnames(fb@exprs))
  if (length(absent))
    stop("Channel(s) not in the loaded cells: ",
         paste(absent, collapse = ", "), call. = FALSE)
  # Check outdir
  outdir <- fb_file_path(fb, fb@output$fcs$basen)
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  if (verbose)
    message("output directory is ", outdir)
  # check
  # If no file_no column then create one
  fb <- fb_freeze_file_no(fb)
  # TODO: pheno is not updated to disk
  # TODO: allow file names?
  # TODO: allow duplicated?
  loaded <- unique(fb@exprs$file_no)
  if (missing(file_ids)) {
    file_nos <- fb@pheno$file_no[fb@pheno$file_no %in% loaded]
  } else {
    assertIntegerish(file_ids, lower = 1, upper = max(fb@pheno$file_no))
    matched <- match(file_ids, fb@pheno$file_no)
    if (any(is.na(matched)))
      stop("File ids ", paste(file_ids[is.na(matched)], collapse = ", "),
           " not found!", call. = FALSE)
    file_nos <- file_ids
  }
  written <- character(0)
  # import data
  for (no in file_nos) {
    i <- match(no, fb@pheno$file_no)
    if (verbose > 1)
      message(sprintf("writing FCS %3d/%d", length(written) + 1, length(file_nos)))
    # 1. identify and read the initial FCS file
    file_path <- fb_resolve_fcs(fb, fb@pheno$file_name[i])
    if (is.na(file_path)) {
      warning("File not found: ", fb@pheno$file_name[i])
      next
    }
    # the cells of this file only
    rows <- fb@exprs$file_no == no
    if (!any(rows)) {
      warning("No cells loaded for file ", no, ": ", fb@pheno$file_name[i])
      next
    }
    ff <- do.call("read.FCS", c(file_path, fb@options$read_fcs))
    # keep the channels that were loaded: the header of the file is kept
    absent <- setdiff(fcs_colnames, colnames(ff))
    if (length(absent)) {
      warning(sprintf(
        "skipping file %s as channels %s are not found.",
        basename(fb@pheno$file_name[i]), paste0(absent, collapse = ",")))
      next
    }
    ff <- ff[, fcs_colnames]
    # 2. replace initial exprs by given exprs (without file_no and cell_no)
    exprs(ff) <- as.matrix(fb@exprs[rows, fcs_colnames, drop = FALSE])

    # TODO: check column count and names are the same OR replace only some
    # columns OR write only matched columns

    # 3. decompensate
    if (isTRUE(fb@options$do_compensate)) {
      spillover <- ff_get_compensation(ff)
      if (is.matrix(spillover)) {
        if (all(colnames(spillover) %in% colnames(ff))) {
          ff <- flowCore::decompensate(ff, spillover)
        } else {
          warning(sprintf(
            "file %s is written compensated: channels of its matrix are not written (%s).",
            basename(fb@pheno$file_name[i]),
            paste0(setdiff(colnames(spillover), colnames(ff)), collapse = ",")))
        }
      }
    }
    # 4. write to disk
    # create output file name
    file_name <- basename(fb@pheno$file_name[i])
    file_name <- gsub("\\.fcs$", "", file_name, ignore.case = TRUE)
    file_name <- paste0(fb@output$fcs$prefix, file_name, fb@output$fcs$suffix, ".fcs")
    file_name <- file.path(outdir, file_name)
    # finally write file
    write.FCS(ff, file_name)
    written <- c(written, file_name)
  }
  # colnames(dta)[seq(fcs_colnames)] <- fcs_colnames
  #dta$file = factor(dta$file, labels = basename(files))
  # transform
  # if (isTRUE(fb@options$do_transform)) {
  #   if (is.null(fb@options$transforms))
  #     stop("Please define direct transformations.")
  #   for (j in colnames(dta)) {  # reverse transformation is needed
  #     fun_id <- match(j, names(fb@options$transforms))
  #     if (!is.na(fun_id))
  #       dta[,j] <- (fb@options$transforms[[fun_id]])(dta[,j])
  #   }
  #   fb@options$transformed <- TRUE
  # }
  # update history
  # fb@histo <- c(fb@histo, list(
  #   "read_fcs",
  #   fb@pheno$sample_id[file_nos],
  #   sampling,
  #   n_cells,
  #   seeds,
  #   fcs_colnames
  # ))
  # done
  invisible(written)
}
