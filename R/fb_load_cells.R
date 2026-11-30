#' @title fb_load_cells
#'
#' @description Load the cells measurements from FCS files into memory. Sampling
#'   is usually applied.
#'
#' @param fb a flowBunch.
#' @param file_ids integers, file descriptors from file_no column in pheno
#'   table.
#' @param fcs_colnames .
#' @param sampling string, method to sample events from the FCS files: "ceil"
#'   (at most n_cells events per file), "none" (all the events), or "counts"
#'   (exactly the number of events given for each file in the pheno column
#'   counts_col, for instance made by fb_alloc_files; a file with 0 is not
#'   read, and a missing channel or file, or a count above the events of the
#'   file, is an error).
#' @param n_cells integer, number of events to retrieve in each FCS, which
#'   depends on the sampling method.
#' @param seed integer, random seed. The events drawn for a file depend on the
#'   seed and the file_no only, and are the same in fb_load_cells_parallel.
#' @param verbose integer, verbosity level.
#' @param counts_col string, column of pheno holding the number of cells to
#'   draw in each file (sampling = "counts").
#'
#' @details The column cell_no of the result is the row of each event in its
#'   FCS file, whatever the sampling.
#'
#' @importFrom flowCore read.FCS write.FCS
#' @importClassesFrom flowCore flowFrame
#' @importFrom checkmate assertClass assertIntegerish assertString
#' @export

fb_load_cells <- function(
    fb,
    file_ids,
    fcs_colnames,
    sampling = c("ceil", "none", "counts"),
    n_cells = 10000,
    seed,
    verbose = 1,
    counts_col = NULL
) {
  assertClass(fb, "flowBunch")
  assertIntegerish(n_cells, null.ok = TRUE, len = 1, lower = 500)
  assertIntegerish(verbose)
  # check arguments
  sampling <- match.arg(sampling)
  if (sampling == "counts" && is.null(counts_col))
    stop("sampling = \"counts\" needs counts_col.", call. = FALSE)

  if (verbose) message("Loading Bunch")
  # set defaults
  if (missing(fcs_colnames)) fcs_colnames <- fb@panel$fcs_colname
  if (missing(seed)) seed <- sample.int(2^15, 1) else assertIntegerish(seed)
  # check
  # If no file_no column then create one
  fb <- fb_freeze_file_no(fb)
  # TODO: pheno is not updated to disk
  # TODO: allow file names?
  # TODO: allow duplicated?
  if (missing(file_ids)) {
    file_nos <- fb@pheno$file_no
  } else {
    assertIntegerish(file_ids, lower = 1, upper = max(fb@pheno$file_no))
    matched <- match(file_ids, fb@pheno$file_no)
    if (any(is.na(matched)))
      stop("File ids ", file_ids[is.na(matched)], "not found!")
    file_nos <- file_ids
  }
  # a random seed for each file (one per file_no: a file keeps its seed when
  # the rows of pheno are sorted); the session random numbers are not touched
  seeds <- .file_seeds(seed, max(fb@pheno$file_no))
  # the number of cells planned for each row of pheno
  counts <- if (sampling == "counts") .counts_from_pheno(fb, counts_col)
  # import data
  dta = NULL
  for (i in match(file_nos, fb@pheno$file_no)) {
    # a file planned with no cell is not even read
    if (sampling == "counts" && counts[i] == 0) next
    # 1. read file
    if (verbose) message(sprintf("reading FCS %3d/%d", i, length(file_nos)))
    file_path <- fb_resolve_fcs(fb, fb@pheno$file_name[i])
    if (is.na(file_path))
      stop("file not found: ", fb@pheno$file_name[i])
    # ff <- do.call("read.FCS", c(file_path, fb@options$read_fcs))
    ff <- do.call("read.FCS", c(file_path, fb@options$read_fcs))
    chn_idx <- get_channel_idx(fcs_colnames, ff)
    if (any(is.na(chn_idx))) {
      msg <- sprintf(
        "file %s: some channels are not found: %s",
        basename(fb@pheno$file_name[i]),
        paste0(fcs_colnames[is.na(chn_idx)], collapse = ","))
      # planned cells must not be lost silently
      if (sampling == "counts") stop(msg, call. = FALSE)
      warning("skipping ", msg)
      next
    }
    # 2. downsample; cell_no is the row of the event in the FCS file
    cell_idx <- if (sampling == "none") seq_len(nrow(ff)) else .draw_events(
      nrow(ff), if (sampling == "counts") counts[i] else n_cells,
      seeds[fb@pheno$file_no[i]], strict = sampling == "counts",
      what = basename(fb@pheno$file_name[i]))
    if (length(cell_idx) < nrow(ff)) ff <- ff[cell_idx, ]
    # 3. compensate
    if (isTRUE(fb@options$do_compensate)) {
      spillover <- ff_get_compensation(ff)
      if (is.matrix(spillover)) {
        ff <- flowCore::compensate(ff, spillover)
      }
    }
    # 4. reduce to query and append file and cell ids
    xprs <- cbind.data.frame(
      exprs(ff)[, chn_idx],
      file_no = fb@pheno$file_no[i],
      cell_no = cell_idx)
    # 5. append data
    dta = rbind(dta, xprs)
  }
  if (is.null(dta)) stop("No cells were loaded.", call. = FALSE)
  colnames(dta)[seq_along(fcs_colnames)] <- fcs_colnames
  #dta$file = factor(dta$file, labels = basename(files))
  # 6. transform
  if (isTRUE(fb@options$do_transform)) {
    if (is.null(fb@options$transforms))
      stop("Please define direct transformations.")
    for (j in colnames(dta)) {  # reverse transformation is needed
      fun_id <- match(j, names(fb@options$transforms))
      if (!is.na(fun_id))
        dta[,j] <- (fb@options$transforms[[fun_id]])(dta[,j])
    }
    fb@options$transformed <- TRUE
  }
  # 7. data ready
  fb@exprs <- dta
  if (verbose)
    message(sprintf("exprs is %d cells x %d channels", nrow(dta), ncol(dta)))
  # update history
  fb@histo <- c(fb@histo, list(
    "read_fcs",
    fb@pheno$sample_id[match(file_nos, fb@pheno$file_no)],
    sampling,
    n_cells,
    seeds,
    fcs_colnames
  ))
  # done
  fb
}


#' Parse the flowFrame compensation keywords and try to extract a matrix
#'
#' @param ff flowFrame
#'
#' @return matrix or whatever
#' @export
#'
#' @examples
#' # None
ff_get_compensation <- function(ff) {
  spillover <- keyword(ff, "SPILL")[[1]]
  if (is.null(spillover)) {
    spillover <- keyword(ff, "$SPILLOVER")[[1]]
  }
  # if (is.character(spillover)) {
  #   spilloverStr <- strsplit(spillover, ", ")[[1]]
  #   n <- as.numeric(spilloverStr[1])
  #   spillover <- t(
  #     matrix(as.numeric(spilloverStr[(n+2):length(spilloverStr)]),
  #            ncol = n))
  #   colnames(spillover) <- spilloverStr[2:(n+1)]
  # }
  if (is.null(spillover)) {
    warning("No compensation matrix found")
  } else if (!is.matrix(spillover)) {
    warning("Don't know how to convert $SPILLOVER.")
  }
  return(spillover)
}


#' @title fb_load_cells_parallel
#'
#' @description Parallelized loading and downsampling of cell measurements from FCS files
#'   into memory using BiocParallel.
#'
#' @param fb A flowBunch object.
#' @param file_ids Integers, file descriptors corresponding to file_no in pheno table.
#' @param fcs_colnames Character vector of target FCS channel names to load.
#' @param sampling String, method to sample events from FCS files ("ceil",
#'   "none" or "counts", see \code{\link{fb_load_cells}}).
#' @param counts_col String, column of pheno holding the number of cells to draw
#'   in each file (sampling = "counts").
#' @param n_cells Integer, target number of events per FCS file for downsampling.
#' @param seed Integer, master random seed for reproducible sampling across workers.
#' @param BPPARAM A \code{BiocParallelParam} instance defining the parallel back-end
#'   (defaults to \code{BiocParallel::bpparam()}).
#' @param verbose Integer, verbosity level (0 = silent, 1 = informative messages).
#'
#' @importFrom flowCore read.FCS compensate exprs
#' @importFrom BiocParallel bplapply bpparam
#' @importFrom checkmate assertClass assertIntegerish assertString
#' @export
fb_load_cells_parallel <- function(
    fb,
    file_ids,
    fcs_colnames,
    sampling = c("ceil", "none", "counts"),
    n_cells = 10000,
    seed,
    BPPARAM = BiocParallel::bpparam(),
    verbose = 1,
    counts_col = NULL
) {
  assertClass(fb, "flowBunch")
  assertIntegerish(n_cells, null.ok = TRUE, len = 1, lower = 500)
  assertIntegerish(verbose)
  sampling <- match.arg(sampling)
  if (sampling == "counts" && is.null(counts_col))
    stop("sampling = \"counts\" needs counts_col.", call. = FALSE)

  if (verbose) message("Loading Bunch in parallel using ", BiocParallel::bpworkers(BPPARAM), " workers.")

  # Formal accessor defaults and checks
  if (missing(fcs_colnames)) fcs_colnames <- fb@panel$fcs_colname
  if (missing(seed)) seed <- sample.int(2^15, 1) else assertIntegerish(seed)

  # Ensure stable file descriptors
  fb <- fb_freeze_file_no(fb)

  if (missing(file_ids)) {
    file_nos <- fb@pheno$file_no
  } else {
    assertIntegerish(file_ids, lower = 1, upper = max(fb@pheno$file_no))
    matched <- match(file_ids, fb@pheno$file_no)
    if (any(is.na(matched))) {
      stop("File ids ", paste(file_ids[is.na(matched)], collapse = ", "), " not found!")
    }
    file_nos <- file_ids
  }

  # Generate deterministic, worker-independent random seeds per file
  # (one per file_no: a file keeps its seed when the rows of pheno are sorted;
  # the same seeds and draws as the serial loader)
  file_indices <- match(file_nos, fb@pheno$file_no)
  file_seeds <- .file_seeds(seed, max(fb@pheno$file_no))[file_nos]
  # the number of cells to draw in each file
  file_n <- if (sampling == "counts") {
    .counts_from_pheno(fb, counts_col)[file_indices]
  } else {
    rep(n_cells, length(file_indices))
  }

  # Extract parameters needed by worker nodes to avoid transmitting whole 'fb' object
  file_names   <- fb@pheno$file_name[file_indices]
  file_paths   <- fb_resolve_fcs(fb, file_names)
  if (sampling == "counts" && anyNA(file_paths[file_n > 0])) {
    stop("FCS file(s) not found: ",
         paste(utils::head(file_names[is.na(file_paths) & file_n > 0], 5),
               collapse = ", "), call. = FALSE)
  }
  # (with a plan, a missing file that is planned is an error, see above)
  if (sampling != "counts" && anyNA(file_paths)) {
    warning(
      sum(is.na(file_paths)), " FCS file(s) not found, skipped: ",
      paste(utils::head(file_names[is.na(file_paths)], 5), collapse = ", "),
      call. = FALSE
    )
  }
  read_options <- fb@options$read_fcs
  do_comp      <- isTRUE(fb@options$do_compensate)

  # ---------------------------------------------------------------------------
  # PARALLEL FILE PROCESSING VIA BIOCPARALLEL
  # ---------------------------------------------------------------------------
  matrix_list <- BiocParallel::bplapply(
    seq_along(file_indices),
    function(idx) {
      .process_single_fcs_file(
        f_no           = file_nos[idx],
        f_name         = file_names[idx],
        f_path         = file_paths[idx],
        f_seed         = file_seeds[idx],
        fcs_colnames   = fcs_colnames,
        sampling       = sampling,
        n_cells        = file_n[idx],
        read_options   = read_options,
        do_compensate  = do_comp
      )
    },
    BPPARAM = BPPARAM
  )

  # Remove failed or skipped reads (NULLs)
  valid_idx <- !sapply(matrix_list, is.null)
  if (!any(valid_idx)) stop("No FCS files were successfully loaded.")
  matrix_list <- matrix_list[valid_idx]

  # ---------------------------------------------------------------------------
  # EFFICIENT SINGLE-PASS MATRIX BINDING
  # ---------------------------------------------------------------------------
  if (verbose) message("Merging single-cell intensity matrices...")
  dta_mat <- do.call(rbind, matrix_list)

  # Convert to data.frame at final stage for slot assignment compatability
  dta <- as.data.frame(dta_mat)
  colnames(dta)[seq_along(fcs_colnames)] <- fcs_colnames

  # ---------------------------------------------------------------------------
  # VECTORIZED SIGNAL TRANSFORMATION
  # ---------------------------------------------------------------------------
  if (isTRUE(fb@options$do_transform)) {
    if (is.null(fb@options$transforms)) {
      stop("Please define direct transformations.")
    }
    for (j in fcs_colnames) {
      fun_id <- match(j, names(fb@options$transforms))
      if (!is.na(fun_id)) {
        dta[[j]] <- (fb@options$transforms[[fun_id]])(dta[[j]])
      }
    }
    fb@options$transformed <- TRUE
  }

  fb@exprs <- dta
  if (verbose) {
    message(sprintf("exprs is %d cells x %d channels", nrow(dta), ncol(dta)))
  }

  # Update execution history
  fb@histo <- c(fb@histo, list(
    "read_fcs_parallel",
    fb@pheno$sample_id[file_indices],
    sampling,
    n_cells,
    file_seeds,
    fcs_colnames
  ))

  return(fb)
}


#' Isolated worker function to process a single FCS file in parallel
.process_single_fcs_file <- function(
    f_no,
    f_name,
    f_path,
    f_seed,
    fcs_colnames,
    sampling,
    n_cells,
    read_options,
    do_compensate
) {
  # a file planned with no cell is not even read
  if (identical(sampling, "counts") && n_cells == 0) return(NULL)

  # 1. The path was resolved by fb_resolve_fcs(); NA means the file is missing
  if (is.na(f_path)) return(NULL)

  # 2. Read FCS flowFrame
  ff <- do.call(flowCore::read.FCS, c(f_path, read_options))

  chn_idx <- get_channel_idx(fcs_colnames, ff)
  if (any(is.na(chn_idx))) {
    msg <- sprintf(
      "file %s: some channels were not found: %s",
      basename(f_name),
      paste0(fcs_colnames[is.na(chn_idx)], collapse = ",")
    )
    # planned cells must not be lost silently
    if (identical(sampling, "counts")) stop(msg, call. = FALSE)
    warning("Skipping ", msg)
    return(NULL)
  }

  # 3. Downsample before heavy compensation operations. cell_no is the row of
  # the event in the FCS file.
  cell_idx <- if (identical(sampling, "none")) seq_len(nrow(ff)) else
    .draw_events(nrow(ff), n_cells, f_seed,
                 strict = identical(sampling, "counts"), what = basename(f_name))
  if (length(cell_idx) < nrow(ff)) ff <- ff[cell_idx, ]

  # 4. Compensate using S4 accessor keyword evaluation
  if (do_compensate) {
    spillover <- ff_get_compensation(ff) #[cite: 7]
    if (is.matrix(spillover)) {
      ff <- flowCore::compensate(ff, spillover)
    }
  }

  # 5. Extract intensity matrix directly (avoiding data.frame conversion)
  mat <- flowCore::exprs(ff)[, chn_idx, drop = FALSE]

  # Append metadata columns directly as a numeric matrix
  meta_cols <- cbind(file_no = f_no, cell_no = cell_idx)
  res_mat <- cbind(mat, meta_cols)

  return(res_mat)
}
