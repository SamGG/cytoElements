#' @title fb_initiate
#'
#' @description Create a flowBunch by scanning the FCS files of a folder. The
#'   data measured on the cells are not loaded. Nothing is written: use
#'   \code{\link{fb_write}} to save the flowBunch (panel and phenotype of the
#'   FCS files) in its folder.
#'
#' @param project_name string, name of the flowBunch, a short name for the
#'   current process. It is the prefix of the files written by
#'   \code{\link{fb_write}}.
#' @param project_dir string, the existing folder in which the flowBunch is
#'   written. It can be NULL for a flowBunch that is not going to be saved.
#' @param fcs_dir string, the directory where all FCS files could be found.
#' @param pattern string, the pattern to identify FCS files.
#' @param cytometer string, either "mass", "flow" or "spectral". This defines
#'   the default cofactor for transforming channels. Use "transformed" when the
#'   values of the FCS files are already transformed: no transformation is
#'   applied.
#' @param cofactor numeric, the cofactor used as default value for the asinh
#'   tranformation. If NA, the default value from the cytometer will be used.
#'
#' @return a flowBunch object.
#'
#' @importFrom checkmate assertDirectoryExists
#' @export

fb_initiate <- function(
    project_name,
    project_dir = NULL,
    fcs_dir,
    pattern = "\\.fcs$",
    cytometer = c("mass", "flow", "spectral", "transformed"),
    cofactor = NA
) {
  assertDirectoryExists(fcs_dir)
  if (!is.null(project_dir))
    assertDirectoryExists(project_dir)
  cytometer <- match.arg(cytometer)
  # Empty init
  my_fb <- flowBunch()
  # Set storage params
  my_fb@storage$basen <- project_name
  my_fb@storage$dirn <- project_dir
  # Scan FCS files
  my_fb <- fb_init_from_files(
    my_fb, dirname = fcs_dir, pattern = pattern, verbose = 1)
  if (is.null(my_fb))
    stop("Initialization aborted: the FCS files of ", fcs_dir,
         " are not homogeneous (they must share the same channels), ",
         "see the messages above.", call. = FALSE)
  # info
  fb_print(my_fb)
  # set direct and reverse transformations
  method <- if (cytometer == "transformed") "none" else "asinh"
  if (is.na(cofactor) || !is.numeric(cofactor)) {
    cofactor <- switch (cytometer,
                        mass = 5,
                        flow = 500,
                        spectral = 6000,
                        transformed = NA
    )
  }
  my_fb <- fb_tr_set_params(
    my_fb, transf_method = method, transf_params = cofactor)

  my_fb
}


#' @title fb_init_from_files
#'
#' @description Initialize a flowBunch from a set of files, checking their
#'   parameters and channels. Based on fb_scan_files function, similar to
#'   read.flowSet function.
#'
#' @param fb flowBunch
#' @param files strings, the vector of file names. NULL by default, which leads
#'   to load all FCS files in the given dirname.
#' @param dirname string, the unique dirname where the files are located.
#' @param pattern string.
#' @param which.lines integer, the events to load for the quick scan.
#' @param channel_alias strings, see read.flowSet
#' @param ... parameters passed to read.flowSet
#' @param verbose integer, level of verbosity
#'
#' @importFrom stats quantile
#' @importFrom checkmate assertClass assertLogical assertIntegerish
#' @export

fb_init_from_files <- function(
  fb,
  files = NULL,
  dirname = ".",
  pattern = NULL,
  which.lines = 1:50,
  channel_alias = NULL,
  ...,
  verbose = 0
) {
  assertClass(fb, "flowBunch")
  assertIntegerish(verbose, lower = 0, len = 1)
  # TODO: manage options overlap with ...
  # clear expressions
  fb@exprs <- NULL
  # read all FCS files through read.flowSet which does consistency checks
  if (verbose) message("Scanning a bunch of FCS files...")
  fscan <- do.call(
    "fb_scan_files",
    c(list(
      files = files, dirname = dirname, pattern = pattern,
      outfile = NULL,
      which.lines = which.lines, channel_alias = channel_alias),
      fb@options$read_fcs,
      ...
    )
  )
  # return
  if (attr(fscan, "is_compliant") == FALSE) {
    message("Initialization aborted: files are not homogeneous.")
    return(NULL)
  }
  if (verbose) message("Preparing panel and pheno")
  # create panel
  panel <- data.frame(
    fcs_colname = as.character(fscan[1,grep("^P\\d+N", colnames(fscan))]),
    # antigen = as.character(fscan[1,grep("^P\\d+S", colnames(fscan))]),
    antigen = unname(unlist(fscan[1,grep("^P\\d+S", colnames(fscan))])),
    guess_antigen = NA,
    comment = ""
  )
  idx <- is.na(panel$antigen)
  panel[idx, "antigen"] <- panel[idx, "fcs_colname"]
  panel$guess_antigen <- guess_antigen(panel$antigen)
  fb@panel <- panel
  # create pheno/metadata
  pheno <- data.frame(
    file_name = fb_slash(as.character(fscan[, "file_fullname"])),
    sample_id = NA,
    fscan[, c("TOT", "PAR", "DATE", "BTIM", "ETIM")],
    stringsAsFactors = FALSE
  )
  sample_id <- basename(pheno$file_name)
  sample_id <- gsub("\\.fcs$", "", sample_id, ignore.case = TRUE)
  pheno$sample_id <- sample_id
  pheno$TOT <- as.integer(pheno$TOT)
  pheno$PAR <- as.integer(pheno$PAR)
  fb@pheno <- pheno
  # store input
  fb@input$files <- files
  fb@input$dirn <- fb_slash(dirname)
  fb@input$pattern <- pattern
  # the cytometer model ($CYT), when all the files share one
  fb@input$cytometer_model <- .single_cytometer(
    if ("CYT" %in% colnames(fscan)) fscan[, "CYT"] else NA_character_)
  # return
  message("Initialization done.")
  if (verbose) {
    message(sprintf("flowBunch initialized from %d FCS files", nrow(pheno)))
    message(sprintf("FCS files directory: %s", paste(unique(dirname(pheno$file_name)), collapse = ',')))
    message(sprintf("Channels/columns: %d", nrow(panel)))
    message(sprintf("Cells/rows: %d  (%s)", sum(pheno$TOT), paste(quantile(pheno$TOT), collapse = "/")))
  }
  fb
}


# The cytometer model shared by all the FCS files ($CYT), or NA when they have
# none or several (a message names them, with their numbers of files)
.single_cytometer <- function(
    cyt
) {
  cyt <- trimws(as.character(cyt))
  cyt[!is.na(cyt) & !nzchar(cyt)] <- NA_character_
  models <- unique(cyt[!is.na(cyt)])
  if (length(models) == 1 && !anyNA(cyt)) return(models)
  if (length(models)) {
    counts <- table(ifelse(is.na(cyt), "(none)", cyt))
    message("FCS files of several cytometers: ",
            paste(sprintf("%s (%d file%s)", names(counts), as.integer(counts),
                          ifelse(counts > 1, "s", "")), collapse = ", "),
            ". No cytometer model is recorded.")
  }
  NA_character_
}


#' @title fb_cytometer_model
#'
#' @description The cytometer model of the FCS files of a flowBunch (keyword
#'   $CYT), recorded by \code{\link{fb_init_from_files}} when all the files
#'   share one.
#'
#' @param fb flowBunch
#'
#' @return a string, or NA when the files have none or several (or when the
#'   flowBunch was created before it was recorded, or from a CSV file).
#'
#' @importFrom checkmate assertClass
#' @export
fb_cytometer_model <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  model <- fb@input$cytometer_model
  if (length(model) != 1 || is.na(model) || !nzchar(model)) NA_character_ else
    as.character(model)
}
