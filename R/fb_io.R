#' @title fb_file_path
#'
#' @description Give the storage path of the given flowBunch. The project dirname
#'   and basename of the flowBunch are concatenated to locate the storage directory of
#'   the flowBunch.
#'
#' @param fb flowBunch
#' @param ... string, folders to append to the path.
#'
#' @importFrom checkmate assertClass assertString assertDirectory
#' @export

fb_file_path <- function(
    fb,
    ...
) {
  assertClass(fb, "flowBunch")
  proj_name <- fb@storage$basen
  proj_dirname <- fb@storage$dirn
  assertString(proj_name)
  assertDirectory(proj_dirname)
  file.path(proj_dirname, proj_name, ...)
}


#' @title fb_file_name
#'
#' @description Build a file name from the given flowBunch within the storage
#'   folder. The format string is used to build the file name.
#'
#' @param fb flowBunch
#' @param s_format string, the format used in a sprintf. It eases to build
#'   standardized file names.
#'
#' @importFrom checkmate assertClass assertString
#' @export

fb_file_name <- function(
    fb,
    s_format = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(s_format, null.ok = TRUE)
  if (is.null(s_format)) return(NULL)
  if (!grepl("%s", s_format, fixed = TRUE))
    s_format <- paste0("%s", s_format)
  proj_name <- fb@storage$basen
  fb_file_path(fb, sprintf(s_format, proj_name))
}


#' @title fb_write_meta
#'
#' @description Write pheno and panel slots to a combined Excel file with two
#'   sheets ("pheno" and "panel").
#'
#' @param fb flowBunch
#' @param file string, output file path.
#' @param backup logical, whether to back up existing file before overwriting.
#'
#' @importFrom writexl write_xlsx
#' @importFrom checkmate assertClass
#' @export

fb_write_meta <- function(
    fb,
    file,
    backup = TRUE
) {
  assertClass(fb, "flowBunch")
  assertString(file)
  assertLogical(backup)
  if (backup && file.exists(file))
    file.rename(file, timetag(file))
  writexl::write_xlsx(list(
    pheno = fb@pheno,
    panel = fb@panel
  ), path = file)
  invisible(file)
}


#' @title fb_write
#'
#' @description Write the given flowBunch as panel, pheno and RData files.
#'
#' @param fb flowBunch
#' @param write_exprs logical, write expressions; default to FALSE.
#'
#' @importFrom checkmate assertClass testNull assertLogical
#' @export

fb_write <- function(
    fb,
    write_exprs = FALSE,
    overwrite = TRUE
) {
  assertClass(fb, "flowBunch")
  assertLogical(write_exprs)
  assertLogical(overwrite)
  proj_dir <- fb_file_path(fb)
  if (testNull(proj_dir))
    return(NULL)
  if (dir.exists(proj_dir) && !overwrite)
    return(invisible())
  if (!dir.exists(proj_dir))
    dir.create(proj_dir)
  fb_write_meta(fb, file = fb_file_name(fb, "%s-meta.xlsx"), backup = TRUE)
  if (!write_exprs)
    fb@exprs <- NULL
  save(fb, file = fb_file_name(fb, "%s-fcsBunch.RData"))
}


#' @title fb_read_meta
#'
#' @description Read pheno and panel sheets from a combined Excel file and
#'   replace in flowBunch.
#'
#' @param fb flowBunch
#' @param file string, path to the combined Excel file.
#'
#' @importFrom readxl read_xlsx excel_sheets
#' @importFrom checkmate assertClass assertString assertFileExists
#' @export

fb_read_meta <- function(
    fb,
    file
) {
  assertClass(fb, "flowBunch")
  if (missing(file))
    file <- fb_file_name(fb, "%s-meta.xlsx")
  assertString(file)
  assertFileExists(file)
  sheets <- readxl::excel_sheets(file)
  if (!"pheno" %in% sheets && !"panel" %in% sheets)
    stop("Excel file must contain 'pheno' and/or 'panel' sheets.")
  if ("pheno" %in% sheets)
    fb@pheno <- as.data.frame(readxl::read_xlsx(file, sheet = "pheno"))
  if ("panel" %in% sheets)
    fb@panel <- as.data.frame(readxl::read_xlsx(file, sheet = "panel"))
  fb
}


#' @title fb_open
#'
#' @description Create a flowBunch from one previously saved to disk. This
#'   function reads the pheno and panel sheets by default. Alternatively, the
#'   RData file could be used instead.
#'
#' @param project_name string, name of the project in which the flowBunch is.
#' @param project_dir string, the directory in which the project resides.
#' @param from, string, either 'phenopanel' or 'rdata'.
#'
#' @return a flowBunch object.
#'
#' @importFrom checkmate assertString assertDirectory
#' @export

fb_open <- function(
    project_name,
    project_dir,
    from = c('phenopanel', 'rdata')
) {
  assertString(project_name)
  assertDirectory(project_dir)
  from <- match.arg(from)
  # Empty init
  my_fb <- flowBunch()
  # Set storage params
  my_fb@storage$basen <- project_name
  my_fb@storage$dirn <- project_dir
  # Pheno/Panel
  if (from == 'phenopanel') {
    # Default FCS location if relative paths in pheno
    my_fb@input$dirn <- fb_file_path(my_fb)
    # TODO: improve strategy for default locations
    # TODO: check FCS exist or guess new location
    # Read from combined file and update
    my_fb <- fb_read_meta(my_fb)
    my_fb <- fb_tr_update_from_panel(my_fb)
  } else if (from == 'rdata') {
    rdata <- fb_file_name(my_fb, "%s-fcsBunch.RData")
    if (!file.exists(rdata)) {
      stop("No fcsBunch at ", dirname(rdata))
    }
    # Return fcsBunch
    tmp_env <- new.env()
    load(rdata, envir = tmp_env)
    get("fb", tmp_env)
  }
  my_fb
}


#' @title fb_reload
#'
#' @description Reload the panel and pheno sheets of the flowBunch.
#'
#' @param fb flowBunch
#'
#' @importFrom checkmate assertClass
#' @export

fb_reload <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  fb <- fb_read_meta(fb)
  fb <- fb_tr_update_from_panel(fb)
  fb
}

#' Copy a flowbunch to another flowbunch
#'
#' @param from flowbunch path
#' @param to flowbunch path
#' @param copy_fcs logicel
#' @param overwrite logical
#' @details
#' the strategy to locate files is from fb_load_cells
#'
#' @importFrom checkmate assertString assert_directory_exists assertLogical
#' @importFrom fs path_real path_rel
#' @export

fb_copy <- function(from, to, copy_fcs = FALSE, overwrite = FALSE) {
  assertString(from)
  assert_directory_exists(from)
  assertLogical(overwrite)
  assertString(to)
  # checkmate::assert_directory_exists(from)
  from_name <- basename(from)
  from_dir <- dirname(from)
  fb <- fb_open(from_name, from_dir)
  to_name <- basename(to)
  to_dir <- dirname(to)
  to_path <- file.path(to_dir, to_name)
  # manage FCS path
  # fs::path_common(fs::path_real(c(file.path(from_dir, from_name),
  # file.path(to_dir, to_name))))
  #
  # when reading from panel/pheno, the current strategy is to set the FCS
  # directory relative to the pheno/panel files absolute location of "to"
  # destination
  # TODO: manage overwrite
  # if (dir.exists(proj_dir) && !overwrite)
  #   return(invisible())
  if (!dir.exists(to_path))
    dir.create(to_path)
  to_fcs_dir_abs <- fs::path_real(to_path)  # require to_path exists on disk
  for (i in 1:nrow(fb@pheno)) {
    file_path <- fb@pheno$file_name[i]
    # same strategy as fb_load_cells
    if (!file.exists(file_path)) {
      file_path <- file.path(fb@input$dirn, fb@pheno$file_name[i])
      if (!file.exists(file_path)) {
        file_path <- file.path(fb@input$dirn, basename(fb@pheno$file_name[i]))
        if (!file.exists(file_path)) {
          stop("file not found: ", fb@pheno$file_name[i])
        }
      }
    }
    # compute relative path from real paths
    fb@pheno$file_name[i] <- fs::path_rel(
      fs::path_real(file_path),  # absolute file location
      to_fcs_dir_abs)  # absolute destination location
  }
  #
  # change location
  fb@storage$basen <- to_name
  fb@storage$dirn <- to_dir
  fb@input$dirn <- fb_file_path(fb)
  # assertLogical(write_exprs)
  fb_write(fb)
}
