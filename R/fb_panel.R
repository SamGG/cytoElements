#' @title fb_read_panel
#'
#' @description Read panel sheet from the combined meta Excel file and
#'   replace in flowBunch.
#'
#' @param fb flowBunch
#' @param file string, path to the combined meta Excel file.
#'
#' @importFrom readxl read_xlsx
#' @importFrom checkmate assertClass assertString assertFileExists testClass
#' @export

fb_read_panel <- function(
  fb,
  file
) {
  assertClass(fb, "flowBunch")
  if (missing(file))
    file <- fb_file_name(fb, "%s-meta.xlsx")
  assertString(file)
  assertFileExists(file)
  panels <- readxl::read_xlsx(file, sheet = "panel")
  panel <- as.data.frame(panels)
  if (testClass(panel, "data.frame")) {
    # TODO: check that it is a panel file
  }
  fb@panel <- panel
  fb
}


#' @title fb_write_panel
#'
#' @description Write panel slot to the combined meta Excel file on disk.
#'
#' @param fb flowBunch
#'
#' @importFrom writexl write_xlsx
#' @importFrom checkmate assertClass assertPathForOutput
#' @export

fb_write_panel <- function(
  fb
) {
  assertClass(fb, "flowBunch")
  file <- fb_file_name(fb, "%s-meta.xlsx")
  fb_write_meta(fb, file, backup = TRUE)
  invisible(file)
}


#' @title fb_check_panel
#'
#' @description Carry out sanity checks on the panel slot.
#'
#' @param fb flowBunch
#'
#' @importFrom checkmate assertClass
#' @export

fb_check_panel <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  panel <- fb@panel

  errors <- list()
  # check required columns
  required_cols <- c(
    "fcs_colname", "antigen",
    "transf_method", "transf_params")
  unmatched <- is.na(match(required_cols, colnames(panel)))
  if (any(unmatched))
    errors <- c(errors, paste0(
      "Panel must have columns called '",
      paste0(required_cols[unmatched], collapse = "', '"), "'"))
  # done
  errors
}


#' @title fb_assert_panel
#'
#' @description Carry out sanity checks on the panel slot and throws errors.
#'
#' @param fb flowBunch
#'
#' @export

fb_assert_panel <- function(
    fb
) {
  errors <- fb_check_panel(fb)
  if (length(errors)) {
    stop(errors)
  }
  invisible(fb)
}
