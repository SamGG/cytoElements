#' Set options
#'
#' @param item name of the parameter
#' @param value value of the parameter
#'
#' @returns none
#' @export
#'
ce_set_options <- function(
    item,
    value
) {
  l <- list(value)
  names(l) <- paste0("cytoElements.", item)
  options( l )
}

#' Get options
#'
#' @param item name of the parameter
#' @param default default value of the parameter
#'
#' @returns value of the parameter
#' @export
#'
ce_get_option <- function(
    item,
    default = NULL
) {
  if (is.null(default)) {
    getOption(paste0("cytoElements.", item))
  } else {
    getOption(paste0("cytoElements.", item), default = default)
  }
}


# R/zzz.R
# .onLoad <- function(libname, pkgname) {
#   op <- options()
#   op.cytoElements <- list(
#     cytoElements.verbose = TRUE,
#     cytoElements.batch_size = 100,
#     cytoElements.dev_mode = FALSE
#   )
#
#   # Only set the options that aren't already set
#   toset <- !(names(op.cytoElements) %in% names(op))
#   if (any(toset)) options(op.cytoElements[toset])
#
#   invisible()
# }
