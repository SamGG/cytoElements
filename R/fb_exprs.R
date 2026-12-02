#' fb_get_exprs
#'
#' Get the expression data from a flowBunch.
#'
#' @param fb flowBunch.
#' @param ret string .
#' @param transformed logical.
#'
#' @importFrom data.table as.data.table
#' @importFrom checkmate assertClass assertLogical assertString testMultiClass
#' @export

fb_get_exprs <- function(
  fb,
  ret = c("matrix", "data.frame", "data.table"),
  transformed = TRUE
) {
  assertClass(fb, "flowBunch")
  ret <- match.arg(ret)
  assertLogical(transformed)
  if (testMultiClass(fb@exprs, c("matrix", "data.frame"))) {
    if (transformed == fb@options$transformed) {  # already correct
      result <- fb@exprs
    } else if (transformed) {  # transformation is needed
      if (is.null(fb@options$transforms))
        stop("Please define direct transformations.")
      result <- fb@exprs
      for (j in colnames(fb@exprs)) {  # reverse transformation is needed
        fun_id <- match(j, names(fb@options$transforms))
        if (!is.na(fun_id))
          result[, j] <- (fb@options$transforms[[fun_id]])(result[, j])
      }
    } else {
      if (is.null(fb@options$revtransforms))
        stop("Please define reverse transformations.")
      result <- fb@exprs
      for (j in colnames(fb@exprs)) {  # reverse transformation is needed
        fun_id <- match(j, names(fb@options$revtransforms))
        if (!is.na(fun_id))
          result[, j] <- (fb@options$revtransforms[[fun_id]])(result[, j])
      }
    }
  } else {
    if (is.null(fb@exprs))
      message("exprs is null.")
    stop("Transform: exprs must be a matrix.")
  }
  if (ret == "matrix")
    as.matrix(result) else
      if (ret == "data.frame")
        result else
          if (ret == "data.table")
            as.data.table(result) else
              stop("get_exprs: unknoww format to return")
}


#' fb_append_pheno_to_exprs
#'
#' @param fb a flowBunch
#' @param pheno_cols the name of the columns/markers to transfer to expression
#' @param randomize the randomization function
#' @param seed random seed
#'
#' @return a flowBunch
#' @export
#'
#' @examples
#' # None

fb_append_pheno_to_exprs <- function(
    fb,
    pheno_cols,
    randomize = c("none", "asin", "norm"),
    seed = 0
) {
  # TODO: check that columns are not already in the expression aka as markers
  randomize <- match.arg(randomize)
  # append file_no and cell_no to panel
  for (col in c("file_no", "cell_no")) {
    if (col %in% fb@panel$fcs_colname) next
    fb@panel = rbind(fb@panel, NA)
    id <- nrow(fb@panel)
    fb@panel[id, c("fcs_colname", "antigen", "guess_antigen")] = col
  }
  # append specified pheno columns to exprs and panel
  n <- nrow(fb@exprs)
  for (col in pheno_cols) {
    # convert pheno column into factor and assign file_no as a key
    values <- factor(fb@pheno[,col])
    names(values) <- fb@pheno[,"file_no"]  # file_no is converted to chars
    # extract levels of the factor and assign file_no as a key
    levels <- as.numeric(values)
    names(levels) <- names(values)
    # append column to exprs
    alea <- switch(
      randomize,
      none = 0,
      asin = asin(runif(n, -1,1)) / pi * 0.8,
      norm = { alea <- rnorm(n*1.1, sd = 0.17) ; alea[abs(alea) < 0.4][1:n] }
    )
    fb@exprs[col] <- levels[as.character(fb@exprs$file_no)] + alea
    # append column to panel as row
    fb@panel = rbind(fb@panel, NA)
    id = nrow(fb@panel)
    fb@panel[id, c("fcs_colname", "antigen", "guess_antigen")] = col
    # append levels to conversion
    fb@label <- rbind(fb@label, data.frame(
      fcs_colname = col,
      level = seq_along(levels(values)),
      label = levels(values)
    ))
  }
  return(fb)
}
