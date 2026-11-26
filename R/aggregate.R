#' Aggregate matrix
#'
#' Aggregate matrix
#'
#' @param mat numeric matrix of the values to be plotted.
#' @param cluster a vector of integers (from 1:k) indicating the cluster to which each point is
#'   allocated. Factors and characters are also accepted.
#' @param fun function to each matrix.
#'
#' @examples
#' data("iris")
#' agg_cluster(iris[,-5], iris[,5], "median")
#' agg_cluster(iris[,-5], iris[,5], "cov")
#'
#' @export
#' @importFrom stats aggregate median sd mad cov
# TODO: add a cluster name argument
agg_cluster <- function(
  mat,
  cluster,
  fun = c("mean", "median", "sd", "mad", "cov", "dim")
) {
  fun <- match.arg(fun)
  by_cluster <- list(cluster)
  agg <- switch(
    fun,
    mean   = aggregate(mat, by = by_cluster, mean, na.rm = TRUE),
    median = aggregate(mat, by = by_cluster, median, na.rm = TRUE),
    sd     = aggregate(mat, by = by_cluster, sd, na.rm = TRUE),
    mad    = aggregate(mat, by = by_cluster, mad, na.rm = TRUE),
    cov    = t(sapply(by(mat, by_cluster, function(x) stats::cov(x, use = "compl")), c))
  )
  if (fun != "cov") {
    rownames(agg) <- agg[,1]
    agg[,-1]
  } else {
    agg
  }
}
