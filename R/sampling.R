#' Sample indices according to the given rates per cluster
#'
#' Sample indices according to the given rates per cluster.
#'
#' The function \code{sample_rate} aims to equilibrate the size of various in order to get a better
#' picture of the clusters.
#'
#' @name sample_rate
#'
#' @param n a positive number, the total number of items to return.
#' @param rates a vector of integers or floats to specify the relative amount of each class to
#'   return.
#' @param cluster a vector of integers (from 1:k) indicating the cluster to which each point is
#'   allocated. Factors and characters are also accepted.
#' @param randomized a boolean specifying if the returned indices should randomized. TRUE by
#'   default.
#'
#' @return A list of two elements of the same length. The first holds the indices of the data
#'   points. The second holds the cluster of the data points.
#'
#' @author S. Granjeaud
#'
#' @examples
#' data("iris")
#' set.seed(0)
#' res <- sample_rate(nrow(iris), c(20,20,40), iris[,5], randomized = FALSE)
#' str(res)
#' heatmap(as.matrix(iris[res$idx, -5]), Rowv = NA, Colv = NA, scale = "none",
#'         RowSideColors = c("Red", "Green2", "Blue2")[factor(res$cluster)],
#'         col = colorRampPalette(c("Blue2", "Grey90", "Red2"))(32))
#' set.seed(0)
#' res <- sample_rate(nrow(iris), c(20,20,40), iris[,5])
#' heatmap(as.matrix(iris[res$idx, -5]), Rowv = TRUE, Colv = NA, scale = "none",
#'         RowSideColors = c("Red", "Green2", "Blue2")[factor(res$cluster)],
#'         col = colorRampPalette(c("Blue2", "Grey90", "Red2"))(32))
#'
#' @export
sample_rate <- function(n, rates, cluster, randomized = TRUE) {
  # Verify and adjust arguments
  if (missing(n))
    n <- length(cluster)
  counts <- table(cluster)
  labels <- names(counts)
  counts <- as.numeric(counts)
  if (length(rates) == 1)
    rates <- rep(1, length(counts))
  if (length(counts) != length(rates))
    stop("There must be the same number of rates and cluster classes.")
  # Compute counts and adjust the highest count to match the required total
  new_counts <- round(n * rates / sum(rates))
  new_n <- sum(new_counts)
  if (new_n != n) {
    ii <- which.max(new_counts)
    new_counts[ii] <- new_counts[ii] - new_n + n
  }
  # Sample each class
  new_idx <- new_cluster <- NULL
  for (i in seq(rates)) {
    idx <- sample.int(counts[i], new_counts[i], replace = counts[i] < new_counts[i])
    new_idx <- c(new_idx, which(cluster == labels[i])[idx])
    new_cluster <- c(new_cluster, rep(labels[i], new_counts[i]))
  }
  if (randomized) {
    ii <- sample.int(n, replace = FALSE)
    new_idx <- new_idx[ii]
    new_cluster <- new_cluster[ii]
  }
  # Returns
  list(idx = new_idx, cluster = new_cluster)
}

