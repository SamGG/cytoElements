#' Sample indices according to the given rates per cluster.
#'
#' The function \code{sample_rate} aims to balance the size of various clusters
#' in order to get a better picture of each cluster group.
#'
#' @name sample_rate
#'
#' @param n a positive integer, the total number of items to return. If missing,
#'   defaults to `length(cluster)`.
#' @param rates a numeric vector of relative weights specifying the proportional
#'   allocation of each class to return. If length 1, equal allocation is used.
#' @param cluster a vector of cluster labels (integers, factors, or characters)
#'   indicating the cluster to which each point is allocated.
#' @param replace logical. If `TRUE` (default `FALSE`), allows resampling points
#'   from clusters that are smaller than their target size. When `TRUE` and a
#'   cluster is larger than its target, no replacement occurs.
#' @param post_rand logical. If `TRUE` (default), randomly shuffles the returned
#'   indices so they are not ordered by cluster. Set to `FALSE` to preserve
#'   cluster ordering.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{idx}{integer vector of indices into the original data.}
#'     \item{cluster}{character vector of cluster labels corresponding to `idx`.}
#'   }
#'
#' @author S. Granjeaud
#'
#' @examples
#' data("iris")
#' set.seed(0)
#' res <- sample_rate(nrow(iris), c(20,20,40), iris[,5], post_rand = FALSE)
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
sample_rate <- function(n, rates, cluster, replace = FALSE, post_rand = TRUE) {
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
    if (counts[i] < new_counts[i]) {
      if (replace) {
        idx <- sample.int(counts[i], new_counts[i], replace = TRUE)
      } else {
        warning("Class ", labels[i], " has fewer elements than requested; using all available.")
        idx <- seq(counts[i])
      }
    } else {
      idx <- sample.int(counts[i], new_counts[i], replace = FALSE)
    }
    new_idx <- c(new_idx, which(cluster == labels[i])[idx])
    new_cluster <- c(new_cluster, rep(labels[i], length(idx)))
  }
  if (post_rand) {
    ii <- sample.int(length(new_idx), replace = FALSE)
    new_idx <- new_idx[ii]
    new_cluster <- new_cluster[ii]
  }
  # Returns
  list(idx = new_idx, cluster = new_cluster)
}


#' Approximate nearest-neighbour subsampling via HNSW.
#'
#' Given a distance matrix or precomputed k-nearest-neighbour graph, iteratively
#' removes redundant points by selecting a random survivor and eliminating all
#' points within `radius` of it. The process terminates when the survivor set
#' stabilises or `max_iter` is reached.
#'
#' @description
#'   The algorithm maintains a set of candidate indices (`idx`) and a set of
#'   kept survivors (`kept`). At each iteration it picks one random survivor from
#'   `idx`, removes it and all its neighbours within `radius`, and moves the
#'   survivor to `kept`. The loop stops when no further points can be removed
#'   (convergence in 100 consecutive iterations) or when `max_iter` is reached.
#'
#' @note
#'   The end of the process may not reduce the set to zero remaining points,
#'   particularly when all surviving points fall within `radius` of each other.
#'   The result is deterministic for a given `seed`.
#'
#' @param matx a numeric matrix or coercible object (rows = observations,
#'   columns = features).
#' @param k integer. Number of neighbours to query via HNSW. The first neighbour
#'   (the point itself) is excluded from the graph.
#' @param radius numeric. Maximum pairwise distance for two points to be
#'   considered neighbours; points within this radius of the survivor are
#'   removed. Defaults to `sqrt(ncol(matx))`.
#' @param seed integer. Random seed for reproducibility.
#' @param max_iter positive integer controlling the maximum number of iterations.
#'   If a fraction in (0, 1), is interpreted as `round(nrow(matx) * max_iter)`.
#'   If `Inf` (default), iterates until convergence or the survival set reaches
#'   `final_size`.
#' @param final_size integer. Target final size of the kept set. When
#'   `length(kept) + length(idx) <= final_size` the loop terminates early.
#'   Default is `0` (no early termination).
#' @param verbose logical. If `TRUE`, passes verbosity to `RcppHNSW::hnsw_knn`.
#'
#' @return An integer vector of row indices into `matx` representing the
#'   subsampled points.
#'
#' @export
#' @examples
#' set.seed(0)
#' mat <- matrix(rnorm(200 * 5), nrow = 200)
#' idx <- sample_knn(mat, k = 15, seed = 0)
sample_knn <- function(matx, k = 150, radius = sqrt(ncol(matx)), seed = 0, max_iter = Inf, final_size = 0, verbose = FALSE) {
  # Guess max iterations
  if (!is.numeric(max_iter) || (is.numeric(max_iter) && max_iter <= 0))
    stop("max_iter must be a positive numerical value.")
  if (is.finite(max_iter) && (max_iter < 1))
    max_iter <- round(nrow(matx)*max_iter)
  cat("max_iter:",max_iter,"\n")
  # Compute NN
  if (!requireNamespace("RcppHNSW"))
    stop("RcppHNSW package must be installed first.")
  matx <- as.matrix(matx)
  knn <- RcppHNSW::hnsw_knn(matx, k = k+1, verbose = verbose)
  knn$idx <- knn$idx[,-1]
  knn$dist <- knn$dist[,-1]
  # Recursive elimination
  set.seed(seed)
  idx <- seq(nrow(matx))
  kept <- NULL
  iter <- 0
  olength <- Inf
  oi <- 0
  while (length(idx) > 1 && oi < 100) {
    olength = length(idx)
    keep = idx[sample.int(length(idx), 1)]
    remv = c(keep, knn$idx[keep, knn$dist[keep,] < radius])
    idx = setdiff(idx, remv)

    if (length(idx) < olength) {
      kept = c(kept, keep)
      oi = 0
    } else {
      oi = oi + 1
    }

    iter = iter + 1
    if (iter %% 100 == 0) {
      cat(sprintf("iter: %6d, remaining: %8d\r", iter, length(idx)))
    }
    if (iter >= max_iter) {
      cat("Max iter reached!\n"); break()
    }
    if (length(kept) + length(idx) <= final_size) {
      cat("Final size reached!\n"); break()
    }
  }
  cat(sprintf("iter: %6d, kept: %d, remaining: %d\n", iter, length(kept), length(idx)))
  kept = c(kept, idx)  # append last remaining
  #any(duplicated(kept))
  return(kept)
}
