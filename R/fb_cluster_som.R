# Clustering of the cells by a self-organizing map (FlowSOM::SOM): each cell
# goes to its node; the nodes are then grouped by metaclusterings, a consensus
# clustering at one to five k (ConsensusClusterPlus) and/or the elbow of
# FlowSOM. Each partition is added as a clustering (fb_add_clustering).

.som_distances <- c(manhattan = 1L, euclidean = 2L, cosine = 4L)


# The distance between the columns of d (markers x nodes): the sum of the
# `top` largest absolute differences over the markers (all of them when there
# are fewer). Two nodes are far apart when they differ strongly on a few
# markers, whatever the others.
.dist_largest5_l1 <- function(
    d,
    top = 5L
) {
  d <- as.matrix(d)
  n <- ncol(d)
  top <- min(top, nrow(d))
  out <- matrix(0, n, n)
  for (j in seq_len(n - 1)) {
    diffs <- abs(d[, (j + 1):n, drop = FALSE] - d[, j])
    s <- if (top >= nrow(d)) colSums(diffs) else
      apply(diffs, 2, function(v) sum(sort(v, decreasing = TRUE)[seq_len(top)]))
    out[(j + 1):n, j] <- s
  }
  out <- out + t(out)
  dimnames(out) <- list(colnames(d), colnames(d))
  stats::as.dist(out)
}


# codes renumbered by the size of their cluster (1 = the largest), ties by the
# old number
.by_size <- function(
    codes
) {
  counts <- table(codes)
  old <- as.integer(names(counts))
  rank <- order(-as.integer(counts), old)
  new <- integer(length(old))
  new[rank] <- seq_along(old)
  new[match(codes, old)]
}


# the minimum spanning tree of the nodes that hold cells, laid out by
# Kamada-Kawai (as FlowSOM draws it)
.som_tree <- function(
    codes,
    counts,
    markers,
    seed
) {
  used <- which(counts > 0)
  if (length(used) < 2) return(NULL)
  d <- as.matrix(stats::dist(codes[used, , drop = FALSE]))
  g <- igraph::graph_from_adjacency_matrix(d, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)
  tree <- igraph::mst(g)
  xy <- withr::with_seed(seed, igraph::layout_with_kk(tree))
  e <- igraph::as_edgelist(tree, names = FALSE)
  list(
    markers = markers, scaling = NA_character_,
    nodes = data.frame(code = used, n_cells = counts[used], x = xy[, 1],
                       y = xy[, 2]),
    edges = data.frame(from = used[e[, 1]], to = used[e[, 2]],
                       length = igraph::E(tree)$weight)
  )
}


# the channel of a new clustering: a name not used by the cells or the files
.som_channel <- function(
    fb,
    name
) {
  make.unique(c(colnames(fb@exprs), .models_file_name(name)), sep = "_")[
    ncol(fb@exprs) + 1]
}


#' @title fb_cluster_som
#'
#' @description Cluster the cells held by a flowBunch with a self-organizing map
#'   (\code{FlowSOM::SOM}), then group its nodes by metaclusterings: a
#'   consensus clustering at one to five k (ConsensusClusterPlus) and/or the
#'   elbow of FlowSOM. Each partition is added as a clustering.
#'
#' @details The values are those of \code{\link{fb_marker_values}}
#'   (transformed with the panel when the cells are not).
#'   \itemize{
#'   \item The SOM: each cell gets the number of its node, 1 to xdim * ydim in
#'     the order of the grid, in a clustering named "SOM 10x10" for instance.
#'     Its params hold the parameters, and its tree the minimum spanning tree
#'     of the nodes that hold cells (\code{\link{fb_cluster_tree}}); the codes
#'     of the nodes (nodes x markers) are saved as its model, to map other
#'     cells later (\code{\link{fb_analysis_file}}).
#'   \item The consensus metaclustering: ConsensusClusterPlus on the codes of
#'     the nodes that hold cells (hierarchical clustering, average linkage,
#'     \code{cc_reps} subsamples of \code{cc_pitem} of the nodes), with the
#'     euclidean distance or "largest5_l1" (the sum of the 5 largest absolute
#'     differences over the markers). One clustering per k, "SOM 10x10
#'     consensus k12", its clusters numbered by size.
#'   \item The elbow metaclustering: \code{FlowSOM::MetaClustering} with the
#'     method "metaClustering_hclust" (ward.D2), k chosen by the elbow up to
#'     \code{elbow_max}: "SOM 10x10 elbow k7".
#'   }
#'   The same seed gives the same result.
#'
#' @param fb flowBunch with its cells.
#' @param markers character, the channels (fcs_colname) to use; NULL for the
#'   markers of the panel (\code{\link{fb_default_markers}}).
#' @param xdim,ydim integer, the size of the grid of the SOM (2 or more).
#' @param rlen integer, the number of passes over the cells.
#' @param distance string, the distance of the SOM: "euclidean", "manhattan"
#'   or "cosine".
#' @param seed integer, the seed.
#' @param consensus_k integer, zero to five distinct numbers of metaclusters
#'   (2 or more, at most the number of nodes that hold cells).
#' @param cc_reps integer, the subsamples of the consensus clustering.
#' @param cc_pitem numeric, the proportion of the nodes in each subsample.
#' @param cc_distance string, "euclidean" or "largest5_l1".
#' @param elbow logical, add the elbow metaclustering.
#' @param elbow_max integer, the largest k the elbow may choose.
#' @param step_id string, the ID of the step, or NULL.
#'
#' @return a list: fb (with the clusterings, not saved), names and channels
#'   of the clusterings, summary (a data.frame: name, kind som|consensus|elbow,
#'   k, clusters, seconds), consensus (the consensus matrices of the nodes,
#'   by k from 2 to the largest k, for the report; NULL without consensus),
#'   counts (the cells of each node), elbow_k, seconds.
#'
#' @importFrom checkmate assertClass assertCharacter assertInt assertNumber
#' @importFrom checkmate assertIntegerish assertFlag assertString
#' @export
fb_cluster_som <- function(
    fb,
    markers = NULL,
    xdim = 10L,
    ydim = 10L,
    rlen = 10L,
    distance = c("euclidean", "manhattan", "cosine"),
    seed = 42L,
    consensus_k = integer(0),
    cc_reps = 100L,
    cc_pitem = 0.9,
    cc_distance = c("euclidean", "largest5_l1"),
    elbow = FALSE,
    elbow_max = 20L,
    step_id = NULL
) {
  assertClass(fb, "flowBunch")
  assertCharacter(markers, any.missing = FALSE, null.ok = TRUE)
  assertInt(xdim, lower = 2)
  assertInt(ydim, lower = 2)
  assertInt(rlen, lower = 1)
  distance <- match.arg(distance)
  assertInt(seed)
  assertIntegerish(consensus_k, any.missing = FALSE)
  assertInt(cc_reps, lower = 10)
  assertNumber(cc_pitem, lower = 0, upper = 1)
  cc_distance <- match.arg(cc_distance)
  assertFlag(elbow)
  assertInt(elbow_max, lower = 2)
  assertString(step_id, null.ok = TRUE)
  if (cc_pitem <= 0) stop("cc_pitem must be above 0.", call. = FALSE)
  consensus_k <- as.integer(consensus_k)
  if (length(consensus_k) > 5)
    stop("At most 5 values of k for the consensus metaclustering.",
         call. = FALSE)
  if (anyDuplicated(consensus_k))
    stop("A value of k is given twice.", call. = FALSE)
  if (any(consensus_k < 2))
    stop("The values of k must be 2 or more.", call. = FALSE)
  if (!requireNamespace("FlowSOM", quietly = TRUE))
    stop("The package FlowSOM is needed: install it from Bioconductor.",
         call. = FALSE)
  if (length(consensus_k) &&
      !requireNamespace("ConsensusClusterPlus", quietly = TRUE))
    stop("The package ConsensusClusterPlus is needed: install it from ",
         "Bioconductor.", call. = FALSE)

  if (is.null(fb@exprs) || !nrow(fb@exprs))
    stop("The flowBunch holds no cells.", call. = FALSE)
  if (is.null(markers))
    markers <- intersect(fb_default_markers(fb), colnames(fb@exprs))
  if (length(markers) < 2)
    stop("At least two markers are needed.", call. = FALSE)
  x <- fb_marker_values(fb, markers)
  if (anyNA(x))
    stop("The values of the markers hold NA.", call. = FALSE)
  transform <- !isTRUE(fb@options$transformed)
  n_nodes <- xdim * ydim
  base <- sprintf("SOM %dx%d", xdim, ydim)
  t0 <- Sys.time()

  # ---- the SOM
  som <- withr::with_seed(seed, FlowSOM::SOM(
    x, xdim = xdim, ydim = ydim, rlen = rlen,
    distf = .som_distances[[distance]], silent = TRUE
  ))
  node <- as.integer(som$mapping[, 1])
  codes <- som$codes
  colnames(codes) <- markers
  counts <- tabulate(node, nbins = n_nodes)
  used <- which(counts > 0)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  bad <- consensus_k[consensus_k > length(used)]
  if (length(bad))
    stop("k = ", paste(bad, collapse = ", "), " is more than the ",
         length(used), " nodes that hold cells.", call. = FALSE)

  versions <- list(FlowSOM = as.character(utils::packageVersion("FlowSOM")))
  som_name <- .unique_analysis_name(fb, base)
  som_params <- c(
    list(xdim = xdim, ydim = ydim, rlen = rlen, distance = distance,
         seed = seed, nodes = n_nodes, empty_nodes = n_nodes - length(used),
         transform = transform),
    versions
  )
  channel <- .som_channel(fb, som_name)
  fb <- fb_add_clustering(
    fb, node, som_name, channel = channel, step_id = step_id,
    source = "computed", method = "FlowSOM::SOM", params = som_params,
    markers = markers, tree = .som_tree(codes, counts, markers, seed)
  )
  rel_model <- .models_rel(fb, paste0(.models_file_name(som_name),
                                      "-codes.npy"))
  fb <- .pend_file(fb, rel_model, function(path) .npy_write(codes, path))
  fb@analysis_info$model[fb@analysis_info$name == som_name] <- rel_model
  names_out <- som_name
  channels <- channel
  rows <- list(data.frame(name = som_name, kind = "som", k = n_nodes,
                          clusters = length(used), seconds = secs,
                          stringsAsFactors = FALSE))

  # ---- the metaclusterings of the nodes that hold cells
  add_meta <- function(fb, meta, name, method, params, kind, k, secs) {
    # meta: the metacluster of each used node, renumbered by the cells
    cell_meta <- meta[match(node, used)]
    cell_meta <- .by_size(cell_meta)
    channel <- .som_channel(fb, name)
    fb <- fb_add_clustering(
      fb, cell_meta, name, channel = channel, step_id = step_id,
      source = "computed", method = method, params = params,
      markers = markers
    )
    names_out <<- c(names_out, name)
    channels <<- c(channels, channel)
    rows[[length(rows) + 1]] <<- data.frame(
      name = name, kind = kind, k = k,
      clusters = length(unique(cell_meta)), seconds = secs,
      stringsAsFactors = FALSE
    )
    fb
  }

  consensus <- NULL
  if (length(consensus_k)) {
    t1 <- Sys.time()
    d <- if (cc_distance == "euclidean")
      stats::dist(codes[used, , drop = FALSE]) else
        .dist_largest5_l1(t(codes[used, , drop = FALSE]))
    max_k <- max(consensus_k)
    grDevices::pdf(NULL)                 # ConsensusClusterPlus draws its plots
    cc <- tryCatch(
      suppressMessages(ConsensusClusterPlus::ConsensusClusterPlus(
        d, maxK = max_k, reps = cc_reps, pItem = cc_pitem, pFeature = 1,
        clusterAlg = "hc", innerLinkage = "average", finalLinkage = "average",
        seed = seed, plot = NULL, verbose = FALSE
      )),
      finally = grDevices::dev.off()
    )
    secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    consensus <- lapply(seq_len(max_k), function(k)
      if (k >= 2) cc[[k]]$consensusMatrix)
    names(consensus) <- seq_len(max_k)
    consensus <- consensus[-1]
    cc_version <- as.character(utils::packageVersion("ConsensusClusterPlus"))
    for (k in consensus_k) {
      name <- .unique_analysis_name(fb, sprintf("%s consensus k%d", base, k))
      params <- list(
        k = k, reps = cc_reps, pItem = cc_pitem, distance = cc_distance,
        clusterAlg = "hc", linkage = "average", seed = seed, som = som_name,
        ConsensusClusterPlus = cc_version
      )
      fb <- add_meta(fb, as.integer(cc[[k]]$consensusClass), name,
                     "ConsensusClusterPlus::ConsensusClusterPlus", params,
                     "consensus", k, secs / length(consensus_k))
    }
  }

  elbow_k <- NA_integer_
  if (elbow) {
    t1 <- Sys.time()
    max_e <- min(elbow_max, length(used) - 1L)
    if (max_e < 2)
      stop("Too few nodes hold cells for the elbow metaclustering.",
           call. = FALSE)
    meta <- as.integer(FlowSOM::MetaClustering(
      codes[used, , drop = FALSE], method = "metaClustering_hclust",
      max = max_e, seed = seed
    ))
    secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    elbow_k <- length(unique(meta))
    name <- .unique_analysis_name(fb, sprintf("%s elbow k%d", base, elbow_k))
    params <- c(list(k = elbow_k, max = max_e, linkage = "ward.D2",
                     seed = seed, som = som_name), versions)
    fb <- add_meta(fb, meta, name, "FlowSOM::MetaClustering", params,
                   "elbow", elbow_k, secs)
  }

  list(
    fb = fb, names = names_out, channels = channels,
    summary = do.call(rbind, rows), consensus = consensus, counts = counts,
    elbow_k = elbow_k,
    seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))
  )
}
