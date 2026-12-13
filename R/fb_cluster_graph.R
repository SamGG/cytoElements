# Graph clustering of the cells held by a flowBunch: the k nearest neighbors
# (BiocNeighbors) are searched once, a Jaccard graph is built from them
# (bluster, FastPG, or the "strict" variant), then partitioned by Louvain or
# Leiden (igraph, modularity) at one to five resolutions. Each partition is added as
# a clustering (fb_add_clustering). The neighbors are saved like those of
# fb_umap (each cell first, as uwot does), so a UMAP step plugged after this
# one can reuse them.

CLUSTER_MAX_RESOLUTIONS <- 5L

# the neighbor search of BiocNeighbors
.knn_param <- function(
    method = c("annoy", "hnsw", "exact")
) {
  method <- match.arg(method)
  switch(
    method,
    annoy = BiocNeighbors::AnnoyParam(distance = "Euclidean"),
    hnsw = BiocNeighbors::HnswParam(distance = "Euclidean"),
    exact = BiocNeighbors::KmknnParam(distance = "Euclidean")
  )
}

# The k nearest neighbors of each cell, the cell itself excluded: list(index,
# distance), n x k, sorted by distance.
.knn_compute <- function(
    x,
    k = 30L,
    method = "annoy",
    threads = 1L
) {
  if (method == "exact" && nrow(x) > 20000 && ncol(x) > 20)
    warning("The exact search is slow for so many cells and markers.",
            call. = FALSE)
  nn <- BiocNeighbors::findKNN(
    x, k = k, BNPARAM = .knn_param(method), num.threads = threads
  )
  storage.mode(nn$index) <- "integer"
  list(index = nn$index, distance = nn$distance)
}

# Neighbors saved by fb_umap or fb_cluster_graph (each cell is its own first
# neighbor, as uwot gives them) -> the k nearest neighbors of each cell without
# itself. A row where the cell is not found loses its last neighbor instead.
.knn_drop_self <- function(
    nn,
    k
) {
  n <- nrow(nn$idx)
  keep <- t(vapply(seq_len(n), function(i) {
    row <- nn$idx[i, ]
    at <- match(i, row)
    if (is.na(at)) at <- length(row)
    seq_along(row)[-at][seq_len(k)]
  }, integer(k)))
  if (k == 1) keep <- matrix(keep, ncol = 1)
  pick <- cbind(rep(seq_len(n), k), as.vector(keep))
  list(
    index = matrix(as.integer(nn$idx[pick]), n, k),
    distance = matrix(as.double(nn$dist[pick]), n, k)
  )
}

# The Jaccard graph of the neighbors, three variants:
#   bluster: pairs sharing at least one neighbor, each cell in its own set
#   strict:  kNN pairs only, one edge per pair (compiled code knn_jaccard.cpp,
#            not part of the package yet: available only when its function
#            knn_jaccard_dedup was loaded, e.g. by Rcpp::sourceCpp)
#   fastpg:  kNN pairs only, Jaccard and dedup of FastPG (include_self = TRUE
#            reproduces FastPG::fastCluster)
# Options of strict: k_edges, edges only to the first neighbors (0 = all);
# min_shared, fewer shared neighbors drop the edge (1 = PhenoGraph);
# mutual_only, reciprocal pairs only. Every cell stays a vertex, so the
# membership is aligned with the cells; a cell without edge is a cluster.
.graph_build <- function(
    knn,
    graph = c("bluster", "strict", "fastpg"),
    threads = 1L,
    include_self = FALSE,
    k_edges = 0L,
    min_shared = 1L,
    mutual_only = FALSE
) {
  graph <- match.arg(graph)
  idx <- knn$index
  n <- nrow(idx)

  if (graph == "bluster") {
    return(bluster::neighborsToSNNGraph(idx, type = "jaccard"))
  }

  if (graph == "strict") {
    if (!exists("knn_jaccard_dedup", mode = "function"))
      stop("The graph 'strict' is not available yet: it needs compiled code ",
           "(knn_jaccard.cpp).", call. = FALSE)
    dedup <- get("knn_jaccard_dedup", mode = "function")
    RcppParallel::setThreadOptions(numThreads = threads)
    u <- dedup(idx, k_edges, min_shared, include_self, mutual_only)
    pos <- which(u > 0L)
    size <- ncol(idx) + include_self                  # size of each set
    from <- ((pos - 1L) %% n) + 1L
    to <- idx[, seq_len(ncol(u)), drop = FALSE][pos]
    wt <- u[pos] / (2 * size - u[pos])
    rm(u)
  }

  if (graph == "fastpg") {
    if (!requireNamespace("FastPG", quietly = TRUE))
      stop("The graph 'fastpg' needs the R package FastPG (from GitHub, ",
           "sararselitsky/FastPG; installing it needs Rtools).", call. = FALSE)
    if (requireNamespace("RcppParallel", quietly = TRUE))
      RcppParallel::setThreadOptions(numThreads = threads)
    if (include_self) idx <- cbind(seq_len(n), idx[, -ncol(idx), drop = FALSE])
    jce <- getExportedValue("FastPG", "rcpp_parallel_jce")
    dedup <- getExportedValue("FastPG", "dedup_links")
    links <- dedup(jce(idx))
    from <- links[, 1]
    to <- links[, 2]
    wt <- links[, 3]
    if (min(from, to) == 0) {                         # 0-based
      from <- from + 1
      to <- to + 1
    }
  }

  g <- igraph::make_graph(as.vector(rbind(from, to)), n = n, directed = FALSE)
  igraph::E(g)$weight <- wt
  g
}

# Louvain or Leiden, both optimizing the modularity at a resolution; the
# clusters numbered by size (1 = the largest; ties by first cell).
.graph_partition <- function(
    g,
    algorithm = c("leiden", "louvain"),
    resolution = 1,
    seed = 42L,
    n_iterations = 10L
) {
  algorithm <- match.arg(algorithm)
  set.seed(seed)
  cl <- if (algorithm == "louvain") {
    igraph::cluster_louvain(g, resolution = resolution)
  } else {
    igraph::cluster_leiden(
      g, objective_function = "modularity", resolution = resolution,
      n_iterations = n_iterations
    )
  }
  memb <- as.integer(igraph::membership(cl))
  sizes <- tabulate(memb)
  first <- match(seq_along(sizes), memb)
  rank <- order(-sizes, first)
  codes <- match(memb, rank)
  list(
    codes = codes,
    n_clusters = length(sizes),
    modularity = igraph::modularity(g, codes, resolution = resolution)
  )
}


#' @title fb_cluster_graph
#'
#' @description Cluster the cells held by a flowBunch on a graph of their
#'   nearest neighbors (Louvain or Leiden), at one to five resolutions, and add
#'   each partition as a clustering.
#'
#' @details The values are those of the markers, transformed with the panel
#'   when the cells are not transformed yet (as \code{\link{fb_umap}}). The k
#'   nearest neighbors (BiocNeighbors) are searched once; the Jaccard graph is
#'   built once: "bluster" (\code{bluster::neighborsToSNNGraph}, pairs sharing
#'   a neighbor), "fastpg" (kNN pairs only, package FastPG, from GitHub) or
#'   "strict" (kNN pairs only, compiled code that is not part of the package
#'   yet: refused unless its function \code{knn_jaccard_dedup} was loaded).
#'   Each resolution gives a clustering added with
#'   \code{\link{fb_add_clustering}}, named "Leiden res 1" for instance, its
#'   clusters numbered by size (1 = the largest). The neighbors are saved
#'   (written by \code{\link{fb_write}}), the cell first as uwot gives them, so
#'   a later \code{fb_umap(nn_from = )} or \code{fb_cluster_graph(nn_from = )}
#'   can reuse them (see \code{\link{fb_umap_nn}}).
#'
#' @param fb flowBunch with its cells.
#' @param markers character, the channels (fcs_colname) to use; NULL for the
#'   markers of the panel.
#' @param k integer, the number of neighbors of each cell (itself excluded).
#' @param knn_method "annoy", "hnsw" (approximate) or "exact".
#' @param graph "bluster", "fastpg" or "strict".
#' @param include_self logical, each cell in its own set of neighbors (fastpg
#'   and strict).
#' @param k_edges,min_shared,mutual_only options of the graph "strict".
#' @param algorithm "leiden" or "louvain".
#' @param resolutions numeric, one to five distinct positive resolutions.
#' @param n_iterations integer, iterations of Leiden; -1 runs until the
#'   partition no longer changes (closer to the stability of Louvain).
#' @param seed integer, the seed.
#' @param cores integer, the number of threads.
#' @param nn_from string, an analysis whose saved neighbors are reused when
#'   \code{\link{fb_umap_nn}} finds them valid.
#' @param step_id string, the ID of the step, or NULL.
#'
#' @return a list: fb (not saved: use fb_write with write_exprs = TRUE), names
#'   and channels of the clusterings, summary (a data.frame: resolution, name,
#'   channel, clusters, modularity, seconds), graph (vertices, edges, isolated
#'   cells), nn_reused, nn_note, seconds (neighbors and graph).
#' @importFrom checkmate assertClass assertCharacter assertCount assertFlag
#'   assertInt assertNumeric assertString
#' @export

fb_cluster_graph <- function(
    fb,
    markers = NULL,
    k = 30L,
    knn_method = c("annoy", "hnsw", "exact"),
    graph = c("bluster", "fastpg", "strict"),
    include_self = FALSE,
    k_edges = 0L,
    min_shared = 1L,
    mutual_only = FALSE,
    algorithm = c("leiden", "louvain"),
    resolutions = 1,
    n_iterations = 10L,
    seed = 42L,
    cores = 1L,
    nn_from = NULL,
    step_id = NULL
) {
  assertClass(fb, "flowBunch")
  knn_method <- match.arg(knn_method)
  graph <- match.arg(graph)
  algorithm <- match.arg(algorithm)
  assertCount(k, positive = TRUE)
  assertFlag(include_self)
  assertCount(k_edges)
  assertCount(min_shared, positive = TRUE)
  assertFlag(mutual_only)
  assertNumeric(resolutions, lower = 0, finite = TRUE, any.missing = FALSE,
                min.len = 1, max.len = CLUSTER_MAX_RESOLUTIONS, unique = TRUE)
  if (any(resolutions <= 0))
    stop("The resolutions must be positive.", call. = FALSE)
  assertInt(n_iterations, lower = -1)
  if (n_iterations == 0)
    stop("n_iterations must be positive, or -1 (until stable).", call. = FALSE)
  n_iterations <- as.integer(n_iterations)
  assertCount(seed)
  assertCount(cores, positive = TRUE)
  assertString(nn_from, null.ok = TRUE)
  for (p in c("BiocNeighbors", "igraph", if (graph == "bluster") "bluster")) {
    if (!requireNamespace(p, quietly = TRUE))
      stop("The R package ", p, " is needed.", call. = FALSE)
  }
  cells <- fb@exprs
  if (is.null(cells) || !nrow(cells))
    stop("The flowBunch holds no cells: use a flowBunch saved with its ",
         "sampled cells.", call. = FALSE)
  if (k >= nrow(cells))
    stop("Too few cells (", nrow(cells), ") for ", k, " neighbors.",
         call. = FALSE)

  if (is.null(markers)) markers <- fb_default_markers(fb)
  assertCharacter(markers, min.len = 2, any.missing = FALSE, unique = TRUE)
  absent <- setdiff(markers, colnames(cells))
  if (length(absent))
    stop("Marker(s) not in the cells: ", paste(absent, collapse = ", "),
         call. = FALSE)
  results <- intersect(markers, fb_analysis(fb)$fcs_colname)
  if (length(results))
    stop("Channel(s) that are results of an analysis, not markers: ",
         paste(results, collapse = ", "), call. = FALSE)
  x <- fb_marker_values(fb, markers)
  empty <- rowSums(!is.finite(x)) > 0
  if (any(empty))
    stop(sum(empty), " cell(s) without a value in a marker: they cannot be ",
         "clustered.", call. = FALSE)
  transform <- .markers_transform(fb, markers)
  key_md5 <- .cells_key_md5(cells)

  # ---- the neighbors: reused, or searched
  t0 <- Sys.time()
  knn <- NULL
  nn_note <- NULL
  if (!is.null(nn_from)) {
    chk <- fb_umap_nn(fb, nn_from, markers, k + 1L)
    if (chk$ok) {
      knn <- .knn_drop_self(chk$nn, k)
    } else {
      nn_note <- paste0("the neighbors are searched again: ", chk$why)
    }
  }
  nn_reused <- !is.null(knn)
  if (!nn_reused) knn <- .knn_compute(x, k, knn_method, cores)

  # ---- the graph, built once
  g <- .graph_build(
    knn, graph, threads = cores, include_self = include_self,
    k_edges = k_edges, min_shared = min_shared, mutual_only = mutual_only
  )
  isolated <- sum(igraph::degree(g) == 0)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  # ---- the partitions
  label <- if (algorithm == "leiden") "Leiden" else "Louvain"
  versions <- list(
    igraph = as.character(utils::packageVersion("igraph")),
    BiocNeighbors = as.character(utils::packageVersion("BiocNeighbors"))
  )
  if (graph == "bluster")
    versions$bluster <- as.character(utils::packageVersion("bluster"))
  if (graph == "fastpg")
    versions$FastPG <- as.character(utils::packageVersion("FastPG"))
  names_out <- character(0)
  channels <- character(0)
  rows <- list()
  for (r in resolutions) {
    t1 <- Sys.time()
    part <- .graph_partition(g, algorithm, r, seed, n_iterations)
    secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    name <- .unique_analysis_name(fb, paste(label, "res", format(r)))
    channel <- make.unique(
      c(colnames(fb@exprs), .models_file_name(name)), sep = "_"
    )[ncol(fb@exprs) + 1]
    params <- c(
      list(
        k = k, knn_method = knn_method, graph = graph,
        include_self = include_self, algorithm = algorithm, resolution = r,
        n_iterations = if (algorithm == "leiden") n_iterations, seed = seed,
        cores = cores, clusters = part$n_clusters,
        modularity = part$modularity, isolated = isolated
      ),
      if (graph == "strict") list(k_edges = k_edges, min_shared = min_shared,
                                  mutual_only = mutual_only),
      versions,
      list(nn_k = k + 1L, nn_key_md5 = key_md5, transform = transform,
           nn_from = if (nn_reused) nn_from)
    )
    params <- params[!vapply(params, is.null, logical(1))]
    fb <- fb_add_clustering(
      fb, part$codes, name, channel = channel, step_id = step_id,
      source = "computed", method = paste0("igraph::cluster_", algorithm),
      params = params, markers = markers
    )
    names_out <- c(names_out, name)
    channels <- c(channels, channel)
    rows[[length(rows) + 1]] <- data.frame(
      resolution = r, name = name, channel = channel,
      clusters = part$n_clusters, modularity = part$modularity,
      seconds = secs, stringsAsFactors = FALSE
    )
  }

  # ---- the neighbors, saved once and listed by every clustering of the run;
  # the cell first, as uwot gives them
  n <- nrow(knn$index)
  idx <- cbind(seq_len(n), knn$index)
  storage.mode(idx) <- "integer"
  dist <- cbind(0, knn$distance)
  storage.mode(dist) <- "double"
  safe <- .models_file_name(names_out[1])
  rel_idx <- .models_rel(fb, paste0(safe, "-nn-idx.npy"))
  rel_dist <- .models_rel(fb, paste0(safe, "-nn-dist.npy"))
  fb <- .pend_file(fb, rel_idx, function(path) .npy_write(idx, path))
  fb <- .pend_file(fb, rel_dist, function(path) {
    .npy_write(dist, path, f8 = TRUE)
  })
  fb@analysis_info$nn[fb@analysis_info$name %in% names_out] <-
    paste(rel_idx, rel_dist, sep = ";")

  list(
    fb = fb, names = names_out, channels = channels,
    summary = do.call(rbind, rows),
    graph = list(vertices = igraph::vcount(g), edges = igraph::ecount(g),
                 isolated = isolated),
    nn_reused = nn_reused, nn_note = nn_note, seconds = seconds
  )
}
