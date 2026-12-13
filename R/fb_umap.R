# UMAP and t-UMAP of the cells held by a flowBunch (package uwot). The
# coordinates are added as a dimension reduction (fb_add_reduction); the
# nearest neighbors, and optionally the model, are saved in <name>-models/ so
# that a UMAP step plugged after this one can reuse the neighbors, and other
# cells can be projected later.

# the MD5 of the key of the cells (file_no, cell_no) as key.npy holds it: tells
# whether two sets of cells are the same rows in the same order
.cells_key_md5 <- function(
    x
) {
  x <- as.data.frame(x, optional = TRUE)
  key <- intersect(c("file_no", "cell_no"), names(x))
  if (!length(key)) return(NA_character_)
  m <- matrix(unlist(lapply(key, function(j) as.integer(x[[j]]))),
              nrow(x), length(key))
  tmp <- tempfile(fileext = ".npy")
  on.exit(unlink(tmp), add = TRUE)
  .npy_write(m, tmp)
  unname(tools::md5sum(tmp))
}

# how the values given to uwot were transformed, as one text
.markers_transform <- function(
    fb,
    markers
) {
  if (isTRUE(fb@options$transformed)) return("transformed")
  panel <- fb@panel
  row <- match(markers, panel$fcs_colname)
  method <- if ("transf_method" %in% colnames(panel))
    as.character(panel$transf_method[row]) else NA_character_
  params <- if ("transf_params" %in% colnames(panel))
    as.character(panel$transf_params[row]) else NA_character_
  paste0(markers, "=", method, "(", params, ")", collapse = ";")
}

# a name of analysis not used yet: base, "base 2", "base 3"...
.unique_analysis_name <- function(
    fb,
    base
) {
  used <- fb_analysis(fb)$name
  name <- base
  k <- 1
  while (name %in% used) {
    k <- k + 1
    name <- paste(base, k)
  }
  name
}


#' @title fb_umap_nn
#'
#' @description The nearest neighbors saved by an earlier UMAP of the flowBunch,
#'   and whether they can be reused for a new one.
#'
#' @details They can be reused when they were computed on the same markers (in
#'   the same order), transformed the same way, for the same cells (same
#'   file_no and cell_no in the same order), with at least k neighbors.
#'
#' @param fb flowBunch with its cells.
#' @param name string, the analysis that saved the neighbors.
#' @param markers character, the markers (fcs_colname) of the new UMAP.
#' @param k integer, the number of neighbors of the new UMAP.
#'
#' @return a list: ok (logical), why (the reason when not ok), nn (list(idx,
#'   dist), n x k matrices, when ok).
#' @importFrom checkmate assertClass assertString assertCharacter assertCount
#' @export

fb_umap_nn <- function(
    fb,
    name,
    markers,
    k
) {
  assertClass(fb, "flowBunch")
  assertString(name)
  assertCharacter(markers, min.len = 1, any.missing = FALSE)
  assertCount(k, positive = TRUE)
  no <- function(why) list(ok = FALSE, why = why, nn = NULL)
  info <- fb_analysis_info(fb, name)
  if (!nrow(info)) return(no(paste0("no analysis named '", name, "'")))
  files <- fb_analysis_file(fb, name, "nn")
  if (length(files) != 2 || !all(file.exists(files)))
    return(no(paste0("'", name, "' has no saved neighbors")))
  p <- if (is.na(info$params)) list() else
    tryCatch(jsonlite::fromJSON(info$params), error = function(e) list())
  saved <- if (is.na(info$markers)) character(0) else
    strsplit(info$markers, ";", fixed = TRUE)[[1]]
  if (!identical(saved, markers))
    return(no(paste0("'", name, "' was computed on other markers")))
  if (!identical(p$transform, .markers_transform(fb, markers)))
    return(no(paste0("'", name, "' was computed on values transformed ",
                     "another way")))
  if (!identical(p$nn_key_md5, .cells_key_md5(fb@exprs)))
    return(no(paste0("'", name, "' was computed on other cells")))
  # the number of columns saved (the cell itself included): nn_k, else k
  # (UMAPs saved before nn_k)
  saved_k <- if (!is.null(p$nn_k)) p$nn_k else p$k
  if (is.null(saved_k) || k > saved_k)
    return(no(paste0("'", name, "' saved ", saved_k, " neighbors, fewer than ",
                     k)))
  idx <- .npy_read(files[1])
  dist <- .npy_read(files[2])
  if (nrow(idx) != nrow(fb@exprs) || !identical(dim(idx), dim(dist)))
    return(no(paste0("the neighbors of '", name, "' do not match the cells")))
  list(ok = TRUE, why = NULL, nn = list(
    idx = idx[, seq_len(k), drop = FALSE],
    dist = dist[, seq_len(k), drop = FALSE]
  ))
}


#' @title fb_umap
#'
#' @description Compute a UMAP or a t-UMAP (package uwot) of the cells held by
#'   a flowBunch and add it as a dimension reduction.
#'
#' @details The values given to uwot are those of the markers, transformed with
#'   the panel when the cells are not transformed yet (the cells are not
#'   changed). A cell without value in a marker stops the computation. The
#'   coordinates are added with \code{\link{fb_add_reduction}}; the parameters,
#'   the markers and the uwot version are kept in the slot analysis_info. The
#'   nearest neighbors are always saved, the model when \code{ret_model} is
#'   TRUE; both are written by \code{\link{fb_write}} in
#'   \code{<name>-models/}.
#'
#'   With several cores, the optimization runs in batch mode, so a seed gives
#'   the same result. The neighbors of the analysis \code{nn_from} are reused
#'   when they fit (see \code{\link{fb_umap_nn}}), except when the model is
#'   kept: a model needs its own index of neighbors to project other cells.
#'
#' @param fb flowBunch with its cells.
#' @param markers character, the channels (fcs_colname) to use; NULL for the
#'   markers of the panel (\code{which_is_marker}).
#' @param method "umap" or "tumap" (t-UMAP: min_dist is not used).
#' @param n_neighbors integer, number of neighbors.
#' @param learning_rate,n_epochs,min_dist,bandwidth numbers, see
#'   \code{uwot::umap}.
#' @param init "spca" (scaled PCA), "spectral" or "random".
#' @param seed integer, the seed.
#' @param cores integer, the number of threads.
#' @param name string, the name of the analysis; by default "UMAP" or "tUMAP",
#'   made unique.
#' @param ret_model logical, keep the model (to project other cells later).
#' @param nn_from string, an analysis whose saved neighbors are reused when
#'   they fit, or NULL.
#' @param step_id string, the ID of the step, or NULL.
#'
#' @return a list: fb (not saved: use fb_write with write_exprs = TRUE), name
#'   (of the analysis), channels, nn_reused (logical), nn_note (why the
#'   neighbors were not reused, or NULL), seconds.
#' @importFrom checkmate assertClass assertCharacter assertCount assertNumber
#'   assertFlag assertString
#' @export

fb_umap <- function(
    fb,
    markers = NULL,
    method = c("umap", "tumap"),
    n_neighbors = 15L,
    learning_rate = 1,
    n_epochs = 200L,
    min_dist = 0.1,
    bandwidth = 1,
    init = c("spca", "spectral", "random"),
    seed = 42L,
    cores = 1L,
    name = NULL,
    ret_model = TRUE,
    nn_from = NULL,
    step_id = NULL
) {
  assertClass(fb, "flowBunch")
  method <- match.arg(method)
  init <- match.arg(init)
  assertCount(n_neighbors, positive = TRUE)
  assertNumber(learning_rate, lower = 0)
  assertCount(n_epochs, positive = TRUE)
  assertNumber(min_dist, lower = 0)
  assertNumber(bandwidth, lower = 0)
  assertCount(seed)
  assertCount(cores, positive = TRUE)
  assertString(name, null.ok = TRUE)
  assertFlag(ret_model)
  assertString(nn_from, null.ok = TRUE)
  if (!requireNamespace("uwot", quietly = TRUE))
    stop("The R package uwot is needed: install.packages(\"uwot\").",
         call. = FALSE)
  cells <- fb@exprs
  if (is.null(cells) || !nrow(cells))
    stop("The flowBunch holds no cells: use a flowBunch saved with its ",
         "sampled cells.", call. = FALSE)
  if (n_neighbors >= nrow(cells))
    stop("Too few cells (", nrow(cells), ") for ", n_neighbors, " neighbors.",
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
         "placed.", call. = FALSE)

  base <- if (method == "umap") "UMAP" else "tUMAP"
  if (is.null(name) || !nzchar(name)) name <- .unique_analysis_name(fb, base)
  transform <- .markers_transform(fb, markers)
  key_md5 <- .cells_key_md5(cells)

  nn <- NULL
  nn_note <- NULL
  if (!is.null(nn_from)) {
    if (ret_model) {
      nn_note <- paste0("the neighbors of '", nn_from, "' are searched again: ",
                        "a model needs its own index to project other cells")
    } else {
      chk <- fb_umap_nn(fb, nn_from, markers, n_neighbors)
      if (chk$ok) {
        nn <- chk$nn
      } else {
        nn_note <- paste0("the neighbors are searched again: ", chk$why)
      }
    }
  }

  args <- list(
    X = x, n_neighbors = n_neighbors, n_epochs = n_epochs,
    learning_rate = learning_rate, init = init, bandwidth = bandwidth,
    scale = FALSE, metric = "euclidean", seed = seed, n_threads = cores,
    n_sgd_threads = cores, batch = cores > 1, ret_model = ret_model,
    ret_nn = TRUE, verbose = FALSE
  )
  if (method == "umap") args$min_dist <- min_dist
  if (!is.null(nn)) args$nn_method <- nn
  fun <- if (method == "umap") uwot::umap else uwot::tumap
  t0 <- Sys.time()
  res <- do.call(fun, args)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  nn_out <- if (!is.null(nn)) nn else res$nn[[1]]
  model <- NULL
  if (ret_model) {
    model <- res
    model$nn <- NULL
  }
  params <- list(
    method = method, n_neighbors = n_neighbors, learning_rate = learning_rate,
    n_epochs = n_epochs, min_dist = if (method == "umap") min_dist,
    bandwidth = bandwidth, init = init, seed = seed, cores = cores,
    store_model = ret_model, uwot = as.character(utils::packageVersion("uwot")),
    k = ncol(nn_out$idx), nn_k = ncol(nn_out$idx), nn_key_md5 = key_md5,
    transform = transform,
    nn_from = if (!is.null(nn)) nn_from
  )
  params <- params[!vapply(params, is.null, logical(1))]
  safe <- .models_file_name(name)
  channels <- make.unique(c(colnames(cells), paste0(safe, c("_1", "_2"))),
                          sep = "_")[ncol(cells) + 1:2]
  fb <- fb_add_reduction(
    fb, res$embedding, name, channels = channels, step_id = step_id,
    source = "computed", method = paste0("uwot::", method), params = params,
    markers = markers
  )

  # the files: written by fb_write
  rel_idx <- .models_rel(fb, paste0(safe, "-nn-idx.npy"))
  rel_dist <- .models_rel(fb, paste0(safe, "-nn-dist.npy"))
  idx <- matrix(as.integer(nn_out$idx), nrow(nn_out$idx))
  dist <- matrix(as.double(nn_out$dist), nrow(nn_out$dist))
  fb <- .pend_file(fb, rel_idx, function(path) .npy_write(idx, path))
  fb <- .pend_file(fb, rel_dist, function(path) {
    .npy_write(dist, path, f8 = TRUE)       # exact: a reuse gives the same UMAP
  })
  row <- fb@analysis_info$name == name
  fb@analysis_info$nn[row] <- paste(rel_idx, rel_dist, sep = ";")
  if (ret_model) {
    rel_model <- .models_rel(fb, paste0(safe, ".uwot"))
    fb <- .pend_file(fb, rel_model, function(path) {
      uwot::save_uwot(model, path, verbose = FALSE)
    })
    fb@analysis_info$model[row] <- rel_model
  }
  list(fb = fb, name = name, channels = channels, nn_reused = !is.null(nn),
       nn_note = nn_note, seconds = seconds)
}
