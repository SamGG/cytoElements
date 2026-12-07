# Features of the clusters of a flowBunch: counts, frequencies and MFI.

# the quantiles of the long table, in the order of its rows
.feature_probs <- c(q05 = 0.05, q10 = 0.10, q25 = 0.25, q50 = 0.50,
                    q75 = 0.75, q90 = 0.90, q95 = 0.95)


# the names of markers: the antigen of the panel, or the channel; a name used
# twice gets its channel
.feature_markers <- function(
    fb,
    channels
) {
  name <- channels
  if ("antigen" %in% colnames(fb@panel)) {
    a <- as.character(fb@panel$antigen)[match(channels, fb@panel$fcs_colname)]
    name <- ifelse(is.na(a) | !nzchar(a), channels, a)
  }
  twice <- name %in% name[duplicated(name)]
  name[twice] <- paste0(name[twice], " (", channels[twice], ")")
  name
}


# the median of x in each group 1..K (NA for an empty group)
.feature_median <- function(
    x,
    group,
    K
) {
  out <- rep(NA_real_, K)
  for (k in unique(group)) {
    v <- x[group == k]
    v <- v[!is.na(v)]
    if (length(v)) out[k] <- stats::median(v)
  }
  out
}


#' @title fb_features
#'
#' @description Features of the clusters of a clustering: the number and the
#'   frequency of the cells of each cluster in each file, the MFI (median
#'   fluorescence intensity) of the lineage markers of each cluster, and the
#'   MFI and quantiles of the functional markers of each cluster in each file.
#'   The cells are those held by the flowBunch (slot \code{exprs}, for instance
#'   the result of \code{\link{fb_import_analysis}}).
#'
#' @details The values are those stored in the cells, on the scale the
#'   clustering was made on (transformed when the flowBunch is). The counts and
#'   frequencies are those of the cells the flowBunch holds, which are not all
#'   the events of the FCS files when the cells were sampled.
#'
#'   \strong{Clusters.} A cluster is told by its code in the clustering
#'   channel; the cluster 0 is "unassigned" (an empty value gets it too).
#'   The names come from the dictionary of the flowBunch (slot label). A
#'   clustering may have several annotations: \code{annotation} chooses one (it
#'   is required when there are several). A cluster without name is named by
#'   its number. Only the clusters that hold cells are listed, and only the
#'   files that hold cells (in the order of pheno).
#'
#'   \strong{Frequency} is a percentage of the cells of the file: each file
#'   adds up to 100. With \code{include_unassigned = FALSE} the unassigned
#'   cells are left out of everything, the totals included.
#'
#'   \strong{MFI} is the median. In \code{mfi_lineage} (and the rows \code{mfi}
#'   of the long table) it is the median of all the cells of the cluster, not
#'   the median of the medians of the files. The per-file values (\code{q50}
#'   and the quantiles) of the functional markers are NA when the cluster has
#'   fewer than \code{min_cells} cells in the file, and when it has none.
#'
#' @param fb a flowBunch with its cells.
#' @param cluster_channel string, the clustering channel, or NULL when the
#'   flowBunch has only one clustering.
#' @param annotation string, the annotation of the clustering that names the
#'   clusters, or NULL when it has one or none.
#' @param lineage character, channels (fcs_colname) of the lineage markers, at
#'   least one: they tell the clusters apart.
#' @param functional character, channels of the functional markers, or NULL.
#' @param file_name_col string, the column of pheno that names the files, or
#'   NULL for the name of the FCS file without its extension. A name used twice
#'   gets the file number.
#' @param min_cells integer, the least number of cells of a cluster in a file
#'   for its quantiles to be computed.
#' @param include_unassigned logical, keep the cluster 0.
#'
#' @return a list: \code{pheno}; \code{count} and \code{freq} (one row per
#'   cluster, with the columns cluster and cluster_name, then one per file);
#'   \code{mfi_lineage} (cluster, cluster_name, n_cells, then one column per
#'   lineage marker); \code{mfi_file} (cluster, cluster_name, marker, then one
#'   column per file, the median of the functional markers; NULL without
#'   functional marker); \code{long}, one row per value, with the columns
#'   cluster, cluster_name, marker, file, measure and value, where the measure
#'   is \code{mfi} (all the files: file is NA), \code{count} and \code{freq}
#'   (marker is NA), or \code{q05}, \code{q10}, \code{q25}, \code{q50},
#'   \code{q75}, \code{q90}, \code{q95} (functional markers, in each file; the
#'   NA values are not listed); \code{info}, a list with the numbers of cells,
#'   files and clusters, of unassigned cells, of cluster/file pairs under
#'   \code{min_cells}, and \code{transformed}.
#'
#' @importFrom checkmate assertClass assertString assertFlag assertCharacter
#' @importFrom checkmate assertIntegerish
#' @export

fb_features <- function(
    fb,
    cluster_channel = NULL,
    annotation = NULL,
    lineage,
    functional = NULL,
    file_name_col = NULL,
    min_cells = 10,
    include_unassigned = TRUE
) {
  assertClass(fb, "flowBunch")
  assertString(cluster_channel, null.ok = TRUE)
  assertString(annotation, null.ok = TRUE)
  assertCharacter(lineage, any.missing = FALSE, unique = TRUE)
  assertCharacter(functional, any.missing = FALSE, unique = TRUE, null.ok = TRUE)
  assertString(file_name_col, null.ok = TRUE)
  assertIntegerish(min_cells, len = 1, lower = 1, any.missing = FALSE)
  assertFlag(include_unassigned)
  if (!length(lineage))
    stop("Give at least one lineage marker.", call. = FALSE)

  fb <- fb_freeze_file_no(fb, verbose = 0)
  pheno <- fb@pheno
  if (is.null(fb@exprs) || !nrow(fb@exprs))
    stop("The flowBunch holds no cells: open a flowBunch saved with its ",
         "cells.", call. = FALSE)
  mat <- as.matrix(fb@exprs)
  if (!is.numeric(mat))
    stop("The cells of the flowBunch are not all numbers.", call. = FALSE)
  channels <- colnames(mat)

  # the clustering
  analysis <- fb@procs$analysis
  if (is.null(cluster_channel)) {
    found <- if (is.data.frame(analysis))
      analysis$fcs_colname[analysis$type %in% "cluster"] else character(0)
    if (length(found) != 1)
      stop("Give the clustering channel", if (length(found))
        paste0(" (the flowBunch has: ", paste(found, collapse = ", "), ")"),
        ".", call. = FALSE)
    cluster_channel <- found
  }
  if (!cluster_channel %in% channels)
    stop("Clustering channel '", cluster_channel, "' not found in the cells. ",
         "Channels: ", fb_first(channels, n = 40), call. = FALSE)
  absent <- setdiff(c(lineage, functional), channels)
  if (length(absent))
    stop("Marker channel(s) not in the cells: ", fb_first(absent),
         call. = FALSE)
  if (cluster_channel %in% c(lineage, functional))
    stop("The clustering channel cannot be a marker.", call. = FALSE)
  cc <- .cluster_codes(mat[, cluster_channel], cluster_channel,
                       .label_table(fb))
  dictionary <- .split_annotation(cc$dictionary, cluster_channel, annotation)

  # the files of the cells
  file_no <- .key_column(mat, "file_no", "File channel")
  fidx <- match(file_no, pheno$file_no)
  if (anyNA(fidx))
    stop("Cells of files that are not in pheno, file_no: ",
         fb_first(unique(file_no[is.na(fidx)])), call. = FALSE)

  n_unassigned <- sum(cc$codes == 0L)
  keep <- if (include_unassigned) rep(TRUE, length(fidx)) else cc$codes != 0L
  if (!any(keep))
    stop("No cell left to describe.", call. = FALSE)
  codes <- cc$codes[keep]
  fidx <- fidx[keep]
  mat <- mat[keep, , drop = FALSE]

  levels <- sort(unique(codes))
  label <- as.character(dictionary$label[match(levels, dictionary$level)])
  K <- length(levels)
  cidx <- match(codes, levels)
  files <- sort(unique(fidx))           # rows of pheno, in its order
  nf <- length(files)
  fi <- match(fidx, files)

  # the names of the files
  if (is.null(file_name_col)) {
    stem <- tools::file_path_sans_ext(basename(as.character(pheno$file_name)))
  } else {
    if (!file_name_col %in% colnames(pheno))
      stop("Column '", file_name_col, "' not in pheno.", call. = FALSE)
    stem <- fb_text(pheno[[file_name_col]])
  }
  stem <- stem[files]
  stem[is.na(stem) | !nzchar(stem)] <- paste0("file_", pheno$file_no[files])[
    is.na(stem) | !nzchar(stem)]
  twice <- tolower(stem) %in% tolower(stem[duplicated(tolower(stem))])
  stem[twice] <- paste0(stem[twice], "_", pheno$file_no[files][twice])

  clusters <- data.frame(cluster = levels, cluster_name = label,
                         stringsAsFactors = FALSE)

  # counts and frequencies
  tab <- matrix(tabulate((fi - 1L) * K + cidx, K * nf), nrow = K, ncol = nf)
  by_file <- function(m) {
    colnames(m) <- stem
    cbind(clusters, as.data.frame(m, check.names = FALSE,
                                  stringsAsFactors = FALSE))
  }
  count <- by_file(tab)
  freq <- by_file(100 * sweep(tab, 2, colSums(tab), "/"))

  # MFI of all the cells of each cluster
  all_channels <- unique(c(lineage, functional))
  all_names <- .feature_markers(fb, all_channels)
  pooled <- vapply(all_channels, function(ch) .feature_median(mat[, ch], cidx, K),
                   numeric(K))
  pooled <- matrix(pooled, nrow = K, ncol = length(all_channels))
  n_cells <- tabulate(cidx, K)
  lin <- match(lineage, all_channels)
  mfi_lineage <- cbind(
    clusters, n_cells = n_cells,
    as.data.frame(pooled[, lin, drop = FALSE], check.names = FALSE,
                  stringsAsFactors = FALSE)
  )
  colnames(mfi_lineage)[-(1:3)] <- all_names[lin]

  # quantiles of the functional markers in each file
  mfi_file <- NULL
  quant <- NULL
  group <- (fi - 1L) * K + cidx            # cluster varies fastest
  size <- tabulate(group, K * nf)
  below <- sum(size > 0 & size < min_cells)
  if (length(functional)) {
    probs <- .feature_probs
    use <- which(size >= min_cells)
    rows <- split(seq_along(group), factor(group, levels = seq_len(K * nf)))
    quant <- lapply(functional, function(ch) {
      x <- mat[, ch]
      res <- matrix(NA_real_, nrow = length(probs), ncol = K * nf)
      for (g in use) {
        v <- x[rows[[g]]]
        v <- v[!is.na(v)]
        if (length(v)) res[, g] <- stats::quantile(v, probs, names = FALSE)
      }
      res
    })
    names(quant) <- functional
    fnames <- all_names[match(functional, all_channels)]
    q50 <- which(names(probs) == "q50")
    mfi_file <- do.call(rbind, lapply(seq_along(functional), function(j) {
      m <- matrix(quant[[j]][q50, ], nrow = K, ncol = nf)
      colnames(m) <- stem
      cbind(clusters, marker = fnames[j],
            as.data.frame(m, check.names = FALSE, stringsAsFactors = FALSE))
    }))
    rownames(mfi_file) <- NULL
  }

  # the long table
  part <- function(measure, cluster, marker, file, value) {
    data.frame(cluster = levels[cluster], cluster_name = label[cluster],
               marker = marker, file = file, measure = measure,
               value = value, stringsAsFactors = FALSE)
  }
  kk <- rep(seq_len(K), times = nf)
  ff <- rep(seq_len(nf), each = K)
  pieces <- list(
    part("mfi", rep(seq_len(K), times = length(all_channels)),
         rep(all_names, each = K), NA_character_, as.vector(pooled)),
    part("count", kk, NA_character_, stem[ff], as.vector(tab)),
    part("freq", kk, NA_character_, stem[ff],
         as.vector(100 * sweep(tab, 2, colSums(tab), "/")))
  )
  if (length(functional)) {
    for (q in seq_along(.feature_probs)) {
      for (j in seq_along(functional)) {
        pieces[[length(pieces) + 1L]] <- part(
          names(.feature_probs)[q], kk, fnames[j], stem[ff], quant[[j]][q, ])
      }
    }
  }
  long <- do.call(rbind, pieces)
  long <- long[!is.na(long$value), , drop = FALSE]
  rownames(long) <- NULL

  list(
    pheno = as.data.frame(pheno, stringsAsFactors = FALSE),
    count = count, freq = freq, mfi_lineage = mfi_lineage,
    mfi_file = mfi_file, long = long,
    info = list(
      n_cells = length(codes), n_files = nf, n_clusters = K,
      n_unassigned = n_unassigned, below_min_cells = below,
      transformed = isTRUE(fb@options$transformed)
    )
  )
}
