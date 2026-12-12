# Split the cells of a flowBunch, or of one FCS file that holds a file number,
# into FCS files: by file, by cluster, or by file and cluster. The clusters may
# be merged into groups.


# the groups given as a list of list(suffix, clusters), or as the data.frame
# that jsonlite makes of such a list (clusters is then a list column)
.split_groups <- function(
    groups
) {
  if (is.null(groups) || !length(groups)) return(list())
  if (is.data.frame(groups)) {
    groups <- lapply(seq_len(nrow(groups)), function(i) {
      list(suffix = groups$suffix[i], clusters = groups$clusters[[i]])
    })
  }
  lapply(seq_along(groups), function(k) {
    g <- groups[[k]]
    suffix <- g$suffix
    if (!is.character(suffix) || length(suffix) != 1 || is.na(suffix) ||
        !nzchar(trimws(suffix)))
      stop("Group ", k, ": the suffix is required.", call. = FALSE)
    clusters <- suppressWarnings(as.numeric(unlist(g$clusters)))
    if (!length(clusters) || anyNA(clusters) ||
        any(clusters != round(clusters)))
      stop("Group '", suffix, "': give the cluster numbers (whole numbers).",
           call. = FALSE)
    list(suffix = trimws(suffix), clusters = unique(as.integer(clusters)))
  })
}


# the annotation of a clustering: the rows of the dictionary that name its
# clusters, from the dictionary made by .cluster_codes
.split_annotation <- function(
    dictionary,
    channel,
    annotation
) {
  annotations <- unique(dictionary$pheno_col)
  if (is.null(annotation)) {
    if (length(annotations) > 1)
      stop("Clustering '", channel, "' has several annotations (",
           paste(annotations, collapse = ", "), "): choose one.", call. = FALSE)
    return(dictionary[dictionary$pheno_col %in% annotations[1], , drop = FALSE])
  }
  one <- dictionary[dictionary$pheno_col %in% annotation, , drop = FALSE]
  if (!nrow(one))
    stop("Clustering '", channel, "' has no annotation '", annotation, "'",
         if (!all(is.na(annotations)))
           paste0(" (it has: ", paste(stats::na.omit(annotations), collapse = ", "), ")"),
         ".", call. = FALSE)
  one
}


# write the cells `rows` of an FCS file that was read, keeping its header
.split_write_source <- function(
    ff,
    rows,
    cols,
    path,
    group
) {
  sub <- ff[rows, cols]
  sub@description[["CYTOELEMENTS_SPLIT_GROUP"]] <- group
  flowCore::write.FCS(sub, path)
  invisible(path)
}


# write the cells `rows` of the matrix of the cells of a flowBunch; the
# channels of the panel are described by their antigen
.split_write_cells <- function(
    fb,
    mat,
    rows,
    cols,
    path,
    group
) {
  ff <- flowCore::flowFrame(mat[rows, cols, drop = FALSE])
  antigen <- cols
  if ("antigen" %in% colnames(fb@panel)) {
    a <- as.character(fb@panel$antigen)[match(cols, fb@panel$fcs_colname)]
    antigen <- ifelse(is.na(a) | !nzchar(a), cols, a)
  }
  ff@parameters@data$desc <- antigen
  desc <- ff@description
  desc[["CYTOELEMENTS_FLOWBUNCH"]] <- as.character(fb@storage$basen)
  desc[["CYTOELEMENTS_TRANSFORMED"]] <-
    if (isTRUE(fb@options$transformed)) "TRUE" else "FALSE"
  desc[["CYTOELEMENTS_SPLIT_GROUP"]] <- group
  kept <- !grepl("^flowCore_\\$", names(desc))
  kept <- kept & !grepl("(transformation|FILENAME)", names(desc))
  ff@description <- desc[kept]
  flowCore::write.FCS(ff, path, delimiter = "\f")
  invisible(path)
}


#' @title fb_split_fcs
#'
#' @description Split cells into FCS files: one file per FCS file of the
#'   flowBunch, one per cluster, or one per file and cluster. The cells are
#'   those held by the flowBunch (slot \code{exprs}, for instance the result of
#'   \code{\link{fb_import_analysis}}), or those of one FCS file that holds a
#'   channel with the number of the file (\code{file_no}) and a clustering
#'   channel.
#'
#' @details The values are written as they are stored: nothing is compensated
#'   or transformed again. The files hold the channels asked for, and always the
#'   file channel, \code{cell_no} when there is one and, when the cells are
#'   split by cluster, the clustering channel.
#'
#'   \strong{Clusters.} A cluster is told by its code in the clustering
#'   channel. The names come from the dictionary of the flowBunch (slot label);
#'   a clustering may have several annotations: \code{annotation} chooses one
#'   (it is required when there are several). A cluster without name is named
#'   by its number, and an empty value is the cluster 0, named "NA".
#'
#'   \strong{Groups.} \code{groups} merges clusters: the cells of the clusters
#'   of a group go to the same file, named with the suffix of the group. The
#'   clusters that are in no group make one group, \code{remaining}; with
#'   \code{remaining = NULL} their cells are left out. Without any group, each
#'   cluster is a group, named with its name, its number or both (\code{name_by}).
#'
#'   \strong{File names.} \code{<file>.fcs} (by file), \code{<name>_<group>.fcs}
#'   (by cluster) or \code{<file>_<group>.fcs} (by file and cluster), where
#'   \code{<file>} is the name of the FCS file without its extension, or the
#'   value of \code{file_name_col}. Characters other than letters, digits, ".",
#'   "_" and "-" become "_". Two outputs that would get the same name, ignoring
#'   the case, stop the function, which checks everything before it writes.
#'   Nothing is left on disk when an error stops it. A combination without cell
#'   gives no file.
#'
#' @param fb a flowBunch, with its cells unless \code{fcs_file} is given.
#' @param outdir string, output folder (created if needed).
#' @param by string, "file", "cluster" or "file_cluster".
#' @param fcs_file string, an FCS file holding the cells, or NULL to use the
#'   cells of the flowBunch.
#' @param file_channel string, the channel with the number of the file, the
#'   \code{file_no} of pheno.
#' @param cluster_channel string, the clustering channel; by default the only
#'   clustering described in the slot analysis (\code{\link{fb_analysis}}).
#' @param annotation string, the annotation of the clustering that names the
#'   clusters, or NULL when it has one only.
#' @param name_by string, how a cluster alone is named in a file name: "name",
#'   "id" or "id_name" (number, then name).
#' @param groups list of \code{list(suffix = , clusters = )}, the clusters
#'   being their codes; or the data.frame that \code{jsonlite} makes of it.
#' @param remaining string, the suffix of the group of the clusters that are in
#'   no group, or NULL to leave their cells out.
#' @param file_name_col string, the column of pheno that names the files;
#'   by default the name of the FCS file.
#' @param fcs_colnames character, the channels to write; by default all of them.
#' @param keep_analysis logical, write the channels of the analysis
#'   (dimension reductions, clusterings) described in the slot analysis (\code{\link{fb_analysis}});
#'   when FALSE they are left out, except the clustering channel when the cells
#'   are split by cluster.
#' @param name string, prefix of the names of the files that hold all the files.
#' @param overwrite logical, replace files that exist; otherwise they stop the
#'   function.
#' @param verbose integer, verbosity level.
#'
#' @return a list: files (the paths written), manifest (one row per file
#'   written: output, file_no, file, group, clusters, cells), counts (cells in
#'   each file and group, zeros included), groups (the groups, with their
#'   clusters and number of cells), dictionary (the clusters and their names).
#'
#' @importFrom checkmate assertClass assertString assertFlag assertCharacter
#' @importFrom checkmate assertFileExists
#' @export

fb_split_fcs <- function(
    fb,
    outdir,
    by = c("file", "cluster", "file_cluster"),
    fcs_file = NULL,
    file_channel = "file_no",
    cluster_channel = NULL,
    annotation = NULL,
    name_by = c("name", "id", "id_name"),
    groups = NULL,
    remaining = "other",
    file_name_col = NULL,
    fcs_colnames = NULL,
    keep_analysis = TRUE,
    name = fb@storage$basen,
    overwrite = FALSE,
    verbose = 1
) {
  assertClass(fb, "flowBunch")
  assertString(outdir)
  by <- match.arg(by)
  name_by <- match.arg(name_by)
  assertString(fcs_file, null.ok = TRUE)
  assertString(file_channel, min.chars = 1)
  assertString(cluster_channel, null.ok = TRUE)
  assertString(annotation, null.ok = TRUE)
  assertString(remaining, null.ok = TRUE)
  assertString(file_name_col, null.ok = TRUE)
  assertCharacter(fcs_colnames, null.ok = TRUE, any.missing = FALSE)
  assertFlag(keep_analysis)
  assertString(name, min.chars = 1)
  assertFlag(overwrite)
  by_cluster <- by != "file"
  groups <- .split_groups(groups)
  if (length(groups) && !by_cluster)
    stop("Groups of clusters need to split by cluster.", call. = FALSE)
  if (!is.null(remaining) && !nzchar(trimws(remaining)))
    stop("The suffix of the remaining clusters is empty.", call. = FALSE)

  fb <- fb_freeze_file_no(fb, verbose = 0)
  pheno <- fb@pheno

  # the cells, from the FCS file or from the flowBunch
  ff <- NULL
  if (!is.null(fcs_file)) {
    assertFileExists(fcs_file)
    if (verbose) message("Reading ", basename(fcs_file))
    ff <- flowCore::read.FCS(
      fcs_file, transformation = FALSE, truncate_max_range = FALSE,
      emptyValue = FALSE
    )
    mat <- flowCore::exprs(ff)
  } else {
    if (is.null(fb@exprs) || !nrow(fb@exprs))
      stop("The flowBunch holds no cells: give an FCS file, or open a ",
           "flowBunch saved with its cells.", call. = FALSE)
    mat <- as.matrix(fb@exprs)
    if (!is.numeric(mat))
      stop("The cells of the flowBunch are not all numbers.", call. = FALSE)
  }
  channels <- colnames(mat)
  n <- nrow(mat)
  if (!n) stop("No cell to split.", call. = FALSE)
  analysis <- fb_analysis(fb)
  analysis_channels <- if (is.data.frame(analysis)) analysis$fcs_colname else
    character(0)

  # the files of the cells
  file_no <- .key_column(mat, file_channel, "File channel")
  fidx <- match(file_no, pheno$file_no)
  if (anyNA(fidx))
    stop("Cells of files that are not in pheno, ", file_channel, ": ",
         fb_first(unique(file_no[is.na(fidx)])), call. = FALSE)

  # the clusters, and the groups of clusters
  K <- 0L
  gid_cell <- rep(0L, n)
  group_table <- NULL
  dictionary <- NULL
  if (by_cluster) {
    if (is.null(cluster_channel)) {
      found <- analysis$fcs_colname[analysis$type %in% "cluster"]
      if (length(found) != 1)
        stop("Give the clustering channel", if (length(found))
          paste0(" (the flowBunch has: ", paste(found, collapse = ", "), ")"),
          ".", call. = FALSE)
      cluster_channel <- found
    }
    if (!cluster_channel %in% channels)
      stop("Clustering channel '", cluster_channel, "' not found in the cells. ",
           "Channels: ", fb_first(channels, n = 40), call. = FALSE)
    if (identical(cluster_channel, file_channel))
      stop("The file and cluster channels must differ.", call. = FALSE)
    cc <- .cluster_codes(mat[, cluster_channel], cluster_channel,
                         .label_table(fb))
    dictionary <- .split_annotation(cc$dictionary, cluster_channel, annotation)
    levels <- sort(unique(cc$codes))
    label <- as.character(dictionary$label[match(levels, dictionary$level)])
    clusters_of <- function(set) paste(set, collapse = ",")

    gid_level <- rep(NA_integer_, length(levels))
    if (length(groups)) {
      suffix <- vapply(groups, function(g) g$suffix, "")
      all_clusters <- unlist(lapply(groups, function(g) g$clusters))
      if (anyDuplicated(all_clusters))
        stop("Cluster(s) in several groups: ",
             fb_first(all_clusters[duplicated(all_clusters)]), call. = FALSE)
      absent <- setdiff(all_clusters, levels)
      if (length(absent))
        warning("Cluster(s) of the groups that hold no cell: ",
                fb_first(absent), call. = FALSE)
      for (k in seq_along(groups))
        gid_level[levels %in% groups[[k]]$clusters] <- k
      group_tag <- suffix
      group_label <- suffix
      group_clusters <- vapply(groups, function(g) clusters_of(g$clusters), "")
      rest <- levels[is.na(gid_level)]
      if (length(rest) && !is.null(remaining)) {
        suffix <- c(suffix, trimws(remaining))
        gid_level[is.na(gid_level)] <- length(suffix)
        group_tag <- suffix
        group_label <- suffix
        group_clusters <- c(group_clusters, clusters_of(rest))
      }
    } else {
      gid_level <- seq_along(levels)
      group_tag <- switch(
        name_by,
        name = .safe_label(label),
        id = as.character(levels),
        id_name = paste0(levels, "_", .safe_label(label))
      )
      group_label <- label
      group_clusters <- as.character(levels)
    }
    group_tag <- .safe_label(group_tag)
    K <- length(group_tag)
    if (anyDuplicated(tolower(group_tag)))
      stop("Two groups give the same name: ",
           fb_first(group_label[tolower(group_tag) %in%
                                  tolower(group_tag[duplicated(tolower(group_tag))])]),
           if (!length(groups) && name_by == "name")
             ". Name the clusters by number too (name_by = \"id_name\") or merge them.",
           call. = FALSE)
    gid_cell <- gid_level[match(cc$codes, levels)]
    group_table <- data.frame(
      group = group_label, tag = group_tag, clusters = group_clusters,
      cells = tabulate(gid_cell[!is.na(gid_cell)], K),
      stringsAsFactors = FALSE
    )
  }

  # the names of the files (the checks only when they name the files written)
  if (is.null(file_name_col)) {
    stem <- tools::file_path_sans_ext(basename(pheno$file_name))
  } else {
    if (!file_name_col %in% colnames(pheno))
      stop("Column '", file_name_col, "' not in pheno.", call. = FALSE)
    stem <- fb_text(pheno[[file_name_col]])
    if (by != "cluster" &&
        (anyNA(stem[unique(fidx)]) || any(!nzchar(stem[unique(fidx)]))))
      stop("Column '", file_name_col, "' has an empty name for a file of ",
           "the cells.", call. = FALSE)
  }
  stem <- .safe_label(stem)
  used <- tolower(stem[unique(fidx)])
  if (by != "cluster" && anyDuplicated(used))
    stop("Two files get the same name: ",
         fb_first(stem[unique(fidx)][used %in% used[duplicated(used)]]),
         call. = FALSE)

  # the channels written
  always <- c(file_channel, intersect("cell_no", channels),
              if (by_cluster) cluster_channel)
  wanted <- if (is.null(fcs_colnames)) channels else fcs_colnames
  absent <- setdiff(wanted, channels)
  if (length(absent))
    stop("Channel(s) not in the cells: ", fb_first(absent), call. = FALSE)
  if (!keep_analysis) {
    wanted <- setdiff(wanted, analysis_channels)
  } else if (!is.null(fcs_colnames)) {
    wanted <- c(wanted, intersect(analysis_channels, channels))
  }
  cols <- channels[channels %in% c(wanted, always)]

  # an FCS file cannot hold an empty value: the clusters are written by their
  # code (0 for empty), the other channels must be complete
  if (is.null(ff) && by_cluster) mat[, cluster_channel] <- cc$codes
  if (is.null(ff)) {
    empty <- cols[colSums(is.na(mat[, cols, drop = FALSE])) > 0]
    if (length(empty))
      stop("Empty value(s) in the channel(s) ", fb_first(empty), ", which an ",
           "FCS file cannot hold: leave them out of the channels to write.",
           call. = FALSE)
  }

  # what goes to which file
  select <- rep(TRUE, n)
  if (by_cluster) select <- !is.na(gid_cell)
  if (!any(select)) stop("No cell to write.", call. = FALSE)
  key <- (if (by == "cluster") 0 else fidx) * (K + 1) +
    (if (by == "file") 0 else gid_cell)
  rows <- split(which(select), key[select])
  rows <- rows[order(as.numeric(names(rows)))]
  key_out <- as.numeric(names(rows))
  f_out <- if (by == "cluster") rep(NA_integer_, length(rows)) else
    as.integer(key_out %/% (K + 1))
  g_out <- if (by == "file") rep(NA_integer_, length(rows)) else
    as.integer(key_out %% (K + 1))
  out_names <- switch(
    by,
    file = paste0(stem[f_out], ".fcs"),
    cluster = paste0(.safe_label(name), "_", group_table$tag[g_out], ".fcs"),
    file_cluster = paste0(stem[f_out], "_", group_table$tag[g_out], ".fcs")
  )
  twice <- tolower(out_names)
  if (anyDuplicated(twice))
    stop("Two outputs get the same file name: ",
         fb_first(out_names[twice %in% twice[duplicated(twice)]]),
         call. = FALSE)
  out_paths <- file.path(outdir, out_names)
  if (!overwrite && any(file.exists(out_paths)))
    stop("File(s) exist: ", fb_first(basename(out_paths[file.exists(out_paths)])),
         call. = FALSE)

  # write
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  written <- character(0)
  done <- FALSE
  on.exit(if (!done) unlink(written), add = TRUE)
  for (k in seq_along(rows)) {
    group <- if (is.na(g_out[k])) "all" else group_table$group[g_out[k]]
    if (is.null(ff)) {
      .split_write_cells(fb, mat, rows[[k]], cols, out_paths[k], group)
    } else {
      .split_write_source(ff, rows[[k]], cols, out_paths[k], group)
    }
    written <- c(written, out_paths[k])
    if (verbose)
      message(sprintf("wrote %s (%d cells)", out_names[k], length(rows[[k]])))
  }

  # tables
  manifest <- data.frame(
    output = out_names,
    file_no = if (by == "cluster") NA_integer_ else pheno$file_no[f_out],
    file = if (by == "cluster") NA_character_ else stem[f_out],
    group = if (by == "file") NA_character_ else group_table$group[g_out],
    clusters = if (by == "file") NA_character_ else group_table$clusters[g_out],
    cells = lengths(rows), stringsAsFactors = FALSE, row.names = NULL
  )
  files_used <- sort(unique(fidx))
  if (by_cluster) {
    tab <- table(
      factor(fidx[select], files_used), factor(gid_cell[select], seq_len(K))
    )
    counts <- data.frame(
      file_no = rep(pheno$file_no[files_used], times = K),
      file = rep(stem[files_used], times = K),
      group = rep(group_table$group, each = length(files_used)),
      cells = as.integer(tab), stringsAsFactors = FALSE
    )
  } else {
    counts <- data.frame(
      file_no = pheno$file_no[files_used], file = stem[files_used],
      group = NA_character_,
      cells = as.integer(tabulate(match(fidx, files_used), length(files_used))),
      stringsAsFactors = FALSE
    )
  }
  left_out <- sum(!select)
  if (left_out)
    warning(left_out, " cell(s) of clusters in no group were left out.",
            call. = FALSE)
  done <- TRUE
  list(
    files = written, manifest = manifest, counts = counts,
    groups = group_table, dictionary = dictionary
  )
}
