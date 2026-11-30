#' Allocate a balanced, weighted sample of cells across files
#'
#' @description
#' Computes how many cells to draw from each file so that a total of \code{N}
#' cells is split across a hierarchical design (batch > condition > file). By
#' default the split is equal at each level, so every batch and every condition
#' within a batch gets the same number of cells. Optional weights at the batch,
#' condition and file level change these proportions. When a file holds fewer
#' cells than its share, all of its cells are taken, and the shortfall goes to
#' the other files of the same cell in proportion to their weights.
#'
#' With a flowBunch, the counts are written to the pheno table, in the column
#' \code{sampling_counts_<suffix>}, and the flowBunch is returned. With a data
#' frame, the data frame is returned with the counts and their details.
#'
#' @details
#' \strong{Allocation.} The expected number of cells for file \eqn{i} in batch
#' \eqn{b} and condition \eqn{c} is
#' \deqn{n_i = N \cdot \frac{w_b}{\sum w_b} \cdot
#'       \frac{w_c}{\sum_{c \in b} w_c} \cdot
#'       \frac{w_i}{\sum_{i \in (b,c)} w_i}}
#' Condition weights are renormalised over the conditions present in each
#' batch. File weights are renormalised within each batch x condition cell.
#'
#' \strong{Rounding.} Each split is rounded to whole numbers with the
#' largest-remainder method: every share is rounded down, and the missing units
#' go to the largest fractional parts, with ties broken at random. Cell and
#' batch totals therefore add up exactly to \code{N}.
#'
#' \strong{Capacity limits.} Within a cell, files that reach their capacity
#' (count equal to the number of cells of the file) are flagged, and their unmet
#' share is redistributed among the remaining files with weight > 0,
#' proportionally to their weights. The process repeats until the cell target is
#' met. Files with weight 0 are never used, even as a fallback. The shortfall is
#' never moved to another cell, so that the share of each batch and condition is
#' the one asked for: when a cell cannot supply its share, the function stops
#' and tells the largest \code{N} the design can give.
#'
#' \strong{Incomplete designs.} When some batch x condition combinations are
#' missing, batch totals stay equal (or follow \code{batch_w}), but the
#' condition mix differs between batches, so batch is confounded with
#' condition. \code{incomplete} controls what happens: \code{"warn"} goes ahead
#' and warns, \code{"stop"} raises an error, and \code{"common"} keeps only the
#' conditions present in every batch (files of other conditions get a count of
#' 0 and \code{NA} for the capacity flag).
#'
#' \strong{Turning levels off.} Setting \code{batch_col} and/or \code{cond_col}
#' to \code{NULL} treats all files as one batch and/or one condition, labelled
#' \code{"(all)"}. With both set to \code{NULL}, \code{N} is split directly
#' across files according to the file weights only. Weight vectors for a level
#' that is turned off are ignored, with a message.
#'
#' @param obj A flowBunch object or a data frame with one row per file (the
#'   pheno table).
#' @param N Integer. Total number of cells to draw.
#' @param n_col Character. Name of the column holding the number of cells in
#'   each file (whole numbers, >= 0). Default \code{"TOT"}.
#' @param batch_col Character or \code{NULL}. Name of the batch column
#'   (character, factor or numeric). \code{NULL} means no batch level. Default
#'   \code{"batch"}.
#' @param cond_col Character or \code{NULL}. Name of the condition column.
#'   \code{NULL} means no condition level. Default \code{"condition"}.
#' @param w_col Character or \code{NULL}. Name of a numeric column of file
#'   weights, >= 0, applied within each batch x condition cell. \code{NULL}
#'   (default) means equal weights.
#' @param batch_w Named numeric vector of batch weights (>= 0), with names
#'   matching the batch labels. Only ratios matter. \code{NULL} (default) means
#'   equal weights. Extra names are ignored, and missing names raise an error.
#' @param cond_w Named numeric vector of condition weights (>= 0), with names
#'   matching the condition labels. The same vector applies in every batch.
#'   \code{NULL} (default) means equal weights.
#' @param incomplete One of \code{"warn"} (default), \code{"stop"} or
#'   \code{"common"}. What to do when some batch x condition combinations are
#'   missing (see Details).
#' @param seed Integer or \code{NULL}. Random seed, used only to break rounding
#'   ties, so the same seed gives the same plan.
#' @param suffix Character. For a flowBunch only: the name of the design, used
#'   in the names of the pheno columns (letters, digits, \code{.}, \code{_} and
#'   \code{-}). The column \code{sampling_counts_<suffix>} must not exist.
#' @param details Logical. For a flowBunch only: also write the columns
#'   \code{sampling_ideal_<suffix>} and \code{sampling_full_<suffix>} (see
#'   Value). Default \code{FALSE}: only the counts are written.
#'
#' @return For a data frame, the input with three extra columns:
#' \describe{
#'   \item{\code{n_ideal}}{Weighted target for the file before rounding and
#'     capacity limits (2 decimals). \code{NA} for files excluded by
#'     \code{incomplete = "common"}.}
#'   \item{\code{n_pick}}{Integer. Number of cells to draw from the file.}
#'   \item{\code{capacity_reached}}{Logical. \code{TRUE} if all cells of the
#'     file are taken; \code{NA} for excluded files.}
#' }
#' and the attribute \code{"cell_totals"}, a batch x condition matrix of
#' allocated totals, for checking. For a flowBunch, the flowBunch with the pheno
#' columns \code{sampling_counts_<suffix>} (\code{n_pick}) and, with
#' \code{details}, \code{sampling_ideal_<suffix>} (\code{n_ideal}) and
#' \code{sampling_full_<suffix>} (\code{capacity_reached}), and a line in its
#' history.
#'
#' @section Statistical notes:
#' Files, not cells, are the experimental units: cells from the same file are
#' correlated. Analyse the drawn cells with a random file effect, e.g.
#' \code{lme4::lmer(y ~ batch * condition + (1 | file))}, and compare batches
#' within condition, e.g. \code{emmeans::emmeans(m, pairwise ~ batch | condition)}.
#'
#' Unequal weights make the sample deliberately non-representative. For pooled
#' descriptive estimates, weight each cell by the number of cells of its file
#' divided by its count (inverse selection fraction). To keep batches
#' comparable, keep the same \code{cond_w} for all batches (as this function
#' does) and avoid unequal \code{batch_w} unless needed.
#'
#' When many files reach their capacity, the actual proportions differ from the
#' weights. Compare the counts with \code{n_ideal}.
#'
#' @examples
#' tab <- data.frame(
#'   batch     = rep(c("B01", "B02", "B03"), times = c(10, 10, 20)),
#'   condition = c(rep(c("C01", "C02"), each = 5),
#'                 rep("C01", 8), rep("C02", 2),
#'                 rep("C01", 8), rep("C02", 12)),
#'   TOT       = rep(c(1000, 6000, 2000), times = c(10, 10, 20))
#' )
#'
#' # Equal split: 12000 / 3 batches / 2 conditions = 2000 per cell
#' res <- fb_alloc_files(tab, N = 12000, seed = 42)
#' attr(res, "cell_totals")
#'
#' # Weighted: C02 gets 2/3 of each batch, three B03 files count double
#' tab$w <- 1
#' tab$w[tab$batch == "B03" & tab$condition == "C02"][1:3] <- 2
#' res_w <- fb_alloc_files(tab, N = 12000, w_col = "w",
#'                         cond_w = c(C01 = 1, C02 = 2), seed = 42)
#' head(res_w[res_w$batch == "B03", ], 12)
#'
#' # Incomplete design: keep only conditions present in every batch
#' tab_inc <- tab[!(tab$batch == "B02" & tab$condition == "C01"), ]
#' res_c <- fb_alloc_files(tab_inc, N = 6000, incomplete = "common", seed = 42)
#' attr(res_c, "cell_totals")
#'
#' # No grouping: split N across files by file weight only
#' res_0 <- fb_alloc_files(tab, N = 12000, batch_col = NULL, cond_col = NULL,
#'                         w_col = "w", seed = 42)
#' sum(res_0$n_pick)
#'
#' @importFrom checkmate assertCount assertDataFrame assertString
#' @importFrom stats setNames runif
#' @export
fb_alloc_files <- function(
    obj,
    N,
    n_col = "TOT",
    batch_col = "batch",
    cond_col = "condition",
    w_col = NULL,
    batch_w = NULL,
    cond_w = NULL,
    incomplete = c("warn", "stop", "common"),
    seed = NULL,
    suffix = NULL,
    details = FALSE
) {
  incomplete <- match.arg(incomplete)
  assertCount(N, positive = TRUE)
  is_fb <- inherits(obj, "flowBunch")
  if (is_fb) {
    assertString(suffix, pattern = "^[A-Za-z0-9._-]+$")
    counts_col <- paste0("sampling_counts_", suffix)
    if (counts_col %in% colnames(obj@pheno))
      stop("The pheno table already has a column '", counts_col, "'.",
           call. = FALSE)
    df <- obj@pheno
  } else {
    assertDataFrame(obj)
    df <- obj
  }
  res <- alloc_files_df(
    df, N, n_col, batch_col, cond_col, w_col, batch_w, cond_w, incomplete, seed
  )
  if (!is_fb) return(res)
  pheno <- obj@pheno
  pheno[[counts_col]] <- res$n_pick
  if (details) {
    pheno[[paste0("sampling_ideal_", suffix)]] <- res$n_ideal
    pheno[[paste0("sampling_full_", suffix)]] <- res$capacity_reached
  }
  obj@pheno <- pheno
  obj@histo[[length(obj@histo) + 1]] <- paste0(
    Sys.time(), " Sampling counts '", suffix, "': N = ", N, ", ", nrow(pheno),
    " files, seed ", if (is.null(seed)) "none" else seed
  )
  obj
}


# The allocation itself, on a data frame. See fb_alloc_files for the arguments.
alloc_files_df <- function(
    df,
    N,
    n_col,
    batch_col,
    cond_col,
    w_col,
    batch_w,
    cond_w,
    incomplete,
    seed
) {
  if (!is.null(seed)) set.seed(seed)

  if (is.null(batch_col) && !is.null(batch_w)) {
    message("batch_col is NULL: batch_w ignored.")
    batch_w <- NULL
  }
  if (is.null(cond_col) && !is.null(cond_w)) {
    message("cond_col is NULL: cond_w ignored.")
    cond_w <- NULL
  }

  cols <- c(n_col, batch_col, cond_col, w_col)
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(
    "Column(s) not found: ", paste(miss, collapse = ", "),
    "\nAvailable: ", paste(names(df), collapse = ", "), call. = FALSE)
  if (anyNA(df[cols])) stop(
    "Missing values in input columns.", call. = FALSE)
  if (!is.numeric(df[[n_col]])) stop(
    n_col, " must be numeric.", call. = FALSE)
  if (any(df[[n_col]] < 0 | df[[n_col]] != round(df[[n_col]]))) stop(
    n_col, " must hold whole numbers >= 0.", call. = FALSE)

  # ---- helpers ----
  # Validate a named weight vector against the labels it must cover
  get_w <- function(w, lev, what) {
    if (is.null(w))
      return(setNames(rep(1, length(lev)), lev))
    if (is.null(names(w)))
      stop(what, " weights must be a named vector.", call. = FALSE)
    m <- setdiff(lev, names(w))
    if (length(m))
      stop(what, " weights missing for: ", paste(m, collapse = ", "),
           call. = FALSE)
    w <- w[lev]
    if (any(!is.finite(w) | w < 0))
      stop(what, " weights must be finite and >= 0.", call. = FALSE)
    return(w)
  }
  # Integer split of `total` proportional to w (largest remainder, random ties)
  split_w <- function(total, w) {
    if (total == 0)
      return(numeric(length(w)))
    if (sum(w) <= 0)
      stop("All weights are zero where cells are required.", call. = FALSE)
    q <- total * w / sum(w)
    t <- floor(q)
    r <- total - sum(t)
    if (r > 0) {
      frac <- q - t
      frac[w == 0] <- -Inf
      o <- order(-frac, runif(length(w)))[seq_len(r)]
      t[o] <- t[o] + 1
    }
    t
  }
  # Weighted split across files with capacity limits and weighted redistribution
  alloc_weighted <- function(cap, w, total) {
    k <- numeric(length(cap))
    remaining <- total
    active <- cap > 0 & w > 0
    while (remaining > 0) {
      a <- numeric(length(cap))
      a[active] <- split_w(remaining, w[active])
      add <- pmin(a, cap - k)
      k <- k + add
      remaining <- remaining - sum(add)
      active <- active & k < cap
    }
    k
  }

  # ---- data ----
  b <- if (is.null(batch_col)) {
    rep("(all)", nrow(df))
  } else {
    as.character(df[[batch_col]])
  }
  cnd <- if (is.null(cond_col)) {
    rep("(all)", nrow(df))
  } else {
    as.character(df[[cond_col]])
  }
  cap <- df[[n_col]]
  wr <- if (is.null(w_col)) rep(1, nrow(df)) else df[[w_col]]
  if (!is.numeric(wr) || any(wr < 0))
    stop("File weights must be numeric and >= 0.", call. = FALSE)

  # ---- design completeness ----
  present <- table(b, cnd) > 0
  keep_c <- colnames(present)
  if (!all(present)) {
    holes <- which(!present, arr.ind = TRUE)
    msg <- paste0(
      "Incomplete design, missing batch / condition: ",
      paste(rownames(present)[holes[, 1]], colnames(present)[holes[, 2]],
            sep = " / ", collapse = ", "))
    if (incomplete == "stop")
      stop(msg, call. = FALSE)
    if (incomplete == "warn")
      warning(
        msg, "\nCondition mix differs between batches: batch comparisons ",
        "are confounded with condition.", call. = FALSE)
    if (incomplete == "common") {
      keep_c <- colnames(present)[colSums(!present) == 0]
      if (!length(keep_c))
        stop("No condition is present in every batch.", call. = FALSE)
      message(msg, "\nKeeping only conditions present in all batches: ",
              paste(keep_c, collapse = ", "))
    }
  }
  use <- cnd %in% keep_c

  # ---- hierarchical weighted allocation ----
  batches <- sort(unique(b[use]))
  wb <- get_w(batch_w, batches, "Batch")
  wc0 <- get_w(cond_w, sort(unique(cnd[use])), "Condition")
  Tb <- setNames(split_w(N, wb), batches)

  # The largest N the design can give, for the error message: each cell holds
  # a share of N, so N cannot exceed the cells it can supply divided by it
  # (shares before rounding, hence "about").
  largest_n <- function() {
    best <- Inf
    where <- ""
    for (bb in batches) {
      cs <- sort(unique(cnd[use & b == bb]))
      for (cc in cs) {
        idx <- which(use & b == bb & cnd == cc)
        share <- wb[[bb]] / sum(wb) * wc0[[cc]] / sum(wc0[cs])
        supply <- sum(cap[idx][wr[idx] > 0])
        if (is.finite(share) && share > 0 && supply / share < best) {
          best <- supply / share
          where <- paste(bb, cc, sep = " / ")
        }
      }
    }
    list(n = floor(best), cell = where)
  }

  n_pick <- numeric(nrow(df))
  n_ideal <- rep(NA_real_, nrow(df))
  for (bb in batches) {
    cs <- sort(unique(cnd[use & b == bb]))
    Tc <- split_w(Tb[[bb]], wc0[cs])
    for (j in seq_along(cs)) {
      idx <- which(use & b == bb & cnd == cs[j])
      if (Tc[j] == 0) {
        n_ideal[idx] <- 0
        next
      }
      cap_ok <- sum(cap[idx][wr[idx] > 0])
      if (Tc[j] > cap_ok) {
        lim <- largest_n()
        stop(sprintf(
          paste0("N = %d is too large: cell %s / %s needs %d cells but its ",
                 "files with weight > 0 hold only %d. The largest N this ",
                 "design can give is about %d (limited by %s)."),
          N, bb, cs[j], Tc[j], cap_ok, lim$n, lim$cell), call. = FALSE)
      }
      n_ideal[idx] <- Tc[j] * wr[idx] / sum(wr[idx])
      n_pick[idx] <- alloc_weighted(cap[idx], wr[idx], Tc[j])
    }
  }

  out <- df
  out$n_ideal <- round(n_ideal, 2)  # weighted target before capacity limits
  out$n_pick <- as.integer(n_pick)
  out$capacity_reached <- ifelse(use, out$n_pick >= cap, NA)
  attr(out, "cell_totals") <-
    tapply(out$n_pick, list(Batch = b, Condition = cnd), sum)
  out
}
