# Random draws of the events of the FCS files, shared by the loaders and the
# exporter. The draws use their own generator (Mersenne-Twister, rejection
# sampling) and leave the random numbers of the session as they were: the same
# seed gives the same events in the serial loader, in the parallel loader (where
# BiocParallel changes the kind of random numbers inside its tasks) and in
# the export.


# evaluate `code` with a seed, with the generator described above
.with_draw_seed <- function(seed, code) {
  withr::with_seed(
    seed, code, .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection"
  )
}


# one seed per file_no, drawn from the master seed: a file keeps its seed when
# the rows of pheno are sorted
.file_seeds <- function(seed, n) {
  .with_draw_seed(seed, sample.int(2^15, n))
}


# The indices of the events to keep in a file of n_events events: n of them,
# drawn at random and sorted (the acquisition order is kept). All the events
# when n is not smaller than n_events. With strict = TRUE, asking more than the
# file holds is an error.
.draw_events <- function(n_events, n, seed, strict = FALSE, what = "the file") {
  if (strict && n > n_events) {
    stop(sprintf(
      "%s holds %d events, fewer than the %d planned: was it changed?",
      what, n_events, n
    ), call. = FALSE)
  }
  if (n >= n_events) return(seq_len(n_events))
  .with_draw_seed(seed, sort(sample.int(n_events, n)))
}


# The number of cells planned for each row of pheno, from a column of counts
# (whole numbers >= 0, no missing value).
.counts_from_pheno <- function(fb, counts_col) {
  checkmate::assertString(counts_col, null.ok = FALSE)
  if (!counts_col %in% colnames(fb@pheno))
    stop("Column '", counts_col, "' is not in pheno.", call. = FALSE)
  n <- fb@pheno[[counts_col]]
  if (!is.numeric(n) || anyNA(n) || any(n < 0) || any(n != round(n)))
    stop("Column '", counts_col, "' must hold whole numbers >= 0, with no ",
         "empty cell.", call. = FALSE)
  as.integer(n)
}
