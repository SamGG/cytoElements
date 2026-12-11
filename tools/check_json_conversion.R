# Check that every flowBunch saved as an rds snapshot in a workspace converts to
# <name>-meta.json and its blocks without loss. Nothing in the workspace is
# written: each flowBunch is written again in a temporary folder, reopened and
# compared, slot by slot. Prints only the step folders and what differs, never
# the data.
#
# Usage, from the cytoflow folder (needs cytoElements >= 0.2.0 installed):
#   & "C:\ws291\r\bin\x64\Rscript.exe" cytoElements\tools\check_json_conversion.R <workspace folder>

suppressPackageStartupMessages(library(cytoElements))
args <- commandArgs(TRUE)
if (length(args) != 1 || !dir.exists(args[1]))
  stop("Give the folder of a workspace.", call. = FALSE)
if (packageVersion("cytoElements") < "0.2.0")
  stop("Install cytoElements 0.2.0 or later first.", call. = FALSE)

rds <- list.files(args[1], pattern = "-flowBunch[.]rds$", recursive = TRUE,
                  full.names = TRUE)
rds <- rds[!grepl("(^|/)[.]cytoflow/", rds)]
cat(length(rds), "rds snapshot(s) found\n\n")

# the step folder of a file, relative to the workspace, for the report
where <- function(f) {
  rel <- substring(normalizePath(f, winslash = "/"),
                   nchar(normalizePath(args[1], winslash = "/")) + 2)
  sub("/.*$", "", rel)
}

compare <- function(old, new) {
  problems <- character(0)
  for (s in c("pheno", "panel", "label", "histo", "procs", "input", "output")) {
    if (!identical(methods::slot(old, s), methods::slot(new, s)))
      problems <- c(problems, s)
  }
  strip <- function(o) o[setdiff(names(o), c("transforms", "revtransforms"))]
  if (!identical(strip(old@options), strip(new@options)))
    problems <- c(problems, "options")
  tr_old <- old@options$transforms
  tr_new <- new@options$transforms
  if (!setequal(names(tr_old), names(tr_new))) {
    problems <- c(problems, "transformations (channels)")
  } else {
    v <- c(-100, -1, 0, 1, 10, 1000, 1e5)
    same <- vapply(names(tr_old), function(ch) {
      isTRUE(all.equal(tr_old[[ch]](v), tr_new[[ch]](v))) &&
        isTRUE(all.equal(old@options$revtransforms[[ch]](v),
                         new@options$revtransforms[[ch]](v)))
    }, logical(1))
    if (!all(same)) problems <- c(problems, "transformations (values)")
  }
  if (!is.null(old@exprs)) {
    if (!identical(colnames(old@exprs), colnames(new@exprs)))
      problems <- c(problems, "cells (columns)")
    else if (!isTRUE(all.equal(as.data.frame(old@exprs),
                               as.data.frame(new@exprs), tolerance = 1e-6,
                               check.attributes = FALSE)))
      problems <- c(problems, "cells (values)")
  } else if (!is.null(new@exprs)) {
    problems <- c(problems, "cells (should be absent)")
  }
  problems
}

n_ok <- 0
for (f in rds) {
  step <- where(f)
  name <- sub("-flowBunch[.]rds$", "", basename(f))
  tmp <- tempfile("fbcheck")
  dir.create(tmp)
  res <- tryCatch({
    old <- suppressWarnings(suppressMessages(fb_open(
      name, dirname(f), from = "rdata", check_fcs = FALSE)))
    copy <- old
    copy@storage$dirn <- normalizePath(tmp, winslash = "/")
    suppressMessages(fb_write(copy, write_exprs = !is.null(old@exprs)))
    new <- suppressWarnings(suppressMessages(fb_open(
      name, tmp, from = "rdata", check_fcs = FALSE)))
    out <- compare(old, new)
    if (length(out)) paste("differs:", paste(out, collapse = ", ")) else "ok"
  }, error = function(e) paste("error:", conditionMessage(e)),
  finally = unlink(tmp, recursive = TRUE))
  if (identical(res, "ok")) n_ok <- n_ok + 1
  cat(sprintf("%-40s %s\n", step, res))
}
cat(sprintf("\n%d of %d converted without loss\n", n_ok, length(rds)))
