# Tiny synthetic FCS files, for the tests of the loading of cells. Temporary
# folders only.

# two FCS files of 2000 events; the CD3 value is the row of the event
# (+ 10000 for the second file)
make_event_files <- function(dir, names = c("a.fcs", "b.fcs")) {
  paths <- file.path(dir, names)
  for (k in seq_along(paths)) {
    m <- cbind(`FSC-A` = runif(2000), CD3 = seq_len(2000) + 10000 * (k - 1))
    flowCore::write.FCS(flowCore::flowFrame(m), paths[k])
  }
  npath(paths)
}

events_by_file <- function(fb) split(fb@exprs$CD3, fb@exprs$file_no)

# a flowBunch of the two files above, without compensation
fb_two_files <- function(dir) {
  fb <- fb_for(dir, dir, make_event_files(dir))
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3"), antigen = c("FSC-A", "CD3")
  )
  fb@pheno$sample_id <- c("sa", "sb")
  fb@options$do_compensate <- FALSE  # the synthetic files have no matrix
  fb
}

load_serial <- function(fb, ...) {
  suppressMessages(fb_load_cells(fb, seed = 11L, verbose = 0, ...))
}

load_parallel <- function(fb, ...) {
  suppressMessages(fb_load_cells_parallel(
    fb, seed = 11L, BPPARAM = BiocParallel::SerialParam(), verbose = 0, ...
  ))
}
