# Results of an analysis as .npy files: round trips, and files refused.

test_that("a reduction round-trips as float32 with its NaN", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "umap_1.npy")
  x <- cbind(c(1.5, -20.25, NA, 3), c(0.1, 2, 7, NaN))
  .npy_write(x, f)
  y <- .npy_read(f)
  expect_true(is.matrix(y))
  expect_identical(dim(y), dim(x))
  expect_equal(y, x, tolerance = 1e-6)
  expect_identical(which(is.na(y)), which(is.na(x)))
  expect_false(file.exists(paste0(f, ".tmp")))
  # the data starts at a multiple of 64 bytes
  expect_identical((file.size(f) - 4 * length(x)) %% 64, 0)
})

test_that("a clustering round-trips as int32", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "phenograph.npy")
  x <- c(0L, 1L, 12L, 2147483647L, 3L)
  .npy_write(x, f)
  expect_identical(.npy_read(f), x)
  expect_error(.npy_write(c(1L, NA), f), "cannot hold NA")
  expect_error(.npy_write(c("a", "b"), f), "double or integer")
})

test_that("an empty array round-trips", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "empty.npy")
  .npy_write(integer(0), f)
  expect_identical(.npy_read(f), integer(0))
  .npy_write(matrix(numeric(0), 0, 2), f)
  expect_identical(dim(.npy_read(f)), c(0L, 2L))
})

test_that("row order and float64 written by numpy are read", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "c_order.npy")
  header <- "{'descr': '<f8', 'fortran_order': False, 'shape': (2, 3), }"
  pad <- (64 - (10 + nchar(header) + 1) %% 64) %% 64
  header <- paste0(header, strrep(" ", pad), "\n")
  con <- file(f, "wb")
  writeBin(c(.npy_magic, as.raw(c(1, 0))), con)
  writeBin(nchar(header), con, size = 2, endian = "little")
  writeBin(charToRaw(header), con)
  writeBin(c(1, 2, 3, 4, 5, 6), con, size = 8, endian = "little")
  close(con)
  expect_identical(.npy_read(f), matrix(c(1, 2, 3, 4, 5, 6), 2, byrow = TRUE))
})

test_that("damaged files are refused", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "x.npy")
  .npy_write(c(1, 2, 3), f)
  bytes <- readBin(f, "raw", file.size(f))
  writeBin(bytes[seq_len(length(bytes) - 2)], f)
  expect_error(.npy_read(f), "truncated")
  writeBin(c(bytes, as.raw(0)), f)
  expect_error(.npy_read(f), "extra bytes")
  writeBin(charToRaw("not an array"), f)
  expect_error(.npy_read(f), "signature")
})
