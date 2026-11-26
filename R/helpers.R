#' @title get_channel_idx
#'
#' @description Get the indices of channel names in a flowFrame. It tries to
#'   match them against names, desc of the flowFrame and guess_antigen(desc).
#'
#' @param channel_names Character vector of channel names to look for.
#' @param ff The flowFrame.
#' @param verbose Logical.
#'
#' @examples
#' \dontrun{
#' fcs.loc <- system.file("extdata",package="flowCore")
#' samp <- read.flowSet(dir = fcs.loc, pattern = "0+")
#' }
#'
#' @importFrom flowCore colnames
#' @export

get_channel_idx <- function(
  channel_names,
  ff,
  verbose = getOption("verbose")
) {
  stopifnot(!missing(channel_names))
  stopifnot(inherits(ff, "flowFrame"))
  pd <- pData(parameters(ff))
  df <- data.frame(
    coln = match(channel_names, pd$name),
    chnn = match(channel_names, pd$desc),
    antn = match(channel_names, guess_antigen(pd$desc))
  )
  apply(df, 1, function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA)
    x <- unique(x)
    if (length(x) == 1) return(x) else return(0)
  })
}


#' @title guess_ok
#'
#' @description Guess elements of x that do not include any forbidden pattern. A
#'   grep search of each forbidden pattern in x is carried out. Position of
#'   elements of x are returned if none of the patterns matched the
#'   corresponding element.
#'
#' @param x character vector (channel descriptions for example).
#' @param forbidden character vector of patterns to exclude.
#'
#' @return A vector of the positions of its first argument not found in its
#'   second argument.
#'
#' @examples
#' guess_ok(c(LETTERS[1:5], "TUYDJJ"), c("A", "D"))
#' guess_ok(c(LETTERS[1:5], "CD8_Time"), "Time")
#'
#' @importFrom checkmate assertCharacter
#' @export
guess_ok <- function(
    x,
    forbidden
) {
  assertCharacter(x)
  assertCharacter(forbidden)
  excluded <- NULL
  for (patt in forbidden)
    excluded <- unique(c(excluded, grep(patt, x, ignore.case = TRUE)))
  setdiff(seq_along(x), excluded)
}

#' @title guess_antigen
#'
#' @description Guess antigens name using channels description. It mainly
#'   ignores Time, Center... channels and removes numerical values at the
#'   beginning of the strings (e.g. "144Nd_" is removed).
#'
#' @param fcs_desc character vector with the description column of a FCS file.
#'
#' @examples
#' \dontrun{
#' fcs.loc <- system.file("extdata",package="flowCore")
#' samp <- read.flowSet(path = fcs.loc, pattern = "0+")
#' pd <- pData(parameters(samp[[1]]))
#' guess_antigen(pd$desc)
#' }
#'
#' @export
guess_antigen <- function(
    fcs_desc
) {
  ok <- guess_ok(
    fcs_desc,
    c( "Time", "Event_length", "Center", "Offset", "Width", "Residual"))
  fcs_desc[ok] <- gsub("^\\d+.+?_", "", fcs_desc[ok])
  fcs_desc
}

#' @title which_are_scatter
#'
#' @description Identify channels that are scatter channels and should be transformed
#'   linearly (e.g., FSC, SSC). These are physical light-scatter measurements, not
#'   biological markers.
#'
#' @param desc character vector with the description column of a FCS file.
#'
#' @return a vector of positions of channels that require linear
#'   transformation.
#'
#' @examples
#' which_are_scatter(c("FSC-H", "FSC-A", "SSC-H", "CD4"))
#'
#' @importFrom checkmate assertCharacter
#' @export
which_are_scatter <- function(
    desc
) {
  assertCharacter(desc)
 # Match FSC / SSC (any channel suffix: -H, -A, -W, etc.)
  which( grepl("^FSC", toupper(desc)) | grepl("^SSC", toupper(desc)) )
}

#' @title which_is_marker
#'
#' @description Identify channels that correspond to biological markers
#'   (e.g., CD4, CD8). These are the channels that receive the default
#'   transformation.
#'
#' @param desc character vector with the description column of a FCS file or
#'   the extracted antigens.
#'
#' @return a vector of positions of antigens matching none of the unwanted
#'   patterns.
#'
#' @examples
#' which_is_marker(c("CD4", "CD8", "190BCKG"))
#'
#' @importFrom checkmate assertCharacter
#' @export
which_is_marker <- function(
  desc
) {
  assertCharacter(desc)
 # Exclude some channels
  idx <- guess_ok(
    desc,
    c("time", "length", "barcode", "BCKG", "Live", "Dead",
      "DNA[12]", "Center", "Offset", "Width", "Residual"))
 # Exclude scatter channels
  setdiff( idx, which_are_scatter(desc) )
}

#' @title guess_match
#'
#' @description Guess the position of each x (typically an antigen name) in the
#'   look up table of targets (typically channel description or FCS column
#'   names). It uses the match function that requires an exact and complete
#'   equality of each character of the query and the target.
#'
#' @param x character vector of queries to match the look up table.
#' @param lut character vector constituting the look up table (aka targets).
#' @param without_duplicates Logical flag to consider duplicates in look up
#'   table as improper matches.
#'
#' @return a vector of length of the query. Each value is the matched position
#'   of the query in the look up table. The incomparable attribute holds the
#'   duplicated target names that were excluded using the incomparable argument
#'   of the match function. The duplicated attribute is logical whether each
#'   target is duplicated or not.
#'
#' @examples
#' guess_match(c("CD4", "CD8"), c("CD19", "CD4", "CD8", "CD45"))
#'
#' @importFrom checkmate assertCharacter
#' @export
guess_match <- function(
    x,
    lut,
    without_duplicates = TRUE
) {
  assertCharacter(x)
  assertCharacter(lut)
  assertLogical(without_duplicates)
  dupli <- duplicated(lut) | duplicated(lut, fromLast = TRUE)
  incomp <- if (without_duplicates) lut[dupli] else NULL
  found <- match(x, lut, incomparables = incomp)
  structure(found, incomparables = incomp, duplicated = dupli)
}


#' @title guess_match_channels
#'
#' @description Guess the position of each channel (typically an antigen name)
#'   in the look up tables of channel names and channel descriptions.
#'
#' @param fb a flowBunch.
#' @param channels character vector of channels to look for.
#'
#' @return a vector of length of the query. Each value is the matched position
#'   of the query in one of the look up tables.
#'
#' @importFrom checkmate assertClass assertCharacter
#' @export
guess_match_channels <- function(
    fb,
    channels
) {
  assertClass(fb, "flowBunch")
  assertCharacter(channels, min.len = 1, min.chars = 3)
  for (lut in list(fb@panel$fcs_colname,
                   fb@panel$antigen,
                   gsub("^\\d+.+?_", "", fb@panel$fcs_colname),
                   gsub("^\\d+.+?_", "", fb@panel$antigen))) {
    found <- guess_match(channels, lut)
    if (!any(is.na(found))) break
  }
  return(found)
}


#' @title ch_extract_regex
#'
#' @description Extract a substring from each string using a regex pattern.
#'   If the pattern contains parentheses it is treated as a regex with a
#'   capture group and wrapped as `^.*?(pattern).*`. If it does not contain
#'   parentheses it is treated as a literal string and wrapped as
#'   `^(pattern).*`.
#'
#' @param x A character vector.
#' @param pattern A character string. If it contains parentheses it is treated
#'   as a regex with a capture group. Otherwise it is treated as a literal
#'   string and wrapped in a capture group.
#' @param perl Logical. Pass to `sub`. Default is `TRUE`.
#'
#' @return A character vector with the captured substring for each element,
#'   or `NA` where the pattern does not match.
#'
#' @examples
#' ch_extract_regex(c("CD4_FITC", "CD8_PE"), "(CD\\d+)")
#' ch_extract_regex(c("CD4_FITC", "CD8_PE"), "CD\\d+")
#' ch_extract_regex(c("CD4_FITC", "CD8_PE"), "CD4_")
#'
#' @export
ch_extract_regex <- function(x, pattern, perl = TRUE, ...) {
  stopifnot(is.character(x))
  stopifnot(is.character(pattern) && length(pattern) == 1)

  if (grepl("\\(", pattern)) {
    # Already a regex with a capture group — wrap with ^.*? / .*
    regex <- paste0("^.*?", pattern, ".*")
  } else {
    # No parens — wrap in a capture group
    regex <- paste0("^.*?(", pattern, ").*")
  }

  sub(regex, "\\1", x, perl = perl, ...)
}


#' @title ch_identify_prefix_suffix
#'
#' @description Identify the longest common prefix and suffix shared by all
#'   strings in a character vector, and optionally strip them.
#'
#' @param x A character vector.
#' @param strip Logical. If `TRUE`, remove the common prefix and suffix from
#'   each string. Default is `FALSE`.
#'
#' @return If `strip = FALSE`, a named list with `prefix` and `suffix` elements.
#'   If `strip = TRUE`, the character vector with the common prefix and suffix
#'   removed from each element.
#'
#' @examples
#' x <- c("CD4_FITC", "CD4_PE", "CD4_APCCy7")
#' ch_identify_prefix_suffix(x)       # prefix: "CD4_"
#' ch_identify_prefix_suffix(x)       # suffix: ""
#' ch_identify_prefix_suffix(x, TRUE) # c("FITC", "PE", "APCCy7")
#'
#' y <- c("FSC-A", "FSC-H", "FSC-W")
#' ch_identify_prefix_suffix(y, TRUE) # c("A", "H", "W")
#'
#' @export
ch_identify_prefix_suffix <- function(
  x,
  strip = FALSE
) {
  stopifnot(is.character(x))

  n <- length(x)
  if (n == 0) return(list(prefix = "", suffix = "", stripped = character()))

  # Remove NA values for detection
  valid <- x[!is.na(x)]
  if (length(valid) == 0) return(list(prefix = "", suffix = "", stripped = x))

  # Find common prefix
  prefix_len <- nchar(valid[1])
  for (i in seq_along(valid)[-1]) {
    str_i <- valid[i]
    common <- 0L
    min_len <- min(prefix_len, nchar(str_i))
    for (j in seq_len(min_len)) {
      if (substr(valid[1], j, j) == substr(str_i, j, j)) {
        common <- j
      } else {
        break
      }
    }
    prefix_len <- common
    if (prefix_len == 0) break
  }

  # Find common suffix
  suffix_len <- 0L
  for (i in seq_along(valid)[-1]) {
    str_i <- valid[i]
    s1_len <- nchar(valid[1])
    s2_len <- nchar(str_i)
    common <- 0L
    max_common <- min(prefix_len, s1_len, s2_len)
    for (k in seq_len(max_common)) {
      end1 <- s1_len - k + 1L
      end2 <- s2_len - k + 1L
      if (substr(valid[1], end1, end1) == substr(str_i, end2, end2)) {
        common <- k
      } else {
        break
      }
    }
    suffix_len <- common
  }

  # Suffix cannot overlap with prefix
  min_total <- min(nchar(valid))
  if (prefix_len + suffix_len > min_total) {
    suffix_len <- max(0L, min_total - prefix_len)
  }

  prefix <- if (prefix_len > 0)
    substr(valid[1], 1, prefix_len) else ""
  suffix <- if (suffix_len > 0)
    substr(valid[1], nchar(valid[1]) - suffix_len + 1L, nchar(valid[1])) else ""

  result <- list(prefix = prefix, suffix = suffix)

  if (strip) {
    stripped <- x
    valid_idx <- !is.na(stripped)
    if (prefix_len > 0) {
      stripped[valid_idx] <- substr(
        stripped[valid_idx],
        prefix_len + 1L,
        nchar(stripped[valid_idx]) - suffix_len
      )
    } else if (suffix_len > 0) {
      stripped[valid_idx] <- substr(
        stripped[valid_idx],
        1L,
        nchar(stripped[valid_idx]) - suffix_len
      )
    }
    result$stripped <- stripped
  }

  return(result)
}
