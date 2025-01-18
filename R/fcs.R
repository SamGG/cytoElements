#' Simplify a FCS file
#'
#' The function \code{fcs_simplify} aims to keep FCS file as simple as possible.
#' The currently defined action removes flowCore_ keywords from the header of
#' the given FCS file. It works in place, i.e. writing the changed header in the
#' file on disk. Please make a copy of the original file before using.
#'
#' @name fcs_simplify
#'
#' @param filename a file name.
#' @param mode a list of actions; currently only "removeFlowCoreKeywords".
#' @param emptyValue see read.FCS documentation.
#'
#' @return None.
#'
#' @author S. Granjeaud
#'
#' @examples
#' fname <- system.file("extdata", "0877408774.B08", package = "flowCore")
#' fcs_simplify(fname)
#' @export
fcs_simplify <- function(
    filename,
    mode = list("removeFlowCoreKeywords"),
    emptyValue = TRUE
) {
  if (mode[[1]] == "removeFlowCoreKeywords") {
    # Open and read
    con <- file(filename, open="r+b")
    on.exit(close(con))
    # HEADER
    offsets <- flowCore:::findOffsets(con)
    begTxt <- offsets["textstart"]
    endTxt <- offsets["textend"]
    # Delimiter
    seek(con, begTxt)
    delim <- readChar(con, 1)
    # TEXT aka keywords
    txt <- flowCore:::readFCStext(con, offsets)
    kwd <- as.list(txt)
    # Remove flowCore parameters from keywords
    removed <- FALSE
    idx <- grep("transformation", names(kwd))
    if (length(idx)) {
      kwd[["transformation"]] <- NULL
      removed <- TRUE
    }
    idx <- grep("flowCore_$P\\d+Rmin", names(kwd), perl = TRUE)
    if (length(idx)) {
      kwd[[idx]] <- NULL
      removed <- TRUE
    }
    idx <- grep("flowCore_$P\\d+Rmax", names(kwd), perl = TRUE)
    if (length(idx)) {
      kwd[[idx]] <- NULL
      removed <- TRUE
    }
    # Update header, fill up and write
    if (removed) {
      ctxt <- flowCore:::collapseDesc(kwd, npar = 0, delimiter = "|")
      lenTxt <- endTxt - begTxt + 1
      padTxt <- lenTxt - nchar(ctxt, "bytes")
      if (padTxt > 0) ctxt <- paste0(ctxt, rep(" ", padTxt))
      seek(con, 0)
      offsets <- c(begTxt, endTxt, datastart, dataend, 0,0)
      writeFCSheader(con, offsets)
      writeChar(ctxt, con, eos=NULL)
      message("flowCore keywords removed.")
    } else {
      message("No change.")
    }
  }
}


#' Display the hexadecimal canonical view of a file part
#'
#' Display the hexadecimal canonical view of a file part. The view consists in
#' three parts. On each line, the first is the position, next the hexadecimal
#' view, finally the character/ASCCI view.
#'
#' @param start  byte position; 0 means the first byte. If -1, target TEXT of
#'   FCS.
#' @param nbytes  number of bytes to display.
#' @param replaceChar  character that are not ASCII and could not be displayed
#'   are replaced by the is character.
#'
#' @return none.
#'
#' @examples
#' fname <- system.file("extdata", "0877408774.B08", package = "flowCore")
#' fcs_hex_dump(fname)
#' \dontrun{
#' writeChar(fcs_hex_dump(fname, nbytes = 4800), con = "hexdump.txt")
#' }
#'
fcs_hex_dump <- function(
    filename,
    start = 0,
    nbytes = 4096,
    replaceChar = " "
) {
  # Open and read
  con <- file(filename, open="rb")
  # on.exit(close(con))
  # FCS
  if (start == -1) {
    offsets <- flowCore:::findOffsets(con)
    nbytes <- offsets["textend"]
    start <- 0
  }
  # Read bytes
  seek(con, start)
  bytes <- readBin(con, "raw", nbytes)
  close(con)
  # Dump hexadecimal
  bytesText <- bytes
  bytesText[bytesText < 32 | bytesText > 126] <- charToRaw(replaceChar)
  text <- rawToChar(bytesText)
  # text <- gsub("\\\\", "_", text)
  text = strsplit(gsub("(.{16})", "\\1\001", text),
                  "\001", fixed = TRUE)[[1]]
  res = rep(NULL, length(text))
  for (i in (1:length(text))-1) {
    res[i+1] <- sprintf("% 9d | %s | %s |", start+i*16,
                        paste(bytes[1:16+i*16], collapse = " "), text[i+1])
  }
  cat(paste0(res, "\n", collapse = ""))
}
