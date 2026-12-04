# writeFCS.r

#' @title Write FCS File
#'
#' @description
#' A light weight FCS file binary writer based on `flowstate`. Lower memory usage
#' and faster than `flowCore`.
#'
#' @param mat The expression data, containing both unmixed data and any
#' retained parameters such as scatter and time.
#' @param keys The keywords to be written to the file.
#' @param file.name The name of the FCS file to be written.
#' @param output.dir A character string specifying the directory to save the
#' unmixed FCS file.
#'
#' @export
#'
#' @seealso \code{\link[flowCore:write.FCS]{write.FCS}}
#'
#' @references
#' Laniewski, Nathan. \emph{flowstate}.
#' \url{https://github.com/nlaniewski/flowstate}
#'
#' Ellis B, Haaland P, Hahne F, Le Meur N, Gopalakrishnan N, Spidlen J, Jiang M,
#' Finak G (2025). \emph{flowCore: Basic structures for flow cytometry data}.
#' \doi{10.18129/B9.bioc.flowCore}
#' \url{https://bioconductor.org/packages/flowCore}

writeFCS <- function(mat, keys, file.name, output.dir) {

  output.dir <- path.expand(output.dir)

  if (requireNamespace("AutoSpectralRcpp", quietly = TRUE) &&
      utils::packageVersion("AutoSpectralRcpp") >= .AS.RCPP.MIN.WRITEFCS) {
    return(AutoSpectralRcpp::writeFCS(
      mat        = mat,
      keys       = keys,
      file.name  = file.name,
      output.dir = output.dir
    ))
  }

  lay <- .fcs.layout(keys, nrow(mat), ncol(mat))
  header <- lay$header
  text.segment <- lay$text

  # Binary Write
  con <- file(file.path(output.dir, file.name), open = "wb")
  on.exit(close(con))

  writeChar(header, con, eos = NULL)
  writeChar(text.segment, con, eos = NULL)

  # FCS requires row-major float32: writeBin(as.vector(t(mat)), ...) would
  # allocate a full transposed double matrix + a float32 conversion buffer,
  # totalling ~20 bytes/value of transient memory on top of mat itself.
  # For large high-channel-count files (e.g. 500k events x 183 channels)
  # this can exhaust RAM.
  #
  # Instead, we transpose and write CHUNK_ROWS events at a time.
  # t(mat[rows, ]) produces a chunk of size n_col * chunk_rows (doubles),
  # and writeBin converts to float32 internally, so peak extra memory is
  # ~CHUNK_ROWS * n_col * (8 + 4) bytes = ~12 bytes/value per chunk.
  # At CHUNK_ROWS = 131072 and 183 channels that is ~288 MB.
  CHUNK_ROWS     <- 131072L
  n_row          <- nrow(mat)
  rows_remaining <- n_row
  row_offset     <- 0L

  while (rows_remaining > 0L) {
    rows_this_chunk <- min(CHUNK_ROWS, rows_remaining)
    row_idx         <- seq_len(rows_this_chunk) + row_offset
    writeBin(as.vector(t(mat[row_idx, , drop = FALSE])),
             con, size = 4, endian = "little")
    row_offset     <- row_offset + rows_this_chunk
    rows_remaining <- rows_remaining - rows_this_chunk
  }

  # FCS standard footer (8 zeros)
  writeChar("00000000", con, eos = NULL)
}


# The 58-byte header and the TEXT segment of an FCS 3.1 file with n.row events
# and n.col float32 parameters: the mandatory keywords set, a delimiter that
# occurs in no keyword, and $BEGINDATA / $ENDDATA resolved. The DATA segment
# starts right after the TEXT segment.
.fcs.layout <- function(keys, n.row, n.col) {

  # Ensure mandatory keys
  keys[['$TOT']] <- format(n.row, scientific = FALSE, trim = TRUE)
  keys[['$PAR']] <- format(n.col, scientific = FALSE, trim = TRUE)
  keys[['$DATATYPE']] <- 'F'
  keys[['$BYTEORD']] <- '1,2,3,4'
  keys[['$MODE']] <- 'L'

  # The DATA segment is always 32-bit float, so every parameter is 32 bits
  # wide and, for float data, linear: $PnE must be 0,0 (FCS 3.1).
  for (i in seq_len(n.col)) {
    keys[[paste0("$P", i, "B")]] <- "32"
    keys[[paste0("$P", i, "E")]] <- "0,0"
  }
  keys[['$NEXTDATA']] <- '0'

  # Segment offsets: placeholders updated after layout is calculated.
  keys[['$BEGINDATA']]     <- "0"
  keys[['$ENDDATA']]       <- "0"
  keys[['$BEGINSTEXT']]    <- "0"
  keys[['$ENDSTEXT']]      <- "0"
  keys[['$BEGINANALYSIS']] <- "0"
  keys[['$ENDANALYSIS']]   <- "0"

  # Each keyword needs a non-blank name and a single non-blank value: an empty
  # value would read as an escaped delimiter and shift every following
  # key/value pair.
  keys <- lapply(keys, function(v) paste(as.character(v), collapse = ","))
  keys <- keys[nzchar(trimws(names(keys))) & nzchar(trimws(unlist(keys, use.names = FALSE)))]

  # Use a delimiter that occurs in no keyword name or value, so nothing needs
  # escaping: readers disagree on doubled delimiters (flowCore reads them as
  # empty values by default). If every candidate occurs, escape by doubling
  # (FCS 3.1 3.2.4).
  all.text <- paste(c(names(keys), unlist(keys, use.names = FALSE)), collapse = "")
  candidates <- c("|", "\f", "~", "^", "!")
  unused <- candidates[!vapply(candidates, grepl, logical(1), x = all.text, fixed = TRUE)]
  delim <- if (length(unused) > 0) unused[1] else "|"
  keys <- lapply(keys, function(v) gsub(delim, paste0(delim, delim), v, fixed = TRUE))
  names(keys) <- gsub(delim, paste0(delim, delim), names(keys), fixed = TRUE)

  # Create initial text segment
  text.segment <- paste0(delim, paste0(names(keys), delim, unlist(keys), delim, collapse = ""))

  # Offsets are written in full, never in scientific notation (as.character()
  # writes a round number such as 120000000 as "1.2e+08").
  fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)
  TEXT.start <- 58
  TEXT.end <- nchar(text.segment, "bytes") + TEXT.start - 1
  # Force double arithmetic explicitly rather than relying on nrow()*ncol()
  # happening to stay under 2^31 before the final *4 promotes to double
  data.stream.bytes <- as.double(n.row) * as.double(n.col) * 4

  # copying flowstate here since it works
  kw.len.old <- 2
  repeat {
    DATA.start <- TEXT.end + 1
    DATA.end <- DATA.start + data.stream.bytes - 1
    kw.len.new <- nchar(fmt(DATA.start)) + nchar(fmt(DATA.end))
    if (kw.len.new > kw.len.old) {
      TEXT.end <- TEXT.end + kw.len.new - kw.len.old
      kw.len.old <- kw.len.new
    } else break
  }

  # Update text segment with final offsets
  text.segment <- sub(paste0(delim, "$BEGINDATA", delim, "0", delim),
                      paste0(delim, "$BEGINDATA", delim, fmt(DATA.start), delim),
                      text.segment, fixed = TRUE)
  text.segment <- sub(paste0(delim, "$ENDDATA", delim, "0", delim),
                      paste0(delim, "$ENDDATA", delim, fmt(DATA.end), delim),
                      text.segment, fixed = TRUE)

  # Prepare Header (58 bytes)
  # Large file check: if offsets > 8 chars, use 0
  h_t <- if(nchar(fmt(TEXT.start)) > 8 || nchar(fmt(TEXT.end)) > 8) c(0,0) else c(TEXT.start, TEXT.end)
  h_d <- if(nchar(fmt(DATA.start)) > 8 || nchar(fmt(DATA.end)) > 8) c(0,0) else c(DATA.start, DATA.end)

  header <- paste0(
    sprintf("%-10s", "FCS3.1"),
    sprintf("%8d%8d", h_t[1], h_t[2]),
    sprintf("%8d%8d", h_d[1], h_d[2]),
    sprintf("%8d%8d", 0, 0) # Analysis offsets
  )

  list(header = header, text = text.segment, data.end = DATA.end)
}


# Writing an FCS file one chunk of events at a time: .fcs.stream.open() writes
# the header and TEXT segment for n.row events, .fcs.stream.add() appends
# events (as float32, through AutoSpectralRcpp when it has fcs.append.data())
# and .fcs.stream.close() appends the footer after checking that exactly
# n.row events were written. The file matches writeFCS() of the same data.
.fcs.stream.open <- function(keys, n.row, n.col, file.name, output.dir) {
  lay <- .fcs.layout(keys, n.row, n.col)
  path <- file.path(path.expand(output.dir), file.name)
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeChar(lay$header, con, eos = NULL)
  writeChar(lay$text, con, eos = NULL)
  list(path = path, n.row = n.row, n.col = n.col, rows = 0, data.end = lay$data.end,
       rcpp = requireNamespace("AutoSpectralRcpp", quietly = TRUE) &&
         "fcs.append.data" %in% getNamespaceExports("AutoSpectralRcpp"))
}

.fcs.stream.add <- function(stream, mat) {
  if (ncol(mat) != stream$n.col)
    stop("Internal error: ", ncol(mat), " columns appended to an FCS file of ", stream$n.col, ".", call. = FALSE)
  if (stream$rows + nrow(mat) > stream$n.row)
    stop("Internal error: more events appended than the FCS file's $TOT.", call. = FALSE)
  if (stream$rcpp) {
    AutoSpectralRcpp::fcs.append.data(stream$path, mat)
  } else {
    con <- file(stream$path, open = "ab")
    on.exit(close(con))
    CHUNK_ROWS <- 131072L
    for (lo in seq.int(1L, max(nrow(mat), 1L), by = CHUNK_ROWS)) {
      if (nrow(mat) == 0L) break
      rows <- lo:min(lo + CHUNK_ROWS - 1L, nrow(mat))
      writeBin(as.vector(t(mat[rows, , drop = FALSE])), con, size = 4, endian = "little")
    }
  }
  stream$rows <- stream$rows + nrow(mat)
  stream
}

.fcs.stream.close <- function(stream) {
  if (stream$rows != stream$n.row)
    stop("Internal error: ", stream$rows, " events written to an FCS file declaring ", stream$n.row, ".",
         call. = FALSE)
  con <- file(stream$path, open = "ab")
  writeChar("00000000", con, eos = NULL)
  close(con)
  size <- file.size(stream$path)
  if (!isTRUE(size == stream$data.end + 9))
    stop("The FCS file ", stream$path, " is ", size, " bytes, expected ", stream$data.end + 9, ".", call. = FALSE)
  invisible(stream$path)
}
