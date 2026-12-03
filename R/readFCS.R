# readFCS.r

#' @title Read FCS File
#'
#' @description
#' A light weight FCS file binary reader based on `flowstate`. Lower memory usage
#' and faster than `flowCore`.
#'
#' @param fcs.path A character string specifying the file path (directory and
#' file name) for the .fcs file to be read.
#' @param return.keywords Logical, default `FALSE`. Controls whether keywords are
#' returned as well as the expression data matrix (useful for writing a new file).
#' @param start.row Optional numeric specifying the row to begin reading on. Can
#' be useful for reading in just the metadata or for chunking files. Default is
#' `NULL`, which will read the whole file.
#' @param end.row Optional numeric specifying the row to end reading on. Can
#' be useful for reading in just the metadata or for chunking files. Default is
#' `NULL`, which will read the whole file.
#' @param columns Optional character vector of \code{$PnN} channel names to
#'   read. Default \code{NULL} reads and returns every channel (unchanged
#'   behaviour). Supplying a subset avoids decoding and materializing columns
#'   that will be discarded immediately afterward -- useful for wide panels
#'   (e.g. ID7000, Xenith) where only spectral + a few passthrough channels
#'   are actually needed.
#' @param rows Optional integer vector of event (row) indices to read, in any
#'   order, for example a seeded random subsample of the file. Default
#'   `NULL`. The file is read in blocks of `block.rows` events around the
#'   requested rows, so memory stays bounded however large the file is, and
#'   the rows are returned in the order given. Cannot be combined with
#'   `start.row` or `end.row`.
#' @param block.rows Integer, events per block for `rows`. Default `100000`.
#'
#' @return If `return.keywords = TRUE`, a list containing two elements:
#' 1) the expression data in a matrix, and 2) the keywords.
#' If `return.keywords = FALSE`, only the expression data is returned as a matrix.
#'
#' @export
#'
#' @seealso \code{\link[flowCore:read.FCS]{read.FCS}}
#'
#' @references
#' Laniewski, Nathan. \emph{flowstate}.
#' \url{https://github.com/nlaniewski/flowstate}
#'
#' Ellis B, Haaland P, Hahne F, Le Meur N, Gopalakrishnan N, Spidlen J, Jiang M,
#' Finak G (2025). \emph{flowCore: Basic structures for flow cytometry data}.
#' \doi{10.18129/B9.bioc.flowCore}


readFCS <- function(
    fcs.path,
    return.keywords = FALSE,
    start.row = NULL,
    end.row = NULL,
    columns = NULL,
    rows = NULL,
    block.rows = 100000L
) {

  fcs.path <- path.expand(fcs.path)

  if (!is.null(rows)) {
    if (!is.null(start.row) || !is.null(end.row))
      stop("`rows` cannot be combined with `start.row` or `end.row`.", call. = FALSE)
    return(.read.fcs.rows(fcs.path, rows, return.keywords, columns, block.rows))
  }

  if (requireNamespace("AutoSpectralRcpp", quietly = TRUE)) {

    rcpp.readFCS <- AutoSpectralRcpp::readFCS

    if ("columns" %in% names(formals(rcpp.readFCS))) {
      return(rcpp.readFCS(
        fcs.path        = fcs.path,
        return.keywords = return.keywords,
        start.row       = start.row,
        end.row         = end.row,
        columns         = columns
      ))
    }

    # Installed AutoSpectralRcpp predates the `columns` argument -- calling
    # it with `columns=` would error with "unused argument". Call it with
    # the signature it actually has (still gets the fast compiled reader),
    # then subset to `columns` in R afterward if requested.
    if (!is.null(columns)) {
      warning(
        "Installed AutoSpectralRcpp predates the `columns` argument to ",
        "readFCS() (requires AutoSpectralRcpp >= ", .AS.RCPP.MIN.COLUMNS, "). ",
        "The full file will be decoded and then subset in R for this call, ",
        "so it won't get the full memory savings. Update AutoSpectralRcpp:\n",
        "  remotes::install_github(\"DrCytometer/AutoSpectralRcpp\")",
        call. = FALSE
      )
    }

    result <- rcpp.readFCS(
      fcs.path        = fcs.path,
      return.keywords = return.keywords,
      start.row       = start.row,
      end.row         = end.row
    )

    if (is.null(columns)) return(result)

    data.mat <- if (return.keywords) result$data else result

    missing.cols <- setdiff(columns, colnames(data.mat))
    if (length(missing.cols) > 0) {
      stop(
        "Requested column(s) not found in ", fcs.path, ": ",
        paste(missing.cols, collapse = ", "),
        call. = FALSE
      )
    }
    data.mat <- data.mat[, columns, drop = FALSE]

    if (return.keywords) {
      result$data <- data.mat
      return(result)
    }
    return(data.mat)
  }

  con <- file(fcs.path, open = "rb")
  on.exit(close(con))

  # Header & Text Offsets
  header <- readChar(con, 58)
  txt.st <- as.numeric(trimws(substr(header, 11, 18)))
  txt.en <- as.numeric(trimws(substr(header, 19, 26)))

  # Extract Keywords
  seek(con, txt.st)
  txt.raw <- readBin(con, "raw", n = txt.en - txt.st + 1)
  # Remove null bytes
  txt <- rawToChar(txt.raw[txt.raw != as.raw(0)])

  # Identify delimiter (first character)
  delim <- substr(txt, 1, 1)
  # Drop any padding after the final delimiter, then split on single
  # delimiters only: a doubled delimiter is an escaped literal inside a value
  # (FCS 3.1 3.2.4).
  last.delim <- max(gregexpr(delim, txt, fixed = TRUE)[[1]])
  txt <- substr(txt, 2, last.delim - 1)
  escaped <- "\001"
  txt <- gsub(paste0(delim, delim), escaped, txt, fixed = TRUE)
  kv <- strsplit(txt, delim, fixed = TRUE)[[1]]
  kv <- gsub(escaped, delim, kv, fixed = TRUE)
  if (length(kv) %% 2 != 0) kv <- c(kv, "")

  # Map keys to values
  keys.names <- kv[seq(1, length(kv), by = 2)]
  keys.values <- kv[seq(2, length(kv), by = 2)]
  keywords <- stats::setNames(as.list(keys.values), keys.names)

  # Data Offsets & Metadata
  data.st <- as.numeric(keywords[["$BEGINDATA"]])
  total.events <- as.numeric(keywords[["$TOT"]])
  n.par <- as.numeric(keywords[["$PAR"]])

  # Determine Endianness
  byte.ord <- keywords[["$BYTEORD"]]
  endian <- if (!is.null(byte.ord) && byte.ord == "1,2,3,4") "little" else "big"

  # Determine Reading Range
  read.start <- if(is.null(start.row)) 1 else start.row
  read.end <- if(is.null(end.row)) total.events else end.row
  num.rows.to.read <- read.end - read.start + 1

  # Offset = Start of Data + (Skip Rows * Parameters * 4 bytes per float)
  byte.offset <- data.st + ((read.start - 1) * n.par * 4)
  seek(con, byte.offset)

  n.vals <- num.rows.to.read * n.par

  # Read Matrix
  data.mat <- matrix(
    readBin(con, "numeric", n = n.vals, size = 4, endian = endian),
    ncol = n.par, byrow = TRUE
  )

  # Column naming
  col.names <- unname(sapply(1:n.par, function(i) {
    val <- keywords[[paste0("$P", i, "N")]]
    if (is.null(val)) paste0("Channel_", i) else val
  }))

  colnames(data.mat) <- col.names

  # Pure-R path has no native column-selective decode; subset after the
  # fact so the interface matches AutoSpectralRcpp::readFCS(). Users are
  # already encouraged to install AutoSpectralRcpp for speed.
  if (!is.null(columns)) {
    missing.cols <- setdiff(columns, col.names)
    if (length(missing.cols) > 0) {
      stop(
        "Requested column(s) not found in ", fcs.path, ": ",
        paste(missing.cols, collapse = ", "),
        call. = FALSE
      )
    }
    data.mat <- data.mat[, columns, drop = FALSE]
  }

  if (return.keywords) {
    return(list(data = data.mat, keywords = keywords))
  } else {
    return(data.mat)
  }

}


# Rows `rows` of an FCS file, read in blocks of `block.rows` events with
# readFCS( start.row, end.row ), in the order given.
.read.fcs.rows <- function(fcs.path, rows, return.keywords, columns, block.rows) {

  total <- as.numeric(readFCSheader(fcs.path, keyword = "$TOT")[[1]])
  rows <- as.integer(rows)
  if (anyNA(rows) || any(rows < 1L) || any(rows > total))
    stop("`rows` must be event indices between 1 and ", total, " for ", fcs.path, ".",
         call. = FALSE)

  wanted <- sort(unique(rows))
  block <- (wanted - 1L) %/% as.integer(block.rows)
  parts <- list()
  keywords <- NULL
  for (b in unique(block)) {
    in.block <- wanted[block == b]
    start <- b * as.integer(block.rows) + 1L
    end <- min(total, (b + 1) * as.integer(block.rows))
    got <- readFCS(fcs.path, return.keywords = return.keywords && is.null(keywords),
                   start.row = start, end.row = end, columns = columns)
    if (is.list(got) && !is.matrix(got)) {
      keywords <- got$keywords
      got <- got$data
    }
    parts[[length(parts) + 1L]] <- got[in.block - start + 1L, , drop = FALSE]
  }

  data.mat <- do.call(rbind, parts)[match(rows, wanted), , drop = FALSE]

  if (return.keywords) list(data = data.mat, keywords = keywords) else data.mat
}
