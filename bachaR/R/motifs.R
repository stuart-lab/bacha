#' Extract motif matrices from a Bacha index
#'
#' Returns the motif matrices stored in a Bacha index built from PWMs with
#' [BachaIndex()], so that the motifs used to build the index travel with it.
#' Indexes built from `positions` store no matrices.
#'
#' Requires the `bacha` command-line tool, since the index file is read via
#' `bacha motifs`.
#'
#' @param index Path to a Bacha index file (`.bi`).
#' @param bacha.path Path to the `bacha` executable. If `NULL`, looks it up
#'   on the system PATH.
#' @param as Format of the result. `"list"` (default) returns the matrices
#'   as stored. `"PWMatrixList"` returns a [TFBSTools::PWMatrixList()] of
#'   log2 probability ratios against a uniform background, ready to pass to
#'   [Signac::AddMotifs()] as `pfm` (requires the TFBSTools package). Stored
#'   log-odds matrices are used as they are; counts are converted with a
#'   pseudocount of 0.8 (as [TFBSTools::toPWM()] does), and probabilities
#'   with a pseudocount of 0.01. Matrices of type `"other"` cannot be
#'   converted and are dropped with a warning.
#'
#' @return For `as = "list"`, a list of numeric matrices named by feature ID,
#'   each with rows `A`, `C`, `G`, `T` and one column per motif position. Each
#'   matrix has a `name` attribute (the feature's display name) and a `type`
#'   attribute giving the values stored: `"counts"`, `"probabilities"`,
#'   `"logodds"` or `"other"`. For `as = "PWMatrixList"`, a
#'   [TFBSTools::PWMatrixList()] named by feature ID, with each matrix's
#'   `ID` and `name` set from the index.
#'
#' @examples
#' \dontrun{
#' # add the motifs a Bacha index was built from to a Signac assay
#' pwm <- IndexMotifs("mm10.j26.v1.bi", as = "PWMatrixList")
#' object <- Signac::AddMotifs(
#'   object = object,
#'   genome = BSgenome.Mmusculus.UCSC.mm10::BSgenome.Mmusculus.UCSC.mm10,
#'   pfm = pwm
#' )
#' }
#' @export
IndexMotifs <- function(index, bacha.path = NULL, as = c("list", "PWMatrixList")) {
  as <- match.arg(arg = as)
  if (as == "PWMatrixList" && !requireNamespace("TFBSTools", quietly = TRUE)) {
    stop("as = \"PWMatrixList\" requires the TFBSTools package. Install with ",
         "BiocManager::install(\"TFBSTools\")")
  }
  if (!file.exists(index)) {
    stop("Index file does not exist: ", index)
  }
  index <- normalizePath(index, mustWork = TRUE)
  bacha.path <- bacha.path %||% unname(Sys.which("bacha"))
  if (nchar(bacha.path) == 0) {
    stop("bacha executable not found. Install from ",
         "https://github.com/stuart-lab/bacha")
  }
  bacha.path <- normalizePath(bacha.path, mustWork = TRUE)

  err <- tempfile()
  on.exit(expr = unlink(x = err), add = TRUE)
  lines <- suppressWarnings(
    system2(bacha.path, c("motifs", shQuote(index)), stdout = TRUE, stderr = err)
  )
  status <- attr(x = lines, which = "status")
  if (!is.null(x = status) && status != 0) {
    stop("bacha motifs failed: ", paste(readLines(con = err), collapse = "\n"),
         call. = FALSE)
  }
  motifs <- parse_jaspar_motifs(lines = lines)
  if (as == "PWMatrixList") {
    motifs <- as_pwmatrix_list(motifs = motifs)
  }
  motifs
}

# Convert a list of motif matrices from `parse_jaspar_motifs()` to a
# TFBSTools PWMatrixList of log2 probability ratios against a uniform
# background, the form Signac::AddMotifs() and motifmatchr take.
as_pwmatrix_list <- function(motifs) {
  types <- vapply(X = motifs, FUN = attr, FUN.VALUE = "", which = "type")
  drop <- !types %in% c("counts", "probabilities", "logodds")
  if (any(drop)) {
    warning("Dropping ", sum(drop), " motif(s) whose stored values cannot be ",
            "converted to log-odds: ", paste(names(x = motifs)[drop], collapse = ", "),
            call. = FALSE)
    motifs <- motifs[!drop]
    types <- types[!drop]
  }
  bg <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
  pwms <- lapply(X = seq_along(along.with = motifs), FUN = function(i) {
    m <- motifs[[i]]
    name <- attr(x = m, which = "name")
    pseudocount <- switch(EXPR = types[[i]], counts = 0.8, probabilities = 0.01, NA)
    vals <- matrix(data = as.numeric(x = m), nrow = 4L,
                   dimnames = list(c("A", "C", "G", "T"), NULL))
    if (!is.na(x = pseudocount)) {
      # same formula as TFBSTools::toPWM(type = "log2probratio")
      p <- sweep(x = vals + pseudocount * bg, MARGIN = 2L,
                 STATS = colSums(x = vals) + pseudocount, FUN = "/")
      vals <- log2(x = p / bg)
    }
    TFBSTools::PWMatrix(
      ID = names(x = motifs)[[i]],
      name = if (is.null(x = name) || is.na(x = name)) names(x = motifs)[[i]] else name,
      profileMatrix = vals,
      pseudocounts = if (is.na(x = pseudocount)) numeric() else pseudocount,
      bg = bg
    )
  })
  names(x = pwms) <- names(x = motifs)
  do.call(what = TFBSTools::PWMatrixList, args = pwms)
}

# Parse `bacha motifs` output: records of a ">ID<TAB>NAME<TAB>TYPE" header
# followed by one "B  [ v1 v2 ... ]" line per base.
parse_jaspar_motifs <- function(lines) {
  starts <- which(startsWith(x = lines, prefix = ">"))
  out <- lapply(X = starts, FUN = function(i) {
    hdr <- strsplit(x = substring(text = lines[i], first = 2L), split = "\t",
                    fixed = TRUE)[[1]]
    rows <- lines[i + seq_len(length.out = 4L)]
    vals <- lapply(X = rows, FUN = function(r) {
      body <- sub(pattern = "^[ACGT]\\s*\\[\\s*(.*?)\\s*\\]\\s*$", replacement = "\\1", x = r)
      as.numeric(x = strsplit(x = body, split = "\\s+")[[1]])
    })
    m <- do.call(what = rbind, args = vals)
    dimnames(x = m) <- list(c("A", "C", "G", "T"), NULL)
    attr(x = m, which = "name") <- hdr[2]
    attr(x = m, which = "type") <- hdr[3]
    m
  })
  names(x = out) <- vapply(
    X = starts,
    FUN = function(i) strsplit(x = substring(text = lines[i], first = 2L), split = "\t",
                               fixed = TRUE)[[1]][1],
    FUN.VALUE = ""
  )
  out
}
