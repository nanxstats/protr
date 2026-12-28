# Prepare `data/AAindex.rda` and `inst/sysdata/AAidx.csv` from AAindex1 ver 9.1.
# Run from the package root:
#   Rscript data-raw/aaindex.R

aaindex1_url <- "https://www.genome.jp/ftp/db/community/aaindex/old/ver9.1/aaindex1"

# protr stores the 20 amino acid columns with E before Q, whereas AAindex1
# orders the header pairs with Q/S before E/T.
aa_order <- c(
  "A", "R", "N", "D", "C", "E", "Q", "G", "H", "I",
  "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"
)

join_field <- function(x) {
  if (is.null(x)) {
    return(NA_character_)
  }
  val <- trimws(paste(trimws(x), collapse = " "))
  if (nzchar(val)) val else NA_character_
}

parse_aaindex1_entry <- function(block, aa_order) {
  fields <- list()
  cur_key <- NULL

  for (ln in block) {
    if (ln == "//") {
      break
    }
    if (is.null(cur_key) && !nzchar(trimws(ln))) {
      next
    }
    if (grepl("^[A-Z*]( |$)", ln)) {
      cur_key <- substr(ln, 1L, 1L)
      val <- if (nchar(ln) >= 3L) substr(ln, 3L, nchar(ln)) else ""
      fields[[cur_key]] <- c(fields[[cur_key]], val)
    } else if (grepl("^ ", ln)) {
      if (is.null(cur_key)) {
        stop("Unexpected continuation line before field header: ", ln, call. = FALSE)
      }
      fields[[cur_key]] <- c(fields[[cur_key]], ln)
    } else {
      stop("Unexpected line in AAindex1 entry: ", ln, call. = FALSE)
    }
  }

  acc_no <- join_field(fields[["H"]])
  if (is.na(acc_no)) {
    stop("AAindex1 entry is missing an accession number (H field).", call. = FALSE)
  }

  i_lines <- fields[["I"]]
  if (length(i_lines) != 3L) {
    stop("Expected 3 lines in I field for ", acc_no, ", got ", length(i_lines), ".", call. = FALSE)
  }

  aa_pairs <- strsplit(trimws(i_lines[1L]), "[[:space:]]+")[[1L]]
  if (length(aa_pairs) != 10L || !all(grepl("^[A-Z]/[A-Z]$", aa_pairs))) {
    stop("Unexpected amino acid header in I field for ", acc_no, ".", call. = FALSE)
  }
  aa_names <- c(sub("/.*$", "", aa_pairs), sub("^.*/", "", aa_pairs))

  vals1 <- strsplit(trimws(i_lines[2L]), "[[:space:]]+")[[1L]]
  vals2 <- strsplit(trimws(i_lines[3L]), "[[:space:]]+")[[1L]]
  if (length(vals1) != 10L || length(vals2) != 10L) {
    stop("Expected 10 values per row in I field for ", acc_no, ".", call. = FALSE)
  }

  raw_vals <- c(vals1, vals2)
  vals <- suppressWarnings(as.numeric(raw_vals))
  bad <- is.na(vals) & raw_vals != "NA"
  if (any(bad)) {
    stop(
      "Unparseable numeric value(s) in ", acc_no, ": ",
      paste(raw_vals[bad], collapse = ", "),
      call. = FALSE
    )
  }

  names(vals) <- aa_names
  if (length(vals) != 20L || !setequal(names(vals), aa_order)) {
    stop("Amino acid set mismatch in I field for ", acc_no, ".", call. = FALSE)
  }

  list(
    AccNo = acc_no,
    PropDesc = join_field(fields[["D"]]),
    LITDBNo = join_field(fields[["R"]]),
    Author = join_field(fields[["A"]]),
    ArtTitle = join_field(fields[["T"]]),
    JournalRef = join_field(fields[["J"]]),
    values = vals[aa_order]
  )
}

parse_aaindex1 <- function(lines, aa_order) {
  end_idx <- which(lines == "//")
  if (length(end_idx) == 0L) {
    stop("No AAindex1 entries found (missing '//' record terminators).", call. = FALSE)
  }

  last_end <- end_idx[length(end_idx)]
  if (last_end < length(lines)) {
    trailing <- lines[(last_end + 1L):length(lines)]
    if (any(nzchar(trimws(trailing)))) {
      stop("Found unparsed trailing content after the last '//' terminator.", call. = FALSE)
    }
  }

  start_idx <- c(1L, end_idx[-length(end_idx)] + 1L)
  entries <- lapply(seq_along(end_idx), function(i) {
    parse_aaindex1_entry(lines[start_idx[i]:end_idx[i]], aa_order)
  })

  val_mat <- do.call(rbind, lapply(entries, `[[`, "values"))

  out <- data.frame(
    AccNo = vapply(entries, `[[`, character(1L), "AccNo"),
    PropDesc = vapply(entries, `[[`, character(1L), "PropDesc"),
    LITDBNo = vapply(entries, `[[`, character(1L), "LITDBNo"),
    Author = vapply(entries, `[[`, character(1L), "Author"),
    ArtTitle = vapply(entries, `[[`, character(1L), "ArtTitle"),
    JournalRef = vapply(entries, `[[`, character(1L), "JournalRef"),
    as.data.frame(val_mat, stringsAsFactors = FALSE),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL

  if (anyDuplicated(out$AccNo)) {
    stop("Duplicate accession numbers found in AAindex1 data.", call. = FALSE)
  }

  out
}

lines <- readLines(aaindex1_url, warn = FALSE)

AAindex <- parse_aaindex1(lines, aa_order)
AAidx <- AAindex[, c("AccNo", aa_order)]

save(AAindex, file = "data/AAindex.rda", compress = "gzip", version = 2)
utils::write.csv(AAidx, file = "inst/sysdata/AAidx.csv", row.names = FALSE)
