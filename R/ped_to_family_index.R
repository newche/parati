# Assisted-by: OpenAI Codex

#' Convert a pedigree file into a PARATI family index
#'
#' @param ped Path to a tab-separated `.tsv` or `.txt` file with four columns
#'   in this order: family ID, individual ID, father ID, mother ID. An
#'   optional header can use `FID`, `IID`, `PAT`, and `MAT` or spelled-out
#'   names such as `FamilyID`, `IndividualID`, `FatherID`, and `MotherID`.
#'   Standard PLINK `.fam` and `.ped` files are also supported. Only the
#'   first four fields are used. Genotypes are supplied separately via VCF.
#'
#' @details
#' IDs are read as text. A parent ID of `0` or an empty field indicates an
#' unknown parent. Rows without both parent IDs do not define trios. A parent
#' does not need a separate row in the pedigree, but all trio IDs must match
#' VCF sample names when used with [parati_run()]. Individual IDs must be
#' unambiguous across families because VCF samples are matched by ID alone.
#'
#' A family ID with a single complete trio is used as its `FamilyIndex`.
#' When there are multiple complete trios in one family, each child defines
#' a separate trio with an index based on `FID:IID`. Numeric suffixes are
#' appended if needed to ensure unique trio indices.
#'
#' @return A `data.table` with columns `FamilyIndex`, `IndividualID`, and
#'   `Role` (`F`, `M`, or `C`), with one row per trio member.
#'
#' @examples
#' ped <- tempfile(fileext = ".tsv")
#' writeLines(c("FID\tIID\tPAT\tMAT", "1\t1-B\t1-P\t1-M"), ped)
#' ped_to_family_index(ped)
#' unlink(ped)
#'
#' @seealso [parati_run()]
#' @md
#' @export
ped_to_family_index <- function(ped) {
  if (!is.character(ped) || length(ped) != 1L || is.na(ped)) {
    stop("`ped` must be a pedigree file path.", call. = FALSE)
  }

  extension <- tolower(tools::file_ext(ped))
  if (extension %in% c("fam", "ped")) {
    records <- .parati_read_plink_pedigree(ped)
  } else if (extension %in% c("tsv", "txt")) {
    records <- as.matrix(utils::read.delim(
      ped, header = FALSE, colClasses = "character", fill = FALSE,
      na.strings = NULL, quote = "", comment.char = "", row.names = NULL
    ))
    if (ncol(records) != 4L) {
      stop("A pedigree TSV must have four tab-separated columns.", call. = FALSE)
    }
    heading <- gsub("[^[:alnum:]]", "", tolower(records[1L, ]))
    if (
      heading[1L] %in% c("fid", "familyid", "familyindex") &&
        heading[2L] %in% c("iid", "individualid") &&
        heading[3L] %in% c("pat", "pid", "fatherid", "paternalid") &&
        heading[4L] %in% c("mat", "mid", "motherid", "maternalid")
    ) {
      records <- records[-1L, , drop = FALSE]
    }
  } else {
    stop("Use a .tsv, .txt, .fam, or .ped pedigree file.", call. = FALSE)
  }

  primary_ids <- records[, 1:2, drop = FALSE]
  if (anyNA(primary_ids) || any(primary_ids == "")) {
    stop("Family and individual IDs must be present on every row.", call. = FALSE)
  }
  if (anyDuplicated(as.data.frame(primary_ids))) {
    stop("Individual IDs must be unique within each pedigree family.", call. = FALSE)
  }

  parents <- records[, 3:4, drop = FALSE]
  present <- !is.na(parents) & parents != "" & parents != "0"
  family_ids <- primary_ids[, 1L]
  family_samples <- unique(rbind(
    primary_ids,
    cbind(family_ids[present[, 1L]], parents[present[, 1L], 1L]),
    cbind(family_ids[present[, 2L]], parents[present[, 2L], 2L])
  ))
  ambiguous <- anyDuplicated(family_samples[, 2L])
  if (ambiguous > 0L) {
    stop(
      "Pedigree individual IDs must be unique across families to match VCF sample names. ",
      "Repeated ID: ", family_samples[ambiguous, 2L], call. = FALSE
    )
  }
  trios <- records[present[, 1L] & present[, 2L], , drop = FALSE]
  if (!nrow(trios)) {
    stop("No complete trios: at least one row must specify both parents.", call. = FALSE)
  }
  if (any(trios[, 2L] == trios[, 3L] | trios[, 2L] == trios[, 4L] |
          trios[, 3L] == trios[, 4L])) {
    stop("A trio must have three distinct individual IDs.", call. = FALSE)
  }

  family_index <- trios[, 1L]
  shared_family <- duplicated(family_index) |
    duplicated(family_index, fromLast = TRUE)
  if (any(shared_family)) {
    child_index <- paste(
      family_index[shared_family], trios[shared_family, 2L], sep = ":"
    )
    reserved <- unique(family_index)
    unique_index <- make.unique(c(reserved, child_index))
    family_index[shared_family] <- unique_index[-seq_along(reserved)]
  }

  data.table::data.table(
    FamilyIndex = rep(family_index, each = 3L),
    IndividualID = as.vector(t(trios[, c(3L, 4L, 2L), drop = FALSE])),
    Role = rep(c("F", "M", "C"), times = nrow(trios))
  )
}

# A PED file can be much wider than a FAM file, so only retain the four
# pedigree fields and discard the genotype fields a few text lines at a time.
.parati_read_plink_pedigree <- function(ped) {
  con <- file(ped, open = "rt", encoding = "UTF-8-BOM")
  on.exit(close(con))

  first_fields <- paste(
    "^[[:blank:]]*([^[:blank:]]+)",
    "([^[:blank:]]+)", "([^[:blank:]]+)", "([^[:blank:]]+)",
    "[^[:blank:]]+", "[^[:blank:]]+",
    sep = "[[:blank:]]+"
  )
  batches <- list()
  repeat {
    lines <- readLines(con, n = 64L, warn = FALSE)
    if (!length(lines)) {
      break
    }
    lines <- lines[!grepl("^[[:blank:]]*(#|$)", lines)]
    if (!length(lines)) {
      next
    }
    fields <- regmatches(lines, regexec(first_fields, lines, perl = TRUE))
    if (any(lengths(fields) != 5L)) {
      stop("PLINK pedigree rows must have at least six fields.", call. = FALSE)
    }
    batches[[length(batches) + 1L]] <- t(vapply(
      fields, function(x) x[-1L], character(4L)
    ))
  }

  if (!length(batches)) {
    return(matrix(character(), nrow = 0L, ncol = 4L))
  }
  do.call(rbind, batches)
}
