#' Read VCF by chromosome
#'
#' Reads a VCF file and subsets variants to a given chromosome.
#'
#' @param vcf_file Character scalar, path to a VCF/VCF.GZ file.
#' @param chr Character or integer chromosome identifier.
#'
#' @return A `data.table` containing VCF rows for the selected chromosome.
#'
#' @examples
#' vcf_file <- system.file("extdata", "Toy_TrioGenotype.vcf.gz", package = "parati")
#' vcf_chr <- read_vcf_by_chr(vcf_file, chr = 1)
#' dim(vcf_chr)
#'
#' @export
read_vcf_by_chr <- function(vcf_file, chr) {
  .parati_fread_vcf(vcf_file, chr = chr)
}

#' Write VCF data.table to file
#'
#' Writes VCF metadata, the column header and records. Files ending in
#' \code{.gz} use standard gzip compression. For readers that require BGZF
#' compression, write an uncompressed \code{.vcf} file for downstream use.
#'
#' @param df A `data.table` containing VCF rows.
#' @param file Character scalar, output file path.
#' @param meta Character vector of VCF metadata lines beginning with
#'   \code{##}. Supply metadata from the input VCF to keep its definitions
#'   and annotations. The writer adds file format and GT declarations as needed.
#'
#' @return `NULL`, invisibly. The VCF file is written to `file`.
#'
#' @examples
#' vcf_file <- system.file(
#'     "extdata", "Toy_TrioGenotype.vcf.gz", package = "parati"
#' )
#' fam_file <- system.file(
#'     "extdata", "Toy_FamilyIndexTable.xlsx", package = "parati"
#' )
#' fam <- openxlsx::read.xlsx(fam_file)
#' fam <- fam[fam$FamilyIndex == fam$FamilyIndex[1L], ]
#' result <- parati_run(vcf_file, fam, chr = 1)
#' meta <- vcfR::read.vcfR(vcf_file, nrows = 1, verbose = FALSE)@meta
#' outfile <- tempfile(fileext = ".vcf.gz")
#' write_vcf_dt(result$vcf_trans, outfile, meta = meta)
#' colnames(vcfR::read.vcfR(outfile, verbose = FALSE)@gt)
#' unlink(outfile)
#'
#' @export
write_vcf_dt <- function(df, file, meta = character()) {
  # Assisted-by: OpenAI Codex
  if (!is.character(file) || length(file) != 1L ||
      is.na(file) || !nzchar(file)) {
    stop("`file` must be a single nonempty path.")
  }
  if (!is.character(meta) || anyNA(meta) ||
      any(!startsWith(meta, "##")) || any(grepl("[\r\n]", meta))) {
    stop("`meta` must be a character vector of single VCF metadata lines.")
  }

  file <- path.expand(file)
  compressed <- grepl("\\.gz$", file, ignore.case = TRUE)
  compression <- if (compressed) "gzip" else "none"
  header <- names(df)
  if (!length(header) || !header[1L] %in% c("#CHROM", "CHROM")) {
    if (length(meta)) {
      stop("A VCF table must start with a #CHROM or CHROM column.")
    }
    data.table::fwrite(
      df, file = file, sep = "\t", quote = FALSE, compress = compression
    )
    return(invisible(NULL))
  }

  fileformat <- startsWith(meta, "##fileformat=")
  if (sum(fileformat) > 1L) {
    stop("VCF metadata must declare at most one file format.")
  }
  if (any(fileformat)) {
    meta <- c(meta[fileformat], meta[!fileformat])
  } else {
    meta <- c("##fileformat=VCFv4.2", meta)
  }
  if ("FORMAT" %in% header && !any(startsWith(meta, "##FORMAT=<ID=GT,"))) {
    meta <- c(meta, '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
  }

  header[1L] <- "#CHROM"
  staged <- tempfile("parati-", tmpdir = dirname(file))
  on.exit(unlink(staged), add = TRUE)
  con <- if (compressed) gzfile(staged, "wb") else base::file(staged, "wb")
  tryCatch(
    writeLines(c(meta, paste(header, collapse = "\t")), con, useBytes = TRUE),
    finally = close(con)
  )
  data.table::fwrite(
    df, file = staged, sep = "\t", quote = FALSE, na = ".",
    col.names = FALSE, append = TRUE, compress = compression
  )
  if (!file.rename(staged, file)) {
    stop("Could not move the completed VCF to: ", file)
  }
  invisible(NULL)
}

#' Convert data.table to vcfR object
#'
#' Converts a `data.table` representing VCF rows into a `vcfR` object.
#'
#' @param df A `data.table` containing VCF rows.
#' @param meta Character vector of VCF meta lines.
#'
#' @return A `vcfR` object.
#'
#' @examples
#' vcf_file <- system.file("extdata", "Toy_TrioGenotype.vcf.gz", package = "parati")
#' vcf_dt <- read_vcf_by_chr(vcf_file, chr = 1)
#' vcf_obj <- vcf_dt_to_vcfR(vcf_dt)
#' class(vcf_obj)
#' stopifnot(inherits(vcf_obj, "vcfR"))
#'
#' @importClassesFrom vcfR vcfR
#'
#' @export
vcf_dt_to_vcfR <- function(df, meta = character()) {
  if (!requireNamespace("vcfR", quietly = TRUE)) {
    stop("Package 'vcfR' is required.")
  }

  if (!data.table::is.data.table(df)) {
    df <- data.table::as.data.table(df)
  }

  if (ncol(df) < 9L) {
    stop("`df` must contain at least 9 VCF columns.")
  }

  fix_mat <- as.matrix(df[, seq_len(8), with = FALSE])
  gt_mat <- as.matrix(df[, 9:ncol(df), with = FALSE])

  cls <- methods::getClass("vcfR", where = asNamespace("vcfR"))
  methods::new(cls, meta = meta, fix = fix_mat, gt = gt_mat)
}



#' Write vcfR object to file
#'
#' Writes a `vcfR` object to a VCF file.
#'
#' @param vcf_obj A `vcfR` object.
#' @param file Character scalar, output file path.
#'
#' @return `NULL`, invisibly. The VCF file is written to `file`.
#'
#' @examples
#' vcf_file <- system.file("extdata", "Toy_TrioGenotype.vcf.gz", package = "parati")
#' vcf_dt <- read_vcf_by_chr(vcf_file, chr = 1)
#' vcf_obj <- vcf_dt_to_vcfR(vcf_dt)
#' stopifnot(inherits(vcf_obj, "vcfR"))
#' outfile <- tempfile(fileext = ".vcf")
#' write_vcf_obj(vcf_obj, outfile)
#' stopifnot(file.exists(outfile))
#'
#' @export
write_vcf_obj <- function(vcf_obj, file) {
  vcfR::write.vcf(vcf_obj, file = file)
  invisible(NULL)
}
