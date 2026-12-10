test_that("transmitted and non-transmitted VCFs preserve calls when read back", {
  vcf_file <- system.file(
    "extdata", "Toy_TrioGenotype.vcf.gz", package = "parati"
  )
  fam_file <- system.file(
    "extdata", "Toy_FamilyIndexTable.xlsx", package = "parati"
  )
  fam <- openxlsx::read.xlsx(fam_file)
  fam <- fam[fam$FamilyIndex == fam$FamilyIndex[1L], ]
  result <- parati_run(vcf_file, fam, chr = 1)
  meta <- vcfR::read.vcfR(vcf_file, nrows = 1, verbose = FALSE)@meta

  out_dir <- tempfile()
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  for (component in c("vcf_trans", "vcf_nontrans")) {
    expected <- result[[component]]
    for (extension in c(".vcf", ".vcf.gz")) {
      path <- file.path(out_dir, paste0(component, extension))
      expect_invisible(write_vcf_dt(expected, path, meta = meta))
      observed <- vcfR::read.vcfR(path, verbose = FALSE, convertNA = FALSE)

      expect_identical(observed@meta, meta)
      expect_identical(
        unname(observed@fix[, seq_len(5L), drop = FALSE]),
        unname(as.matrix(expected[, seq_len(5L), with = FALSE]))
      )
      expect_identical(
        observed@gt, as.matrix(expected[, 9L:ncol(expected), with = FALSE])
      )
    }
  }
})

test_that("two-argument VCF exports have default metadata and a VCF header", {
  vcf <- data.table::data.table(
    CHROM = "1", POS = 10L, ID = "rs1", REF = "A", ALT = "T",
    QUAL = ".", FILTER = "PASS", INFO = ".", FORMAT = "GT", sample = "0|."
  )
  path <- tempfile(fileext = ".vcf")
  on.exit(unlink(path), add = TRUE)
  expect_invisible(write_vcf_dt(vcf, path))

  expect_identical(
    readLines(path, n = 3L), c(
      "##fileformat=VCFv4.2",
      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample"
    )
  )
  expect_identical(names(vcf)[1L], "CHROM")
})
