test_that("tab-separated pedigree inputs preserve identifiers and distinguish siblings", {
  ped <- tempfile(fileext = ".tsv")
  on.exit(unlink(ped), add = TRUE)
  writeLines(c(
    "FID\tIID\tPAT\tMAT",
    "01\t001\t0\t0",
    "01\t002\t\t0",
    "01\t003\t001\t002",
    "01\t004\t001\t002",
    "01:003\t009\t007\t008"
  ), ped)

  result <- parati::ped_to_family_index(ped)
  expect_equal(
    result[["FamilyIndex"]],
    rep(c("01:003.1", "01:004", "01:003"), each = 3L)
  )
  expect_equal(
    result[["IndividualID"]],
    c("001", "002", "003", "001", "002", "004", "007", "008", "009")
  )
  expect_equal(result[["Role"]], rep(c("F", "M", "C"), 3L))

  writeLines("01\t003\t001\t0", ped)
  expect_error(parati::ped_to_family_index(ped), "No complete trios")
})

test_that("PLINK pedigree input ignores sex, phenotype, and genotype fields", {
  fam <- tempfile(fileext = ".fam")
  ped <- tempfile(fileext = ".ped")
  on.exit(unlink(c(fam, ped)), add = TRUE)
  pedigree <- c("01\t001 0 0 1 -9", "01 002 0 0 2 -9", "01 003\t001 002 1 -9")
  writeLines(pedigree, fam)
  writeLines(paste(pedigree, "A C G T"), ped)

  result <- parati::ped_to_family_index(fam)
  expect_equal(result[["FamilyIndex"]], rep("01", 3L))
  expect_equal(result[["IndividualID"]], c("001", "002", "003"))
  expect_equal(parati::ped_to_family_index(ped), result)

  writeLines("01 003 001 002", fam)
  expect_error(parati::ped_to_family_index(fam), "at least six fields")
})

test_that("a VCF sample ID cannot identify members of different families", {
  ped <- tempfile(fileext = ".tsv")
  on.exit(unlink(ped), add = TRUE)
  writeLines(c("01\t003\t001\t002", "02\t003\t101\t102"), ped)
  expect_error(parati::ped_to_family_index(ped), "across families.*003")

  writeLines(c("01\t003\t001\t002", "02\t103\t001\t102"), ped)
  expect_error(parati::ped_to_family_index(ped), "across families.*001")
})

test_that("parati_run accepts pedigree paths through its existing family input", {
  vcf_file <- system.file("extdata", "Toy_TrioGenotype.vcf.gz", package = "parati")
  source_family <- system.file("extdata", "Toy_FamilyIndexTable.xlsx", package = "parati")
  legacy <- openxlsx::read.xlsx(source_family)
  legacy <- legacy[legacy$FamilyIndex == 1L, ]
  xlsx <- tempfile(fileext = ".xlsx")
  ped <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(xlsx, ped)), add = TRUE)
  openxlsx::write.xlsx(legacy, xlsx)
  writeLines(c("FID\tIID\tPAT\tMAT", "1\t1-B\t1-P\t1-M"), ped)

  expected <- parati::parati_run(vcf_file, fam = xlsx, chr = 1)
  expected$sim_perc_summary[["FamilyIndex"]] <-
    as.character(expected$sim_perc_summary[["FamilyIndex"]])
  result <- parati::parati_run(vcf_file, fam = ped, chr = 1)
  expect_equal(result, expected)

  writeLines("1\t1-B\tunknown-father\t1-M", ped)
  expect_error(parati::parati_run(vcf_file, fam = ped, chr = 1), "unknown-father")
})

test_that("a trio without triple heterozygotes returns empty diagnostics", {
  vcf_file <- system.file("extdata", "Toy_TrioGenotype.vcf.gz", package = "parati")
  fam_file <- system.file("extdata", "Toy_Pedigree.tsv", package = "parati")
  plain <- tempfile(fileext = ".vcf")
  on.exit(unlink(plain), add = TRUE)
  R.utils::gunzip(vcf_file, destname = plain, remove = FALSE)
  param <- VariantAnnotation::ScanVcfParam(samples = c("1-M", "1-P", "1-B"))
  vcf <- VariantAnnotation::readVcf(plain, param = param)

  result <- parati::parati_run(vcf[1L, ], fam = fam_file, chr = 1)
  expect_equal(nrow(result$vcf_trans), 1L)
  expect_equal(nrow(result$sim_perc_summary), 0L)
  expect_identical(result$sim_perc_summary[["FamilyIndex"]], character())
})
