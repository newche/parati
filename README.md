# parati

> **Development version 1.3.1.** The quick start below uses the text pedigree
> interface introduced in this version. See [Bioconductor](https://bioconductor.org/packages/parati/)
> for the stable release.

**parati** infers maternal and paternal transmitted and non-transmitted
alleles from phased trio genotypes. It accepts VCF/VCF.GZ paths and
`VariantAnnotation::VCF` objects, and returns R tables for downstream analysis.

## Install the development version

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes")
}
BiocManager::install("newche/parati", update = FALSE)
```

## Input data

Use quality-controlled, phased genotypes for autosomal biallelic SNPs.
Supply family relationships as a tab-delimited pedigree with columns `FID`
(family), `IID` (individual), `PAT` (father) and `MAT` (mother), or use a
standard whitespace-delimited PLINK `.fam` or `.ped` file. `parati_run()`
uses the pedigree fields from these files and gets genotypes from the VCF.
Use `0` for unrecorded parents. Each individual identifier must correspond
to a single VCF sample and match its name exactly.

The original role table with `FamilyIndex`, `IndividualID` and `Role`
(`M`, `F` or `C`) is also accepted as an `.xlsx` file, `data.frame` or
`data.table`. Run `?ped_to_family_index` to inspect how a pedigree is
converted into this role table.

## Toy data and quick start

The bundled toy VCF has 3,000 samples from 1,000 simulated trios and
1,974 variant records on chromosomes 1–9. The VCF has unphased calls and
Mendelian inconsistencies. Use it to exercise the interface, inspect the
returned fields, or measure run time. Use phased data for biological
interpretation of local matching results.

This example runs chromosome 1 for one of the existing toy families. The
bundled `Toy_Pedigree.tsv` represents the same trio as family 1 in
`Toy_FamilyIndexTable.xlsx`.

```r
library(parati)

vcf_file <- system.file("extdata", "Toy_TrioGenotype.vcf.gz", package = "parati")
ped_file <- system.file("extdata", "Toy_Pedigree.tsv", package = "parati")
res <- parati_run(vcf = vcf_file, fam = ped_file, chr = 1)
names(res)
```

`vcf_trans` and `vcf_nontrans` contain separate maternal and paternal columns.
The four inferred components at `rs1` in family 1 illustrate the encoding.

| REF | ALT | Maternal transmitted | Paternal transmitted | Maternal non-transmitted | Paternal non-transmitted |
| --- | --- | --- | --- | --- | --- |
| G | T | `0\|.` | `1\|.` | `0\|.` | `0\|.` |

`0|.` and `1|.` encode one inferred reference (REF) or alternate (ALT)
allele, respectively. `.|.` denotes missing or unresolved inference.
`sim_perc_summary` records local haplotype comparisons and inference status
at triple-heterozygous sites.

To build the vignette when installing from GitHub, add
`dependencies = TRUE, build_vignettes = TRUE` to the installation call.
Run `browseVignettes("parati")` in R for the full workflow, including saving
the two allele tables as VCFs, the diagnostics as TSV, and the full result as an
RDS file. The vignette also describes how the allele components can be used
with external GWAS weights.

## Runtime and dependencies

The full chromosome 1 run covers 228 SNPs across 1,000 trios, for 228,000
trio–SNP combinations. Of these, 26,135 have three heterozygous genotypes.
Runtime depends on input size, family count, SNP count, the number of triple
heterozygotes, and the number of markers compared in their local windows.
`parati_run()` runs synchronously. The vignette shows how to report the start,
completion and elapsed time of a chromosome run.

The package declares nine direct imports. The number of packages installed
also depends on indirect dependencies and what is already installed in the
user's R library.

## License and support

GPL-3 + file LICENSE. For questions or issues, use the [GitHub issue
tracker](https://github.com/newche/parati/issues).
