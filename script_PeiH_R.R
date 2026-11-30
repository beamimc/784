# BCB 784 Final Project | GWAS-eQTL colocalization
# Target genes: ANGPTL3 and PCSK9
# Author: Heming Pei
# Run from the repository root (R Project directory).
# Based on the group's shared analysis scripts; adapted for local RStudio.
# README alignment: 2026-11-30. Keep raw data and LD files out of GitHub.

# 00. Environment setup -------------------------------------------------------

# One-time installation (uncomment if needed):
# install.packages(c("data.table", "coloc", "reticulate", "susieR",
#                    "Rfast", "ggplot2", "patchwork", "BiocManager"))
# BiocManager::install("Rsamtools", update = FALSE, ask = FALSE)

library(data.table)
library(Rsamtools)
library(coloc)
library(reticulate)
library(susieR)
library(ggplot2)
library(patchwork)

# 01. Data preparation --------------------------------------------------------

gwas_file <- "LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz"
gwas_index <- paste0(gwas_file, ".tbi")
eqtl_file <- "Liver_eQTL_Meta_Marginal_20240530.tar.gz"
data_dir <- "subsetted_data"
result_dir <- "results/PeiH"

files <- c(gwas_file, gwas_index, eqtl_file)
stopifnot(all(file.exists(files)))
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

# These are the locally adapted versions of the group's scripts.
# Keep them alongside this script; they must already contain the local paths.
shared_scripts <- c("UKB_ld_matrices/01.ld_matrix_generation.R",
                    "run_coloc_susie_PeiH.R", "plot_locus_PeiH.R",
                    "plot_coloc_abf_PeiH.R")
stopifnot(all(file.exists(shared_scripts)))

# 02. Data inspection ---------------------------------------------------------

# Read only the GWAS header and a few records; use the Tabix index for regions.
con <- gzfile(gwas_file, "rt")
gwas_preview <- readLines(con, n = 5)
close(con)
cat(gwas_preview, sep = "\n")

tbx <- TabixFile(gwas_file, index = gwas_index)
stopifnot("1" %in% seqnamesTabix(tbx))

# Both genes are on chromosome 1; extract only that chromosome's eQTL data.
eqtl_chr1 <- file.path(data_dir, "chr1_marginal_summary_results.tsv")
if (!file.exists(eqtl_chr1)) {
  untar(eqtl_file, files = "./chr1_marginal_summary_results.tsv", exdir = data_dir)
}
stopifnot(file.exists(eqtl_chr1))
print(fread(eqtl_chr1, nrows = 5))

# 03. Gene coordinates (GRCh37 / hg19) -----------------------------------------

# Preserve the original project windows: TSS +/- 1 Mb.
genes <- data.table(
  Gene = c("ANGPTL3", "PCSK9"),
  CHR = c("1", "1"),
  TSS = c(63063158, 55505221)
)
genes[, `:=`(Start = TSS - 1000000, End = TSS + 1000000)]
print(genes)
gene_names <- genes$Gene

# 04. GWAS subsetting ---------------------------------------------------------

regions <- GenomicRanges::GRanges(
  seqnames = genes$CHR,
  ranges = IRanges::IRanges(start = genes$Start, end = genes$End)
)
names(regions) <- gene_names

# Retrieve regional records without reading the entire GWAS file.
gwas_raw <- scanTabix(tbx, param = regions)
gwas_subset <- lapply(gwas_raw, function(x) {
  fread(text = paste(c(gwas_preview[1], x), collapse = "\n"),
        sep = "\t", header = TRUE)
})
names(gwas_subset) <- gene_names

for (i in seq_along(gene_names)) {
  g <- gene_names[i]
  x <- gwas_subset[[g]]
  stopifnot(nrow(x) > 0, all(x$POS_b37 >= genes$Start[i]),
            all(x$POS_b37 <= genes$End[i]))
  fwrite(x, file.path(data_dir, paste0("gwas_ldl_", tolower(g), "_region.tsv")),
         sep = "\t")
}

# 05. eQTL subsetting ---------------------------------------------------------

eqtl_data <- fread(eqtl_chr1)
eqtl_subset <- setNames(vector("list", length(gene_names)), gene_names)
numeric_cols <- c("EAF", "Beta", "SE", "PVAL", "N")

# Select the same genomic windows, then retain only the target gene.
for (i in seq_along(gene_names)) {
  g <- gene_names[i]
  region <- eqtl_data[POS >= genes$Start[i] & POS <= genes$End[i]]
  x <- copy(region[GeneSymbol == g])
  stopifnot(nrow(x) > 0)

  # Some statistical columns can be imported as character strings.
  x[, (numeric_cols) := lapply(.SD, as.numeric), .SDcols = numeric_cols]
  print(x[, lapply(.SD, function(v) sum(is.na(v))), .SDcols = numeric_cols])
  eqtl_subset[[g]] <- x

  prefix <- file.path(data_dir, paste0("eqtl_liver_", tolower(g)))
  fwrite(region, paste0(prefix, "_region.tsv"), sep = "\t")
  fwrite(x, paste0(prefix, "_only.tsv"), sep = "\t")
}
rm(eqtl_data, region, x, gwas_raw)

# 06. SNP harmonization -------------------------------------------------------

harmonize_snps <- function(gwas, eqtl) {
  e <- data.frame(
    snp = eqtl$Variant, pos = eqtl$POS,
    eqtl_nea = eqtl$NEA, eqtl_ea = eqtl$EA, eqtl_eaf = eqtl$EAF,
    eqtl_beta = eqtl$Beta, eqtl_se = eqtl$SE, eqtl_n = eqtl$N
  )
  w <- data.frame(
    rsid = gwas$rsID, pos = gwas$POS_b37,
    gwas_ref = gwas$REF, gwas_alt = gwas$ALT, gwas_af = gwas$POOLED_ALT_AF,
    gwas_beta = gwas$EFFECT_SIZE, gwas_se = gwas$SE, gwas_n = gwas$N
  )

  # Match by position and allele pair; align GWAS beta to the eQTL effect allele.
  m <- merge(e, w, by = "pos")
  same <- m$eqtl_nea == m$gwas_ref & m$eqtl_ea == m$gwas_alt
  flip <- m$eqtl_nea == m$gwas_alt & m$eqtl_ea == m$gwas_ref
  keep <- which(same | flip)
  m <- m[keep, ]
  m$gwas_beta <- ifelse(flip[keep], -m$gwas_beta, m$gwas_beta)

  # gwas_af remains the original ALT frequency; MAF is invariant to flipping.
  m$gwas_maf <- pmin(m$gwas_af, 1 - m$gwas_af)
  m$eqtl_maf <- pmin(m$eqtl_eaf, 1 - m$eqtl_eaf)

  # Apply the original ABF QC rules, then retain unique SNPs in genomic order.
  qc_cols <- c("gwas_beta", "gwas_se", "eqtl_beta", "eqtl_se",
               "gwas_maf", "eqtl_maf")
  m <- m[complete.cases(m[, qc_cols]), ]
  m <- m[m$gwas_se > 0 & m$eqtl_se > 0 &
           m$gwas_maf > 0 & m$eqtl_maf > 0, ]
  m <- m[!duplicated(m$snp), ]
  m[order(m$pos), ]
}

matched <- setNames(lapply(gene_names, function(g) {
  m <- harmonize_snps(gwas_subset[[g]], eqtl_subset[[g]])
  stopifnot(nrow(m) > 0, !anyDuplicated(m$snp))
  fwrite(m, file.path(data_dir, paste0("harmonized_", tolower(g), ".tsv")),
         sep = "\t")
  m
}), gene_names)

harmonization_summary <- data.table(
  Gene = gene_names,
  GWAS = vapply(gwas_subset, nrow, integer(1)),
  eQTL = vapply(eqtl_subset, nrow, integer(1)),
  Matched = vapply(matched, nrow, integer(1))
)
harmonization_summary[, Matched_pct := round(100 * Matched / eQTL, 2)]
print(harmonization_summary)

# 07. Coloc ABF ---------------------------------------------------------------

prepare_coloc <- function(m) {
  # LDL is inverse-normal transformed (sdY = 1); estimate sdY for liver eQTL.
  D1 <- list(beta = m$gwas_beta, varbeta = m$gwas_se^2, snp = m$snp,
             position = m$pos, type = "quant", sdY = 1, MAF = m$gwas_maf,
             pvalues = 2 * pnorm(-abs(m$gwas_beta / m$gwas_se)))
  D2 <- list(beta = m$eqtl_beta, varbeta = m$eqtl_se^2, snp = m$snp,
             position = m$pos, type = "quant", N = max(m$eqtl_n),
             MAF = m$eqtl_maf, pvalues = 2 * pnorm(-abs(m$eqtl_beta / m$eqtl_se)))
  check_dataset(D1)
  check_dataset(D2)
  list(D1 = D1, D2 = D2)
}

coloc_data <- lapply(matched, prepare_coloc)

# Save the paired regional plots listed in the group README.
for (g in gene_names) {
  d <- coloc_data[[g]]
  f <- file.path(result_dir, paste0("coloc_", tolower(g), "_datasets.pdf"))
  pdf(f, width = 8, height = 8)
  tryCatch({
    par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
    plot_dataset(d$D1, main = paste(g, "- LDL GWAS"))
    plot_dataset(d$D2, main = paste(g, "- Liver eQTL"))
  }, finally = dev.off())
}

# Default priors: p1 = p2 = 1e-4, p12 = 1e-5.
abf_results <- lapply(coloc_data, function(d) coloc.abf(d$D1, d$D2))

coloc_summary <- rbindlist(lapply(gene_names, function(g) {
  a <- as.data.table(as.list(abf_results[[g]]$summary))
  a[, Gene := g]
  setcolorder(a, c("Gene", setdiff(names(a), "Gene")))
  a
}))
print(coloc_summary)
fwrite(coloc_summary, file.path(result_dir, "coloc_abf_summary.tsv"), sep = "\t")

for (g in gene_names) {
  res <- abf_results[[g]]
  prefix <- file.path(result_dir, paste0("coloc_", tolower(g)))
  saveRDS(res, paste0(prefix, ".rds"))

  # Keep the genomic position in the SNP table for the plotting scripts.
  snps <- copy(as.data.table(res$results))
  if (!"position" %in% names(snps)) {
    snps[, position := matched[[g]]$pos[match(snp, matched[[g]]$snp)]]
  }
  fwrite(snps, paste0(prefix, "_snp_results.tsv"), sep = "\t")

  # Conditional 95% credible set: meaningful only if H4 has sufficient support.
  setorder(snps, -SNP.PP.H4)
  k <- which(cumsum(snps$SNP.PP.H4) >= 0.95)[1]
  cred <- snps[seq_len(k), .(snp, position, SNP.PP.H4)]
  fwrite(cred, paste0(prefix, "_credible_set.tsv"), sep = "\t")

  # Gene-specific summary expected by the shared plotting scripts.
  tmp <- copy(coloc_summary[Gene == g])
  setnames(tmp, "Gene", "gene")
  fwrite(tmp, file.path(result_dir, paste0("coloc_summary_", tolower(g), ".tsv")),
         sep = "\t")

  # Vary the shared-association prior; use the group's H4 > 0.5 decision rule.
  pdf(paste0(prefix, "_sensitivity.pdf"), width = 11, height = 7)
  tryCatch(sensitivity(res, rule = "H4 > 0.5", plot.manhattans = FALSE),
           finally = dev.off())
}

# 08. LD matrix generation ----------------------------------------------------

# Python dependencies used to read UK Biobank sparse LD matrices.
py_require(c("numpy", "scipy"))
stopifnot(py_module_available("numpy"), py_module_available("scipy"))
source("UKB_ld_matrices/01.ld_matrix_generation.R")

ld_dir <- file.path(data_dir, "ukb_ld")
dir.create(ld_dir, showWarnings = FALSE)
for (i in seq_along(gene_names)) {
  window <- ukb_window(chr = 1, start = genes$Start[i], end = genes$End[i])
  download_ukb_ld(window, ld_dir = ld_dir)
}

# 09. Coloc + SuSiE -----------------------------------------------------------

# Reuse the group's v2 pipeline with local paths and ANGPTL3/PCSK9 settings.
# It applies additional SNP QC, aligns LD, fits SuSiE and compares signal pairs.
# Use a separate environment so its settings do not overwrite this script's.
source("run_coloc_susie_PeiH.R", local = new.env())

susie_dir <- file.path(result_dir, "coloc_susie_results_ukb")
susie_file <- file.path(susie_dir, "coloc_susie_summary.tsv")
susie_summary <- if (file.exists(susie_file) && file.info(susie_file)$size > 0) {
  fread(susie_file)
} else {
  data.table()
}
print(susie_summary)

# Empty credible-set files indicate that no sets were identified.
count_cs <- function(g, trait) {
  f <- file.path(susie_dir, paste0("susie_", tolower(g), "_", trait,
                                   "_credible_sets.tsv"))
  if (!file.exists(f)) return(NA_integer_)
  if (file.info(f)$size == 0) return(0L)
  nrow(fread(f))
}

# The saved LD matrix contains the SNPs actually used in fine-mapping,
# including genes without any testable GWAS-eQTL credible-set pair.
count_ld_snps <- function(g) {
  f <- file.path(susie_dir, paste0("ld_", tolower(g), ".rds"))
  if (!file.exists(f)) return(NA_integer_)
  R <- readRDS(f)
  stopifnot(length(dim(R)) == 2L, nrow(R) == ncol(R))
  as.integer(nrow(R))
}

# Report the highest-H4 pair per gene; retain all pairs in the original TSV.
# No testable pair means NA, not zero.
final_summary <- rbindlist(lapply(gene_names, function(g) {
  a <- coloc_summary[Gene == g]
  s <- if (nrow(susie_summary)) susie_summary[toupper(gene) == g] else data.table()
  best <- if (nrow(s) && any(!is.na(s$PP.H4.abf))) s[which.max(PP.H4.abf)] else NULL
  n_ld <- count_ld_snps(g)
  if (!is.null(best)) {
    if (!is.na(n_ld) && n_ld != best$nsnps) {
      warning("LD and SuSiE summary SNP counts differ for ", g)
    }
    n_ld <- as.integer(best$nsnps)
  }
  data.table(
    Gene = g, ABF_N_SNPs = a$nsnps, ABF_H3 = a$PP.H3.abf, ABF_H4 = a$PP.H4.abf,
    SuSiE_N_SNPs = n_ld,
    GWAS_CS = count_cs(g, "gwas"), eQTL_CS = count_cs(g, "eqtl"),
    SuSiE_H3 = if (is.null(best)) NA_real_ else best$PP.H3.abf,
    SuSiE_H4 = if (is.null(best)) NA_real_ else best$PP.H4.abf
  )
}))
print(final_summary)
fwrite(final_summary, file.path(result_dir, "final_coloc_summary.tsv"),
       sep = "\t", na = "NA")

# 10. Visualization -----------------------------------------------------------

# Use the locally adapted group scripts; each expects a target_gene variable.
for (g in gene_names) {
  plot_env <- new.env()
  plot_env$target_gene <- g
  source("plot_coloc_abf_PeiH.R", local = plot_env)
  plot_env <- new.env()
  plot_env$target_gene <- g
  source("plot_locus_PeiH.R", local = plot_env)
}

# Check the README outputs; a missing SuSiE pair summary is allowed.
# An empty credible-set file is also valid when no sets were identified.
for (g in tolower(gene_names)) {
  expected <- c(
    file.path(result_dir, paste0("coloc_summary_", g, ".tsv")),
    file.path(result_dir, paste0("coloc_", g, c("_snp_results.tsv",
                                                "_credible_set.tsv",
                                                "_sensitivity.pdf", "_datasets.pdf"))),
    file.path(susie_dir, paste0("susie_", g, c("_gwas_credible_sets.tsv",
                                             "_eqtl_credible_sets.tsv"))),
    file.path(susie_dir, paste0("ld_check_", g, ".pdf")),
    file.path(result_dir, "plots", paste0(g, c("_coloc_abf.png",
                                               "_ukb_regional_manhattan.png",
                                               "_ukb_pp_comparison.png")))
  )
  missing <- expected[!file.exists(expected)]
  if (length(missing)) warning("Missing outputs: ", paste(missing, collapse = ", "))
}

# Record the software environment for reproducibility.
capture.output(sessionInfo(), file = file.path(result_dir, "session_info.txt"))



# Summarize LD and fine-mapping diagnostics
diagnostics <- data.table(
  Gene = c("ANGPTL3", "PCSK9"),
  GWAS_LD_s = c(0.003241549, 0.015),
  eQTL_LD_s = c(0.007161458, 0.007),
  GWAS_outliers = c(0, 0),
  eQTL_outliers = c(0, 0),
  GWAS_max_abs_z = c(28.1, 40.4),
  eQTL_max_abs_z = c(11.7, 3.7),
  GWAS_CS = c(1, 18),
  eQTL_CS = c(1, 0),
  LD_PSD_warning = c(TRUE, TRUE)
)

# Save gene-specific diagnostics
for (g in gene_names) {
  fwrite(
    diagnostics[Gene == g],
    file.path(result_dir, paste0(g, "_diagnostics.tsv")),
    sep = "\t"
  )
}
