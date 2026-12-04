#!/usr/bin/env Rscript
# =============================================================================
# 02.coloc_susie.R — GWAS (GLGC LDL) x liver eQTL (Broadaway 2024) colocalization
#                    using a UKB LD matrix from 01.ld_matrix_generation.R
#
# Three analyses, one gene/region per run:
#   A. coloc.abf          : marginal GWAS  x  each eQTL signal (single-variant coloc)
#   B. SuSiE + coloc (MAIN): SuSiE on GWAS (UKB LD) x each isolated eQTL signal
#                           (coloc.bf_bf; eQTL signals already conditioned in-sample)
#   C. coloc.susie (sens.) : SuSiE on GWAS AND on marginal eQTL (both UKB LD)
#
# Inputs (all hg19):
#   ld_rds        : output of 01.ld_matrix_generation.R  list(file, R, snps)
#   gwas_file     : GLGC sumstats for the region (e.g., tabix extract), with header
#   eqtl_marginal : Broadaway marginal file for this chromosome
#   eqtl_isolated : Broadaway isolated file for this chromosome ("" if none)
#
# Outputs (in outdir):
#   <gene>_coloc_summary.tsv     all coloc results (A, B, C), one row per signal pair
#   <gene>_credible_sets.tsv     SuSiE credible sets (GWAS; eQTL from analysis C)
#   <gene>_harmonization.tsv     SNP counts through each filtering step
#   <gene>_diagnostics.tsv       z/R consistency (estimate_s_rss, kriging outliers)
#   <gene>_kriging_flagged_snps.tsv  SNPs inconsistent with LD (likely allele/LD issues)
#   <gene>_coloc_plots.pdf       regional, locus-compare, PIP, eQTL signals,
#                                posterior bars, kriging diagnostics
#   <gene>_sensitivity.pdf       prior sensitivity (coloc::sensitivity)
#   <gene>_coloc_results.rds     everything above as R objects
#
# Usage (normally via run_coloc_susie.sh):
#   Rscript 02.coloc_susie.R --gene=APOB --chr=2 --tss=21266945
#       -> uses the default file layout under --proj (see cfg below)
#   Rscript 02.coloc_susie.R --gene=APOB --chr=2 --tss=21266945 \
#       --ld_rds=... --gwas_file=... --eqtl_marginal=... --eqtl_isolated=... --outdir=...
#   Any entry in `cfg` below can be overridden as --name=value
#   (--eqtl_isolated=none skips isolated signals).
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(susieR)
  library(coloc)
  library(ggplot2)
})

# =============================================================================
# CONFIG (edit defaults here, or override on the command line)
# =============================================================================
cfg <- list(
  gene          = "APOB",
  chr           = 2,
  tss           = 21266945,    # gene TSS (hg19); NA = not drawn, no region trim
  flank         = 1000000,     # analysis region = TSS +/- flank (within the LD window)
  proj          = "/work/users/m/e/melange/bcb784_proj",
  # File paths: "" = default layout under proj (same as run_coloc_susie.sh)
  #   ld_rds        {proj}/data/ld/ld_matrices/{gene}_ld.rds
  #   gwas_file     {proj}/data/gwas/regions/{gene}_glgc.txt
  #   eqtl_marginal {proj}/data/eqtl/marginal/chr{chr}_marginal.txt
  #   eqtl_isolated {proj}/data/eqtl/isolated/chr{chr}_isolated.txt  ("none" = skip)
  #   outdir        {proj}/results/coloc/{gene}
  ld_rds = "", gwas_file = "", eqtl_marginal = "", eqtl_isolated = "", outdir = "",

  # GLGC column names (check with: zcat file | head -1). Effect allele = ALT.
  gwas_chr = "CHROM", gwas_pos = "POS_b37", gwas_ea = "ALT", gwas_nea = "REF",
  gwas_beta = "EFFECT_SIZE", gwas_se = "SE", gwas_eaf = "POOLED_ALT_AF", gwas_n = "N",
  gwas_sdY = 1,                # LDL_INV = inverse-normal transformed -> SD units

  # Broadaway column names (from the data release page)
  eqtl_gene = "GeneSymbol", eqtl_variant = "Variant", eqtl_ea = "EA", eqtl_nea = "NEA",
  eqtl_beta = "Beta", eqtl_se = "SE", eqtl_eaf = "EAF", eqtl_n = "N",
  eqtl_signal = "SignalLead",

  # Filters / model settings
  min_n_frac    = 0.9,         # keep SNPs with N >= 0.9 * max(N) (meta-analysis)
  maf_min       = 0.01,        # drop rare variants: MAF < maf_min in either dataset
  L             = 10,          # initial SuSiE effects
  L_max         = 30,          # refit with larger L (steps of L) up to this if all effects form CSs
  min_abs_corr  = 0.5,         # credible-set purity filter
  p1 = 1e-4, p2 = 1e-4, p12 = 5e-6,   # coloc priors (coloc.susie defaults)
  h4_threshold  = 0.8,         # for reporting / sensitivity rule
  run_kriging   = TRUE,        # z/R diagnostics (adds a few minutes for >10k SNPs)
  drop_kriging_outliers = FALSE, # remove flagged SNPs before SuSiE
  run_full_susie = TRUE        # analysis C
)

# ---- command-line overrides: --name=value -----------------------------------
for (a in commandArgs(trailingOnly = TRUE)) {
  if (!grepl("^--[^=]+=", a)) stop("Arguments must look like --name=value: ", a)
  k <- sub("^--([^=]+)=.*$", "\\1", a); v <- sub("^--[^=]+=", "", a)
  if (!k %in% names(cfg)) stop("Unknown option --", k)
  cfg[[k]] <- if (v == "") "" else type.convert(v, as.is = TRUE)
}
dflt <- function(key, path) if (is.na(cfg[[key]]) || !nzchar(cfg[[key]])) cfg[[key]] <<- path
dflt("ld_rds",        file.path(cfg$proj, "data/ld/ld_matrices", paste0(cfg$gene, "_ld.rds")))
dflt("gwas_file",     file.path(cfg$proj, "data/gwas/regions", paste0(cfg$gene, "_glgc.txt")))
dflt("eqtl_marginal", file.path(cfg$proj, "data/eqtl/marginal", paste0("chr", cfg$chr, "_marginal.txt")))
dflt("eqtl_isolated", file.path(cfg$proj, "data/eqtl/isolated", paste0("chr", cfg$chr, "_isolated.txt")))
dflt("outdir",        file.path(cfg$proj, "results/coloc", cfg$gene))
if (identical(cfg$eqtl_isolated, "none")) cfg$eqtl_isolated <- ""
dir.create(cfg$outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(x) file.path(cfg$outdir, paste0(cfg$gene, "_", x))
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

# =============================================================================
# Helpers
# =============================================================================
need_cols <- function(d, cols, what) {
  miss <- setdiff(cols, names(d))
  if (length(miss))
    stop(what, ": missing column(s) ", paste(miss, collapse = ", "),
         "\n  Columns present: ", paste(names(d), collapse = ", "),
         "\n  Fix the column names in cfg (or pass --", what, "_...=NAME).")
}

# -log10 p from z, stable for huge |z| (GLGC z can exceed 30)
mlog10p <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)

# Align a sumstats table (pos, ea, nea, beta, se, eaf, n) to UKB alleles.
# All z are signed to UKB allele1. (Which UKB allele R is signed to does not
# matter, as long as every SNP uses the same one: a global flip leaves z'R^-1z
# unchanged. What matters is SNP-by-SNP consistency, which this guarantees.)
harmonize <- function(d, ukb, label) {
  d <- copy(d)[, `:=`(ea = toupper(ea), nea = toupper(nea))]
  n0 <- nrow(d)
  m <- merge(d, ukb, by.x = "pos", by.y = "position", allow.cartesian = TRUE)
  same <- m$ea == m$a1 & m$nea == m$a2
  flip <- m$ea == m$a2 & m$nea == m$a1
  m <- m[same | flip]; s <- ifelse(same[same | flip], 1, -1)
  n_match <- nrow(m); n_flip <- sum(s == -1)
  m[, beta := beta * s][, eaf := ifelse(s == 1, eaf, 1 - eaf)]
  pal <- paste0(m$a1, m$a2) %in% c("AT", "TA", "CG", "GC")
  m <- m[!pal]
  dup <- m$rsid[duplicated(m$rsid)]
  m <- m[!rsid %in% dup]
  m[, z := beta / se]
  log <- data.table(dataset = label, input = n0, allele_matched = n_match,
                    flipped = n_flip, palindromic_dropped = sum(pal),
                    duplicate_dropped = length(unique(dup)), kept = nrow(m))
  list(d = m[, .(rsid, pos, beta, se, z, eaf, n)], log = log)
}

n_filter <- function(d, frac) d[n >= frac * max(n, na.rm = TRUE)]

# Rare-variant filter (applied to each dataset, so shared SNPs pass in both)
maf_filter <- function(d, label) {
  keep <- is.finite(d$eaf) & pmin(d$eaf, 1 - d$eaf) >= cfg$maf_min
  msg(label, ": dropped ", sum(!keep), " of ", nrow(d), " variants with MAF < ", cfg$maf_min)
  d[keep]
}

coloc_ds <- function(d, sdY = NULL) {
  x <- list(snp = d$rsid, position = d$pos, beta = d$beta, varbeta = d$se^2,
            N = median(d$n), MAF = pmin(d$eaf, 1 - d$eaf), type = "quant")
  if (!is.null(sdY)) x$sdY <- sdY
  x
}

# Per-SNP log Bayes factors for one (isolated) signal
lbf_vec <- function(D) {
  p <- suppressWarnings(coloc:::process.dataset(D, suffix = ""))
  setNames(p[[grep("lABF", names(p))[1]]], p$snp)
}

# SuSiE with escalating L: start at cfg$L; if every effect forms a credible set,
# refit with L increased in steps of cfg$L, up to cfg$L_max (uses the current R)
fit_susie <- function(z, n, label) {
  Ls <- if (cfg$L >= cfg$L_max) cfg$L else unique(c(seq(cfg$L, cfg$L_max, by = cfg$L), cfg$L_max))
  for (L in Ls) {
    msg("SuSiE on ", label, " (L = ", L, ")")
    fit <- susie_rss(z = z, R = R, n = n, L = L, max_iter = 1000)
    cs  <- susie_get_cs(fit, Xcorr = R, min_abs_corr = cfg$min_abs_corr)
    if (length(cs$cs) < L) break
    if (L < max(Ls)) msg(label, ": all ", L, " effects form credible sets; refitting with larger L")
  }
  if (length(cs$cs) == L)
    warning(label, ": all ", L, " SuSiE effects form credible sets even at L_max; consider --L_max higher")
  msg(label, ": final L = ", L, ", ", length(cs$cs), " credible set(s); converged = ", fit$converged)
  list(fit = fit, cs = cs, L = L)
}

# Credible-set rows of a SuSiE fit as an lbf matrix (rows = signals)
cs_lbf <- function(fit, cs, snps, prefix) {
  if (is.null(cs$cs) || length(cs$cs) == 0) return(NULL)
  m <- fit$lbf_variable[cs$cs_index, , drop = FALSE]
  colnames(m) <- snps
  rownames(m) <- paste0(prefix, "_CS", seq_along(cs$cs))
  m
}

cs_table <- function(fit, cs, snp_tab, trait) {
  if (is.null(cs$cs) || length(cs$cs) == 0) return(NULL)
  rbindlist(lapply(seq_along(cs$cs), function(k) {
    i <- cs$cs[[k]]
    data.table(trait = trait, cs = paste0(trait, "_CS", k), rsid = snp_tab$rsid[i],
               pos = snp_tab$pos[i], pip = fit$pip[i],
               purity_min_abs_r = cs$purity[k, "min.abs.corr"],
               coverage = cs$coverage[k])
  }))[order(cs, -pip)]
}

# bf_bf summary -> tidy table with signal names
tidy_bf <- function(res, rn1, rn2, analysis) {
  if (is.null(res) || is.null(res$summary)) return(NULL)
  s <- as.data.table(res$summary)
  s[, `:=`(analysis = analysis, gwas_signal = rn1[idx1], eqtl_signal = rn2[idx2])]
  s[, .(analysis, gwas_signal, eqtl_signal, nsnps, gwas_top = hit1, eqtl_top = hit2,
        PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf)]
}

# =============================================================================
# 1. Load LD
# =============================================================================
msg("Loading LD: ", cfg$ld_rds)
ld <- readRDS(cfg$ld_rds)
ukb <- ld$snps[, .(rsid, position, a1 = toupper(allele1), a2 = toupper(allele2))]
# Unique SNP IDs: UKB repeats an rsID at multi-allelic sites (and may use "." for
# unnamed variants). Those become rsid_pos_a1_a2 so every row of R has its own ID.
dup_id <- ukb$rsid %in% ukb$rsid[duplicated(ukb$rsid)] | ukb$rsid %in% c(".", "", NA)
ukb[dup_id, rsid := paste(rsid, position, a1, a2, sep = "_")]
if (anyDuplicated(ukb$rsid)) stop("Could not make unique SNP IDs from the LD SNP table")
if (nrow(ld$R) != nrow(ukb)) stop("LD matrix and SNP table have different sizes")
dimnames(ld$R) <- list(ukb$rsid, ukb$rsid)
ld_chr <- as.character(unique(ld$snps$chromosome))
if (!is.na(cfg$chr) && sub("^chr", "", cfg$chr) != ld_chr)
  stop("LD matrix is chr", ld_chr, " but --chr=", cfg$chr, " (wrong ld_rds for this gene?)")
reg <- range(ukb$position)
if (is.finite(as.numeric(cfg$tss)) && is.finite(as.numeric(cfg$flank))) {
  want <- as.numeric(cfg$tss) + c(-1, 1) * as.numeric(cfg$flank)
  if (want[1] < reg[1] - 1e5 || want[2] > reg[2] + 1e5)
    warning("TSS +/- flank extends beyond the LD matrix; analysis limited to the LD range")
  reg <- c(max(reg[1], want[1]), min(reg[2], want[2]))
}
msg(sprintf("LD: %d SNPs, chr%s:%d-%d (%d multi-allelic/unnamed IDs made unique)",
            nrow(ukb), ld_chr, reg[1], reg[2], sum(dup_id)))

# =============================================================================
# 2. GWAS (GLGC)
# =============================================================================
msg("Reading GWAS: ", cfg$gwas_file)
gw_raw <- fread(cfg$gwas_file)
gcols <- unlist(cfg[c("gwas_chr", "gwas_pos", "gwas_ea", "gwas_nea", "gwas_beta",
                      "gwas_se", "gwas_eaf", "gwas_n")])
need_cols(gw_raw, gcols, "gwas")
gw <- gw_raw[, ..gcols]
setnames(gw, c("chr", "pos", "ea", "nea", "beta", "se", "eaf", "n"))
gw <- gw[sub("^chr", "", chr) == ld_chr & pos >= reg[1] & pos <= reg[2] &
           is.finite(beta) & is.finite(se) & se > 0]
n_gw_region <- nrow(gw)
gw <- n_filter(gw, cfg$min_n_frac)
n_gw_nfilt <- nrow(gw)
gw <- maf_filter(gw, "GWAS")
h_gw <- harmonize(gw, ukb, "GWAS")
h_gw$log[, `:=`(in_region = n_gw_region, after_N_filter = n_gw_nfilt, after_MAF_filter = nrow(gw))]

# =============================================================================
# 3. eQTL (Broadaway): marginal + isolated signals for this gene
# =============================================================================
read_eqtl <- function(file, label) {
  d <- fread(file)
  ecols <- unlist(cfg[c("eqtl_gene", "eqtl_variant", "eqtl_ea", "eqtl_nea",
                        "eqtl_beta", "eqtl_se", "eqtl_eaf", "eqtl_n")])
  need_cols(d, ecols, "eqtl")
  d <- d[get(cfg$eqtl_gene) == cfg$gene]
  if (!nrow(d)) return(NULL)
  vp <- tstrsplit(d[[cfg$eqtl_variant]], "_", fixed = TRUE)  # chr_pos_NEA_EA
  x <- data.table(chr = sub("^chr", "", vp[[1]]), pos = as.numeric(vp[[2]]),
                  ea = d[[cfg$eqtl_ea]], nea = d[[cfg$eqtl_nea]],
                  beta = d[[cfg$eqtl_beta]], se = d[[cfg$eqtl_se]],
                  eaf = d[[cfg$eqtl_eaf]], n = d[[cfg$eqtl_n]])
  if (cfg$eqtl_signal %in% names(d)) x[, signal := d[[cfg$eqtl_signal]]]
  x[chr == ld_chr & pos >= reg[1] & pos <= reg[2] & is.finite(beta) & se > 0]
}

msg("Reading eQTL marginal: ", cfg$eqtl_marginal)
eq_m <- read_eqtl(cfg$eqtl_marginal, "marginal")
if (is.null(eq_m) || !nrow(eq_m)) stop("No marginal eQTL rows for ", cfg$gene, " in the LD region")
eq_m <- n_filter(eq_m, cfg$min_n_frac)
eq_m <- maf_filter(eq_m, "eQTL marginal")
h_eqm <- harmonize(eq_m, ukb, "eQTL_marginal")

eq_iso <- NULL
if (!is.na(cfg$eqtl_isolated) && nzchar(cfg$eqtl_isolated) && file.exists(cfg$eqtl_isolated)) {
  msg("Reading eQTL isolated: ", cfg$eqtl_isolated)
  eq_iso <- read_eqtl(cfg$eqtl_isolated, "isolated")
}

# eQTL signals for coloc: isolated (multi-signal gene) or marginal (single signal)
eqtl_signals <- list()
if (!is.null(eq_iso) && nrow(eq_iso) && "signal" %in% names(eq_iso)) {
  for (sl in unique(eq_iso$signal)) {
    d <- maf_filter(n_filter(eq_iso[signal == sl], cfg$min_n_frac), paste0("eQTL isolated ", sl))
    eqtl_signals[[paste0("eQTL_", sl)]] <- harmonize(d, ukb, paste0("eQTL_iso_", sl))
  }
  msg(length(eqtl_signals), " isolated eQTL signal(s): ", paste(names(eqtl_signals), collapse = ", "))
} else {
  eqtl_signals[["eQTL_marginal"]] <- h_eqm
  msg("Single-signal gene: using marginal eQTL as the eQTL signal")
}

# =============================================================================
# 4. Shared SNP set (GWAS ∩ marginal eQTL ∩ UKB)
# =============================================================================
shared <- intersect(intersect(h_gw$d$rsid, h_eqm$d$rsid), rownames(ld$R))
shared <- ukb$rsid[ukb$rsid %in% shared]          # keep genomic order
if (length(shared) < 50) stop("Only ", length(shared), " shared SNPs; check allele/position matching")
gwd <- h_gw$d[match(shared, rsid)]
eqd <- h_eqm$d[match(shared, rsid)]
R   <- ld$R[shared, shared]
msg(length(shared), " shared SNPs")

# =============================================================================
# 5. z / R consistency diagnostics
# =============================================================================
diag_tab <- data.table()
krig_plots <- list(); flagged <- list()
attr(R, "eigen") <- eigen(R, symmetric = TRUE)     # reused by susieR functions

check_rss <- function(z, n, label) {
  s <- estimate_s_rss(z, R, n)
  out <- data.table(dataset = label, n_snps = length(z), s = s, kriging_outliers = NA_integer_)
  bad <- character(0)
  if (isTRUE(cfg$run_kriging)) {
    kr <- kriging_rss(z, R, n, s = s)
    cd <- as.data.table(kr$conditional_dist)
    # susieR vignette rule (logLR > 2 & |z| > 2), plus |standardized diff| > 5,
    # which still flags allele errors when very large z saturate the logLR
    bad <- shared[(cd$logLR > 2 & abs(cd$z) > 2) | abs(cd$z_std_diff) > 5]
    out$kriging_outliers <- length(bad)
    flagged[[label]] <<- data.table(dataset = label, rsid = shared, cd)[rsid %in% bad]
    krig_plots[[label]] <<- kr$plot +
      labs(title = paste0("z vs. expected from LD: ", label),
           subtitle = sprintf("estimate_s_rss s = %.3f (near 0 = consistent); %d flagged SNPs", s, length(bad)))
  }
  list(tab = out, bad = bad)
}

msg("z/R diagnostics (GWAS)")
dg <- check_rss(gwd$z, median(gwd$n), "GWAS")
msg("z/R diagnostics (eQTL marginal)")
de <- check_rss(eqd$z, median(eqd$n), "eQTL_marginal")
diag_tab <- rbind(dg$tab, de$tab)
print(diag_tab)

if (isTRUE(cfg$drop_kriging_outliers)) {
  drop <- union(dg$bad, de$bad)
  if (length(drop)) {
    msg("Dropping ", length(drop), " kriging outliers")
    keep <- !shared %in% drop
    shared <- shared[keep]; gwd <- gwd[keep]; eqd <- eqd[keep]
    R <- ld$R[shared, shared]; attr(R, "eigen") <- eigen(R, symmetric = TRUE)
  }
}

# =============================================================================
# 6. Analysis A: coloc.abf (marginal GWAS x each eQTL signal)
# =============================================================================
msg("Analysis A: coloc.abf")
D_g <- coloc_ds(gwd, sdY = cfg$gwas_sdY)
abf_res <- list(); tabA <- list()
for (nm in names(eqtl_signals)) {
  De <- coloc_ds(eqtl_signals[[nm]]$d)
  r <- suppressWarnings(suppressMessages(  # sdY estimated from MAF/N for eQTL
    coloc.abf(D_g, De, p1 = cfg$p1, p2 = cfg$p2, p12 = cfg$p12)))
  abf_res[[nm]] <- list(res = r, D1 = D_g, D2 = De)
  tabA[[nm]] <- data.table(analysis = "A_coloc.abf", gwas_signal = "GWAS_marginal",
                           eqtl_signal = nm, nsnps = r$summary[["nsnps"]],
                           gwas_top = gwd$rsid[which.max(abs(gwd$z))],
                           eqtl_top = eqtl_signals[[nm]]$d$rsid[which.max(abs(eqtl_signals[[nm]]$d$z))],
                           PP.H0.abf = r$summary[["PP.H0.abf"]], PP.H1.abf = r$summary[["PP.H1.abf"]],
                           PP.H2.abf = r$summary[["PP.H2.abf"]], PP.H3.abf = r$summary[["PP.H3.abf"]],
                           PP.H4.abf = r$summary[["PP.H4.abf"]])
}
tabA <- rbindlist(tabA)

# =============================================================================
# 7. Analysis B (MAIN): SuSiE GWAS x isolated eQTL signals
# =============================================================================
sg <- fit_susie(gwd$z, median(gwd$n), "GWAS")
fit_g <- sg$fit; cs_g <- sg$cs; L_g <- sg$L
lbf_g <- cs_lbf(fit_g, cs_g, shared, "GWAS")

lbf_e <- do.call(rbind, lapply(names(eqtl_signals), function(nm) {
  v <- lbf_vec(coloc_ds(eqtl_signals[[nm]]$d))
  v[shared]                                         # NA where SNP absent
}))
rownames(lbf_e) <- names(eqtl_signals); colnames(lbf_e) <- shared
lbf_e[is.na(lbf_e)] <- 0                            # absent SNP -> no evidence

resB <- NULL; tabB <- NULL
if (!is.null(lbf_g)) {
  msg("Analysis B: coloc.bf_bf (SuSiE GWAS x isolated eQTL)")
  resB <- coloc.bf_bf(lbf_g, lbf_e, p1 = cfg$p1, p2 = cfg$p2, p12 = cfg$p12)
  tabB <- tidy_bf(resB, rownames(lbf_g), rownames(lbf_e), "B_susie_x_isolated")
} else {
  msg("Analysis B skipped: no GWAS credible sets (see analysis A)")
}

# =============================================================================
# 8. Analysis C (sensitivity): SuSiE on both sides
# =============================================================================
fit_e <- NULL; cs_e <- NULL; L_e <- NA; resC <- NULL; tabC <- NULL
if (isTRUE(cfg$run_full_susie)) {
  se <- fit_susie(eqd$z, median(eqd$n), "eQTL marginal")
  fit_e <- se$fit; cs_e <- se$cs; L_e <- se$L
  lbf_es <- cs_lbf(fit_e, cs_e, shared, "eQTL")
  if (!is.null(lbf_g) && !is.null(lbf_es)) {
    msg("Analysis C: coloc.bf_bf (SuSiE GWAS x SuSiE eQTL)")
    resC <- coloc.bf_bf(lbf_g, lbf_es, p1 = cfg$p1, p2 = cfg$p2, p12 = cfg$p12)
    tabC <- tidy_bf(resC, rownames(lbf_g), rownames(lbf_es), "C_susie_x_susie")
  } else msg("Analysis C skipped: no credible sets in one trait")
}

# =============================================================================
# 9. Tables
# =============================================================================
summ <- rbindlist(list(tabA, tabB, tabC), fill = TRUE)
summ[, call := fifelse(PP.H4.abf >= cfg$h4_threshold, "H4: shared",
                fifelse(PP.H3.abf >= cfg$h4_threshold, "H3: distinct",
                fifelse(PP.H1.abf + PP.H2.abf + PP.H0.abf >= cfg$h4_threshold,
                        "H0-H2: no signal in >=1 trait", "inconclusive")))]
num <- grep("^PP", names(summ), value = TRUE)
summ[, (num) := lapply(.SD, signif, 3), .SDcols = num]
fwrite(summ, out("coloc_summary.tsv"), sep = "\t")

snp_tab <- data.table(rsid = shared, pos = gwd$pos, z_gwas = gwd$z, z_eqtl = eqd$z)
cs_all <- rbindlist(list(cs_table(fit_g, cs_g, snp_tab, "GWAS"),
                         if (!is.null(fit_e)) cs_table(fit_e, cs_e, snp_tab, "eQTL")), fill = TRUE)
if (nrow(cs_all)) fwrite(cs_all, out("credible_sets.tsv"), sep = "\t")

hlog <- rbindlist(c(list(h_gw$log, h_eqm$log), lapply(eqtl_signals, `[[`, "log")), fill = TRUE)
hlog <- unique(hlog, by = "dataset")
fwrite(hlog, out("harmonization.tsv"), sep = "\t")
fwrite(diag_tab, out("diagnostics.tsv"), sep = "\t")
if (length(flagged)) fwrite(rbindlist(flagged), out("kriging_flagged_snps.tsv"), sep = "\t")

msg("Results:"); print(summ[, .(analysis, gwas_signal, eqtl_signal, nsnps, PP.H3.abf, PP.H4.abf, call)])

# =============================================================================
# 10. Plots
# =============================================================================
msg("Plotting")
ink <- "#0b0b0b"; ink2 <- "#52514e"; grid_col <- "#e6e5e0"
theme_coloc <- theme_minimal(base_size = 10) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
        strip.text = element_text(face = "bold", hjust = 0, colour = ink),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = ink2),
        legend.position = "right")
# Standard LocusZoom r2 colours; reference SNP = purple diamond
r2_cols <- c("0-0.2" = "#357EBD", "0.2-0.4" = "#46B8DA", "0.4-0.6" = "#5CB85C",
             "0.6-0.8" = "#EEA236", "0.8-1" = "#D43F3A")
r2_cols_reg <- c(r2_cols, "LD unavailable" = "#c3c2b7")   # regional plot: variants absent from UKB LD
cs_cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
lead_col <- "#9632B8"
tss_layer <- if (is.finite(as.numeric(cfg$tss)))
  geom_vline(xintercept = as.numeric(cfg$tss) / 1e6, linetype = "dashed", colour = ink2, linewidth = 0.4)
# Significance thresholds: blue = suggestive (1e-5), red = genome-wide (5e-8)
thr_layers <- list(
  geom_hline(yintercept = -log10(1e-5), linetype = "dashed", colour = "#357EBD", linewidth = 0.4),
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "#B94747", linewidth = 0.4))

# Reference SNPs for LD colouring: top-PIP SNP of each GWAS credible set
# (so a second GWAS signal gets its own view), else the GWAS lead
ref_idx <- if (!is.null(cs_g$cs) && length(cs_g$cs))
  vapply(cs_g$cs, function(i) i[which.max(fit_g$pip[i])], integer(1)) else which.max(abs(gwd$z))
ref_lab <- if (!is.null(cs_g$cs) && length(cs_g$cs)) paste0("GWAS_CS", seq_along(ref_idx)) else "GWAS lead"

r2_fill <- scale_fill_manual(values = r2_cols, limits = names(r2_cols), drop = FALSE,
                             name = expression(r^2 ~ "to reference SNP"))
snp_layers <- function() list(
  geom_point(data = function(d) d[!d$is_ref], aes(fill = r2_bin), shape = 21,
             colour = "#fcfcfb", stroke = 0.3, size = 2, show.legend = TRUE),
  geom_point(data = function(d) d[d$is_ref], shape = 23, fill = lead_col,
             colour = "#fcfcfb", stroke = 0.6, size = 3.5))

# Regional plot: all region variants; r2 from the full UKB matrix where available
r2_fill_reg <- scale_fill_manual(values = r2_cols_reg, limits = names(r2_cols_reg), drop = FALSE,
                                 name = expression(r^2 ~ "to reference SNP"))
ukb_key <- paste(ukb$position, pmin(ukb$a1, ukb$a2), pmax(ukb$a1, ukb$a2))
reg_tab <- function(x, trait, rid) {
  a1 <- toupper(x$ea); a2 <- toupper(x$nea)
  ld_id <- ukb$rsid[match(paste(x$pos, pmin(a1, a2), pmax(a1, a2)), ukb_key)]
  ok <- !is.na(ld_id)
  r2 <- rep(NA_real_, nrow(x)); r2[ok] <- ld$R[rid, ld_id[ok]]^2
  bin <- as.character(cut(r2, c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf), labels = names(r2_cols)))
  bin[!ok] <- "LD unavailable"
  data.table(trait = trait, pos = x$pos, mlp = mlog10p(x$beta / x$se), r2 = r2,
             r2_bin = factor(bin, levels = names(r2_cols_reg)), is_ref = ok & ld_id == rid)
}

plots <- list()
for (k in seq_along(ref_idx)) {
  ri <- ref_idx[k]; rid <- snp_tab$rsid[ri]
  d <- copy(snp_tab)[, r2 := R[ri, ]^2]
  d[, r2_bin := cut(r2, c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf), labels = names(r2_cols))]
  d[, is_ref := seq_len(.N) == ri]
  setorder(d, is_ref, r2)

  # P1. Regional association (GWAS + eQTL marginal), coloured by r2 to reference SNP
  reg_dt <- rbind(reg_tab(gw, "GWAS: LDL (GLGC EUR)", rid),
                  reg_tab(eq_m, paste0("eQTL: ", cfg$gene, " (liver, marginal)"), rid))
  setorder(reg_dt, is_ref, r2)    # LD unavailable (NA) drawn first, reference SNP last
  plots[[paste0("regional_", k)]] <- ggplot(reg_dt, aes(pos / 1e6, mlp)) +
    tss_layer + thr_layers + snp_layers() +
    facet_wrap(~trait, ncol = 1, scales = "free_y") + r2_fill_reg +
    labs(x = paste0("chr", ld_chr, " position (Mb, hg19)"), y = expression(-log[10](p)),
         title = paste0(cfg$gene, " locus: GWAS and eQTL association (", ref_lab[k], ")"),
         subtitle = paste0("Diamond = reference SNP ", rid, " (top SNP of ", ref_lab[k], "); LD from UKB",
                           if (is.finite(as.numeric(cfg$tss))) "; dashed grey = TSS" else "",
                           "; blue/red dashed = p = 1e-5 / 5e-8")) +
    theme_coloc

  # P2. Locus-compare scatter
  plots[[paste0("locuscompare_", k)]] <- ggplot(d, aes(mlog10p(z_eqtl), mlog10p(z_gwas))) +
    snp_layers() + r2_fill +
    labs(x = expression("eQTL" ~ -log[10](p)), y = expression("GWAS" ~ -log[10](p)),
         title = paste0("Locus-compare (", ref_lab[k], ", reference ", rid, ")"),
         subtitle = "Shared variant: SNPs in high LD with the reference rise together on both axes; two arms = distinct signals") +
    theme_coloc
}

# P3. SuSiE PIPs with credible sets
pip_panel <- function(fit, cs, trait, prefix) {
  d <- copy(snp_tab)[, pip := fit$pip][, cs := "none"]
  if (!is.null(cs$cs)) for (k in seq_along(cs$cs)) d$cs[cs$cs[[k]]] <- paste0(prefix, "_CS", k)
  d[, trait := trait]
  d
}
pip_dt <- pip_panel(fit_g, cs_g, "GWAS (SuSiE, UKB LD)", "GWAS")
if (!is.null(fit_e)) pip_dt <- rbind(pip_dt, pip_panel(fit_e, cs_e, "eQTL marginal (SuSiE, UKB LD)", "eQTL"))
cs_levels <- unique(pip_dt[cs != "none", cs])
cs_levels <- cs_levels[order(!grepl("^GWAS", cs_levels), as.integer(sub(".*_CS", "", cs_levels)))]  # GWAS first
plots$pip <- ggplot(pip_dt, aes(pos / 1e6, pip)) +
  tss_layer +
  geom_point(data = pip_dt[cs == "none"], colour = "#c3c2b7", size = 1.2) +
  geom_point(data = pip_dt[cs != "none"], aes(fill = factor(cs, levels = cs_levels)), shape = 21, colour = "#fcfcfb",
             stroke = 0.4, size = 2.8) +
  facet_wrap(~trait, ncol = 1) +
  scale_fill_manual(values = setNames(cs_cols[seq_along(cs_levels)], cs_levels), name = "Credible set") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = paste0("chr", ld_chr, " position (Mb, hg19)"), y = "Posterior inclusion probability",
       title = "SuSiE fine-mapping", subtitle = paste0("95% credible sets, purity (min |r|) >= ", cfg$min_abs_corr)) +
  theme_coloc

# P4. eQTL signals used for coloc (isolated = conditional statistics)
sig_dt <- rbindlist(lapply(names(eqtl_signals), function(nm) {
  d <- eqtl_signals[[nm]]$d
  data.table(signal = nm, pos = d$pos, mlp = mlog10p(d$z),
             top = seq_len(nrow(d)) == which.max(abs(d$z)))
}))
plots$eqtl_signals <- ggplot(sig_dt, aes(pos / 1e6, mlp)) +
  tss_layer +
  geom_point(data = sig_dt[!(top)], colour = "#2a78d6", alpha = 0.6, size = 1.3) +
  geom_point(data = sig_dt[(top)], shape = 23, fill = lead_col, colour = "#fcfcfb", size = 3.2) +
  facet_wrap(~signal, ncol = 1, scales = "free_y") +
  labs(x = paste0("chr", ld_chr, " position (Mb, hg19)"), y = expression(-log[10](p)),
       title = "eQTL signals entering coloc",
       subtitle = "Isolated (conditional) statistics per SignalLead, or marginal for single-signal genes") +
  theme_coloc

# P5. Posterior probabilities per test
post <- melt(summ[, .(test = paste(analysis, "|", gwas_signal, "x", eqtl_signal),
                      PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf)],
             id.vars = "test", variable.name = "hyp", value.name = "pp")
post[, hyp := factor(sub("PP\\.(H\\d)\\.abf", "\\1", hyp), levels = c("H0", "H1", "H2", "H3", "H4"))]
post[, test := factor(test, levels = rev(unique(summ[, paste(analysis, "|", gwas_signal, "x", eqtl_signal)])))]
hyp_cols <- c(H0 = "#e6e5e0", H1 = "#c3c2b7", H2 = "#8f8e88", H3 = "#eb6834", H4 = "#2a78d6")
h4_lab <- summ[, .(test = factor(paste(analysis, "|", gwas_signal, "x", eqtl_signal), levels = levels(post$test)),
                   lab = sprintf("H4 %.2f", PP.H4.abf))]
plots$posteriors <- ggplot(post, aes(pp, test, fill = hyp)) +
  geom_col(width = 0.65, colour = "#fcfcfb", linewidth = 0.4) +
  geom_text(data = h4_lab, aes(x = 1.02, y = test, label = lab), inherit.aes = FALSE,
            hjust = 0, size = 3, colour = ink) +
  geom_vline(xintercept = cfg$h4_threshold, linetype = "dotted", colour = ink2) +
  scale_fill_manual(values = hyp_cols, name = NULL,
                    labels = c(H0 = "H0 no signal", H1 = "H1 GWAS only", H2 = "H2 eQTL only",
                               H3 = "H3 distinct variants", H4 = "H4 shared variant")) +
  scale_x_continuous(limits = c(0, 1.18), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = "Posterior probability", y = NULL,
       title = "Colocalization posteriors",
       subtitle = "A = coloc.abf (marginal); B = SuSiE GWAS x isolated eQTL (main); C = SuSiE x SuSiE") +
  theme_coloc + theme(panel.grid.major.y = element_blank(), legend.position = "bottom")

pdf(out("coloc_plots.pdf"), width = 9, height = 6.5)
for (p in plots) print(p)
for (p in krig_plots) print(p + theme_coloc)
dev.off()

# Prior sensitivity (base graphics from coloc)
pdf(out("sensitivity.pdf"), width = 9, height = 6)
rule <- paste("H4 >", cfg$h4_threshold)
for (nm in names(abf_res)) {
  tryCatch({
    sensitivity(abf_res[[nm]]$res, rule = rule, plot.manhattans = FALSE)
    title(sub = paste("A: coloc.abf, GWAS marginal x", nm), cex.sub = 0.8)
  }, error = function(e) msg("sensitivity (A, ", nm, ") failed: ", conditionMessage(e)))
}
for (x in list(list(res = resB, tag = "B: SuSiE GWAS x isolated eQTL"),
               list(res = resC, tag = "C: SuSiE GWAS x SuSiE eQTL"))) {
  if (is.null(x$res) || is.null(x$res$summary)) next
  s <- x$res$summary
  for (i in seq_len(nrow(s)))
    tryCatch({
      sensitivity(x$res, rule = rule, row = i, plot.manhattans = FALSE)
      title(sub = paste0(x$tag, " (pair ", s$idx1[i], " x ", s$idx2[i], ")"), cex.sub = 0.8)
    }, error = function(e) msg("sensitivity (", x$tag, " row ", i, ") failed: ", conditionMessage(e)))
}
dev.off()

# =============================================================================
# 11. Save
# =============================================================================
saveRDS(list(cfg = cfg, shared = shared, summary = summ, credible_sets = cs_all,
             harmonization = hlog, diagnostics = diag_tab,
             fit_gwas = fit_g, cs_gwas = cs_g, fit_eqtl = fit_e, cs_eqtl = cs_e,
             L_gwas = L_g, L_eqtl = L_e,
             abf = abf_res, bfbf_B = resB, bfbf_C = resC, snp_table = snp_tab),
        out("coloc_results.rds"))
msg("Done. Outputs in ", cfg$outdir)
