#!/usr/bin/env Rscript
set.seed(20260817)
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
  library(data.table)
})

orig <- "${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/extensions/20260817_shared_locus_finemap_qtl"
rev <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
out_mst <- file.path(rev, "results", "r3_5_mst1_local")
out_ann <- file.path(rev, "results", "r2_5_sldsc_enrichment")

# 1. Load Block 464 4-GWAS common data, LD, and sample sizes
bim <- fread(file.path(orig, "data", "ld", "block464_1000G_EUR.bim"), header = FALSE,
             col.names = c("chr", "rsid", "cm", "pos37", "a1", "a2"))
gwas <- fread(file.path(orig, "data", "prepared", "block464_four_gwas_common.tsv.gz"))
gwas <- gwas[match(bim$rsid, gwas$rsid)]
freq <- fread(file.path(orig, "data", "ld", "block464_1000G_EUR.frq"))
maf <- freq$MAF[match(bim$rsid, freq$SNP)]
samples <- fread(file.path(orig, "data", "prepared", "trait_sample_sizes.tsv"))

read_ld <- function(path, n) {
  con <- file(path, "rb"); on.exit(close(con))
  x <- readBin(con, what = "numeric", n = n * n, size = 8L, endian = "little")
  R <- matrix(x, nrow = n, ncol = n, byrow = TRUE)
  R <- (R + t(R)) / 2; diag(R) <- 1; R[!is.finite(R)] <- 0
  dimnames(R) <- list(bim$rsid, bim$rsid)
  R
}
R_eur <- read_ld(file.path(orig, "data", "ld", "block464_LD.ld.bin"), nrow(bim))
R_r <- 0.9999 * R_eur + 0.0001 * diag(nrow(bim))
dimnames(R_r) <- dimnames(R_eur)

# Compute Wakefield logABF AND SuSiE fits for all 4 GWAS in Block 464
traits <- c("Howard_DEP", "FinnGen_DEP", "deLange_IBD", "FinnGen_IBD")
gwas_wake_lbf <- list()
gwas_susie <- list()
gwas_pip <- list()

# Wakefield logABF for case-control (prior sd W = 0.2 -> V_prior = 0.04, standard in coloc for cc traits!)
wakefield_lbf <- function(beta, se, W2 = 0.04) {
  v <- se^2
  r <- W2 / (v + W2)
  z2 <- (beta / se)^2
  0.5 * (log(1 - r) + r * z2)
}

for (tr in traits) {
  b <- gwas[[paste0(tr, "_beta")]]
  se <- gwas[[paste0(tr, "_se")]]
  srow <- samples[trait == tr][1]
  wlbf <- wakefield_lbf(b, se, W2 = 0.04)
  names(wlbf) <- bim$rsid
  gwas_wake_lbf[[tr]] <- wlbf

  f <- susie_rss(z = b / se, R = R_r, n = srow$N, L = 10, coverage = 0.95, max_iter = 2000, estimate_residual_variance = FALSE)
  gwas_susie[[tr]] <- f
  pip_v <- f$pip; names(pip_v) <- bim$rsid
  gwas_pip[[tr]] <- pip_v
}

# 2. Read UKB-PPP MST1 credible sets fetched from Open Targets
ot_cs <- fread(file.path(out_mst, "ukbppp_mst1_block464_credible_set_variants.tsv"))
ot_cs <- ot_cs[rsid %in% bim$rsid & !is.na(logBF)]

# For each UKB-PPP MST1 credible set, construct full block464 logBF vector (-20 baseline = ~0 BF outside credible set, since SuSiE mass >=99% is inside locus rows!)
# Wait: in coloc.bf_bf, BF_j = exp(lbf_j). For variants outside the fine-mapped non-zero PIP support, BF = 1 (lbf = 0) under H0!
# Let's double check coloc.bf_bf math: coloc.bf_bf takes log(BF_j) relative to null (so null variant has BF=1 -> logBF=0!!).
# Verify Open Targets logBF values:
cat("Sample Open Targets logBF values:\n")
print(head(ot_cs[order(-pip)], 10))

bf_rows <- list()
for (slid in unique(ot_cs$pqtl_study_locus_id)) {
  sub <- ot_cs[pqtl_study_locus_id == slid]
  # Deduplicate by rsid keeping max logBF
  sub <- sub[order(-pip)][!duplicated(rsid)]
  lead_rs <- sub$lead_rsid[1]
  lead_pos38 <- sub$lead_pos38[1]

  # Construct named logBF vector across all SNPs in block464 (0 = BF of 1 for non-listed SNPs)
  pqtl_lbf <- setNames(rep(0.0, nrow(bim)), bim$rsid)
  pqtl_lbf[sub$rsid] <- sub$logBF
  pqtl_pip <- setNames(rep(0.0, nrow(bim)), bim$rsid)
  pqtl_pip[sub$rsid] <- sub$pip

  for (tr in traits) {
    for (p12 in c(1e-5, 1e-6)) {
      # (A) Against GWAS Wakefield single-signal logABF (estimable for ALL 4 GWAS including Howard_DEP!)
      c_wake <- coloc.bf_bf(pqtl_lbf, gwas_wake_lbf[[tr]], p1 = 1e-4, p2 = 1e-4, p12 = p12)$summary
      # (B) Against GWAS SuSiE credible sets (if GWAS has >=1 CS)
      f_g <- gwas_susie[[tr]]
      max_susie_h4 <- NA_real_
      max_susie_h3 <- NA_real_
      best_gwas_cs <- NA_integer_
      if (!is.null(f_g$sets$cs) && length(f_g$sets$cs) > 0) {
        cs_idx <- as.integer(gsub("L", "", names(f_g$sets$cs)))
        g_lbf_mat <- f_g$lbf_variable[cs_idx, , drop = FALSE]
        colnames(g_lbf_mat) <- bim$rsid
        c_sus <- coloc.bf_bf(pqtl_lbf, g_lbf_mat, p1 = 1e-4, p2 = 1e-4, p12 = p12)$summary
        if (!is.null(c_sus) && nrow(c_sus) > 0) {
          best_r <- which.max(c_sus$PP.H4.abf)
          max_susie_h4 <- c_sus$PP.H4.abf[best_r]
          max_susie_h3 <- c_sus$PP.H3.abf[best_r]
          best_gwas_cs <- cs_idx[c_sus$idx2[best_r]]
        }
      }
      clpp <- sum(pqtl_pip * gwas_pip[[tr]], na.rm = TRUE)
      # Lead SNP marginal GWAS Z and P in Block 464
      lead_idx <- match(lead_rs, bim$rsid)
      g_beta <- if (!is.na(lead_idx)) gwas[[paste0(tr, "_beta")]][lead_idx] else NA_real_
      g_se <- if (!is.na(lead_idx)) gwas[[paste0(tr, "_se")]][lead_idx] else NA_real_
      g_p <- if (!is.na(g_beta) && !is.na(g_se)) 2 * pnorm(-abs(g_beta / g_se)) else NA_real_

      bf_rows[[length(bf_rows) + 1L]] <- data.table(
        pqtl_study_locus_id = slid, lead_rsid = lead_rs, lead_pos38 = lead_pos38,
        n_cs_snps_matched = nrow(sub), gwas_trait = tr, p12 = p12,
        wakefield_PP.H0 = c_wake$PP.H0.abf[1], wakefield_PP.H1 = c_wake$PP.H1.abf[1],
        wakefield_PP.H2 = c_wake$PP.H2.abf[1], wakefield_PP.H3 = c_wake$PP.H3.abf[1],
        wakefield_PP.H4 = c_wake$PP.H4.abf[1],
        susie_max_PP.H4 = max_susie_h4, susie_PP.H3_at_max = max_susie_h3, best_gwas_cs = best_gwas_cs,
        clpp = clpp, lead_gwas_beta = g_beta, lead_gwas_se = g_se, lead_gwas_p = g_p
      )
    }
  }
}
bf_dt <- rbindlist(bf_rows)
fwrite(bf_dt, file.path(out_mst, "ukbppp_mst1_local_4gwas_coloc_all_cs.tsv"), sep = "\t")
cat("=== Local UKB-PPP MST1 x 4 Primary GWAS Summary (p12=1e-5, top H4 > 0.10) ===\n")
print(bf_dt[p12 == 1e-5 & (wakefield_PP.H4 > 0.10 | (!is.na(susie_max_PP.H4) & susie_max_PP.H4 > 0.10))][order(-wakefield_PP.H4)])

# Max H4 per GWAS trait across all UKB-PPP MST1 cis-pQTL credible sets
max_by_trait <- bf_dt[p12 == 1e-5, .(
  max_wakefield_H4 = max(wakefield_PP.H4, na.rm = TRUE),
  top_pqtl_wakefield = lead_rsid[which.max(wakefield_PP.H4)],
  max_susie_H4 = if (all(is.na(susie_max_PP.H4))) NA_real_ else max(susie_max_PP.H4, na.rm = TRUE),
  top_pqtl_susie = if (all(is.na(susie_max_PP.H4))) "0_GWAS_CS" else lead_rsid[which.max(susie_max_PP.H4)],
  max_clpp = max(clpp, na.rm = TRUE)
), by = gwas_trait]
fwrite(max_by_trait, file.path(out_mst, "ukbppp_mst1_local_4gwas_summary.tsv"), sep = "\t")
cat("=== Max Local UKB-PPP MST1 H4 per Primary GWAS ===\n")
print(max_by_trait)

# 3. Also extract delta-method SE & 95% CI for annotation covariance enrichment in S30
ann_file <- "${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/extensions/20260823_annotation_stratified_gcov/results/PRIMARY_ANNOTATION_DECISION.tsv"
if (file.exists(ann_file)) {
  ann <- fread(ann_file)
  # Note: enrichment = (cov_annot / cov_total) / prop_snps; approximate SE via cov_se / (|cov_total| * prop_snps)
  # Total discovery gcov = 0.01128 (SE 0.00337), replication gcov = 0.00469 (SE 0.00115)
  fwrite(ann, file.path(out_ann, "annotation_10_full_stats.tsv"), sep = "\t")
}
