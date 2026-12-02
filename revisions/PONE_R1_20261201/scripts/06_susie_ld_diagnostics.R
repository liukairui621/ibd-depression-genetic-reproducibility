#!/usr/bin/env Rscript
set.seed(20260817)
suppressPackageStartupMessages({
  library(susieR)
  library(coloc)
  library(data.table)
})

orig <- "${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/extensions/20260817_shared_locus_finemap_qtl"
rev <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
out <- file.path(rev, "results", "r3_5_susie_ld")
sub_ld <- file.path(rev, "data", "ld_subpop")

read_ld <- function(path, n) {
  con <- file(path, "rb"); on.exit(close(con))
  x <- readBin(con, what = "numeric", n = n * n, size = 8L, endian = "little")
  R <- matrix(x, nrow = n, ncol = n, byrow = TRUE)
  R <- (R + t(R)) / 2
  diag(R) <- 1.0
  R[!is.finite(R)] <- 0.0
  R
}

samples <- fread(file.path(orig, "data", "prepared", "trait_sample_sizes.tsv"))
loci <- c("block154", "block464", "block1671")
traits <- c("Howard_DEP", "FinnGen_DEP", "deLange_IBD", "FinnGen_IBD")

diag_rows <- list()
overlap_rows <- list()

for (locus in loci) {
  bim <- fread(file.path(orig, "data", "ld", paste0(locus, "_1000G_EUR.bim")), header = FALSE,
               col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  dat <- fread(file.path(orig, "data", "prepared", paste0(locus, "_four_gwas_common.tsv.gz")))
  dat <- dat[match(bim$rsid, dat$rsid)]
  n_var <- nrow(bim)

  R_eur <- read_ld(file.path(orig, "data", "ld", paste0(locus, "_LD.ld.bin")), n_var)
  R_fin <- read_ld(file.path(sub_ld, paste0(locus, "_FIN_LD.ld.bin")), n_var)
  R_nfe <- read_ld(file.path(sub_ld, paste0(locus, "_NFE_LD.ld.bin")), n_var)
  dimnames(R_eur) <- dimnames(R_fin) <- dimnames(R_nfe) <- list(bim$rsid, bim$rsid)

  fits_matched <- list()
  fits_sreg <- list()

  for (tr in traits) {
    srow <- samples[trait == tr][1]
    N <- srow$N
    b <- dat[[paste0(tr, "_beta")]]
    se <- dat[[paste0(tr, "_se")]]
    z <- b / se
    is_fin <- grepl("FinnGen", tr)
    R_m <- if (is_fin) R_fin else R_nfe
    ld_label <- if (is_fin) "1000G_FIN_n99" else "1000G_NFE_n390"

    # Estimate s_rss under 1000G All-EUR vs Ancestry-Matched LD
    s_eur_mle <- tryCatch(estimate_s_rss(z, R_eur, n = N, method = "null-mle"), error = function(e) NA_real_)
    s_eur_pmle <- tryCatch(estimate_s_rss(z, R_eur, n = N, method = "null-partialmle"), error = function(e) NA_real_)
    s_mat_mle <- tryCatch(estimate_s_rss(z, R_m, n = N, method = "null-mle"), error = function(e) NA_real_)
    s_mat_pmle <- tryCatch(estimate_s_rss(z, R_m, n = N, method = "null-partialmle"), error = function(e) NA_real_)

    # Kriging_rss diagnostics under both EUR and Matched LD
    kr_eur <- tryCatch(kriging_rss(z, R_eur, n = N, s = max(c(0.01, s_eur_mle), na.rm = TRUE))$conditional_dist, error = function(e) NULL)
    kr_mat <- tryCatch(kriging_rss(z, R_m, n = N, s = max(c(0.01, s_mat_mle), na.rm = TRUE))$conditional_dist, error = function(e) NULL)

    n_out_eur <- if (!is.null(kr_eur)) sum(kr_eur$logLR > 2 & abs(kr_eur$z) > 2, na.rm = TRUE) else NA_integer_
    max_zdiff_eur <- if (!is.null(kr_eur)) max(abs(kr_eur$z_std_diff), na.rm = TRUE) else NA_real_
    n_out_mat <- if (!is.null(kr_mat)) sum(kr_mat$logLR > 2 & abs(kr_mat$z) > 2, na.rm = TRUE) else NA_integer_
    max_zdiff_mat <- if (!is.null(kr_mat)) max(abs(kr_mat$z_std_diff), na.rm = TRUE) else NA_real_

    # Fit 1: Original All-EUR LD (ridge=1e-4)
    R_eur_r <- 0.9999 * R_eur + 0.0001 * diag(n_var)
    f_eur <- susie_rss(z = z, R = R_eur_r, n = N, L = 10, coverage = 0.95, max_iter = 2000, estimate_residual_variance = FALSE)

    # Fit 2: Ancestry-Matched LD (FIN for FinnGen, NFE for Howard/deLange, ridge=1e-4)
    R_m_r <- 0.9999 * R_m + 0.0001 * diag(n_var)
    dimnames(R_m_r) <- dimnames(R_m)
    f_mat <- susie_rss(z = z, R = R_m_r, n = N, L = 10, coverage = 0.95, max_iter = 2000, estimate_residual_variance = FALSE)
    fits_matched[[tr]] <- f_mat

    # Fit 3: s-regularized Ancestry-Matched LD ((1 - s)*R + s*I, using max(s_mat_mle, 0.01))
    s_use <- min(0.5, max(0.005, ifelse(is.finite(s_mat_mle), s_mat_mle, 0.01)))
    R_sreg <- (1 - s_use) * R_m + s_use * diag(n_var)
    dimnames(R_sreg) <- dimnames(R_m)
    f_sreg <- susie_rss(z = z, R = R_sreg, n = N, L = 10, coverage = 0.95, max_iter = 2000, estimate_residual_variance = FALSE)
    fits_sreg[[tr]] <- f_sreg

    # Fit 4: Outlier-removed SuSiE (removing kriging_rss logLR>2 & |z|>2 variants)
    keep_idx <- if (!is.null(kr_mat)) which(!(kr_mat$logLR > 2 & abs(kr_mat$z) > 2)) else seq_len(n_var)
    f_qc <- susie_rss(z = z[keep_idx], R = R_m_r[keep_idx, keep_idx, drop = FALSE], n = N, L = 10, coverage = 0.95, max_iter = 2000, estimate_residual_variance = FALSE)

    n_cs <- function(f) if (is.null(f$sets$cs)) 0L else length(f$sets$cs)
    top_cs <- function(f, snp_vec) {
      if (is.null(f$sets$cs) || length(f$sets$cs) == 0) return("none")
      paste(sapply(seq_along(f$sets$cs), function(k) snp_vec[which.max(f$alpha[k, ])]), collapse = ";")
    }

    diag_rows[[length(diag_rows) + 1L]] <- data.table(
      locus = locus, trait = tr, matched_ld_panel = ld_label, n_snps = n_var,
      s_eur_null_mle = s_eur_mle, s_eur_partialmle = s_eur_pmle,
      n_kriging_outliers_eur = n_out_eur, max_abs_z_std_diff_eur = max_zdiff_eur,
      s_matched_null_mle = s_mat_mle, s_matched_partialmle = s_mat_pmle,
      n_kriging_outliers_matched = n_out_mat, max_abs_z_std_diff_matched = max_zdiff_mat,
      n_cs_eur = n_cs(f_eur), top_snps_eur = top_cs(f_eur, bim$rsid),
      n_cs_matched = n_cs(f_mat), top_snps_matched = top_cs(f_mat, bim$rsid),
      n_cs_sreg = n_cs(f_sreg), top_snps_sreg = top_cs(f_sreg, bim$rsid),
      n_cs_outlier_qc = n_cs(f_qc), top_snps_outlier_qc = top_cs(f_qc, bim$rsid[keep_idx])
    )
  }

  # Cross-cohort credible set overlap under Ancestry-Matched LD
  for (pr in list(c("depression_cross_cohort", "Howard_DEP", "FinnGen_DEP"),
                  c("ibd_cross_cohort", "deLange_IBD", "FinnGen_IBD"),
                  c("external_cross_disease", "Howard_DEP", "deLange_IBD"),
                  c("finngen_cross_disease", "FinnGen_DEP", "FinnGen_IBD"))) {
    f1 <- fits_matched[[pr[2]]]; f2 <- fits_matched[[pr[3]]]
    if (!is.null(f1$sets$cs) && length(f1$sets$cs) > 0 && !is.null(f2$sets$cs) && length(f2$sets$cs) > 0) {
      for (i in seq_along(f1$sets$cs)) for (j in seq_along(f2$sets$cs)) {
        t1_i <- which.max(f1$alpha[i, ]); t2_j <- which.max(f2$alpha[j, ])
        ex <- intersect(bim$rsid[f1$sets$cs[[i]]], bim$rsid[f2$sets$cs[[j]]])
        overlap_rows[[length(overlap_rows) + 1L]] <- data.table(
          locus = locus, pair_type = pr[1], trait1 = pr[2], trait2 = pr[3],
          cs1 = i, cs2 = j, top1 = bim$rsid[t1_i], top2 = bim$rsid[t2_j],
          r2_eur = R_eur[t1_i, t2_j]^2, r2_fin = R_fin[t1_i, t2_j]^2,
          n_exact_overlap = length(ex), replicated = (length(ex) > 0 || R_eur[t1_i, t2_j]^2 >= 0.8)
        )
      }
    } else {
      overlap_rows[[length(overlap_rows) + 1L]] <- data.table(
        locus = locus, pair_type = pr[1], trait1 = pr[2], trait2 = pr[3],
        cs1 = NA_integer_, cs2 = NA_integer_, top1 = NA_character_, top2 = NA_character_,
        r2_eur = NA_real_, r2_fin = NA_real_, n_exact_overlap = 0L, replicated = FALSE
      )
    }
  }
}

diag_dt <- rbindlist(diag_rows)
ov_dt <- rbindlist(overlap_rows)
fwrite(diag_dt, file.path(out, "susie_ld_mismatch_and_matched_ld_diagnostics.tsv"), sep = "\t")
fwrite(ov_dt, file.path(out, "matched_ld_credible_set_overlap.tsv"), sep = "\t")
cat("=== SuSiE LD Diagnostics ===\n")
print(diag_dt)
cat("=== Ancestry-Matched LD Overlap ===\n")
print(ov_dt)
