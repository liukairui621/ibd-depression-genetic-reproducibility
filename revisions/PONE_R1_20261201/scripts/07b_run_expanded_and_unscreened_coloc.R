#!/usr/bin/env Rscript
set.seed(20260817)
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
  library(data.table)
})

orig <- "${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/extensions/20260817_shared_locus_finemap_qtl"
rev <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
out <- file.path(rev, "results", "r3_5_qtl_expanded")
samples <- fread(file.path(orig, "data", "prepared", "trait_sample_sizes.tsv"))
gwas_traits <- c("Howard_DEP", "FinnGen_DEP", "deLange_IBD", "FinnGen_IBD")
P12 <- c(1e-5, 1e-6)

read_ld <- function(path, n) {
  con <- file(path, "rb"); on.exit(close(con))
  x <- readBin(con, what = "numeric", n = n * n, size = 8L, endian = "little")
  R <- matrix(x, nrow = n, ncol = n, byrow = TRUE)
  R <- (R + t(R)) / 2; diag(R) <- 1; R[!is.finite(R)] <- 0
  R
}

# Part 1: Run ungated coloc.susie on the 37 previously unscreened pairs from original 20260817 run + 647 disposition breakdown
orig_susie <- fread(file.path(orig, "results", "qtl", "qtl_coloc_susie.tsv"))
orig_fit <- fread(file.path(orig, "results", "qtl", "qtl_susie_fit_qc.tsv"))
orig_long <- fread(file.path(orig, "data", "qtl_prepared", "qtl_prepared_long.tsv.gz"))
orig_man <- fread(file.path(orig, "results", "qtl", "eligible_qtl_traits.tsv"))

unscreened <- orig_susie[status == "not_screened_by_abf_gate"]
cat("Unscreened pairs in original run:", nrow(unscreened), "\n")

unscr_res <- list()
for (r_i in seq_len(nrow(unscreened))) {
  key <- unscreened$qtl_key[r_i]
  locus <- unscreened$locus[r_i]
  trait_name <- unscreened$gwas_trait[r_i]
  meta <- orig_man[qtl_key == key][1]
  bim <- fread(file.path(orig, "data", "ld", paste0(locus, "_1000G_EUR.bim")), header = FALSE,
               col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  gwas <- fread(file.path(orig, "data", "prepared", paste0(locus, "_four_gwas_common.tsv.gz")))[match(bim$rsid, rsid)]
  freq <- fread(file.path(orig, "data", "ld", paste0(locus, "_1000G_EUR.frq")))
  maf_ref <- freq$MAF[match(bim$rsid, freq$SNP)]
  R0 <- read_ld(file.path(orig, "data", "ld", paste0(locus, "_LD.ld.bin")), nrow(bim))
  dimnames(R0) <- list(bim$rsid, bim$rsid)

  q <- orig_long[qtl_key == key]
  idx <- match(q$rsid, bim$rsid); keep <- !is.na(idx); q <- q[keep]; idx <- idx[keep]
  ord <- order(idx); q <- q[ord]; idx <- idx[ord]
  R <- 0.9999 * R0[idx, idx, drop = FALSE] + 0.0001 * diag(length(idx))
  dimnames(R) <- list(bim$rsid[idx], bim$rsid[idx])
  qds <- list(beta = q$aligned_beta, varbeta = q$aligned_se^2, snp = q$rsid, position = q$pos37, N = meta$sample_size, type = "quant", MAF = maf_ref[idx], LD = R)
  srow <- samples[trait == trait_name][1]
  gd <- gwas[idx]
  gds <- list(beta = gd[[paste0(trait_name, "_beta")]], varbeta = gd[[paste0(trait_name, "_se")]]^2, snp = gd$rsid, position = gd$pos, N = srow$N, type = "cc", s = srow$cases / srow$N, MAF = maf_ref[idx], LD = R)

  qfit <- runsusie(qds, L = 10, coverage = 0.95, maxit = 2000, repeat_until_convergence = FALSE, estimate_residual_variance = FALSE)
  gfit <- runsusie(gds, L = 10, coverage = 0.95, maxit = 2000, repeat_until_convergence = FALSE, estimate_residual_variance = FALSE)
  qn <- if (is.null(qfit$sets$cs)) 0L else length(qfit$sets$cs)
  gn <- if (is.null(gfit$sets$cs)) 0L else length(gfit$sets$cs)
  res <- tryCatch(coloc.susie(gfit, qfit, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5), error = function(e) NULL)
  max_h4 <- if (!is.null(res) && !is.null(res$summary) && nrow(res$summary) > 0) max(res$summary$PP.H4.abf, na.rm = TRUE) else NA_real_
  unscr_res[[r_i]] <- data.table(qtl_key = key, locus = locus, gene_symbol = meta$gene_symbol, dataset_label = meta$dataset_label, gwas_trait = trait_name, qtl_n_cs = qn, gwas_n_cs = gn, max_PP.H4_p12_1e5 = max_h4)
}
unscr_dt <- rbindlist(unscr_res)
fwrite(unscr_dt, file.path(out, "original_37_unscreened_ungated_coloc_susie.tsv"), sep = "\t")
cat("Unscreened 37 max H4:", max(c(0, unscr_dt$max_PP.H4_p12_1e5), na.rm = TRUE), "\n")

# Exact breakdown of the 260 "not_estimable" rows in original qtl_coloc_susie.tsv (note: each screened pair with no CS produced 2 rows, one for p12=1e-5 and one for p12=1e-6: 130 unique pairs x 2 priors = 260 rows!!)
ne_rows <- orig_susie[status == "not_estimable"]
ne_m <- merge(ne_rows, orig_fit, by = c("qtl_key", "locus", "gene_symbol", "dataset_label", "gwas_trait"), all.x = TRUE)
ne_m[, zero_cs_cause := fifelse(gwas_n_cs == 0 & qtl_n_cs == 0, "both_GWAS_and_QTL_0_CS",
                         fifelse(gwas_n_cs == 0, "GWAS_0_CS_in_locus",
                         fifelse(qtl_n_cs == 0, "QTL_0_CS_in_locus", "other")))]
disp <- ne_m[, .N, by = .(p12, zero_cs_cause)]
fwrite(disp, file.path(out, "original_260_not_estimable_exact_breakdown.tsv"), sep = "\t")
cat("=== Exact breakdown of 260 not_estimable rows ===\n")
print(disp)

# Part 2: Run UNGATED coloc.abf + coloc.susie across ALL 18 new brain datasets + Sun2018 plasma pQTL
exp_man <- fread(file.path(out, "expanded_eligible_qtl_traits.tsv"))
exp_long <- fread(file.path(rev, "data", "qtl_expanded", "expanded_qtl_prepared_long.tsv.gz"))

abf_rows <- list(); sus_rows <- list(); fit_rows <- list()
for (locus in unique(exp_man$locus)) {
  bim <- fread(file.path(orig, "data", "ld", paste0(locus, "_1000G_EUR.bim")), header = FALSE,
               col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  gwas <- fread(file.path(orig, "data", "prepared", paste0(locus, "_four_gwas_common.tsv.gz")))[match(bim$rsid, rsid)]
  freq <- fread(file.path(orig, "data", "ld", paste0(locus, "_1000G_EUR.frq")))
  maf_ref <- freq$MAF[match(bim$rsid, freq$SNP)]
  R0 <- read_ld(file.path(orig, "data", "ld", paste0(locus, "_LD.ld.bin")), nrow(bim))
  dimnames(R0) <- list(bim$rsid, bim$rsid)

  for (key in exp_man[exp_man$locus == locus, qtl_key]) {
    meta <- exp_man[qtl_key == key][1]
    q <- exp_long[qtl_key == key]
    idx <- match(q$rsid, bim$rsid); keep <- !is.na(idx); q <- q[keep]; idx <- idx[keep]
    ord <- order(idx); q <- q[ord]; idx <- idx[ord]
    if (nrow(q) < 200) next
    R <- 0.9999 * R0[idx, idx, drop = FALSE] + 0.0001 * diag(length(idx))
    dimnames(R) <- list(bim$rsid[idx], bim$rsid[idx])
    qds <- list(beta = q$aligned_beta, varbeta = q$aligned_se^2, snp = q$rsid, position = q$pos37, N = meta$sample_size, type = "quant", MAF = maf_ref[idx], LD = R)
    qfit <- tryCatch(runsusie(qds, L = 10, coverage = 0.95, maxit = 2000, repeat_until_convergence = FALSE, estimate_residual_variance = FALSE), error = function(e) NULL)
    qn <- if (is.null(qfit) || is.null(qfit$sets$cs)) 0L else length(qfit$sets$cs)

    for (trait_name in gwas_traits) {
      srow <- samples[trait == trait_name][1]
      gd <- gwas[idx]
      gds <- list(beta = gd[[paste0(trait_name, "_beta")]], varbeta = gd[[paste0(trait_name, "_se")]]^2, snp = gd$rsid, position = gd$pos, N = srow$N, type = "cc", s = srow$cases / srow$N, MAF = maf_ref[idx], LD = R)
      for (prior in P12) {
        abf <- coloc.abf(gds, qds, p1 = 1e-4, p2 = 1e-4, p12 = prior)$summary
        abf_rows[[length(abf_rows) + 1L]] <- data.table(
          qtl_key = key, locus = locus, gene_symbol = meta$gene_symbol, gene_id = meta$gene_id,
          dataset_label = meta$dataset_label, qtl_type = meta$qtl_type, sample_size = meta$sample_size,
          gwas_trait = trait_name, p12 = prior, nsnps = unname(abf[["nsnps"]]),
          PP.H0 = unname(abf[["PP.H0.abf"]]), PP.H1 = unname(abf[["PP.H1.abf"]]),
          PP.H2 = unname(abf[["PP.H2.abf"]]), PP.H3 = unname(abf[["PP.H3.abf"]]),
          PP.H4 = unname(abf[["PP.H4.abf"]])
        )
      }
      gfit <- tryCatch(runsusie(gds, L = 10, coverage = 0.95, maxit = 2000, repeat_until_convergence = FALSE, estimate_residual_variance = FALSE), error = function(e) NULL)
      gn <- if (is.null(gfit) || is.null(gfit$sets$cs)) 0L else length(gfit$sets$cs)
      fit_rows[[length(fit_rows) + 1L]] <- data.table(qtl_key = key, locus = locus, gene_symbol = meta$gene_symbol, dataset_label = meta$dataset_label, gwas_trait = trait_name, n_snps = nrow(q), qtl_n_cs = qn, gwas_n_cs = gn)
      for (prior in P12) {
        if (qn == 0 || gn == 0) {
          sus_rows[[length(sus_rows) + 1L]] <- data.table(
            qtl_key = key, locus = locus, gene_symbol = meta$gene_symbol, gene_id = meta$gene_id,
            dataset_label = meta$dataset_label, qtl_type = meta$qtl_type, gwas_trait = trait_name,
            p12 = prior, nsnps = nrow(q), PP.H3 = NA_real_, PP.H4 = NA_real_,
            status = ifelse(gn == 0, "GWAS_0_CS", "QTL_0_CS")
          )
        } else {
          res <- tryCatch(coloc.susie(gfit, qfit, p1 = 1e-4, p2 = 1e-4, p12 = prior), error = function(e) NULL)
          if (is.null(res) || is.null(res$summary) || nrow(res$summary) == 0) {
            sus_rows[[length(sus_rows) + 1L]] <- data.table(
              qtl_key = key, locus = locus, gene_symbol = meta$gene_symbol, gene_id = meta$gene_id,
              dataset_label = meta$dataset_label, qtl_type = meta$qtl_type, gwas_trait = trait_name,
              p12 = prior, nsnps = nrow(q), PP.H3 = NA_real_, PP.H4 = NA_real_, status = "no_signal_pair"
            )
          } else {
            sm <- as.data.table(res$summary)
            best_i <- which.max(sm$PP.H4.abf)
            sus_rows[[length(sus_rows) + 1L]] <- data.table(
              qtl_key = key, locus = locus, gene_symbol = meta$gene_symbol, gene_id = meta$gene_id,
              dataset_label = meta$dataset_label, qtl_type = meta$qtl_type, gwas_trait = trait_name,
              p12 = prior, nsnps = sm$nsnps[best_i], PP.H3 = sm$PP.H3.abf[best_i], PP.H4 = sm$PP.H4.abf[best_i],
              status = "ok"
            )
          }
        }
      }
    }
  }
}

abf_dt <- rbindlist(abf_rows); sus_dt <- rbindlist(sus_rows); fit_dt <- rbindlist(fit_rows)
fwrite(abf_dt, file.path(out, "expanded_brain_pqtl_coloc_abf.tsv"), sep = "\t")
fwrite(sus_dt, file.path(out, "expanded_brain_pqtl_coloc_susie.tsv"), sep = "\t")
fwrite(fit_dt, file.path(out, "expanded_brain_pqtl_susie_fit_qc.tsv"), sep = "\t")

cat("=== Strong Expanded Brain/pQTL SuSiE Colocalisations (PP.H4 >= 0.80, p12=1e-5) ===\n")
print(sus_dt[p12 == 1e-5 & !is.na(PP.H4) & PP.H4 >= 0.80][order(-PP.H4)])
cat("=== Strong Expanded Brain/pQTL ABF Colocalisations (PP.H4 >= 0.80, p12=1e-5) ===\n")
print(abf_dt[p12 == 1e-5 & PP.H4 >= 0.80][order(-PP.H4)])
cat("=== Sun2018 Plasma pQTL Results ===\n")
print(abf_dt[qtl_type == "pQTL" & p12 == 1e-5])
print(sus_dt[qtl_type == "pQTL" & p12 == 1e-5])
