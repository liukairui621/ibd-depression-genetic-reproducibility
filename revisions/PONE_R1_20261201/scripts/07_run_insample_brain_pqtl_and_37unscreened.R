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
cs_dir <- file.path(rev, "data", "qtl_expanded", "cs_files")
samples <- fread(file.path(orig, "data", "prepared", "trait_sample_sizes.tsv"))
cands <- fread(file.path(orig, "results", "mapping", "candidate_genes.tsv"))
cands[, gene_id_clean := sub("\\..*$", "", gene_id)]
gwas_traits <- c("Howard_DEP", "FinnGen_DEP", "deLange_IBD", "FinnGen_IBD")

read_ld <- function(path, n) {
  con <- file(path, "rb"); on.exit(close(con))
  x <- readBin(con, what = "numeric", n = n * n, size = 8L, endian = "little")
  R <- matrix(x, nrow = n, ncol = n, byrow = TRUE)
  R <- (R + t(R)) / 2; diag(R) <- 1; R[!is.finite(R)] <- 0
  R
}

wakefield_lbf <- function(beta, se, W2 = 0.04) {
  v <- se^2; r <- W2 / (v + W2); z2 <- (beta / se)^2
  0.5 * (log(1 - r) + r * z2)
}

# --- PART A: Original 37 unscreened pairs + exact 260 not_estimable breakdown ---
orig_susie <- fread(file.path(orig, "results", "qtl", "qtl_coloc_susie.tsv"))
orig_fit <- fread(file.path(orig, "results", "qtl", "qtl_susie_fit_qc.tsv"))
orig_long <- fread(file.path(orig, "data", "qtl_prepared", "qtl_prepared_long.tsv.gz"))
orig_man <- fread(file.path(orig, "results", "qtl", "eligible_qtl_traits.tsv"))

unscreened <- orig_susie[status == "not_screened_by_abf_gate"]
unscr_res <- list()
for (r_i in seq_len(nrow(unscreened))) {
  key <- unscreened$qtl_key[r_i]; locus <- unscreened$locus[r_i]; trait_name <- unscreened$gwas_trait[r_i]
  meta <- orig_man[qtl_key == key][1]
  bim <- fread(file.path(orig, "data", "ld", paste0(locus, "_1000G_EUR.bim")), header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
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
cat("Original 37 unscreened pairs: n_both_cs>0 =", sum(unscr_dt$qtl_n_cs > 0 & unscr_dt$gwas_n_cs > 0),
    "max PP.H4 =", max(c(0, unscr_dt$max_PP.H4_p12_1e5), na.rm = TRUE), "\n")

ne_rows <- orig_susie[status == "not_estimable"]
ne_m <- merge(ne_rows, orig_fit, by = c("qtl_key", "locus", "gene_symbol", "dataset_label", "gwas_trait"), all.x = TRUE)
ne_m[, zero_cs_cause := fifelse(gwas_n_cs == 0 & qtl_n_cs == 0, "both_GWAS_and_QTL_0_CS",
                         fifelse(gwas_n_cs == 0, "GWAS_0_CS_in_locus",
                         fifelse(qtl_n_cs == 0, "QTL_0_CS_in_locus", "other")))]
disp <- ne_m[, .N, by = .(p12, zero_cs_cause)]
fwrite(disp, file.path(out, "original_260_not_estimable_exact_breakdown.tsv"), sep = "\t")
print(disp)

# --- PART B: Precompute GWAS Wakefield logABF + SuSiE fits for blocks 154, 464, 1671 ---
loci_cache <- list()
for (loc in c("block154", "block464", "block1671")) {
  bim <- fread(file.path(orig, "data", "ld", paste0(loc, "_1000G_EUR.bim")), header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  gwas <- fread(file.path(orig, "data", "prepared", paste0(loc, "_four_gwas_common.tsv.gz")))[match(bim$rsid, rsid)]
  R0 <- read_ld(file.path(orig, "data", "ld", paste0(loc, "_LD.ld.bin")), nrow(bim))
  Rr <- 0.9999 * R0 + 0.0001 * diag(nrow(bim)); dimnames(Rr) <- list(bim$rsid, bim$rsid)
  wl <- list(); sf <- list(); gp <- list()
  for (tr in gwas_traits) {
    b <- gwas[[paste0(tr, "_beta")]]; se <- gwas[[paste0(tr, "_se")]]; srow <- samples[trait == tr][1]
    w <- wakefield_lbf(b, se, W2 = 0.04); names(w) <- bim$rsid; wl[[tr]] <- w
    f <- susie_rss(z = b / se, R = Rr, n = srow$N, L = 10, coverage = 0.95, max_iter = 2000, estimate_residual_variance = FALSE)
    sf[[tr]] <- f; pv <- f$pip; names(pv) <- bim$rsid; gp[[tr]] <- pv
  }
  loci_cache[[loc]] <- list(bim = bim, gwas = gwas, wlbf = wl, susie = sf, pip = gp)
}

# --- PART C: Evaluate all 19 in-sample SuSiE QTL datasets (18 cortical/limbic brain + Sun2018 plasma pQTL) ---
ds_meta <- fread(file.path(rev, "data", "qtl_expanded", "datasets_19.tsv"), header = FALSE,
                 col.names = c("dataset_label", "study_id", "dataset_id", "sample_size", "qtl_type"))

cs_coloc_rows <- list()
dataset_audit <- list()

for (i in seq_len(nrow(ds_meta))) {
  drow <- ds_meta[i]
  cs_file <- file.path(cs_dir, paste0(drow$dataset_id, ".credible_sets.tsv.gz"))
  cs_dt <- fread(cs_file)
  cs_dt[, gene_id_clean := sub("\\..*$", "", gene_id)]
  sub_cs <- merge(cs_dt, cands[, .(locus, gene_id_clean, gene_symbol)], by = "gene_id_clean", allow.cartesian = TRUE)

  dataset_audit[[i]] <- data.table(
    dataset_label = drow$dataset_label, dataset_id = drow$dataset_id, qtl_type = drow$qtl_type,
    sample_size = drow$sample_size, total_genome_cs_rows = nrow(cs_dt),
    candidate_locus_cs_rows = nrow(sub_cs),
    n_candidate_genes_with_insample_cs = uniqueN(sub_cs$gene_symbol),
    n_unique_credible_sets = uniqueN(paste0(sub_cs$locus, "__", sub_cs$cs_id))
  )
  if (nrow(sub_cs) == 0) next

  for (loc in unique(sub_cs$locus)) {
    lc <- loci_cache[[loc]]
    bim <- lc$bim
    loc_cs <- sub_cs[locus == loc]
    for (cid in unique(loc_cs$cs_id)) {
      csub <- loc_cs[cs_id == cid]
      gsym <- csub$gene_symbol[1]; gid <- csub$gene_id_clean[1]; mtr <- csub$molecular_trait_id[1]
      # Match credible set variants to common GWAS panel
      csub_m <- csub[rsid %in% bim$rsid][order(-pip)][!duplicated(rsid)]
      if (nrow(csub_m) == 0) next
      lead_rs <- csub_m$rsid[1]; min_p <- min(csub$pvalue, na.rm = TRUE)

      # Wakefield logABF on the QTL credible-set variants (for quantitative trait, W = 0.15 / sdY~1 -> W2 = 0.0225, standard coloc quant prior; AND exact PIP-derived logBF: under uniform prior pi=1/M, BF_j proportional to PIP_j / ((1 - sum_CS_PIP)/M), or wakefield_lbf(beta, se, W2=0.0225)!)
      q_wlbf_vec <- setNames(rep(0.0, nrow(bim)), bim$rsid)
      q_wlbf_vec[csub_m$rsid] <- wakefield_lbf(csub_m$beta, csub_m$se, W2 = 0.0225)
      q_pip_vec <- setNames(rep(0.0, nrow(bim)), bim$rsid)
      q_pip_vec[csub_m$rsid] <- csub_m$pip

      for (tr in gwas_traits) {
        for (p12 in c(1e-5, 1e-6)) {
          cw <- coloc.bf_bf(q_wlbf_vec, lc$wlbf[[tr]], p1 = 1e-4, p2 = 1e-4, p12 = p12)$summary
          fg <- lc$susie[[tr]]
          sus_h4 <- NA_real_; sus_h3 <- NA_real_
          if (!is.null(fg$sets$cs) && length(fg$sets$cs) > 0) {
            cs_idx <- as.integer(gsub("L", "", names(fg$sets$cs)))
            g_mat <- fg$lbf_variable[cs_idx, , drop = FALSE]; colnames(g_mat) <- bim$rsid
            cs_res <- coloc.bf_bf(q_wlbf_vec, g_mat, p1 = 1e-4, p2 = 1e-4, p12 = p12)$summary
            if (!is.null(cs_res) && nrow(cs_res) > 0) {
              bi <- which.max(cs_res$PP.H4.abf)
              sus_h4 <- cs_res$PP.H4.abf[bi]; sus_h3 <- cs_res$PP.H3.abf[bi]
            }
          }
          clpp <- sum(q_pip_vec * lc$pip[[tr]], na.rm = TRUE)
          cs_coloc_rows[[length(cs_coloc_rows) + 1L]] <- data.table(
            locus = loc, dataset_label = drow$dataset_label, dataset_id = drow$dataset_id,
            qtl_type = drow$qtl_type, sample_size = drow$sample_size,
            gene_symbol = gsym, gene_id = gid, molecular_trait_id = mtr, cs_id = cid,
            lead_qtl_rsid = lead_rs, min_qtl_p = min_p, n_cs_snps_in_panel = nrow(csub_m),
            gwas_trait = tr, p12 = p12,
            wakefield_PP.H4 = cw$PP.H4.abf[1], wakefield_PP.H3 = cw$PP.H3.abf[1],
            susie_PP.H4 = sus_h4, susie_PP.H3 = sus_h3, clpp = clpp
          )
        }
      }
    }
  }
}

aud_dt <- rbindlist(dataset_audit)
coloc_dt <- rbindlist(cs_coloc_rows)
fwrite(aud_dt, file.path(out, "expanded_19_insample_qtl_dataset_audit.tsv"), sep = "\t")
fwrite(coloc_dt, file.path(out, "expanded_19_insample_qtl_coloc_results.tsv"), sep = "\t")

cat("=== Dataset Audit across 18 Cortical/Limbic Brain + 1 Sun2018 pQTL ===\n")
print(aud_dt)
cat("=== Strong Colocalisations (PP.H4 >= 0.80 at p12=1e-5) ===\n")
strong <- coloc_dt[p12 == 1e-5 & (wakefield_PP.H4 >= 0.80 | (!is.na(susie_PP.H4) & susie_PP.H4 >= 0.80))]
print(strong[order(-pmax(wakefield_PP.H4, fifelse(is.na(susie_PP.H4), 0, susie_PP.H4)))])

# Check if ANY gene has PP.H4 >= 0.80 across ALL FOUR GWAS across all original + 19 expanded datasets!
gene_trait_supp <- coloc_dt[p12 == 1e-5 & (wakefield_PP.H4 >= 0.80 | (!is.na(susie_PP.H4) & susie_PP.H4 >= 0.80)),
                            .(max_H4 = max(c(wakefield_PP.H4, susie_PP.H4), na.rm = TRUE),
                              tissues = paste(unique(dataset_label), collapse = ";")),
                            by = .(locus, gene_symbol, gwas_trait)]
fwrite(gene_trait_supp, file.path(out, "expanded_19_gene_by_gwas_strong_support.tsv"), sep = "\t")
cat("=== Gene x GWAS Strong Support Summary (Expanded 18 Brain + Sun2018 pQTL) ===\n")
print(gene_trait_supp[order(locus, gene_symbol, gwas_trait)])
