#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
.libPaths(c("${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/software/R_lib", .libPaths()))
suppressPackageStartupMessages({
  library(GenomicSEM)
  library(LAVA)
  library(data.table)
  library(parallel)
})

rev_dir <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
base_dir <- Sys.getenv("IBD_PROJECT_ROOT", ".")
corr_dir <- file.path(base_dir, "corrections", "20260806_howard_no23andme")
out_rg <- file.path(rev_dir, "results", "r3_1_rg_diff")
out_lava <- file.path(rev_dir, "results", "r3_4_lava")

# Part A: GenomicSEM multivariable LDSC directly on corrected N=500,199 Howard + other 3 primary traits
trait_names <- c("MDD_Howard2019", "DEP_FinnGen_R12", "IBD_deLange2017", "IBD_FinnGen_R12")
traits <- c(
  file.path(corr_dir, "work", "munged", "MDD_Howard2019_no23andMe.sumstats.gz"),
  file.path(base_dir, "data", "munged", "DEP_FinnGen_R12.sumstats.gz"),
  file.path(base_dir, "data", "munged", "IBD_deLange2017.sumstats.gz"),
  file.path(base_dir, "data", "munged", "IBD_FinnGen_R12.sumstats.gz")
)
ld_dir <- file.path(base_dir, "data", "genomicsem_reference", "ld")
wld_dir <- file.path(base_dir, "data", "genomicsem_reference", "wld")

gsem <- ldsc(
  traits = traits,
  sample.prev = c(170756/500199, 59333/494164, 25042/59957, 10960/500348),
  population.prev = c(0.15, 0.15, 0.005, 0.005),
  ld = ld_dir,
  wld = wld_dir,
  trait.names = trait_names,
  sep_weights = TRUE,
  chr = 22,
  n.blocks = 200,
  ldsc.log = file.path(out_rg, "core4_reconciled_multivariable"),
  stand = TRUE,
  select = FALSE,
  chisq.max = NA
)
saveRDS(gsem, file.path(out_rg, "core4_reconciled_genomicsem.rds"))

p_idx <- data.frame()
cnt <- 0L
for (col in seq_along(trait_names)) {
  for (row in col:length(trait_names)) {
    cnt <- cnt + 1L
    p_idx <- rbind(p_idx, data.frame(
      idx = cnt, trait1 = trait_names[col], trait2 = trait_names[row],
      rg_gsem = gsem$S_Stand[row, col],
      se_gsem = sqrt(gsem$V_Stand[cnt, cnt]),
      cov_liab = gsem$S[row, col],
      se_cov_liab = sqrt(gsem$V[cnt, cnt])
    ))
  }
}
fwrite(p_idx, file.path(out_rg, "core4_gsem_parameters.tsv"), sep = "\t")

get_i <- function(a, b) {
  which((p_idx$trait1 == a & p_idx$trait2 == b) | (p_idx$trait1 == b & p_idx$trait2 == a))
}

# Read pairwise LDSC summary from corrected core run
rg_pw <- fread(file.path(corr_dir, "results", "global_core", "rg_summary.tsv"))
get_pw <- function(a, b) {
  rg_pw[(trait1 == a & trait2 == b) | (trait1 == b & trait2 == a)][1]
}

contrasts <- list(
  list("Primary1_vs_Primary2", "MDD_Howard2019", "IBD_FinnGen_R12", "DEP_FinnGen_R12", "IBD_deLange2017"),
  list("External_vs_WithinFinnGen", "MDD_Howard2019", "IBD_deLange2017", "DEP_FinnGen_R12", "IBD_FinnGen_R12"),
  list("Primary1_vs_External", "MDD_Howard2019", "IBD_FinnGen_R12", "MDD_Howard2019", "IBD_deLange2017"),
  list("Primary2_vs_WithinFinnGen", "DEP_FinnGen_R12", "IBD_deLange2017", "DEP_FinnGen_R12", "IBD_FinnGen_R12")
)

diff_rows <- lapply(contrasts, function(ct) {
  i1 <- get_i(ct[[2]], ct[[3]])
  i2 <- get_i(ct[[4]], ct[[5]])
  cov12_gsem <- gsem$V_Stand[i1, i2]
  r_samp <- cov12_gsem / sqrt(gsem$V_Stand[i1, i1] * gsem$V_Stand[i2, i2])

  pw1 <- get_pw(ct[[2]], ct[[3]])
  pw2 <- get_pw(ct[[4]], ct[[5]])
  # Also compute using pairwise LDSC SEs coupled with GenomicSEM sampling correlation r_samp, AND pure GenomicSEM
  cov12_coupled <- r_samp * pw1$se * pw2$se
  diff_pw <- pw1$rg - pw2$rg
  se_diff_pw <- sqrt(pw1$se^2 + pw2$se^2 - 2 * cov12_coupled)
  z_diff_pw <- diff_pw / se_diff_pw
  p_diff_pw <- 2 * pnorm(-abs(z_diff_pw))

  diff_gs <- p_idx$rg_gsem[i1] - p_idx$rg_gsem[i2]
  se_diff_gs <- sqrt(gsem$V_Stand[i1, i1] + gsem$V_Stand[i2, i2] - 2 * cov12_gsem)
  z_diff_gs <- diff_gs / se_diff_gs
  p_diff_gs <- 2 * pnorm(-abs(z_diff_gs))

  data.table(
    contrast = ct[[1]],
    pair1 = paste0(ct[[2]], " x ", ct[[3]]),
    pair2 = paste0(ct[[4]], " x ", ct[[5]]),
    rg1_ldsc = pw1$rg, se1_ldsc = pw1$se,
    rg2_ldsc = pw2$rg, se2_ldsc = pw2$se,
    sampling_corr = r_samp,
    sampling_cov_gsem = cov12_gsem,
    delta_rg = diff_pw, se_delta_rg = se_diff_pw,
    ci95_low = diff_pw - 1.96 * se_diff_pw, ci95_high = diff_pw + 1.96 * se_diff_pw,
    z_diff = z_diff_pw, p_diff = p_diff_pw,
    delta_rg_pure_gsem = diff_gs, se_delta_pure_gsem = se_diff_gs, p_diff_pure_gsem = p_diff_gs
  )
})
diff_dt <- rbindlist(diff_rows)
fwrite(diff_dt, file.path(out_rg, "primary_rg_difference_tests.tsv"), sep = "\t")
print(diff_dt)

# Part B: LAVA sensitivity for HowardMDD__FinnGenIBD using empirical LDSC gcov_intercept (-0.0116 and standardized -0.0105)
set.seed(42)
plink_ref <- "${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/1000G_EUR_Phase3_plink/1000G.EUR.QC.ALL"
blocks <- read.loci("${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LAVA/LAVA_blocks_fixed.txt")
orig_bivar <- fread(file.path(corr_dir, "results", "local", "HowardMDD__FinnGenIBD", "bivar_eligible.tsv"))
eligible_loci <- orig_bivar$locus

info_hf <- data.frame(
  phenotype = c("MDD_Howard2019", "IBD_FinnGen_R12"),
  cases = c(170756, 10960),
  controls = c(329443, 489388),
  filename = c(
    file.path(corr_dir, "work", "munged", "MDD_Howard2019_no23andMe.sumstats.gz"),
    file.path(base_dir, "data", "munged_core", "IBD_FinnGen_R12.sumstats.gz")
  )
)
info_hf_path <- file.path(out_lava, "hf_input.info")
write.table(info_hf, info_hf_path, sep = "\t", row.names = FALSE, quote = FALSE)

for (ov_tag in c("raw_gcov_int_neg0.0116", "norm_corr_int_neg0.0105")) {
  ov_val <- if (ov_tag == "raw_gcov_int_neg0.0116") -0.0116 else (-0.0116 / sqrt(1.0594 * 1.1510))
  ov_mat <- matrix(c(1, ov_val, ov_val, 1), nrow = 2, dimnames = list(info_hf$phenotype, info_hf$phenotype))
  ov_path <- file.path(out_lava, paste0("overlap_", ov_tag, ".txt"))
  write.table(ov_mat, ov_path, sep = "\t", quote = FALSE)

  inp_sens <- process.input(
    input.info.file = info_hf_path,
    sample.overlap.file = ov_path,
    ref.prefix = plink_ref,
    phenos = info_hf$phenotype
  )
  set.seed(42)
  sens_list <- mclapply(eligible_loci, function(loc_id) {
    blk <- blocks[blocks$LOC == loc_id, ]
    loc <- process.locus(locus = blk, input = inp_sens, phenos = info_hf$phenotype)
    res <- as.data.frame(run.bivar(loc, phenos = info_hf$phenotype))
    res$locus <- loc_id
    res$overlap_spec <- ov_tag
    res
  }, mc.cores = 8, mc.preschedule = TRUE, mc.set.seed = TRUE)
  sens_dt <- rbindlist(sens_list, fill = TRUE)
  comp <- merge(
    orig_bivar[, .(locus, chr, start, stop, rho_id = rho, p_id = p)],
    sens_dt[, .(locus, rho_ov = rho, rho_ov_low = rho.lower, rho_ov_high = rho.upper, p_ov = p)],
    by = "locus"
  )
  comp[, abs_diff_rho := abs(rho_ov - rho_id)]
  fwrite(comp, file.path(out_lava, paste0("Howard_FinnGen_LAVA_overlap_sens_", ov_tag, ".tsv")), sep = "\t")
  cat(sprintf("LAVA sens %s: max |delta rho| = %.5f, median |delta rho| = %.5f\n",
              ov_tag, max(comp$abs_diff_rho, na.rm = TRUE), median(comp$abs_diff_rho, na.rm = TRUE)))
}

# Part C: Block 2449 (chr21:34383795-35729261) across all 4 core traits (all 6 pairs!)
info_all4 <- data.frame(
  phenotype = c("MDD_Howard2019", "DEP_FinnGen_R12", "IBD_deLange2017", "IBD_FinnGen_R12"),
  cases = c(170756, 59333, 25042, 10960),
  controls = c(329443, 434831, 34915, 489388),
  filename = traits
)
info_all4_path <- file.path(out_lava, "all4_input.info")
write.table(info_all4, info_all4_path, sep = "\t", row.names = FALSE, quote = FALSE)
# Empirical standardized overlap matrix from LDSC intercepts for all 4 traits
ov4 <- gsem$I
diag_i <- sqrt(diag(ov4))
ov4_corr <- ov4 / outer(diag_i, diag_i)
diag(ov4_corr) <- 1.0
rownames(ov4_corr) <- colnames(ov4_corr) <- info_all4$phenotype
ov4_path <- file.path(out_lava, "all4_empirical_overlap.txt")
write.table(ov4_corr, ov4_path, sep = "\t", quote = FALSE)

inp_all4 <- process.input(
  input.info.file = info_all4_path,
  sample.overlap.file = ov4_path,
  ref.prefix = plink_ref,
  phenos = info_all4$phenotype
)
blk2449 <- blocks[blocks$LOC == 2449, ]
loc2449 <- process.locus(locus = blk2449, input = inp_all4, phenos = info_all4$phenotype)
set.seed(42)
u2449 <- as.data.table(run.univ(loc2449))
b2449 <- as.data.table(run.bivar(loc2449, param.lim = 5))
fwrite(u2449, file.path(out_lava, "block2449_all4_univariate.tsv"), sep = "\t")
fwrite(b2449, file.path(out_lava, "block2449_all6_bivariate_empirical_ov.tsv"), sep = "\t")
cat("=== Block 2449 univariate ===\n")
print(u2449)
cat("=== Block 2449 all 6 pairs bivariate ===\n")
print(b2449)
