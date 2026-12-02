#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(grid)
})

rev_dir  <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
base_dir <- Sys.getenv("IBD_PROJECT_ROOT", ".")
corr_dir <- file.path(base_dir, "corrections", "20260806_howard_no23andme")
pdat_dir <- file.path(rev_dir, "plot_data")
fig_dir  <- file.path(rev_dir, "figures")

theme_pub <- function(base_size = 9.0) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ECEFF1", linewidth = 0.35),
      panel.background = element_rect(fill = "#F3F6FA", colour = NA),
      panel.border = element_rect(colour = "#263238", fill = NA, linewidth = 0.6),
      strip.background = element_rect(fill = "#F4F6F8", colour = "#263238", linewidth = 0.5),
      strip.text = element_text(face = "bold", size = base_size - 0.3, colour = "#102027"),
      axis.text = element_text(colour = "#1C2833", size = base_size - 0.8),
      axis.title = element_text(face = "bold", colour = "#102027", size = base_size),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 0.55, colour = "#102027", margin = margin(b = 5)),
      plot.title.position = "panel",
      plot.tag = element_text(face = "bold", size = base_size + 3.5, colour = "#000000"),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.text = element_text(size = base_size - 0.85)
    )
}

save_pub_fig <- function(p, stem, w, h) {
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), p, width = w, height = h, units = "in", device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(stem, ".png")), p, width = w, height = h, units = "in", dpi = 300, bg = "white")
  tiff(file.path(fig_dir, paste0(stem, ".tif")), width = w, height = h, units = "in", res = 300, compression = "lzw", type = "cairo")
  print(p)
  dev.off()
}

# ==============================================================================
# FIGURE 1: Global Robustness, Liability Heritability, Local Power & SUPERGNOVA
# ==============================================================================
# Panel 1A: Observed vs Liability-Scale SNP Heritability across 4 Primary GWAS
h2_all <- fread(file.path(rev_dir, "results", "r3_3_heritability", "all12_reconciled_obs_and_liability_h2.tsv"))
core4_h2 <- h2_all[trait %in% c("MDD_Howard2019", "DEP_FinnGen_R12", "IBD_deLange2017", "IBD_FinnGen_R12")]
c4_map <- c(
  "MDD_Howard2019"  = "Howard 2019 MDD\n(N = 500,199; 34.1% cases)",
  "DEP_FinnGen_R12" = "FinnGen R12 Depression\n(N = 494,164; 12.0% cases)",
  "IBD_deLange2017" = "de Lange 2017 IBD\n(N = 59,957; 41.7% cases)",
  "IBD_FinnGen_R12" = "FinnGen R12 IBD\n(N = 500,348; 2.2% cases)"
)
core4_h2[, clean_trait := factor(c4_map[trait], levels = rev(unname(c4_map)))]
fwrite(core4_h2, file.path(pdat_dir, "fig1A_core4_heritability.tsv"), sep = "\t")

p1A <- ggplot(core4_h2, aes(y = clean_trait)) +
  geom_segment(aes(x = h2_liab_K_low, xend = h2_liab_K_high, yend = clean_trait),
               linewidth = 3.2, colour = "#90CAF9", alpha = 0.85) +
  geom_segment(aes(x = h2_obs, xend = h2_liab_primary, yend = clean_trait),
               linewidth = 0.65, linetype = "dotted", colour = "#546E7A") +
  geom_errorbar(aes(xmin = h2_liab_primary - 1.96 * h2_liab_se, xmax = h2_liab_primary + 1.96 * h2_liab_se),
                orientation = "y", width = 0.22, colour = "#0B5394", linewidth = 0.6) +
  geom_point(aes(x = h2_liab_primary, fill = "Liability-scale h\u00b2 (primary K; band = K range)"), shape = 21, size = 3.1, colour = "#102027") +
  geom_point(aes(x = h2_obs, fill = "Observed-scale h\u00b2 (case-fraction distorted)"), shape = 23, size = 2.8, colour = "#102027") +
  geom_text(aes(x = h2_liab_primary, label = sprintf("%.3f", h2_liab_primary)),
            nudge_y = 0.28, size = 2.55, fontface = "bold", colour = "#0B5394") +
  geom_text(aes(x = h2_obs, label = sprintf("%.3f", h2_obs)),
            nudge_y = -0.28, size = 2.4, colour = "#B25806") +
  scale_fill_manual(
    name = "SNP heritability scale",
    values = c(
      "Liability-scale h\u00b2 (primary K; band = K range)" = "#0B5394",
      "Observed-scale h\u00b2 (case-fraction distorted)" = "#FDB863"
    )
  ) +
  scale_x_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, by = 0.05)) +
  scale_y_discrete(expand = expansion(mult = c(0.22, 0.22))) +
  labs(
    title = "Liability conversion reconciles core GWAS SNP heritability",
    x = "LDSC SNP heritability (h\u00b2)", y = NULL
  ) +
  theme_pub(8.9) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

# Panel 1B: Core Cross-Cohort rg Robustness, Literature Benchmark & Sampling-Aware Difference Test
rg30 <- fread(file.path(rev_dir, "results", "r3_2_intercept", "rg_free_vs_zeroint_vs_chisq80_all30.tsv"))
diff_dt <- fread(file.path(rev_dir, "results", "r3_1_rg_diff", "primary_rg_difference_tests.tsv"))
core_rg <- rg30[dep_trait %in% c("MDD_Howard2019", "DEP_FinnGen_R12") & ibd_trait %in% c("IBD_deLange2017", "IBD_FinnGen_R12")]
pair_map <- c(
  "MDD_Howard2019__IBD_FinnGen_R12"  = "Primary Pair 1: Howard MDD \u00d7 FinnGen IBD",
  "DEP_FinnGen_R12__IBD_deLange2017" = "Primary Pair 2: FinnGen DEP \u00d7 de Lange IBD",
  "MDD_Howard2019__IBD_deLange2017"  = "External NFE: Howard MDD \u00d7 de Lange IBD",
  "DEP_FinnGen_R12__IBD_FinnGen_R12" = "Within-FinnGen: FinnGen DEP \u00d7 FinnGen IBD"
)
core_rg[, pair_key := paste0(dep_trait, "__", ibd_trait)]
core_rg[, pair_lbl := factor(pair_map[pair_key], levels = rev(unname(pair_map)))]
core_long <- rbind(
  core_rg[, .(pair_lbl, spec = "Unconstrained LDSC (primary)", rg = rg_free, se = se_free, p = p_free)],
  core_rg[, .(pair_lbl, spec = "Zero-overlap constrained (int = 0)", rg = rg_zeroint, se = se_zeroint, p = p_zeroint)]
)
# Note: for Within-FinnGen and External NFE where sample overlap can exist, mark zero-int only for true zero-overlap cross-population pairs!
core_long <- core_long[!(grepl("Within-FinnGen|External NFE", pair_lbl) & grepl("Zero-overlap", spec))]
core_long[, `:=`(ci_low = rg - 1.96 * se, ci_high = rg + 1.96 * se)]
fwrite(core_long, file.path(pdat_dir, "fig1B_core_rg_benchmark.tsv"), sep = "\t")

d_p12 <- diff_dt[contrast == "Primary1_vs_Primary2"]
diff_lbl <- sprintf(
  "Primary 1 vs Primary 2:\n\u0394rg = %.3f (95%% CI %.3f to +%.3f)\nr_samp = %.3f, P_diff = %.3f",
  d_p12$delta_rg, d_p12$ci95_low, d_p12$ci95_high, d_p12$sampling_corr, d_p12$p_diff
)

core_long[, y_idx := as.numeric(pair_lbl)]
p1B <- ggplot(core_long, aes(x = rg, y = y_idx, colour = spec, shape = spec)) +
  annotate("rect", xmin = 0.07, xmax = 0.17, ymin = -Inf, ymax = Inf, fill = "#E2F2E6", alpha = 0.85) +
  annotate("text", x = 0.12, y = 0.58, label = "Published EUR rg benchmark (0.07 - 0.17)", size = 2.45, fontface = "italic", colour = "#1B5E20") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(width = 0.48), width = 0.22, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.48), size = 2.9, fill = "white", stroke = 0.85) +
  geom_text(aes(x = ci_high + 0.005, label = sprintf("%.3f (P=%.1g)", rg, p), group = spec),
            position = position_dodge(width = 0.48), hjust = 0, size = 2.35, fontface = "bold", show.legend = FALSE) +
  annotate("label", x = 0.152, y = 1.15, label = diff_lbl, hjust = 0, vjust = 0.5, size = 2.35, fill = "#FAFCFD", linewidth = 0.25, colour = "#102027") +
  scale_colour_manual(
    name = "LDSC specification",
    values = c("Unconstrained LDSC (primary)" = "#0B5394", "Zero-overlap constrained (int = 0)" = "#D95F02")
  ) +
  scale_shape_manual(
    name = "LDSC specification",
    values = c("Unconstrained LDSC (primary)" = 16, "Zero-overlap constrained (int = 0)" = 17)
  ) +
  scale_y_continuous(breaks = seq_along(levels(core_long$pair_lbl)), labels = levels(core_long$pair_lbl), limits = c(0.45, 4.45)) +
  coord_cartesian(xlim = c(-0.03, 0.295)) +
  labs(
    title = "Genome-wide rg robustness & sampling-aware difference test",
    x = "Genome-wide genetic correlation (rg \u00b1 95% CI)", y = NULL
  ) +
  theme_pub(8.9) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

# Panel 1C: Promoted LAVA Statistical Power Curve (MDE80 vs Observed |rho|) across 110 Eligible Tests
mde_dt  <- fread(file.path(corr_dir, "results", "local", "power_diagnostic", "approximate_detectable_rho.tsv"))
biv_all <- fread(file.path(corr_dir, "results", "local", "combined", "bivar_all_primary.tsv"))
same3   <- fread(file.path(corr_dir, "results", "local", "combined", "same_block_eligible_both.tsv"))

mde_m <- merge(mde_dt, biv_all[, .(pair_id, locus, p, q_global_primary, passes_q05)], by = c("pair_id", "locus"))
mde_m[, abs_rho := abs(rho)]
mde_m[, block_cat := fifelse(
  passes_q05 == TRUE, "Pair-specific BH-FDR q < 0.05 (4 blocks)",
  fifelse(locus %in% same3$locus, "Jointly estimable in both pairs (Blocks 1166, 1794, 2449)",
          "Single-pair eligible, q >= 0.05 (100 tests)")
)]
mde_m[, pair_clean := fifelse(pair_id == "HowardMDD__FinnGenIBD", "Howard MDD \u00d7 FinnGen IBD (47 tests)", "FinnGen DEP \u00d7 de Lange IBD (63 tests)")]
fwrite(mde_m, file.path(pdat_dir, "fig1C_lava_power_mde80.tsv"), sep = "\t")

med_mde <- median(mde_m$mde_abs_rho_80pct_bonferroni_family)

p1C <- ggplot(mde_m, aes(x = se_approx_from_95ci, y = abs_rho)) +
  geom_ribbon(aes(ymin = 0, ymax = mde_abs_rho_80pct_bonferroni_family), fill = "#ECEFF1", alpha = 0.65) +
  geom_line(aes(y = mde_abs_rho_80pct_bonferroni_family, linetype = "80% power MDE (110-test familywise \u03b1=4.5e-4)"), colour = "#B71C1C", linewidth = 0.8) +
  geom_line(aes(y = mde_abs_rho_80pct_nominal_alpha_0_05, linetype = "80% power MDE (nominal \u03b1=0.05)"), colour = "#546E7A", linewidth = 0.65) +
  geom_point(aes(fill = block_cat, shape = pair_clean), size = 2.65, colour = "#102027", stroke = 0.55) +
  geom_text_repel(
    data = mde_m[passes_q05 == TRUE | locus == 2449],
    aes(label = paste0("Block ", locus, " (\u03c1=", sprintf("%+.2f", rho), ")")),
    size = 2.35, box.padding = 0.35, max.overlaps = 15, seed = 42
  ) +
  annotate("text", x = 0.215, y = 0.94, label = sprintf("Median familywise 80%% MDE |\u03c1| = %.2f", med_mde),
           hjust = 1, size = 2.5, fontface = "bold", colour = "#B71C1C") +
  scale_fill_manual(
    name = "LAVA block category",
    values = c(
      "Pair-specific BH-FDR q < 0.05 (4 blocks)" = "#D95F02",
      "Jointly estimable in both pairs (Blocks 1166, 1794, 2449)" = "#0B5394",
      "Single-pair eligible, q >= 0.05 (100 tests)" = "#B0BEC5"
    )
  ) +
  scale_shape_manual(name = "Cohort pair", values = c(21, 24)) +
  scale_linetype_manual(
    name = "Power threshold",
    values = c("80% power MDE (110-test familywise \u03b1=4.5e-4)" = "solid", "80% power MDE (nominal \u03b1=0.05)" = "dashed")
  ) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1.0, by = 0.2)) +
  labs(
    title = "LAVA minimum detectable |\u03c1| explains absence of replicated blocks",
    x = "Block-specific approximate SE(\u03c1)",
    y = "Observed |local genetic correlation| (|\u03c1|)"
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.02, "cm"), legend.margin = margin(t = -3)) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 2.7), nrow = 2, order = 1),
    linetype = guide_legend(nrow = 1, order = 2),
    shape = "none"
  )

# Panel 1D: Univariate-Free SUPERGNOVA Cross-Pair Local Genetic Covariance (2,495 blocks)
sg_m   <- fread(file.path(rev_dir, "results", "r3_4_supergnova", "SUPERGNOVA_reciprocal_merged_2495blocks.tsv"))
sg_sum <- fread(file.path(rev_dir, "results", "r3_4_supergnova", "SUPERGNOVA_summary.tsv"))
sg_est <- sg_m[!is.na(p_pair1) & !is.na(p_pair2)]
sg_est[, sig_cat := fifelse(
  (p_pair1 < 0.05) & (p_pair2 < 0.05) & (sign(rho_pair1) == sign(rho_pair2)),
  "Dual nominal P < 0.05 (same sign, 6 blocks)",
  fifelse(LOC %in% c(2449, 267, 2089, 1133, 1855), "Highlighted LAVA block", "Polygenic background (0 at FDR < 0.05)")
)]
fwrite(sg_est, file.path(pdat_dir, "fig1D_supergnova_cross_pair.tsv"), sep = "\t")

sg_lbl <- sprintf(
  "Univariate-free SUPERGNOVA (%s / 2,495 blocks)\nReplicated q<0.05: %d blocks | Pearson r = %.3f (P = %.2g)\nSum(\u03c1_local): +%.4f (Pair 1), +%.4f (Pair 2)",
  format(nrow(sg_est), big.mark = ","), sg_sum$n_replicated_q05_within,
  sg_sum$pearson_r_local_gcov, sg_sum$pearson_p,
  sg_sum$sum_local_gcov_pair1, sg_sum$sum_local_gcov_pair2
)

p1D <- ggplot(sg_est, aes(x = rho_pair1 * 1e4, y = rho_pair2 * 1e4)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#90A4AE", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#90A4AE", linewidth = 0.4) +
  geom_point(data = sg_est[sig_cat == "Polygenic background (0 at FDR < 0.05)"],
             colour = "#CFD8DC", size = 1.15, alpha = 0.65) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#0B5394", fill = "#90CAF9", linewidth = 0.6, alpha = 0.3) +
  geom_point(data = sg_est[sig_cat != "Polygenic background (0 at FDR < 0.05)"],
             aes(fill = sig_cat), shape = 21, size = 2.75, colour = "#102027", stroke = 0.6) +
  geom_text_repel(
    data = sg_est[sig_cat != "Polygenic background (0 at FDR < 0.05)" | LOC == 2449],
    aes(label = paste0("Block ", LOC, " (chr", chr, ")")),
    size = 2.35, box.padding = 0.35, max.overlaps = 15, seed = 42
  ) +
  annotate("label", x = min(sg_est$rho_pair1 * 1e4, na.rm = TRUE), y = max(sg_est$rho_pair2 * 1e4, na.rm = TRUE),
           label = sg_lbl, hjust = 0, vjust = 1, size = 2.35, fill = "#FAFCFD", linewidth = 0.25, colour = "#102027") +
  scale_fill_manual(
    name = "SUPERGNOVA block class",
    values = c(
      "Dual nominal P < 0.05 (same sign, 6 blocks)" = "#1B9E77",
      "Highlighted LAVA block" = "#D95F02"
    )
  ) +
  labs(
    title = "Univariate-free SUPERGNOVA local genetic covariance across pairs",
    x = "Local genetic covariance (\u00d710\u207b\u2074): Howard MDD \u00d7 FinnGen IBD",
    y = "Local genetic covariance (\u00d710\u207b\u2074): FinnGen DEP \u00d7 de Lange IBD"
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.margin = margin(t = -3))

fig1 <- ((p1A | p1B) + plot_layout(widths = c(1.0, 1.12))) /
        ((p1C | p1D) + plot_layout(widths = c(1.04, 1.08))) +
  plot_layout(heights = c(1.0, 1.08)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(fig1, "Figure_1", w = 14.8, h = 10.8)
cat("Saved Figure_1 successfully.\n")

# ==============================================================================
# S1 FIG: LAVA Empirical Sample-Overlap Sensitivity, Block 2449 6-Pair & SUPERGNOVA Genome-Wide Track
# ==============================================================================
# Panel S1A: LAVA overlap sensitivity (Identity vs Empirical LDSC intercept)
ov_dt <- fread(file.path(rev_dir, "results", "r3_4_lava", "Howard_FinnGen_LAVA_overlap_sens_raw_gcov_int_neg0.0116.tsv"))
fwrite(ov_dt, file.path(pdat_dir, "s1A_lava_overlap_sensitivity.tsv"), sep = "\t")
r_ov <- cor(ov_dt$rho_id, ov_dt$rho_ov)
max_d <- max(ov_dt$abs_diff_rho)

pS1A <- ggplot(ov_dt, aes(x = rho_id, y = rho_ov)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#B71C1C", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#90A4AE") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#90A4AE") +
  geom_point(fill = "#0B5394", shape = 21, size = 2.6, colour = "#102027", alpha = 0.85) +
  annotate("label", x = -0.60, y = 0.45,
           label = sprintf("47 eligible blocks\nr = %.4f\nMax |\u0394\u03c1| = %.4f\n0 q<0.05 changes", r_ov, max_d),
           hjust = 0, size = 2.55, fill = "#FAFCFD", linewidth = 0.25) +
  labs(
    title = "LAVA stability: identity vs LDSC-intercept sample overlap",
    x = "Local \u03c1 (identity sample-overlap = 0)",
    y = "Local \u03c1 (empirical LDSC intercept = -0.0116)"
  ) +
  theme_pub(8.8)

# Panel S1B: Block 2449 (chr21q22.11: IFNGR2/IFNAR1/IL10RB) all 6 pairwise local correlations
b2449 <- fread(file.path(rev_dir, "results", "r3_4_lava", "block2449_all6_bivariate_empirical_ov.tsv"))
t_short <- c("MDD_Howard2019" = "Howard MDD", "DEP_FinnGen_R12" = "FinnGen DEP", "IBD_deLange2017" = "de Lange IBD", "IBD_FinnGen_R12" = "FinnGen IBD")
b2449[, pair_lbl := paste0(t_short[phen1], " \u00d7 ", t_short[phen2])]
b2449[, pair_type := fifelse(
  grepl("MDD|DEP", phen1) & grepl("MDD|DEP", phen2), "Within-trait (Depression \u00d7 Depression)",
  fifelse(grepl("IBD", phen1) & grepl("IBD", phen2), "Within-trait (IBD \u00d7 IBD)", "Cross-trait (Depression \u00d7 IBD)")
)]
b2449[, pair_lbl := factor(pair_lbl, levels = rev(b2449$pair_lbl))]
fwrite(b2449, file.path(pdat_dir, "s1B_block2449_all6_pairs.tsv"), sep = "\t")

pS1B <- ggplot(b2449, aes(x = rho, y = pair_lbl, colour = pair_type)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_errorbar(aes(xmin = rho.lower, xmax = rho.upper), orientation = "y", width = 0.24, linewidth = 0.6) +
  geom_point(size = 2.9, stroke = 0.85, fill = "white", shape = 21) +
  geom_text(aes(x = rho, label = sprintf("\u03c1=%+.2f (P=%.3f)", rho, p)),
            nudge_y = 0.30, size = 2.35, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(
    name = "Comparison type",
    values = c(
      "Within-trait (Depression \u00d7 Depression)" = "#7570B3",
      "Within-trait (IBD \u00d7 IBD)" = "#1B9E77",
      "Cross-trait (Depression \u00d7 IBD)" = "#D95F02"
    )
  ) +
  scale_x_continuous(limits = c(-0.95, 0.95), breaks = seq(-0.8, 0.8, by = 0.4)) +
  scale_y_discrete(expand = expansion(mult = c(0.18, 0.22))) +
  labs(
    title = "Block 2449 (21q22.11) 6-pair dissection explains sign instability",
    x = "Local genetic correlation (\u03c1 \u00b1 95% CI)", y = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.02, "cm"), legend.margin = margin(t = -2))

# Panel S1C: Genome-wide SUPERGNOVA Miami / Bidirectional -log10(P) Profile across 2,495 Autosomal Blocks
sg_m[, mid_mb := 0.5 * (start + end) / 1e6]
chr_len <- sg_m[, .(max_pos = max(end)), by = chr][order(chr)]
chr_len[, offset := shift(cumsum(as.numeric(max_pos)), fill = 0)]
sg_m <- merge(sg_m, chr_len[, .(chr, offset)], by = "chr")
sg_m[, cum_pos := (0.5 * (start + end) + offset) / 1e6]
axis_chr <- sg_m[, .(center = median(cum_pos)), by = chr]

sg_miami <- rbind(
  sg_m[!is.na(p_pair1), .(LOC, chr, cum_pos, pair = "Primary 1: Howard MDD \u00d7 FinnGen IBD (upward)",
                          signed_mlogp = -log10(p_pair1), q = q_within_pair_pair1)],
  sg_m[!is.na(p_pair2), .(LOC, chr, cum_pos, pair = "Primary 2: FinnGen DEP \u00d7 de Lange IBD (downward)",
                          signed_mlogp = +log10(p_pair2), q = q_within_pair_pair2)]
)
sg_miami[, chr_parity := fifelse(grepl("upward", pair),
                                 fifelse(chr %% 2 == 1, "P1_odd", "P1_even"),
                                 fifelse(chr %% 2 == 1, "P2_odd", "P2_even"))]
fwrite(sg_miami, file.path(pdat_dir, "s1C_supergnova_miami.tsv"), sep = "\t")

pS1C <- ggplot(sg_miami, aes(x = cum_pos, y = signed_mlogp)) +
  geom_hline(yintercept = 0, colour = "#263238", linewidth = 0.5) +
  geom_hline(yintercept = c(-log10(0.05 / 2200), log10(0.05 / 2200)), linetype = "dashed", colour = "#B71C1C", linewidth = 0.45) +
  geom_point(aes(colour = chr_parity), size = 1.25, alpha = 0.85, show.legend = FALSE) +
  geom_point(data = sg_miami[LOC %in% sg_est[sig_cat == "Dual nominal P < 0.05 (same sign, 6 blocks)", LOC]],
             fill = "#D95F02", colour = "#102027", shape = 21, size = 2.4) +
  geom_text_repel(
    data = sg_miami[LOC %in% sg_est[sig_cat == "Dual nominal P < 0.05 (same sign, 6 blocks)", LOC]],
    aes(label = paste0("Block ", LOC)),
    size = 2.25, box.padding = 0.28, max.overlaps = 20, seed = 42
  ) +
  scale_colour_manual(values = c(
    "P1_odd" = "#0B5394", "P1_even" = "#6BAED6",
    "P2_odd" = "#1B9E77", "P2_even" = "#80CBC4"
  )) +
  scale_x_continuous(breaks = axis_chr$center, labels = axis_chr$chr, expand = c(0.01, 0.01)) +
  scale_y_continuous(labels = function(x) abs(x)) +
  annotate("text", x = 35, y = max(abs(sg_miami$signed_mlogp), 4.5) * 0.92,
           label = "Upward: Howard MDD \u00d7 FinnGen IBD", hjust = 0, size = 2.65, fontface = "bold", colour = "#0B5394") +
  annotate("text", x = 35, y = -max(abs(sg_miami$signed_mlogp), 4.5) * 0.92,
           label = "Downward: FinnGen DEP \u00d7 de Lange IBD", hjust = 0, size = 2.65, fontface = "bold", colour = "#00695C") +
  labs(
    title = "Genome-wide SUPERGNOVA bidirectional -log10(P) across 2,495 autosomal LD blocks",
    x = "Autosomal chromosome (GRCh37 LD blocks)",
    y = "SUPERGNOVA |-log10(P)|"
  ) +
  theme_pub(8.8)

s1_fig <- ((pS1A | pS1B) + plot_layout(widths = c(0.95, 1.15))) / pS1C +
  plot_layout(heights = c(1.05, 1.0)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(s1_fig, "S1_Fig", w = 14.4, h = 9.4)
cat("Saved S1_Fig successfully.\n")
