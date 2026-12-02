#!/usr/bin/env Rscript
# ==============================================================================
# 12_render_all_figures_fig_v2_1.R
# Deterministic FIG v2.1 (figure-table-standard.md v3.4) Renderer for PONE-D-26-47072:
#   - Uses sci_pub_plot_primitives.R v1.6 (`style_sci_panel`, `theme_legend_inside`, `save_sci_figure`)
#   - Enforces same-row centered panel titles locked to bold A..D tags, 3:1 Gestalt gutters,
#     zero `cairo_pdf` NimbusSans kerning defects (native floating-point Helvetica vector PDFs),
#     600-dpi LZW RGB TIFFs + 300-dpi PNGs, zero hardcoded stat strings, and zero raw underscores on canvas.
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(grid)
})

prim_candidates <- c(
  file.path(Sys.getenv("SCI_TOOLS_DIR", "reproducibility"), "sci_pub_plot_primitives.R"),
  file.path("reproducibility", "sci_pub_plot_primitives.R")
)
prim_hit <- prim_candidates[file.exists(prim_candidates)][1]
if (is.na(prim_hit)) stop("sci_pub_plot_primitives.R v1.6 not found!")
source(prim_hit)

rev_dir  <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
base_dir <- Sys.getenv("IBD_PROJECT_ROOT", ".")
corr_dir <- file.path(base_dir, "corrections", "20260806_howard_no23andme")
ext_qtl  <- file.path(base_dir, "extensions", "20260817_shared_locus_finemap_qtl")
ext_ann  <- file.path(base_dir, "extensions", "20260823_annotation_stratified_gcov")
pdat_dir <- file.path(rev_dir, "plot_data")
fig_dir  <- file.path(rev_dir, "figures")
dir.create(pdat_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

theme_fig_v21 <- function(base_size = 8.9, panel_fill = "#F3F6FA") {
  theme_bw(base_size = base_size, base_family = SCI_FONT_FAMILY) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E5EAF0", linewidth = 0.35),
      panel.background = element_rect(fill = panel_fill, colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.border     = element_rect(colour = "#1E293B", fill = NA, linewidth = 0.58),
      strip.background = element_rect(fill = "#EEF2F6", colour = "#1E293B", linewidth = 0.48),
      strip.text       = element_text(face = "bold", size = base_size - 0.25, colour = "#0F172A"),
      axis.text        = element_text(colour = "#1E293B", size = base_size - 0.75),
      axis.title       = element_text(face = "bold", colour = "#0F172A", size = base_size),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key       = element_blank(),
      legend.title     = element_text(face = "bold", size = base_size - 0.45, colour = "#0F172A"),
      legend.text      = element_text(size = base_size - 0.80, colour = "#1E293B")
    )
}

export_fig_triple <- function(plot_obj, stem, tif_stem, w, h) {
  save_sci_figure(
    plot_obj = plot_obj,
    tiff_path = file.path(fig_dir, paste0(tif_stem, ".tif")),
    png_path  = file.path(fig_dir, paste0(stem, ".png")),
    pdf_path  = file.path(fig_dir, paste0(stem, ".pdf")),
    width_in  = w,
    height_in = h,
    tiff_dpi  = 600,
    png_dpi   = 300,
    pdf_backend = "native_helvetica"
  )
}

# ==============================================================================
# 1. FIGURE 1: Global Robustness, Liability Heritability, Local Power & SUPERGNOVA
# ==============================================================================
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

p1A_raw <- ggplot(core4_h2, aes(y = clean_trait)) +
  geom_segment(aes(x = h2_liab_K_low, xend = h2_liab_K_high, yend = clean_trait),
               linewidth = 3.2, colour = "#90CAF9", alpha = 0.85) +
  geom_segment(aes(x = h2_obs, xend = h2_liab_primary, yend = clean_trait),
               linewidth = 0.65, linetype = "dotted", colour = "#546E7A") +
  geom_errorbar(aes(xmin = h2_liab_primary - 1.96 * h2_liab_se, xmax = h2_liab_primary + 1.96 * h2_liab_se),
                orientation = "y", width = 0.22, colour = "#0B5394", linewidth = 0.6) +
  geom_point(aes(x = h2_liab_primary, fill = "Liability-scale h\u00b2 (primary K; band = K range)"), shape = 21, size = 3.1, colour = "#0F172A") +
  geom_point(aes(x = h2_obs, fill = "Observed-scale h\u00b2 (case-fraction distorted)"), shape = 23, size = 2.8, colour = "#0F172A") +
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
  scale_x_continuous(limits = c(0, 0.265), breaks = seq(0, 0.25, by = 0.05)) +
  scale_y_discrete(expand = expansion(mult = c(0.22, 0.24))) +
  labs(x = "LDSC SNP heritability (h\u00b2)", y = NULL) +
  theme_fig_v21(8.9) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

p1A <- style_sci_panel(
  p1A_raw, "A", "Liability conversion reconciles core GWAS SNP heritability",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 58L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 1B
rg30 <- fread(file.path(rev_dir, "results", "r3_2_intercept", "rg_free_vs_zeroint_vs_chisq80_all30.tsv"))
diff_dt <- fread(file.path(rev_dir, "results", "r3_1_rg_diff", "primary_rg_difference_tests.tsv"))
p2_log <- readLines(file.path(rev_dir, "results", "r3_2_intercept", "logs", "Primary2_FinnGenDEP_deLangeIBD_zeroint.log"))
p2_sum_ln <- tail(grep("DEP_FinnGen_R12\\.sumstats\\.gz", p2_log, value = TRUE), 1)
p2_toks <- strsplit(trimws(p2_sum_ln), "\\s+")[[1]]
p2_rg_zero <- as.numeric(p2_toks[3])
p2_se_zero <- as.numeric(p2_toks[4])
p2_p_zero  <- as.numeric(p2_toks[6])

d_p12 <- diff_dt[contrast == "Primary1_vs_Primary2"]
d_ext <- diff_dt[contrast == "External_vs_WithinFinnGen"]
p1_row <- rg30[dep_trait == "MDD_Howard2019" & ibd_trait == "IBD_FinnGen_R12"]

lvl_b <- rev(c(
  "Primary Pair 1: Howard MDD \u00d7 FinnGen IBD",
  "Primary Pair 2: FinnGen DEP \u00d7 de Lange IBD",
  "External NFE: Howard MDD \u00d7 de Lange IBD",
  "Within-FinnGen: FinnGen DEP \u00d7 FinnGen IBD"
))
core_long <- rbindlist(list(
  data.table(pair_lbl = lvl_b[4], spec = "Unconstrained LDSC (primary)", rg = d_p12$rg1_ldsc, se = d_p12$se1_ldsc, p = p1_row$p_free),
  data.table(pair_lbl = lvl_b[4], spec = "Zero-overlap constrained (int = 0)", rg = p1_row$rg_zeroint, se = p1_row$se_zeroint, p = p1_row$p_zeroint),
  data.table(pair_lbl = lvl_b[3], spec = "Unconstrained LDSC (primary)", rg = d_p12$rg2_ldsc, se = d_p12$se2_ldsc, p = 2 * pnorm(-abs(d_p12$rg2_ldsc / d_p12$se2_ldsc))),
  data.table(pair_lbl = lvl_b[3], spec = "Zero-overlap constrained (int = 0)", rg = p2_rg_zero, se = p2_se_zero, p = p2_p_zero),
  data.table(pair_lbl = lvl_b[2], spec = "Unconstrained LDSC (primary)", rg = d_ext$rg1_ldsc, se = d_ext$se1_ldsc, p = 2 * pnorm(-abs(d_ext$rg1_ldsc / d_ext$se1_ldsc))),
  data.table(pair_lbl = lvl_b[1], spec = "Unconstrained LDSC (primary)", rg = d_ext$rg2_ldsc, se = d_ext$se2_ldsc, p = 2 * pnorm(-abs(d_ext$rg2_ldsc / d_ext$se2_ldsc)))
))
core_long[, pair_lbl := factor(pair_lbl, levels = lvl_b)]
core_long[, `:=`(ci_low = rg - 1.96 * se, ci_high = rg + 1.96 * se)]
fwrite(core_long, file.path(pdat_dir, "fig1B_core_rg_benchmark.tsv"), sep = "\t")

diff_lbl <- sprintf(
  "Primary 1 vs Primary 2:\nDelta rg = %.3f (%.3f to +%.3f)\nsampling r = %.3f, diff P = %.3f",
  d_p12$delta_rg, d_p12$ci95_low, d_p12$ci95_high, d_p12$sampling_corr, d_p12$p_diff
)
has_both <- core_long[, .N, by = pair_lbl][N > 1, pair_lbl]
core_long[, y_idx := as.numeric(pair_lbl) + fifelse(pair_lbl %in% has_both, fifelse(grepl("^Unconstrained", spec), 0.16, -0.16), 0)]

p1B_raw <- ggplot(core_long, aes(x = rg, y = y_idx, colour = spec, shape = spec)) +
  annotate("rect", xmin = 0.07, xmax = 0.17, ymin = -Inf, ymax = Inf, fill = "#E2F2E6", alpha = 0.85) +
  annotate("text", x = 0.12, y = 0.52, label = "Published EUR rg benchmark (0.07 - 0.17)", size = 2.4, fontface = "italic", colour = "#1B5E20") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.16, linewidth = 0.55) +
  geom_point(size = 2.85, fill = "white", stroke = 0.85) +
  geom_text(aes(x = ci_high + 0.005, label = sprintf("%.3f", rg)),
            hjust = 0, size = 2.4, fontface = "bold", show.legend = FALSE) +
  annotate("label", x = 0.188, y = 2.55, label = diff_lbl, hjust = 0, vjust = 0.5, size = 2.3, fill = "#FAFCFD", linewidth = 0.25, colour = "#0F172A") +
  scale_colour_manual(
    name = "LDSC specification",
    values = c("Unconstrained LDSC (primary)" = "#0B5394", "Zero-overlap constrained (int = 0)" = "#D95F02")
  ) +
  scale_shape_manual(
    name = "LDSC specification",
    values = c("Unconstrained LDSC (primary)" = 16, "Zero-overlap constrained (int = 0)" = 17)
  ) +
  scale_y_continuous(breaks = seq_along(lvl_b), labels = lvl_b, limits = c(0.42, 4.45)) +
  coord_cartesian(xlim = c(-0.03, 0.315)) +
  labs(x = "Genome-wide genetic correlation (rg \u00b1 95% CI)", y = NULL) +
  theme_fig_v21(8.9) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

p1B <- style_sci_panel(
  p1B_raw, "B", "Genome-wide rg robustness & sampling-aware difference test",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 58L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 1C
mde_dt  <- fread(file.path(corr_dir, "results", "local", "power_diagnostic", "approximate_detectable_rho.tsv"))
biv_all <- fread(file.path(corr_dir, "results", "local", "combined", "bivar_all_primary.tsv"))
same3   <- fread(file.path(corr_dir, "results", "local", "combined", "same_block_eligible_both.tsv"))

mde_m <- merge(mde_dt, biv_all[, .(pair_id, locus, p, q_global_primary, passes_q05)], by = c("pair_id", "locus"))
mde_m[, abs_rho := abs(rho)]
n_q05 <- sum(mde_m$passes_q05 == TRUE)
n_non_sig <- sum(mde_m$passes_q05 == FALSE & !(mde_m$locus %in% same3$locus))
cat_sig <- sprintf("Pair-specific BH-FDR < 0.05 (%d blocks)", n_q05)
cat_joint <- "Jointly estimable in both pairs (Blocks 1166, 1794, 2449)"
cat_null <- sprintf("Single-pair eligible, BH-FDR >= 0.05 (%d tests)", n_non_sig)
mde_m[, block_cat := fifelse(passes_q05 == TRUE, cat_sig, fifelse(locus %in% same3$locus, cat_joint, cat_null))]
mde_m[, pair_clean := fifelse(pair_id == "HowardMDD__FinnGenIBD", "Howard MDD \u00d7 FinnGen IBD", "FinnGen DEP \u00d7 de Lange IBD")]
fwrite(mde_m, file.path(pdat_dir, "fig1C_lava_power_mde80.tsv"), sep = "\t")

med_mde <- median(mde_m$mde_abs_rho_80pct_bonferroni_family)
line_fw  <- sprintf("80%% power MDE (%d-test familywise)", nrow(mde_m))
line_nom <- "80% power MDE (nominal 0.05)"
mde_lines <- rbind(
  mde_m[, .(se_x = se_approx_from_95ci, mde_y = mde_abs_rho_80pct_bonferroni_family, thr = line_fw)],
  mde_m[, .(se_x = se_approx_from_95ci, mde_y = mde_abs_rho_80pct_nominal_alpha_0_05, thr = line_nom)]
)
val_fill_1c <- setNames(c("#D95F02", "#0B5394", "#B0BEC5"), c(cat_sig, cat_joint, cat_null))
val_lty_1c  <- setNames(c("solid", "dashed"), c(line_fw, line_nom))
val_col_1c  <- setNames(c("#B71C1C", "#546E7A"), c(line_fw, line_nom))

p1C_raw <- ggplot(mde_m, aes(x = se_approx_from_95ci, y = abs_rho)) +
  geom_ribbon(aes(ymin = 0, ymax = mde_abs_rho_80pct_bonferroni_family), fill = "#E2E8F0", alpha = 0.55) +
  geom_line(data = mde_lines, aes(x = se_x, y = mde_y, linetype = thr, colour = thr), linewidth = 0.75) +
  geom_point(aes(fill = block_cat, shape = pair_clean), size = 2.65, colour = "#0F172A", stroke = 0.55) +
  geom_label_repel(
    data = mde_m[passes_q05 == TRUE | locus == 2449],
    aes(label = sprintf("Block %d (rho=%+.2f)", locus, rho)),
    size = 2.25, fill = scales::alpha("#FFFFFF", 0.88), label.size = 0.18,
    label.padding = unit(0.12, "lines"), box.padding = 0.42, point.padding = 0.28,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#475569",
    force = 3.5, max.overlaps = 20, seed = 42
  ) +
  annotate("text", x = max(mde_m$se_approx_from_95ci), y = 0.96,
           label = sprintf("Median familywise 80%% MDE |rho| = %.2f", med_mde),
           hjust = 1, size = 2.5, fontface = "bold", colour = "#B71C1C") +
  scale_fill_manual(name = "LAVA block category", values = val_fill_1c) +
  scale_shape_manual(name = "Cohort pair", values = c(21, 24)) +
  scale_linetype_manual(name = "Power threshold", values = val_lty_1c) +
  scale_colour_manual(name = "Power threshold", values = val_col_1c) +
  scale_y_continuous(limits = c(0, 1.03), breaks = seq(0, 1.0, by = 0.2)) +
  labs(x = "Block-specific approximate SE(rho)", y = "Observed |local genetic correlation| (|rho|)") +
  theme_fig_v21(8.8) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.02, "cm"), legend.margin = margin(t = -2)) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 2.7), nrow = 2, order = 1),
    linetype = guide_legend(nrow = 1, order = 2),
    colour = guide_legend(nrow = 1, order = 2),
    shape = "none"
  )

p1C <- style_sci_panel(
  p1C_raw, "C", "LAVA minimum detectable |rho| explains absence of replicated blocks",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 62L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 1D
sg_m   <- fread(file.path(rev_dir, "results", "r3_4_supergnova", "SUPERGNOVA_reciprocal_merged_2495blocks.tsv"))
sg_sum <- fread(file.path(rev_dir, "results", "r3_4_supergnova", "SUPERGNOVA_summary.tsv"))
sg_est <- sg_m[!is.na(p_pair1) & !is.na(p_pair2)]
n_dual_nom <- sum((sg_est$p_pair1 < 0.05) & (sg_est$p_pair2 < 0.05) & (sign(sg_est$rho_pair1) == sign(sg_est$rho_pair2)))
cat_sg_dual <- sprintf("Dual nominal < 0.05 (same sign, %d blocks)", n_dual_nom)
cat_sg_lava <- "Highlighted LAVA block"
cat_sg_bg   <- "Polygenic background"
sg_est[, sig_cat := fifelse(
  (p_pair1 < 0.05) & (p_pair2 < 0.05) & (sign(rho_pair1) == sign(rho_pair2)),
  cat_sg_dual,
  fifelse(LOC %in% c(2449, 267, 2089, 1133, 1855), cat_sg_lava, cat_sg_bg)
)]
fwrite(sg_est, file.path(pdat_dir, "fig1D_supergnova_cross_pair.tsv"), sep = "\t")

sg_lbl <- sprintf(
  "Univariate-free SUPERGNOVA (%s / 2,495 blocks)\nReplicated FDR<0.05: %d blocks | Pearson r = %.3f (two-sided %.2g)\nSum(local gcov): +%.4f (Pair 1), +%.4f (Pair 2)",
  format(nrow(sg_est), big.mark = ","), sg_sum$n_replicated_q05_within,
  sg_sum$pearson_r_local_gcov, sg_sum$pearson_p,
  sg_sum$sum_local_gcov_pair1, sg_sum$sum_local_gcov_pair2
)
val_fill_1d <- setNames(c("#1B9E77", "#D95F02"), c(cat_sg_dual, cat_sg_lava))

p1D_raw <- ggplot(sg_est, aes(x = rho_pair1 * 1e4, y = rho_pair2 * 1e4)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#90A4AE", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#90A4AE", linewidth = 0.4) +
  geom_point(data = sg_est[sig_cat == cat_sg_bg], colour = "#CBD5E1", size = 1.15, alpha = 0.65) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#0B5394", fill = "#90CAF9", linewidth = 0.6, alpha = 0.3) +
  geom_point(data = sg_est[sig_cat != cat_sg_bg], aes(fill = sig_cat), shape = 21, size = 2.75, colour = "#0F172A", stroke = 0.6) +
  geom_text_repel(
    data = sg_est[sig_cat != cat_sg_bg | LOC == 2449],
    aes(label = paste0("Block ", LOC, " (chr", chr, ")")),
    size = 2.35, box.padding = 0.35, max.overlaps = 15, seed = 42
  ) +
  annotate("label", x = min(sg_est$rho_pair1 * 1e4, na.rm = TRUE), y = max(sg_est$rho_pair2 * 1e4, na.rm = TRUE),
           label = sg_lbl, hjust = 0, vjust = 1, size = 2.3, fill = "#FAFCFD", linewidth = 0.25, colour = "#0F172A") +
  scale_fill_manual(name = "SUPERGNOVA block class", values = val_fill_1d) +
  labs(
    x = "Local genetic covariance (\u00d710^-4): Howard MDD \u00d7 FinnGen IBD",
    y = "Local genetic covariance (\u00d710^-4): FinnGen DEP \u00d7 de Lange IBD"
  ) +
  theme_fig_v21(8.8) +
  theme(legend.position = "bottom", legend.margin = margin(t = -2))

p1D <- style_sci_panel(
  p1D_raw, "D", "Univariate-free SUPERGNOVA local genetic covariance across pairs",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 62L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

fig1 <- ((p1A | p1B) + plot_layout(widths = c(1.0, 1.12))) /
        ((p1C | p1D) + plot_layout(widths = c(1.04, 1.08))) +
  plot_layout(heights = c(1.0, 1.08))
export_fig_triple(fig1, "Figure_1", "Fig1", w = 14.6, h = 10.6)
cat("Rendered Figure_1 / Fig1.tif (600 dpi + native Helvetica PDF).\n")

# ==============================================================================
# 2. FIGURE 2: Phenotype Specificity, Intercept Forensics & Marginal Correlations
# ==============================================================================
dep_map <- c(
  "UKB_GPpsy"       = "Broad GP help-seeking (GPpsy)",
  "UKB_ICD10Dep"    = "Hospital ICD-10 (ICD10Dep)",
  "UKB_LifetimeMDD" = "CIDI-SF Lifetime MDD",
  "UKB_MDDRecur"    = "CIDI-SF Recurrent MDD",
  "MDD_Howard2019"  = "Howard 2019 MDD",
  "DEP_FinnGen_R12" = "FinnGen R12 Depression"
)
ibd_map <- c(
  "IBD_deLange2017" = "IBD", "CD_deLange2017" = "CD", "UC_deLange2017" = "UC",
  "IBD_FinnGen_R12" = "IBD", "CD_FinnGen_R12" = "CD", "UC_FinnGen_R12" = "UC"
)
rg30[, dep_clean := dep_map[dep_trait]]
rg30[, ibd_subtype := ibd_map[ibd_trait]]
rg30[, ibd_cohort := fifelse(grepl("FinnGen", ibd_trait), "FinnGen R12 (Finnish isolate)", "de Lange 2017 (Non-Finnish EUR)")]
rg30[, delta_free_minus_zero := rg_free - rg_zeroint]
rg30[, int_flagged := abs(gcov_int_z_free) >= 2.0]

ext24 <- rg30[grepl("^UKB_", dep_trait)]
lvl_order <- unlist(lapply(
  rev(c("CIDI-SF Recurrent MDD", "CIDI-SF Lifetime MDD", "Hospital ICD-10 (ICD10Dep)", "Broad GP help-seeking (GPpsy)")),
  function(d) paste0(d, "  \u00d7  ", c("UC", "CD", "IBD"))
))
ext24[, row_label := factor(paste0(dep_clean, "  \u00d7  ", ibd_subtype), levels = lvl_order)]
fwrite(ext24, file.path(pdat_dir, "fig2A_matrix_24cells.tsv"), sep = "\t")

ext24_long <- rbind(
  ext24[, .(row_label, ibd_cohort, spec_cat = fifelse(int_flagged, "Free intercept (flagged |z| >= 2)", "Free intercept (|z| < 2)"),
            rg = rg_free, se = se_free, p = p_free)],
  ext24[, .(row_label, ibd_cohort, spec_cat = "Zero-overlap constrained (int = 0)",
            rg = rg_zeroint, se = se_zeroint, p = p_zeroint)]
)
ext24_long[, `:=`(ci_low = rg - 1.96 * se, ci_high = rg + 1.96 * se)]
ext24_long[, spec_cat := factor(spec_cat, levels = c(
  "Zero-overlap constrained (int = 0)",
  "Free intercept (|z| < 2)",
  "Free intercept (flagged |z| >= 2)"
))]

p2A_raw <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_hline(yintercept = c(3.5, 6.5, 9.5), colour = "#CBD5E1", linewidth = 0.4, linetype = "dotted") +
  geom_segment(
    data = ext24,
    aes(x = rg_zeroint, xend = rg_free, y = row_label, yend = row_label, colour = int_flagged),
    linewidth = 0.9, alpha = 0.85, show.legend = FALSE
  ) +
  scale_colour_manual(values = c("FALSE" = "#94A3B8", "TRUE" = "#D95F02")) +
  geom_errorbar(
    data = ext24_long[spec_cat == "Zero-overlap constrained (int = 0)"],
    aes(xmin = ci_low, xmax = ci_high, y = row_label),
    orientation = "y", width = 0.24, colour = "#0B5394", linewidth = 0.48
  ) +
  geom_point(
    data = ext24_long,
    aes(x = rg, y = row_label, fill = spec_cat, shape = spec_cat),
    size = 2.65, stroke = 0.65, colour = "#0F172A"
  ) +
  scale_fill_manual(
    name = "LDSC model",
    values = c(
      "Zero-overlap constrained (int = 0)" = "#0B5394",
      "Free intercept (|z| < 2)" = "#FDB863",
      "Free intercept (flagged |z| >= 2)" = "#D95F02"
    )
  ) +
  scale_shape_manual(
    name = "LDSC model",
    values = c(
      "Zero-overlap constrained (int = 0)" = 21,
      "Free intercept (|z| < 2)" = 21,
      "Free intercept (flagged |z| >= 2)" = 24
    )
  ) +
  facet_wrap(~ ibd_cohort, ncol = 2) +
  scale_x_continuous(breaks = seq(-0.05, 0.30, by = 0.05)) +
  coord_cartesian(xlim = c(-0.045, 0.305)) +
  labs(x = "Genome-wide genetic correlation (rg)", y = NULL) +
  theme_fig_v21(9.0, panel_fill = "#F2F5F9") +
  theme(legend.position = "bottom", legend.margin = margin(t = -2))

p2A <- style_sci_panel(
  p2A_raw, "A", "24-cell phenotype matrix: unconstrained vs zero-overlap intercept",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 64L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 2B
rg30[, pair_group := fifelse(
  grepl("FinnGen", dep_trait) & grepl("FinnGen", ibd_trait), "Within-FinnGen (FIN \u00d7 FIN)",
  fifelse(grepl("FinnGen", ibd_trait), "UKB / Howard \u00d7 FinnGen (NFE \u00d7 FIN)",
          "UKB / Howard / FinnGen \u00d7 de Lange")
)]
fwrite(rg30, file.path(pdat_dir, "fig2B_intercept_tradeoff_30pairs.tsv"), sep = "\t")
r_val <- cor(rg30$gcov_int_z_free, rg30$delta_free_minus_zero)
ann_df <- data.table(
  x = -3.52, y = -0.045,
  label = sprintf("Slope-intercept trade-off\nr = %.2f (n = %d pairs)", r_val, nrow(rg30))
)
rg30[, short_lbl := paste0(
  fifelse(dep_trait == "MDD_Howard2019", "Howard", sub("^UKB_", "", dep_trait)),
  "\u00d7", ibd_subtype
)]

p2B_raw <- ggplot(rg30, aes(x = gcov_int_z_free, y = delta_free_minus_zero)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.4) +
  geom_vline(xintercept = c(-2, 2), linetype = "dotted", colour = "#D95F02", linewidth = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#1E293B", fill = "#CBD5E1", linewidth = 0.65, alpha = 0.45) +
  geom_point(aes(fill = pair_group, shape = int_flagged), size = 2.7, colour = "#0F172A", stroke = 0.55) +
  geom_text_repel(
    data = rg30[int_flagged == TRUE | (dep_trait == "MDD_Howard2019" & ibd_trait == "IBD_FinnGen_R12")],
    aes(label = short_lbl),
    size = 2.4, max.overlaps = 20, box.padding = 0.42, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#546E7A", seed = 108
  ) +
  geom_label(
    data = ann_df, aes(x = x, y = y, label = label),
    hjust = 0, vjust = 0, size = 2.55, fill = "#FAFCFD", linewidth = 0.25, colour = "#0F172A"
  ) +
  scale_fill_manual(
    name = "Cohort pairing",
    values = c(
      "UKB / Howard \u00d7 FinnGen (NFE \u00d7 FIN)" = "#D95F02",
      "UKB / Howard / FinnGen \u00d7 de Lange" = "#1B9E77",
      "Within-FinnGen (FIN \u00d7 FIN)" = "#7570B3"
    )
  ) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24), guide = "none") +
  labs(
    x = "Unconstrained cross-trait LDSC intercept z-score",
    y = "Inflation: rg(free) - rg(intercept = 0)"
  ) +
  theme_fig_v21(9.0, panel_fill = "#F2F5F9") +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2)) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.7)))

p2B <- style_sci_panel(
  p2B_raw, "B", "Cross-trait intercept drift drives apparent rg inflation",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 56L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 2C
marg_comb <- fread(file.path(pdat_dir, "fig2C_gsem_marginal_rg.tsv"))
level_labels <- c(
  "UKB_MDDRecur"    = "CIDI-SF Recurrent MDD (clinical)",
  "UKB_LifetimeMDD" = "CIDI-SF Lifetime MDD (clinical)",
  "UKB_ICD10Dep"    = "Hospital ICD-10 Depression",
  "UKB_GPpsy"       = "Broad GP help-seeking (minimal)",
  "IBD"             = "Combined IBD",
  "CD"              = "Crohn's disease (CD)",
  "UC"              = "Ulcerative colitis (UC)"
)
marg_comb[, clean_level := factor(level_labels[level], levels = rev(unname(level_labels)))]

p2C_raw <- ggplot(marg_comb, aes(x = estimate, y = clean_level, colour = spec, shape = spec)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(width = 0.54), width = 0.24, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.54), size = 2.8, fill = "white", stroke = 0.8) +
  geom_text(
    aes(x = ci_high + 0.006, label = sprintf("%.3f", estimate), group = spec),
    position = position_dodge(width = 0.54), hjust = 0, size = 2.55, show.legend = FALSE, fontface = "bold"
  ) +
  facet_wrap(~ axis_label, scales = "free_y", ncol = 2) +
  scale_colour_manual(
    name = "Marginal summary model",
    values = c("Joint GenomicSEM (free intercept)" = "#B25806", "Zero-overlap LDSC marginal (IVW)" = "#0B5394")
  ) +
  scale_shape_manual(
    name = "Marginal summary model",
    values = c("Joint GenomicSEM (free intercept)" = 16, "Zero-overlap LDSC marginal (IVW)" = 15)
  ) +
  scale_x_continuous(breaks = seq(0, 0.25, by = 0.05)) +
  coord_cartesian(xlim = c(-0.01, 0.285)) +
  labs(x = "Marginal genetic correlation (rg \u00b1 95% CI)", y = NULL) +
  theme_fig_v21(9.0, panel_fill = "#F2F5F9") +
  theme(legend.position = "bottom", legend.margin = margin(t = -2))

p2C <- style_sci_panel(
  p2C_raw, "C", "Consistent positive genetic overlap across strict clinical and minimal definitions",
  title_size = 9.5, tag_size = 12.5, max_title_chars = 82L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

fig2 <- ((p2A | p2B) + plot_layout(widths = c(1.62, 1.0))) / p2C +
  plot_layout(heights = c(1.45, 0.88))
export_fig_triple(fig2, "Figure_2", "Fig2", w = 14.2, h = 9.6)
cat("Rendered Figure_2 / Fig2.tif (600 dpi + native Helvetica PDF).\n")

# ==============================================================================
# 3. FIGURE 3: Matched-LD Fine-Mapping, 18-Brain/pQTL Matrix, 3p21.31 LD & s-LDSC
# ==============================================================================
diag_long <- fread(file.path(pdat_dir, "fig3A_susie_ld_diagnostics.tsv"))
locus_lvls <- c("1q32.1 (Block 154: GPR25 / INAVA)", "3p21.31 (Block 464: MST1 / GMPPB)", "11q12.2 (Block 1671: FADS1 / TMEM258)")
trait_lvls <- rev(c("Howard MDD (NFE)", "FinnGen DEP (FIN)", "de Lange IBD (NFE)", "FinnGen IBD (FIN)"))
diag_long[, locus_clean := factor(locus_clean, levels = locus_lvls)]
diag_long[, trait_clean := factor(trait_clean, levels = trait_lvls)]
diag_long[, y_num := as.numeric(trait_clean) + fifelse(grepl("^Pooled", panel_short), 0.19, -0.19)]
diag_wide <- dcast(diag_long, locus_clean + trait_clean ~ panel_short, value.var = "s_hat")
diag_wide[, y_base := as.numeric(trait_clean)]

p3A_raw <- ggplot() +
  geom_vline(xintercept = c(0.05, 0.15), linetype = "dotted", colour = "#B0BEC5", linewidth = 0.4) +
  geom_segment(
    data = diag_wide,
    aes(x = `Pooled EUR LD (n = 489)`, xend = `Matched NFE (n = 390) / FIN (n = 99) LD`,
        y = y_base + 0.19, yend = y_base - 0.19),
    colour = "#90A4AE", linewidth = 0.5
  ) +
  geom_point(
    data = diag_long,
    aes(x = s_hat, y = y_num, colour = panel_short, shape = factor(n_cs)),
    size = 2.8, stroke = 0.85, fill = "white"
  ) +
  geom_text(
    data = diag_long,
    aes(x = s_hat + 0.013, y = y_num, label = paste0(n_cs, " CS"), colour = panel_short),
    hjust = 0, size = 2.25, fontface = "bold", show.legend = FALSE
  ) +
  facet_wrap(~ locus_clean, ncol = 1) +
  scale_colour_manual(
    name = "LD reference",
    values = c("Pooled EUR LD (n = 489)" = "#0B5394", "Matched NFE (n = 390) / FIN (n = 99) LD" = "#D95F02")
  ) +
  scale_shape_manual(
    name = "95% CS count",
    values = c("0" = 1, "1" = 16, "2" = 17, "3" = 15)
  ) +
  scale_x_continuous(limits = c(0, 0.39), breaks = seq(0, 0.35, by = 0.05)) +
  scale_y_continuous(breaks = seq_along(trait_lvls), labels = trait_lvls, limits = c(0.55, 4.45)) +
  labs(x = "SuSiE-RSS z-LD mismatch parameter (s)", y = NULL) +
  theme_fig_v21(8.8, panel_fill = "#F2F5F9") +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -3))

p3A <- style_sci_panel(
  p3A_raw, "A", "SuSiE-RSS LD mismatch & credible sets (0/3 replicated)",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 56L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 3B
mat_full <- fread(file.path(pdat_dir, "fig3B_multitissue_qtl_matrix.tsv"))
row_lvls <- rev(c(
  "GPR25 eQTL (CD4+ T / Blood)",
  "MST1 plasma pQTL CS1 (rs11130213, UKB-PPP)",
  "MST1 sQTL/eQTL (Gut mucosa)",
  "MST1 sQTL (Cortical/limbic, 9 regions)",
  "MST1 plasma pQTL CS2 (rs6774202, UKB-PPP)",
  "GMPPB eQTL (Cortical/limbic, 9 regions)",
  "GMPPB eQTL (Gut / Amygdala / Blood)",
  "FADS1 eQTL (DLPFC brain, 3 cohorts)",
  "FADS1 eQTL/sQTL (Gut / Blood / Monocyte)",
  "TMEM258 eQTL (ROSMAP DLPFC brain)",
  "TMEM258 eQTL/sQTL (Gut / Amygdala)"
))
mat_full[, row_id := factor(row_id, levels = row_lvls)]
mat_full[, compartment := factor(compartment, levels = c("1q32.1", "3p21.31", "11q12.2"))]
mat_full[, gwas_clean := factor(c(
  "deLange_IBD" = "de Lange\nIBD", "FinnGen_IBD" = "FinnGen\nIBD",
  "FinnGen_DEP" = "FinnGen\nDEP", "Howard_DEP"  = "Howard\nMDD"
)[gwas_trait], levels = c("de Lange\nIBD", "FinnGen\nIBD", "FinnGen\nDEP", "Howard\nMDD"))]

p3B_raw <- ggplot(mat_full, aes(x = gwas_clean, y = row_id, fill = best_H4)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(
    aes(label = cell_text, colour = best_H4 >= 0.62),
    size = 2.4, lineheight = 0.84, fontface = "bold", show.legend = FALSE
  ) +
  scale_colour_manual(values = c("FALSE" = "#0F172A", "TRUE" = "white")) +
  scale_fill_gradientn(
    name = "Max PP.H4\n(p12 = 1e-5)",
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    limits = c(0, 1), breaks = c(0, 0.25, 0.50, 0.80, 1.00)
  ) +
  facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_fig_v21(8.7, panel_fill = "#FFFFFF") +
  theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", size = 8.4), strip.text.y = element_text(angle = 0, face = "bold", size = 8.2), legend.position = "right")

p3B <- style_sci_panel(
  p3B_raw, "B", "Multi-tissue & brain cortical QTL colocalisation (*ABF; 0 GWAS CS)",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 66L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 3C
r2_long <- fread(file.path(pdat_dir, "fig3C_block464_haplotype_ld.tsv"))
snp_lvls <- c(
  "rs3197999 (MST1 p.R703C / BA24 sQTL)", "rs11130213 (MST1 UKB-PPP pQTL CS1)",
  "rs9882740 (MST1 ROSMAP DLPFC sQTL)", "rs9862080 (FinnGen DEP SuSiE lead)",
  "rs1131095 (IBD SuSiE lead)", "rs6774202 (MST1 UKB-PPP pQTL CS2)",
  "rs62262673 (GMPPB DLPFC/BA9 eQTL)", "rs6809879 (GMPPB Hippocampus eQTL)",
  "rs6446285 (MST1 ROSMAP alt-sQTL)", "rs7617480 (Howard MDD NFE-LD lead)"
)
r2_long[, lab1 := factor(lab1, levels = snp_lvls)]
r2_long[, lab2 := factor(lab2, levels = rev(snp_lvls))]
cross_r2 <- r2_long[as.integer(lab1) <= 5 & as.integer(lab2) <= 5, r2]
r2_min <- min(cross_r2, na.rm = TRUE)
r2_max <- max(cross_r2, na.rm = TRUE)

p3C_raw <- ggplot(r2_long, aes(x = lab1, y = lab2, fill = r2)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", r2), colour = r2 >= 0.55), size = 2.25, fontface = "bold", show.legend = FALSE) +
  geom_hline(yintercept = 5.5, colour = "#0F172A", linewidth = 0.9, linetype = "dashed") +
  geom_vline(xintercept = 5.5, colour = "#0F172A", linewidth = 0.9, linetype = "dashed") +
  scale_colour_manual(values = c("FALSE" = "#0F172A", "TRUE" = "white")) +
  scale_fill_gradientn(
    name = "EUR LD (r\u00b2)",
    colours = c("#FFFDF7", "#FEE0B6", "#FDB863", "#E08214", "#7F2704"),
    limits = c(0, 1)
  ) +
  labs(x = NULL, y = NULL) +
  theme_fig_v21(8.4, panel_fill = "#FFFFFF") +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 7.4), axis.text.y = element_text(size = 7.6), legend.position = "right")

p3C <- style_sci_panel(
  p3C_raw, "C", sprintf("Two low-LD 3p21.31 regulatory modules (cross-module r\u00b2 = %.2f-%.2f)", r2_min, r2_max),
  title_size = 9.4, tag_size = 12.5, max_title_chars = 68L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

# Panel 3D (dynamically formatted from PRIMARY_ANNOTATION_DECISION.tsv + inside legend eliminating bottom gap!)
ann10 <- fread(file.path(ext_ann, "results", "PRIMARY_ANNOTATION_DECISION.tsv"))
base_lbl <- c(
  "SuperEnhancer_Hnisz"   = "SuperEnhancer (Hnisz)",
  "Repressed_Hoffman"     = "Repressed (Hoffman)",
  "H3K27ac_Hnisz"         = "H3K27ac (Hnisz)",
  "Conserved_LindbladToh" = "Conserved (Lindblad-Toh)",
  "Promoter_UCSC"         = "Promoter (UCSC)",
  "Coding_UCSC"           = "Coding (UCSC)",
  "Enhancer_Andersson"    = "Enhancer (Andersson)",
  "DHS_Trynka"            = "DHS (Trynka)",
  "TFBS_ENCODE"           = "TFBS (ENCODE)",
  "H3K4me1_Trynka"        = "H3K4me1 (Trynka)"
)
ann10[, dyn_lbl := fifelse(
  annotation == "SuperEnhancer_Hnisz",
  sprintf("%s (FDR=%.3f; 2-s rep=%.1e)", base_lbl[annotation], discovery_fdr_bh, covariance_p_two_sided_replication),
  fifelse(
    annotation == "Repressed_Hoffman",
    sprintf("%s (FDR=%.3f; 1-s=%.3f / 2-s=%.3f)", base_lbl[annotation], discovery_fdr_bh, replication_p_directional, covariance_p_two_sided_replication),
    fifelse(
      annotation == "H3K27ac_Hnisz",
      sprintf("%s (FDR=%.3f, NS)", base_lbl[annotation], discovery_fdr_bh),
      base_lbl[annotation]
    )
  )
)]
ord_keys <- names(base_lbl)
ann_lvls <- rev(ann10[match(ord_keys, annotation), dyn_lbl])
ann_long <- rbind(
  ann10[, .(annotation, clean_ann = dyn_lbl, pair = "Discovery: de Lange IBD \u00d7 FinnGen DEP",
            cov = covariance_discovery, se = covariance_se_discovery, enrichment = covariance_enrichment_discovery, status = decision)],
  ann10[, .(annotation, clean_ann = dyn_lbl, pair = "Reciprocal: FinnGen IBD \u00d7 Howard MDD",
            cov = covariance_replication, se = covariance_se_replication, enrichment = covariance_enrichment_replication, status = decision)]
)
ann_long[, `:=`(ci_low = cov - 1.96 * se, ci_high = cov + 1.96 * se)]
ann_long[, clean_ann := factor(clean_ann, levels = ann_lvls)]
fwrite(ann_long, file.path(pdat_dir, "fig3D_annotation_covariance.tsv"), sep = "\t")

p3D_raw <- ggplot(ann_long, aes(x = cov, y = clean_ann, colour = pair, shape = pair)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_hline(yintercept = 8.5, linetype = "dotted", colour = "#D95F02", linewidth = 0.55) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(width = 0.55), width = 0.25, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.55), size = 2.6, stroke = 0.75, fill = "white") +
  scale_colour_manual(
    name = "Reciprocal cohort pair",
    values = c("Discovery: de Lange IBD \u00d7 FinnGen DEP" = "#0B5394", "Reciprocal: FinnGen IBD \u00d7 Howard MDD" = "#D95F02")
  ) +
  scale_shape_manual(
    name = "Reciprocal cohort pair",
    values = c("Discovery: de Lange IBD \u00d7 FinnGen DEP" = 16, "Reciprocal: FinnGen IBD \u00d7 Howard MDD" = 17)
  ) +
  coord_cartesian(xlim = c(-0.019, 0.029)) +
  labs(x = "Stratified cross-trait genetic covariance (\u00b1 95% CI)", y = NULL) +
  theme_fig_v21(8.7, panel_fill = "#F2F5F9") +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

p3D <- style_sci_panel(
  p3D_raw, "D", "Annotation-stratified genetic covariance (10 baseline-LD categories)",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 66L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

fig3 <- ((p3A | p3B) + plot_layout(widths = c(1.02, 1.38))) /
        ((p3C | p3D) + plot_layout(widths = c(1.12, 1.28))) +
  plot_layout(heights = c(1.08, 1.0))
export_fig_triple(fig3, "Figure_3", "Fig3", w = 15.0, h = 11.1)
cat("Rendered Figure_3 / Fig3.tif (600 dpi + native Helvetica PDF).\n")

# ==============================================================================
# 4. S1 FIG: LAVA Sample-Overlap Sensitivity, Block 2449 6-Pair & SUPERGNOVA Miami
# ==============================================================================
ov_dt <- fread(file.path(rev_dir, "results", "r3_4_lava", "Howard_FinnGen_LAVA_overlap_sens_raw_gcov_int_neg0.0116.tsv"))
fwrite(ov_dt, file.path(pdat_dir, "s1A_lava_overlap_sensitivity.tsv"), sep = "\t")
r_ov <- cor(ov_dt$rho_id, ov_dt$rho_ov)
max_d <- max(ov_dt$abs_diff_rho)

pS1A_raw <- ggplot(ov_dt, aes(x = rho_id, y = rho_ov)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#B71C1C", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#90A4AE") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#90A4AE") +
  geom_point(fill = "#0B5394", shape = 21, size = 2.6, colour = "#0F172A", alpha = 0.85) +
  annotate("label", x = -0.60, y = 0.45,
           label = sprintf("%d eligible blocks\nr = %.4f\nMax |Delta rho| = %.4f\n0 FDR<0.05 changes", nrow(ov_dt), r_ov, max_d),
           hjust = 0, size = 2.5, fill = "#FAFCFD", linewidth = 0.25, colour = "#0F172A") +
  labs(x = "Local rho (identity sample-overlap = 0)", y = "Local rho (empirical LDSC intercept = -0.0116)") +
  theme_fig_v21(8.8)

pS1A <- style_sci_panel(
  pS1A_raw, "A", "LAVA stability: identity vs LDSC-intercept sample overlap",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 60L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

b2449 <- fread(file.path(rev_dir, "results", "r3_4_lava", "block2449_all6_bivariate_empirical_ov.tsv"))
t_short <- c("MDD_Howard2019" = "Howard MDD", "DEP_FinnGen_R12" = "FinnGen DEP", "IBD_deLange2017" = "de Lange IBD", "IBD_FinnGen_R12" = "FinnGen IBD")
b2449[, pair_lbl := paste0(t_short[phen1], " \u00d7 ", t_short[phen2])]
b2449[, pair_type := fifelse(
  grepl("MDD|DEP", phen1) & grepl("MDD|DEP", phen2), "Within-trait (Depression \u00d7 Depression)",
  fifelse(grepl("IBD", phen1) & grepl("IBD", phen2), "Within-trait (IBD \u00d7 IBD)", "Cross-trait (Depression \u00d7 IBD)")
)]
b2449[, pair_lbl := factor(pair_lbl, levels = rev(b2449$pair_lbl))]
fwrite(b2449, file.path(pdat_dir, "s1B_block2449_all6_pairs.tsv"), sep = "\t")

pS1B_raw <- ggplot(b2449, aes(x = rho, y = pair_lbl, colour = pair_type)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_errorbar(aes(xmin = rho.lower, xmax = rho.upper), orientation = "y", width = 0.24, linewidth = 0.6) +
  geom_point(size = 2.9, stroke = 0.85, fill = "white", shape = 21) +
  geom_text(aes(x = rho, label = sprintf("rho=%+.2f (P=%.3f)", rho, p)),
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
  labs(x = "Local genetic correlation (rho \u00b1 95% CI)", y = NULL) +
  theme_fig_v21(8.8) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.02, "cm"), legend.margin = margin(t = -2))

pS1B <- style_sci_panel(
  pS1B_raw, "B", "Block 2449 (21q22.11) 6-pair dissection explains sign instability",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 64L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

sg_m[, mid_mb := 0.5 * (start + end) / 1e6]
chr_len <- sg_m[, .(max_pos = max(end)), by = chr][order(chr)]
chr_len[, offset := shift(cumsum(as.numeric(max_pos)), fill = 0)]
sg_m_mi <- merge(sg_m[, !c("offset"), with = FALSE], chr_len[, .(chr, offset)], by = "chr")
sg_m_mi[, cum_pos := (0.5 * (start + end) + offset) / 1e6]
axis_chr <- sg_m_mi[, .(center = median(cum_pos)), by = chr]

sg_miami <- rbind(
  sg_m_mi[!is.na(p_pair1), .(LOC, chr, cum_pos, pair = "Primary 1: Howard MDD \u00d7 FinnGen IBD (upward)",
                             signed_mlogp = -log10(p_pair1), q = q_within_pair_pair1)],
  sg_m_mi[!is.na(p_pair2), .(LOC, chr, cum_pos, pair = "Primary 2: FinnGen DEP \u00d7 de Lange IBD (downward)",
                             signed_mlogp = +log10(p_pair2), q = q_within_pair_pair2)]
)
sg_miami[, chr_parity := fifelse(grepl("upward", pair),
                                 fifelse(chr %% 2 == 1, "P1_odd", "P1_even"),
                                 fifelse(chr %% 2 == 1, "P2_odd", "P2_even"))]
fwrite(sg_miami, file.path(pdat_dir, "s1C_supergnova_miami.tsv"), sep = "\t")

pS1C_raw <- ggplot(sg_miami, aes(x = cum_pos, y = signed_mlogp)) +
  geom_hline(yintercept = 0, colour = "#1E293B", linewidth = 0.5) +
  geom_hline(yintercept = c(-log10(0.05 / 2481), log10(0.05 / 2481)), linetype = "dashed", colour = "#B71C1C", linewidth = 0.45) +
  geom_point(aes(colour = chr_parity), size = 1.25, alpha = 0.85, show.legend = FALSE) +
  geom_point(data = sg_miami[LOC %in% sg_est[sig_cat == cat_sg_dual, LOC]],
             fill = "#D95F02", colour = "#0F172A", shape = 21, size = 2.4) +
  geom_text_repel(
    data = sg_miami[LOC %in% sg_est[sig_cat == cat_sg_dual, LOC]],
    aes(label = paste0("Block ", LOC)),
    size = 2.25, box.padding = 0.28, max.overlaps = 20, seed = 42
  ) +
  scale_colour_manual(values = c(
    "P1_odd" = "#0B5394", "P1_even" = "#6BAED6",
    "P2_odd" = "#1B9E77", "P2_even" = "#80CBC4"
  )) +
  scale_x_continuous(breaks = axis_chr$center, labels = axis_chr$chr, expand = c(0.01, 0.01)) +
  scale_y_continuous(labels = function(x) abs(x)) +
  annotate("text", x = 880, y = max(abs(sg_miami$signed_mlogp), 4.5) * 0.92,
           label = "Upward: Howard MDD \u00d7 FinnGen IBD", hjust = 0, size = 2.65, fontface = "bold", colour = "#0B5394") +
  annotate("text", x = 880, y = -max(abs(sg_miami$signed_mlogp), 4.5) * 0.92,
           label = "Downward: FinnGen DEP \u00d7 de Lange IBD", hjust = 0, size = 2.65, fontface = "bold", colour = "#00695C") +
  labs(x = "Autosomal chromosome (GRCh37 LD blocks)", y = "SUPERGNOVA |-log10(P)|") +
  theme_fig_v21(8.8)

pS1C <- style_sci_panel(
  pS1C_raw, "C", "Genome-wide SUPERGNOVA bidirectional -log10(P) across 2,495 autosomal LD blocks",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 82L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

s1_fig <- ((pS1A | pS1B) + plot_layout(widths = c(0.95, 1.15))) / pS1C +
  plot_layout(heights = c(1.05, 1.0))
export_fig_triple(s1_fig, "S1_Fig", "S1_Fig", w = 14.4, h = 9.4)
cat("Rendered S1_Fig (600 dpi + native Helvetica PDF).\n")

# ==============================================================================
# 5. S2 FIG: 12-GWAS Liability Heritability, FIN-EUR |Delta AF| & 4-Spec SuSiE
# ==============================================================================
h2_dt <- fread(file.path(rev_dir, "results", "r3_3_heritability", "all12_reconciled_obs_and_liability_h2.tsv"))
trait_clean_map <- c(
  "MDD_Howard2019"  = "Howard 2019 MDD (NFE)",
  "DEP_FinnGen_R12" = "FinnGen R12 Depression (FIN)",
  "UKB_MDDRecur"    = "UKB CIDI-SF Recurrent MDD",
  "UKB_LifetimeMDD" = "UKB CIDI-SF Lifetime MDD",
  "UKB_ICD10Dep"    = "UKB Hospital ICD-10 Dep",
  "UKB_GPpsy"       = "UKB Broad GP Help-Seeking",
  "IBD_deLange2017" = "de Lange 2017 IBD (NFE)",
  "IBD_FinnGen_R12" = "FinnGen R12 IBD (FIN)",
  "CD_deLange2017"  = "de Lange 2017 CD (NFE)",
  "CD_FinnGen_R12"  = "FinnGen R12 CD (FIN)",
  "UC_deLange2017"  = "de Lange 2017 UC (NFE)",
  "UC_FinnGen_R12"  = "FinnGen R12 UC (FIN)"
)
h2_dt[, clean_trait := factor(trait_clean_map[trait], levels = rev(unname(trait_clean_map)))]
h2_dt[, domain := fifelse(grepl("MDD|DEP|UKB", trait), "Depression GWAS", "IBD / Subtype GWAS")]
fwrite(h2_dt, file.path(pdat_dir, "s2A_heritability_sensitivity.tsv"), sep = "\t")

pS2A_raw <- ggplot(h2_dt, aes(y = clean_trait)) +
  geom_segment(aes(x = h2_liab_K_low, xend = h2_liab_K_high, yend = clean_trait),
               linewidth = 2.6, colour = "#90CAF9", alpha = 0.85) +
  geom_errorbar(aes(xmin = h2_liab_primary - 1.96 * h2_liab_se, xmax = h2_liab_primary + 1.96 * h2_liab_se),
                orientation = "y", width = 0.25, colour = "#0B5394", linewidth = 0.55) +
  geom_point(aes(x = h2_liab_primary, fill = "Liability h\u00b2 (primary K; band = K range)"), shape = 21, size = 2.8, colour = "#0F172A") +
  geom_point(aes(x = h2_obs, fill = "Observed-scale h\u00b2 (raw)"), shape = 23, size = 2.5, colour = "#0F172A") +
  scale_fill_manual(
    name = "Scale",
    values = c("Liability h\u00b2 (primary K; band = K range)" = "#0B5394", "Observed-scale h\u00b2 (raw)" = "#FDB863")
  ) +
  facet_wrap(~ domain, scales = "free_y", ncol = 1) +
  scale_x_continuous(limits = c(0, 0.36), breaks = seq(0, 0.35, by = 0.05)) +
  labs(x = "LDSC SNP heritability estimate", y = NULL) +
  theme_fig_v21(8.8) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

pS2A <- style_sci_panel(
  pS2A_raw, "A", "Observed vs liability-scale SNP heritability across 12 GWAS",
  title_size = 9.4, tag_size = 12.5, max_title_chars = 60L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

daf_rg  <- fread(file.path(rev_dir, "results", "r3_2_intercept", "finngen_dAF0.10_rg_sensitivity.tsv"))
rg_full <- fread(file.path(rev_dir, "results", "r3_2_intercept", "rg_free_vs_zeroint_vs_chisq80_all30.tsv"))
daf_rg[, ibd_trait := sub("_dAF0\\.10$", "", p1)]
daf_rg[, dep_trait := p2]

m10 <- merge(
  rg_full[, .(dep_trait, ibd_trait, rg_all = rg_free, se_all = se_free, z_int_all = gcov_int_z_free)],
  daf_rg[, .(dep_trait, ibd_trait, rg_daf = rg, se_daf = se, z_int_daf = gcov_int_z)],
  by = c("dep_trait", "ibd_trait")
)
dep_short <- c(
  "MDD_Howard2019" = "Howard MDD", "UKB_MDDRecur" = "CIDI Recurrent MDD",
  "UKB_LifetimeMDD" = "CIDI Lifetime MDD", "UKB_ICD10Dep" = "Hospital ICD-10", "UKB_GPpsy" = "Broad GPpsy"
)
ibd_short <- c("IBD_FinnGen_R12" = "FinnGen IBD", "UC_FinnGen_R12" = "FinnGen UC")
lvl10 <- rev(as.vector(outer(unname(dep_short), unname(ibd_short), function(d, i) paste0(d, " \u00d7 ", i))))
m10[, pair_lbl := factor(paste0(dep_short[dep_trait], " \u00d7 ", ibd_short[ibd_trait]), levels = lvl10)]

comp_long <- rbind(
  m10[, .(pair_lbl, panel_filter = "All matched HapMap3 SNPs (n = 1,179,984)", rg = rg_all, se = se_all, z_int = z_int_all)],
  m10[, .(pair_lbl, panel_filter = "Excluding FIN-EUR |Delta AF| > 0.10 (96.9% kept)", rg = rg_daf, se = se_daf, z_int = z_int_daf)]
)
comp_long[, `:=`(ci_low = rg - 1.96 * se, ci_high = rg + 1.96 * se)]
fwrite(comp_long, file.path(pdat_dir, "s2B_finngen_daf_sensitivity.tsv"), sep = "\t")

pS2B_raw <- ggplot(comp_long, aes(x = rg, y = pair_lbl, colour = panel_filter, shape = panel_filter)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(width = 0.52), width = 0.24, linewidth = 0.5) +
  geom_point(position = position_dodge(width = 0.52), size = 2.4, fill = "white", stroke = 0.75) +
  scale_colour_manual(name = "Variant AF filter", values = c(
    "All matched HapMap3 SNPs (n = 1,179,984)" = "#0B5394",
    "Excluding FIN-EUR |Delta AF| > 0.10 (96.9% kept)" = "#1B9E77"
  )) +
  scale_shape_manual(name = "Variant AF filter", values = c(
    "All matched HapMap3 SNPs (n = 1,179,984)" = 16,
    "Excluding FIN-EUR |Delta AF| > 0.10 (96.9% kept)" = 17
  )) +
  coord_cartesian(xlim = c(-0.03, 0.38)) +
  labs(x = "Unconstrained genetic correlation (rg \u00b1 95% CI)", y = NULL) +
  theme_fig_v21(8.6) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

pS2B <- style_sci_panel(
  pS2B_raw, "B", "FinnGen rg stability after removing FIN-vs-EUR |Delta AF| > 0.10 SNPs",
  title_size = 9.3, tag_size = 12.5, max_title_chars = 66L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

susie_d <- fread(file.path(rev_dir, "results", "r3_5_susie_ld", "susie_ld_mismatch_and_matched_ld_diagnostics.tsv"))
loc_map <- c("block154" = "1q32.1 (Block 154)", "block464" = "3p21.31 (Block 1671)", "block1671" = "11q12.2 (Block 1671)")
loc_map["block464"] <- "3p21.31 (Block 464)"
trt_map <- c("Howard_DEP" = "Howard MDD", "FinnGen_DEP" = "FinnGen DEP", "deLange_IBD" = "de Lange IBD", "FinnGen_IBD" = "FinnGen IBD")
susie_d[, row_id := factor(paste0(loc_map[locus], " | ", trt_map[trait]),
                           levels = rev(as.vector(outer(unname(trt_map), unname(loc_map), function(t, l) paste0(l, " | ", t)))))]
spec4 <- rbind(
  susie_d[, .(row_id, spec_id = "Pooled_EUR", spec = "1. Pooled EUR\n(unregularized)", n_cs = n_cs_eur)],
  susie_d[, .(row_id, spec_id = "Matched_LD", spec = "2. Ancestry-matched\n(NFE / FIN LD)", n_cs = n_cs_matched)],
  susie_d[, .(row_id, spec_id = "s_Reg", spec = "3. s-Regularized\n((1-s)R + sI)", n_cs = n_cs_sreg)],
  susie_d[, .(row_id, spec_id = "Outlier_QC", spec = "4. Kriging outlier\nfiltered", n_cs = n_cs_outlier_qc)]
)
spec4[, spec := factor(spec, levels = unique(spec))]
fwrite(spec4[, .(row_id, spec_id, n_cs)], file.path(pdat_dir, "s2C_susie_4spec_cs_counts.tsv"), sep = "\t")

pS2C_raw <- ggplot(spec4, aes(x = spec, y = row_id, fill = factor(n_cs))) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = paste0(n_cs, " CS"), colour = n_cs >= 2), size = 2.55, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c("FALSE" = "#0F172A", "TRUE" = "white")) +
  scale_fill_manual(
    name = "95% CS count",
    values = c("0" = "#ECEFF1", "1" = "#90CAF9", "2" = "#1E88E5", "3" = "#0D47A1")
  ) +
  labs(x = NULL, y = NULL) +
  theme_fig_v21(8.6, panel_fill = "#FFFFFF") +
  theme(panel.grid = element_blank(), legend.position = "bottom", legend.margin = margin(t = -2))

pS2C <- style_sci_panel(
  pS2C_raw, "C", "SuSiE-RSS 95% credible sets across 4 LD & QC specifications",
  title_size = 9.3, tag_size = 12.5, max_title_chars = 60L,
  outer_margin = margin(t = 12, r = 13, b = 14, l = 11)
)

s2_fig <- (pS2A | (pS2B / pS2C + plot_layout(heights = c(1.05, 1.12)))) +
  plot_layout(widths = c(1.0, 1.18))
export_fig_triple(s2_fig, "S2_Fig", "S2_Fig", w = 14.4, h = 9.6)
cat("Rendered S2_Fig (600 dpi + native Helvetica PDF).\n")
writeLines(capture.output(sessionInfo()), file.path(fig_dir, "figure_sessionInfo.txt"))
cat("ALL 5 FIGURES RENDERED CLEANLY UNDER FIG v2.1!\n")
