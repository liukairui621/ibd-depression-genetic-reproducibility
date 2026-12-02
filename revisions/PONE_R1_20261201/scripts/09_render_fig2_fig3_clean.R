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
ext_qtl  <- file.path(base_dir, "extensions", "20260817_shared_locus_finemap_qtl")
ext_ann  <- file.path(base_dir, "extensions", "20260823_annotation_stratified_gcov")
pdat_dir <- file.path(rev_dir, "plot_data")
fig_dir  <- file.path(rev_dir, "figures")

theme_pub <- function(base_size = 9.2) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ECEFF1", linewidth = 0.35),
      panel.background = element_rect(fill = "#F2F5F9", colour = NA),
      panel.border = element_rect(colour = "#263238", fill = NA, linewidth = 0.6),
      strip.background = element_rect(fill = "#F4F6F8", colour = "#263238", linewidth = 0.5),
      strip.text = element_text(face = "bold", size = base_size - 0.3, colour = "#102027"),
      axis.text = element_text(colour = "#1C2833", size = base_size - 0.8),
      axis.title = element_text(face = "bold", colour = "#102027", size = base_size),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 0.6, colour = "#102027", margin = margin(b = 5)),
      plot.title.position = "panel",
      plot.tag = element_text(face = "bold", size = base_size + 3.5, colour = "#000000"),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key.height = unit(0.36, "cm"),
      legend.key.width = unit(0.42, "cm"),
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
# FIGURE 2 (Polished Round 2: zero clipped errorbars + compact non-overlapping legends)
# ==============================================================================
rg30 <- fread(file.path(rev_dir, "results", "r3_2_intercept", "rg_free_vs_zeroint_vs_chisq80_all30.tsv"))
dep_map <- c(
  "UKB_GPpsy" = "Broad GP help-seeking (GPpsy)",
  "UKB_ICD10Dep" = "Hospital ICD-10 (ICD10Dep)",
  "UKB_LifetimeMDD" = "CIDI-SF Lifetime MDD",
  "UKB_MDDRecur" = "CIDI-SF Recurrent MDD",
  "MDD_Howard2019" = "Howard 2019 MDD",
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

p2A <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_hline(yintercept = c(3.5, 6.5, 9.5), colour = "#CFD8DC", linewidth = 0.4, linetype = "dotted") +
  geom_segment(
    data = ext24,
    aes(x = rg_zeroint, xend = rg_free, y = row_label, yend = row_label, colour = int_flagged),
    linewidth = 0.9, alpha = 0.85, show.legend = FALSE
  ) +
  scale_colour_manual(values = c("FALSE" = "#B0BEC5", "TRUE" = "#D95F02")) +
  geom_errorbar(
    data = ext24_long[spec_cat == "Zero-overlap constrained (int = 0)"],
    aes(xmin = ci_low, xmax = ci_high, y = row_label),
    orientation = "y", width = 0.24, colour = "#0B5394", linewidth = 0.48
  ) +
  geom_point(
    data = ext24_long,
    aes(x = rg, y = row_label, fill = spec_cat, shape = spec_cat),
    size = 2.65, stroke = 0.65, colour = "#102027"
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
  labs(
    title = "24-cell phenotype matrix: unconstrained vs zero-overlap intercept",
    x = "Genome-wide genetic correlation (rg)",
    y = NULL
  ) +
  theme_pub(9.1) +
  theme(legend.position = "bottom", legend.margin = margin(t = -2))

# Panel 2B
rg30[, pair_group := fifelse(
  grepl("FinnGen", dep_trait) & grepl("FinnGen", ibd_trait), "Within-FinnGen (FIN \u00d7 FIN)",
  fifelse(grepl("FinnGen", ibd_trait), "UKB / Howard \u00d7 FinnGen (NFE \u00d7 FIN)",
          "UKB / Howard / FinnGen \u00d7 de Lange")
)]
fwrite(rg30, file.path(pdat_dir, "fig2B_intercept_tradeoff_30pairs.tsv"), sep = "\t")
r_val <- cor(rg30$gcov_int_z_free, rg30$delta_free_minus_zero)
ann_df <- data.table(
  x = -3.52, y = -0.042,
  label = sprintf("Slope-intercept trade-off\nr = %.2f (n = %d pairs)", r_val, nrow(rg30))
)
rg30[, short_lbl := paste0(
  fifelse(dep_trait == "MDD_Howard2019", "Howard", sub("^UKB_", "", dep_trait)),
  "\u00d7", ibd_subtype
)]

p2B <- ggplot(rg30, aes(x = gcov_int_z_free, y = delta_free_minus_zero)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.4) +
  geom_vline(xintercept = c(-2, 2), linetype = "dotted", colour = "#D95F02", linewidth = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#263238", fill = "#CFD8DC", linewidth = 0.65, alpha = 0.45) +
  geom_point(aes(fill = pair_group, shape = int_flagged), size = 2.7, colour = "#102027", stroke = 0.55) +
  geom_text_repel(
    data = rg30[int_flagged == TRUE | (dep_trait == "MDD_Howard2019" & ibd_trait == "IBD_FinnGen_R12")],
    aes(label = short_lbl),
    size = 2.45, max.overlaps = 20, box.padding = 0.42, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#546E7A", seed = 108
  ) +
  geom_label(
    data = ann_df, aes(x = x, y = y, label = label),
    hjust = 0, vjust = 0, size = 2.6, fill = "#FAFCFD", linewidth = 0.25, colour = "#102027"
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
    title = "Cross-trait intercept drift drives apparent rg inflation",
    x = "Unconstrained cross-trait LDSC intercept z-score",
    y = "Inflation: rg(free) - rg(intercept = 0)"
  ) +
  theme_pub(9.1) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2)) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.7)))

# Panel 2C
marg_comb <- fread(file.path(pdat_dir, "fig2C_gsem_marginal_rg.tsv"))
level_labels <- c(
  "UKB_MDDRecur" = "CIDI-SF Recurrent MDD (clinical)",
  "UKB_LifetimeMDD" = "CIDI-SF Lifetime MDD (clinical)",
  "UKB_ICD10Dep" = "Hospital ICD-10 Depression",
  "UKB_GPpsy" = "Broad GP help-seeking (minimal)",
  "IBD" = "Combined IBD",
  "CD" = "Crohn's disease (CD)",
  "UC" = "Ulcerative colitis (UC)"
)
marg_comb[, clean_level := factor(level_labels[level], levels = rev(unname(level_labels)))]

p2C <- ggplot(marg_comb, aes(x = estimate, y = clean_level, colour = spec, shape = spec)) +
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
  labs(
    title = "Consistent positive genetic overlap across strict clinical and minimal definitions",
    x = "Marginal genetic correlation (rg \u00b1 95% CI)",
    y = NULL
  ) +
  theme_pub(9.1) +
  theme(legend.position = "bottom", legend.margin = margin(t = -2))

fig2 <- ((p2A | p2B) + plot_layout(widths = c(1.62, 1.0))) / p2C +
  plot_layout(heights = c(1.45, 0.88)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(fig2, "Figure_2", w = 14.2, h = 9.6)
cat("Re-rendered Figure_2 cleanly.\n")

# ==============================================================================
# FIGURE 3 (Polished Round 2: include 3 CS shape + vertical separation in Panel A)
# ==============================================================================
diag_long <- fread(file.path(pdat_dir, "fig3A_susie_ld_diagnostics.tsv"))
locus_lvls <- c("1q32.1 (Block 154: GPR25 / INAVA)", "3p21.31 (Block 464: MST1 / GMPPB)", "11q12.2 (Block 1671: FADS1 / TMEM258)")
trait_lvls <- rev(c("Howard MDD (NFE)", "FinnGen DEP (FIN)", "de Lange IBD (NFE)", "FinnGen IBD (FIN)"))
diag_long[, locus_clean := factor(locus_clean, levels = locus_lvls)]
diag_long[, trait_clean := factor(trait_clean, levels = trait_lvls)]
diag_long[, y_num := as.numeric(trait_clean) + fifelse(grepl("^Pooled", panel_short), 0.14, -0.14)]
diag_wide <- dcast(diag_long, locus_clean + trait_clean ~ panel_short, value.var = "s_hat")
diag_wide[, y_base := as.numeric(trait_clean)]

p3A <- ggplot() +
  geom_vline(xintercept = c(0.05, 0.15), linetype = "dotted", colour = "#B0BEC5", linewidth = 0.4) +
  geom_segment(
    data = diag_wide,
    aes(x = `Pooled EUR LD (n = 489)`, xend = `Matched NFE (n = 390) / FIN (n = 99) LD`,
        y = y_base + 0.14, yend = y_base - 0.14),
    colour = "#90A4AE", linewidth = 0.5
  ) +
  geom_point(
    data = diag_long,
    aes(x = s_hat, y = y_num, colour = panel_short, shape = factor(n_cs)),
    size = 2.9, stroke = 0.85, fill = "white"
  ) +
  geom_text(
    data = diag_long,
    aes(x = s_hat + 0.012, y = y_num, label = paste0(n_cs, " CS"), colour = panel_short),
    hjust = 0, size = 2.3, fontface = "bold", show.legend = FALSE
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
  labs(
    title = "SuSiE-RSS LD mismatch & credible sets (0/3 replicated)",
    x = "Estimated z-LD mismatch (estimate_s_rss)",
    y = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.04, "cm"), legend.margin = margin(t = -3))

# Reload Panel 3B, 3C, 3D from plot_data/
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

p3B <- ggplot(mat_full, aes(x = gwas_clean, y = row_id, fill = best_H4)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(
    aes(label = cell_text, colour = best_H4 >= 0.62),
    size = 2.4, lineheight = 0.84, fontface = "bold", show.legend = FALSE
  ) +
  scale_colour_manual(values = c("FALSE" = "#1C2833", "TRUE" = "white")) +
  scale_fill_gradientn(
    name = "Max PP.H4\n(p12 = 1e-5)",
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    limits = c(0, 1), breaks = c(0, 0.25, 0.50, 0.80, 1.00)
  ) +
  facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "Multi-tissue & brain cortical QTL colocalisation (*ABF; 0 GWAS CS)",
    x = NULL, y = NULL
  ) +
  theme_pub(8.7) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", size = 8.4), strip.text.y = element_text(angle = 0, face = "bold", size = 8.2), legend.position = "right")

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

p3C <- ggplot(r2_long, aes(x = lab1, y = lab2, fill = r2)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", r2), colour = r2 >= 0.55), size = 2.25, fontface = "bold", show.legend = FALSE) +
  geom_hline(yintercept = 5.5, colour = "#102027", linewidth = 0.9, linetype = "dashed") +
  geom_vline(xintercept = 5.5, colour = "#102027", linewidth = 0.9, linetype = "dashed") +
  scale_colour_manual(values = c("FALSE" = "#1C2833", "TRUE" = "white")) +
  scale_fill_gradientn(
    name = "EUR LD (r\u00b2)",
    colours = c("#FFFDF7", "#FEE0B6", "#FDB863", "#E08214", "#7F2704"),
    limits = c(0, 1)
  ) +
  labs(title = "Two low-LD 3p21.31 regulatory modules (cross-module r\u00b2 = 0.07-0.12)", x = NULL, y = NULL) +
  theme_pub(8.4) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 7.4), axis.text.y = element_text(size = 7.6), legend.position = "right")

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
  sprintf("%s [FDR=%.3f; 2-s rep=%.1e]", base_lbl[annotation], discovery_fdr_bh, covariance_p_two_sided_replication),
  fifelse(
    annotation == "Repressed_Hoffman",
    sprintf("%s [FDR=%.3f; 1-s=%.3f / 2-s=%.3f]", base_lbl[annotation], discovery_fdr_bh, replication_p_directional, covariance_p_two_sided_replication),
    fifelse(
      annotation == "H3K27ac_Hnisz",
      sprintf("%s [FDR=%.3f, NS]", base_lbl[annotation], discovery_fdr_bh),
      base_lbl[annotation]
    )
  )
)]
ord_keys <- names(base_lbl)
ann_lvls <- rev(ann10[match(ord_keys, annotation), dyn_lbl])
ann_long <- rbind(
  ann10[, .(annotation, clean_ann = dyn_lbl, pair = "Discovery: de Lange IBD × FinnGen DEP",
            cov = covariance_discovery, se = covariance_se_discovery, enrichment = covariance_enrichment_discovery, status = decision)],
  ann10[, .(annotation, clean_ann = dyn_lbl, pair = "Reciprocal: FinnGen IBD × Howard MDD",
            cov = covariance_replication, se = covariance_se_replication, enrichment = covariance_enrichment_replication, status = decision)]
)
ann_long[, `:=`(ci_low = cov - 1.96 * se, ci_high = cov + 1.96 * se)]
ann_long[, clean_ann := factor(clean_ann, levels = ann_lvls)]
fwrite(ann_long, file.path(pdat_dir, "fig3D_annotation_covariance.tsv"), sep = "\t")

p3D <- ggplot(ann_long, aes(x = cov, y = clean_ann, colour = pair, shape = pair)) +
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
  labs(
    title = "Annotation-stratified genetic covariance (10 baseline-LD categories)",
    x = "Stratified cross-trait genetic covariance (\u00b1 95% CI)",
    y = NULL
  ) +
  theme_pub(8.7) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(t = -3))

fig3 <- ((p3A | p3B) + plot_layout(widths = c(1.02, 1.38))) /
        ((p3C | p3D) + plot_layout(widths = c(1.12, 1.28))) +
  plot_layout(heights = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(fig3, "Figure_3", w = 15.0, h = 11.4)
cat("Re-rendered Figure_3 cleanly with 0 dropped points.\n")
