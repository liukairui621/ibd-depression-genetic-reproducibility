#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

rev_dir  <- Sys.getenv("PONE_REV_DIR", "revisions/PONE_R1_20261201")
pdat_dir <- file.path(rev_dir, "plot_data")
fig_dir  <- file.path(rev_dir, "figures")

theme_pub <- function(base_size = 8.9) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ECEFF1", linewidth = 0.35),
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

# Panel S2A: Liability-scale vs Observed-scale SNP h2 across all 12 GWAS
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

pS2A <- ggplot(h2_dt, aes(y = clean_trait)) +
  geom_segment(aes(x = h2_liab_K_low, xend = h2_liab_K_high, yend = clean_trait),
               linewidth = 2.6, colour = "#90CAF9", alpha = 0.85) +
  geom_errorbar(aes(xmin = h2_liab_primary - 1.96 * h2_liab_se, xmax = h2_liab_primary + 1.96 * h2_liab_se),
                orientation = "y", width = 0.25, colour = "#0B5394", linewidth = 0.55) +
  geom_point(aes(x = h2_liab_primary, fill = "Liability h\u00b2 (primary K; band = K range)"), shape = 21, size = 2.8, colour = "#102027") +
  geom_point(aes(x = h2_obs, fill = "Observed-scale h\u00b2 (raw)"), shape = 23, size = 2.5, colour = "#102027") +
  scale_fill_manual(
    name = "Scale",
    values = c("Liability h\u00b2 (primary K; band = K range)" = "#0B5394", "Observed-scale h\u00b2 (raw)" = "#FDB863")
  ) +
  facet_wrap(~ domain, scales = "free_y", ncol = 1) +
  scale_x_continuous(limits = c(0, 0.36), breaks = seq(0, 0.35, by = 0.05)) +
  labs(
    title = "Observed vs liability-scale SNP heritability across 12 GWAS",
    x = "LDSC SNP heritability estimate", y = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

# Panel S2B: All 10 FinnGen IBD/UC x NFE Depression pairs before vs after |Delta AF| > 0.10 removal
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

pS2B <- ggplot(comp_long, aes(x = rg, y = pair_lbl, colour = panel_filter, shape = panel_filter)) +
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
  labs(
    title = "FinnGen rg stability after removing FIN-vs-EUR |Delta AF| > 0.10 SNPs",
    x = "Unconstrained genetic correlation (rg \u00b1 95% CI)", y = NULL
  ) +
  theme_pub(8.6) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.spacing.y = unit(0.03, "cm"), legend.margin = margin(t = -2))

# Panel S2C: SuSiE-RSS 4-specification CS stability
susie_d <- fread(file.path(rev_dir, "results", "r3_5_susie_ld", "susie_ld_mismatch_and_matched_ld_diagnostics.tsv"))
loc_map <- c("block154" = "1q32.1 (Block 154)", "block464" = "3p21.31 (Block 464)", "block1671" = "11q12.2 (Block 1671)")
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

pS2C <- ggplot(spec4, aes(x = spec, y = row_id, fill = factor(n_cs))) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = paste0(n_cs, " CS"), colour = n_cs >= 2), size = 2.55, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c("FALSE" = "#102027", "TRUE" = "white")) +
  scale_fill_manual(
    name = "95% CS count",
    values = c("0" = "#ECEFF1", "1" = "#90CAF9", "2" = "#1E88E5", "3" = "#0D47A1")
  ) +
  labs(
    title = "SuSiE-RSS 95% credible sets across 4 LD & QC specifications",
    x = NULL, y = NULL
  ) +
  theme_pub(8.6) +
  theme(panel.grid = element_blank(), legend.position = "bottom", legend.margin = margin(t = -2))

s2_fig <- (pS2A | (pS2B / pS2C + plot_layout(heights = c(1.05, 1.12)))) +
  plot_layout(widths = c(1.0, 1.18)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(s2_fig, "S2_Fig", w = 14.4, h = 9.6)
cat("Re-rendered S2_Fig cleanly.\n")
