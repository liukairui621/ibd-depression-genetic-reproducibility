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

# Publication theme (Nature / Cell / PLOS clean vector standard)
theme_pub <- function(base_size = 9.5) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ECEFF1", linewidth = 0.35),
      panel.border = element_rect(colour = "#263238", fill = NA, linewidth = 0.6),
      strip.background = element_rect(fill = "#F4F6F8", colour = "#263238", linewidth = 0.5),
      strip.text = element_text(face = "bold", size = base_size - 0.3, colour = "#102027"),
      axis.text = element_text(colour = "#1C2833", size = base_size - 0.8),
      axis.title = element_text(face = "bold", colour = "#102027", size = base_size),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 0.8, colour = "#102027", margin = margin(b = 5)),
      plot.title.position = "panel",
      plot.tag = element_text(face = "bold", size = base_size + 3.5, colour = "#000000"),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key.height = unit(0.38, "cm"),
      legend.key.width = unit(0.45, "cm"),
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.text = element_text(size = base_size - 0.8)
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
# FIGURE 2: Phenotype-Definition Matrix, FinnGen Intercept Diagnostics & GenomicSEM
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

# Panel 2A: 24-cell UKB definition x IBD subtype paired dumbbell (Free vs Zero-Overlap Intercept)
ext24 <- rg30[grepl("^UKB_", dep_trait)]
ext24[, dep_clean := factor(dep_clean, levels = rev(c(
  "CIDI-SF Recurrent MDD", "CIDI-SF Lifetime MDD", "Hospital ICD-10 (ICD10Dep)", "Broad GP help-seeking (GPpsy)"
)))]
ext24[, ibd_subtype := factor(ibd_subtype, levels = c("UC", "CD", "IBD"))]
ext24[, row_label := paste0(as.character(dep_clean), "  \u00d7  ", as.character(ibd_subtype))]
# Order rows cleanly by depression strictness then subtype
lvl_order <- as.vector(outer(
  c("Broad GP help-seeking (GPpsy)", "Hospital ICD-10 (ICD10Dep)", "CIDI-SF Lifetime MDD", "CIDI-SF Recurrent MDD"),
  c("UC", "CD", "IBD"),
  function(d, s) paste0(d, "  \u00d7  ", s)
))
# Sort systematically: group by depression phenotype (strict at top), then IBD/CD/UC
lvl_order <- unlist(lapply(
  rev(c("CIDI-SF Recurrent MDD", "CIDI-SF Lifetime MDD", "Hospital ICD-10 (ICD10Dep)", "Broad GP help-seeking (GPpsy)")),
  function(d) paste0(d, "  \u00d7  ", c("UC", "CD", "IBD"))
))
ext24[, row_label := factor(row_label, levels = lvl_order)]
fwrite(ext24, file.path(pdat_dir, "fig2A_matrix_24cells.tsv"), sep = "\t")

ext24_long <- rbind(
  ext24[, .(row_label, ibd_cohort, dep_clean, ibd_subtype, model = "Unconstrained LDSC (free intercept)",
            rg = rg_free, se = se_free, p = p_free, int_flagged)],
  ext24[, .(row_label, ibd_cohort, dep_clean, ibd_subtype, model = "Zero-overlap constrained (intercept = 0)",
            rg = rg_zeroint, se = se_zeroint, p = p_zeroint, int_flagged = FALSE)]
)
ext24_long[, ci_low := rg - 1.96 * se]
ext24_long[, ci_high := rg + 1.96 * se]

p2A <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_hline(yintercept = c(3.5, 6.5, 9.5), colour = "#CFD8DC", linewidth = 0.4, linetype = "dotted") +
  geom_segment(
    data = ext24,
    aes(x = rg_zeroint, xend = rg_free, y = row_label, yend = row_label, colour = int_flagged),
    linewidth = 0.9, alpha = 0.85, show.legend = FALSE
  ) +
  scale_colour_manual(values = c("FALSE" = "#B0BEC5", "TRUE" = "#D95F02")) +
  geom_errorbarh(
    data = ext24_long[model == "Zero-overlap constrained (intercept = 0)"],
    aes(xmin = ci_low, xmax = ci_high, y = row_label),
    height = 0.22, colour = "#0B5394", linewidth = 0.45
  ) +
  geom_point(
    data = ext24_long,
    aes(x = rg, y = row_label, fill = model, shape = ifelse(int_flagged & grepl("Unconstrained", model), "Flagged |z_int| >= 2", model)),
    size = 2.6, stroke = 0.65, colour = "#102027"
  ) +
  scale_fill_manual(
    name = "LDSC specification",
    values = c(
      "Unconstrained LDSC (free intercept)" = "#FDB863",
      "Zero-overlap constrained (intercept = 0)" = "#0B5394"
    )
  ) +
  scale_shape_manual(
    name = "Intercept status",
    values = c(
      "Unconstrained LDSC (free intercept)" = 21,
      "Flagged |z_int| >= 2" = 24,
      "Zero-overlap constrained (intercept = 0)" = 21
    )
  ) +
  facet_wrap(~ ibd_cohort, ncol = 2) +
  scale_x_continuous(limits = c(-0.02, 0.31), breaks = seq(0, 0.30, by = 0.05)) +
  labs(
    title = "24-cell phenotype matrix: unconstrained vs zero-overlap intercept",
    x = "Genome-wide genetic correlation (rg)",
    y = NULL
  ) +
  theme_pub(9.2) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = -2)
  ) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 2.8), order = 1),
    shape = guide_legend(override.aes = list(fill = c("#D95F02", "#FDB863", "#0B5394"), size = 2.8), order = 2)
  )

# Panel 2B: Slope-Intercept Trade-off across all 30 pairs
rg30[, pair_group := fifelse(
  dep_trait == "DEP_FinnGen_R12" & grepl("FinnGen", ibd_trait), "Within-FinnGen (FIN \u00d7 FIN)",
  fifelse(grepl("FinnGen", ibd_trait), "UKB / Howard \u00d7 FinnGen (NFE \u00d7 FIN)",
          "UKB / Howard / FinnGen \u00d7 de Lange")
)]
fwrite(rg30, file.path(pdat_dir, "fig2B_intercept_tradeoff_30pairs.tsv"), sep = "\t")

fit_lm <- lm(delta_free_minus_zero ~ gcov_int_z_free, data = rg30)
r_val <- cor(rg30$gcov_int_z_free, rg30$delta_free_minus_zero)
ann_df <- data.table(
  x = -3.45, y = -0.025,
  label = sprintf("Slope-intercept trade-off\nr = %.2f (n = %d pairs)", r_val, nrow(rg30))
)

p2B <- ggplot(rg30, aes(x = gcov_int_z_free, y = delta_free_minus_zero)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.4) +
  geom_vline(xintercept = c(-2, 2), linetype = "dotted", colour = "#D95F02", linewidth = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#263238", fill = "#CFD8DC", linewidth = 0.65, alpha = 0.45) +
  geom_point(aes(fill = pair_group, shape = int_flagged), size = 2.7, colour = "#102027", stroke = 0.55) +
  geom_text_repel(
    data = rg30[int_flagged == TRUE | (dep_trait == "MDD_Howard2019" & ibd_trait == "IBD_FinnGen_R12")],
    aes(label = paste0(sub("^UKB_|_2019$|2019$", "", dep_trait), "\u00d7", ibd_subtype)),
    size = 2.45, max.overlaps = 15, box.padding = 0.25, point.padding = 0.2, segment.size = 0.3, seed = 42
  ) +
  geom_label(
    data = ann_df, aes(x = x, y = y, label = label),
    hjust = 0, vjust = 0, size = 2.65, fill = "#FAFCFD", label.size = 0.25, colour = "#102027"
  ) +
  scale_fill_manual(
    name = "Cohort ancestry pairing",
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
  theme_pub(9.2) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(t = -2)) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.8)))

# Panel 2C: Joint GenomicSEM adjusted marginal rg + Zero-intercept marginal means
gsem_marg <- fread(file.path(base_dir, "results", "global_extension", "attribution", "adjusted_marginal_rg.tsv"))
omni_dt   <- fread(file.path(base_dir, "results", "global_extension", "attribution", "omnibus_tests.tsv"))

# Compute zero-intercept inverse-variance weighted marginal means across the same 24 cells for side-by-side comparison
zi_dep <- ext24[, {
  w <- 1 / (se_zeroint^2)
  est <- sum(w * rg_zeroint) / sum(w)
  se_w <- sqrt(1 / sum(w))
  .(axis = "depression_definition", estimate = est, se = se_w, ci_low = est - 1.96 * se_w, ci_high = est + 1.96 * se_w)
}, by = .(level = dep_trait)]

zi_ibd <- ext24[, {
  w <- 1 / (se_zeroint^2)
  est <- sum(w * rg_zeroint) / sum(w)
  se_w <- sqrt(1 / sum(w))
  .(axis = "ibd_subtype", estimate = est, se = se_w, ci_low = est - 1.96 * se_w, ci_high = est + 1.96 * se_w)
}, by = .(level = as.character(ibd_subtype))]

marg_comb <- rbind(
  gsem_marg[, .(axis, level, spec = "Joint GenomicSEM (free intercept)", estimate, se, ci_low, ci_high)],
  zi_dep[, .(axis, level, spec = "Zero-overlap LDSC marginal (IVW)", estimate, se, ci_low, ci_high)],
  zi_ibd[, .(axis, level, spec = "Zero-overlap LDSC marginal (IVW)", estimate, se, ci_low, ci_high)]
)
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
marg_comb[, axis_label := fifelse(
  axis == "depression_definition",
  "Depression phenotype definition (clinical vs minimal)",
  "IBD diagnostic subtype"
)]
fwrite(marg_comb, file.path(pdat_dir, "fig2C_gsem_marginal_rg.tsv"), sep = "\t")

p2C <- ggplot(marg_comb, aes(x = estimate, y = clean_level, colour = spec, shape = spec)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = 0.52), height = 0.24, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.52), size = 2.8, fill = "white", stroke = 0.8) +
  geom_text(
    aes(x = ci_high + 0.006, label = sprintf("%.3f", estimate), group = spec),
    position = position_dodge(width = 0.52), hjust = 0, size = 2.55, show.legend = FALSE, fontface = "bold"
  ) +
  facet_wrap(~ axis_label, scales = "free_y", ncol = 2) +
  scale_colour_manual(
    name = "Marginal summary model",
    values = c(
      "Joint GenomicSEM (free intercept)" = "#B25806",
      "Zero-overlap LDSC marginal (IVW)" = "#0B5394"
    )
  ) +
  scale_shape_manual(
    name = "Marginal summary model",
    values = c(
      "Joint GenomicSEM (free intercept)" = 16,
      "Zero-overlap LDSC marginal (IVW)" = 15
    )
  ) +
  scale_x_continuous(limits = c(-0.01, 0.285), breaks = seq(0, 0.25, by = 0.05)) +
  labs(
    title = "Consistent positive genetic overlap across strict clinical and minimal definitions",
    x = "Marginal genetic correlation (rg \u00b1 95% CI)",
    y = NULL
  ) +
  theme_pub(9.2) +
  theme(legend.position = "bottom", legend.margin = margin(t = -2))

fig2 <- ((p2A | p2B) + plot_layout(widths = c(1.58, 1.0))) / p2C +
  plot_layout(heights = c(1.42, 0.88)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(fig2, "Figure_2", w = 13.8, h = 9.4)
cat("Saved Figure_2 successfully.\n")

# ==============================================================================
# FIGURE 3: Promoted Molecular Fine-Mapping, Cortical/Peripheral QTL & Regulatory Architecture
# ==============================================================================
# Panel 3A: SuSiE-RSS LD mismatch (s_hat) & Credible Set counts across All-EUR vs Matched FIN/NFE LD
susie_diag <- fread(file.path(rev_dir, "results", "r3_5_susie_ld", "susie_ld_mismatch_and_matched_ld_diagnostics.tsv"))
locus_names <- c(
  "block154" = "1q32.1 (Block 154: GPR25/INAVA)",
  "block464" = "3p21.31 (Block 464: MST1/GMPPB)",
  "block1671" = "11q12.2 (Block 1671: FADS1/TMEM258)"
)
trait_names <- c(
  "Howard_DEP" = "Howard MDD (NFE)",
  "FinnGen_DEP" = "FinnGen DEP (FIN)",
  "deLange_IBD" = "de Lange IBD (NFE)",
  "FinnGen_IBD" = "FinnGen IBD (FIN)"
)
susie_diag[, locus_clean := factor(locus_names[locus], levels = unname(locus_names))]
susie_diag[, trait_clean := factor(trait_names[trait], levels = rev(unname(trait_names)))]

diag_long <- rbind(
  susie_diag[, .(locus_clean, trait_clean, panel_type = "Pooled 1000G EUR (n = 489)",
                 s_hat = s_eur_null_mle, n_cs = n_cs_eur, outliers = n_kriging_outliers_eur)],
  susie_diag[, .(locus_clean, trait_clean, panel_type = paste0("Ancestry-matched (", ifelse(grepl("FIN", trait_clean), "FIN n=99 / NFE n=390", "FIN n=99 / NFE n=390"), ")"),
                 s_hat = s_matched_null_mle, n_cs = n_cs_matched, outliers = n_kriging_outliers_matched)]
)
diag_long[, panel_short := fifelse(grepl("^Pooled", panel_type), "Pooled EUR LD (n = 489)", "Matched NFE (n = 390) / FIN (n = 99) LD")]
fwrite(diag_long, file.path(pdat_dir, "fig3A_susie_ld_diagnostics.tsv"), sep = "\t")

p3A <- ggplot(diag_long, aes(x = s_hat, y = trait_clean, colour = panel_short, shape = factor(n_cs))) +
  geom_vline(xintercept = c(0.05, 0.15), linetype = "dotted", colour = "#B0BEC5", linewidth = 0.4) +
  geom_line(aes(group = trait_clean), colour = "#90A4AE", linewidth = 0.55) +
  geom_point(size = 3.1, stroke = 0.85, fill = "white") +
  geom_text(
    aes(label = paste0(n_cs, " CS")),
    nudge_y = 0.27, size = 2.4, fontface = "bold", show.legend = FALSE
  ) +
  facet_wrap(~ locus_clean, ncol = 1) +
  scale_colour_manual(
    name = "LD reference",
    values = c("Pooled EUR LD (n = 489)" = "#0B5394", "Matched NFE (n = 390) / FIN (n = 99) LD" = "#D95F02")
  ) +
  scale_shape_manual(
    name = "95% CS count",
    values = c("0" = 1, "1" = 16, "2" = 17)
  ) +
  scale_x_continuous(limits = c(0, 0.36), breaks = seq(0, 0.35, by = 0.05)) +
  labs(
    title = "SuSiE-RSS LD mismatch (s) & credible sets (0/3 depression CS replicated)",
    x = "Estimated z-LD mismatch parameter (estimate_s_rss)",
    y = NULL
  ) +
  theme_pub(9.0) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.05, "cm"), legend.margin = margin(t = -3))

# Panel 3B: Integrated Multi-Tissue QTL & Local UKB-PPP pQTL Colocalisation Matrix
orig_abf   <- fread(file.path(ext_qtl, "results", "qtl", "qtl_coloc_abf.tsv"))
orig_susie <- fread(file.path(ext_qtl, "results", "qtl", "qtl_coloc_susie.tsv"))
exp_qtl    <- fread(file.path(rev_dir, "results", "r3_5_qtl_expanded", "expanded_19_insample_qtl_coloc_results.tsv"))
mst1_loc   <- fread(file.path(rev_dir, "results", "r3_5_mst1_local", "ukbppp_mst1_local_4gwas_coloc_all_cs.tsv"))

# Summarize key biological tracks (p12 = 1e-5) across compartments:
# Track list covering all supported genes across Gut, Immune/Blood, Brain (Cortical/Limbic), and Local Plasma pQTL
orig_s1e5 <- orig_susie[abs(p12 - 1e-5) < 1e-9 & status == "ok", .(susie_H4 = max(PP.H4, na.rm = TRUE)), by = .(locus, gene_symbol, dataset_label, qtl_type, gwas_trait)]
orig_a1e5 <- orig_abf[abs(p12 - 1e-5) < 1e-9, .(abf_H4 = max(PP.H4, na.rm = TRUE)), by = .(locus, gene_symbol, dataset_label, qtl_type, gwas_trait)]
orig_m <- merge(orig_a1e5, orig_s1e5, by = c("locus", "gene_symbol", "dataset_label", "qtl_type", "gwas_trait"), all = TRUE)

exp_1e5 <- exp_qtl[abs(p12 - 1e-5) < 1e-9, .(
  abf_H4 = max(wakefield_PP.H4, na.rm = TRUE),
  susie_H4 = if (all(is.na(susie_PP.H4))) NA_real_ else max(susie_PP.H4, na.rm = TRUE)
), by = .(locus, gene_symbol, dataset_label, qtl_type, gwas_trait)]

# Build curated, non-redundant multi-compartment summary rows (max across datasets within each biological group + tissue count)
make_group_row <- function(dt, grp_label, compartment) {
  if (nrow(dt) == 0) return(NULL)
  dt[, .(
    row_id = grp_label,
    compartment = compartment,
    max_abf_H4 = max(abf_H4, na.rm = TRUE),
    max_susie_H4 = if (all(is.na(susie_H4))) NA_real_ else max(susie_H4, na.rm = TRUE),
    n_datasets_h4_80 = sum(pmax(abf_H4, fifelse(is.na(susie_H4), 0, susie_H4), na.rm = TRUE) >= 0.80, na.rm = TRUE),
    n_datasets_total = uniqueN(dataset_label)
  ), by = gwas_trait]
}

# Local UKB-PPP MST1 two distinct pQTL credible sets (rs11130213 primary vs rs6774202 secondary)
mst1_1e5 <- mst1_loc[abs(p12 - 1e-5) < 1e-9]
r_pqtl1 <- mst1_1e5[lead_rsid == "rs11130213", .(
  row_id = "MST1 plasma pQTL CS1 (rs11130213, UKB-PPP)",
  compartment = "3p21.31",
  max_abf_H4 = max(wakefield_PP.H4),
  max_susie_H4 = if (all(is.na(susie_max_PP.H4))) NA_real_ else max(susie_max_PP.H4, na.rm = TRUE),
  n_datasets_h4_80 = as.integer(max(pmax(wakefield_PP.H4, fifelse(is.na(susie_max_PP.H4), 0, susie_max_PP.H4))) >= 0.80),
  n_datasets_total = 1L
), by = gwas_trait]

r_pqtl2 <- mst1_1e5[lead_rsid == "rs6774202", .(
  row_id = "MST1 plasma pQTL CS2 (rs6774202, UKB-PPP)",
  compartment = "3p21.31",
  max_abf_H4 = max(wakefield_PP.H4),
  max_susie_H4 = if (all(is.na(susie_max_PP.H4))) NA_real_ else max(susie_max_PP.H4, na.rm = TRUE),
  n_datasets_h4_80 = as.integer(max(pmax(wakefield_PP.H4, fifelse(is.na(susie_max_PP.H4), 0, susie_max_PP.H4))) >= 0.80),
  n_datasets_total = 1L
), by = gwas_trait]

mat_rows <- rbindlist(list(
  make_group_row(orig_m[locus == "block154" & gene_symbol == "GPR25"], "GPR25 eQTL (CD4+ T / Blood, 2 cohorts)", "1q32.1"),
  r_pqtl1,
  make_group_row(orig_m[locus == "block464" & gene_symbol == "MST1" & grepl("colon|intestine|ileum|rectum", dataset_label)], "MST1 sQTL/eQTL (Gut mucosa, 3 cohorts)", "3p21.31"),
  make_group_row(exp_1e5[locus == "block464" & gene_symbol == "MST1" & qtl_type == "sQTL"], "MST1 sQTL (Cortical/limbic brain, 9 regions)", "3p21.31"),
  r_pqtl2,
  make_group_row(exp_1e5[locus == "block464" & gene_symbol == "GMPPB" & qtl_type == "eQTL"], "GMPPB eQTL (Cortical/limbic brain, 9 regions)", "3p21.31"),
  make_group_row(orig_m[locus == "block464" & gene_symbol == "GMPPB" & grepl("colon|intestine|amygdala|blood", dataset_label)], "GMPPB eQTL (Gut / Amygdala / Blood)", "3p21.31"),
  make_group_row(exp_1e5[locus == "block1671" & gene_symbol == "FADS1" & qtl_type == "eQTL"], "FADS1 eQTL (DLPFC brain, 3 cohorts)", "11q12.2"),
  make_group_row(orig_m[locus == "block1671" & gene_symbol == "TMEM258"], "TMEM258 eQTL/sQTL (Gut / Amygdala)", "11q12.2")", "11q12.2"),
  make_group_row(exp_1e5[locus == "block1671" & gene_symbol == "TMEM258" & qtl_type == "eQTL"], "TMEM258 eQTL (ROSMAP DLPFC brain)", "11q12.2"),
  make_group_row(orig_m[locus == "block1671" & gene_symbol == "TMEM258"], "TMEM258 eQTL/sQTL (Gut / Amygdala)", "11q12.2")") gene_symbol == "TMEM258"], "TMEM258 eQTL/sQTL (Gut / Amygdala)", "11q12.2")
), fill = TRUE)

# Fix compartment for last row if needed
mat_rows[grepl("^TMEM258", row_id), compartment := "11q12.2"]
mat_rows[, best_H4 := fifelse(!is.na(max_susie_H4), max_susie_H4, max_abf_H4)]
mat_rows[, cell_text := fifelse(
  !is.na(max_susie_H4),
  sprintf("%.2f", max_susie_H4),
  fifelse(max_abf_H4 >= 0.80, sprintf("%.2f*\n(0 CS)", max_abf_H4), sprintf("%.2f\n(0 CS)", max_abf_H4))
)]
mat_rows[, gwas_clean := factor(c(
  "deLange_IBD" = "de Lange\nIBD",
  "FinnGen_IBD" = "FinnGen\nIBD",
  "FinnGen_DEP" = "FinnGen\nDEP",
  "Howard_DEP"  = "Howard\nMDD"
)[gwas_trait], levels = c("de Lange\nIBD", "FinnGen\nIBD", "FinnGen\nDEP", "Howard\nMDD"))]

row_lvls <- rev(c(
  "GPR25 eQTL (CD4+ T / Blood, 2 cohorts)",
  "MST1 plasma pQTL CS1 (rs11130213, UKB-PPP)",
  "MST1 sQTL/eQTL (Gut mucosa, 3 cohorts)",
  "MST1 sQTL (Cortical/limbic brain, 9 regions)",
  "MST1 plasma pQTL CS2 (rs6774202, UKB-PPP)",
  "GMPPB eQTL (Cortical/limbic brain, 9 regions)",
  "GMPPB eQTL (Gut / Amygdala / Blood)",
  "FADS1 eQTL (DLPFC brain, 3 cohorts)",
  "FADS1 eQTL/sQTL (Gut / Blood / Monocyte)",
  "TMEM258 eQTL (ROSMAP DLPFC brain)",
  "TMEM258 eQTL/sQTL (Gut / Amygdala)"
))
mat_rows[, row_id := factor(row_id, levels = row_lvls)]
mat_rows[, compartment := factor(compartment, levels = c("1q32.1", "3p21.31", "11q12.2"))]
fwrite(mat_rows, file.path(pdat_dir, "fig3B_multitissue_qtl_matrix.tsv"), sep = "\t")

p3B <- ggplot(mat_rows, aes(x = gwas_clean, y = row_id, fill = best_H4)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(
    aes(label = cell_text, colour = best_H4 >= 0.65),
    size = 2.45, lineheight = 0.85, fontface = "bold", show.legend = FALSE
  ) +
  scale_colour_manual(values = c("FALSE" = "#1C2833", "TRUE" = "white")) +
  scale_fill_gradientn(
    name = "Max PP.H4\n(p12 = 1e-5)",
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    limits = c(0, 1), breaks = c(0, 0.25, 0.50, 0.80, 1.00)
  ) +
  facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "Multi-tissue & brain cortical QTL colocalisation (*single-signal ABF where GWAS has 0 SuSiE CS)",
    x = NULL, y = NULL
  ) +
  theme_pub(8.8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(face = "bold", size = 8.4),
    legend.position = "right"
  )

# Panel 3C: Two Low-LD Regulatory Haplotype Modules at 3p21.31 (Block 464, 1000G EUR r^2)
r2_raw <- fread(file.path(rev_dir, "results", "r3_5_qtl_expanded", "block464_leads_r2_matrix.tsv"))
setnames(r2_raw, 1, "snp1")
sel_snps <- c(
  "rs3197999", "rs11130213", "rs9882740", "rs9862080", "rs1131095",
  "rs6774202", "rs62262673", "rs6809879", "rs6446285", "rs7617480"
)
snp_labels <- c(
  "rs3197999"  = "rs3197999 (MST1 p.R703C / BA24 sQTL)",
  "rs11130213" = "rs11130213 (MST1 UKB-PPP pQTL CS1)",
  "rs9882740"  = "rs9882740 (MST1 ROSMAP DLPFC sQTL)",
  "rs9862080"  = "rs9862080 (FinnGen DEP SuSiE lead)",
  "rs1131095"  = "rs1131095 (IBD SuSiE lead)",
  "rs6774202"  = "rs6774202 (MST1 UKB-PPP pQTL CS2)",
  "rs62262673" = "rs62262673 (GMPPB DLPFC/BA9 eQTL)",
  "rs6809879"  = "rs6809879 (GMPPB Hippocampus eQTL)",
  "rs6446285"  = "rs6446285 (MST1 ROSMAP alt-sQTL)",
  "rs7617480"  = "rs7617480 (Howard MDD NFE-LD lead)"
)
r2_sub <- r2_raw[snp1 %in% sel_snps, c("snp1", sel_snps), with = FALSE]
r2_long <- melt(r2_sub, id.vars = "snp1", variable.name = "snp2", value.name = "r2")
r2_long[, lab1 := factor(snp_labels[snp1], levels = unname(snp_labels))]
r2_long[, lab2 := factor(snp_labels[as.character(snp2)], levels = rev(unname(snp_labels)))]
fwrite(r2_long, file.path(pdat_dir, "fig3C_block464_haplotype_ld.tsv"), sep = "\t")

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
  labs(
    title = "3p21.31 splits into two low-LD regulatory haplotypes (cross-module r\u00b2 = 0.07-0.12)",
    x = NULL, y = NULL
  ) +
  theme_pub(8.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 7.5),
    axis.text.y = element_text(size = 7.7),
    legend.position = "right"
  )

# Panel 3D: Stratified Cross-Trait Genetic Covariance across 10 Functional Annotations
ann10 <- fread(file.path(ext_ann, "results", "PRIMARY_ANNOTATION_DECISION.tsv"))
ann_clean_map <- c(
  "SuperEnhancer_Hnisz"   = "SuperEnhancer (Hnisz) [FDR q=0.040; 2-sided rep P=1.7e-4]",
  "Repressed_Hoffman"     = "Repressed (Hoffman) [FDR q=0.035; 1-s P=0.045 / 2-s P=0.091]",
  "H3K27ac_Hnisz"         = "H3K27ac (Hnisz) [Discovery FDR q=0.145, NS]",
  "Conserved_LindbladToh" = "Conserved (Lindblad-Toh)",
  "Promoter_UCSC"         = "Promoter (UCSC)",
  "Coding_UCSC"           = "Coding (UCSC)",
  "Enhancer_Andersson"    = "Enhancer (Andersson)",
  "DHS_Trynka"            = "DHS (Trynka)",
  "TFBS_ENCODE"           = "TFBS (ENCODE)",
  "H3K4me1_Trynka"        = "H3K4me1 (Trynka)"
)
ann_long <- rbind(
  ann10[, .(annotation, clean_ann = ann_clean_map[annotation],
            pair = "Discovery: de Lange IBD \u00d7 FinnGen DEP",
            cov = covariance_discovery, se = covariance_se_discovery,
            enrichment = covariance_enrichment_discovery, status = decision)],
  ann10[, .(annotation, clean_ann = ann_clean_map[annotation],
            pair = "Reciprocal: FinnGen IBD \u00d7 Howard MDD",
            cov = covariance_replication, se = covariance_se_replication,
            enrichment = covariance_enrichment_replication, status = decision)]
)
ann_long[, `:=`(ci_low = cov - 1.96 * se, ci_high = cov + 1.96 * se)]
ann_long[, clean_ann := factor(clean_ann, levels = rev(unname(ann_clean_map)))]
fwrite(ann_long, file.path(pdat_dir, "fig3D_annotation_covariance.tsv"), sep = "\t")

p3D <- ggplot(ann_long, aes(x = cov, y = clean_ann, colour = pair, shape = pair)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#78909C", linewidth = 0.45) +
  geom_hline(yintercept = 8.5, linetype = "dotted", colour = "#D95F02", linewidth = 0.55) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = 0.55), height = 0.25, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.55), size = 2.6, stroke = 0.75, fill = "white") +
  scale_colour_manual(
    name = "Reciprocal cohort pair",
    values = c(
      "Discovery: de Lange IBD \u00d7 FinnGen DEP" = "#0B5394",
      "Reciprocal: FinnGen IBD \u00d7 Howard MDD" = "#D95F02"
    )
  ) +
  scale_shape_manual(
    name = "Reciprocal cohort pair",
    values = c(
      "Discovery: de Lange IBD \u00d7 FinnGen DEP" = 16,
      "Reciprocal: FinnGen IBD \u00d7 Howard MDD" = 17
    )
  ) +
  labs(
    title = "Annotation-stratified genetic covariance (10 baseline-LD categories)",
    x = "Stratified cross-trait genetic covariance (\u00b1 95% CI)",
    y = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(t = -3))

fig3 <- ((p3A | p3B) + plot_layout(widths = c(1.0, 1.38))) /
        ((p3C | p3D) + plot_layout(widths = c(1.12, 1.26))) +
  plot_layout(heights = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(fig3, "Figure_3", w = 14.6, h = 11.2)
cat("Saved Figure_3 successfully.\n")
