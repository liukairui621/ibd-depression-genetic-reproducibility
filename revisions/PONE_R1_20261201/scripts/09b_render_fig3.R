#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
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

# Panel 3A: SuSiE-RSS LD mismatch & Credible Set counts
susie_diag <- fread(file.path(rev_dir, "results", "r3_5_susie_ld", "susie_ld_mismatch_and_matched_ld_diagnostics.tsv"))
locus_names <- c(
  "block154"  = "1q32.1 (Block 154: GPR25 / INAVA)",
  "block464"  = "3p21.31 (Block 464: MST1 / GMPPB)",
  "block1671" = "11q12.2 (Block 1671: FADS1 / TMEM258)"
)
trait_names <- c(
  "Howard_DEP"  = "Howard MDD (NFE)",
  "FinnGen_DEP" = "FinnGen DEP (FIN)",
  "deLange_IBD" = "de Lange IBD (NFE)",
  "FinnGen_IBD" = "FinnGen IBD (FIN)"
)
susie_diag[, locus_clean := factor(locus_names[locus], levels = unname(locus_names))]
susie_diag[, trait_clean := factor(trait_names[trait], levels = rev(unname(trait_names)))]

diag_long <- rbind(
  susie_diag[, .(locus_clean, trait_clean, panel_short = "Pooled EUR LD (n = 489)",
                 s_hat = s_eur_null_mle, n_cs = n_cs_eur, outliers = n_kriging_outliers_eur)],
  susie_diag[, .(locus_clean, trait_clean, panel_short = "Matched NFE (n = 390) / FIN (n = 99) LD",
                 s_hat = s_matched_null_mle, n_cs = n_cs_matched, outliers = n_kriging_outliers_matched)]
)
fwrite(diag_long, file.path(pdat_dir, "fig3A_susie_ld_diagnostics.tsv"), sep = "\t")

p3A <- ggplot(diag_long, aes(x = s_hat, y = trait_clean, colour = panel_short, shape = factor(n_cs))) +
  geom_vline(xintercept = c(0.05, 0.15), linetype = "dotted", colour = "#B0BEC5", linewidth = 0.4) +
  geom_line(aes(group = trait_clean), colour = "#90A4AE", linewidth = 0.55) +
  geom_point(size = 3.0, stroke = 0.85, fill = "white") +
  geom_text(
    aes(label = paste0(n_cs, " CS")),
    nudge_y = ifelse(grepl("^Pooled", diag_long$panel_short), 0.28, -0.28),
    size = 2.35, fontface = "bold", show.legend = FALSE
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
  scale_y_discrete(expand = expansion(mult = c(0.22, 0.22))) +
  labs(
    title = "SuSiE-RSS LD mismatch & credible sets (0/3 replicated)",
    x = "Estimated z-LD mismatch (estimate_s_rss)",
    y = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.04, "cm"), legend.margin = margin(t = -3))

# Panel 3B: Multi-tissue & Cortical Brain QTL + Local UKB-PPP MST1 pQTL Matrix
orig_abf   <- fread(file.path(ext_qtl, "results", "qtl", "qtl_coloc_abf.tsv"))
orig_susie <- fread(file.path(ext_qtl, "results", "qtl", "qtl_coloc_susie.tsv"))
exp_qtl    <- fread(file.path(rev_dir, "results", "r3_5_qtl_expanded", "expanded_19_insample_qtl_coloc_results.tsv"))
mst1_loc   <- fread(file.path(rev_dir, "results", "r3_5_mst1_local", "ukbppp_mst1_local_4gwas_coloc_all_cs.tsv"))

orig_s1e5 <- orig_susie[abs(p12 - 1e-5) < 1e-9 & status == "ok", .(susie_H4 = max(PP.H4, na.rm = TRUE)), by = .(locus, gene_symbol, dataset_label, qtl_type, gwas_trait)]
orig_a1e5 <- orig_abf[abs(p12 - 1e-5) < 1e-9, .(abf_H4 = max(PP.H4, na.rm = TRUE)), by = .(locus, gene_symbol, dataset_label, qtl_type, gwas_trait)]
orig_m <- merge(orig_a1e5, orig_s1e5, by = c("locus", "gene_symbol", "dataset_label", "qtl_type", "gwas_trait"), all = TRUE)

exp_1e5 <- exp_qtl[abs(p12 - 1e-5) < 1e-9, .(
  abf_H4 = max(wakefield_PP.H4, na.rm = TRUE),
  susie_H4 = if (all(is.na(susie_PP.H4))) NA_real_ else max(susie_PP.H4, na.rm = TRUE)
), by = .(locus, gene_symbol, dataset_label, qtl_type, gwas_trait)]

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
  make_group_row(orig_m[locus == "block154" & gene_symbol == "GPR25"], "GPR25 eQTL (CD4+ T / Blood)", "1q32.1"),
  r_pqtl1,
  make_group_row(orig_m[locus == "block464" & gene_symbol == "MST1" & grepl("colon|intestine|ileum|rectum", dataset_label)], "MST1 sQTL/eQTL (Gut mucosa)", "3p21.31"),
  make_group_row(exp_1e5[locus == "block464" & gene_symbol == "MST1" & qtl_type == "sQTL"], "MST1 sQTL (Cortical/limbic, 9 regions)", "3p21.31"),
  r_pqtl2,
  make_group_row(exp_1e5[locus == "block464" & gene_symbol == "GMPPB" & qtl_type == "eQTL"], "GMPPB eQTL (Cortical/limbic, 9 regions)", "3p21.31"),
  make_group_row(orig_m[locus == "block464" & gene_symbol == "GMPPB" & grepl("colon|intestine|amygdala|blood", dataset_label)], "GMPPB eQTL (Gut / Amygdala / Blood)", "3p21.31"),
  make_group_row(exp_1e5[locus == "block1671" & gene_symbol == "FADS1" & qtl_type == "eQTL"], "FADS1 eQTL (DLPFC brain, 3 cohorts)", "11q12.2"),
  make_group_row(orig_m[locus == "block1671" & gene_symbol == "FADS1"], "FADS1 eQTL/sQTL (Gut / Blood / Monocyte)", "11q12.2"),
  make_group_row(exp_1e5[locus == "block1671" & gene_symbol == "TMEM258" & qtl_type == "eQTL"], "TMEM258 eQTL (ROSMAP DLPFC brain)", "11q12.2"),
  make_group_row(orig_m[locus == "block1671" & gene_symbol == "TMEM258"], "TMEM258 eQTL/sQTL (Gut / Amygdala)", "11q12.2")
), fill = TRUE)

# Complete full grid across all 4 GWAS traits so any missing cell shows explicitly
grid_all <- CJ(row_id = unique(mat_rows$row_id), gwas_trait = c("deLange_IBD", "FinnGen_IBD", "FinnGen_DEP", "Howard_DEP"))
comp_lookup <- unique(mat_rows[, .(row_id, compartment)])
mat_full <- merge(grid_all, mat_rows, by = c("row_id", "gwas_trait"), all.x = TRUE)
mat_full[, compartment := NULL]
mat_full <- merge(mat_full, comp_lookup, by = "row_id", all.x = TRUE)

mat_full[, best_H4 := fifelse(!is.na(max_susie_H4), max_susie_H4, fifelse(!is.na(max_abf_H4), max_abf_H4, 0))]
mat_full[, cell_text := fifelse(
  !is.na(max_susie_H4),
  sprintf("%.2f", max_susie_H4),
  fifelse(!is.na(max_abf_H4), sprintf("%.2f*\n(0 CS)", max_abf_H4), "0 CS")
)]
mat_full[, gwas_clean := factor(c(
  "deLange_IBD" = "de Lange\nIBD",
  "FinnGen_IBD" = "FinnGen\nIBD",
  "FinnGen_DEP" = "FinnGen\nDEP",
  "Howard_DEP"  = "Howard\nMDD"
)[gwas_trait], levels = c("de Lange\nIBD", "FinnGen\nIBD", "FinnGen\nDEP", "Howard\nMDD"))]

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
fwrite(mat_full, file.path(pdat_dir, "fig3B_multitissue_qtl_matrix.tsv"), sep = "\t")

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
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(face = "bold", size = 8.4),
    legend.position = "right"
  )

# Panel 3C: Two Low-LD Regulatory Haplotype Modules at 3p21.31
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
    title = "Two low-LD 3p21.31 regulatory modules (cross-module r\u00b2 = 0.07-0.12)",
    x = NULL, y = NULL
  ) +
  theme_pub(8.4) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 7.4),
    axis.text.y = element_text(size = 7.6),
    legend.position = "right"
  )

# Panel 3D: Stratified Cross-Trait Genetic Covariance across 10 Functional Annotations
ann10 <- fread(file.path(ext_ann, "results", "PRIMARY_ANNOTATION_DECISION.tsv"))
ann_clean_map <- c(
  "SuperEnhancer_Hnisz"   = "SuperEnhancer (Hnisz) [q=0.040; 2-s rep P=1.7e-4]",
  "Repressed_Hoffman"     = "Repressed (Hoffman) [q=0.035; 1-s P=0.045 / 2-s P=0.091]",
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
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(width = 0.55), width = 0.25, linewidth = 0.55) +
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
  theme_pub(8.7) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(t = -3))

fig3 <- ((p3A | p3B) + plot_layout(widths = c(1.0, 1.38))) /
        ((p3C | p3D) + plot_layout(widths = c(1.12, 1.26))) +
  plot_layout(heights = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "A")
save_pub_fig(fig3, "Figure_3", w = 15.0, h = 11.4)
cat("Saved Figure_3 successfully.\n")
