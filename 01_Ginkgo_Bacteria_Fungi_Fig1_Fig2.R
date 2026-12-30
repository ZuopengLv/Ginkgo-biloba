#!/usr/bin/env Rscript
# =====================================================================
# 01_Ginkgo_Bacteria_Fungi_Fig1_Fig2.R (最终完整定稿版)
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(microeco)
  library(vegan)
  library(permute)
  library(aplot)
  library(patchwork)
  library(scales)
})

margin    <- ggplot2::margin
select    <- dplyr::select
filter    <- dplyr::filter
summarise <- dplyr::summarise
mutate    <- dplyr::mutate
arrange   <- dplyr::arrange
intersect <- base::intersect

ggplot2::update_geom_defaults("text", list(family = "Helvetica"))

base_dir <- "/Users/zuopenglv/Downloads/同步空间/Ginkgo/Fungi"
if (!file.exists("Bacteria_otu.txt") && dir.exists(base_dir)) setwd(base_dir)

panel_dir <- "results/panels"
tab_dir   <- "results/tables"
dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir,   showWarnings = FALSE, recursive = TRUE)

set.seed(123)
tissue_levels <- c("Leaf", "Stem", "Root")
tissue_cols   <- c(Leaf = "#0EACC9", Stem = "#A184BC", Root = "#E57164")
phylum_cols   <- c("#4DBBD5", "#E64B35", "#00A087", "#3C5488", "#F39B7F",
                   "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85")

theme_ginkgo <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.background       = element_rect(fill = "transparent", color = NA),
      panel.background      = element_rect(fill = "transparent", color = NA),
      legend.background     = element_rect(fill = "transparent", color = NA),
      legend.box.background = element_rect(fill = "transparent", color = NA),
      legend.key            = element_rect(fill = "transparent", color = NA),
      panel.border          = element_rect(fill = NA, color = "#222222", linewidth = 0.45),
      axis.line             = element_blank(),
      axis.ticks            = element_line(color = "#222222", linewidth = 0.35),
      axis.text             = element_text(color = "#1A1A1A"),
      axis.title            = element_text(color = "#1A1A1A", face = "bold"),
      plot.margin           = ggplot2::margin(2, 4, 2, 2, "mm")
    )
}

export_vec <- function(p, name, w_mm, h_mm) {
  pdf_path <- file.path(panel_dir, paste0(name, ".pdf"))
  png_path <- file.path(panel_dir, paste0(name, ".png"))
  grDevices::pdf(pdf_path, width = w_mm / 25.4, height = h_mm / 25.4,
                 family = "Helvetica", useDingbats = FALSE, bg = "transparent")
  tryCatch(print(p), finally = if (grDevices::dev.cur() > 1) grDevices::dev.off())
  ggplot2::ggsave(png_path, p, width = w_mm, height = h_mm, units = "mm",
                  dpi = 300, bg = "transparent")
}

## 修复 Bacterial_tax.txt 末尾空表头 "" 及各列前导空格 " p__..."
read_clean_tax <- function(tax_file) {
  tax <- read.delim(tax_file, sep = "\t", row.names = 1, check.names = FALSE,
                    stringsAsFactors = FALSE, fill = TRUE)
  std_ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  if (ncol(tax) <= 7) {
    colnames(tax) <- std_ranks[seq_len(ncol(tax))]
  } else {
    tax <- tax[, 1:7, drop = FALSE]
    colnames(tax) <- std_ranks
  }
  tax[] <- lapply(tax, function(col) trimws(as.character(col)))
  microeco::tidy_taxonomy(tax)
}

wilcox_letters <- function(values, grp_fac, paired_tree = NULL) {
  lvls <- levels(droplevels(grp_fac))
  is_paired <- !is.null(paired_tree) && all(table(paired_tree) == length(lvls))
  if (is_paired) {
    ord <- order(paired_tree, grp_fac)
    pw <- suppressWarnings(stats::pairwise.wilcox.test(
      values[ord], grp_fac[ord], paired = TRUE, p.adjust.method = "holm", exact = FALSE
    ))
  } else {
    pw <- suppressWarnings(stats::pairwise.wilcox.test(
      values, grp_fac, paired = FALSE, p.adjust.method = "holm", exact = FALSE
    ))
  }
  pmat <- matrix(1, nrow = length(lvls), ncol = length(lvls), dimnames = list(lvls, lvls))
  if (!is.null(pw$p.value)) {
    for (rn in rownames(pw$p.value)) {
      for (cn in colnames(pw$p.value)) {
        val <- pw$p.value[rn, cn]
        if (!is.na(val)) pmat[rn, cn] <- pmat[cn, rn] <- val
      }
    }
  }
  if (requireNamespace("multcompView", quietly = TRUE)) {
    return(multcompView::multcompLetters(pmat, threshold = 0.05)$Letters)
  }
  m <- tapply(values, grp_fac, mean, na.rm = TRUE)[lvls]
  ord_m <- names(sort(m, decreasing = TRUE))
  setNames(letters[seq_along(ord_m)], ord_m)[lvls]
}

ext_meta <- if (file.exists("Sample_metadata.tsv")) {
  read.delim("Sample_metadata.tsv", check.names = FALSE)
} else NULL

read_acc_list    <- list()
permanova_list   <- list()
shannon_stats    <- list()
sensitivity_list <- list()

analyze_kingdom <- function(domain = c("Bacteria", "Fungi"),
                            otu_file, tax_file, grp_file, fig_prefix,
                            rel_abund_cut = 0.00005, rarefy_depth = NULL) {
  domain <- match.arg(domain)
  message(sprintf("=== Analyzing %s ===", domain))
  
  grp <- read.delim(grp_file, sep = "\t", row.names = 1, check.names = FALSE)
  otu <- read.delim(otu_file, sep = "\t", row.names = 1, check.names = FALSE)
  tax <- read_clean_tax(tax_file)
  
  if (!is.null(ext_meta) && "Sample" %in% colnames(ext_meta)) {
    m_sub <- ext_meta[match(rownames(grp), ext_meta$Sample), , drop = FALSE]
    for (col_m in base::setdiff(colnames(m_sub), "Sample")) {
      if (!all(is.na(m_sub[[col_m]]))) grp[[col_m]] <- m_sub[[col_m]]
    }
  }
  
  grp_col <- if ("Organ" %in% colnames(grp)) "Organ" else if ("group" %in% colnames(grp)) "group" else colnames(grp)[1]
  grp[[grp_col]] <- factor(grp[[grp_col]], levels = base::intersect(tissue_levels, unique(grp[[grp_col]])))
  
  has_site <- "Site" %in% colnames(grp) && length(unique(na.omit(grp$Site))) > 1
  has_tree <- "Tree_ID" %in% colnames(grp) && length(unique(na.omit(grp$Tree_ID))) > 1
  if (has_site) grp$Site    <- factor(grp$Site)
  if (has_tree) grp$Tree_ID <- factor(grp$Tree_ID)
  
  mt <- microeco::microtable$new(sample_table = grp, otu_table = otu, tax_table = tax)
  mt$tidy_dataset()
  raw_reads <- mt$sample_sums()
  cat(sprintf("  [%s 原始 Reads] %s\n", domain,
              paste(names(raw_reads), raw_reads, sep = "=", collapse = ", ")))
  
  ## 1) 目标界过滤（剔除 Unassigned、线粒体/叶绿体及真菌表中的 Protista/Cercozoa）
  if (domain == "Bacteria") {
    mt$tax_table <- mt$tax_table[grepl("Bacteria|Archaea", mt$tax_table$Kingdom, ignore.case = TRUE), , drop = FALSE]
    mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))
  } else {
    mt$tax_table <- mt$tax_table[grepl("Fungi", mt$tax_table$Kingdom, ignore.case = TRUE), , drop = FALSE]
  }
  mt$tidy_dataset()
  target_reads <- mt$sample_sums()
  
  ## 2) < 0.005% 低丰度过滤
  mt$filter_taxa(rel_abund = rel_abund_cut)
  mt$tidy_dataset()
  filt_reads <- mt$sample_sums()
  
  ## 3) 抽平前敏感性基准（未抽平相对丰度 PERMANOVA 与 Shannon，回应 Comment 5）
  unrare_rel <- sweep(as.matrix(mt$otu_table), 2, filt_reads, "/")
  unrare_bc  <- vegan::vegdist(t(unrare_rel), method = "bray")
  unrare_ad  <- vegan::adonis2(stats::as.formula(paste("unrare_bc ~", grp_col)),
                               data = mt$sample_table[colnames(unrare_rel), , drop = FALSE],
                               permutations = 999)
  unrare_sh  <- vegan::diversity(t(as.matrix(mt$otu_table)), index = "shannon")
  unrare_kwp <- suppressWarnings(stats::kruskal.test(unrare_sh ~ mt$sample_table[names(unrare_sh), grp_col])$p.value)
  
  ## 4) 抽平
  depth_use <- if (!is.null(rarefy_depth)) rarefy_depth else min(filt_reads)
  message(sprintf("  %s min_filt_depth=%d -> rarefy_depth=%d", domain, min(filt_reads), depth_use))
  mt$rarefy_samples(sample.size = depth_use)
  mt$tidy_dataset()
  mt$cal_abund()
  mt$cal_alphadiv(PD = FALSE)
  mt$cal_betadiv(unifrac = FALSE)
  
  read_acc_list[[domain]] <<- tibble(
    Marker                = domain,
    Sample                = names(raw_reads),
    Organ                 = as.character(mt$sample_table[names(raw_reads), grp_col]),
    Raw_reads             = as.numeric(raw_reads),
    After_target_filter   = as.numeric(target_reads[names(raw_reads)]),
    After_0.005pct_filter = as.numeric(filt_reads[names(raw_reads)]),
    Retained_pct          = round(100 * After_0.005pct_filter / pmax(Raw_reads, 1), 2),
    Rarefied_depth        = depth_use
  )
  
  write.table(mt$otu_table,    file.path(tab_dir, paste0("Rarefied_OTU_", domain, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
  write.table(mt$tax_table,    file.path(tab_dir, paste0("Filtered_Tax_", domain, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
  write.table(mt$sample_table, file.path(tab_dir, paste0("Metadata_",     domain, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
  
  ## -------- Panel a: Phylum 组成柱状图 --------
  t_ab  <- microeco::trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 8)
  ab_df <- t_ab$data_abund |>
    dplyr::mutate(
      Tissue = factor(mt$sample_table[as.character(Sample), grp_col], levels = tissue_levels),
      Taxa   = as.character(Taxonomy)
    )
  taxa_lvls <- unique(ab_df$Taxa)
  non_other <- base::setdiff(taxa_lvls, "Others")
  ab_df$Taxa <- factor(ab_df$Taxa, levels = c(if ("Others" %in% taxa_lvls) "Others", non_other))
  pal_phy <- setNames(
    c(if ("Others" %in% taxa_lvls) "#CCCCCC", rep(phylum_cols, length.out = length(non_other))),
    levels(ab_df$Taxa)
  )
  
  p_a <- ggplot(ab_df, aes(x = Sample, y = Abundance, fill = Taxa)) +
    geom_col(width = 0.85, color = "white", linewidth = 0.15) +
    facet_wrap(~ Tissue, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = pal_phy, name = "Phylum") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Relative abundance (%)") +
    guides(fill = guide_legend(ncol = 1, keywidth = unit(2.6, "mm"), keyheight = unit(2.6, "mm"))) +
    theme_ginkgo(8.2) +
    theme(
      axis.text.x      = element_blank(),
      axis.ticks.x     = element_blank(),
      strip.background = element_rect(fill = scales::alpha("#FFFFFF", 0.55), color = "#CCCCCC", linewidth = 0.4),
      strip.text       = element_text(face = "bold", size = 7.5),
      legend.text      = element_text(size = 6.2),
      legend.title     = element_text(size = 6.8, face = "bold")
    )
  
  ## -------- Panel b: 差异纲 (支持配对 Friedman / Kruskal-Wallis + BH-FDR) --------
  cls_mat <- as.matrix(mt$taxa_abund$Class)
  if (max(cls_mat, na.rm = TRUE) <= 1.01) cls_mat <- cls_mat * 100
  samp_meta <- mt$sample_table[colnames(cls_mat), , drop = FALSE]
  samp_grp  <- samp_meta[[grp_col]]
  
  short_names <- sub("^c__", "", sub("^.*(?:\\||;)c__", "", rownames(cls_mat)))
  keep_cls <- !grepl("unclassified|^$|uncultured|Incertae|unidentified", short_names, ignore.case = TRUE) &
    rowMeans(cls_mat, na.rm = TRUE) >= 0.1 &
    rowSums(cls_mat > 0, na.rm = TRUE) >= 4
  cls_filt <- cls_mat[keep_cls, , drop = FALSE]
  if (nrow(cls_filt) < 3) cls_filt <- cls_mat
  
  use_friedman <- has_tree && all(table(samp_meta$Tree_ID) == length(levels(droplevels(samp_grp))))
  kw_res <- apply(cls_filt, 1, function(x) {
    if (sd(x, na.rm = TRUE) == 0) return(1.0)
    if (use_friedman) suppressWarnings(stats::friedman.test(x, samp_grp, samp_meta$Tree_ID)$p.value)
    else suppressWarnings(stats::kruskal.test(x ~ samp_grp)$p.value)
  })
  
  kw_df <- tibble(
    Taxon    = rownames(cls_filt),
    ShortTax = sub("^c__", "", sub("^.*(?:\\||;)c__", "", rownames(cls_filt))),
    Test     = if (use_friedman) "Friedman" else "Kruskal-Wallis",
    p        = as.numeric(kw_res),
    p_adj    = stats::p.adjust(as.numeric(kw_res), method = "BH"),
    mean_ab  = rowMeans(cls_filt, na.rm = TRUE)
  ) |>
    dplyr::arrange(p_adj, p, dplyr::desc(mean_ab))
  
  write.csv(kw_df, file.path(tab_dir, paste0(fig_prefix, "_", domain, "_Class_diff_BH.csv")), row.names = FALSE)
  
  sig_taxa <- kw_df |> dplyr::filter(p_adj < 0.05) |> dplyr::slice_head(n = 10)
  if (nrow(sig_taxa) < 3) sig_taxa <- kw_df |> dplyr::filter(p < 0.05) |> dplyr::slice_head(n = 10)
  if (nrow(sig_taxa) < 3) sig_taxa <- kw_df |> dplyr::slice_head(n = 8)
  
  diff_long <- cls_filt[sig_taxa$Taxon, , drop = FALSE] |>
    as.data.frame() |>
    rownames_to_column("Taxon") |>
    pivot_longer(-Taxon, names_to = "Sample", values_to = "Abund") |>
    dplyr::mutate(Tissue = factor(mt$sample_table[Sample, grp_col], levels = tissue_levels)) |>
    dplyr::left_join(sig_taxa |> dplyr::select(Taxon, ShortTax, p, p_adj), by = "Taxon") |>
    dplyr::group_by(ShortTax, Tissue, p, p_adj) |>
    dplyr::summarise(m = mean(Abund), se = sd(Abund) / sqrt(n()), .groups = "drop") |>
    dplyr::mutate(ShortTax = factor(ShortTax, levels = rev(unique(sig_taxa$ShortTax))))
  
  p_lbls <- sig_taxa |>
    dplyr::distinct(ShortTax, .keep_all = TRUE) |>
    dplyr::mutate(
      ShortTax = factor(ShortTax, levels = rev(unique(sig_taxa$ShortTax))),
      plab     = sprintf("P=%.3f, q=%.3f", p, p_adj)
    )
  xmax_b <- max(diff_long$m + diff_long$se, na.rm = TRUE)
  
  p_b <- ggplot(diff_long, aes(x = m, y = ShortTax, fill = Tissue)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "#222222", linewidth = 0.2) +
    geom_errorbar(aes(xmin = pmax(0, m - se), xmax = m + se),
                  position = position_dodge(width = 0.72), width = 0.25, linewidth = 0.25) +
    geom_text(data = p_lbls, aes(x = xmax_b * 1.06, y = ShortTax, label = plab),
              inherit.aes = FALSE, hjust = 0, size = 1.9, color = "#222222") +
    scale_fill_manual(values = tissue_cols, name = NULL) +
    scale_x_continuous(limits = c(0, xmax_b * 1.56), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Relative abundance (%)", y = NULL) +
    theme_ginkgo(8.0) +
    theme(legend.position = "top", legend.key.size = unit(2.8, "mm"),
          axis.text.y = element_text(size = 6.3, face = "italic"))
  
  ## -------- Panel c: Alpha Shannon --------
  alpha_df <- mt$alpha_diversity |>
    rownames_to_column("Sample") |>
    dplyr::mutate(Tissue = factor(mt$sample_table[Sample, grp_col], levels = tissue_levels))
  if (has_site) alpha_df$Site    <- mt$sample_table[alpha_df$Sample, "Site"]
  if (has_tree) alpha_df$Tree_ID <- mt$sample_table[alpha_df$Sample, "Tree_ID"]
  
  lmm_p <- NA_real_
  if (has_tree && requireNamespace("lme4", quietly = TRUE)) {
    f_lmm <- if (has_site) Shannon ~ Tissue + Site + (1 | Site:Tree_ID) else Shannon ~ Tissue + (1 | Tree_ID)
    mod_s <- tryCatch(lme4::lmer(f_lmm, data = alpha_df), error = function(e) NULL)
    if (!is.null(mod_s) && requireNamespace("lmerTest", quietly = TRUE)) {
      lmm_p <- stats::anova(lmerTest::as_lmerModLmerTest(mod_s))["Tissue", "Pr(>F)"]
    }
  }
  kw_alpha_p <- suppressWarnings(stats::kruskal.test(Shannon ~ Tissue, data = alpha_df)$p.value)
  lets <- wilcox_letters(alpha_df$Shannon, alpha_df$Tissue,
                         paired_tree = if (has_tree) alpha_df$Tree_ID else NULL)
  
  shannon_stats[[domain]] <<- tibble(
    Domain = domain, n = nrow(alpha_df),
    LMM_Organ_P = lmm_p, KW_Organ_P = kw_alpha_p,
    Letters = paste(names(lets), lets, sep = "=", collapse = "; ")
  )
  
  let_df <- alpha_df |>
    dplyr::group_by(Tissue) |>
    dplyr::summarise(y_top = max(Shannon, na.rm = TRUE), .groups = "drop") |>
    dplyr::mutate(letter = unname(lets[as.character(Tissue)]),
                  y_pos  = y_top + 0.08 * diff(range(alpha_df$Shannon)))
  
  p_c <- ggplot(alpha_df, aes(x = Tissue, y = Shannon, color = Tissue, fill = Tissue)) +
    geom_boxplot(width = 0.48, alpha = 0.22, outlier.shape = NA, linewidth = 0.45) +
    geom_jitter(width = 0.14, size = 1.6, alpha = 0.85) +
    geom_text(data = let_df, aes(x = Tissue, y = y_pos, label = letter),
              inherit.aes = FALSE, size = 3.0, fontface = "bold", color = "#1A1A1A") +
    scale_color_manual(values = tissue_cols) +
    scale_fill_manual(values = tissue_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
    labs(x = NULL, y = "Shannon index") +
    theme_ginkgo(8.5) +
    theme(legend.position = "none")
  
  ## -------- Panel d: Bray-Curtis PCoA + PERMANOVA --------
  tb <- microeco::trans_beta$new(dataset = mt, group = grp_col, measure = "bray")
  tryCatch(tb$cal_ordination(method = "PCoA"), error = function(e) tb$cal_ordination(ordination = "PCoA"))
  
  bc_dist <- as.dist(mt$beta_diversity$bray)
  meta_bc <- mt$sample_table[labels(bc_dist), , drop = FALSE]
  if (has_tree && has_site) {
    perm_h  <- permute::how(blocks = meta_bc$Tree_ID, nperm = 999)
    ad_res  <- vegan::adonis2(stats::as.formula(paste("bc_dist ~ Site +", grp_col)),
                              data = meta_bc, permutations = perm_h, by = "margin")
    idx_org <- which(rownames(ad_res) == grp_col)
    perm_note <- "tree-restricted"
  } else if (has_tree) {
    perm_h  <- permute::how(blocks = meta_bc$Tree_ID, nperm = 999)
    ad_res  <- vegan::adonis2(stats::as.formula(paste("bc_dist ~", grp_col)),
                              data = meta_bc, permutations = perm_h)
    idx_org <- 1
    perm_note <- "tree-restricted"
  } else {
    ad_res  <- vegan::adonis2(stats::as.formula(paste("bc_dist ~", grp_col)),
                              data = meta_bc, permutations = 999)
    idx_org <- 1
    perm_note <- "unrestricted"
  }
  
  permanova_list[[domain]] <<- as.data.frame(ad_res) |>
    rownames_to_column("Term") |>
    dplyr::mutate(Domain = domain, Design = perm_note)
  
  sensitivity_list[[domain]] <<- tibble(
    Domain                = domain,
    Rarefied_Depth        = depth_use,
    Rarefied_Shannon_KWP  = round(kw_alpha_p, 5),
    Unrarefied_Shannon_KWP = round(unrare_kwp, 5),
    Rarefied_PERMANOVA_R2 = round(ad_res$R2[idx_org], 4),
    Rarefied_PERMANOVA_P  = round(ad_res$`Pr(>F)`[idx_org], 4),
    Unrarefied_PERMANOVA_R2 = round(unrare_ad$R2[1], 4),
    Unrarefied_PERMANOVA_P  = round(unrare_ad$`Pr(>F)`[1], 4)
  )
  
  perm_txt <- sprintf("PERMANOVA (%s): R2 = %.2f, P = %.3f",
                      perm_note, ad_res$R2[idx_org], ad_res$`Pr(>F)`[idx_org])
  
  ord_sc  <- tb$res_ordination$scores
  pc_cols <- colnames(ord_sc)[1:2]
  te <- microeco::trans_env$new(dataset = mt, add_data = ord_sc[, 1:2, drop = FALSE])
  tryCatch(te$cal_diff(group = grp_col, method = "KW"),
           error = function(e) te$cal_diff(group = grp_col, method = "anova"))
  
  cols_vec <- unname(tissue_cols[levels(mt$sample_table[[grp_col]])])
  p_ord <- tb$plot_ordination(
    plot_color = grp_col, plot_shape = grp_col,
    plot_type = c("point", "ellipse"), color_values = cols_vec
  ) +
    labs(subtitle = perm_txt, color = NULL, shape = NULL) +
    theme_ginkgo(8.0) +
    theme(plot.subtitle = element_text(size = 6.2, hjust = 0.5, face = "italic"),
          legend.position = "right", legend.key.size = unit(3.0, "mm"),
          legend.text = element_text(size = 6.5),
          plot.margin = ggplot2::margin(1, 2, 1, 1, "mm"))
  
  p_pc1 <- te$plot_diff(measure = pc_cols[1], add_sig = TRUE, color_values = cols_vec) +
    coord_flip() + theme_ginkgo(7.2) +
    theme(legend.position = "none", axis.title = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = ggplot2::margin(1, 2, 0, 1, "mm"))
  
  p_pc2 <- te$plot_diff(measure = pc_cols[2], add_sig = TRUE, color_values = cols_vec) +
    theme_ginkgo(7.2) +
    theme(legend.position = "none", axis.title = element_blank(),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_blank(),
          plot.margin = ggplot2::margin(1, 1, 1, 0, "mm"))
  
  p_d <- p_ord |> aplot::insert_top(p_pc1, height = 0.22) |> aplot::insert_right(p_pc2, width = 0.22)
  
  export_vec(p_a, paste0(fig_prefix, "a_phylum"),  84, 72)
  export_vec(p_b, paste0(fig_prefix, "b_diff"),    92, 72)
  export_vec(p_c, paste0(fig_prefix, "c_shannon"), 84, 70)
  export_vec(p_d, paste0(fig_prefix, "d_pcoa"),    92, 70)
  
  alpha_df |> dplyr::mutate(Type = domain) |> dplyr::select(Sample, SampleParts = Tissue, Type, Shannon)
}

shannon_bac <- analyze_kingdom("Bacteria", "Bacteria_otu.txt", "Bacterial_tax.txt", "Bacteria_group.txt", "Fig1")
shannon_fun <- analyze_kingdom("Fungi",    "Fungi_otu.txt",    "Fungi_tax.txt",    "Fungi_group.txt",    "Fig2")

write.csv(dplyr::bind_rows(shannon_bac, shannon_fun), file.path(tab_dir, "alpha_shannon_combined.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(read_acc_list),            file.path(tab_dir, "Supplementary_Read_Accounting.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(permanova_list),           file.path(tab_dir, "Fig1d_2d_PERMANOVA_summary.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(shannon_stats),            file.path(tab_dir, "Fig1c_2c_Shannon_stats.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(sensitivity_list),         file.path(tab_dir, "Fig1_2_Sensitivity_Rarefied_vs_Relative.csv"), row.names = FALSE)

pkgs <- c("dplyr", "tidyverse", "vegan", "microeco", "Hmisc", "igraph", "ggsignif", "patchwork", "lme4")
ver_df <- tibble(
  Component = c("R", pkgs),
  Version   = c(R.version.string, vapply(pkgs, function(pk)
    if (requireNamespace(pk, quietly = TRUE)) as.character(packageVersion(pk)) else "not_installed", character(1)))
)
write.csv(ver_df, file.path(tab_dir, "R_environment_versions.csv"), row.names = FALSE)
message("01 done.")