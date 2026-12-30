#!/usr/bin/env Rscript
# =====================================================================
# 02_Ginkgo_AVD_Fig3.R (最终完整定稿版)
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(scales)
})

margin    <- ggplot2::margin
select    <- dplyr::select
filter    <- dplyr::filter
summarise <- dplyr::summarise
mutate    <- dplyr::mutate
intersect <- base::intersect

ggplot2::update_geom_defaults("text", list(family = "Helvetica"))

base_dir <- "/Users/zuopenglv/Downloads/同步空间/Ginkgo/Fungi"
if (!file.exists("Bacteria_otu.txt") && dir.exists(base_dir)) setwd(base_dir)

panel_dir <- "results/panels"
tab_dir   <- "results/tables"
dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir,   showWarnings = FALSE, recursive = TRUE)

tissue_levels <- c("Leaf", "Stem", "Root")
tissue_cols   <- c(Leaf = "#0EACC9", Stem = "#A184BC", Root = "#E57164")

theme_ginkgo <- function(base_size = 8.8) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.background   = element_rect(fill = "transparent", color = NA),
      panel.background  = element_rect(fill = "transparent", color = NA),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key        = element_rect(fill = "transparent", color = NA),
      panel.border      = element_rect(fill = NA, color = "#222222", linewidth = 0.45),
      strip.background  = element_rect(fill = scales::alpha("#FFFFFF", 0.55), color = "#CCCCCC", linewidth = 0.4),
      strip.text        = element_text(face = "bold", size = 8.0),
      axis.line         = element_blank(),
      axis.ticks        = element_line(color = "#222222", linewidth = 0.35),
      axis.text         = element_text(color = "#1A1A1A"),
      axis.title        = element_text(color = "#1A1A1A", face = "bold"),
      plot.margin       = ggplot2::margin(2, 4, 2, 2, "mm")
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

ng_log <- list()

calc_within_group_avd <- function(domain, raw_otu_file, raw_grp_file) {
  rare_otu_f <- file.path(tab_dir, paste0("Rarefied_OTU_", domain, ".tsv"))
  rare_grp_f <- file.path(tab_dir, paste0("Metadata_", domain, ".tsv"))
  
  if (file.exists(rare_otu_f) && file.exists(rare_grp_f)) {
    otu <- as.matrix(read.delim(rare_otu_f, row.names = 1, check.names = FALSE))
    grp <- read.delim(rare_grp_f, row.names = 1, check.names = FALSE)
  } else {
    otu <- as.matrix(read.table(raw_otu_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))
    grp <- read.table(raw_grp_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
    set.seed(123)
    otu <- t(vegan::rrarefy(t(otu), sample = min(colSums(otu))))
  }
  
  grp_col <- if ("Organ" %in% colnames(grp)) "Organ" else if ("group" %in% colnames(grp)) "group" else colnames(grp)[1]
  common  <- base::intersect(colnames(otu), rownames(grp))
  otu     <- otu[, common, drop = FALSE]
  grp     <- grp[common, , drop = FALSE]
  rel     <- sweep(otu, 2, colSums(otu), "/")
  
  has_site <- "Site" %in% colnames(grp) && length(unique(na.omit(grp$Site))) > 1
  if (has_site && min(table(grp[[grp_col]], grp$Site)) >= 3) {
    grp_vec <- paste(grp[[grp_col]], grp$Site, sep = "__")
    grp_def <- "Organ_x_Site"
  } else {
    grp_vec <- as.character(grp[[grp_col]])
    grp_def <- "Organ"
  }
  
  out_rows <- list()
  for (g_name in unique(grp_vec)) {
    s_idx <- common[grp_vec == g_name]
    sub   <- rel[, s_idx, drop = FALSE]
    if (length(s_idx) < 2) next
    r_mean <- rowMeans(sub)
    r_sd   <- apply(sub, 1, sd)
    keep   <- is.finite(r_sd) & r_sd > 0
    sub_k  <- sub[keep, , drop = FALSE]
    ng     <- nrow(sub_k)
    
    vd_mat <- abs(sub_k - r_mean[keep]) / r_sd[keep]
    avd_g  <- colSums(vd_mat) / ng
    
    ng_log[[paste(domain, g_name)]] <<- tibble(
      Domain = domain, Group_Def = grp_def, Group = g_name,
      n_samples = length(s_idx), Retained_OTUs_ng = ng
    )
    out_rows[[g_name]] <- tibble(
      Sample      = s_idx,
      SampleParts = as.character(grp[s_idx, grp_col]),
      Type        = domain,
      AVD         = as.numeric(avd_g[s_idx]),
      Shannon_raw = as.numeric(vegan::diversity(t(otu[, s_idx, drop = FALSE]), index = "shannon"))
    )
  }
  dplyr::bind_rows(out_rows)
}

avd_df <- dplyr::bind_rows(
  calc_within_group_avd("Bacteria", "Bacteria_otu.txt", "Bacteria_group.txt"),
  calc_within_group_avd("Fungi",    "Fungi_otu.txt",    "Fungi_group.txt")
)

sh_file <- file.path(tab_dir, "alpha_shannon_combined.csv")
if (file.exists(sh_file)) {
  sh_tab <- read.csv(sh_file, check.names = FALSE)
  avd_df <- avd_df |>
    dplyr::left_join(sh_tab |> dplyr::select(Sample, Type, Shannon), by = c("Sample", "Type")) |>
    dplyr::mutate(Shannon = ifelse(is.na(Shannon), Shannon_raw, Shannon))
} else {
  avd_df <- avd_df |> dplyr::mutate(Shannon = Shannon_raw)
}

avd_df <- avd_df |>
  dplyr::filter(SampleParts %in% tissue_levels) |>
  dplyr::mutate(
    SampleParts = factor(SampleParts, levels = tissue_levels),
    Type        = factor(Type, levels = c("Bacteria", "Fungi"))
  )

write.csv(avd_df, file.path(tab_dir, "AVD_Shannon_within_group.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(ng_log), file.path(tab_dir, "Fig3_AVD_retained_OTUs_ng.csv"), row.names = FALSE)

avd_rng <- diff(range(avd_df$AVD, na.rm = TRUE))
p3a_tests <- avd_df |>
  dplyr::group_by(SampleParts) |>
  dplyr::summarise(
    n_bact   = sum(Type == "Bacteria"),
    n_fungi  = sum(Type == "Fungi"),
    mean_b   = mean(AVD[Type == "Bacteria"]),
    mean_f   = mean(AVD[Type == "Fungi"]),
    p_wilcox = suppressWarnings(stats::wilcox.test(AVD ~ Type, exact = FALSE)$p.value),
    y_max    = max(AVD, na.rm = TRUE),
    .groups  = "drop"
  ) |>
  dplyr::mutate(
    p_txt = ifelse(p_wilcox < 0.001, "italic(P) < 0.001", sprintf("italic(P) == %.3f", p_wilcox)),
    y_bar = y_max + 0.09 * avd_rng,
    y_lbl = y_max + 0.14 * avd_rng
  )

write.csv(p3a_tests, file.path(tab_dir, "Fig3a_AVD_Wilcoxon_stats.csv"), row.names = FALSE)

p3a <- ggplot(avd_df, aes(x = Type, y = AVD, fill = SampleParts, alpha = Type)) +
  geom_violin(trim = FALSE, color = "#222222", linewidth = 0.4) +
  geom_boxplot(width = 0.18, fill = "white", alpha = 0.9, outlier.shape = NA, linewidth = 0.35) +
  geom_jitter(aes(color = SampleParts), width = 0.08, size = 1.4, alpha = 0.85, show.legend = FALSE) +
  geom_segment(data = p3a_tests, aes(x = 1, xend = 2, y = y_bar, yend = y_bar),
               inherit.aes = FALSE, linewidth = 0.35, color = "#222222") +
  geom_text(data = p3a_tests, aes(x = 1.5, y = y_lbl, label = p_txt),
            inherit.aes = FALSE, parse = TRUE, size = 2.6, color = "#1A1A1A") +
  facet_wrap(~ SampleParts, nrow = 1) +
  scale_fill_manual(values = tissue_cols, guide = "none") +
  scale_color_manual(values = tissue_cols, guide = "none") +
  scale_alpha_manual(values = c(Bacteria = 0.45, Fungi = 0.85), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.24))) +
  labs(x = NULL, y = "Average variation degree (AVD)") +
  theme_ginkgo(8.5)

export_vec(p3a, "Fig3a_AVD_violin", 173, 62)

reg_stats <- list()
plot_avd_lm <- function(domain_name, xlab_txt) {
  d <- avd_df |> dplyr::filter(Type == domain_name, is.finite(AVD), is.finite(Shannon))
  lm_lbl <- d |>
    dplyr::group_by(SampleParts) |>
    dplyr::summarise(
      n     = n(),
      slope = coef(lm(AVD ~ Shannon))[2],
      R2    = summary(lm(AVD ~ Shannon))$r.squared,
      pval  = summary(lm(AVD ~ Shannon))$coefficients[2, 4],
      .groups = "drop"
    ) |>
    dplyr::mutate(Domain = domain_name, lbl = sprintf("R² = %.2f, P = %.3f", R2, pval))
  reg_stats[[domain_name]] <<- lm_lbl
  
  ggplot(d, aes(x = Shannon, y = AVD, color = SampleParts, fill = SampleParts)) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.20, linewidth = 0.75) +
    geom_point(size = 2.0, alpha = 0.88) +
    geom_text(data = lm_lbl, aes(x = Inf, y = Inf, label = lbl),
              inherit.aes = FALSE, hjust = 1.06, vjust = 1.4,
              size = 2.6, fontface = "italic", color = "#1A1A1A") +
    facet_wrap(~ SampleParts, nrow = 1, scales = "free") +
    scale_color_manual(values = tissue_cols, guide = "none") +
    scale_fill_manual(values = tissue_cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.22))) +
    labs(x = xlab_txt, y = "Average variation degree (AVD)") +
    theme_ginkgo(8.5)
}

p3b <- plot_avd_lm("Bacteria", "Bacterial Shannon index")
p3c <- plot_avd_lm("Fungi",    "Fungal Shannon index")

write.csv(dplyr::bind_rows(reg_stats), file.path(tab_dir, "Fig3bc_AVD_Shannon_lm_stats.csv"), row.names = FALSE)
export_vec(p3b, "Fig3b_AVD_vs_BactShannon", 173, 54)
export_vec(p3c, "Fig3c_AVD_vs_FungiShannon", 173, 54)
message("02_Ginkgo_AVD_Fig3.R done.")