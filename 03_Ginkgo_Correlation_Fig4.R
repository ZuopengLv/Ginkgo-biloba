#!/usr/bin/env Rscript
# =====================================================================
# 03_Ginkgo_Correlation_Fig4.R (最终完整定稿版)
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
})

margin    <- ggplot2::margin
select    <- dplyr::select
filter    <- dplyr::filter
intersect <- base::intersect

ggplot2::update_geom_defaults("text", list(family = "Helvetica"))

base_dir <- "/Users/zuopenglv/Downloads/同步空间/Ginkgo/Corr"
if (!file.exists("bacteria-cor.txt") && dir.exists(base_dir)) setwd(base_dir)

out_root  <- if (dir.exists("../Fungi/results")) "../Fungi/results" else "../results"
panel_dir <- file.path(out_root, "panels")
tab_dir   <- file.path(out_root, "tables")
dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir,   showWarnings = FALSE, recursive = TRUE)

export_vec <- function(p, name, w_mm, h_mm) {
  pdf_path <- file.path(panel_dir, paste0(name, ".pdf"))
  png_path <- file.path(panel_dir, paste0(name, ".png"))
  grDevices::pdf(pdf_path, width = w_mm / 25.4, height = h_mm / 25.4,
                 family = "Helvetica", useDingbats = FALSE, bg = "transparent")
  tryCatch(print(p), finally = if (grDevices::dev.cur() > 1) grDevices::dev.off())
  ggplot2::ggsave(png_path, p, width = w_mm, height = h_mm, units = "mm",
                  dpi = 300, bg = "transparent")
}

bact_raw  <- read.table("bacteria-cor.txt", row.names = 1, header = TRUE, check.names = FALSE)
fungi_raw <- read.table("fungi-cor.txt",    row.names = 1, header = TRUE, check.names = FALSE)

common_samp <- base::intersect(rownames(bact_raw), rownames(fungi_raw))
bact_raw    <- bact_raw[common_samp, , drop = FALSE]
fungi_raw   <- fungi_raw[common_samp, , drop = FALSE]

metab_exact <- c(
  "alcohol", "alcohols", "aromatics", "other", "others", "aldehyde", "aldehydes",
  "acid", "acids", "terpene", "terpenes", "hydrocarbon", "hydrocarbons",
  "ketone", "ketones", "heterocycle", "heterocycles", "sterol", "sterols",
  "ester", "esters", "total_flavonoids", "ginkgolide_a", "ginkgolide_b", "ginkgolide_c"
)
metab_cols_b <- colnames(bact_raw)[tolower(colnames(bact_raw)) %in% metab_exact]
metab_cols_f <- colnames(fungi_raw)[tolower(colnames(fungi_raw)) %in% metab_exact]
metab_cols   <- base::union(metab_cols_b, metab_cols_f)

bact_mat <- bact_raw[, base::setdiff(colnames(bact_raw), base::union(metab_cols, colnames(fungi_raw))), drop = FALSE]
if (ncol(bact_mat) == 0) bact_mat <- bact_raw[, base::setdiff(colnames(bact_raw), metab_cols), drop = FALSE]

non_fungal <- c("unidentified_Cercozoa", "Cercozoa")
fungi_keep <- base::setdiff(colnames(fungi_raw), c(metab_cols, non_fungal))
if (any(colnames(fungi_raw) %in% non_fungal)) {
  message("[已剔除非真菌类群]: ", paste(base::intersect(colnames(fungi_raw), non_fungal), collapse = ", "))
}
fungi_mat <- fungi_raw[, fungi_keep, drop = FALSE]
metab_mat <- if (length(metab_cols_b) > 0) bact_raw[, metab_cols_b, drop = FALSE] else fungi_raw[, metab_cols_f, drop = FALSE]
if (ncol(metab_mat) > 0) colnames(metab_mat) <- sub("^(.)", "\\U\\1", colnames(metab_mat), perl = TRUE)

leaf_rows <- rownames(metab_mat)[rowSums(!is.na(metab_mat) & metab_mat != 0) > 0]
grp_cand  <- file.path(out_root, "..", "Bacteria_group.txt")
if (file.exists(grp_cand)) {
  g_tab <- read.delim(grp_cand, row.names = 1, check.names = FALSE)
  g_col <- if ("Organ" %in% colnames(g_tab)) "Organ" else colnames(g_tab)[1]
  leaf_by_grp <- rownames(g_tab)[tolower(g_tab[[g_col]]) == "leaf"]
  if (length(base::intersect(leaf_rows, leaf_by_grp)) >= 3) {
    leaf_rows <- base::intersect(leaf_rows, leaf_by_grp)
  }
} else if (any(grepl("leaf|^L", leaf_rows, ignore.case = TRUE))) {
  leaf_rows <- leaf_rows[grepl("leaf|^L", leaf_rows, ignore.case = TRUE)]
}

cat(sprintf("样本数核查 -> Fig4a: n = %d | Fig4b/4c (叶片): n = %d\n",
            length(common_samp), length(leaf_rows)))
if (length(leaf_rows) <= 4) {
  warning(sprintf("当前叶片样本量 n = %d：双侧 Spearman 最小 P = %.4f，Holm 校正后不可能出现 P < 0.05；如欲呈现显著叶片关联，请使用完整叶片表 (n = 20)。",
                  length(leaf_rows), 2 / factorial(length(leaf_rows))))
}

calc_spearman_holm <- function(X, Y, prefix_tag) {
  if (ncol(X) == 0 || ncol(Y) == 0 || nrow(X) < 3) return(NULL)
  nx <- ncol(X); ny <- ncol(Y)
  r_mat <- p_mat <- matrix(NA_real_, nrow = nx, ncol = ny, dimnames = list(colnames(X), colnames(Y)))
  for (i in seq_len(nx)) {
    for (j in seq_len(ny)) {
      ct <- suppressWarnings(stats::cor.test(as.numeric(X[, i]), as.numeric(Y[, j]),
                                             method = "spearman", exact = FALSE))
      r_mat[i, j] <- unname(ct$estimate)
      p_mat[i, j] <- ct$p.value
    }
  }
  q_mat <- matrix(stats::p.adjust(as.vector(p_mat), method = "holm"),
                  nrow = nx, ncol = ny, dimnames = dimnames(p_mat))
  
  write.csv(r_mat, file.path(tab_dir, paste0(prefix_tag, "_Spearman_r.csv")))
  write.csv(p_mat, file.path(tab_dir, paste0(prefix_tag, "_raw_p.csv")))
  write.csv(q_mat, file.path(tab_dir, paste0(prefix_tag, "_Holm_padj.csv")))
  
  df_r <- as.data.frame(as.table(r_mat), stringsAsFactors = FALSE); names(df_r) <- c("Row", "Col", "rho")
  df_p <- as.data.frame(as.table(p_mat), stringsAsFactors = FALSE); names(df_p) <- c("Row", "Col", "p_raw")
  df_q <- as.data.frame(as.table(q_mat), stringsAsFactors = FALSE); names(df_q) <- c("Row", "Col", "padj")
  
  out <- df_r |>
    dplyr::left_join(df_p, by = c("Row", "Col")) |>
    dplyr::left_join(df_q, by = c("Row", "Col")) |>
    dplyr::mutate(
      Matrix = prefix_tag, n = nrow(X),
      star = dplyr::case_when(is.na(padj) ~ "", padj < 0.001 ~ "***",
                              padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ ""),
      Row = factor(Row, levels = rev(rownames(r_mat))),
      Col = factor(Col, levels = colnames(r_mat)),
      txt_col = ifelse(abs(rho) > 0.55, "white", "#1A1A1A")
    )
  
  sig_sub <- out |> dplyr::filter(padj < 0.05) |> dplyr::arrange(padj, dplyr::desc(abs(rho)))
  write.csv(sig_sub, file.path(tab_dir, paste0(prefix_tag, "_significant_Holm0.05.csv")), row.names = FALSE)
  message(sprintf("  %s (n=%d): Holm P<0.05 显著对数 = %d", prefix_tag, nrow(X), nrow(sig_sub)))
  out
}

plot_corr_hm <- function(hm_df, italic_x = FALSE, base_sz = 6.5, star_sz = 2.0) {
  ggplot(hm_df, aes(x = Col, y = Row, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.28) +
    geom_text(aes(label = star, color = txt_col), size = star_sz, vjust = 0.76, show.legend = FALSE) +
    scale_color_identity() +
    scale_fill_gradient2(low = "#2D6DB1", mid = "#FFFFFF", high = "#DC1623",
                         midpoint = 0, limits = c(-1, 1), name = "Spearman rho") +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colorbar(barwidth = unit(2.6, "mm"), barheight = unit(22, "mm"))) +
    theme_minimal(base_size = base_sz, base_family = "Helvetica") +
    theme(
      plot.background  = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      panel.grid       = element_blank(),
      axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1,
                                      face = if (italic_x) "italic" else "plain",
                                      color = "#1A1A1A", size = rel(0.88)),
      axis.text.y      = element_text(face = "italic", color = "#1A1A1A", size = rel(0.82)),
      legend.title     = element_text(size = rel(0.88), face = "bold"),
      legend.text      = element_text(size = rel(0.82)),
      plot.margin      = ggplot2::margin(2, 2, 2, 2, "mm")
    )
}

hm_bf <- calc_spearman_holm(bact_mat, fungi_mat, "Fig4a_Bact_Fungi")
hm_bm <- calc_spearman_holm(bact_mat[leaf_rows, , drop = FALSE],  metab_mat[leaf_rows, , drop = FALSE], "Fig4b_Bact_Metab_Leaf")
hm_fm <- calc_spearman_holm(fungi_mat[leaf_rows, , drop = FALSE], metab_mat[leaf_rows, , drop = FALSE], "Fig4c_Fungi_Metab_Leaf")

if (!is.null(hm_bf)) export_vec(plot_corr_hm(hm_bf, italic_x = TRUE,  base_sz = 6.4, star_sz = 1.9), "Fig4a_Bact_Fungi_heatmap",  173, 132)
if (!is.null(hm_bm)) export_vec(plot_corr_hm(hm_bm, italic_x = FALSE, base_sz = 6.2, star_sz = 1.9), "Fig4b_Bact_Metab_heatmap",   86, 124)
if (!is.null(hm_fm)) export_vec(plot_corr_hm(hm_fm, italic_x = FALSE, base_sz = 6.6, star_sz = 2.1), "Fig4c_Fungi_Metab_heatmap",  86, 124)
message("03_Ginkgo_Correlation_Fig4.R done.")