#!/usr/bin/env Rscript
# =====================================================================
# 05_Ginkgo_Function_Fig5.R (最终完整定稿版)
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(microeco)
  library(patchwork)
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
fig_dir   <- "results/figures"
tab_dir   <- "results/tables"
dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir,   showWarnings = FALSE, recursive = TRUE)

set.seed(123)

tissue_levels    <- c("Leaf", "Stem", "Root")
func_cols        <- c(Leaf = "#1B9E77", Stem = "#D95F02", Root = "#7570B3")
top_n_func       <- 10
clean_func_names <- TRUE
abund_weighted   <- TRUE     # TRUE -> "Relative abundance (%)" | FALSE -> "OTUs assigned to guild (%)"
diff_method      <- "anova"  # 或 "KW"

theme_func <- function(base_size = 9.0) {
  theme_bw(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.background       = element_rect(fill = "transparent", color = NA),
      panel.background      = element_rect(fill = "transparent", color = NA),
      legend.background     = element_rect(fill = "transparent", color = NA),
      legend.box.background = element_rect(fill = "transparent", color = NA),
      legend.key            = element_rect(fill = "transparent", color = NA),
      panel.grid.minor      = element_blank(),
      panel.grid.major      = element_line(color = "#EFEFEF", linewidth = 0.3),
      panel.border          = element_rect(color = "#222222", linewidth = 0.55),
      axis.text             = element_text(color = "#1A1A1A"),
      axis.title.x          = element_text(face = "bold", size = rel(1.05)),
      legend.title          = element_text(face = "bold", size = rel(0.95)),
      plot.margin           = ggplot2::margin(3, 5, 3, 3, "mm")
    )
}

export_vec <- function(p, out_dir, name, w_mm, h_mm) {
  pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
  png_path <- file.path(out_dir, paste0(name, ".png"))
  grDevices::pdf(pdf_path, width = w_mm / 25.4, height = h_mm / 25.4,
                 family = "Helvetica", useDingbats = FALSE, bg = "transparent")
  tryCatch(print(p), finally = if (grDevices::dev.cur() > 1) grDevices::dev.off())
  ggplot2::ggsave(png_path, p, width = w_mm, height = h_mm, units = "mm",
                  dpi = 300, bg = "transparent")
}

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

load_filtered_mt <- function(domain = c("Bacteria", "Fungi"), otu_file, tax_file, grp_file) {
  domain <- match.arg(domain)
  rare_otu_f <- file.path(tab_dir, paste0("Rarefied_OTU_", domain, ".tsv"))
  filt_tax_f <- file.path(tab_dir, paste0("Filtered_Tax_", domain, ".tsv"))
  meta_f     <- file.path(tab_dir, paste0("Metadata_", domain, ".tsv"))
  
  if (file.exists(rare_otu_f) && file.exists(filt_tax_f) && file.exists(meta_f)) {
    otu <- read.delim(rare_otu_f, row.names = 1, check.names = FALSE)
    tax <- read.delim(filt_tax_f, row.names = 1, check.names = FALSE)
    grp <- read.delim(meta_f,     row.names = 1, check.names = FALSE)
  } else {
    grp <- read.delim(grp_file, sep = "\t", row.names = 1, check.names = FALSE)
    otu <- read.delim(otu_file, sep = "\t", row.names = 1, check.names = FALSE)
    tax <- read_clean_tax(tax_file)
  }
  
  grp_col <- if ("Organ" %in% colnames(grp)) "Organ" else if ("group" %in% colnames(grp)) "group" else colnames(grp)[1]
  grp[[grp_col]] <- factor(grp[[grp_col]], levels = base::intersect(tissue_levels, unique(grp[[grp_col]])))
  
  mt <- microeco::microtable$new(sample_table = grp, otu_table = otu, tax_table = tax)
  mt$tidy_dataset()
  if (!file.exists(rare_otu_f)) {
    if (domain == "Bacteria") {
      mt$tax_table <- mt$tax_table[grepl("Bacteria|Archaea", mt$tax_table$Kingdom, ignore.case = TRUE), , drop = FALSE]
      mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))
    } else {
      mt$tax_table <- mt$tax_table[grepl("Fungi", mt$tax_table$Kingdom, ignore.case = TRUE), , drop = FALSE]
    }
    mt$tidy_dataset()
    mt$filter_taxa(rel_abund = 0.00005)
    mt$tidy_dataset()
    mt$rarefy_samples(sample.size = min(mt$sample_sums()))
    mt$tidy_dataset()
  }
  mt$cal_abund()
  list(mt = mt, grp_col = grp_col)
}

bac_obj <- load_filtered_mt("Bacteria", "Bacteria_otu.txt", "Bacterial_tax.txt", "Bacteria_group.txt")
fun_obj <- load_filtered_mt("Fungi",    "Fungi_otu.txt",    "Fungi_tax.txt",    "Fungi_group.txt")

unassigned_list <- list()

run_func_diff <- function(mt_obj, grp_col, domain = c("Bacteria", "Fungi"), out_tag) {
  domain <- match.arg(domain)
  tf <- microeco::trans_func$new(mt_obj)
  if (domain == "Bacteria") tf$cal_spe_func(prok_database = "FAPROTAX")
  else tf$cal_spe_func(fungi_database = "FungalTraits")
  
  otu_bin  <- as.matrix(tf$res_spe_func)
  assigned <- rowSums(otu_bin, na.rm = TRUE) > 0
  otu_mat  <- as.matrix(mt_obj$otu_table[rownames(otu_bin), , drop = FALSE])
  unassigned_list[[domain]] <<- tibble(
    Sample              = colnames(otu_mat),
    Organ               = as.character(mt_obj$sample_table[colnames(otu_mat), grp_col]),
    Domain              = domain,
    Total_OTUs          = colSums(otu_mat > 0),
    Unassigned_OTUs     = colSums(otu_mat[!assigned, , drop = FALSE] > 0),
    Unassigned_OTU_pct  = round(100 * Unassigned_OTUs / pmax(Total_OTUs, 1), 2),
    Total_Reads         = colSums(otu_mat),
    Unassigned_Reads    = colSums(otu_mat[!assigned, , drop = FALSE]),
    Unassigned_Read_pct = round(100 * Unassigned_Reads / pmax(Total_Reads, 1), 2)
  )
  
  tf$cal_spe_func_perc(abundance_weighted = abund_weighted, perc = TRUE)
  func_mat <- as.data.frame(t(tf$res_spe_func_perc), check.names = FALSE)
  if (max(func_mat, na.rm = TRUE) <= 1.01) func_mat <- func_mat * 100
  write.csv(func_mat, file.path(tab_dir, paste0(out_tag, "_abundance_percent.csv")))
  
  tmp_mt <- clone(mt_obj)
  tmp_mt$taxa_abund$func <- func_mat
  
  td <- microeco::trans_diff$new(
    dataset = tmp_mt, method = diff_method, group = grp_col,
    taxa_level = "func", p_adjust_method = "BH"
  )
  write.csv(td$res_diff, file.path(tab_dir, paste0(out_tag, "_diff_stats.csv")), row.names = FALSE)
  
  x_lab_txt <- if (abund_weighted) "Relative abundance (%)" else "OTUs assigned to guild (%)"
  cols_vec  <- unname(func_cols[levels(mt_obj$sample_table[[grp_col]])])
  
  p <- td$plot_diff_abund(
    use_number        = seq_len(min(top_n_func, nrow(td$res_diff))),
    group_order       = levels(mt_obj$sample_table[[grp_col]]),
    color_values      = cols_vec,
    add_sig           = TRUE,
    add_sig_text_size = 3.0,
    simplify_names    = FALSE
  ) +
    ggplot2::ylab(x_lab_txt) +
    ggplot2::scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
    theme_func(9.0)
  
  if (clean_func_names) {
    p <- p + ggplot2::scale_x_discrete(labels = function(x) gsub("_", " ", sub("^primary_lifestyle\\|", "", x)))
  }
  p
}

p_bac <- run_func_diff(bac_obj$mt, bac_obj$grp_col, "Bacteria", "Fig5a_FAPROTAX")
p_fun <- run_func_diff(fun_obj$mt, fun_obj$grp_col, "Fungi",    "Fig5b_FungalTraits")

unass_all <- dplyr::bind_rows(unassigned_list)
write.csv(unass_all, file.path(tab_dir, "Fig5_unassigned_per_sample.csv"), row.names = FALSE)
unass_sum <- unass_all |>
  dplyr::group_by(Domain, Organ) |>
  dplyr::summarise(
    Mean_Unassigned_OTU_pct  = round(mean(Unassigned_OTU_pct), 2),
    Mean_Unassigned_Read_pct = round(mean(Unassigned_Read_pct), 2),
    .groups = "drop"
  )
write.csv(unass_sum, file.path(tab_dir, "Fig5_unassigned_by_organ.csv"), row.names = FALSE)
print(unass_sum)

export_vec(p_bac, panel_dir, "Fig5a_FAPROTAX",     173, 76)
export_vec(p_fun, panel_dir, "Fig5b_FungalTraits", 173, 76)

fig5_combined <- (p_bac / p_fun) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a",
                             theme = theme(plot.tag = element_text(face = "bold", size = 12, family = "Helvetica"),
                                           plot.background = element_rect(fill = "transparent", color = NA))) &
  theme(legend.position = "right")

export_vec(fig5_combined, fig_dir, "Fig5_Function_combined", 183, 145)
message("05_Ginkgo_Function_Fig5.R done.")