setwd("D:\\BaiduNetdiskDownload\\银杏数据\\Fungi")

library(tidyverse)
library(microeco)
library(magrittr)
library(ggplot2)
library(ape)
library(picante)
library(aplot)

set.seed(123)
theme_set(theme_bw())

group  <- read.delim('Fungi_group.txt', sep = '\t', row.names = 1, check.names = FALSE)
otu <- read.delim('Fungi_otu.txt', sep = '\t', row.names = 1, check.names = FALSE)
#tree <- read.tree('tree.tre')
class(otu)
tax <- read.delim('Fungi_tax.txt', sep = '\t', row.names = 1, check.names = FALSE)
class(tax)

tax %>% tidy_taxonomy

mt <- microtable$new(otu_table = otu, sample_table = group)
class(mt)

mt <- microtable$new(sample_table = group, otu_table = otu, tax_table = tax)
mt

#mt <- microtable$new(sample_table = group, otu_table = otu, tax_table = tax, phylo_tree = tree)
#mt

mt$tidy_dataset
mt
mt$sample_sums() %>% range

##remove OTUs which are not assigned in the Kingdom ??k__Archaea?? or ??k__Bacteria??.
mt$tax_table %<>% .[grepl("Bacteria|Archaea", .$Kingdom),]
mt

###remove OTUs with the taxonomic assignments ??mitochondria?? or ??chloroplast??.
mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))

mt
##make otu-table consistent with tax-table
mt$tidy_dataset()
mt

#check sequence numbers in each sample
mt$sample_sums() %>% range

##based on sequnce numbers for subsample let's say 46000
mt$rarefy_samples(sample.size = 21427)
mt$sample_sums() %>% range

#save basic table in local files
mt$save_table(dirpath = "Fungi_basic_file", sep = ",")

#abundance calculation
mt$cal_abund()
mt$taxa_abund$Phylum[1:5,1:5] #check abundant table

##save abundant table
mt$save_abund(dirpath = "Fungi_taxa_abund")


##alpha diversity calculation
mt$cal_alphadiv(PD =  FALSE)
#save alpha diversity table
mt$save_alphadiv(dirpath = "Fungi_alpha_diversity")

##beta diversity calculation
mt$cal_betadiv(unifrac = FALSE)
class(mt$beta_diversity)
mt$save_betadiv(dirpath = "Fungi_beta_diversity")

#####functional analysis
t2 <- trans_func$new(mt)
t2$cal_spe_func(prok_database = "FAPROTAX")
t2$res_spe_func[1:5, 1:2]
t2$cal_spe_func_perc(abundance_weighted = FALSE)
t2$trans_spe_func_perc()
t2$plot_spe_func_perc()
# construct a network for the example
network <- trans_network$new(dataset = mt, cal_cor = "base", taxa_level = "OTU", filter_thres = 0.0001, cor_method = "spearman")
network$cal_network(p_thres = 0.01, COR_cut = 0.7)
network$cal_module()
# convert module info to microtable object
meco_module <- network$trans_comm(use_col = "module")
meco_module_func <- trans_func$new(meco_module)
meco_module_func$cal_spe_func(prok_database = "FAPROTAX")
meco_module_func$cal_spe_func_perc(abundance_weighted = FALSE)
meco_module_func$plot_spe_func_perc(order_x = paste0("M", 1:12))

######################################composition analysis protocol#################################################
#make phylum barplot
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10)
t1$plot_bar(others_color = "grey70", facet = "group", xtext_keep = FALSE, legend_text_italic = FALSE)
t1$plot_bar(others_color = "grey70", facet = "group", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)

#group mean for phylum
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "group")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g1 + theme_classic() + theme(axis.title.y = element_text(size = 15))

t1 <- trans_abund$new(dataset = mt, taxrank = "Family", ntaxa = 10)
t1$plot_box(group = "group", xtext_angle = 30) + theme(axis.title.y = element_text(size = 15))

#heatmap abundance
t1 <- trans_abund$new(dataset = mt, taxrank = "Family", ntaxa = 20)
g1 <- t1$plot_heatmap(facet = "group", xtext_keep = FALSE, withmargin = FALSE, plot_breaks = c(0.01, 0.1, 1, 10))
g1
g1 + theme(axis.text.y = element_text(face = 'italic'))

##two taxa levels in bar plots
t1 <- trans_abund$new(dataset = mt, taxrank = "Family", ntaxa = 20, groupmean = "group")
g1 <- t1$plot_bar(coord_flip = TRUE)
g1 <- g1 + theme_classic() + theme(axis.title.x = element_text(size = 16), axis.ticks.y = element_blank(), axis.line.y = element_blank())
g1
g1 <- t1$plot_bar(clustering_plot = TRUE)
g1[[1]] <- g1[[1]] + theme_classic() + theme(axis.title.x = element_text(size = 16), axis.ticks.y = element_blank(), axis.line.y = element_blank())
g1

#ggsave("test.pdf", g1, width = 8, height = 6)

##################################alpha-diversity################################################
t1 <- trans_alpha$new(dataset = mt, group = 'group')
head(t1$data_stat)
t1$cal_diff(method = 'anova')
head(t1$res_diff)
##status+sex impact on diversity
t1 <- trans_alpha$new(dataset = mt, group = 'group')
t1$cal_diff(method = 'anova', formula = 'group')
head(t1$res_diff)
###plot alpha diversity
t1$cal_diff(method = 'anova')
t1$plot_alpha(measure = "Chao1", y_increase = 0.1)
t1$plot_alpha(measure = "Shannon", add_sig_text_size = 6, add = "jitter", order_x_mean = TRUE)

##status+sex impact on alpha div
t1 <- trans_alpha$new(dataset = mt, group = "group", by_group = "day")
t1$cal_diff(method = "wilcox")
t1$plot_alpha(measure = "Shannon")

###multiple impact on alpha div
t1 <- trans_alpha$new(dataset = mt, group = "group")
t1$cal_diff(method = "anova", formula = "group+day+group:day")
t1$plot_alpha(color_palette = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu")), trans = "log10")
t1$plot_alpha(color_palette = c("#053061", "white", "#A50026"), trans = "log10")

t1$res_diff %<>% base::subset(Significance != "ns")  #remove nonsignificance
t1$plot_alpha(measure = "Chao1")

##################################beta-diversity################################################
t1 <- trans_beta$new(dataset = mt, group = "group", measure = "bray")

t1$cal_ordination(ordination = "PCoA")
# t1$res_ordination is the ordination result list
class(t1$res_ordination)

# plot the PCoA result with confidence ellipse
t1$plot_ordination(plot_color = "group", plot_shape = "group", plot_type = c("point", "ellipse"))

#Family data for PCA or DCA
tmp <- mt$merge_taxa(taxa = "Family")
tmp$tax_table %<>% .[.$Family != "f__", ]
tmp$tidy_dataset()
rownames(tmp$otu_table) <- tmp$tax_table[rownames(tmp$otu_table), "Family"]
rownames(tmp$tax_table) <- tmp$tax_table[, "Family"]
class(tmp)
tmp
t1 <- trans_beta$new(dataset = tmp, group = 'group', measure = 'bray')
t1$cal_ordination(ordination = "PCoA")
t1$plot_ordination(plot_color = "group", loading_arrow = TRUE, loading_text_italic = TRUE)
t1$cal_ordination(ordination = "DCA")
t1$plot_ordination(plot_color = "group", loading_arrow = TRUE, loading_text_italic = TRUE)

##group distance
t1 <- trans_beta$new(dataset = mt, group = "group", measure = "bray")
# calculate and plot sample distances within groups
t1$cal_group_distance(within_group = TRUE)

# perform Wilcoxon Rank Sum and Signed Rank Tests
t1$cal_group_distance_diff(method = "wilcox")
# plot_group_order parameter can be used to adjust orders in x axis
t1$plot_group_distance()

### NULL model analysis#######################################################
t1 <- trans_nullmodel$new(mt, filter_thres = 0.0005, add_data = env)
t1$cal_mantel_corr(use_env = 'Cr')
t1$plot_mantel_corr()
t1$cal_ses_betampd(runs = 500, abundance.weighted = TRUE)

# add betaNRI matrix to beta_diversity list
mt$beta_diversity[["betaNRI"]] <- t1$res_ses_betampd
# create trans_beta class, use measure "betaNRI"
t2 <- trans_beta$new(dataset = mt, group = "group", measure = "betaNRI")
# transform the distance for each group
t2$cal_group_distance()
# see the help document for more methods, e.g. "anova" and "KW_dunn"
t2$cal_group_distance_diff(method = "wilcox")
# plot the results
g1 <- t2$plot_group_distance() + geom_hline(yintercept = -2, linetype = 2) + geom_hline(yintercept = 2, linetype = 2)
g1


########################env-micro linked analysis############################################################
# add_data is used to add the environmental data
library(ggpubr)
library(ggsignif)
library(rstatix)
library(GGally)
t1 <- trans_env$new(dataset = mt, add_data = env)

t1$cal_diff(group = 'group', method = 'wilcox')
head(t1$res_diff)

tmp <- list()
for(i in colnames(t1$data_env[,4:12])){
  tmp[[i]] <- t1$plot_diff(measure = i, add_sig_text_size = 5, xtext_size = 12) + 
    theme(plot.margin = unit(c(0.1, 0, 0, 1), "cm"))
}
plot(gridExtra::arrangeGrob(grobs = tmp, ncol = 4))

t1$cal_autocor(group = 'group')

###
t1$cal_mantel(use_measure = "bray")
t1$cal_mantel(by_group = "group",use_measure = "bray")
t1$cal_mantel(partial_mantel = TRUE)

# regression with type = "lm", use group parameter for different groups
t1$plot_scatterfit(
  x = mt$beta_diversity$bray[rownames(t1$env), rownames(t1$env)],
  y = "Cr",
  type = "lm", 
  group = "status", 
  group_order = c("health", "dybiosis", "cancer"),
  point_size = 3, point_alpha = 0.3, line_se = FALSE, line_size = 1.5, shape_values = c(16, 17, 7),
  y_axis_title = "Euclidean distance of Cr", x_axis_title = "Bray-Curtis distance"
) + theme(axis.title = element_text(size = 17))


###correlated with envfactors
t1 <- trans_env$new(dataset = mt, add_data = env[,1:12])
t1$cal_cor(use_data = "Genus", p_adjust_method = 'fdr', p_adjust_type = 'Env')
t1$plot_cor(filter_feature = c('','*','**'))

### calculate correlations for different groups using parameter by_group
t2 <- trans_diff$new(dataset = mt, p_adjust_method = "none", group = 'status', taxa_level = 'Genus')
t1$cal_cor(by_group = "status", use_data = "other", p_adjust_method = "none", other_taxa = t2$res_diff$Taxa[1:40])
# return t1$res_cor
t1$plot_cor()


#####microbial network###################################################################################
library(igraph)
library(rgexf)
library(xml2)

##health network
health <- clone(mt)
health$sample_table <- subset(health$sample_table, status == "health")
health$tidy_dataset()

h <- trans_network$new(dataset = health, cor_method = 'spearman', filter_thres = 0.01)
h$cal_network(COR_p_thres = 0.05,COR_optimization = TRUE)
h$cal_network(COR_p_thres = 0.05, COR_cut = 0.7)
h$cal_module(method = "cluster_fast_greedy")
#save network
h$save_network(filepath = 'health.gexf')

h$cal_network_attr()
h$res_network_attr
write.csv(h$res_network_attr, 'health_network.csv')

#cancer network
cancer <- clone(mt)
cancer$sample_table <- subset(cancer$sample_table, status == "cancer")
cancer$tidy_dataset()
c <- trans_network$new(dataset = cancer, cor_method = 'spearman', filter_thres = 0.01)
c$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
c$cal_network(COR_p_thres = 0.05, COR_cut = 0.7)
c$cal_module(method = 'cluster_fast_greedy')
#save
c$save_network(filepath = 'cancer.gexf')
c$cal_network_attr()
c$res_network_attr
write.csv(c$res_network_attr,'cancer_network.csv')
c$get_adjacency_matrix()
c$get_edge_table()
c$get_node_table()
##dybiosis network
dybiosis <- clone(mt)
dybiosis$sample_table <- subset(dybiosis$sample_table, status == "dybiosis")
dybiosis$tidy_dataset()
d <- trans_network$new(dataset = dybiosis, cor_method = 'spearman', filter_thres = 0.01)
d$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
d$cal_network(COR_p_thres = 0.05, COR_cut = 0.7)
d$cal_module(method = 'cluster_fast_greedy')
#save
d$save_network(filepath = 'dybiosis.gexf')
d$cal_network_attr()
d$res_network_attr
write.csv(d$res_network_attr,'dybiosis_network.csv')
d$get_node_table(node_roles = TRUE)
d$get_edge_table()
d$get_adjacency_matrix()
d$plot_taxa_roles(use_type = 2)
