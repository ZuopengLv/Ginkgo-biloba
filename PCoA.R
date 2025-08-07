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

group  <- read.delim('Bacteria_group.txt', sep = '\t', row.names = 1, check.names = FALSE)
otu <- read.delim('Bacteria_otu.txt', sep = '\t', row.names = 1, check.names = FALSE)
#tree <- read.tree('tree.tre')
class(otu)
tax <- read.delim('Bacterial_tax.txt', sep = '\t', row.names = 1, check.names = FALSE)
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

#abundance calculation
mt$cal_abund()
mt$taxa_abund$Phylum[1:5,1:5] #check abundant table

##alpha diversity calculation
mt$cal_alphadiv(PD =  FALSE)

##beta diversity calculation
mt$cal_betadiv(unifrac = FALSE)
class(mt$beta_diversity)

#############PCoA plot#######################################

t1 <- trans_beta$new(dataset = mt, group = "group", measure = "bray")

t1$cal_ordination(ordination = "PCoA")
# t1$res_ordination is the ordination result list
class(t1$res_ordination)
tmp <- t1$res_ordination$scores
t2 <- trans_env$new(dataset = mt, add_data = tmp[,1:2])
t2$cal_diff(group = "group", method = "anova")
p1 <- t1$plot_ordination(plot_color = "group",plot_shape = "group",
                         plot_type = c("point", "ellipse"))
p2 <- t2$plot_diff(measure = "PCo1", add_sig = T) +
  theme_bw() + coord_flip() + 
  theme(legend.position = "none", axis.title = element_blank(),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())

p3 <- t2$plot_diff(measure = "PCo2", add_sig = T) +
  theme_bw() + theme(legend.position = "none", axis.title = element_blank(),
                     axis.text.y = element_blank(), axis.text.x = element_blank(), 
                     axis.ticks.x = element_blank())

figure <- p1 %>% insert_top(p2, height = 0.2) %>% insert_right(p3, width = 0.2)
figure

###save tiff figure

ggsave("Bacteria_PCoA.tiff", figure, width = 5, height = 4, units = "in")




