setwd("D:\\BaiduNetdiskDownload\\银杏数据\\Fungi")

library(dplyr)


abundance <- read.table("Fungi_otu.txt",sep = "\t", header = TRUE, row.names = 1)
abundance1 <- abundance[rowSums(abundance)!=0,]
dim(abundance);dim(abundance1)

ai <- abs(abundance1-apply(abundance1, 1, mean))/apply(abundance1, 1, sd)

##calculate AVD index

AVD <- apply(ai,2, sum)/(1*nrow(abundance1))

head(ai, 5)
head(AVD,5)

Group <- read.table("Fungi_group.txt",sep = "\t", header = TRUE, row.names = 1)

#combine AVD and group
Group$AVD <- AVD
Group
write.csv(Group, file = 'AVD_fungi.csv')
###plot time

library(ggplot2)
library(ggpubr)

# Default plot


ggboxplot(Group, x = 'group', y = 'AVD', fill = 'group', 
          color = 'gray30', width = 0.6, size = 1) +
  scale_fill_manual(values = c('#E7B800', '#00AFBB','#b5c327', '#2D6DB1','#8b8c8d','#40daff','#ff5c5c')) +
  geom_jitter(aes(colour=group),
              position = position_jitter(0.25),size=5,alpha=0.8)+
  labs(x = '', y = 'Average Variation Degree', fill = '') +
  stat_compare_means(method = "anova") +
  theme_bw(base_line_size = 1.05,base_rect_size = 1.05) +
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(axis.title.x = element_text(size = 15, colour = "black")) +
  theme(axis.title.y = element_text(size = 15, colour = "black")) +
  theme(axis.text.x = element_text(size = 12, face = "bold")) +
  theme(axis.text.y = element_text(size = 12, face = "bold")) +
  theme(legend.position = "none")



