setwd("D:\\BaiduNetdiskDownload\\银杏数据\\Fungi")

library(ggplot2)
library(dplyr)
library(ggsignif)
library(tidyverse)
library(Cairo)
library(sysfonts)
library(showtextdb)
library(showtext)
library(rstatix)

font_add('simhei', 'C:\\Windows\\Fonts\\simhei.ttf')
font_add('arial', 'C:\\Windows\\Fonts\\arial.ttf')
showtext_auto()

# load data

data <- read.csv("BacteriaClass.csv")
metadata <- read.csv("metadata.csv")
data_long <- data %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "Sample",
    values_to = "Value"
  )

data_merge <- merge(data_long, metadata, by.x = "Sample", by.y = "Sample")

# 创建一个空的数据框来存储结果
result <- data.frame(Taxonomy = character(), p_value = numeric())

# 对每个物种在两个组中进行Wilcoxon秩和检验，并计算每个组的平均丰度
for (TAX in unique(data_merge$Taxonomy)) {
  df <- data_merge %>% filter(Taxonomy == TAX)
  
  # 1) 整体 Kruskal-Wallis 检验
  kw <- kruskal.test(Value ~ Group, data = df)
  p_overall <- kw$p.value
 
  # 2) 如果整体显著，再做两两 Wilcoxon 多重比较
  if (p_overall < 0.05) {
    pw <- df %>% 
      pairwise_wilcox_test(Value ~ Group, p.adjust.method = "BH") %>%   # BH 校正
      select(group1, group2, p.adj) %>%                                  # 取校正后 p 值
      mutate(Taxonomy = TAX, p_overall = p_overall)
      result <- rbind(result, pw)
  } 
}

# 可选：把 p.adj 四舍五入
result <- result %>% 
  mutate(across(c(p.adj, p_overall), ~ round(.x, 4)))

# 查看结果
head(result)

# 筛选出差异显著的物种
significant_TAX <- result %>%
  filter(p.adj < 0.5)

# 添加显著性标记
significant_TAX <- significant_TAX %>%
  mutate(signif_mark = case_when(p.adj < 0.01 ~ "**",
                                 p.adj < 0.05 ~ "*",
                                 TRUE ~ ""))

write.csv(significant_TAX, file = "significance.csv", row.names = FALSE)

# 将原数据表只留下显著的数据
data_merge_new <- merge(data_merge, significant_TAX, by = "Taxonomy", all.x = FALSE)

# 计算每个分类单元在每个组中的平均相对丰度
data_merge_new_summary <- data_merge_new %>%
  group_by(Taxonomy, Group) %>%
  summarise(mean_abundance = mean(Value))

# 创建柱状图
p <- ggplot(data_merge_new_summary, aes(x = Taxonomy, y = mean_abundance, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge()) + 
  coord_flip() +
  theme_minimal() +
  theme(panel.background = element_blank(), 
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.text = element_text(size = 14, face = "bold",family = 'arial')) + # 添加黑色的轴线
  labs(y = "Relative Abundance") +
  theme(axis.title = element_text(size = 14)) 


# 在柱状图上添加点，点有黑色的描边
p <- p + geom_point(data = data_merge_new, aes(x = Taxonomy, y = Value),
                    position = position_dodge(width=0.9), shape=21, colour="black")


# 添加p值和显著性标记
df_signif <- significant_TAX %>%
  select(Taxonomy, p.adj, signif_mark) %>%
  rename(Tax = Taxonomy)

for(i in 1:nrow(df_signif)){ 
  p <- p + 
    annotate("text", 
             x = df_signif$Tax[i], 
             y = max(data_merge_new$Value)+0.4, 
             label = paste0("p=", df_signif$p.adj[i], " ", df_signif$signif_mark[i]),
             hjust = 1) 
}

# 显示图形
print(p)
ggsave("Fungal-diff.pdf", device = cairo_pdf, width = 10, height = 8)

