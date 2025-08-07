library(ggplot2)
library(patchwork)
library(grid)
library(ggsignif)
library(stringr)
library(ggtext)

setwd("D:\\BaiduNetdiskDownload\\银杏数据\\Fungi")
data <- read.csv('AVD.csv')
head(data)
data$Type <- str_wrap(data$Type, width = 12)

create_violin_plot <- function(data, treatgroup, title, y_limits, y_breaks, p_position, fill_color, bg_colors) {
  gradient_grob <- rasterGrob(colorRampPalette(bg_colors)(256), width = unit(1, "npc"), height = unit(1, "npc"), interpolate = TRUE)
  plot <- ggplot(subset(data, SampleParts == treatgroup), 
                 aes(x = Type, y=Value,fill=Type)) +
    annotation_custom(gradient_grob,xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf) +
    geom_violin(trim=FALSE) +
    stat_summary(fun.data="mean_sdl",fun.args=list(mult=1),
                 geom="crossbar",width=0.3,size=0.3) +
    geom_signif(comparisons=list(c("Bacteria","Fungi")), 
                map_signif_level = function(p) {paste("italic(P) == ", sprintf("%.2g", p))  },
                y_position=p_position,
                textsize=4,tip_length=0,
                parse=TRUE) +
    scale_fill_manual(values=c("#9C9C9C",fill_color)) +
    scale_y_continuous(limits=y_limits,breaks=y_breaks,expand=c(0,0)) +
    labs(title=title,x=NULL,y="AVD") +
    theme_classic(base_size = 12) +
    theme(plot.margin = margin(t=20,r=10,b=10,l=10),
          plot.title = element_textbox_simple(size = 11,color="white",halign=0.5,
                                              fill = fill_color,width=1.2,
                                              padding=margin(3,0,3,0),
                                              margin=margin(0,0,10,0)),
          axis.text.x=element_text(angle=45,hjust=1,size=11,color="black"),
          axis.text.y=element_text(color="black"),
          legend.position="none")
}


##定义每个组的参数
params <- list(
  list(treatgroup = "Leaf", title = "Leaf",
       y_limits=c(0.15, 1.75), y_breaks = seq(0.15, 1.5,0.5),p_position = 1.6,
       fill_color="#0EACC9",bg_colors=c("white","#EDF7F9","#B1D8E7")),
  list(treatgroup="Stem",title="Stem",
       y_limits=c(0.40,0.70),y_breaks=seq(0.4,0.7,0.1),p_position=0.67,
       fill_color="#A184BC",bg_colors=c("white","#E8DFF0","#BFA0CC")),
  list(treatgroup="Root",title="Root",
       y_limits=c(0.4,0.7),y_breaks=seq(0.4,0.7,0.1),p_position=0.67,
       fill_color="#E57164",bg_colors=c("white","#FEEBDD","#F7B78B"))

)

# 生成每个组的小提琴图
plots <- lapply(params, function(p) {
  plot <- create_violin_plot(data, 
                             p$treatgroup,
                             p$title,
                             p$y_limits,
                             p$y_breaks,
                             p$p_position,
                             p$fill_color,
                             p$bg_colors)
})

combined_plot <- wrap_plots(plots, ncol = 3)
print(combined_plot)


ggsave("AVD.tiff", combined_plot, width = 8, height = 4, units = "in")





