


suppressPackageStartupMessages(library(argparse))
docstring = "基于norm的特征表进行PCA分析"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
# #输入
myparser$add_argument("feature_table_file", nargs=1, help="特征表文件")
myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")

#输出
myparser$add_argument("-o","--out_file", default="./", help="指定输出的pca图")
args <- myparser$parse_args()


# 模拟命令行传参
# args <- list(feature_table_file = "./output/denoise/export/feature-table_norm.txt",
#              sample_group_file = "./sample_group.txt",
#              out_file = ".output/beta_diversity/feature_table_pca_plot.pdf")



library(vegan)
library(dplyr)
# library(tidyverse)
library(ggplot2)
library(forcats)

#输出文件名
pca_plot_file <- args$out_file
dir <- dirname(pca_plot_file)

# 创建文件夹
if (!dir.exists(dir)) {
  dir.create(dir,recursive = T)
}
log_dir <- file.path(dir, "log")
if (!dir.exists(log_dir)) {
  dir.create(log_dir, recursive = TRUE)
}


# 读取特征表
feature_table <- read.table(args$feature_table_file, header=T,row.names = 1)

# 读取分组
group_data <- read.table(args$sample_group_file,header = T)
group_data$group <- fct_inorder(group_data$group)


mycolors <- c('#0072b5',"#bc2c29","#20854e","#ef7c1c","#EE4C97","#6E568C","#223D6C","#D20A13","#FFD121")
# mycolors <- c('#00AED7', '#FD9347', '#C1E168', '#319F8C',"#FF4040", "#228B22", "#FFFF33", "#0000FF", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#999999", "#458B74", "#A52A2A", "#8470FF", "#53868B", "#8B4513", "#6495ED", "#8B6508", "#556B2F", "#CD5B45", "#483D8B", "#EEC591", "#8B0A50", "#696969", "#8B6914", "#008B00", "#8B3A62", "#20B2AA", "#8B636C", "#473C8B", "#36648B", "#9ACD32")


feature_table_t <-as.data.frame(t(feature_table))
# 确保名字顺序一致
feature_table_t <-feature_table_t[match(as.vector(group_data[,1]),rownames(feature_table_t)),]


# 用adonis函数（vegan包中的一个函数）进行PERMANOVA检验。
# 获取PERMANOVA检验的p值R方
set.seed(123)
res <-adonis2(feature_table_t~group_data$group,method = "bray",permutations = 999)   #  seed a random seed to make the adonis analysis reproducible,
P<- res$`Pr(>F)`[1]  
R2 <- res$R2[1]


rownames(feature_table_t)
# group_data$sampleid


# PCA步骤
pca <- prcomp(feature_table_t)

percentVar <- round(100*(pca$sdev^2 / sum( pca$sdev^2 )),1)
names(percentVar) <- paste0("PC",1:length(percentVar))

# 整理为绘图的格式
d <- data.frame(PC1 = pca$x[,1],PC2 = pca$x[,2],PC3 = pca$x[,3],PC4 = pca$x[,4])
d <- cbind(d,group_data)

PC_X = "PC1"
PC_Y = "PC2"


point_size=3
shapes <- c(16, 16, 16, 16, 16, 16,16)

gg <- merge(d,aggregate(cbind(mean.x=PC1,mean.y=PC2)~group,d,mean),by="group")

p <- ggplot(data=d, aes(PC1, PC2, group)) + 
  geom_point(aes(color=group,shape=group),size=point_size) +
  #stat_ellipse(aes(color=group), linetype='dashed') +
  scale_color_manual(values=mycolors) +
  scale_shape_manual(values=shapes) +
  theme_bw() +
  geom_segment(data = gg,aes(x=mean.x, y=mean.y, xend=PC1, yend=PC2,color=group),size=0.3)+
  xlab(paste0("PC1",", Variance: ", percentVar["PC1"], "%")) +
  ylab(paste0("PC2",", Variance: ", percentVar["PC2"], "%")) +
  geom_vline(xintercept = 0,linetype='dashed',size=0.4)+
  geom_hline(yintercept = 0,linetype='dashed',size=0.4)+
  #guides(fill = guide_legend(ncol=1))+
  theme(panel.grid = element_blank(), 
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        legend.position = "bottom", 
        legend.box = "horizontal",
        legend.text = element_text(size = 12),
        legend.title=element_blank())+
  theme(plot.margin = margin(0, 0, 0, 0, "pt"))
# p


p2 <- ggplot(data = d) + 
  geom_boxplot(aes(x=group, y=PC1,fill=group),outlier.size=0,outlier.shape=NA)+
  scale_fill_manual(values=mycolors)+
  xlab("")+
  ylab("")+
  # labs(title="PCA - PC1 vs PC2")+
  # labs(title=paste("PCA - PC1 vs PC2 (p=",P1,")"))+
  coord_flip()+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        axis.text.y = element_text(angle = 50, hjust = 1, face="bold" ),
        legend.position="none",
        plot.title = element_text(face="bold",lineheight=25,hjust=0.5))+
  theme(plot.margin = margin(0, 0, 0, 0, "pt"),
        axis.text.x = element_blank(),
        axis.ticks.x  = element_blank())


p3 <- ggplot(data = d) + geom_boxplot(aes(x=group, y=PC2,fill=group),outlier.size=0,outlier.shape=NA)+
  scale_fill_manual(values=mycolors)+
  xlab("")+
  ylab("")+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        axis.text.x = element_text(angle=40,hjust = 1,face="bold"),
        legend.position = "none"
        # legend.position = "bottom", 
        # legend.box = "horizontal",
        # legend.text = element_text(size = 12),
        # legend.title=element_blank()
        )+
  theme(plot.margin = margin(0, 0, 0, 0, "pt"),
        axis.text.y = element_blank(),
        axis.ticks.y  = element_blank())



p4 <- ggplot() + 
  xlim(0, 3) + 
  ylim(0, 1.5)+

  annotate("text", x = 0.2, y = 1.3, label = paste0("adonis:"), hjust = 0,size = 4)+
             
  annotate("text", x = 0.2, y = 1, label = paste0(expression(R^2),": ",R2), parse = TRUE,  hjust = 0,size = 4)+
  annotate("text", x = 0.2, y = 0.7, label = paste0("p: ",P),hjust = 0,size = 4)+

  theme(                              
    plot.background = element_blank(), 
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    panel.border = element_blank(), 
    panel.background = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank()
  )+
  theme(plot.margin = margin(0, 0, 0, 0, "pt"))


library(patchwork)
p_all <- p2+p4+ plot_layout(ncol = 2, widths = c(3,1)) + p+p3+plot_layout(ncol = 2, widths = c(3,1)) +plot_layout(heights = c(1,3))

ggsave(filename = args$out_file,plot = p_all,width = 7,height = 7)


# 生成log文件
log_file <- paste0(dir,"/log/beta_diversity_pca.complete.log")
write(x = "beta_diversity_pca.R complete!",file = log_file)










