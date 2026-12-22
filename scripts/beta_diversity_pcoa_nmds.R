




suppressPackageStartupMessages(library(argparse))
docstring = "基于norm的特征表进行PCOA和NMDS分析"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
# #输入
myparser$add_argument("feature_table_file", nargs=1, help="特征表文件")
myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")

#输出
myparser$add_argument("--out_file_pcoa", default="./", help="指定输出的pcoa图")
myparser$add_argument("--out_file_nmds", default="./", help="指定输出的nmds图")
args <- myparser$parse_args()


# 模拟命令行传参

# args <- list(feature_table_file = "",
#              sample_group_file = "",
#              out_file_pcoa = "",
#              out_file_nmds =  "")



library(phyloseq)
library(vegan)
library(dplyr)
library(ggplot2)
library(forcats)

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
# 获取PERMANOVA检验的p值。
set.seed(123)
res <-adonis2(feature_table_t~group_data$group,method = "bray",permutations = 999)   #  seed a random seed to make the adonis analysis reproducible,
P<- res$`Pr(>F)`[1]  
R2 <- res$R2[1]



feature_table_matrix <- as.matrix(feature_table) 
feature_table_obj <- otu_table(feature_table_matrix, taxa_are_rows = TRUE)

# 读取sample group文件
group_data <- read.table(args$sample_group_file,header = T,row.names = 1)
group_data$group <- fct_inorder(group_data$group)


# 同样转化为
group_data_obj <- sample_data(group_data)
ps <- phyloseq(feature_table_obj, group_data_obj)





#PCoA
#===============================================================================
PCoA <- ordinate(ps, method="PCoA")           # 默认使用Bray-Curtis计算距离 
df <- PCoA$vectors
df <- df[,1:4]

colnames(df) <- paste0("PCoA",1:4)
df <- cbind(df,group_data)
d <- df
d$group <- factor(d$group,levels = levels(group_data$group))

Eigenvalues <- PCoA$values$Eigenvalues
percent_explained <- Eigenvalues / sum(Eigenvalues) * 100
percentVar <- round(percent_explained,digits = 2)
names(percentVar) <- paste0("PCoA",1:length(percentVar))


PC_X = "PCoA1"
PC_Y = "PCoA2"


point_size=4
shapes <- c(16, 16, 16, 16, 16, 16, 16, 16, 16, 9, 1, 4, 14, 5, 2, 20, 6, 10, 12, 19, 21, 22)

gg <- merge(d,aggregate(cbind(mean.x=PCoA1,mean.y=PCoA2)~group,d,mean),by="group")



p <- ggplot(data=d, aes(PCoA1, PCoA2, group)) + 
  geom_point(aes(color=group,shape=group),size=point_size) +
  #stat_ellipse(aes(color=group), linetype='dashed') +
  scale_color_manual(values=mycolors) +
  scale_shape_manual(values=shapes) +
  theme_bw() +
  geom_segment(data = gg,aes(x=mean.x, y=mean.y, xend=PCoA1, yend=PCoA2,color=group),size=0.3)+
  xlab(paste0("PCoA1",", Variance: ", percentVar["PCoA1"], "%")) +
  ylab(paste0("PCoA2",", Variance: ", percentVar["PCoA2"], "%")) +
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
  geom_boxplot(aes(x=group, y=PCoA1,fill=group),outlier.size=0,outlier.shape=NA)+
  scale_fill_manual(values=mycolors)+
  xlab("")+
  ylab("")+
  coord_flip()+
  theme_bw() + 
  theme(panel.grid = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=1),
        axis.text.y = element_text(angle = 50, hjust = 1, face="bold" ),
        legend.position="none",
        plot.title = element_text(face="bold",lineheight=25,hjust=0.5))+
  theme(plot.margin = margin(0, 0, 0, 0, "pt"),
        axis.text.x = element_blank(),
        axis.ticks.x  = element_blank())


p3 <- ggplot(data = d) + geom_boxplot(aes(x=group, y=PCoA2,fill=group),outlier.size=0,outlier.shape=NA)+
  scale_fill_manual(values=mycolors)+
  xlab("")+
  ylab("")+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        axis.text.x = element_text(angle=40,hjust = 1,face="bold"),
        legend.position = "none"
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
ggsave(filename = args$out_file_pcoa,plot = p_all,width = 7,height = 7)
#===============================================================================



#NMDS
#===============================================================================
NMDS <- ordinate(ps, method="NMDS")
df <- as.data.frame(NMDS$points)

df <- cbind(df,group_data)
d <- df
d$group <- factor(d$group,levels = levels(group_data$group))


PC_X = "MDS1"
PC_Y = "MDS2"

point_size=3
shapes <- c(16, 17, 15, 3, 7, 8, 13, 11, 18, 9, 1, 4, 14, 5, 2, 20, 6, 10, 12, 19, 21, 22)

gg <- merge(d,aggregate(cbind(mean.x=MDS1,mean.y=MDS2)~group,d,mean),by="group")

p <- ggplot(data=d, aes(MDS1, MDS2, group)) + 
  geom_point(aes(color=group,shape=group),size=point_size) +
  #stat_ellipse(aes(color=group), linetype='dashed') +
  scale_color_manual(values=mycolors) +
  scale_shape_manual(values=shapes) +
  theme_bw() +
  geom_segment(data = gg,aes(x=mean.x, y=mean.y, xend=MDS1, yend=MDS2,color=group),size=0.3)+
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
  geom_boxplot(aes(x=group, y=MDS1,fill=group),outlier.size=0,outlier.shape=NA)+
  scale_fill_manual(values=mycolors)+
  xlab("")+
  ylab("")+
  coord_flip()+
  theme_bw() + 
  theme(panel.grid = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=1),
        axis.text.y = element_text(angle = 50, hjust = 1, face="bold" ),
        legend.position="none",plot.title = element_text(face="bold",lineheight=25,hjust=0.5))+
  theme(plot.margin = margin(0, 0, 0, 0, "pt"),
        axis.text.x = element_blank(),
        axis.ticks.x  = element_blank())


p3 <- ggplot(data = d) + geom_boxplot(aes(x=group, y=MDS2,fill=group),outlier.size=0,outlier.shape=NA)+
  scale_fill_manual(values=mycolors)+
  xlab("")+
  ylab("")+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        axis.text.x = element_text(angle=40,hjust = 1,face="bold"),
        legend.position = "none"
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
ggsave(filename = args$out_file_nmds,plot = p_all,width = 7,height = 7)

#===============================================================================

# dir <- dirname(args$out_file_pcoa)
# # 生成log文件
# log_file <- paste0(dir,"/log/beta_diversity_pcoa_nmds.complete.log")
# write(x = "beta_diversity_pcoa_nmds.R complete!",file = log_file)





