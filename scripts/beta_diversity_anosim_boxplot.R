suppressPackageStartupMessages(library(argparse))
docstring = "基于norm的特征表进行ANOSIM分析"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")

#输入
myparser$add_argument("feature_table_file", nargs=1, help="特征表文件")
myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")

#输出
myparser$add_argument("-o","--out_file", default="./", help="指定输出的ANOSIM 箱型图")
args <- myparser$parse_args()

library(vegan)
library(forcats)
library(ggplot2)
library(dplyr)

#输出文件名
out_file <- args$out_file
dir <- dirname(out_file)
# 创建文件夹
if (!dir.exists(dir)) {
  dir.create(dir,recursive = T)
}

# 读取特征表
feature_table <- read.table(args$feature_table_file, header=T,row.names = 1)

# 读取分组
group_data <- read.table(args$sample_group_file,header = T)
group_data$group <- fct_inorder(group_data$group)

mycolors <- c("#32A356",'#0072b5',"#bc2c29","#20854e","#ef7c1c","#EE4C97","#6E568C","#223D6C","#D20A13","#FFD121")

feature_table_t <- as.data.frame(t(feature_table))
# 确保名字顺序一致
feature_table_t <- feature_table_t[match(as.vector(group_data[,1]),rownames(feature_table_t)),]

set.seed(123)
anosim_res <- anosim(feature_table_t, group_data$group, permutations=9999, distance = "bray")
summary(anosim_res)

# 提取ANOSIM结果数据用于绘图
extract_anosim_data <- function(anosim_obj) {
  # 创建数据框
  plot_data <- data.frame(
    distance = anosim_obj$dis.rank,
    group = anosim_obj$class.vec
  )
  
  # 确保组名为字符型
  plot_data$group <- as.character(plot_data$group)
  
  return(plot_data)
}

# 提取数据
plot_data <- extract_anosim_data(anosim_res)

# 获取唯一的组名（包括Between）
unique_groups <- unique(plot_data$group)
n_groups <- length(unique_groups)

# 为每个组分配颜色
group_colors <- mycolors[1:n_groups]
names(group_colors) <- unique_groups

# 使用ggplot2绘制规则的箱线图
p <- ggplot(plot_data, aes(x = group, y = distance, fill = group)) +
  geom_boxplot(
    width = 0.7,           # 统一的箱体宽度
    alpha = 0.8,           # 透明度
    outlier.shape = 16,    # 异常点形状
    outlier.size = 2,      # 异常点大小
    outlier.color = "red"  # 异常点颜色
  ) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = paste("ANOSIM (R =", round(anosim_res$statistic, 3), 
                  ", P =", round(anosim_res$signif, 3), ")"),
    x = "",
    y = "Rank Dissimilarity"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "none",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )

# 保存图形
pdf(out_file, width = 8, height = 6)
print(p)
dev.off()

# 可选：同时保存PNG格式
png_file <- sub("\\.pdf$", ".png", out_file)
png(png_file, width = 8, height = 6, units = "in", res = 300)
print(p)
dev.off()

cat("ANOSIM分析完成！\n")
cat("R值:", anosim_res$statistic, "\n")
cat("P值:", anosim_res$signif, "\n")
cat("图形已保存至:", out_file, "\n")