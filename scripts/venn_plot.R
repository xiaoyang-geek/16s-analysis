suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(ggvenn))
suppressPackageStartupMessages(library(reshape2))
suppressPackageStartupMessages(library(purrr))
suppressPackageStartupMessages(library(forcats))

options(stringsAsFactors = F)

docstring = "生成 7 组 Venn 图（已修复 geom_text colour 报错）"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
 
myparser$add_argument("feature_table_file", nargs=1, help="特征表文件")
myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")
myparser$add_argument("-o","--out_file", default="./venn.pdf", help="Venn 图输出文件")

args <- myparser$parse_args()

# 创建输出目录
dir <- dirname(args$out_file)
if (!dir.exists(dir)) {
  dir.create(dir, recursive = TRUE)
}

# 读取特征表
feature_table <- read.table(args$feature_table_file, header = TRUE, skip = 1, 
                           check.names = FALSE, sep = '\t', comment.char = "")
colnames(feature_table)[1] <- "ID"

# 转为长格式
feature_table_long <- melt(feature_table)
colnames(feature_table_long) <- c("ID", "sampleid", "value")

# 读取分组信息
group_data <- read.table(args$sample_group_file, header = TRUE)
group_data$group <- fct_inorder(group_data$group)
group_level <- levels(group_data$group)

myPalette <- c('#0072b5', "#bc2c29", "#20854e", "#ef7c1c", "#EE4C97", 
               "#6E568C", "#223D6C", "#D20A13", "#FFD121")
col_use <- myPalette[1:length(group_level)]

# 合并并过滤丰度 > 0
feature_table_long <- left_join(feature_table_long, group_data, by = "sampleid") %>% 
  filter(value > 0)

# ==================== Venn 图（关键修复在这里） ====================
tmp <- feature_table_long %>% 
  group_by(group) %>% 
  summarise(ID = str_c(ID, collapse = ","))

tmp <- tmp %>% 
  as_tibble() %>% 
  mutate(ID = str_split(ID, pattern = ","))

tmp <- split(tmp$ID, tmp$group)
tmp <- tmp %>% map(~ unlist(.)) %>% map(~ unique(.))
tmp <- tmp[group_level]
group_list <- tmp

# 生成 Venn 图
pdf(file = args$out_file, width = 12, height = 9)   # 再放大一点，7组更清晰
ggvenn(group_list, 
       auto_scale = FALSE,
       stroke_color = "white",
       fill_color = col_use,           # 保留各组不同颜色
       set_name_color = "black")       # ←←← 改成单一颜色，解决 colour 长度不匹配
dev.off()

cat("✅ 7 组 Venn 图已保存：", args$out_file, "\n")
cat("   提示：7 组 Venn 图交集很多（共 127 个），视觉上会比较密集。\n")
cat("   推荐后续安装 UpSetR 包，使用 UpSet 图会清晰很多！\n")