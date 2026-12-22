suppressPackageStartupMessages(library(argparse))
docstring = "生成lefse分析需要的输入数据"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")

myparser$add_argument("feature_table_file", nargs=1, help="特征表文件")
myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")
myparser$add_argument("taxon_file", nargs=1, help="物种注释文件")
myparser$add_argument("--out_file", default="", help="输出的文件名")

args <- myparser$parse_args()

library(dplyr)
library(tidyr)

out_file <- args$out_file
dir <- dirname(out_file)
if (!dir.exists(dir)) {
  dir.create(dir, recursive = TRUE)
}

# 读取文件
feature_table <- read.table(args$feature_table_file, header=T, row.names=1, check.names=F)
group_data <- read.table(args$sample_group_file, header = T)
taxon_table <- read.table(args$taxon_file, header = T, row.names = 1, check.names=F)

# === 关键修复：智能取交集（真核过滤后不再报错）===
common_rows <- intersect(rownames(feature_table), rownames(taxon_table))
if (length(common_rows) == 0) {
  stop("❌ 错误：feature_table 和 taxon_table 没有共同的 Feature.ID！请检查文件来源")
}
if (length(common_rows) < nrow(feature_table)) {
  cat("⚠️ 警告：feature_table 和 taxon_table 行名不完全一致，已自动保留共同部分（", length(common_rows), "个 ASV，真核污染已过滤）\n")
}
feature_table <- feature_table[common_rows, , drop=FALSE]
taxon_table <- taxon_table[common_rows, , drop=FALSE]

# 相对丰度表（按你原逻辑）
feature_table_relative <- data.frame(prop.table(as.matrix(feature_table), 2), check.names=F)

feature_table_taxon <- data.frame()

for (level in c("p","c","o","f","g","s")) {
  level_name <- case_when(level == "k" ~ "Kingdom",
                          level == "p" ~ "Phylum",
                          level == "c" ~ "Class",
                          level == "o" ~ "Order",
                          level == "f" ~ "Family",
                          level == "g" ~ "Genus",
                          level == "s" ~ "Species")
  
  num <- which(colnames(taxon_table) %in% level_name)
  num_p <- which(colnames(taxon_table) %in% "Phylum")
  
  taxon_table_tmp <- taxon_table[,c(num_p:num),drop = F]
  taxon_table_tmp <- taxon_table_tmp %>% tidyr::unite("taxonomy",1:ncol(.),sep = "|")
  
  feature_table_taxon_tmp <- cbind(feature_table_relative,taxon_table_tmp)
  feature_table_taxon_tmp <- feature_table_taxon_tmp %>% 
    group_by(taxonomy) %>% summarise_all(sum)
  
  feature_table_taxon <- rbind(feature_table_taxon,feature_table_taxon_tmp)
}

feature_table_taxon <- feature_table_taxon %>% arrange(taxonomy)

rownames(group_data) <- group_data[,1,drop = T]
group_data <- group_data[,-1,drop = F]
group_data <- group_data[colnames(feature_table),,drop = F]

group_data_t <- t(group_data) %>% as.data.frame()
rownames(group_data_t) <- NULL
group_data_t <- cbind(data.frame(taxonomy = "group"),group_data_t)
dd <- rbind(group_data_t,feature_table_taxon)
coln <- colnames(dd)
l1 <- dd[1,] %>% unlist() %>% unname()
colnames(dd) <- l1
dd[1,] <- coln
dd[1,1] <- "sampleid"

write.table(dd,file = args$out_file,quote = F,row.names = F,col.names = T,sep = "\t")

cat("✅ LEfSe 输入文件生成完成！输出：", out_file, "\n")