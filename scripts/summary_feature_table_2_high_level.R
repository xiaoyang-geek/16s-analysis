


suppressPackageStartupMessages(library(argparse))

docstring = "将抽平的feature table汇总到各个物种水平上"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
myparser$add_argument("-f","--feature_table", default="", help="抽平后的特征表名字")
myparser$add_argument("-t","--taxon_table", default="", help="物种注释的表格名字,修饰过的表格")
myparser$add_argument("-o","--outdir", default="", help="输出目录")
args <- myparser$parse_args()



# args <- list(feature_table = "./output/feature_table_seq/feature-table_rare.txt",
#              taxo_table =  "./output/taxonomy/export/taxonomy_modified.tsv",
#              outdir = "./output/feature_table_seq/")


library(dplyr)

dir.create(args$outdir)

feature_table <- read.table(args$feature_table,header = T)
taxon <- read.table(args$taxon_table,header = T)
feature_table$Feature.ID <- rownames(feature_table)

level_name <- c("Phylum", "Class", "Order", "Family", "Genus")

df <- inner_join(feature_table,taxon)
rownames(df) <- df$Feature.ID
df <- df %>% select(-Feature.ID,-Domain)


# i = level_name[4]
for (i in level_name) {
  # 分组对每一列求和
  df_tmp <- df %>% group_by(.data[[i]]) %>% summarise(across(where(is.numeric),sum) )
  out_filename <- paste0(args$outdir,"feature-table","_",i,".txt")
  write.table(df_tmp,file = out_filename,quote = F,row.names = F,col.names = T)
}
