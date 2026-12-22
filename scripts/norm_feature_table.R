suppressPackageStartupMessages(library(argparse))

docstring = "对抽平的feature table进行标准化"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
myparser$add_argument("-i","--input", default="rare_feature_table", help="输入的特征表名字")
myparser$add_argument("-o","--output", default="norm_feature_table", help="输出的特征表名字")
args <- myparser$parse_args()


# args <- list(input = "./output/feature_table_seq/feature-table_rare.txt",
#              output =  "./output/feature_table_seq/feature-table_norm.txt")


library(vegan)
feature_table <- read.table(args$input,header = T)
feature_table_t <- as.data.frame(t(feature_table))
feature_table_norm <- as.data.frame(t(decostand(feature_table_t, "hellinger")))
write.table(feature_table_norm,file = args$output,quote = F,sep = "\t",col.names=T, row.names=T)