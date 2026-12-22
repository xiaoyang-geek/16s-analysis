suppressPackageStartupMessages(library(argparse))

docstring = "对feature table的 count进行抽平"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
myparser$add_argument("-i","--input", default="feature_table", help="输入的特征表名字")
myparser$add_argument("-o","--output", default="rare_feature_table", help="输出的特征表名字")
args <- myparser$parse_args()

# args <- list(input = "./output/denoise/export/feature-table.tsv",
#              output =  "./output/feature_table_seq/feature-table_rare.txt")


library(vegan)
feature_table <- read.table(args$input,comment.char = "",skip = 1,row.names = 1,sep = "\t",header = T)
# table(rowSums(feature_table) > 0)


feature_table_t <- as.data.frame(t(feature_table))
set.seed(1000)
print (min(rowSums(feature_table_t)))
min_abu <- min(rowSums(feature_table_t))
feature_table_t_rare <- rrarefy(feature_table_t, min_abu)


feature_table_rare <- as.data.frame(t(feature_table_t_rare) )
# colSums(feature_table_rare)
write.table(feature_table_rare,file = args$output,quote = F,sep = "\t",col.names=T, row.names=T)

