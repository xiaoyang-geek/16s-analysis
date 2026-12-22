
suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(stringr))

docstring = "生成manifestfile文件"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")

# myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")


myparser$add_argument("fq_dir", nargs=1, help="fq文件路径")
myparser$add_argument("fq_suffix", nargs=1, help="fq文件后缀")
myparser$add_argument("-f","--sample_group_file", default=NULL, help="样本和分组对应的文件")
myparser$add_argument("-o","--out_dir", default="./", help="指定输出文件的目录，默认输出当前路径下，然后文件名为manifest.txt")


args <- myparser$parse_args()




sample_group_file <- args$sample_group_file                          # 同于 筛选从fq路径下筛选出group file里面有的样本
fq_dir <- args$fq_dir
fq_suffix <- args$fq_suffix %>% str_replace(pattern = ",","\\|")
output <- paste0(args$out_dir,"/manifest.txt")


if (is.null(sample_group_file)) {
    stop()
}



dir.create(args$out_dir)

# print(sample_group_file)

sample_group <- read.table(file = sample_group_file,header =T)

fq_fs <- list.files(fq_dir,full.names = T)






# sort 保持顺序和fq_fs一致
sample <- sample_group[,1,drop = T] %>% as.character() %>% sort()
all_fq_name <- basename(fq_fs)
keep_R1 <- all_fq_name %in% paste0(sample,fq_suffix %>% str_split(pattern = "\\|") %>% unlist() %>% .[1])
keep_R2 <- all_fq_name %in% paste0(sample,fq_suffix %>% str_split(pattern = "\\|") %>% unlist() %>% .[2])


R1_name <- fq_fs[keep_R1]
R2_name <- fq_fs[keep_R2]


df <- data.frame(sampleid = sample,
                 forward = R1_name,
                 reverse = R2_name
                 )
colnames(df) <- c("sample-id","forward-absolute-filepath","reverse-absolute-filepath")

write.table(df,file = output,quote = F,sep = "\t",row.names = F,col.names = T)

# 
# 
# 












