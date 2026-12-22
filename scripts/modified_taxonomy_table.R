


suppressPackageStartupMessages(library(argparse))

docstring = "修改taxonomy table"
myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")
myparser$add_argument("-i","--input", default="feature_table", help="输入的特征表名字")
myparser$add_argument("-o","--output", default="rare_feature_table", help="输出的特征表名字")
args <- myparser$parse_args()



# args <- list(input = "./output/taxonomy/export/taxonomy.tsv",
#              output =  "./output/taxonomy/export/taxonomy_modified.tsv")


library(dplyr)
library(stringr)
library(tidyr)

taxon <- read.table(args$input,sep = "\t",header = T)

taxon <- taxon[,-3]
# colnames(taxo)

level_name <- c( "Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")

# level_name <- c(d = "Domain",p = "Phylum",c = "Class",o = "Order",f = "Family",g = "Genus",s = "Species")
# level_name_1 <- c("d","p","c","o","f","g","s")

s_need_rename <- c("uncultured","human_gut","gut_metagenome","metagenome","unidentified")


taxon <- taxon %>% separate(col = Taxon,into = level_name,sep = "; ")

name = level_name[7]

# i = 336

# 填补NA用注释到到的taxon 在尾部追加注释到的上层水平的物种
for (i in 1:nrow(taxon)) {
  
  na_level <- colnames(taxon)[taxon[i,] %>% unlist() %>% is.na()]
  na_level_s1 <- str_sub(na_level,1,1) %>% str_to_lower() 
  
  know_level <- colnames(taxon)[taxon[i,] %>% unlist() %>% is.na() %>% !.]
  know_level_taxon <- taxon[i,know_level] %>% unlist()
  
  know_level_last <- colnames(taxon)[taxon[i,] %>% unlist() %>% is.na() %>% !.] %>% .[length(.)]
  know_level_last_s1 <-  str_sub(know_level_last,1,1) %>% str_to_lower() 
  
  know_level_last_taxon <- taxon[i,know_level_last] %>% str_remove(paste0(know_level_last_s1,"__"))
  
  taxon[i,] <- c(know_level_taxon,paste0(na_level_s1,"__un_",know_level_last_s1,"_",know_level_last_taxon))
  
}



# i = 26
# 对s水平的"uncultured","human_gut","gut_metagenome","metagenome","unidentified"进行修饰，在尾部追加注释到的上层水平的物种
for (i in 1:nrow(taxon)) {
  
  need_rename_level <- colnames(taxon)[taxon[i,] %>% unlist() %>% str_detect(pattern = paste(s_need_rename,collapse = "|"))]
  
  need_rename_level_s1 <- str_sub(need_rename_level,1,1) %>% str_to_lower() 
  
  know_level <- colnames(taxon)[taxon[i,] %>% unlist() %>% str_detect(pattern = paste(s_need_rename,collapse = "|")) %>% !.]
  know_level_taxon <- taxon[i,know_level] %>% unlist()

  know_level_last <- colnames(taxon)[taxon[i,] %>% unlist() %>% str_detect(pattern = paste(s_need_rename,collapse = "|")) %>% !.] %>% .[length(.)]
  
  know_level_last_s1 <-  str_sub(know_level_last,1,1) %>% str_to_lower() 
  
  know_level_last_taxon <- taxon[i,know_level_last] %>% str_remove(paste0(know_level_last_s1,"__"))
  
  taxon[i,] <- c(know_level_taxon,paste0(need_rename_level_s1,"_",know_level_last_s1,"_",know_level_last_taxon))
  
}


write.table(taxon,file = args$output,quote = F,row.names = F,col.names = T,sep = "\t")












