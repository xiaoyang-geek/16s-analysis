
suppressPackageStartupMessages(library(argparse))
docstring = "绘制alpha稀释曲线"

myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")

#输入
myparser$add_argument("-i","--alpha_rarefaction_outdir", help="")
myparser$add_argument("-g","--groupfile", help="")
myparser$add_argument("-c","--color_by",default = "group", help="")    # sample.id 或者 group
args <- myparser$parse_args()


# faith_file <- paste0(args$alpha_rarefaction_outdir,"/export/faith_pd.csv")
# obs_file <- paste0(args$alpha_rarefaction_outdir,"/export/observed_features.csv")
# shan_file <- paste0(args$alpha_rarefaction_outdir,"/export/shannon.csv")
# chao1_file <- paste0(args$alpha_rarefaction_outdir,"/export/chao1.csv")
# simpson_file <- paste0(args$alpha_rarefaction_outdir,"/export/simpson.csv")
# 




library(ggplot2)
library(reshape2)
library(dplyr)
library(stringr)
library(forcats)
options(max.print = 20)


rare_rarefaction_dir <- args$alpha_rarefaction_outdir 

group <- read.table(args$groupfile,header = T)
group$group <- fct_inorder(group$group)
group_level <- group$group %>% levels()


myPalette <- c('#0072b5',"#bc2c29","#20854e","#ef7c1c","#EE4C97","#6E568C","#223D6C","#D20A13","#FFD121")


indicator_files <- list.files(paste0(rare_rarefaction_dir,"/export/"),pattern = ".csv",full.names = T)
names <- base::basename(indicator_files) %>% str_remove(".csv")


# 合并数据
df_long_merge <- data.frame()
# i = 1
for (i in 1:length(indicator_files)) {

  df <- read.csv(indicator_files[i])
  df_long <-  melt(df) %>% mutate(depth = variable %>% str_remove("_.*") %>% 
                                          str_remove("depth.") %>% as.numeric(),
                                  iteration = variable %>% str_remove(".*\\.") %>% 
                                          as.numeric(),
                                  indicator_type = names[i]) %>% 
    select(-variable)
  

  # 每个样本每个深度的迭代重复取均值
  df_long <- df_long %>% group_by(sample.id,depth) %>% summarise(n = n(),value = sum(value)/n,
                                                           group = group[1],
                                                           indicator_type = indicator_type[1],
                                                           sample.id = sample.id[1])
  df_long_merge <- rbind(df_long_merge,df_long)
}

dim(df_long_merge)
df_long_merge$group <- factor(df_long_merge$group,levels = group_level)
df_long_merge$indicator_type %>% unique()
df_long_merge$indicator_type <- factor(df_long_merge$indicator_type,levels = c("observed_features","chao1","shannon","simpson","faith_pd"))
write.csv(df_long_merge,file = paste0(rare_rarefaction_dir,"/alpha_rarefaction_plotdata.csv"))


# 绘制曲线图
# i = names[1]


if (args$color_by == "group") {
  
  myPalette <- c('#0072b5',"#bc2c29","#20854e","#ef7c1c","#EE4C97","#6E568C","#223D6C","#D20A13","#FFD121")

  p <- ggplot(df_long_merge, aes(depth, value, color = group,group = sample.id)) + 
    geom_smooth(se=F, method = "lm",formula = y ~ log(x),size = 0.5) + 
    scale_color_manual(values=myPalette) + 
    # scale_x_continuous(breaks = scale)+
    theme_bw() + 
    facet_wrap(~indicator_type,nrow = 1,scales = "free")+
    theme(panel.grid=element_blank(), strip.text = element_text(size = 12),
          plot.title = element_text(lineheight=2.5, face="bold",hjust=0.5)) + 
    ylab("") +
    xlab("Number of Reads Sampled")

}else{
  
  myPalette <- c("#FF4040", "#228B22", "#FFFF33", "#0000FF", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#999999", "#458B74", "#A52A2A", "#8470FF", "#53868B", "#8B4513", "#6495ED", "#8B6508", "#556B2F", "#CD5B45", "#483D8B", "#EEC591", "#8B0A50", "#696969", "#8B6914", "#008B00", "#8B3A62", "#20B2AA", "#8B636C", "#473C8B", "#36648B", "#9ACD32","#68838B","#7A8B8B","#CDBE70","#D3D3D3","#EEA2AD","#EE9572","#FFA500","#8B4789","#548B54","#2E8B57","#F4A460","#3A5FCD","#6959CD","#8B4726","#B0E0E6","#EECBAD","#CD69C9","#EE4000","#436EEE","#8B8B00","#8B7E66","#CD853F","#8B7B8B","#8B3626","#00C5CD","#008B45","#D2B48C","#EED2EE","#CDCD00","#CD3278","#836FFF","#FF4500","#7D26CD","#7FFF00","#6495ED","#006400","#9A32CD","slateblue2","slategray3","tan1","violetred2","thistle2","#00868B","royalblue2","palegreen1","palevioletred2","powderblue","purple3","orangered2","olivedrab2","maroon2","orange3","lightskyblue1","lightgoldenrod2","firebrick2","deepskyblue","cyan1","bisque","chartreuse","khaki2","midnightblue","seashell2","plum2","yellowgreen","tomato3","violetred4","magenta","chocolate2","darkorange3","#CD853F","#8B7B8B","#8B3626","#00C5CD","#008B45","#D2B48C","#EED2EE","#CDCD00","#CD3278","#836FFF","#FF4500","#7D26CD","#7FFF00","#6495ED","#006400","#9A32CD","slateblue2","slategray3","tan1","violetred2","thistle2","#00868B","royalblue2","palegreen1","palevioletred2","powderblue","purple3","orangered2","olivedrab2","maroon2","orange3","lightskyblue1","lightgoldenrod2","firebrick2","deepskyblue","cyan1","bisque","chartreuse","khaki2","midnightblue","seashell2","plum2","yellowgreen","tomato3","violetred4","magenta","chocolate2","darkorange3","#F4A460","#3A5FCD","#6959CD","#8B4726","#B0E0E6","#EECBAD","#CD69C9","#EE4000","#436EEE","#8B8B00","#8B7E66","#CD853F","#8B7B8B","#8B3626","#00C5CD","#008B45","#D2B48C","#EED2EE","#CDCD00","#CD3278","#836FFF","#FF4500","#7D26CD","#7FFF00","#6495ED","#006400","#9A32CD","slateblue2","slategray3","tan1","violetred2","thistle2","#00868B","royalblue2","palegreen1","palevioletred2","powderblue","purple3","orangered2","olivedrab2","maroon2","orange3","lightskyblue1","lightgoldenrod2","firebrick2","deepskyblue","cyan1","bisque","chartreuse","khaki2","midnightblue","seashell2","plum2","yellowgreen","tomato3","violetred4","magenta","chocolate2","darkorange3","#CD853F","#8B7B8B","#8B3626","#00C5CD","#008B45","#D2B48C","#EED2EE","#CDCD00","#CD3278","#836FFF","#6495ED", "#8B6508", "#556B2F", "#CD5B45", "#483D8B", "#EEC591", "#8B0A50", "#696969", "#8B6914", "#008B00", "#8B3A62", "#20B2AA", "#8B636C", "#473C8B", "#36648B", "#9ACD32","#68838B","#7A8B8B","#CDBE70","#D3D3D3","#EEA2AD","#EE9572","#FFA500","#8B4789","#548B54","#2E8B57","#F4A460","#3A5FCD","#6959CD","#8B4726","#B0E0E6","#EECBAD","#CD69C9","#EE4000","#436EEE","#8B8B00","#8B7E66","#CD853F","#8B7B8B","#8B3626","#00C5CD","#008B45","#D2B48C","#EED2EE","#CDCD00","#CD3278","#836FFF","#FF4500","#7D26CD","#7FFF00","#6495ED","#006400","#9A32CD","slateblue2","slategray3","tan1","violetred2")
  
  
  p <- ggplot(df_long_merge, aes(depth, value, color = sample.id)) + 
    geom_smooth(se=F, method = "lm",formula = y ~ log(x),size = 0.5) + 
    scale_color_manual(values=myPalette) + 
    # scale_x_continuous(breaks = scale)+
    theme_bw() + 
    facet_wrap(~indicator_type,nrow = 1,scales = "free")+
    theme(panel.grid=element_blank(), strip.text = element_text(size = 12),
          plot.title = element_text(lineheight=2.5, face="bold",hjust=0.5)) + 
    ylab("") +
    xlab("Number of Reads Sampled")
  
  
  
}

ggsave(filename = paste0(rare_rarefaction_dir,"/alpha_rarefaction_curves_plot.pdf"),width = 12,height = 4,plot = p)


#生成log文件
# log_file <- paste0(args$alpha_rarefaction_outdir,"/curves_plot_complete.log")
# write(x = "alpha_rarefaction_curves.R complete!",file = log_file)


