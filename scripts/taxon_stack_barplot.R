suppressPackageStartupMessages(library(argparse))

docstring = "绘制物种堆叠条形图"
myparser <- ArgumentParser(description = docstring)

myparser$add_argument("feature_table_file", nargs=1, help="抽平的特征表文件")
myparser$add_argument("sample_group_file", nargs=1, help="样本和分组对应的文件")
myparser$add_argument("taxon_file", nargs=1, help="物种注释文件")
myparser$add_argument("--outdir", default="./", help="指定输出的路径")
args <- myparser$parse_args()

library(forcats)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(reshape2)

# 读取文件
feature_table <- read.table(args$feature_table_file, header=T, row.names=1, check.names=F)
group_data <- read.table(args$sample_group_file, header=T, row.names=1)
taxon_table <- read.table(args$taxon_file, header=T, row.names=1, check.names=F)

# === 智能取交集（已处理真核过滤后的行名不匹配）===
common_rows <- intersect(rownames(feature_table), rownames(taxon_table))
if (length(common_rows) == 0) {
  stop("❌ 错误：两个文件完全没有共同的 Feature.ID！请检查是否来自同一批数据")
}
if (length(common_rows) < nrow(feature_table)) {
  cat("⚠️ 警告：feature_table 和 taxon_table 行名不完全一致，已自动保留共同部分（", length(common_rows), "个 ASV）\n")
}
feature_table <- feature_table[common_rows, , drop=FALSE]
taxon_table <- taxon_table[common_rows, , drop=FALSE]

outdir <- args$outdir
feature_table_relative <- data.frame(prop.table(as.matrix(feature_table), 2), check.names=F) * 100

# ====================== 核心绘图函数（完整版，已修复分组顺序） ======================
taxo_stack_bar_plot <- function(feature_table,
                                group_data,
                                taxon_table,
                                level,
                                top = 20,
                                x = "sample",
                                sample_sort_by = "group",
                                facet = F,
                                facet_by = "group",
                                colors = c('#0072b5',"#ef7c1c","#EE4C97","#8b8378","#20854e","#6E568C","#7CC767","#223D6C","#458b73","#BF5B17","#FFD121","#00cffe","#ff82ca","#02d984","#82b8ff","#6D9EC1","#B2DF8A","#FB9A99","#8c008b","#A6761D","#666666"),
                                select_otu = NULL,
                                width = 10,
                                height = 6,
                                outdir = NULL,
                                prefix = "",
                                y_lab = "relative abundance (%)"){
  
  if (!dir.exists(outdir)) dir.create(outdir, recursive=TRUE)
  
  if (level == "s") {
    pat <- paste0(level,"__.*")
  } else {
    pat <- paste0(level,"__.*;")
  }
  
  level_name <- case_when(level == "k" ~ "Kingdom", level == "p" ~ "Phylum", level == "c" ~ "Class",
                          level == "o" ~ "Order", level == "f" ~ "Family", level == "g" ~ "Genus",
                          level == "s" ~ "Species")
  
  taxon_table_tmp <- taxon_table[, level_name, drop=FALSE]
  colnames(taxon_table_tmp) <- "taxonomy"
  
  feature_table_taxon <- cbind(feature_table, taxon_table_tmp)
  feature_table_taxon$OTU <- rownames(feature_table_taxon)
  
  feature_table_taxon_melt <- melt(feature_table_taxon, id.vars=c("taxonomy","OTU"), variable.name="sample")
  
  group_data$sample <- rownames(group_data)
  feature_table_taxon_melt <- left_join(feature_table_taxon_melt, group_data)
  
  group_num <- group_data %>% group_by(group) %>% count()
  colnames(group_num) <- c("group","sample_num")
  
  num <- top - 1
  lump <- fct_lump_n(feature_table_taxon_melt$taxonomy, n=num, w=feature_table_taxon_melt$value)
  feature_table_taxon_melt$lump <- lump
  
  taxo_level <- feature_table_taxon_melt %>% 
    group_by(lump) %>% summarise(n=sum(value)) %>% arrange(desc(n)) %>% 
    pull(1) %>% head(top)
  
  feature_table_taxon_melt$lump <- lump %>% 
    factor(levels=taxo_level) %>% 
    fct_relevel("Other", after=num)
  
  feature_table_taxon_melt_group <- feature_table_taxon_melt %>% 
    left_join(group_num) %>% mutate(value = value / sample_num)

  # ====================== 保留分组在 sample_group_file 中的出现顺序 ======================
  # 按你文件里分组第一次出现的顺序（GSB_1st 最前），彻底解决字母排序问题
  group_order <- unique(as.character(group_data$group))
  
  feature_table_taxon_melt$group <- factor(feature_table_taxon_melt$group, 
                                           levels = group_order)
  feature_table_taxon_melt_group$group <- factor(feature_table_taxon_melt_group$group, 
                                                 levels = group_order)
  # ====================== 新增代码结束 ======================
  
  # 绘图
  if (x == "sample") {
    p <- ggplot(feature_table_taxon_melt, aes(sample, value, fill=lump)) +
      geom_bar(stat="identity") +
      theme_bw() + labs(y=y_lab) +
      theme(axis.text.x = element_text(angle=45, hjust=1, colour="black")) +
      facet_grid(cols=vars(group), scales="free_x", space="free_x") +
      scale_y_continuous(expand=c(0.01,0)) +
      scale_fill_manual(values=colors, name=level_name) +
      theme(legend.position="right", legend.key.size=unit(0.5,"cm")) +
      guides(fill=guide_legend(ncol=1))
  } else if (x == "group") {
    p <- ggplot(feature_table_taxon_melt_group, aes(group, value, fill=lump)) +
      geom_bar(stat="identity") +
      theme_bw() + labs(y=y_lab) +
      theme(axis.text.x = element_text(angle=45, hjust=1, colour="black")) +
      scale_y_continuous(expand=c(0.01,0)) +
      scale_fill_manual(values=colors, name=level_name) +
      theme(legend.position="right", legend.key.size=unit(0.5,"cm")) +
      guides(fill=guide_legend(ncol=1, title=level_name))
  }
  
  if (facet == T) {
    p <- p + facet_grid(cols=vars(.data[[facet_by]]), scales="free_x", space="free_x") +
      theme(strip.text=element_text(size=10))
  }
  
  if (!is.null(outdir)) {
    ggsave(filename=paste0(outdir,"/",prefix,x,"_",level_name,"_",top,"_taxo_stack_barplot.pdf"),
           plot=p, width=width, height=height)
  }
  return(p)
}

# ====================== 主流程 ======================
# 分组堆叠图
group_stack_outdir <- paste0(outdir,"/group/")
dir.create(group_stack_outdir, recursive=TRUE, showWarnings=FALSE)

l = c("p","c","o","f","g","s")
for (i in l) {
  p1 <- taxo_stack_bar_plot(feature_table=feature_table_relative,
                            group_data=group_data,
                            taxon_table=taxon_table,
                            level=i, x="group", facet=F, top=20,
                            outdir=group_stack_outdir, width=7, height=5)
}

# 样本堆叠图
sample_stack_outdir <- paste0(outdir,"/sample/")
dir.create(sample_stack_outdir, recursive=TRUE, showWarnings=FALSE)

sample_num <- ncol(feature_table)
width <- 4 + sample_num * 0.25

for (i in l) {
  p1 <- taxo_stack_bar_plot(feature_table=feature_table_relative,
                            group_data=group_data,
                            taxon_table=taxon_table,
                            level=i, x="sample", facet=T, top=20,
                            outdir=sample_stack_outdir, width=width, height=5)
}

cat("✅ 堆叠柱状图绘制完成！输出目录：", outdir, "\n")