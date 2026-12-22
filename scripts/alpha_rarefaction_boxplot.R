suppressPackageStartupMessages(library(argparse))
docstring = "绘制alpha指标的箱线图（仅显示显著比较，BH校正）"

myparser <- ArgumentParser(description=docstring, formatter_class="argparse.RawTextHelpFormatter")

myparser$add_argument("-i","--alpha_rarefaction_outdir", help="alpha rarefaction 输出目录")
myparser$add_argument("-g","--groupfile", help="分组文件")
args <- myparser$parse_args()

# 加载包
library(ggplot2)
library(reshape2)
library(dplyr)
library(ggpubr)
options(max.print = 20)
library(forcats)
library(stringr)
library(tidyr)
library(rlang)

rare_rarefaction_dir <- args$alpha_rarefaction_outdir 

# 读取分组
group <- read.table(args$groupfile, header = TRUE, stringsAsFactors = FALSE)
colnames(group)[1] <- "sample.id"                    
group$group <- fct_inorder(group$group)
group_level <- levels(group$group)

myPalette <- c('#0072b5',"#bc2c29","#20854e","#ef7c1c","#EE4C97","#6E568C","#223D6C","#D20A13","#FFD121")

# ====================== 读取并合并数据 ======================
indicator_files <- list.files(paste0(rare_rarefaction_dir,"/export/"), pattern = ".csv", full.names = TRUE)
names <- basename(indicator_files) %>% str_remove(".csv")

# 合并数据
df_long_merge <- data.frame()
for (i in 1:length(indicator_files)) {
  
  df <- read.csv(indicator_files[i])
  df_long <- melt(df) %>% 
    mutate(depth = variable %>% str_remove("_.*") %>% str_remove("depth.") %>% as.numeric(),
           iteration = variable %>% str_remove(".*\\.") %>% as.numeric(),
           indicator_type = names[i]) %>% 
    select(-variable)
  
  # 选择传入的最大抽样深度时的指标
  maxdep <- max(df_long$depth)
  df_long <- df_long %>% filter(depth == maxdep)
  
  df_long <- df_long %>% 
    group_by(sample.id) %>% 
    summarise(value = mean(value),
              indicator_type = first(indicator_type))
  
  df_long_merge <- rbind(df_long_merge, df_long)
}

df_long_merge <- left_join(df_long_merge, group %>% select(sample.id, group), by = "sample.id")

df_long_merge$group <- factor(df_long_merge$group, levels = group_level)

# 【已移除 faith_pd】
df_long_merge$indicator_type <- factor(df_long_merge$indicator_type, 
                                       levels = c("observed_features","chao1","shannon","simpson"))

# ====================== 显著性检验 ======================
cat("\n=== 开始进行两两比较显著性检验（Wilcoxon + BH校正） ===\n\n")

stat.test.list <- list()
pvalue_table_list <- list()

# 只保留需要的4个指标
indicators_to_keep <- c("observed_features", "chao1", "shannon", "simpson")

for (ind in indicators_to_keep) {
  subdata <- df_long_merge %>% filter(indicator_type == ind)
  
  cat(sprintf("【%s】\n", ind))
  
  # 计算原始 p 值
  pwc_raw <- pairwise.wilcox.test(subdata$value, subdata$group, 
                                  p.adjust.method = "none", exact = FALSE)
  
  # 计算校正 p 值
  pwc_adj <- pairwise.wilcox.test(subdata$value, subdata$group, 
                                  p.adjust.method = "BH", exact = FALSE)
  
  # 输出到终端
  cat("原始 p 值矩阵 (Raw p-value):\n")
  print(round(pwc_raw$p.value, 5))
  
  cat("\nBH校正后 p 值矩阵 (Adjusted p-value):\n")
  print(round(pwc_adj$p.value, 5))
  
  # 构建长格式表格
  raw_df <- as.data.frame(as.table(pwc_raw$p.value)) %>%
    filter(!is.na(Freq)) %>%
    rename(group1 = Var1, group2 = Var2, p.raw = Freq)
  
  adj_df <- as.data.frame(as.table(pwc_adj$p.value)) %>%
    filter(!is.na(Freq)) %>%
    rename(group1 = Var1, group2 = Var2, p.adj = Freq)
  
  p_long <- raw_df %>%
    left_join(adj_df, by = c("group1", "group2")) %>%
    mutate(indicator_type = ind,
           p.signif = case_when(
             p.adj < 0.001 ~ "***",
             p.adj < 0.01  ~ "**",
             p.adj < 0.05  ~ "*",
             TRUE ~ "ns"
           )) %>%
    select(indicator_type, group1, group2, p.raw, p.adj, p.signif)
  
  cat(sprintf("→ 显著比较（p.adj < 0.05）：%d 个\n\n", sum(p_long$p.signif != "ns")))
  
  stat.test.list[[ind]] <- p_long %>% filter(p.signif != "ns")
  pvalue_table_list[[ind]] <- p_long
}

stat.test.sig <- bind_rows(stat.test.list)
all_pvalues <- bind_rows(pvalue_table_list)

# ====================== 输出表格 ======================
output_csv <- "./alpha_pairwise_pvalues.csv"

write.csv(all_pvalues %>% 
            arrange(indicator_type, p.adj),
          file = output_csv, 
          row.names = FALSE, 
          quote = FALSE)

cat(sprintf("✅ 已输出完整 p 值表格（包含原始p和校正p）：\n   %s\n", output_csv))

# ====================== 绘图 ======================
# 防报错：去重 + 计算 y.position
stat.test.sig <- stat.test.sig %>%
  distinct(indicator_type, group1, group2, .keep_all = TRUE)

max_vals <- df_long_merge %>% 
  group_by(indicator_type) %>% 
  summarise(max_value = max(value, na.rm = TRUE))

if (nrow(stat.test.sig) > 0) {
  stat.test.sig <- stat.test.sig %>% 
    left_join(max_vals, by = "indicator_type") %>%
    group_by(indicator_type) %>%
    arrange(group1, group2) %>%
    mutate(row_n = row_number(),
           y.position = max_value * (1.08 + 0.08 * (row_n - 1)))
}

p <- ggplot(df_long_merge, aes(x = group, y = value, fill = group)) +
  geom_boxplot(width = 0.45, outlier.size = 0.8, outlier.shape = 21) +
  facet_wrap(~ indicator_type, scale = "free_y", nrow = 1) +
  scale_fill_manual(values = myPalette) +
  theme_bw() +
  ylab("Alpha Diversity Index") +
  theme(axis.title.x = element_blank(),
        strip.text = element_text(size = 13, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.20)))

if (nrow(stat.test.sig) > 0) {
  p <- p + stat_pvalue_manual(
    stat.test.sig,
    label = "p.signif",
    tip.length = 0.01,
    vjust = 0.4,
    step.increase = 0.08,
    hide.ns = TRUE,
    inherit.aes = FALSE,
    na.rm = TRUE
  )
}

# 保存图片
ggsave(filename = paste0(rare_rarefaction_dir, "/alpha_rarefaction_boxplot_sig_only.pdf"),
       width = 12, height = 5, plot = p, dpi = 300)

cat("=== 绘图完成！PDF 已保存 ===\n")