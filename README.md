# 16S rRNA 扩增子测序分析流程

> 从双端 FASTQ 到物种注释、多样性分析、群落可视化与 LEfSe 差异分析的学习笔记与可复用流程。

> 作者：xiaoyang · GitHub: [@xiaoyang-geek](https://github.com/xiaoyang-geek)

![QIIME 2](https://img.shields.io/badge/QIIME%202-2023.5-2f6f9f)
![R](https://img.shields.io/badge/R-4.2-276DC3?logo=r&logoColor=white)
![LEfSe](https://img.shields.io/badge/LEfSe-bioconda-2E8B57)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20WSL-lightgrey)

## 项目简介

本仓库整理了我学习 16S rRNA 扩增子测序数据分析时形成的笔记、流程命令和可复用脚本。流程以 **QIIME 2 2023.5** 为主，结合 **R 4.2** 完成特征表抽平/标准化、Alpha/Beta 多样性、物种组成可视化和 LEfSe 输入制作，最后使用 **LEfSe** 寻找组间标志物种。

仓库只保留文档、脚本、环境文件和示例分组表，**不包含原始测序数据、SILVA 分类器、`.qza/.qzv` 文件或分析结果**，方便在 GitHub 上阅读和版本管理。

## 分析内容

- 输入文件准备：双端 FASTQ、`sample_group.txt`、`manifest.txt`
- QIIME 2 数据导入与 Phred33 质量声明
- cutadapt 去除扩增引物
- DADA2 去噪生成 ASV 特征表和代表序列
- 基于 SILVA 138 的 `classify-sklearn` 物种注释
- 物种注释表整理（NA/uncultured/未培养类群标签补全）
- MAFFT + FastTree 系统发育树构建
- 特征表抽平、Hellinger 标准化、Phylogenetic/Genus 等高阶分类汇总
- Alpha 多样性：稀释曲线、箱线图、Wilcoxon 两两比较
- Beta 多样性：PCA、PCoA、NMDS、PERMANOVA 与 ANOSIM
- 物种组成可视化：Venn 图、分组/样本相对丰度堆叠柱状图
- LEfSe 差异物种分析：LDA score 图与分支图

## 流程总览

```mermaid
flowchart TD
    A["双端 FASTQ<br/>+ sample_group.txt"] --> B["generate_manifestfile.R<br/>生成 manifest.txt"]
    B --> C["qiime_import.sh<br/>导入 QIIME 2"]
    C --> D["qiime_cutadapt.sh<br/>去除引物"]
    D --> E["qiime_denoise.sh<br/>DADA2 去噪"]
    E --> F["feature-table.qza<br/>feature-seq.qza"]
    F --> G["qiime_feature_classifier.sh<br/>SILVA 物种注释"]
    F --> H["generate_phylogenetic_tree.sh<br/>系统发育树"]
    F --> I["get_rare_max_depth +<br/>alpha_rarefaction.sh"]
    F --> J["rare_feature_table.R<br/>抽平"]
    J --> K["norm_feature_table.R<br/>Hellinger 标准化"]
    K --> L["beta_diversity_*.R<br/>PCA / PCoA / NMDS / ANOSIM"]
    G --> M["modified_taxonomy_table.R<br/>taxonomy_modified.tsv"]
    M --> N["generate_lefse_input.R<br/>LEfSe 输入"]
    N --> O["run_lefse.sh<br/>LDA score + 分支图"]
    M --> P["taxon_stack_barplot.R<br/>物种组成堆叠图"]
    E --> Q["venn_plot.R<br/>分组 Venn 图"]
```

## 仓库结构

```text
16s-analysis/
├── README.md
├── docs/
│   ├── 16S-amplicon-analysis-notes.md    # 整理后的完整 Markdown 笔记
│   └── 16S-amplicon-analysis-notes.pdf   # 原始 PDF 版笔记（仅替换示例路径中的用户名；链接以 Markdown 版为准）
├── environment/
│   ├── qiime2-2023.5-py38-linux-conda.yml
│   └── install_r_packages.R
├── examples/
│   └── sample_group.txt                  # 仅演示输入格式
├── scripts/                              # 23 个流程脚本
└── .gitignore
```

## 快速开始

> 所有命令都在仓库根目录下执行。示例使用 Linux/WSL + conda；macOS 也可以安装 conda 运行，但本笔记主要在 Linux/WSL 下整理。

### 1. 获取仓库

```bash
git clone https://github.com/xiaoyang-geek/16s-analysis.git
cd 16s-analysis
```

### 2. 创建 R 环境

```bash
conda create -n 16s python=3.8
conda activate 16s
conda install -c conda-forge r-base=4.2

# 安装流程需要的 R 包（argparse、tidyverse、vegan、phyloseq、ggvenn 等）
Rscript environment/install_r_packages.R
```

### 3. 创建 QIIME 2 和 LEfSe 环境

```bash
# QIIME 2 2023.5，使用仓库里的官方环境文件
conda env create -n qiime2 --file environment/qiime2-2023.5-py38-linux-conda.yml

# LEfSe（run_lefse.sh 会自动激活 lefse 环境）
conda create -n lefse python=3.9
conda install -n lefse -c bioconda lefse
```

### 4. 准备数据库、FASTQ 和分组表

```bash
mkdir -p database fq

# 以 V4 区 515F/806R 分类器为例（约 148 MB）
curl -L -o database/silva-138-99-515-806-nb-classifier.qza \
  https://data.qiime2.org/2023.5/common/silva-138-99-515-806-nb-classifier.qza
```

- 把双端 FASTQ 放到 `fq/`，建议命名为 `<sample>_1.fastq.gz` / `<sample>_2.fastq.gz`。
- 将自己的分组表放到根目录 `sample_group.txt`；格式示例见 [`examples/sample_group.txt`](examples/sample_group.txt)。
- 分类器也可以从 [QIIME 2 分类器资源](https://library.rachis.org/data-resources) 下载。分类器版本需与 QIIME 2 版本匹配。本笔记记录的是 2023.5 流程，示例中的引物为 341F/806R（V3–V4），命令沿用 515F/806R 分类器；当前 QIIME 2 更推荐全长分类器，区域差异通常很小，复现时请按版本选择。

### 5. 按文档逐步运行

完整的命令、输入/输出说明、参数解释和常见问题见：

- [Markdown 版笔记](docs/16S-amplicon-analysis-notes.md)
- [PDF 版笔记](docs/16S-amplicon-analysis-notes.pdf)

## 脚本索引

<details>
<summary>查看全部 23 个脚本</summary>

| 阶段 | 脚本 | 作用 |
| --- | --- | --- |
| 输入准备 | `generate_manifestfile.R` | 根据 FASTQ 目录、文件后缀和分组表生成 `manifest.txt` |
| 数据导入 | `qiime_import.sh` | 导入双端 FASTQ，生成 `demuxed.qza` / `.qzv` |
| 引物去除 | `qiime_cutadapt.sh` | 使用 cutadapt 去除两端引物并导出 trim 后序列 |
| 去噪 | `qiime_denoise.sh` | DADA2 去噪，生成 ASV 特征表/代表序列、统计和 TSV 导出 |
| 物种注释 | `qiime_feature_classifier.sh` | `classify-sklearn` 物种注释；过滤真核/叶绿体/线粒体序列 |
| 注释整理 | `modified_taxonomy_table.R` | 补全 NA 分类标签，规范 uncultured 等物种名 |
| 系统发育树 | `generate_phylogenetic_tree.sh` | MAFFT 比对 + FastTree 建树，导出有根/无根树 |
| 抽平 | `rare_feature_table.R` | 按最小样本深度抽平（`set.seed(1000)`） |
| 标准化 | `norm_feature_table.R` | 对抽平表做 Hellinger 标准化 |
| 高阶汇总 | `summary_feature_table_2_high_level.R` | 汇总 Phylum–Genus 丰度表 |
| Alpha | `get_rare_max_depth` | 计算最小样本 reads 数 |
| Alpha | `alpha_rarefaction.sh` | QIIME 2 `diversity alpha-rarefaction`，导出多样性指标 |
| Alpha | `alpha_rarefaction_curves.R` | 绘制稀释曲线 |
| Alpha | `alpha_rarefaction_boxplot.R` | 绘制箱线图，Wilcoxon 两两比较 + BH 校正 |
| Beta | `beta_diversity_pca.R` | Hellinger 表的 PCA，并标注 PERMANOVA 结果 |
| Beta | `beta_diversity_pcoa_nmds.R` | Bray–Curtis PCoA / NMDS，并标注 PERMANOVA 结果 |
| Beta | `beta_diversity_anosim_boxplot.R` | ANOSIM 分析及箱线图 |
| 可视化 | `venn_plot.R` | 分组 Venn 图（特征交集 / 分组特有特征） |
| 可视化 | `taxon_stack_barplot.R` | 分组/样本物种相对丰度堆叠柱状图（top 20 + Other） |
| LEfSe | `generate_lefse_input.R` | 生成 LEfSe 输入表（分组行 + 样本行 + 各级分类） |
| LEfSe | `run_lefse.sh` | `lefse_format_input.py` + `lefse_run.py` + 自定义绘图 |
| LEfSe | `lefse_plot_res.py` | LDA score 条形图（自定义配色） |
| LEfSe | `lefse_plot_cladogram.py` | LEfSe 分支图（自定义配色） |

</details>

## 环境与版本

| 组件 | 版本 / 来源 |
| --- | --- |
| QIIME 2 | 2023.5，`environment/qiime2-2023.5-py38-linux-conda.yml` |
| R | 4.2（`16s` conda 环境） |
| R 包 | 见 `environment/install_r_packages.R` |
| LEfSe | bioconda（`lefse` conda 环境） |
| 物种注释数据库 | SILVA 138 99% OTUs；当前推荐全长分类器，本笔记 2023.5 示例使用 515F/806R 分类器 |

脚本里的 conda 激活路径默认使用 `$HOME/miniconda3`。如果你的 Miniconda/Anaconda 安装在其他位置，请修改脚本开头的 `source` 行。

> 说明：QIIME 2 2023.5 等旧版文档（截止 2024.10）已从官网下线并归档到 Zenodo；下面的参考链接使用当前文档入口，2023.5 的具体命令以本笔记为准。

## 数据与隐私

- 仓库不包含任何真实测序数据或分析结果；`examples/sample_group.txt` 仅用于演示输入格式。
- `.gitignore` 已排除 `fq/`、`database/`、`*.qza`、`*.qzv`、`output/` 等大文件和分析产物，避免误提交。
- 笔记中的示例路径使用 `/home/xiaoyang/miniconda3/...`，实际运行时请按自己的环境修改。

## 使用与致谢

本仓库是个人学习与作品展示用的流程整理，欢迎参考。流程命令主要参考 QIIME 2 和 LEfSe 官方文档；引用或复用本仓库内容时请注明来源，第三方工具、数据库和文档请遵循各自官方许可。

主要参考：

- [QIIME 2 文档（当前版本）](https://docs.qiime2.org/en/stable/)
- [QIIME 2 旧版文档归档（Zenodo，含 2023.5）](https://doi.org/10.5281/zenodo.24082639)
- [QIIME 2 插件参考](https://docs.qiime2.org/en/stable/references/available-plugins/)
- [QIIME 2 分类器资源](https://library.rachis.org/data-resources)
- [LEfSe](https://github.com/SegataLab/lefse)
- [SILVA rRNA database](https://www.arb-silva.de/)

## English Overview

A curated 16S rRNA amplicon analysis workflow built on QIIME 2 2023.5, R 4.2 and LEfSe. It covers manifest generation, QIIME 2 import, primer trimming with cutadapt, DADA2 denoising, SILVA-based taxonomy assignment, phylogenetic tree construction, rarefaction and Hellinger normalization, alpha/beta diversity analysis, taxonomic visualization, and LEfSe biomarker discovery. The repository contains my study notes in Chinese, reusable wrapper scripts, environment files and a format-only example metadata file. Raw sequencing data, reference databases and analysis outputs are intentionally excluded.
