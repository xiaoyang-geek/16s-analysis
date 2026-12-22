# 16S rRNA 扩增子测序分析笔记

> 环境：Linux / WSL2 + conda；QIIME 2 2023.5；R 4.2；LEfSe（bioconda）  
> 整理：xiaoyang  
> 说明：本笔记根据我的学习记录整理，命令中的路径均为示例，请按自己的项目目录修改。  
> 版本说明：本笔记记录 QIIME 2 2023.5 的流程。2023.5 等旧版官方文档（截止 2024.10）已从 docs.qiime2.org 下线并归档到 Zenodo；下文参考链接优先使用当前版本的文档入口，2023.5 的具体命令以本笔记和归档为准。

## 目录

- [0. 阅读说明与流程总览](#0-阅读说明与流程总览)
- [1. 环境准备](#1-环境准备)
- [2. 输入文件准备](#2-输入文件准备)
- [3. 生成 manifest 并导入 QIIME 2](#3-生成-manifest-并导入-qiime-2)
- [4. 引物去除与 DADA2 去噪](#4-引物去除与-dada2-去噪)
- [5. 物种注释、taxonomy 整理与系统发育树](#5-物种注释taxonomy-整理与系统发育树)
- [6. 特征表抽平、标准化与高阶汇总](#6-特征表抽平标准化与高阶汇总)
- [7. Alpha 多样性](#7-alpha-多样性)
- [8. Beta 多样性](#8-beta-多样性)
- [9. 物种组成可视化](#9-物种组成可视化)
- [10. LEfSe 差异物种分析](#10-lefse-差异物种分析)
- [11. 常见问题排查](#11-常见问题排查)
- [12. 参考资料](#12-参考资料)

---

## 0. 阅读说明与流程总览

### 0.1 运行约定

- 所有命令都在**仓库根目录**下执行。
- `bash scripts/*.sh` 脚本会自动激活对应的 conda 环境；直接运行 `qiime ...` 前需要先 `conda activate qiime2`。
- `Rscript scripts/*.R` 使用 `16s` 环境中的 R；运行前需要 `conda activate 16s`。
- 需要登录 RStudio Server 时，使用 `http://localhost:8787`（本机或 WSL）或 `http://<服务器IP>:8787`。
- 示例中的 `/home/xiaoyang/miniconda3/...` 只表示常见安装位置；仓库内脚本已改为 `$HOME/miniconda3/...`，方便移植。

### 0.2 流程总览

![16S rRNA 扩增子分析流程总览](images/16s-pipeline.png)

> ① 数据准备与质控 → ② 物种注释与特征表准备 → ③ 下游分析与结果展示。  
> 可编辑矢量图：[16s-pipeline.svg](images/16s-pipeline.svg)。

<details>
<summary>查看各阶段脚本与输入/输出明细</summary>

| 阶段 | 主要工具 / 脚本 | 关键输入 | 关键输出 |
| --- | --- | --- | --- |
| 输入准备 | `generate_manifestfile.R` | `fq/`、`sample_group.txt` | `output/manifest.txt` |
| 数据导入 | `qiime_import.sh`（`qiime tools import`） | `manifest.txt` | `demuxed.qza`、`demuxed.qzv` |
| 引物去除 | `qiime_cutadapt.sh`（cutadapt） | `demuxed.qza`、引物序列 | `trim_demuxed.qza`、`.qzv` |
| 去噪 | `qiime_denoise.sh`（DADA2） | `trim_demuxed.qza`、分组表 | `feature-table.qza`、`feature-seq.qza`、`dada2_stats.qzv` |
| 物种注释 | `qiime_feature_classifier.sh`（`classify-sklearn`） | `feature-seq.qza`、SILVA 分类器 | `taxonomy.qza`、`taxonomy.tsv` |
| 注释整理 | `modified_taxonomy_table.R` | `taxonomy.tsv` | `taxonomy_modified.tsv` |
| 系统发育树 | `generate_phylogenetic_tree.sh` | `feature-seq.qza` | `rooted-tree.qza`、`unrooted-tree.qza` |
| 抽平 / 标准化 | `rare_feature_table.R`、`norm_feature_table.R` | `feature-table.tsv` | `feature-table_rare.txt`、`feature-table_norm.txt` |
| Alpha 多样性 | `get_rare_max_depth`、`alpha_rarefaction.sh`、R 脚本 | `feature-table.qza`、分组表、树 | 稀释曲线、箱线图、指标表 |
| Beta 多样性 | `beta_diversity_*.R` | `feature-table_norm.txt`、分组表 | PCA / PCoA / NMDS / ANOSIM 图 |
| 物种组成 | `venn_plot.R`、`taxon_stack_barplot.R` | 特征表、分组表、注释表 | Venn 图、堆叠柱状图 |
| 差异分析 | `generate_lefse_input.R`、`run_lefse.sh` | 抽平表、分组表、注释表 | LDA score 图、LEfSe 分支图 |

</details>

### 0.3 目录约定

```text
16s-analysis/
├── fq/                         # 原始双端 FASTQ（不纳入版本控制）
├── database/                   # SILVA 分类器等（不纳入版本控制）
├── sample_group.txt            # 样本-分组表（实际分析时放在根目录）
├── output/
│   ├── manifest.txt
│   ├── qiime_import/
│   ├── qiime_cutadapt/
│   ├── denoise/
│   ├── taxonomy/
│   ├── tree/
│   ├── alpha_diversity/
│   ├── beta_diversity/
│   ├── plot/
│   └── lefse/
└── scripts/
```

---

## 1. 环境准备

### 1.1 操作系统与 conda

本流程在 Linux 环境下运行，Windows 用户建议安装 WSL2。macOS 属于 Unix-like 系统，也可以安装 conda 运行 QIIME 2，但本笔记主要按 Linux/WSL 整理；macOS 下需要选择对应的安装包。

安装 Miniconda（或 Anaconda）后，重新打开终端，确认：

```bash
conda --version
```

Miniconda 下载与安装说明见 [Miniconda 官方文档](https://docs.conda.io/projects/miniconda/en/latest/)。常见安装方式为：

```bash
bash Miniconda3-latest-Linux-x86_64.sh
```

### 1.2 创建 R 分析环境（16s）

```bash
conda create -n 16s python=3.8
conda activate 16s
conda install -c conda-forge r-base=4.2
```

这个环境主要用于运行 `Rscript` 脚本、在 RStudio 中测试和修改 R 代码。流程中的 QIIME 2 命令由 `qiime2` 环境执行，不要混淆两个环境。

### 1.3 安装 QIIME 2（2023.5）

```bash
# 可选：国内网络可以添加 QIIME 2 镜像
conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/qiime2

# 使用仓库中的官方环境文件（推荐）
conda env create -n qiime2 --file environment/qiime2-2023.5-py38-linux-conda.yml

conda activate qiime2
qiime --version
```

也可以从 QIIME 2 官网下载对应版本的 yml 后创建环境：

```bash
wget https://data.qiime2.org/distro/core/qiime2-2023.5-py38-linux-conda.yml
conda env create -n qiime2 --file qiime2-2023.5-py38-linux-conda.yml
```

参考：[QIIME 2 安装说明](https://library.rachis.org/install/qiime2)；2023.5 的旧版安装文档可在[归档](https://doi.org/10.5281/zenodo.24082639)中查看。

### 1.4 安装 RStudio Server（可选）

RStudio Server 不是流程必需，但可以在浏览器里打开 Linux/WSL 中的 R 代码，方便测试和修改。

```bash
# 1）安装 R 和系统依赖（按 Posit 官方页面选择对应系统版本）
#    参考：https://posit.co/download/rstudio-server/

# 2）安装 RStudio Server（以下 deb 适用于 Ubuntu 20.04；其他系统请替换官方链接）
sudo apt-get install gdebi-core
wget https://download2.rstudio.org/server/focal/amd64/rstudio-server-2023.06.1-524-amd64.deb
sudo gdebi rstudio-server-2023.06.1-524-amd64.deb

# 3）启动服务
sudo rstudio-server start
```

如果希望 RStudio 使用 `16s` conda 环境中的 R：

```bash
sudo rstudio-server restart --rsession-which-r=/home/xiaoyang/miniconda3/envs/16s/bin/R
```

在浏览器打开：

- 本机 / WSL：`http://localhost:8787`
- 服务器：`http://<服务器IP>:8787`

账号密码为 Linux 系统账号密码。更多配置参考 [RStudio Server Administration Guide](https://docs.posit.co/ide/server-pro/)。

### 1.5 安装 LEfSe 环境

```bash
# 创建独立的 LEfSe 环境
conda create -n lefse python=3.9
conda activate lefse
conda install -c bioconda lefse

# 安装完回到 16s 环境
conda activate 16s
```

`scripts/run_lefse.sh` 会自动激活 `lefse` 环境并调用 LEfSe 脚本。

### 1.6 安装 R 包

在 `16s` 环境中运行：

```bash
conda activate 16s
Rscript environment/install_r_packages.R
```

流程脚本用到的主要 R 包：

- `argparse`：命令行参数解析
- `tidyverse`（含 `dplyr`、`stringr`、`tidyr`、`ggplot2`、`purrr`、`forcats` 等）
- `vegan`：抽平、Hellinger 标准化、PCoA/NMDS、PERMANOVA、ANOSIM
- `phyloseq`：系统发育树与多样性分析对象
- `ggpubr`、`patchwork`、`ggvenn`、`reshape2`、`rlang`
- `phyloseq` 从 Bioconductor 安装，其余从 CRAN 安装

如果 R 包安装失败，优先检查系统依赖（如 `libcurl`、`libxml2`、`openssl`、`libpng` 等），也可以在 conda 中安装对应包。`phyloseq` 可能需要较长时间编译。

### 1.7 下载 SILVA 分类器

仓库不包含分类器文件。从 [QIIME 2 分类器资源](https://library.rachis.org/data-resources) 下载，放到 `database/`：

```bash
mkdir -p database

# 方式一：SILVA 138 99% OTUs，515F/806R 区域（V4，约 148 MB）
curl -L -o database/silva-138-99-515-806-nb-classifier.qza \
  https://data.qiime2.org/2023.5/common/silva-138-99-515-806-nb-classifier.qza

# 方式二：SILVA 138 99% OTUs 全长（约 532 MB）
curl -L -o database/silva-138-99-nb-classifier.qza \
  https://data.qiime2.org/2023.5/common/silva-138-99-nb-classifier.qza
```

两者区别：

- **全长序列分类器**（`silva-138-99-nb-classifier.qza`）：基于完整的 16S rRNA 基因（约 1,500 bp），适用的引物区域更广，但文件更大。
- **515F/806R 区域分类器**（`silva-138-99-515-806-nb-classifier.qza`）：基于 V4 区域（约 250 bp）序列训练，适合 V4 测序数据。

说明：当前 QIIME 2 已不再提供区域特异性分类器，推荐使用全长分类器，并指出区域特异性分类器与全长分类器的差异通常很小。本笔记记录的是 2023.5，示例使用 515F/806R 分类器；无论使用哪种，都要确认分类器训练时的 `scikit-learn` 版本与 QIIME 2 版本兼容。详见 [5.1 节](#51-物种注释)的注意事项。

---

## 2. 输入文件准备

### 2.1 双端 FASTQ

需要成对的 forward / reverse FASTQ 文件，通常命名为：

```text
<sample>_1.fastq.gz    # R1
<sample>_2.fastq.gz    # R2
```

要求：

- 样本名建议只使用字母、数字、下划线和短横线，避免空格、中文和特殊符号。
- `manifest.txt` 中 FASTQ 路径必须是**绝对路径**，否则 QIIME 2 可能找不到文件。
- 双端文件必须成对，且 sample-id 与分组表中的 `sampleid` 一致。

### 2.2 样本分组表 `sample_group.txt`

格式为 Tab 分隔（TSV），第一行是表头，包含 `sampleid` 和 `group` 两列。示例见 [`examples/sample_group.txt`](../examples/sample_group.txt)：

```text
sampleid	group
S1	Control
S2	Control
S3	Control
S4	Low
S5	Low
S6	Low
S7	Medium
S8	Medium
S9	Medium
S10	High
S11	High
S12	High
```

注意：

- 必须是 **LF 换行**，不能是 Windows 的 CRLF。
- 不要有空行、BOM 或多余空格。
- `sampleid` 必须与 FASTQ 文件名前缀一致。

转换换行符：

- **VS Code**：打开文件，右下角点击 `CRLF`，选择 `LF`。
- **Notepad++**：`编辑` → `文档格式转换` → `转为 Unix 格式 (LF)`。
- 命令行：`sed -i 's/\r$//' sample_group.txt`。

实际分析时把分组表放到仓库根目录的 `sample_group.txt`。可以先把示例复制过去，再替换成自己的样本：

```bash
cp examples/sample_group.txt ./sample_group.txt
```

### 2.3 准备目录

```bash
mkdir -p fq database
# 把 FASTQ 放到 fq/，分类器放到 database/
```

---

## 3. 生成 manifest 并导入 QIIME 2

### 3.1 生成 `manifest.txt`

```bash
Rscript ./scripts/generate_manifestfile.R \
  /绝对路径/fq/ \
  _1.fastq.gz,_2.fastq.gz \
  -f ./sample_group.txt \
  -o ./output/
```

参数说明：

| 参数 | 含义 |
| --- | --- |
| 第 1 个参数 | FASTQ 目录，**建议用绝对路径** |
| 第 2 个参数 | 双端文件名后缀，用逗号分隔；脚本会用 `|` 拆分匹配 R1/R2 |
| `-f` / `--sample_group_file` | 样本分组表 |
| `-o` / `--out_dir` | 输出目录，最终生成 `manifest.txt` |

输出文件 `output/manifest.txt` 应包含三列：

```text
sample-id	forward-absolute-filepath	reverse-absolute-filepath
S1	/绝对路径/fq/S1_1.fastq.gz	/绝对路径/fq/S1_2.fastq.gz
S2	/绝对路径/fq/S2_1.fastq.gz	/绝对路径/fq/S2_2.fastq.gz
...
```

务必检查：

- 第二、三列是绝对路径；
- 每个样本的 R1、R2 文件确实来自同一个样本；
- sample-id 与分组表完全一致。

### 3.2 导入 QIIME 2

```bash
bash ./scripts/qiime_import.sh \
  ./output/manifest.txt \
  ./output/qiime_import/
```

脚本内部执行的核心命令：

```bash
qiime tools import \
  --type "SampleData[PairedEndSequencesWithQuality]" \
  --input-format PairedEndFastqManifestPhred33V2 \
  --input-path ./output/manifest.txt \
  --output-path ./output/qiime_import/demuxed.qza
```

`Phred33V2` 表示输入 FASTQ 使用 Phred33 质量编码（Illumina 1.8 及之后测序平台最常用）。如果使用了其他格式，请替换为对应的 manifest 类型。

输出：

```text
output/qiime_import/
├── demuxed.qza
├── demuxed.qzv
└── qiime_import_complete.log
```

`.qzv` 可以在 [QIIME 2 View](https://view.qiime2.org/) 中打开查看。

参考：[How to import data](https://docs.qiime2.org/en/stable/how-to-guides/how-to-import/)；2023.5 的旧版导入教程可在[归档](https://doi.org/10.5281/zenodo.24082639)中查看。

---

## 4. 引物去除与 DADA2 去噪

### 4.1 cutadapt 去除引物

```bash
bash ./scripts/qiime_cutadapt.sh \
  ./output/qiime_import/demuxed.qza \
  ACTCCTACGGRAGGCAGCAG \
  GGACTACHVGGGTWTCTAAT \
  ./output/qiime_cutadapt/
```

参数依次为：

1. 导入后的 `demuxed.qza`
2. forward 引物
3. reverse 引物
4. 输出目录

脚本内部执行：

```bash
qiime cutadapt trim-paired \
  --i-demultiplexed-sequences demuxed.qza \
  --p-front-f ACTCCTACGGRAGGCAGCAG \
  --p-front-r GGACTACHVGGGTWTCTAAT \
  --o-trimmed-sequences trim_demuxed.qza \
  --p-cores 10
```

说明：

- `--p-front-f` / `--p-front-r` 用于匹配 5' 端引物。
- 示例引物为 `ACTCCTACGGRAGGCAGCAG` / `GGACTACHVGGGTWTCTAAT`（341F/806R 体系）。如果你的引物不同，请替换。
- 如果不知道引物序列，可以不先做 cutadapt，直接使用 `demuxed.qza` 进入 DADA2，并通过 `--p-trim-left-f` / `--p-trim-left-r` 截掉开头的若干碱基。
- 脚本里的 `--p-cores 10` 是示例线程数，按机器资源调整。

输出：

```text
output/qiime_cutadapt/
├── trim_demuxed.qza
├── trim_demuxed.qzv
├── export/
├── qiime_adapt.log
└── qiime_cutadapt_complete.log
```

查看 `trim_demuxed.qzv` 的交互式质量图，确认引物去除和读长分布是否符合预期。

参考：[q2-cutadapt 文档](https://docs.qiime2.org/en/stable/references/plugins/cutadapt/)。

### 4.2 DADA2 去噪

```bash
bash ./scripts/qiime_denoise.sh \
  --input ./output/qiime_cutadapt/trim_demuxed.qza \
  --meta ./sample_group.txt \
  --outdir ./output/denoise/ \
  --trim_f 0 --trim_r 0 \
  --trunc_f 220 --trunc_r 220
```

脚本内部执行的核心命令：

```bash
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs trim_demuxed.qza \
  --p-trim-left-f 0 --p-trim-left-r 0 \
  --p-trunc-len-f 220 --p-trunc-len-r 220 \
  --o-table feature-table.qza \
  --o-representative-sequences feature-seq.qza \
  --o-denoising-stats dada2_stats.qza \
  --p-n-threads 4
```

参数说明：

- `--trim_f` / `--trim_r`：从每条序列 5' 端去掉的碱基数。前面的 cutadapt 已经去除引物，所以设为 `0`。
- `--trunc_f` / `--trunc_r`：在指定位置截断序列，去掉低质量尾部。示例使用 `220`，即保留 5' 端前 220 bp。
- 如果不知道引物，可以使用 `demuxed.qza` 并把 trim 设为 10–20 bp 左右，尝试切掉引物/接头。
- 参数不是固定的，需要结合 `trim_demuxed.qzv` 的质量曲线和 `dada2_stats.qzv` 的结果反复调整。

DADA2 得到的是 **Amplicon Sequence Variants（ASV）**，比传统 OTU 聚类具有更高的分辨率，但两者本质上都是对样本中特征序列的表示。

输出：

```text
output/denoise/
├── feature-table.qza        # ASV 特征表
├── feature-seq.qza          # 代表序列
├── dada2_stats.qza          # 去噪统计
├── feature-table.qzv
├── feature-seq.qzv
├── dada2_stats.qzv
├── complete.log
└── export/
    ├── feature-table.tsv    # 后续 R 分析用的 TSV 特征表
    ├── feature-table.biom
    ├── feature-seq.fasta
    └── stats.tsv
```

### 4.3 如何判断去噪结果

在 [QIIME 2 View](https://view.qiime2.org/) 打开 `dada2_stats.qzv`，查看每一步的统计信息：

- **percentage of input non-chimeric**：最终非嵌合序列占输入序列的比例。较高说明去噪效果较好；较低时需要检查引物、接头、trim/trunc 长度和嵌合体情况。
- **merged 相比 denoised 明显下降**：可能是 `trunc` 长度太短，导致双端 reads 无法合并（overlap 不足）。
- **non-chimeric 相比 merged 明显下降**：可能存在引物/接头残留或较多的嵌合体。
- 也可以查看 `feature-table.qzv`（样本深度、特征数）和 `feature-seq.qzv`（代表序列质量）。

建议：

1. 多尝试几组 `--trim_f`、`--trim_r`、`--trunc_f`、`--trunc_r` 参数。
2. 以 `non-chimeric` 比例和样本深度为主要参考，同时结合 `trim_demuxed.qzv` 的质量图。
3. 选定参数后在笔记中记录，保证后续分析可追溯。

参考：[q2-dada2 文档](https://docs.qiime2.org/en/stable/references/plugins/dada2/)；[QIIME 2 去噪相关教程](https://docs.qiime2.org/en/stable/tutorials/gut-to-soil/)。

---

## 5. 物种注释、taxonomy 整理与系统发育树

### 5.1 物种注释

```bash
bash ./scripts/qiime_feature_classifier.sh \
  ./output/denoise/feature-seq.qza \
  ./database/silva-138-99-515-806-nb-classifier.qza \
  ./output/taxonomy/
```

脚本内部执行：

```bash
qiime feature-classifier classify-sklearn \
  --i-reads feature-seq.qza \
  --i-classifier silva-138-99-515-806-nb-classifier.qza \
  --o-classification taxonomy.qza
```

说明：

- `feature-classifier` 支持基于比对的方法（如 `classify-consensus-blast`、`classify-consensus-vsearch`）和基于机器学习的方法（`classify-sklearn`）。前者直接使用参考数据库的 Taxonomy 和 Sequence 文件，不需要预先训练；后者需要预先训练好分类器，通常表现更好。
- 官方已经提供了多个预训练分类器，可直接从 [QIIME 2 分类器资源](https://library.rachis.org/data-resources) 下载。大多数用户不需要自己训练分类器。
- 脚本在注释后还会执行过滤：排除 `d__Eukaryota`、`Chloroplast`、`Mitochondria`、`Unassigned`、`c__un_d_Eukaryota`、`c__Sordariomycetes` 等序列，并把原 `feature-seq.qza` 备份为 `*.bak` 后覆盖。
- 如果传入第 4 个参数（`feature-table.qza`），脚本会同步过滤特征表；否则只过滤代表序列。为了让表与序列一致，推荐把特征表也传入，并在过滤后重新导出 TSV（见下方“进阶”）。
- 脚本会保留 `taxonomy.qza`、`taxonomy.qzv` 以及 `export/taxonomy.tsv`，并清理 `taxonomy.tsv` 中的真核行。

> **注意：分类器版本与扩增区域。**  
> 本笔记示例中的引物为 `ACTCCTACGGRAGGCAGCAG` / `GGACTACHVGGGTWTCTAAT`（341F/806R 体系，V3–V4），而命令使用的是 2023.5 的 `silva-138-99-515-806-nb-classifier.qza`（515F/806R，V4）。2023.5 同时提供全长和区域特异性分类器；当前 QIIME 2 已不再提供区域特异性分类器，推荐使用全长分类器，并指出区域差异通常很小。如果实际数据是 341F/806R 扩增，可优先考虑全长分类器；无论使用哪种，都要确认分类器与 QIIME 2 版本兼容（分类器依赖 `scikit-learn` 版本），并在结果中说明所用数据库和分类器。

**进阶：同时过滤特征表**

```bash
# 激活 QIIME 2 环境；脚本本身不会保留父 shell 的环境
conda activate qiime2

bash ./scripts/qiime_feature_classifier.sh \
  ./output/denoise/feature-seq.qza \
  ./database/silva-138-99-515-806-nb-classifier.qza \
  ./output/taxonomy/ \
  ./output/denoise/feature-table.qza

# 过滤后重新导出 TSV，保证后续 R 分析使用过滤后的表
qiime tools export \
  --input-path ./output/denoise/feature-table.qza \
  --output-path ./output/denoise/export/

biom convert \
  -i ./output/denoise/export/feature-table.biom \
  -o ./output/denoise/export/feature-table.tsv \
  --to-tsv

conda activate 16s
```

### 5.2 物种注释表整理

```bash
Rscript ./scripts/modified_taxonomy_table.R \
  --input ./output/taxonomy/export/taxonomy.tsv \
  --output ./output/taxonomy/export/taxonomy_modified.tsv
```

脚本主要做两件事：

1. **补全 NA 分类层级**：如果某个分类层级为 NA，则使用其最后一个已知的上层分类补全，并加上 `un_` 前缀。例如 Species 缺失时可能得到 `s__un_g_<属名>`，Genus 缺失时可能得到 `g__un_f_<科名>`。
2. **规范模糊物种名**：如果 Species 中出现 `uncultured`、`human_gut`、`gut_metagenome`、`metagenome`、`unidentified` 等字样，则用上层分类信息替换，例如 `s_g_<属名>`。

整理后的表格式为：

```text
Feature.ID	Domain	Phylum	Class	Order	Family	Genus	Species
<ASV ID>	d__Bacteria	p__...	c__...	o__...	f__...	g__...	s__...
```

这个表会用于后续的堆叠柱状图、高阶汇总和 LEfSe 输入生成。

### 5.3 构建系统发育树

```bash
bash ./scripts/generate_phylogenetic_tree.sh \
  ./output/denoise/feature-seq.qza \
  ./output/tree/
```

脚本内部执行：

```bash
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences feature-seq.qza \
  --o-alignment aligned-rep-seqs.qza \
  --o-masked-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted-tree.qza \
  --o-rooted-tree rooted-tree.qza
```

输出：

```text
output/tree/
├── aligned-rep-seqs.qza
├── masked-aligned-rep-seqs.qza
├── unrooted-tree.qza
├── rooted-tree.qza
├── export/tree.nwk
└── complete.log
```

计算 Faith's PD 时使用有根树 `rooted-tree.qza`。如果只做物种组成堆叠图等不依赖树的分析，可以跳过这一步。

参考：[q2-phylogeny 文档](https://docs.qiime2.org/en/stable/references/plugins/phylogeny/)。

---

## 6. 特征表抽平、标准化与高阶汇总

### 6.1 抽平

```bash
Rscript ./scripts/rare_feature_table.R \
  --input ./output/denoise/export/feature-table.tsv \
  --output ./output/denoise/export/feature-table_rare.txt
```

说明：

- 脚本会按**最小样本深度**进行抽平，所有样本抽取相同的 reads 数。
- 抽平使用 `set.seed(1000)`，保证结果可重复。
- 抽平后的表可用于 Alpha/Beta 多样性比较和物种相对丰度堆叠图。
- 抽平会丢掉一部分信息，因此也有人倾向使用不抽平的标准化方法；本流程按“抽平 + Hellinger 标准化”进行后续分析。

### 6.2 Hellinger 标准化

```bash
Rscript ./scripts/norm_feature_table.R \
  --input ./output/denoise/export/feature-table_rare.txt \
  --output ./output/denoise/export/feature-table_norm.txt
```

使用 Hellinger 方法对抽平后的特征表进行标准化，适用于 PCA、PCoA、NMDS 等基于距离/降维的 Beta 多样性分析。

### 6.3 汇总到高阶分类水平

```bash
Rscript ./scripts/summary_feature_table_2_high_level.R \
  --feature_table ./output/denoise/export/feature-table_rare.txt \
  --taxon_table ./output/taxonomy/export/taxonomy_modified.tsv \
  --outdir ./output/denoise/export/summary_feature_table/
```

输出 Phylum、Class、Order、Family、Genus 水平的丰度表：

```text
output/denoise/export/summary_feature_table/
├── feature-table_Phylum.txt
├── feature-table_Class.txt
├── feature-table_Order.txt
├── feature-table_Family.txt
└── feature-table_Genus.txt
```

这一步会按物种注释表把 ASV 特征汇总到更高分类层级，便于后续统计和展示。

---

## 7. Alpha 多样性

Alpha 多样性用于衡量样本内物种的丰富度和多样性。本流程使用 QIIME 2 的 `diversity alpha-rarefaction` 完成抽稀，并用 R 绘制稀释曲线和箱线图。

### 7.1 计算最大抽样深度

```bash
Rscript ./scripts/get_rare_max_depth ./output/denoise/export/feature-table.tsv
```

脚本会输出最小样本 reads 数，例如：

```text
样本的最低read数为: 14830    最大的抽样深度设置为: 14830
```

把这个数值作为下一步的 `--p-max-depth`（下例中的 `14830` 仅为示例，请替换为你的实际输出）。

> 如果输出为 0，说明有样本没有 reads，建议先过滤低深度样本，再重新计算。

### 7.2 运行 alpha-rarefaction

```bash
bash ./scripts/alpha_rarefaction.sh \
  ./output/denoise/feature-table.qza \
  ./sample_group.txt \
  ./output/tree/rooted-tree.qza \
  14830 \
  ./output/alpha_diversity/
```

参数依次为：

1. 特征表 `.qza`
2. 样本分组表
3. 树文件（兼容旧版命令；当前脚本会自动基于 `feature-seq.qza` 重建树）
4. 最大抽样深度
5. 输出目录

脚本当前会：

1. 自动在特征表同目录查找 `feature-seq.qza`；
2. 过滤代表序列并重建 MAFFT + FastTree 系统发育树；
3. 过滤特征表，只保留与树匹配的 ASV；
4. 运行 `qiime diversity alpha-rarefaction`，计算 `observed_features`、`shannon`、`chao1`、`simpson`、`faith_pd`；
5. 导出各项指标 CSV。

输出：

```text
output/alpha_diversity/
├── alpha_rarefaction_curves.qzv
├── filtered-rep-seqs.qza
├── filtered-feature-table.qza
├── aligned-rep-seqs.qza
├── masked-aligned-rep-seqs.qza
├── unrooted-tree.qza
├── rooted-tree.qza
├── export/
│   ├── observed_features.csv
│   ├── shannon.csv
│   ├── chao1.csv
│   ├── simpson.csv
│   └── faith_pd.csv
```

`.qzv` 可在 QIIME 2 View 中查看。`alpha_rarefaction.sh` 的第 3 个参数是为兼容旧版命令保留的；当前脚本会自动重建树，因此不需要手工保证树文件和表的 ASV 完全一致。

提醒：如果后续手动修改了特征表或代表序列，请重新运行本步骤，避免表/树不一致。

### 7.3 绘制稀释曲线

```bash
Rscript ./scripts/alpha_rarefaction_curves.R \
  --alpha_rarefaction_outdir ./output/alpha_diversity/ \
  --groupfile ./sample_group.txt \
  --color_by group
```

输出：

```text
output/alpha_diversity/alpha_rarefaction_curves_plot.pdf
output/alpha_diversity/alpha_rarefaction_plotdata.csv
```

`--color_by` 可以选择按 `group` 或样本着色，用于观察抽样深度增加时多样性指标是否趋于稳定。

### 7.4 绘制 Alpha 多样性箱线图

```bash
Rscript ./scripts/alpha_rarefaction_boxplot.R \
  --alpha_rarefaction_outdir ./output/alpha_diversity/ \
  --groupfile ./sample_group.txt
```

脚本会对每个 Alpha 指标绘制箱线图，并进行两两 Wilcoxon 检验 + BH 校正，只显示显著比较：

```text
output/alpha_diversity/alpha_rarefaction_boxplot_sig_only.pdf
./alpha_pairwise_pvalues.csv
```

`alpha_pairwise_pvalues.csv` 默认写到当前工作目录（仓库根目录），包含原始 p 值和 BH 校正后的 p 值。

参考：[q2-diversity 文档](https://docs.qiime2.org/en/stable/references/plugins/diversity/)。

---

## 8. Beta 多样性

Beta 多样性用于比较不同样本/分组之间的群落组成差异。本流程使用 Hellinger 标准化后的特征表进行降维，并计算 Bray–Curtis 距离。

### 8.1 PCA

```bash
Rscript ./scripts/beta_diversity_pca.R \
  ./output/denoise/export/feature-table_norm.txt \
  ./sample_group.txt \
  --out_file ./output/beta_diversity/beta_diversity_pca_plot.pdf
```

- 使用 `prcomp` 对 Hellinger 标准化表做 PCA；
- 脚本同时用 `vegan::adonis2` 做 PERMANOVA（999 次置换），并在图中标注 R² 和 p 值。

输出：`output/beta_diversity/beta_diversity_pca_plot.pdf`。脚本还会自动创建 `output/beta_diversity/log/` 并写入完成日志。

### 8.2 PCoA 和 NMDS

```bash
mkdir -p ./output/beta_diversity

Rscript ./scripts/beta_diversity_pcoa_nmds.R \
  ./output/denoise/export/feature-table_norm.txt \
  ./sample_group.txt \
  --out_file_pcoa ./output/beta_diversity/beta_diversity_pcoa_plot.pdf \
  --out_file_nmds ./output/beta_diversity/beta_diversity_nmds_plot.pdf
```

- 基于 Bray–Curtis 距离做 PCoA 和 NMDS；
- 同样用 `adonis2` 做 PERMANOVA（999 次置换）并在图中标注；
- 输出两个 PDF 文件。

### 8.3 ANOSIM

```bash
Rscript ./scripts/beta_diversity_anosim_boxplot.R \
  ./output/denoise/export/feature-table_norm.txt \
  ./sample_group.txt \
  --out_file ./output/beta_diversity/beta_diversity_anosim_plot.pdf
```

ANOSIM 是一种基于排名的非参数检验，用于检验不同分组的群落差异是否显著：

- **R 值**：反映组间差异与组内差异的相对大小，范围约在 -1 到 1 之间。R 接近 1 表示组间差异大；接近 0 表示组间和组内差异相近；接近 -1 表示组内差异大于组间差异。
- **p 值**：检验的显著性水平。

本流程在 PCoA/NMDS 脚本中还会报告 PERMANOVA（adonis2）结果。PERMANOVA 和 ANOSIM 从不同角度检验组间差异，建议结合样本量、分组设计和置换次数一起解读。

参考：[q2-diversity 文档](https://docs.qiime2.org/en/stable/references/plugins/diversity/)。

---

## 9. 物种组成可视化

### 9.1 Venn 图

```bash
Rscript ./scripts/venn_plot.R \
  ./output/denoise/export/feature-table.tsv \
  ./sample_group.txt \
  -o ./output/plot/feature_seq_venn.pdf
```

脚本统计每个分组全部样本中出现的特征（ASV），用 Venn 图展示组间共有和组特有的特征。适合 2–4 个分组；如果分组更多，Venn 图会变得难以阅读，建议考虑 UpSet 图或分组比较。

### 9.2 物种相对丰度堆叠柱状图

```bash
Rscript ./scripts/taxon_stack_barplot.R \
  ./output/denoise/export/feature-table_rare.txt \
  ./sample_group.txt \
  ./output/taxonomy/export/taxonomy_modified.tsv \
  --outdir ./output/plot/taxon_stack_barplot/
```

输入：

- 抽平后的特征表
- 样本分组表
- 整理后的物种注释表

输出：

```text
output/plot/taxon_stack_barplot/
├── group/
│   ├── group_Phylum_20_taxo_stack_barplot.pdf
│   ├── group_Class_20_taxo_stack_barplot.pdf
│   ├── ...
│   └── group_Species_20_taxo_stack_barplot.pdf
└── sample/
    ├── sample_Phylum_20_taxo_stack_barplot.pdf
    ├── ...
    └── sample_Species_20_taxo_stack_barplot.pdf
```

说明：

- 脚本默认展示每个分类水平 abundance 最高的 top 20 个类群，其余合并为 `Other`。
- 分组图会先计算每个分组的样本平均相对丰度；样本图展示每个样本的相对丰度。
- 如果想修改 top 数量，在 `scripts/taxon_stack_barplot.R` 中搜索 `top = 20` 并修改。
- 分类水平包括 Phylum、Class、Order、Family、Genus、Species。
- 输入表与注释表必须有共同的 Feature.ID；如果提示“没有共同的 Feature.ID”，请检查是否用了同一批数据的表。

---

## 10. LEfSe 差异物种分析

LEfSe（Linear discriminant analysis Effect Size）用于寻找两组或多组之间的标志物种（biomarker）。

### 10.1 方法简介

LEfSe 的基本步骤：

1. **Kruskal–Wallis 秩和检验**：在多组样本间检测丰度差异显著的物种；
2. **Wilcoxon 秩和检验**：检查显著差异物种的所有亚组比较是否趋同于同一分类级别；
3. **线性判别分析（LDA）**：对数据进行降维，评估差异物种的影响力（LDA score）。

LEfSe 可以在门、纲、目、科、属、种等多个分类水平同时进行统计检验和差异分析，强调寻找分组之间稳健的差异物种，也支持在子分组中寻找一致的标志类群。

### 10.2 准备 LEfSe 输入

```bash
Rscript ./scripts/generate_lefse_input.R \
  ./output/denoise/export/feature-table_rare.txt \
  ./sample_group.txt \
  ./output/taxonomy/export/taxonomy_modified.tsv \
  --out_file ./output/lefse/lefse_inputfile.txt
```

输入：

- 抽平后的特征表
- 分组文件
- 物种注释表（整理后的 `taxonomy_modified.tsv`）

输出 `lefse_inputfile.txt` 的格式：

- 第一行是分组（`group`）
- 第二行是样本名（`sampleid`）
- 下面每行是一个分类水平的相对丰度，分类路径用 `|` 连接，例如 `p__Acidobacteriota|c__Acidobacteriae`

脚本会生成门到种各分类水平的相对丰度，并合并到同一张表中。

### 10.3 运行 LEfSe

```bash
bash ./scripts/run_lefse.sh \
  ./output/lefse/lefse_inputfile.txt \
  ./output/lefse/ \
  3
```

第三个参数是 LDA score 阈值（示例为 3）。只有 LDA score 超过该阈值的物种才会被识别为差异物种。

脚本会依次执行：

```bash
lefse_format_input.py lefse_inputfile.txt lefse_inputfile.in -c 1 -u 2 -o 1000000
lefse_run.py lefse_inputfile.in lefse_res.txt -l 3
python ./scripts/lefse_plot_res.py lefse_res.txt LDA_score_plot.pdf --format pdf --autoscale 0
python ./scripts/lefse_plot_cladogram.py lefse_res.txt lefse_Cladogram.pdf --format pdf
```

输出：

```text
output/lefse/
├── lefse_inputfile.txt
├── lefse_inputfile.in
├── lefse_res.txt
├── LDA_score_plot.pdf
└── lefse_Cladogram.pdf
```

注意：

- `run_lefse.sh` 里使用了 `./scripts/lefse_plot_res.py` 这样的相对路径，因此必须在**仓库根目录**运行。
- 脚本会自动激活 `lefse` conda 环境；如果 `lefse_format_input.py` 找不到，请确认 LEfSe 已正确安装在 `lefse` 环境中。
- `run_lefse.sh` 会自动调用 `lefse_format_input.py` 和 `lefse_run.py`；如果只想手动运行调参，也可以按上面的三步拆开执行。
- 自定义绘图脚本 `lefse_plot_res.py` / `lefse_plot_cladogram.py` 修改了配色，可根据需要继续调整。

参考：[LEfSe GitHub](https://github.com/SegataLab/lefse)、[LEfSe 教程](https://github.com/SegataLab/lefse/blob/master/example/bioconda-lefse_run.sh)。

---

## 11. 常见问题排查

| 问题 | 可能原因与处理 |
| --- | --- |
| `qiime: command not found` | 直接运行 `qiime` 前需要 `conda activate qiime2`；`bash scripts/*.sh` 会自动激活环境。 |
| `manifest.txt` 中路径不是绝对路径 | `generate_manifestfile.R` 的第一个参数请使用 `fq/` 的绝对路径，生成后再检查 manifest 第二、三列。 |
| 导入时报 sample-id 不匹配 | 检查 `sample_group.txt` 的 `sampleid` 是否与 FASTQ 文件名前缀完全一致（大小写、下划线、短横线）。 |
| 分组表读取报错 | 确认是 Tab 分隔、UTF-8 无 BOM、LF 换行、表头为 `sampleid` 和 `group`，没有空行。 |
| `dada2_stats.qzv` 中 non-chimeric 很低 | 检查引物/接头是否去除干净；调整 `--trunc_f/--trunc_r`；如果 merged 相比 denoised 明显下降，可能是 trunc 太短；如果 non-chimeric 相比 merged 明显下降，可能是引物残留或嵌合体多。 |
| 分类器报错或注释结果异常 | 检查分类器文件是否与 `.qza` 版本匹配；确认引物区域与分类器训练区域一致（见 5.1 节注意事项）。 |
| `get_rare_max_depth` 输出 0 | 有样本 reads 数为 0；建议先过滤低深度样本，或检查导入/去噪步骤。 |
| R 包找不到 | 在 `16s` 环境中运行 `Rscript environment/install_r_packages.R`；检查 R 版本是否为 4.2；检查系统依赖。 |
| `run_lefse.sh` 报 `lefse_format_input.py: command not found` | 确认 `lefse` 环境已安装成功；`run_lefse.sh` 会自动激活，但需要 Miniconda 位于 `$HOME/miniconda3`，否则修改脚本开头的路径。 |
| Venn 图分组太多，图看不清 | Venn 图适合 2–4 组；更多分组建议用 UpSet 图，或拆成两两比较。 |
| 过滤真核/叶绿体后表与序列不一致 | 运行 `qiime_feature_classifier.sh` 时传入第 4 个参数 `feature-table.qza`，过滤后重新导出 `feature-table.tsv`，再运行下游 R 分析。 |
| `feature-table.tsv` 与 `taxonomy_modified.tsv` 没有共同 Feature.ID | 检查二者是否来自同一批数据；过滤步骤是否把所有 ASV 都删掉了；重新导出并核对 Feature.ID。 |

---

## 12. 参考资料

### 官方文档与工具

- QIIME 2 文档（当前版本）：<https://docs.qiime2.org/en/stable/>
- QIIME 2 旧版文档归档（Zenodo，含 2023.5）：<https://doi.org/10.5281/zenodo.24082639>
- QIIME 2 插件参考：<https://docs.qiime2.org/en/stable/references/available-plugins/>
- QIIME 2 分类器资源：<https://library.rachis.org/data-resources>
- QIIME 2 View：<https://view.qiime2.org/>
- LEfSe：<https://github.com/SegataLab/lefse>
- SILVA 数据库：<https://www.arb-silva.de/>
- RStudio Server：<https://posit.co/download/rstudio-server/>

### 方法相关文献

1. Bolyen E, et al. Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. *Nature Biotechnology*. 2019;37(8):852–857. doi:[10.1038/s41587-019-0209-9](https://doi.org/10.1038/s41587-019-0209-9)
2. Callahan BJ, et al. DADA2: High-resolution sample inference from Illumina amplicon data. *Nature Methods*. 2016;13(7):581–583. doi:[10.1038/nmeth.3869](https://doi.org/10.1038/nmeth.3869)
3. Segata N, et al. Metagenomic biomarker discovery and explanation. *Genome Biology*. 2011;12(6):R60. doi:[10.1186/gb-2011-12-6-r60](https://doi.org/10.1186/gb-2011-12-6-r60)
4. Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal*. 2011;17(1):10–12. doi:[10.14806/ej.17.1.200](https://doi.org/10.14806/ej.17.1.200)
5. Quast C, et al. The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Research*. 2013;41(D1):D590–D596. doi:[10.1093/nar/gks1219](https://doi.org/10.1093/nar/gks1219)
6. Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Molecular Biology and Evolution*. 2013;30(4):772–780. doi:[10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
7. Price MN, Dehal PS, Arkin AP. FastTree 2 — approximately maximum-likelihood trees for large alignments. *PLoS ONE*. 2010;5(3):e9490. doi:[10.1371/journal.pone.0009490](https://doi.org/10.1371/journal.pone.0009490)
8. McMurdie PJ, Holmes S. phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. *PLoS ONE*. 2013;8(4):e61217. doi:[10.1371/journal.pone.0061217](https://doi.org/10.1371/journal.pone.0061217)

---

> 备注：本笔记基于 QIIME 2 2023.5 和 R 4.2 整理，较新版本 QIIME 2 的命令和参数可能有所变化；运行时以官方文档和 `qiime <command> --help` 为准。
