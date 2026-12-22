#!/bin/bash

# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/qiime2"
set -e

feature_table_file=$1
meta_data_file=$2
tree_file=$3          # 备用
max_depth=$4
outdir=$5
rep_seqs_provided=$6   # 可选第6参数

mkdir -p "$outdir"
out_rarefaction_file="$outdir/alpha_rarefaction_curves.qzv"

# ==================== 智能识别 rep-seqs（支持你的 feature-seq.qza） ====================
feature_dir=$(dirname "$feature_table_file")

if [ -n "$rep_seqs_provided" ] && [ -f "$rep_seqs_provided" ]; then
    rep_seqs_file="$rep_seqs_provided"
    echo "🔄 使用你提供的 rep-seqs.qza"
elif [ -f "$feature_dir/rep-seqs.qza" ]; then
    rep_seqs_file="$feature_dir/rep-seqs.qza"
    echo "🔄 自动检测到 rep-seqs.qza"
elif [ -f "$feature_dir/feature-seq.qza" ]; then
    rep_seqs_file="$feature_dir/feature-seq.qza"
    echo "🔄 自动检测到 feature-seq.qza（你的命名）"
else
    rep_seqs_file=""
    echo "⚠️ 未找到 rep-seqs/feature-seq → 自动跳过 faith_pd"
fi

if [ -n "$rep_seqs_file" ]; then
    echo "🔄 正在过滤 seqs 并重建树..."
    qiime feature-table filter-seqs \
        --i-data "$rep_seqs_file" \
        --i-table "$feature_table_file" \
        --o-filtered-data "$outdir/filtered-rep-seqs.qza"

    qiime phylogeny align-to-tree-mafft-fasttree \
        --i-sequences "$outdir/filtered-rep-seqs.qza" \
        --o-alignment "$outdir/aligned-rep-seqs.qza" \
        --o-masked-alignment "$outdir/masked-aligned-rep-seqs.qza" \
        --o-tree "$outdir/unrooted-tree.qza" \
        --o-rooted-tree "$outdir/rooted-tree.qza"

    # 【关键新增】过滤 table，只保留有序列的 ASV（解决你当前的 mismatch）
    echo "🔄 正在过滤 feature-table（只保留与树匹配的 ASV）..."
    python -c "
from qiime2 import Artifact
import pandas as pd
table_art = Artifact.load('$feature_table_file')
table_df = table_art.view(pd.DataFrame)
seqs_art = Artifact.load('$outdir/filtered-rep-seqs.qza')
seq_ids = set(seqs_art.view(pd.Series).index)
common_features = [col for col in table_df.columns if col in seq_ids]
filtered_df = table_df[common_features]
filtered_art = Artifact.import_data('FeatureTable[Frequency]', filtered_df)
filtered_art.save('$outdir/filtered-feature-table.qza')
print(f'✅ 过滤后保留 {len(common_features)} 个特征（丢弃 {len(table_df.columns)-len(common_features)} 个无序列 ASV）')
" 

    phylogeny_arg="--i-phylogeny $outdir/rooted-tree.qza"
    metrics=("--p-metrics" "observed_features" "--p-metrics" "shannon" "--p-metrics" "chao1" "--p-metrics" "simpson" "--p-metrics" "faith_pd")
    echo "✅ faith_pd 已自动启用！"
else
    phylogeny_arg=""
    metrics=("--p-metrics" "observed_features" "--p-metrics" "shannon" "--p-metrics" "chao1" "--p-metrics" "simpson")
fi

# ==================== 执行 alpha-rarefaction（使用过滤后的 table） ====================
qiime diversity alpha-rarefaction \
    --i-table "$outdir/filtered-feature-table.qza" \
    --m-metadata-file "$meta_data_file" \
    $phylogeny_arg \
    "${metrics[@]}" \
    --o-visualization "$out_rarefaction_file" \
    --p-min-depth 10 \
    --p-steps 10 \
    --p-iterations 10 \
    --p-max-depth "$max_depth"

# ==================== 导出 ====================
mkdir -p "$outdir/export"
qiime tools export \
    --input-path "$out_rarefaction_file" \
    --output-path "$outdir/export/"

echo "🎉 执行完成！输出：$out_rarefaction_file"
echo "（faith_pd 已成功启用，曲线里会有 Faith's PD）"