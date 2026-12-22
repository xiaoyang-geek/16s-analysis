#!/bin/bash

# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/qiime2"
set -e     # 报错则停止执行



feature_seq_file=$1
tree_outdir=$2

mkdir -p $tree_outdir
mkdir -p $tree_outdir/export

qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences $feature_seq_file \
  --o-alignment $tree_outdir/aligned-rep-seqs.qza \
  --o-masked-alignment $tree_outdir/masked-aligned-rep-seqs.qza \
  --o-tree $tree_outdir/unrooted-tree.qza \
  --o-rooted-tree $tree_outdir/rooted-tree.qza


qiime tools export \
  --input-path $tree_outdir/unrooted-tree.qza \
  --output-path $tree_outdir/export/

qiime tools export \
--input-path  $tree_outdir/rooted-tree.qza \
--output-path $tree_outdir/export/


# 生成运行完成的log文件
log_file=$tree_outdir/complete.log
echo "generate_phylogenetic_tree.sh complete!" > $log_file







# feature_seq_file=$1
# sepp_ref_database_file=$2
# tree_outdir=$3

# feature_seq_file="./output/denoise/feature-seq.qza"
# sepp_ref_database_file=".//database/sepp-refs-silva-128.qza"
# tree_outdir="./output/tree/"


# tree_file=$tree_outdir/tree.qza
# tree_placements_file=$tree_outdir/tree_placements.qza

# mkdir -p $tree_outdir
# mkdir -p $tree_outdir/export


# qiime fragment-insertion sepp \
#   --i-representative-sequences $feature_seq_file \
#   --i-reference-database $sepp_ref_database_file \
#   --o-tree $tree_file \
#   --o-placements $tree_placements_file \
#   --p-threads 10

# qiime tools export \
#   --input-path $tree_file \
#   --output-path $tree_outdir/export/

# qiime tools export \
# --input-path $tree_placements_file \
# --output-path $tree_outdir/export/


# # 生成运行完成的log文件
# log_file=$tree_outdir/complete.log
# echo "generate_phylogenetic_tree.sh complete!" > $log_file