#!/bin/bash

# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/qiime2"
set -e     # 报错则停止执行


feature_seq_file=$1
classifier_file=$2
taxonomy_outdir=$3


taxonomy_txt_outdir=$taxonomy_outdir/export/
mkdir -p $taxonomy_outdir
mkdir -p $taxonomy_txt_outdir


taxonomy_outfiles=$taxonomy_outdir/taxonomy.qza

# 如果存在taxonomy.qza文件，则不再运行
if [ ! -f "$taxonomy_outfiles" ]; then
 qiime feature-classifier classify-sklearn \
 --i-reads $feature_seq_file \
 --i-classifier $classifier_file \
 --o-classification $taxonomy_outfiles \
 --p-n-jobs 1
else
  echo "$taxonomy_outfiles exists!"
fi


# 生成taxonomy.qzv文件
taxonomy_outfiles_qzv=$taxonomy_outdir/taxonomy.qzv
qiime metadata tabulate \
 --m-input-file $taxonomy_outfiles \
 --o-visualization $taxonomy_outfiles_qzv

# 导出taxonomy.qza文件

qiime tools export \
 --input-path $taxonomy_outfiles \
 --output-path $taxonomy_txt_outdir


# 生成运行完成的log文件
log_file=$taxonomy_outdir/complete.log
echo "qiime_feature_classifier.sh complete!" > $log_file  