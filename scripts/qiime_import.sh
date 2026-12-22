#!/bin/bash

set -e     # 报错则停止执行

# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/qiime2"

manifest_file=$1
output_dir=$2


mkdir -p $output_dir

# import数据
import_output_file=$output_dir/demuxed.qza
qiime tools import \
  --type "SampleData[PairedEndSequencesWithQuality]" \
  --input-format PairedEndFastqManifestPhred33V2 \
  --input-path $manifest_file \
  --output-path $import_output_file




# 生成可视化文件
demux_summary_output_file=$output_dir/demuxed.qzv
qiime demux summarize \
  --i-data $import_output_file \
  --o-visualization $demux_summary_output_file


# 生成运行完成的log文件
log_file=$output_dir/qiime_import_complete.log
echo "qiime_import.sh complete!" > $log_file




