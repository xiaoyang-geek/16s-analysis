
#!/bin/bash

set -e     # 报错则停止执行
# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/qiime2"

demuxed_qza_file=$1
primer_f=$2
primer_r=$3
output_dir=$4

mkdir -p $output_dir
mkdir -p $output_dir/export

output_file=$output_dir/trim_demuxed.qza

qiime cutadapt trim-paired \
    --i-demultiplexed-sequences $demuxed_qza_file \
    --p-front-f $primer_f  \
    --p-front-r $primer_r  \
    --o-trimmed-sequences $output_file \
    --p-cores 10 \
    --verbose > $output_dir/qiime_adapt.log



# 生成可视化文件
demux_summary_output_file=$output_dir/trim_demuxed.qzv
qiime demux summarize \
  --i-data $output_file \
  --o-visualization $demux_summary_output_file


qiime tools export --input-path $output_file \
    --output-path $output_dir/export/

# 生成运行完成的log文件
log_file=$output_dir/qiime_cutadapt_complete.log
echo "qiime_cutadapt.sh complete!" > $log_file





