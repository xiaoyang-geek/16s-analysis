#!/bin/bash

# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/qiime2"
set -e     # 报错则停止执行

# denoise_input_file=$1
# meta_data_file=$2
# denoise_outdir=$3


# 设置默认参数
denoise_input_file=""
meta_data_file=""
denoise_outdir=""
trim_f=0
trim_r=0
trunc_f=270
trunc_r=270



# 解析参数
while [[ "$#" -gt 0 ]]; do                                    # while循环，用于解析所有传入的参数。"$#"代表传递给脚本的参数数量，循环会继续执行，直到没有剩余参数为止。
    case $1 in
        --input) denoise_input_file="$2"; shift ;;            # 如果参数是--input，则将下一个参数（即$2）的值赋给input变量。shift命令将参数向左移动，这意味着$2的值现在会变成$1，$3变为$2
        --meta) meta_data_file="$2"; shift ;;
        --outdir) denoise_outdir="$2"; shift ;;
        
        --trim_f) trim_f="$2"; shift ;;
        --trim_r) trim_r="$2"; shift ;;
        
        --trunc_f) trunc_f="$2"; shift ;;
        --trunc_r) trunc_r="$2"; shift ;;

        *) echo "Unknown parameter passed: $1"; exit 1 ;;     # 如果参数与上面的所有选项都不匹配，则打印一条错误消息并退出脚本。
    esac                                                      # 结束case语句。
    shift                                                     # 使用shift命令将参数向左移动
done

# echo "Input is: $denoise_input_file"
# echo "Output is: $meta_data_file"
# echo "Output is: $denoise_outdir"
# echo "Output is: $trim_f"
# echo "Output is: $trunc_f"


mkdir -p $denoise_outdir
mkdir -p $denoise_outdir/export


# denoise去噪
# 如果存在feature-table.qza文件，则不再运行

# --p-trim-left m，它去除每个序列的前m个碱基(如引物、标签序列barcode)；
# --p-trunc-len n，它在位置n截断每个序列。这允许用户去除序列的低质量区域、引物或标签序列等。
if [ ! -f "$denoise_outdir/feature-table.qza" ]; then
qiime dada2 denoise-paired \
 --i-demultiplexed-seqs $denoise_input_file \
 --p-trim-left-f $trim_f \
 --p-trim-left-r $trim_r \
 --p-trunc-len-f $trunc_f \
 --p-trunc-len-r $trunc_r \
 --o-table $denoise_outdir/feature-table.qza \
 --o-representative-sequences $denoise_outdir/feature-seq.qza \
 --o-denoising-stats $denoise_outdir/dada2_stats.qza \
 --p-n-threads 4

else
  echo "$denoise_outdir/feature-table.qza exists!"
fi


# 生成feature-table的可视化文件
qiime feature-table summarize \
  --i-table $denoise_outdir/feature-table.qza \
  --m-sample-metadata-file $meta_data_file \
  --o-visualization  $denoise_outdir/feature-table.qzv

# 生成feature-seq的可视化文件
qiime feature-table tabulate-seqs \
  --i-data $denoise_outdir/feature-seq.qza \
  --o-visualization $denoise_outdir/feature-seq.qzv

# 生成dada2_stats的可视化文件
qiime metadata tabulate \
  --m-input-file $denoise_outdir/dada2_stats.qza \
  --o-visualization $denoise_outdir/dada2_stats.qzv


# 导出qza
qiime tools export \
  --input-path $denoise_outdir/feature-table.qza \
  --output-path $denoise_outdir/export/
qiime tools export \
  --input-path $denoise_outdir/feature-seq.qza \
  --output-path $denoise_outdir/export/
qiime tools export \
  --input-path $denoise_outdir/dada2_stats.qza \
  --output-path $denoise_outdir/export/


# 重命名导出的dna-sequences.fasta 为 feature-seq.fasta
mv $denoise_outdir/export/dna-sequences.fasta $denoise_outdir/export/feature-seq.fasta


# feature-table.qza导出的是biom格式的文件，需要转换成tsv格式
biom convert -i $denoise_outdir/export/feature-table.biom -o $denoise_outdir/export/feature-table.tsv --to-tsv


# 生成运行完成的log文件
log_file=$denoise_outdir/complete.log
echo "qiime_denoise.sh complete!" > $log_file

