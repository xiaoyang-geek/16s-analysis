#!/bin/bash
# 激活 conda 环境；如 Miniconda 安装在其他位置，请修改下面的路径
source "$HOME/miniconda3/bin/activate" "$HOME/miniconda3/envs/lefse"
set -e     # 报错则停止执行

lefse_inputfile=$1
outdir=$2
lda_score=$3      # 设置阈值


mkdir -p $outdir


lefse_format_input.py $lefse_inputfile $outdir/lefse_inputfile.in -c 1 -u 2 -o 1000000 
lefse_run.py $outdir/lefse_inputfile.in $outdir/lefse_res.txt -l $lda_score


# 使用script内的文件，修改了颜色
python ./scripts/lefse_plot_res.py  $outdir/lefse_res.txt  $outdir/LDA_score_plot.pdf --format pdf --autoscale 0

python ./scripts/lefse_plot_cladogram.py $outdir/lefse_res.txt  $outdir/lefse_Cladogram.pdf  --format pdf
