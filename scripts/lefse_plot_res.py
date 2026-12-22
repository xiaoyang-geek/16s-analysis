#!/usr/bin/env python3

import os, sys
import matplotlib
matplotlib.use('Agg')
from pylab import *
from collections import defaultdict

import argparse

# ====================== 固定颜色映射 ======================
GROUP_COLOR_MAP = {
    'JBK_stomach': '#ef7c1c',
    'SJS_stomach': '#20854e',
    'ECG_stomach': '#bc2c29',
    'GSB_stomach': '#0072b5',
}

fallback_colors = ['#ef7c1c', '#EE4C97', '#6E568C', 'y', 'k', 'w']


def read_params(args):
    parser = argparse.ArgumentParser(description='Plot LEfSe results')
    parser.add_argument('input_file', metavar='INPUT_FILE', type=str, help="tab delimited input file")
    parser.add_argument('output_file', metavar='OUTPUT_FILE', type=str, help="the file for the output image")
    
    # 新增：显著性阈值参数
    parser.add_argument('--lda_threshold', dest="lda_threshold", type=float, default=3.0,
                        help="Only output features with LDA score >= this value (default: 3.0)")
    
    parser.add_argument('--feature_font_size', dest="feature_font_size", type=int, default=7)
    parser.add_argument('--format', dest="format", choices=["png", "svg", "pdf"], default='png')
    parser.add_argument('--dpi', dest="dpi", type=int, default=300)
    parser.add_argument('--title', dest="title", type=str, default="")
    parser.add_argument('--title_font_size', dest="title_font_size", type=int, default=12)
    parser.add_argument('--class_legend_font_size', dest="class_legend_font_size", type=int, default=10)
    parser.add_argument('--width', dest="width", type=float, default=8.0)
    parser.add_argument('--height', dest="height", type=float, default=5.0)
    parser.add_argument('--left_space', dest="ls", type=float, default=0.25)
    parser.add_argument('--right_space', dest="rs", type=float, default=0.1)
    parser.add_argument('--orientation', dest="orientation", type=str, choices=["h", "v"], default="h")
    parser.add_argument('--autoscale', dest="autoscale", type=int, choices=[0, 1], default=1)
    parser.add_argument('--background_color', dest="back_color", type=str, choices=["k", "w"], default="w")
    parser.add_argument('--subclades', dest="n_scl", type=int, default=1)
    parser.add_argument('--max_feature_len', dest="max_feature_len", type=int, default=60)
    parser.add_argument('--otu_only', dest="otu_only", default=False, action='store_true')
    parser.add_argument('--report_features', dest="report_features", default=False, action='store_true')
    
    args = parser.parse_args()
    return vars(args)


def read_data(input_file, output_file, otu_only):
    with open(input_file, 'r') as inp:
        if not otu_only:
            rows = [line.strip().split()[:-1] for line in inp.readlines() if len(line.strip().split()) > 3]
        else:
            rows = [line.strip().split()[:-1] for line in inp.readlines() 
                    if len(line.strip().split()) > 3 and len(line.strip().split()[0].split('.')) == 8]
    classes = list(set([v[2] for v in rows if len(v) > 2]))
    if len(classes) < 1:
        print("No differentially abundant features found in " + input_file)
        os.system("touch " + output_file)
        sys.exit()
    data = {}
    data['rows'] = rows
    data['cls'] = classes
    return data


def get_group_color(group_name):
    if group_name in GROUP_COLOR_MAP:
        return GROUP_COLOR_MAP[group_name]
    else:
        idx = list(GROUP_COLOR_MAP.keys()).index(list(GROUP_COLOR_MAP.keys())[-1]) % len(fallback_colors)
        return fallback_colors[idx]


def plot_histo_hor(path, params, data, bcl, report_features):
    # ====================== 分组显示顺序 ======================
    priority_order = ['JBK_stomach', 'SJS_stomach', 'ECG_stomach', 'GSB_stomach']
    cls = sorted(data['cls'], key=lambda x: (priority_order.index(x) if x in priority_order else 999))

    # 排序
    if bcl:
        data['rows'].sort(key=lambda ab: fabs(float(ab[3])) * (cls.index(ab[2]) * 2 - 1))
    else:
        mmax = max([fabs(float(a)) for a in list(zip(*list(data['rows'])))[3]])
        data['rows'].sort(key=lambda ab: fabs(float(ab[3])) / mmax + cls.index(ab[2]))

    # ====================== 新增：筛选显著特征并输出文本 ======================
    lda_threshold = params.get('lda_threshold', 3.0)
    significant_rows = [row for row in data['rows'] if float(row[3]) >= lda_threshold]
    
    output_txt = os.path.splitext(path)[0] + '_LDA_significant.txt'
    with open(output_txt, 'w', encoding='utf-8') as f:
        f.write("Label\tTaxa\tLDA_Score\tGroup\n")
        for v in significant_rows:
            full_taxa = v[0]
            label = full_taxa.split('.')[-1] if '.' in full_taxa else full_taxa
            lda_score = float(v[3])
            group = v[2]
            f.write(f"{label}\t{full_taxa}\t{lda_score:.2f}\t{group}\n")
    
    print(f"✅ 已生成**显著特征**文本文件 (LDA ≥ {lda_threshold}): {output_txt}")
    print(f"   共 {len(significant_rows)} 个显著特征")
    # =================================================================

    # ====================== 绘图部分（保持不变） ======================
    pos = arange(len(data['rows']))
    head = 0.75
    tail = 0.5
    ht = head + tail
    ints = max(len(pos) * 0.22, 2.0)

    fig = plt.figure(figsize=(params['width'], ints + ht), edgecolor=params['back_color'], facecolor=params['back_color'])
    ax = fig.add_subplot(111, frame_on=False, facecolor=params['back_color'])
    ls, rs = params['ls'], 1.0 - params['rs']
    plt.subplots_adjust(left=ls, right=rs, top=1 - head * (1.0 - ints / (ints + ht)), 
                       bottom=tail * (1.0 - ints / (ints + ht)))

    fig.canvas.manager.set_window_title('LDA results')

    l_align = {'horizontalalignment': 'left', 'verticalalignment': 'baseline'}
    r_align = {'horizontalalignment': 'right', 'verticalalignment': 'baseline'}
    added = []
    m = 1 if data['rows'][0][2] == cls[0] else -1

    for i, v in enumerate(data['rows']):
        indcl = cls.index(v[2])
        lab = str(v[2]) if str(v[2]) not in added else ""
        added.append(str(v[2]))

        col = get_group_color(v[2])
        vv = fabs(float(v[3])) * (m * (indcl * 2 - 1)) if bcl else fabs(float(v[3]))
        ax.barh(pos[i], vv, align='center', color=col, label=lab, height=0.8, edgecolor=params['fore_color'])

    # 后续绘图代码（省略部分与之前一致）...
    mv = max([abs(float(v[3])) for v in data['rows']])

    for i, r in enumerate(data['rows']):
        indcl = cls.index(data['rows'][i][2])
        if params['n_scl'] < 0:
            rr = r[0]
        else:
            rr = ".".join(r[0].split(".")[-params['n_scl']:])
        if len(rr) > params['max_feature_len']:
            half_len = int(params['max_feature_len'] / 2)
            rr = rr[:half_len - 2] + " [..]" + rr[-half_len + 2:]
        if m * (indcl * 2 - 1) < 0 and bcl:
            ax.text(mv / 40.0, float(i) - 0.3, rr, l_align, size=params['feature_font_size'], color=params['fore_color'])
        else:
            ax.text(-mv / 40.0, float(i) - 0.3, rr, r_align, size=params['feature_font_size'], color=params['fore_color'])

    ax.set_title(params['title'], size=params['title_font_size'], 
                 y=1.0 + head * (1.0 - ints / (ints + ht)) * 0.8, color=params['fore_color'])

    ax.set_yticks([])
    ax.set_xlabel("LDA SCORE (log 10)")
    ax.xaxis.grid(True)
    ax.grid(True, linestyle='--', linewidth=0.7)
    ax.tick_params(width=0.7)
    ax.xaxis.set_major_locator(plt.MultipleLocator(1))

    ax.set_ylim((pos[0] - 1, pos[-1] + 1))
    leg = ax.legend(bbox_to_anchor=(0., 1.02, 1., .102), loc=3, ncol=4, borderaxespad=0., 
                    frameon=False, prop={'size': params['class_legend_font_size']})

    def get_col_attr(x):
        return hasattr(x, 'set_color') and not hasattr(x, 'set_facecolor')

    for o in leg.findobj(get_col_attr):
        o.set_color(params['fore_color'])
    for o in ax.findobj(get_col_attr):
        o.set_color(params['fore_color'])

    plt.savefig(path, format=params['format'], facecolor=params['back_color'],
                edgecolor=params['fore_color'], dpi=params['dpi'])
    plt.close()


def plot_res():
    params = read_params(sys.argv)
    params['fore_color'] = 'w' if params['back_color'] == 'k' else 'k'
    data = read_data(params['input_file'], params['output_file'], params['otu_only'])

    if params['orientation'] == 'v':
        print("垂直模式暂未支持显著特征输出")
        # plot_histo_ver(...)
    else:
        plot_histo_hor(params['output_file'], params, data, len(data['cls']) == 2, params['report_features'])


if __name__ == '__main__':
    plot_res()