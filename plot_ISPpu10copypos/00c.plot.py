import re
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.font_manager as fm
from matplotlib.path import Path
from Bio import SeqIO

# ==========================================
# 变量设置区 (可调参数)
# ==========================================

# 1. 输入输出文件路径
GENOME1_FASTA = "/home/cbt/pipeline/263/plot_ISPpu10copypos/kt2440.fna"
GENOME2_FASTA = "/home/cbt/pipeline/263/plot_ISPpu10copypos/GCF_000026105.1_ASM2610v1_genomic.fna"
ISPPU10_BED = "/home/cbt/pipeline/263/plot_ISPpu10copypos/ISPpu10_regions.bed"

OUTPUT_PREFIX_1 = "Genome1_kt2440_circular"
OUTPUT_PREFIX_2 = "Genome2_ASM2610_circular"

# 2. 字体设置 (Nature风格: 大号、加粗、Arial)
# 您提供的本地路径
FONT_PATH = "/home/cbt/.local/share/fonts/arial.ttf" 
FONT_SIZE_TITLE = 28
FONT_WEIGHT = 'bold'
font_prop_title = fm.FontProperties(fname=FONT_PATH, size=FONT_SIZE_TITLE, weight=FONT_WEIGHT)

# 3. Motif 序列正则模式 (GCGGGNNNNCCCGCTCC[T/C]AC)
# 根据您最开始的要求
MOTIF_FWD_PATTERN = r'GCGGG[ATCGN]{4}CCCGCTCC[TC]AC'
MOTIF_REV_PATTERN = r'GT[AG]GGAGCGGG[ATCGN]{4}CCCGC' 

# 4. 绘图视觉参数 (颜色、粗细)

# 基础半径 (bp长度最长的基因组将使用此半径，另一个按比例缩小)
BASE_RADIUS = 900 

# 基因组主轴 (圆形粗直线)
GENOME_COLOR = '#333333'
GENOME_LINEWIDTH = 10

# Motif 径向线
MOTIF_COLOR = "#003255"  # 根据您上一次代码的修改
MOTIF_LINEWIDTH = 1
MOTIF_LENGTH = 100       # 竖线穿过基因组线的总长度 (bp)

# ISPpu10 拷贝 (带箭头弯曲多边形)
TE_COLOR = '#BC8DB9'    # 内部颜色 (要求)
TE_EDGECOLOR = 'black'  # 边框颜色 (要求)
TE_EDGEWIDTH = 1.5
TE_HEIGHT = 100         # 箭头的径向高度 (bp)

# 视觉夸张：将 TE 的“视觉长度”设定为一个固定的大值，避免在全基因组尺度下看不见
TE_EXAGGERATED_LENGTH = 80000 # 单位 bp
TE_ARROW_HEAD_LENGTH = 40000 # 箭头尖端占据的 bp 长度

# 5. 画布尺寸
FIG_SIZE = (12, 12)

# ==========================================
# 核心逻辑区
# ==========================================

def get_genome_info(fasta_path):
    record = next(SeqIO.parse(fasta_path, "fasta"))
    return str(record.seq).upper(), len(record)

def find_motifs(seq):
    positions = []
    # 搜索正链和反链，提取中心点
    for match in re.finditer(MOTIF_FWD_PATTERN, seq):
        positions.append(match.start() + (match.end() - match.start()) // 2)
    for match in re.finditer(MOTIF_REV_PATTERN, seq):
        positions.append(match.start() + (match.end() - match.start()) // 2)
    return positions

def pos_to_rad(pos, genome_len):
    """将基因组位置转换为弧度，0位于12点钟方向"""
    return (pos / genome_len) * 2 * np.pi - np.pi / 2

def draw_circular_arrow(ax, center_pos, strand, r_base, genome_len):
    """在极坐标系上绘制沿圆周弯曲的带箭头穿梭矩形"""
    
    # 计算角度中心和跨度
    center_rad = pos_to_rad(center_pos, genome_len)
    total_angle_span = (TE_EXAGGERATED_LENGTH / genome_len) * 2 * np.pi
    arrow_head_angle_span = (TE_ARROW_HEAD_LENGTH / genome_len) * 2 * np.pi
    
    # 径向高度设置
    r_inner = r_base - TE_HEIGHT / 2
    r_outer = r_base + TE_HEIGHT / 2
    
    # 角度边界
    half_span = total_angle_span / 2
    angle_start = center_rad - half_span
    angle_end = center_rad + half_span
    
    # 计算箭头尖端、基部和矩形转折点的角度
    if strand == '+':
        # 顺时针方向 (0点向3点)
        tip_angle = angle_end
        base_angles = np.linspace(angle_start, angle_end - arrow_head_angle_span, 50)
        # 箭头头部四个点 (基部外, 尖端, 基部内, 矩形内转折)
        head_pts = [
            (angle_end - arrow_head_angle_span, r_outer + TE_HEIGHT*0.2), # 箭头基部凸出点
            (tip_angle, r_base),                                       # 尖端
            (angle_end - arrow_head_angle_span, r_inner - TE_HEIGHT*0.2), # 箭头基部凸出点
            (angle_end - arrow_head_angle_span, r_inner)                  # 矩形内转折
        ]
        rect_angles_inner = np.linspace(angle_end - arrow_head_angle_span, angle_start, 50)
        rect_angles_outer = base_angles # 用于外圈
        
    else:
        # 逆时针方向 (0点向9点)
        tip_angle = angle_start
        base_angles = np.linspace(angle_end, angle_start + arrow_head_angle_span, 50)
        head_pts = [
            (angle_start + arrow_head_angle_span, r_inner - TE_HEIGHT*0.2),
            (tip_angle, r_base),
            (angle_start + arrow_head_angle_span, r_outer + TE_HEIGHT*0.2),
            (angle_start + arrow_head_angle_span, r_outer)
        ]
        rect_angles_inner = np.linspace(angle_start + arrow_head_angle_span, angle_end, 50)
        rect_angles_outer = base_angles

    # 构造弯曲多边形的顶点路径
    path_data = []
    
    if strand == '+':
        # 外圈弧 (矩形部分)
        angles_out = rect_angles_outer
        path_data.append((angles_out[0], r_outer))
        for a in angles_out[1:]:
            path_data.append((a, r_outer))
            
        # 箭头头部
        for a, r in head_pts:
            path_data.append((a, r))
            
        # 内圈弧 (矩形部分)
        angles_in = rect_angles_inner
        for a in angles_in:
            path_data.append((a, r_inner))
    else:
        # 外圈弧
        angles_out = rect_angles_outer
        path_data.append((angles_out[0], r_outer))
        for a in angles_out[1:]:
            path_data.append((a, r_outer))
            
        # 箭头头部
        for a, r in head_pts:
            path_data.append((a, r))
            
        # 内圈弧
        angles_in = rect_angles_inner
        for a in angles_in:
            path_data.append((a, r_inner))
            
    # 转换为 Matplotlib 多边形并添加
    polygon = patches.Polygon(path_data, closed=True, 
                               facecolor=TE_COLOR, edgecolor=TE_EDGECOLOR, 
                               linewidth=TE_EDGEWIDTH, zorder=3)
    ax.add_patch(polygon)

def initialize_circular_plot():
    fig = plt.figure(figsize=FIG_SIZE)
    ax = fig.add_subplot(111, polar=True)
    
    # 极坐标极简风格：移除所有网格、刻度和边框
    ax.grid(False)
    ax.set_yticklabels([])
    ax.set_xticklabels([])
    ax.spines['polar'].set_visible(False)
    
    # 将0度移到顶部
    ax.set_theta_zero_location("N")
    # 设置顺时针方向递增 (生信常用)
    ax.set_theta_direction(-1) 
    
    return fig, ax

def save_plot(fig, prefix):
    """生成三种格式的高清图片，非透明 PNG 背景为白色"""
    fig.savefig(f"{prefix}.png", dpi=300, bbox_inches='tight', transparent=False, facecolor='white')
    fig.savefig(f"{prefix}.svg", format='svg', bbox_inches='tight', transparent=True)
    fig.savefig(f"{prefix}.pdf", format='pdf', bbox_inches='tight', transparent=True)

def main():
    # 1. 数据准备
    seq1, len1 = get_genome_info(GENOME1_FASTA)
    seq2, len2 = get_genome_info(GENOME2_FASTA)
    
    motifs1 = find_motifs(seq1)
    motifs2 = find_motifs(seq2)
    
    df_te = pd.read_csv(ISPPU10_BED, sep='\t', header=None, names=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    
    # === 强制指定链信息逻辑 (1-6正，7反) ===
    df_te['strand'] = '+'  
    if len(df_te) >= 7:
        df_te.loc[6:, 'strand'] = '-' 
    # =====================================

    # 计算缩放半径：较长的基因组使用 BASE_RADIUS，较短的成比例缩小
    max_len_actual = max(len1, len2)
    radius1 = BASE_RADIUS * (len1 / max_len_actual)
    radius2 = BASE_RADIUS * (len2 / max_len_actual)

    # ==============================
    # 绘制 Genome 1 (kt2440)
    # ==============================
    fig1, ax1 = initialize_circular_plot()
    
    # 绘制圆形基因组主轴
    # 绘制一个完整的圆 (0 到 2pi)
    full_circle = np.linspace(0, 2 * np.pi, 500)
    ax1.plot(full_circle, [radius1] * len(full_circle), 
             color=GENOME_COLOR, linewidth=GENOME_LINEWIDTH, zorder=1)
    
    # 绘制 Motif 径向线
    if motifs1:
        motif_rads = [pos_to_rad(p, len1) for p in motifs1]
        for rad in motif_rads:
            # 绘制从 r_inner 到 r_outer 的径向短线
            ax1.plot([rad, rad], 
                     [radius1 - MOTIF_LENGTH/2, radius1 + MOTIF_LENGTH/2], 
                     color=MOTIF_COLOR, linewidth=MOTIF_LINEWIDTH, zorder=2)
        
    # 绘制 ISPpu10 (夸张穿梭箭头)
    for _, row in df_te.iterrows():
        center = (row['start'] + row['end']) / 2
        # 注意：这里传入强制修改后的 row['strand']
        draw_circular_arrow(ax1, center, row['strand'], radius1, len1)

    ax1.set_title("Genome 1: kt2440 (Circular)", fontproperties=font_prop_title, pad=30)
    
    plt.tight_layout()
    save_plot(fig1, OUTPUT_PREFIX_1)
    plt.close(fig1)

    # ==============================
    # 绘制 Genome 2 (ASM2610)
    # ==============================
    # 使用相同的 BASE_FIG_WIDTH 和 FIG_HEIGHT 保持画布一致，但实际绘制的圆半径不同
    fig2, ax2 = initialize_circular_plot()
    
    # 绘制圆形基因组主轴
    full_circle = np.linspace(0, 2 * np.pi, 500)
    ax2.plot(full_circle, [radius2] * len(full_circle), 
             color=GENOME_COLOR, linewidth=GENOME_LINEWIDTH, zorder=1)
    
    # 绘制 Motif 径向线
    if motifs2:
        motif_rads = [pos_to_rad(p, len2) for p in motifs2]
        for rad in motif_rads:
            ax2.plot([rad, rad], 
                     [radius2 - MOTIF_LENGTH/2, radius2 + MOTIF_LENGTH/2], 
                     color=MOTIF_COLOR, linewidth=MOTIF_LINEWIDTH, zorder=2)
                   
    ax2.set_title("Genome 2: ASM2610v1 (Circular)", fontproperties=font_prop_title, pad=30)
    
    plt.tight_layout()
    save_plot(fig2, OUTPUT_PREFIX_2)
    plt.close(fig2)

if __name__ == "__main__":
    main()