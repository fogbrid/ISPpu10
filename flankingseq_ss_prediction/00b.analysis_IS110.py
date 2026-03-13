#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.font_manager as font_manager
import numpy as np

# ==========================================
# 1. 变量与参数配置区 (Variables & Parameters)
# ==========================================

# 1.1 文件与目录参数
INPUT_EXCEL = "/home/cbt/pipeline/262/IS110/IS110_info.xlsx"
OUTPUT_DIR = "/home/cbt/pipeline/262/IS110/results"
OUTPUT_CSV_LF = os.path.join(OUTPUT_DIR, "LF_with_hairpin.csv")
OUTPUT_CSV_RF = os.path.join(OUTPUT_DIR, "RF_with_hairpin.csv")

# 1.2 发夹结构 (Hairpin) 判定参数
MIN_STEM_LEN = 4      # 茎的最小长度
MIN_LOOP_LEN = 3      # 环的最小长度
MAX_LOOP_LEN = 6      # 环的最大允许长度
MAX_EDIT_DIST = 1     # 允许的最大编辑距离 (包含 Mismatch 和 Indel。0为必须完美配对)

# 1.3 绘图配色参数 (Nature/NPG 风格色系)
COLOR_LF = '#E64B35'          # NPG红 (用于LF)
COLOR_RF = '#4DBBD5'          # NPG蓝 (用于RF)
COLOR_HAIRPIN_YES = '#00A087' # NPG绿 (用于包含Hairpin)
COLOR_HAIRPIN_NO = '#3C5488'  # NPG深蓝 (用于不含Hairpin)

# 1.4 字体与图表全局设置
FONT_PATH = "/home/cbt/.local/share/fonts/arial.ttf"
FONT_SIZE_TITLE = 20          # 标题字体大小
FONT_SIZE_AXIS = 18           # 坐标轴标签字体大小
FONT_SIZE_TICK = 16           # 刻度线标签字体大小
FONT_SIZE_LEGEND = 14         # 图例与注释文本的字体大小
FONT_SIZE_DATA_LABEL = 14     # 柱状图上方数字标签(n=...)的字体大小
LINE_WIDTH = 2.5              # 坐标轴与线条的粗细
DPI_SETTING = 300             # 高清PNG的分辨率

# 1.5 图例与注释位置控制
LEGEND_LOC = 'upper left'     # 图例对齐方式
LEGEND_BBOX = (1.05, 1.0)     # (x, y) 坐标：将图例放在绘图区外部偏右侧
MISSING_TEXT_X = 0.95         # 缺失值标注文本在图1中的X轴相对位置
MISSING_TEXT_Y = 0.85         # 缺失值标注文本在图1中的Y轴相对位置


# ==========================================
# 2. 全局绘图风格与字体注册 (Nature Style Setup)
# ==========================================
os.makedirs(OUTPUT_DIR, exist_ok=True)

# 注册并强制使用指定的本地 Arial 字体
font_dirs = [os.path.dirname(FONT_PATH)]
font_files = font_manager.findSystemFonts(fontpaths=font_dirs)
for font_file in font_files:
    if font_file == FONT_PATH:
        font_manager.fontManager.addfont(font_file)

# 配置 Matplotlib
mpl.rcParams['font.family'] = 'Arial'
mpl.rcParams['font.weight'] = 'bold'
mpl.rcParams['axes.labelweight'] = 'bold'
mpl.rcParams['axes.titleweight'] = 'bold'
mpl.rcParams['axes.linewidth'] = LINE_WIDTH
mpl.rcParams['xtick.major.width'] = LINE_WIDTH
mpl.rcParams['ytick.major.width'] = LINE_WIDTH
mpl.rcParams['xtick.labelsize'] = FONT_SIZE_TICK
mpl.rcParams['ytick.labelsize'] = FONT_SIZE_TICK
mpl.rcParams['axes.labelsize'] = FONT_SIZE_AXIS


# ==========================================
# 3. 核心计算函数 (Core Functions)
# ==========================================
def calc_edit_distance(s1, s2):
    """
    计算两个字符串的编辑距离 (Levenshtein distance)，支持 Mismatch 和 Indel。
    """
    if len(s1) < len(s2):
        return calc_edit_distance(s2, s1)
    if len(s2) == 0:
        return len(s1)
    
    prev_row = range(len(s2) + 1)
    for i, c1 in enumerate(s1):
        curr_row = [i + 1]
        for j, c2 in enumerate(s2):
            insertions = prev_row[j + 1] + 1
            deletions = curr_row[j] + 1
            substitutions = prev_row[j] + (c1 != c2)
            curr_row.append(min(insertions, deletions, substitutions))
        prev_row = curr_row
    return prev_row[-1]

def find_hairpin_details(seq, min_stem, min_loop, max_loop, max_edit_dist):
    """
    判断序列中是否包含发夹结构。
    如果存在，返回: (True, stem1_seq, loop_seq, stem2_seq)
    如果不存在，返回: (False, "", "", "")
    """
    if pd.isna(seq): 
        return False, "", "", ""
        
    seq = str(seq).upper()
    comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
    n = len(seq)
    
    for i in range(n - min_stem * 2 - min_loop + 1):
        stem1 = seq[i:i+min_stem]
        
        # 遇到非标准碱基(如N)直接跳过左侧茎（N不计入配对茎中）
        if not all(b in comp for b in stem1): 
            continue
            
        for loop_len in range(min_loop, max_loop + 1):
            j = i + min_stem + loop_len 
            if j > n: 
                break
            
            # 由于允许 Indel，右侧茎的长度可能由于缺失或插入发生变化
            min_l2 = max(1, min_stem - max_edit_dist)
            max_l2 = min_stem + max_edit_dist
            
            for l2 in range(min_l2, max_l2 + 1):
                if j + l2 > n: 
                    break
                
                stem2 = seq[j:j+l2]
                # 反向互补，右侧如果含有N等非标准碱基，强制转为'X'，必定引发错配
                stem2_rc = "".join(comp.get(b, 'X') for b in reversed(stem2))
                
                # 计算编辑距离
                dist = calc_edit_distance(stem1, stem2_rc)
                
                if dist <= max_edit_dist:
                    # 找到了符合条件的结构，提取 loop 序列并返回
                    loop = seq[i+min_stem:j]
                    return True, stem1, loop, stem2
                    
    return False, "", "", ""


# ==========================================
# 4. 数据处理逻辑 (Data Processing)
# ==========================================
print("正在读取数据...")
df = pd.read_excel(INPUT_EXCEL)

print("正在计算序列长度...")
df['LF_Len'] = df['LF'].astype(str).apply(lambda x: len(x) if x != 'nan' else 0)
df['RF_Len'] = df['RF'].astype(str).apply(lambda x: len(x) if x != 'nan' else 0)

# 统计缺失数目
missing_lf_count = len(df[df['LF_Len'] == 0])
missing_rf_count = len(df[df['RF_Len'] == 0])

print("正在预测发夹结构并提取序列细节...")
# LF 区域处理
lf_results = df['LF'].apply(lambda x: find_hairpin_details(x, MIN_STEM_LEN, MIN_LOOP_LEN, MAX_LOOP_LEN, MAX_EDIT_DIST))
df['LF_Hairpin'] = [res[0] for res in lf_results]
df['LF_Stem1']   = [res[1] for res in lf_results]
df['LF_Loop']    = [res[2] for res in lf_results]
df['LF_Stem2']   = [res[3] for res in lf_results]

# RF 区域处理
rf_results = df['RF'].apply(lambda x: find_hairpin_details(x, MIN_STEM_LEN, MIN_LOOP_LEN, MAX_LOOP_LEN, MAX_EDIT_DIST))
df['RF_Hairpin'] = [res[0] for res in rf_results]
df['RF_Stem1']   = [res[1] for res in rf_results]
df['RF_Loop']    = [res[2] for res in rf_results]
df['RF_Stem2']   = [res[3] for res in rf_results]

hairpin_counts = {
    'LF': df['LF_Hairpin'].value_counts().reindex([True, False], fill_value=0),
    'RF': df['RF_Hairpin'].value_counts().reindex([True, False], fill_value=0)
}

print("正在导出包含发夹结构及其序列的数据至CSV文件...")
df_lf_hairpin = df[df['LF_Hairpin'] == True]
df_lf_hairpin.to_csv(OUTPUT_CSV_LF, index=False, encoding='utf-8')

df_rf_hairpin = df[df['RF_Hairpin'] == True]
df_rf_hairpin.to_csv(OUTPUT_CSV_RF, index=False, encoding='utf-8')


# ==========================================
# 5. 可视化模块 (Nature-Style Plotting)
# ==========================================
print("数据处理完毕，开始绘图...")

def save_fig_in_3_formats(fig, base_filename):
    for fmt in ['png', 'svg', 'pdf']:
        out_path = os.path.join(OUTPUT_DIR, f"{base_filename}.{fmt}")
        fig.savefig(out_path, format=fmt, dpi=DPI_SETTING, bbox_inches='tight')

# ---------- 图1: 长度分布直方图 ----------
fig1, ax1 = plt.subplots(figsize=(8, 6))

lf_lengths = df[df['LF_Len'] > 0]['LF_Len']
rf_lengths = df[df['RF_Len'] > 0]['RF_Len']

# 提取全局 min 和 max，生成统一的 bins，确保柱子宽度完全一致
if not lf_lengths.empty and not rf_lengths.empty:
    min_val = min(lf_lengths.min(), rf_lengths.min())
    max_val = max(lf_lengths.max(), rf_lengths.max())
    common_bins = np.linspace(min_val, max_val, 30)
else:
    common_bins = 30

ax1.hist(lf_lengths, bins=common_bins, alpha=0.7, color=COLOR_LF, edgecolor='black', linewidth=1.5, label='LF Length')
ax1.hist(rf_lengths, bins=common_bins, alpha=0.7, color=COLOR_RF, edgecolor='black', linewidth=1.5, label='RF Length')

# 添加缺失值文本框
missing_info = f"Missing Data:\nLF: n={missing_lf_count}\nRF: n={missing_rf_count}"
ax1.text(MISSING_TEXT_X, MISSING_TEXT_Y, missing_info, 
         transform=ax1.transAxes, 
         fontsize=FONT_SIZE_LEGEND, 
         fontweight='bold', 
         family='Arial',
         va='top', ha='right', 
         bbox=dict(boxstyle='round,pad=0.5', facecolor='white', alpha=0.8, edgecolor='none'))

# 隐藏右侧和顶部边框
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

ax1.set_xlabel("Sequence Length (bp)", fontsize=FONT_SIZE_AXIS, fontweight='bold')
ax1.set_ylabel("Frequency", fontsize=FONT_SIZE_AXIS, fontweight='bold')
ax1.set_title("Distribution of Sequence Lengths", fontsize=FONT_SIZE_TITLE, fontweight='bold')

ax1.legend(prop={'size': FONT_SIZE_LEGEND, 'weight': 'bold'}, frameon=False, 
           loc=LEGEND_LOC, bbox_to_anchor=LEGEND_BBOX)

save_fig_in_3_formats(fig1, "Length_Distribution")
plt.close(fig1)

# ---------- 图2: Hairpin结构统计柱状图 ----------
fig2, ax2 = plt.subplots(figsize=(8, 6))

categories = ['LF', 'RF']
yes_counts = [hairpin_counts['LF'][True], hairpin_counts['RF'][True]]
no_counts = [hairpin_counts['LF'][False], hairpin_counts['RF'][False]]

x = np.arange(len(categories))
width = 0.35  

bars1 = ax2.bar(x - width/2, yes_counts, width, label='Has Hairpin', color=COLOR_HAIRPIN_YES, edgecolor='black', linewidth=1.5)
bars2 = ax2.bar(x + width/2, no_counts, width, label='No Hairpin', color=COLOR_HAIRPIN_NO, edgecolor='black', linewidth=1.5)

# 在柱子上添加数据标签
def add_labels(bars):
    for bar in bars:
        height = bar.get_height()
        ax2.annotate(f'n={int(height)}',
                     xy=(bar.get_x() + bar.get_width() / 2, height),
                     xytext=(0, 5), 
                     textcoords="offset points",
                     ha='center', va='bottom',
                     fontsize=FONT_SIZE_DATA_LABEL,
                     fontweight='bold',
                     family='Arial')

add_labels(bars1)
add_labels(bars2)

# 动态抬高Y轴上限防遮挡
max_count = max(max(yes_counts), max(no_counts))
if max_count > 0:
    ax2.set_ylim(0, max_count * 1.15) 

ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

ax2.set_xlabel("Region", fontsize=FONT_SIZE_AXIS, fontweight='bold')
ax2.set_ylabel("Number of Sequences", fontsize=FONT_SIZE_AXIS, fontweight='bold')
ax2.set_title("Hairpin Structure Presence", fontsize=FONT_SIZE_TITLE, fontweight='bold')
ax2.set_xticks(x)
ax2.set_xticklabels(categories, fontsize=FONT_SIZE_TICK, fontweight='bold')

ax2.legend(prop={'size': FONT_SIZE_LEGEND, 'weight': 'bold'}, frameon=False, 
           loc=LEGEND_LOC, bbox_to_anchor=LEGEND_BBOX)

save_fig_in_3_formats(fig2, "Hairpin_Statistics")
plt.close(fig2)

print(f"分析完成！所有图片(PNG/SVG/PDF)与CSV结果已保存至: {OUTPUT_DIR}")