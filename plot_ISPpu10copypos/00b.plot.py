import re
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.font_manager as fm
from Bio import SeqIO

# ==========================================
# 变量设置区 (可调参数)
# ==========================================

# 1. 输入输出文件路径
GENOME1_FASTA = "/home/cbt/pipeline/263/plot_ISPpu10copypos/kt2440.fna"
GENOME2_FASTA = "/home/cbt/pipeline/263/plot_ISPpu10copypos/GCF_000026105.1_ASM2610v1_genomic.fna"
ISPPU10_BED = "/home/cbt/pipeline/263/plot_ISPpu10copypos/ISPpu10_regions.bed"

# 绘图输出前缀
OUTPUT_PREFIX_1 = "Genome1_kt2440_plot"
OUTPUT_PREFIX_2 = "Genome2_ASM2610_plot"

# Motif BED文件输出路径及对应的染色体名称 (用于BED第一列)
MOTIF_BED_OUT_1 = "Genome1_kt2440_motifs.bed"
MOTIF_BED_OUT_2 = "Genome2_ASM2610_motifs.bed"
CHROM_NAME_1 = "kt2440"
CHROM_NAME_2 = "ASM2610"

# 2. 字体设置 (按需求采用绝对路径, 加粗且字号偏大)
FONT_PATH = "/home/cbt/.local/share/fonts/arial.ttf"
FONT_SIZE_AXIS = 18
FONT_SIZE_TITLE = 22
FONT_WEIGHT = 'bold'
font_prop_axis = fm.FontProperties(fname=FONT_PATH, size=FONT_SIZE_AXIS, weight=FONT_WEIGHT)
font_prop_title = fm.FontProperties(fname=FONT_PATH, size=FONT_SIZE_TITLE, weight=FONT_WEIGHT)

# 3. Motif 序列正则模式 (GCGGGNNNNCCCGCTCC[T/C]AC)
MOTIF_FWD_PATTERN = r'GCGGG[ATCGN]{4}CCCGCTCC[TC]AC'
MOTIF_REV_PATTERN = r'GT[AG]GGAGCGGG[ATCGN]{4}CCCGC' 

# 4. 绘图视觉参数 (颜色、粗细、高度)
GENOME_COLOR = '#333333'
GENOME_LINEWIDTH = 6

MOTIF_COLOR = "#000000" 
MOTIF_LINEWIDTH = 1
MOTIF_HEIGHT = 0.2      

TE_COLOR = '#BC8DB9'    
TE_EDGECOLOR = 'black'  
TE_EDGEWIDTH = 1.5
TE_HEIGHT = 0.3         
TE_EXAGGERATED_LENGTH = 50000 
TE_ARROW_HEAD_WIDTH = 0.3 
TE_ARROW_HEAD_LENGTH = 15000 

# 5. 画布尺寸基础比例
BASE_FIG_WIDTH = 16 
BASE_FIG_HEIGHT = 4

# ==========================================
# 核心逻辑区
# ==========================================

def get_genome_info(fasta_path):
    record = next(SeqIO.parse(fasta_path, "fasta"))
    return str(record.seq).upper(), len(record)

def find_motifs(seq, chrom_name):
    """查找Motif并返回包含位置和链信息的字典列表"""
    motifs = []
    # 搜索正链
    for match in re.finditer(MOTIF_FWD_PATTERN, seq):
        motifs.append({
            'chrom': chrom_name,
            'start': match.start(),
            'end': match.end(),
            'strand': '+'
        })
    # 搜索反链
    for match in re.finditer(MOTIF_REV_PATTERN, seq):
        motifs.append({
            'chrom': chrom_name,
            'start': match.start(),
            'end': match.end(),
            'strand': '-'
        })
    return motifs

def write_motif_bed(motifs, out_path):
    """将Motif信息写入标准的BED格式文件"""
    with open(out_path, 'w') as f:
        for idx, m in enumerate(motifs):
            name = f"motif_{idx+1}"
            score = "0"
            f.write(f"{m['chrom']}\t{m['start']}\t{m['end']}\t{name}\t{score}\t{m['strand']}\n")

def draw_arrow_polygon(ax, center_pos, strand):
    start = center_pos - TE_EXAGGERATED_LENGTH / 2
    end = center_pos + TE_EXAGGERATED_LENGTH / 2
    h = TE_HEIGHT / 2
    hh = TE_ARROW_HEAD_WIDTH / 2
    hl = TE_ARROW_HEAD_LENGTH
    
    if strand == '+':
        vertices = [(start, -h), (end - hl, -h), (end - hl, -hh), (end, 0), (end - hl, hh), (end - hl, h), (start, h)]
    else:
        vertices = [(end, -h), (start + hl, -h), (start + hl, -hh), (start, 0), (start + hl, hh), (start + hl, h), (end, h)]
        
    polygon = patches.Polygon(vertices, closed=True, facecolor=TE_COLOR, edgecolor=TE_EDGECOLOR, linewidth=TE_EDGEWIDTH, zorder=3)
    ax.add_patch(polygon)

def style_axes(ax, max_len):
    ax.set_ylim(-1.5, 1.5)
    ax.set_xlim(0, max_len)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_linewidth(2)
    
    ax.set_yticks([])
    ax.set_yticklabels([])
    
    ax.tick_params(axis='x', direction='out', length=6, width=2, colors='black')
    for label in ax.get_xticklabels():
        label.set_fontproperties(font_prop_axis)

def save_plot(fig, prefix):
    fig.savefig(f"{prefix}.png", dpi=300, bbox_inches='tight', transparent=False)
    fig.savefig(f"{prefix}.svg", format='svg', bbox_inches='tight', transparent=True)
    fig.savefig(f"{prefix}.pdf", format='pdf', bbox_inches='tight', transparent=True)

def main():
    # 1. 序列解析与Motif搜索
    seq1, len1 = get_genome_info(GENOME1_FASTA)
    seq2, len2 = get_genome_info(GENOME2_FASTA)
    
    motifs1 = find_motifs(seq1, CHROM_NAME_1)
    motifs2 = find_motifs(seq2, CHROM_NAME_2)
    
    # 2. 输出 BED 文件
    write_motif_bed(motifs1, MOTIF_BED_OUT_1)
    write_motif_bed(motifs2, MOTIF_BED_OUT_2)
    
    # 提取用于绘图的中心坐标
    motifs1_centers = [(m['start'] + m['end']) / 2 for m in motifs1]
    motifs2_centers = [(m['start'] + m['end']) / 2 for m in motifs2]
    
    df_te = pd.read_csv(ISPPU10_BED, sep='\t', header=None, names=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    # === 新增逻辑：强制指定前 6 个为正向 (+)，第 7 个为反向 (-) ===
    # 此操作会无视原始 BED 文件中是否包含 strand 信息，确保绘图 100% 准确
    df_te['strand'] = '+'  # 首先将所有拷贝初始化为正向
    if len(df_te) >= 7:
        df_te.loc[6:, 'strand'] = '-'  # 将第7个（索引为6）及之后的所有拷贝改为反向
    # ============================================================
    # 计算画布实际比例
    max_len = max(len1, len2)
    fig_width_1 = BASE_FIG_WIDTH * (len1 / len1)
    fig_width_2 = BASE_FIG_WIDTH * (len2 / len1)

    # ==============================
    # 绘制 Genome 1 (kt2440)
    # ==============================
    fig1, ax1 = plt.subplots(figsize=(fig_width_1, BASE_FIG_HEIGHT))
    ax1.hlines(0, 0, len1, color=GENOME_COLOR, linewidth=GENOME_LINEWIDTH, zorder=1)
    
    if motifs1_centers:
        ax1.vlines(motifs1_centers, ymin=-MOTIF_HEIGHT/2, ymax=MOTIF_HEIGHT/2, color=MOTIF_COLOR, linewidth=MOTIF_LINEWIDTH, zorder=2)
        
    for _, row in df_te.iterrows():
        center = (row['start'] + row['end']) / 2
        draw_arrow_polygon(ax1, center, row['strand'])

    style_axes(ax1, len1)
    ax1.set_title("Genome 1: kt2440", fontproperties=font_prop_title, pad=20)
    plt.tight_layout()
    save_plot(fig1, OUTPUT_PREFIX_1)
    plt.close(fig1)

    # ==============================
    # 绘制 Genome 2 (ASM2610)
    # ==============================
    fig2, ax2 = plt.subplots(figsize=(fig_width_2, BASE_FIG_HEIGHT))
    ax2.hlines(0, 0, len2, color=GENOME_COLOR, linewidth=GENOME_LINEWIDTH, zorder=1)
    
    if motifs2_centers:
        ax2.vlines(motifs2_centers, ymin=-MOTIF_HEIGHT/2, ymax=MOTIF_HEIGHT/2, color=MOTIF_COLOR, linewidth=MOTIF_LINEWIDTH, zorder=2)
                   
    style_axes(ax2, len2)
    ax2.set_title("Genome 2: GCF_000026105.1", fontproperties=font_prop_title, pad=20)
    plt.tight_layout()
    save_plot(fig2, OUTPUT_PREFIX_2)
    plt.close(fig2)

if __name__ == "__main__":
    main()