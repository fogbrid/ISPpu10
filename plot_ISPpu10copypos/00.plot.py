import re
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.font_manager as fm
from Bio import SeqIO
from Bio.Seq import Seq

# ==========================================
# 变量设置区 (可调参数)
# ==========================================

# 1. 输入输出文件路径
GENOME1_FASTA = "/home/cbt/pipeline/263/plot_ISPpu10copypos/kt2440.fna"
GENOME2_FASTA = "/home/cbt/pipeline/263/plot_ISPpu10copypos/GCF_000026105.1_ASM2610v1_genomic.fna"
ISPPU10_BED = "/home/cbt/pipeline/263/plot_ISPpu10copypos/ISPpu10_regions.bed"

OUTPUT_PREFIX_1 = "Genome1_kt2440_plot"
OUTPUT_PREFIX_2 = "Genome2_ASM2610_plot"
MOTIF_BED_OUT_1 = "Genome1_kt2440_motifs.bed"
MOTIF_BED_OUT_2 = "Genome2_ASM2610_motifs.bed"
CHROM_NAME_1 = "kt2440"
CHROM_NAME_2 = "ASM2610"

# 2. 字体设置 (Nature风格: 大号、加粗、Arial)
FONT_PATH = "/home/cbt/.local/share/fonts/arial.ttf"
FONT_SIZE_AXIS = 18
FONT_SIZE_TITLE = 22
FONT_WEIGHT = 'bold'
font_prop_axis = fm.FontProperties(fname=FONT_PATH, size=FONT_SIZE_AXIS, weight=FONT_WEIGHT)
font_prop_title = fm.FontProperties(fname=FONT_PATH, size=FONT_SIZE_TITLE, weight=FONT_WEIGHT)

# 3. Motif 正则模式 (非回文，支持大小写忽略)
MOTIF_PATTERN = re.compile(r'([ACGTN]{5})([AT])([ACGTN]{2})([ACGTN])([ACGTN]{5})(TCC)([CT])(AC)', re.IGNORECASE)

# 4. 绘图视觉参数 (颜色、粗细、高度)
GENOME_COLOR = '#333333'
GENOME_LINEWIDTH = 6

MOTIF_COLOR = '#E64B35' 
MOTIF_LINEWIDTH = 2
MOTIF_HEIGHT = 0.4      

TE_COLOR = '#BC8DB9'    
TE_EDGECOLOR = 'black'  
TE_EDGEWIDTH = 1.5
TE_HEIGHT = 0.6         
TE_EXAGGERATED_LENGTH = 50000 
TE_ARROW_HEAD_WIDTH = 0.8 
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

def find_motifs(seq_str, chrom_name):
    """
    搜索正链和负链。
    负链的匹配通过搜索反向互补序列实现，并将坐标逆映射回正链的真实位置。
    """
    motifs = []
    seq_len = len(seq_str)
    
    # 搜索正链 (+)
    for match in MOTIF_PATTERN.finditer(seq_str):
        motifs.append({
            'chrom': chrom_name,
            'start': match.start(),
            'end': match.end(),
            'strand': '+'
        })
        
    # 搜索反向互补序列 (-)
    seq_rev_comp = str(Seq(seq_str).reverse_complement())
    for match in MOTIF_PATTERN.finditer(seq_rev_comp):
        # 坐标逆映射: L - end 即为原序列上的 start
        orig_start = seq_len - match.end()
        orig_end = seq_len - match.start()
        motifs.append({
            'chrom': chrom_name,
            'start': orig_start,
            'end': orig_end,
            'strand': '-'
        })
        
    # 按基因组坐标排序，保持 BED 文件规范
    motifs.sort(key=lambda x: x['start'])
    return motifs

def write_motif_bed(motifs, out_path):
    with open(out_path, 'w') as f:
        for idx, m in enumerate(motifs):
            name = f"motif_{idx+1}"
            f.write(f"{m['chrom']}\t{m['start']}\t{m['end']}\t{name}\t0\t{m['strand']}\n")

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
    seq1, len1 = get_genome_info(GENOME1_FASTA)
    seq2, len2 = get_genome_info(GENOME2_FASTA)
    
    motifs1 = find_motifs(seq1, CHROM_NAME_1)
    motifs2 = find_motifs(seq2, CHROM_NAME_2)
    
    write_motif_bed(motifs1, MOTIF_BED_OUT_1)
    write_motif_bed(motifs2, MOTIF_BED_OUT_2)
    
    motifs1_centers = [(m['start'] + m['end']) / 2 for m in motifs1]
    motifs2_centers = [(m['start'] + m['end']) / 2 for m in motifs2]
    
    df_te = pd.read_csv(ISPPU10_BED, sep='\t', header=None, names=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    
    max_len = max(len1, len2)
    fig_width_1 = BASE_FIG_WIDTH * (len1 / len1)
    fig_width_2 = BASE_FIG_WIDTH * (len2 / len1)

    # ==============================
    # 绘制 Genome 1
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
    # 绘制 Genome 2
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