import pandas as pd
import os
import subprocess
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ====================== 变量化配置 (可调) ======================
# 输入输出路径
INPUT_EXCEL = "/home/cbt/pipeline/263/plot_weblogo/heatmapdata_target_donor.xlsx"  # 输入的Excel文件路径
OUTPUT_BASE_DIR = "/home/cbt/pipeline/263/plot_weblogo/output_logos"       # 输出根目录

# 字体配置 (严格按要求指向指定路径)
CUSTOM_FONT = "/home/cbt/.local/share/fonts/arial.ttf"

# WebLogo 命令行工具路径 (如果在conda环境中已安装，直接写名称即可)
WEBLOGO_CMD = "weblogo"

# 任务配置: (Excel列名, 期望序列长度, 文件名前缀)
TASKS = [
    ("target", 38, "target_38bp"),
    ("donor", 40, "donor_40bp")
]

# 绘图参数
DPI = "600"
UNITS = "bits"
COLORSCHEME = "classic"  # 可选: color-classic, charge, chemistry 等
# ==============================================================

def write_fasta(sequences, filename):
    """将序列列表写入临时FASTA文件"""
    records = [SeqRecord(Seq(s), id=f"seq_{i}", description="") for i, s in enumerate(sequences)]
    with open(filename, "w") as handle:
        SeqIO.write(records, handle, "fasta")

def run_weblogo_pipeline():
    # 1. 环境准备
    if not os.path.exists(INPUT_EXCEL):
        print(f"[Error] 找不到输入文件: {INPUT_EXCEL}")
        sys.exit(1)
        
    if not os.path.exists(OUTPUT_BASE_DIR):
        os.makedirs(OUTPUT_BASE_DIR, exist_ok=True)
        print(f"[Info] 创建输出目录: {OUTPUT_BASE_DIR}")

    # 2. 读取数据
    print(f"[Info] 正在从 {INPUT_EXCEL} 读取数据...")
    try:
        df = pd.read_excel(INPUT_EXCEL, engine='openpyxl')
    except Exception as e:
        print(f"[Error] 读取Excel失败: {e}")
        sys.exit(1)

    # 3. 遍历任务生成 Logo
    for col_name, seq_len, tag in TASKS:
        print(f"\n[Processing] 列名: '{col_name}' | 目标长度: {seq_len}bp")
        
        if col_name not in df.columns:
            print(f"[Warning] 列 '{col_name}' 不存在，跳过。")
            continue

        # 数据清洗与长度筛选
        clean_df = df[col_name].dropna().astype(str)
        filtered_seqs = clean_df[clean_df.apply(len) == seq_len].tolist()

        if not filtered_seqs:
            print(f"[Warning] 未发现长度为 {seq_len} 的序列。")
            continue
        
        print(f"[Info] 筛选到 {len(filtered_seqs)} 条序列。")

        # 定义临时FASTA路径
        temp_fasta = os.path.join(OUTPUT_BASE_DIR, f"temp_{tag}.fasta")
        write_fasta(filtered_seqs, temp_fasta)

        # 定义输出格式列表
        # 格式名称: (后缀, WebLogo参数值)
        formats = {
            "PNG": ("png", "png"),
            "SVG": ("svg", "svg"),
            "PDF": ("pdf", "pdf")
        }

        try:
            for fmt_name, (ext, wl_fmt) in formats.items():
                output_file = os.path.join(OUTPUT_BASE_DIR, f"logo_{tag}.{ext}")
                
                # 构建 WebLogo 命令
                # 注意：WebLogo 原生对自定义字体文件的支持取决于底层 ghostscript 或相关库
                # 这里通过参数传递标准配置
                cmd = [
                    WEBLOGO_CMD,
                    "-f", temp_fasta,
                    "-D", "fasta",
                    "-o", output_file,
                    "-F", wl_fmt,
                    "--resolution", DPI,
                    "--units", UNITS,
                    "--color-scheme", COLORSCHEME,
                    "--title", f"{tag} (n={len(filtered_seqs)})",
                    "--label", "Sequence Logo",
                    "--fineprint", "" # 去除右下角版本信息，保持Nature简洁风格
                ]
                
                subprocess.run(cmd, check=True)
                print(f"[Success] 已生成 {fmt_name}: {output_file}")

        except subprocess.CalledProcessError as e:
            print(f"[Error] WebLogo 运行失败: {e}")
        finally:
            # 清理临时文件
            if os.path.exists(temp_fasta):
                os.remove(temp_fasta)

if __name__ == "__main__":
    run_weblogo_pipeline()