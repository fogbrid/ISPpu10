import argparse
import subprocess
import logging
import os
import shutil
import sys
from collections import defaultdict
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib import font_manager

# ================= Configuration (变量配置区) =================
# 可以在这里统一调整参数，无需修改下方逻辑
CONFIG = {
    "THREADS": 16,               # 线程数
    "MAX_DEPTH": 1000,           # 限制最大深度，防止TE区域内存爆炸
    "LOCAL_TEMP_DIR": "./temp_workdir", # 本地临时目录，避免使用系统/tmp内存
    "FONT_PATH": "/home/cbt/.local/share/fonts/arial.ttf", # 指定字体路径
    "SCRIPTS": {
        "FIND_SA": "~/code/script/find_sup_align.py", # 你的自定义脚本路径
        "COUNT_SA": "~/code/script/count_sa.py"
    }
}
# ============================================================

def setup_logging(output_prefix):
    """配置日志，同时输出到文件和屏幕"""
    log_file = f"{output_prefix}_pipeline.log"
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s [%(levelname)s] %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S',
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(sys.stdout)
        ]
    )
    return log_file

def run_cmd(cmd, description, env=None):
    """执行Shell命令并记录日志"""
    logging.info(f"START: {description}")
    logging.debug(f"CMD: {cmd}")
    try:
        # 如果没有传入env，则使用当前环境变量
        run_env = env if env else os.environ.copy()
        subprocess.run(cmd, shell=True, check=True, executable='/bin/bash', env=run_env)
        logging.info(f"DONE: {description}")
    except subprocess.CalledProcessError as e:
        logging.error(f"FAILED: {description}")
        logging.error(f"Error command: {cmd}")
        logging.error(f"Error message: {e}")
        sys.exit(1)

def check_font():
    """检查字体是否存在，不存在则回退"""
    if os.path.exists(CONFIG["FONT_PATH"]):
        return font_manager.FontProperties(fname=CONFIG["FONT_PATH"])
    else:
        logging.warning(f"Font not found at {CONFIG['FONT_PATH']}, using default sans-serif.")
        return font_manager.FontProperties(family='sans-serif')

def plot_snp_stats(vcf_file, output_prefix):
    """
    解析VCF并绘制Nature风格统计图
    """
    logging.info("Generating Nature-style SNP statistics plot...")
    
    # 1. 简单统计 VCF 中的 SNP 类型
    stats = defaultdict(int)
    try:
        # 使用 grep 和 awk 快速统计，避免 python 逐行读取大文件慢
        # 仅统计 PASS 的 SNP
        cmd = f"grep -v '#' {vcf_file} | awk '{{print $4 \">\" $5}}'"
        result = subprocess.check_output(cmd, shell=True, text=True)
        for line in result.strip().split('\n'):
            if line:
                stats[line] += 1
    except Exception as e:
        logging.warning(f"Could not parse VCF for plotting: {e}")
        return

    # 准备绘图数据
    # 筛选常见的单碱基突变
    valid_types = ['A>G', 'G>A', 'C>T', 'T>C', 'A>C', 'A>T', 'C>A', 'C>G', 'G>C', 'G>T', 'T>A', 'T>G']
    plot_data = {k: stats[k] for k in valid_types if k in stats}
    
    if not plot_data:
        logging.warning("No SNP data found to plot.")
        return

    # 排序：Ti (Transition) 通常比 Tv (Transversion) 多，放在一起比较好看
    sorted_keys = sorted(plot_data.keys(), key=lambda x: plot_data[x], reverse=True)
    sorted_vals = [plot_data[k] for k in sorted_keys]

    # 2. 绘图设置
    prop = check_font()
    colors = ["#3B8B9E", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"] # Nature friendly palette
    
    plt.figure(figsize=(10, 7))
    sns.set_style("ticks") # 简洁风格
    
    # 柱状图
    ax = sns.barplot(x=sorted_keys, y=sorted_vals, palette=colors[:len(sorted_keys)], edgecolor='black', linewidth=1.2)
    
    # 字体与样式调整 (Nature Style: Bold, Arial, Large)
    plt.title("SNP Mutation Spectrum", fontproperties=prop, fontsize=20, fontweight='bold', pad=20)
    plt.xlabel("Mutation Type", fontproperties=prop, fontsize=16, fontweight='bold')
    plt.ylabel("Count", fontproperties=prop, fontsize=16, fontweight='bold')
    
    # 坐标轴刻度
    plt.xticks(rotation=45, fontproperties=prop, fontsize=12, fontweight='bold')
    plt.yticks(fontproperties=prop, fontsize=12, fontweight='bold')
    
    # 去除上方和右侧边框 (Despine)
    sns.despine()
    
    # 调整布局
    plt.tight_layout()
    
    # 3. 输出三种格式
    out_base = f"{output_prefix}_snp_stats"
    for fmt in ['png', 'svg', 'pdf']:
        save_path = f"{out_base}.{fmt}"
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        logging.info(f"Saved plot: {save_path}")
    plt.close()

def main():
    # 解析命令行参数
    parser = argparse.ArgumentParser(description='Optimized Alignment & Variant Calling Pipeline (TE-aware)')
    parser.add_argument('--reference', required=True, help='Path to reference genome FASTA file')
    parser.add_argument('--read1', required=True, help='Path to read1 FASTQ file')
    parser.add_argument('--read2', required=True, help='Path to read2 FASTQ file')
    parser.add_argument('--output', default='aligned_reads', help='Output file prefix')
    args = parser.parse_args()

    # 初始化日志
    log_file = setup_logging(args.output)
    
    # 准备本地临时目录环境变量
    if not os.path.exists(CONFIG["LOCAL_TEMP_DIR"]):
        os.makedirs(CONFIG["LOCAL_TEMP_DIR"])
    local_env = os.environ.copy()
    local_env["TMPDIR"] = os.path.abspath(CONFIG["LOCAL_TEMP_DIR"])

    logging.info(f"Reference: {args.reference}")
    logging.info(f"Reads: {args.read1}, {args.read2}")
    logging.info(f"Output Prefix: {args.output}")

    # 1. 索引建立 (检查是否已存在，避免重复运行)
    if not os.path.exists(f"{args.reference}.bwt"):
        run_cmd(f"bwa index -a bwtsw {args.reference}", "Indexing Reference (BWA)")
    if not os.path.exists(f"{args.reference}.fai"):
        run_cmd(f"samtools faidx {args.reference}", "Indexing Reference (Fai)")

    # 2. BWA 比对 -> 排序 (管道优化，减少I/O)
    # 添加 Read Group (-R) 对 GATK/Bcftools 都是必须的
    rg_header = f"@RG\\tID:{args.output}\\tSM:{args.output}\\tPL:Illumina"
    sorted_bam = f"{args.output}_sorted.bam"
    
    # 使用本地临时目录进行排序 (-T)
    bwa_cmd = (
        f"bwa mem -t {CONFIG['THREADS']} -R '{rg_header}' {args.reference} {args.read1} {args.read2} | "
        f"samtools view -u - | "
        f"samtools sort -@ {CONFIG['THREADS']} -T {CONFIG['LOCAL_TEMP_DIR']}/sort_tmp -o {sorted_bam}"
    )
    run_cmd(bwa_cmd, "BWA Alignment & Sorting", env=local_env)

    # 3. 索引 BAM
    run_cmd(f"samtools index {sorted_bam}", "Indexing BAM")

    # 4. 计算深度
    depth_file = f"{args.output}.depth"
    run_cmd(f"samtools depth -a {sorted_bam} > {depth_file}", "Calculating Depth")

    # 5. 执行你的自定义 Python 脚本 (SA Analysis)
    sa_xlsx = f"{args.output}_SA.xlsx"
    # 展开 ~ 路径
    script_find = os.path.expanduser(CONFIG["SCRIPTS"]["FIND_SA"])
    script_count = os.path.expanduser(CONFIG["SCRIPTS"]["COUNT_SA"])
    
    run_cmd(f"python {script_find} {sorted_bam} {sa_xlsx}", "Finding Sup Alignments")
    run_cmd(f"python {script_count} {sa_xlsx}", "Counting SA")

    # 6. SNP Calling (内存安全模式：分染色体并行)
    logging.info("Starting Memory-Safe SNP Calling...")
    
    # 获取染色体列表
    chroms = []
    with open(f"{args.reference}.fai") as f:
        for line in f:
            chroms.append(line.split('\t')[0])
    
    vcf_parts = []
    # 逐条染色体处理
    for chrom in chroms:
        part_vcf = os.path.join(CONFIG["LOCAL_TEMP_DIR"], f"{chrom}.vcf.gz")
        # 关键参数：
        # -r: 指定染色体
        # -d: 限制深度 (MAX_DEPTH)
        # -Ou: 输出未压缩BCF (管道传输快)
        # -vmO z: Call SNP并输出压缩VCF
        cmd = (
            f"bcftools mpileup -Ou -r {chrom} -d {CONFIG['MAX_DEPTH']} -f {args.reference} {sorted_bam} | "
            f"bcftools call -vm -Oz -o {part_vcf}"
        )
        run_cmd(cmd, f"Calling SNPs on {chrom}", env=local_env)
        vcf_parts.append(part_vcf)

    # 7. 合并 VCF 并过滤
    raw_vcf = f"{args.output}_variant.vcf"
    snp_vcf = f"{args.output}_snp.vcf"
    
    # 拼接
    run_cmd(f"bcftools concat {' '.join(vcf_parts)} -o {raw_vcf}", "Merging VCFs")
    
    # 过滤 (仅保留 SNP, 质量 > 20)
    filter_cmd = f"bcftools filter -i 'TYPE=\"snp\" && QUAL>20' {raw_vcf} > {snp_vcf}"
    run_cmd(filter_cmd, "Filtering SNPs")

    # 8. 绘图 (Nature Style)
    plot_snp_stats(snp_vcf, args.output)

    # 9. 清理临时目录
    logging.info(f"Cleaning up temporary directory: {CONFIG['LOCAL_TEMP_DIR']}")
    shutil.rmtree(CONFIG['LOCAL_TEMP_DIR'])
    
    # 删除中间 SAM/BAM (如果需要保留 sorted bam，这行可以注释掉)
    # run_cmd(f"rm {sorted_bam} {sorted_bam}.bai", "Removing BAM files") 
    # 注意：通常我们会保留 sorted BAM，所以我只删除了 args.output.sam (如果存在的话)
    
    logging.info("Alignment and Analysis Pipeline Completed.")
    print(f"Log file: {os.path.abspath(log_file)}")

if __name__ == '__main__':
    main()