#!/bin/bash

# =====================================================================
# [1] 全局软件与环境配置 (请确保在 conda work 环境下运行)
# =====================================================================
BWA="/home/cbt/tools/miniconda/envs/work/bin/bwa"
SAMTOOLS="/home/cbt/tools/miniconda/envs/work/bin/samtools"

# 输出主目录
BASE_OUT_DIR="/home/cbt/pipeline/266/OT_ISPpu10/batch_results_v6.4"

# -----------------------------------------------------------------
# 【核心参数调优】
# -----------------------------------------------------------------
THREADS=16              # 全局运行线程数
MIN_MAPQ=20             # BWA最低比对质量

ANCHOR_LEN=20           # 提取供体边缘序列作为锚点的长度 (bp)
ERR_RATE=0.1            # 锚点匹配的容错率
MIN_LEN=30              # 切除 Donor 后保留的宿主序列最小长度
WT_OVERLAP=28           # 排雷专属：未重组质粒过滤阈值
ANCHOR_OVERLAP=15       # 提取专属：切除锚点过滤阈值

mkdir -p "$BASE_OUT_DIR"
echo "========================================================"
echo "🚀 启动转座子绝对定量 Pipeline (V6.4 专属基因组版)"
echo "核心逻辑: 一对一专属参考基因组 + Strand-Awareness 正反链识别"
echo "========================================================"

# =====================================================================
# [2] 批量样本配置表 (🌟 注意：第二列已改为每个样本的专属 HOST_REF)
# 格式: [样本名] [专属宿主FASTA] [质粒目录] [Donor] [Target] [FQ目录] [FQ1] [FQ2]
# =====================================================================
CONFIG_DATA=$(cat <<EOF
RD1 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ RD1.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD1/ RD1_raw_1.fq.gz RD1_raw_2.fq.gz
RD2 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ RD2.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD2/ RD2_raw_1.fq.gz RD2_raw_2.fq.gz
RD3 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ RD3.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD3/ RD3_raw_1.fq.gz RD3_raw_2.fq.gz
RD10 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ RD10.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD10/ RD10_raw_1.fq.gz RD10_raw_2.fq.gz
T14 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ WT_donor.fa T14.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T14/ T14_raw_1.fq.gz T14_raw_2.fq.gz
T14-In /home/cbt/pipeline/266/OT_ISPpu10/TOP10-T14-In.fa /mnt/j/NXM/5_9/ WT_donor.fa T14-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T14-In/ T14-In_raw_1.fq.gz T14-In_raw_2.fq.gz
T16 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ WT_donor.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T16/ T16_raw_1.fq.gz T16_raw_2.fq.gz
T16-In /home/cbt/pipeline/266/OT_ISPpu10/TOP10-T16-In.fa /mnt/j/NXM/5_9/ WT_donor.fa T16-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T16-In/ T16-In_raw_1.fq.gz T16-In_raw_2.fq.gz
T22 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ WT_donor.fa T22.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T22/ T22_raw_1.fq.gz T22_raw_2.fq.gz
T22-In /home/cbt/pipeline/266/OT_ISPpu10/TOP10-22-In.fa /mnt/j/NXM/5_9/ WT_donor.fa T22-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T22-In/ T22-In_raw_1.fq.gz T22-In_raw_2.fq.gz
T24 /home/cbt/pipeline/266/OT_ISPpu10/TOP10.fa /mnt/j/NXM/5_9/ WT_donor.fa T24.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T24/ T24_raw_1.fq.gz T24_raw_2.fq.gz
T24-In /home/cbt/pipeline/266/OT_ISPpu10/TOP10-T24-In.fa /mnt/j/NXM/5_9/ WT_donor.fa T24-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T24-In/ T24-In_raw_1.fq.gz T24-In_raw_2.fq.gz
EOF
)

# =====================================================================
# [3] 核心嵌套循环
# =====================================================================
# 🌟 注意这里增加了 HOST_REF 变量的读取
while read -r SAMPLE HOST_REF REF_DIR DONOR_FILE TARGET_FILE FQ_DIR FQ1_FILE FQ2_FILE; do
    if [[ -z "$SAMPLE" || "$SAMPLE" == *"#"* ]]; then continue; fi

    DONOR_FA="${REF_DIR}${DONOR_FILE}"
    TARGET_FA="${REF_DIR}${TARGET_FILE}"
    FQ1="${FQ_DIR}${FQ1_FILE}"
    FQ2="${FQ_DIR}${FQ2_FILE}"

    DONOR_NAME=$(basename "$DONOR_FA" .fa)
    TARGET_NAME=$(basename "$TARGET_FA" .fa)
    PREFIX="${SAMPLE}_${TARGET_NAME}_${DONOR_NAME}"
    SAMPLE_DIR="${BASE_OUT_DIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_DIR"
    
    # 动态检查该样本的文件完整性，包括它专属的参考基因组
    if [[ ! -f "$HOST_REF" ]]; then
        echo -e "\n❌ 严重警告: 找不到样本 [$SAMPLE] 的专属参考基因组 [$HOST_REF]，跳过！"
        continue
    fi
    if [[ ! -f "$DONOR_FA" || ! -f "$FQ1" || ! -f "$FQ2" ]]; then
        echo -e "\n❌ 警告: 样本 $SAMPLE 输入文件缺失，跳过！"
        continue
    fi

    # 1. 最终表格跳过检测 
    FINAL_TSV="$SAMPLE_DIR/${PREFIX}_Quantified_Events.tsv"
    if [[ -f "$FINAL_TSV" ]]; then
        echo -e "\n⏭️ 样本: [$SAMPLE] 终极 TSV 表格已存在，跳过！"
        continue
    fi

    echo -e "\n========================================================"
    echo "▶ 正在处理样本: [$SAMPLE]"
    echo "  专属参考基因组: $(basename "$HOST_REF")"
    echo "========================================================"

    # 动态为该样本的专属基因组建立索引 (如果还没建过的话)
    if [[ ! -f "${HOST_REF}.bwt" ]]; then
        echo ">>> 正在为 ${SAMPLE} 的专属参考基因组建立 BWA 索引..."
        $BWA index "$HOST_REF"
    fi

    # 文件路径定义
    LEFT_HOST_FQ="$SAMPLE_DIR/${PREFIX}_Left_Host_Only.fq.gz"
    RIGHT_HOST_FQ="$SAMPLE_DIR/${PREFIX}_Right_Host_Only.fq.gz"
    LEFT_BAM="$SAMPLE_DIR/${PREFIX}_Left_Mapped.bam"
    RIGHT_BAM="$SAMPLE_DIR/${PREFIX}_Right_Mapped.bam"
    TOTAL_READS_FILE="$SAMPLE_DIR/${PREFIX}_Total_Reads.txt"

    # -----------------------------------------------------------------
    # 🌟 级联跳过逻辑 (BAM存在秒跳Cutadapt)
    # -----------------------------------------------------------------
    if [[ -f "$LEFT_BAM" && -f "$RIGHT_BAM" ]]; then
        echo ">>> 🎯 BAM 比对文件已存在！直接跳过 Cutadapt 和 BWA 步骤..."
    else
        # --- 步骤 A: Cutadapt 提取 ---
        if [[ -f "$LEFT_HOST_FQ" && -f "$RIGHT_HOST_FQ" ]]; then
            echo ">>> [1/2] 纯净宿主 FQ 已存在，跳过 Cutadapt 提取步骤..."
        else
            echo ">>> [1/2] 提取锚点并剥离质粒序列 (Cutadapt)..."
            ANCHORS=$(python3 -c "
import sys
def parse_fasta(file_path):
    seqs, cur_id = {}, None
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith('>'): cur_id = line[1:]; seqs[cur_id] = ''
            elif cur_id: seqs[cur_id] += line
    return seqs
d_seqs = parse_fasta('$DONOR_FA')
ld, rd, dr = d_seqs.get('LD_150', '').upper(), d_seqs.get('RD_150', '').upper(), d_seqs.get('DR', '').upper()
if not ld or not rd or not dr:
    print('ERROR')
else:
    print(f'{dr + rd[:$ANCHOR_LEN]},{ld[-$ANCHOR_LEN:] + dr},{ld[-15:] + dr + rd[:15]}')
")
            if [[ "$ANCHORS" == "ERROR" ]]; then echo "❌ Donor 解析失败"; continue; fi
            ANCHOR_L=$(echo $ANCHORS | cut -d',' -f1)
            ANCHOR_R=$(echo $ANCHORS | cut -d',' -f2)
            UNRECOMBINED=$(echo $ANCHORS | cut -d',' -f3)

            zcat "$FQ1" "$FQ2" 2>/dev/null | cutadapt -j $THREADS -O $WT_OVERLAP -b "$UNRECOMBINED" --discard-trimmed --rc - 2>/dev/null | cutadapt -j $THREADS -e $ERR_RATE -O $ANCHOR_OVERLAP -a "$ANCHOR_L" --discard-untrimmed --rc -m $MIN_LEN -o "$LEFT_HOST_FQ" - > "$SAMPLE_DIR/${PREFIX}_cutadapt_left.log"
            zcat "$FQ1" "$FQ2" 2>/dev/null | cutadapt -j $THREADS -O $WT_OVERLAP -b "$UNRECOMBINED" --discard-trimmed --rc - 2>/dev/null | cutadapt -j $THREADS -e $ERR_RATE -O $ANCHOR_OVERLAP -g "$ANCHOR_R" --discard-untrimmed --rc -m $MIN_LEN -o "$RIGHT_HOST_FQ" - > "$SAMPLE_DIR/${PREFIX}_cutadapt_right.log"
        fi

        # --- 步骤 B: BWA 比对 (使用动态专属基因组) ---
        echo ">>> [2/2] 执行 BWA MEM 专属基因组精确定位..."
        $BWA mem -t $THREADS "$HOST_REF" "$LEFT_HOST_FQ" 2>/dev/null | $SAMTOOLS view -@ $THREADS -bS -F 2308 -q $MIN_MAPQ - | $SAMTOOLS sort -@ $THREADS -o "$LEFT_BAM"
        $SAMTOOLS index "$LEFT_BAM"
        
        $BWA mem -t $THREADS "$HOST_REF" "$RIGHT_HOST_FQ" 2>/dev/null | $SAMTOOLS view -@ $THREADS -bS -F 2308 -q $MIN_MAPQ - | $SAMTOOLS sort -@ $THREADS -o "$RIGHT_BAM"
        $SAMTOOLS index "$RIGHT_BAM"
    fi

    # -----------------------------------------------------------------
    # 步骤 C：获取总测序量 (带缓存秒读)
    # -----------------------------------------------------------------
    if [[ -f "$TOTAL_READS_FILE" ]]; then
        TOTAL_READS=$(cat "$TOTAL_READS_FILE")
    else
        echo "    - ⏳ 正在统计原始测序量..."
        TOTAL_READS=$(zcat "$FQ1" | wc -l | awk '{print $1/4}')
        echo "$TOTAL_READS" > "$TOTAL_READS_FILE"
    fi

    # -----------------------------------------------------------------
    # 步骤 D：🔥 V6.4 核心 - Strand-Aware 断点深度提取与匹配
    # -----------------------------------------------------------------
    echo ">>> [终极步] 执行 Strand-Aware 断点深度提取与匹配..."
    
    PY_SCRIPT="$SAMPLE_DIR/simple_caller.py"
    
    cat << 'EOF' > "$PY_SCRIPT"
import sys
import collections
import pysam

def get_depths(bam_path, bam_type):
    coords_depth = collections.defaultdict(int)
    try:
        bam = pysam.AlignmentFile(bam_path, 'rb')
    except Exception as e:
        print(f"    ❌ 无法读取 BAM: {bam_path}")
        return coords_depth
        
    for read in bam:
        if read.is_unmapped or read.mapping_quality < 20: 
            continue
            
        chrom = read.reference_name
        
        # 🌟 根据正反链动态翻转悬崖坐标！
        if bam_type == 'Left':
            if not read.is_reverse:
                pos = read.reference_end
            else:
                pos = read.reference_start
                
        elif bam_type == 'Right':
            if not read.is_reverse:
                pos = read.reference_start
            else:
                pos = read.reference_end
            
        if pos is not None:
            coords_depth[(chrom, pos)] += 1
            
    bam.close()
    return coords_depth

def match_events(left_bam, right_bam, total_reads, out_tsv):
    print(f"    - 智能统计 Right BAM 断点深度 (Strand-Aware)...")
    right_depths = get_depths(right_bam, bam_type='Right')
    
    print(f"    - 智能统计 Left BAM 断点深度 (Strand-Aware)...")
    left_depths = get_depths(left_bam, bam_type='Left')
    
    events = []
    
    print(f"    - 正在匹配左右事件 (窗口: ±5bp)...")
    for (chrom, r_pos), r_depth in right_depths.items():
        if r_depth < 3: 
            continue 
        
        best_l_pos = None
        best_l_depth = 0
        
        for offset in range(-5, 6):
            l_pos = r_pos + offset
            if (chrom, l_pos) in left_depths:
                l_depth = left_depths[(chrom, l_pos)]
                if l_depth > best_l_depth:
                    best_l_depth = l_depth
                    best_l_pos = l_pos
                    
        if best_l_pos is not None:
            mean_depth = (r_depth + best_l_depth) / 2
            rpm = (mean_depth / total_reads) * 1000000
            gap = r_pos - best_l_pos 
            
            events.append({
                'Chrom': chrom,
                'Right_BAM_Pos': r_pos,
                'Left_BAM_Pos': best_l_pos,
                'Gap(bp)': gap,
                'Right_Depth': r_depth,
                'Left_Depth': best_l_depth,
                'Mean_Depth': mean_depth,
                'RPM': round(rpm, 2)
            })
            del left_depths[(chrom, best_l_pos)]
            
    events.sort(key=lambda x: x['RPM'], reverse=True)
    
    try:
        with open(out_tsv, 'w') as f:
            f.write("Chrom\tRight_BAM_Pos\tLeft_BAM_Pos\tGap(bp)\tRight_Depth\tLeft_Depth\tMean_Depth\tRPM\n")
            for e in events:
                f.write(f"{e['Chrom']}\t{e['Right_BAM_Pos']}\t{e['Left_BAM_Pos']}\t{e['Gap(bp)']}\t{e['Right_Depth']}\t{e['Left_Depth']}\t{e['Mean_Depth']}\t{e['RPM']}\n")
        print(f"    ✔ 成功量化 {len(events)} 个绝对精准插入事件！")
    except Exception as e:
        print(f"    ❌ 写入 TSV 失败: {e}")

if __name__ == "__main__":
    left_bam = sys.argv[1]
    right_bam = sys.argv[2]
    total_reads = float(sys.argv[3])
    out_tsv = sys.argv[4]
    match_events(left_bam, right_bam, total_reads, out_tsv)
EOF

    python3 "$PY_SCRIPT" "$LEFT_BAM" "$RIGHT_BAM" "$TOTAL_READS" "$FINAL_TSV"

    echo "✔ 样本 [$SAMPLE] 绝对定量完成！"

done <<< "$CONFIG_DATA"

echo "========================================================"
echo "🎉 V6.4 所有流程运行完毕！这套数据将毫无瑕疵！"
echo "========================================================"