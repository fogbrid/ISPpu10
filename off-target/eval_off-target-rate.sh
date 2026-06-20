#!/bin/bash

# =====================================================================
# [1] 全局软件与环境配置
# =====================================================================
BWA="/home/cbt/tools/miniconda/envs/work/bin/bwa"
SAMTOOLS="/home/cbt/tools/miniconda/envs/work/bin/samtools"
BASE_OUT_DIR="/home/cbt/pipeline/265/efficiency_reprogram/batch_results_V8"

# 核心判定参数 (全局生效)
MIN_S=15         
MIN_M=20         
DR_POS=151       
TOLERANCE=10     
THREADS=8

mkdir -p "$BASE_OUT_DIR"
echo "========================================================"
echo "🚀 启动大规模批量脱靶分析 Pipeline (支持断点续传版)"
echo "输出总目录: $BASE_OUT_DIR"
echo "========================================================"

# =====================================================================
# [2] 批量样本配置表
# 格式: 样本名 参考目录 Donor文件 Target文件 FQ目录 FQ1 FQ2
# =====================================================================
CONFIG_DATA=$(cat <<EOF
RD1 /mnt/j/NXM/5_9/ RD1.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD1/ RD1_raw_1.fq.gz RD1_raw_2.fq.gz
RD2 /mnt/j/NXM/5_9/ RD2.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD2/ RD2_raw_1.fq.gz RD2_raw_2.fq.gz
RD3 /mnt/j/NXM/5_9/ RD3.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD3/ RD3_raw_1.fq.gz RD3_raw_2.fq.gz
RD10 /mnt/j/NXM/5_9/ RD10.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/RD10/ RD10_raw_1.fq.gz RD10_raw_2.fq.gz
T14 /mnt/j/NXM/5_9/ WT_donor.fa T14.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T14/ T14_raw_1.fq.gz T14_raw_2.fq.gz
T14-In /mnt/j/NXM/5_9/ WT_donor.fa T14-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T14-In/ T14-In_raw_1.fq.gz T14-In_raw_2.fq.gz
T16 /mnt/j/NXM/5_9/ WT_donor.fa T16.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T16/ T16_raw_1.fq.gz T16_raw_2.fq.gz
T16-In /mnt/j/NXM/5_9/ WT_donor.fa T16-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T16-In/ T16-In_raw_1.fq.gz T16-In_raw_2.fq.gz
T22 /mnt/j/NXM/5_9/ WT_donor.fa T22.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T22/ T22_raw_1.fq.gz T22_raw_2.fq.gz
T22-In /mnt/j/NXM/5_9/ WT_donor.fa T22-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T22-In/ T22-In_raw_1.fq.gz T22-In_raw_2.fq.gz
T24 /mnt/j/NXM/5_9/ WT_donor.fa T24.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T24/ T24_raw_1.fq.gz T24_raw_2.fq.gz
T24-In /mnt/j/NXM/5_9/ WT_donor.fa T24-In.fa /mnt/j/NXM/20260427_XiaMenDaXueLingchenZu-CBT_1/00.mergeRawFq/T24-In/ T24-In_raw_1.fq.gz T24-In_raw_2.fq.gz
EOF
)

# =====================================================================
# [3] 核心嵌套循环 (解析配置并逐个运行)
# =====================================================================
while read -r SAMPLE REF_DIR DONOR_FILE TARGET_FILE FQ_DIR FQ1_FILE FQ2_FILE; do
    if [[ -z "$SAMPLE" || "$SAMPLE" == *"#"* ]]; then
        continue
    fi

    # 动态拼接完整路径
    TARGET_FA="${REF_DIR}${TARGET_FILE}"
    DONOR_FA="${REF_DIR}${DONOR_FILE}"
    FQ1="${FQ_DIR}${FQ1_FILE}"
    FQ2="${FQ_DIR}${FQ2_FILE}"

    # 目录及前缀设置
    TARGET_NAME=$(basename "$TARGET_FA" .fa)
    DONOR_NAME=$(basename "$DONOR_FA" .fa)
    PREFIX="${SAMPLE}_${TARGET_NAME}_${DONOR_NAME}"
    SAMPLE_DIR="${BASE_OUT_DIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_DIR"
    
    REPORT_FILE="${SAMPLE_DIR}/${PREFIX}_summary_report.txt"

    # =====================================================================
    # 🚧 核心新增：断点续传/跳过逻辑 🚧
    # =====================================================================
    # 检查报告文件是否存在，并且是否包含最终成功的标志 "分析完成"
    if grep -q "分析完成" "$REPORT_FILE" 2>/dev/null; then
        echo -e "\n========================================================"
        echo "⏭️ 样本: [$SAMPLE] 之前已成功完成，跳过运行！"
        echo "========================================================"
        continue
    fi

    echo -e "\n========================================================"
    echo "▶ 正在处理样本: [$SAMPLE]"
    echo "========================================================"

    # 如果存在残缺的报告文件（上次跑到一半断了），清空它重新开始
    > "$REPORT_FILE"

    if [[ ! -f "$TARGET_FA" || ! -f "$DONOR_FA" || ! -f "$FQ1" || ! -f "$FQ2" ]]; then
        echo "❌ 警告: 样本 $SAMPLE 存在缺失的输入文件，跳过该样本！"
        continue
    fi

    # 中间与输出文件路径定义
    REF_DD="$SAMPLE_DIR/${PREFIX}_DD_ref.fa"
    REF_TD="$SAMPLE_DIR/${PREFIX}_TD_ref.fa"
    REF_DT="$SAMPLE_DIR/${PREFIX}_DT_ref.fa"

    LEFT_FQ="$SAMPLE_DIR/${PREFIX}_left_clipped_temp.fq"
    RIGHT_FQ="$SAMPLE_DIR/${PREFIX}_right_clipped_temp.fq"

    LEFT_ON_FQ="$SAMPLE_DIR/${PREFIX}_left_on_target_TD.fq"
    LEFT_OFF_FQ="$SAMPLE_DIR/${PREFIX}_left_off_target_GD.fq"
    RIGHT_ON_FQ="$SAMPLE_DIR/${PREFIX}_right_on_target_DT.fq"
    RIGHT_OFF_FQ="$SAMPLE_DIR/${PREFIX}_right_off_target_DG.fq"

    LEFT_ON_MOTIFS="$SAMPLE_DIR/${PREFIX}_TD_10bp_Target_motifs.txt"
    LEFT_OFF_MOTIFS="$SAMPLE_DIR/${PREFIX}_GD_10bp_Genome_motifs.txt"
    RIGHT_ON_MOTIFS="$SAMPLE_DIR/${PREFIX}_DT_10bp_Target_motifs.txt"
    RIGHT_OFF_MOTIFS="$SAMPLE_DIR/${PREFIX}_DG_10bp_Genome_motifs.txt"

    # -----------------------------------------------------------------
    # 【核心计算模块】
    # -----------------------------------------------------------------
    
    echo ">>> [1/4] 生成参考序列..."
    python3 -c "
import os
def parse_fasta(file_path):
    seqs, cur_id = {}, None
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith('>'): cur_id = line[1:]; seqs[cur_id] = ''
            elif cur_id: seqs[cur_id] += line
    return seqs

t_seqs = parse_fasta('$TARGET_FA')
d_seqs = parse_fasta('$DONOR_FA')

lt, rt = t_seqs.get('LT_150', '').upper(), t_seqs.get('RT_150', '').upper()
ld, rd = d_seqs.get('LD_150', '').upper(), d_seqs.get('RD_150', '').upper()
dr = d_seqs.get('DR', '').upper()

with open('$REF_TD', 'w') as f: f.write('>TD\n' + lt + dr + rd + '\n')
with open('$REF_DT', 'w') as f: f.write('>DT\n' + ld + dr + rt + '\n')
with open('$REF_DD', 'w') as f: f.write('>DD_ref\n' + ld + dr + rd + '\n')
"
    $BWA index $REF_DD 2>/dev/null
    $BWA index $REF_TD 2>/dev/null
    $BWA index $REF_DT 2>/dev/null

    echo ">>> [2/4] 第一轮：比对 Donor 提取整合事件..."
    $BWA mem -K 10000000 -t $THREADS $REF_DD $FQ1 $FQ2 2>/dev/null | \
    python3 -c "
import sys, re

left_fq = open('$LEFT_FQ', 'w')
right_fq = open('$RIGHT_FQ', 'w')
seen_left, seen_right = set(), set()

for line in sys.stdin:
    if line.startswith('@'): continue
    fields = line.split('\t')
    
    qname, flag, pos, mapq, cigar, seq, qual = fields[0], int(fields[1]), int(fields[3]), int(fields[4]), fields[5], fields[9], fields[10]
    if cigar == '*' or flag & 4 or flag & 256 or flag & 2048 or mapq < 10: continue
    
    ls = int(m.group(1)) if (m := re.search(r'^(\d+)S', cigar)) else 0
    rs = int(m.group(1)) if (m := re.search(r'(\d+)S$', cigar)) else 0
    rc = sum(int(m) for m in re.findall(r'(\d+)[MDN=X]', cigar))
    
    if rc < $MIN_M: continue
    
    if ls >= $MIN_S and rs < $MIN_S:
        if abs(pos - $DR_POS) <= $TOLERANCE:
            if qname not in seen_left:
                motif = seq[max(0, ls-10):ls]
                fq_str = f'@{qname}|M:{motif}\n{seq}\n+\n{qual}\n'
                left_fq.write(fq_str); seen_left.add(qname)
                
    elif rs >= $MIN_S and ls < $MIN_S:
        if abs(pos + rc - $DR_POS) <= $TOLERANCE:
            if qname not in seen_right:
                motif = seq[len(seq)-rs : min(len(seq), len(seq)-rs+10)]
                fq_str = f'@{qname}|M:{motif}\n{seq}\n+\n{qual}\n'
                right_fq.write(fq_str); seen_right.add(qname)

left_fq.close(); right_fq.close()
"

    echo ">>> [3/4] 第二轮：左侧脱靶分类..."
    LEFT_STATS=$($BWA mem -t $THREADS $REF_TD $LEFT_FQ 2>/dev/null | \
    python3 -c "
import sys, re
from collections import Counter
on, off = 0, 0
f_on, f_off = open('$LEFT_ON_FQ', 'w'), open('$LEFT_OFF_FQ', 'w')
motifs_on, motifs_off = Counter(), Counter()

for line in sys.stdin:
    if line.startswith('@'): continue
    fields = line.split('\t')
    qname_raw, flag, mapq, cigar, seq, qual = fields[0], int(fields[1]), int(fields[4]), fields[5], fields[9], fields[10]
    
    motif = qname_raw.split('|M:')[-1] if '|M:' in qname_raw else 'UNKNOWN'
    clean_qname = qname_raw.split('|M:')[0]
    fq_str = f'@{clean_qname}\n{seq}\n+\n{qual}\n'
    
    if cigar == '*' or flag & 4 or flag & 256 or flag & 2048 or mapq < 10:
        off += 1; f_off.write(fq_str); motifs_off[motif] += 1; continue
        
    ls = int(m.group(1)) if (m := re.search(r'^(\d+)S', cigar)) else 0
    rs = int(m.group(1)) if (m := re.search(r'(\d+)S$', cigar)) else 0
    if max(ls, rs) < $MIN_S:
        on += 1; f_on.write(fq_str); motifs_on[motif] += 1
    else:
        off += 1; f_off.write(fq_str); motifs_off[motif] += 1

f_on.close(); f_off.close()

with open('$LEFT_ON_MOTIFS', 'w') as f:
    f.write('Target_10bp\tCount\n')
    for k, v in motifs_on.most_common(): f.write(f'{k}\t{v}\n')
with open('$LEFT_OFF_MOTIFS', 'w') as f:
    f.write('Genome_10bp\tCount\n')
    for k, v in motifs_off.most_common(): f.write(f'{k}\t{v}\n')
print(f'{on} {off}')
")
    TD_COUNT=$(echo $LEFT_STATS | cut -d' ' -f1)
    GD_COUNT=$(echo $LEFT_STATS | cut -d' ' -f2)

    echo ">>> [4/4] 第二轮：右侧脱靶分类..."
    RIGHT_STATS=$($BWA mem -t $THREADS $REF_DT $RIGHT_FQ 2>/dev/null | \
    python3 -c "
import sys, re
from collections import Counter
on, off = 0, 0
f_on, f_off = open('$RIGHT_ON_FQ', 'w'), open('$RIGHT_OFF_FQ', 'w')
motifs_on, motifs_off = Counter(), Counter()

for line in sys.stdin:
    if line.startswith('@'): continue
    fields = line.split('\t')
    qname_raw, flag, mapq, cigar, seq, qual = fields[0], int(fields[1]), int(fields[4]), fields[5], fields[9], fields[10]
    
    motif = qname_raw.split('|M:')[-1] if '|M:' in qname_raw else 'UNKNOWN'
    clean_qname = qname_raw.split('|M:')[0]
    fq_str = f'@{clean_qname}\n{seq}\n+\n{qual}\n'
    
    if cigar == '*' or flag & 4 or flag & 256 or flag & 2048 or mapq < 10:
        off += 1; f_off.write(fq_str); motifs_off[motif] += 1; continue
        
    ls = int(m.group(1)) if (m := re.search(r'^(\d+)S', cigar)) else 0
    rs = int(m.group(1)) if (m := re.search(r'(\d+)S$', cigar)) else 0
    if max(ls, rs) < $MIN_S:
        on += 1; f_on.write(fq_str); motifs_on[motif] += 1
    else:
        off += 1; f_off.write(fq_str); motifs_off[motif] += 1

f_on.close(); f_off.close()

with open('$RIGHT_ON_MOTIFS', 'w') as f:
    f.write('Target_10bp\tCount\n')
    for k, v in motifs_on.most_common(): f.write(f'{k}\t{v}\n')
with open('$RIGHT_OFF_MOTIFS', 'w') as f:
    f.write('Genome_10bp\tCount\n')
    for k, v in motifs_off.most_common(): f.write(f'{k}\t{v}\n')
print(f'{on} {off}')
")
    DT_COUNT=$(echo $RIGHT_STATS | cut -d' ' -f1)
    DG_COUNT=$(echo $RIGHT_STATS | cut -d' ' -f2)

    rm -f "$LEFT_FQ" "$RIGHT_FQ"

    # 3.5 写入专属报告
    {
        echo "========================================================"
        echo "🎯 基因组整合及脱靶报告 | 样本: $SAMPLE"
        echo "分析日期: $(date)"
        echo "========================================================"
        echo ""
        echo "【左侧整合 (Genome-Donor, GD) 分析】"
        echo "  - 精准靶向 (TD) Read 数 : $TD_COUNT"
        if [ "$TD_COUNT" -gt 0 ]; then
            echo "    >> 左侧中靶保真度 Top3 [紧贴 CT 左侧的 10bp Target]:"
            head -n 4 "$LEFT_ON_MOTIFS" | awk 'NR>1 {print "       - "$1" (频次: "$2")"}'
        fi
        echo "  - 基因组脱靶 (GD) Read 数 : $GD_COUNT"
        if [ $((TD_COUNT + GD_COUNT)) -gt 0 ]; then
            L_RATE=$(awk "BEGIN {printf \"%.2f\", ($GD_COUNT / ($TD_COUNT + $GD_COUNT)) * 100}")
            echo "    >> 左侧脱靶率: ${L_RATE}%"
            echo "    >> 左侧脱靶特征指纹 Top3 [紧贴 CT 左侧的 10bp Genome]:"
            head -n 4 "$LEFT_OFF_MOTIFS" | awk 'NR>1 {print "       - "$1" (频次: "$2")"}'
        fi
        
        echo "--------------------------------------------------------"
        
        echo "【右侧整合 (Donor-Genome, DG) 分析】"
        echo "  - 精准靶向 (DT) Read 数 : $DT_COUNT"
        if [ "$DT_COUNT" -gt 0 ]; then
            echo "    >> 右侧中靶保真度 Top3 [紧贴 CT 右侧的 10bp Target]:"
            head -n 4 "$RIGHT_ON_MOTIFS" | awk 'NR>1 {print "       - "$1" (频次: "$2")"}'
        fi
        echo "  - 基因组脱靶 (DG) Read 数 : $DG_COUNT"
        if [ $((DT_COUNT + DG_COUNT)) -gt 0 ]; then
            R_RATE=$(awk "BEGIN {printf \"%.2f\", ($DG_COUNT / ($DT_COUNT + $DG_COUNT)) * 100}")
            echo "    >> 右侧脱靶率: ${R_RATE}%"
            echo "    >> 右侧脱靶特征指纹 Top3 [紧贴 CT 右侧的 10bp Genome]:"
            head -n 4 "$RIGHT_OFF_MOTIFS" | awk 'NR>1 {print "       - "$1" (频次: "$2")"}'
        fi
        echo "========================================================"
        # 🚧 极度重要：最后这一句作为断点续传的成功验证标志，绝不能删改 🚧
        echo "分析完成！"
    } >> "$REPORT_FILE"

    echo "✔ 样本 [$SAMPLE] 分析完成！报告已生成。"

done <<< "$CONFIG_DATA"

echo "========================================================"
echo "🎉 所有样本批量处理完毕！"
echo "请前往 $BASE_OUT_DIR 查看结果。"
echo "========================================================"