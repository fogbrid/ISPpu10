#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import pandas as pd
import RNA
import multiprocessing

# ==========================================
# 1. 变量与参数配置区 (Variables)
# ==========================================
INPUT_EXCEL = "/home/cbt/pipeline/262/IS110/IS110_info.xlsx"
OUTPUT_DIR = "/home/cbt/pipeline/262/IS110/results"

# 热力学判定与容错参数
MIN_STEM_LEN = 4      # 茎部至少需要的配对碱基数
MIN_LOOP_LEN = 4      # 环的最小长度
MAX_LOOP_LEN = 6      # 环的最大长度
MAX_TOLERANCE = 1     # 关键参数：允许的Stem内部最大非配对数（即允许1个碱基的bulge或mismatch）
TEMPERATURE = 37.0    # 预测温度
N_CORES = 24          # HPC 节点申请的核心数 (bsub -n 24)

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ==========================================
# 2. 核心算法与序列提取逻辑
# ==========================================

def extract_hairpin_features(ss, seq, min_stem, min_loop, max_loop, tolerance):
    """
    解析二级结构点括号图，基于容错逻辑提取 Left Stem, Loop, Right Stem 序列。
    """
    if not ss or '(' not in ss:
        return False, "", "", ""

    # 1. 定位所有可能的 Loop 核心：由指定长度的 '.' 组成，且两侧被括号包裹
    pattern = re.compile(r'\((?P<loop>\.{' + str(min_loop) + r',' + str(max_loop) + r'})\)')
    
    for match in pattern.finditer(ss):
        loop_start = match.start('loop')
        loop_end = match.end('loop')
        
        # 2. 向左延伸寻找左臂 (Left Stem)
        left_pairs = 0
        left_mismatch = 0
        idx_l = loop_start - 1
        left_bound = idx_l  # 记录左臂的最左侧有效边界
        
        while idx_l >= 0 and left_mismatch <= tolerance:
            if ss[idx_l] == '(':
                left_pairs += 1
                left_bound = idx_l  # 只有遇到配对碱基才更新有效边界，避免把外部的 '.' 算入 Stem
            elif ss[idx_l] == '.':
                left_mismatch += 1
            else: # 遇到 ')' 意味着碰到了其他结构分支，停止延伸
                break
            idx_l -= 1
            
        # 3. 向右延伸寻找右臂 (Right Stem)
        right_pairs = 0
        right_mismatch = 0
        idx_r = loop_end
        right_bound = idx_r  # 记录右臂的最右侧有效边界
        
        while idx_r < len(ss) and right_mismatch <= tolerance:
            if ss[idx_r] == ')':
                right_pairs += 1
                right_bound = idx_r # 同理，遇到 ')' 才更新边界
            elif ss[idx_r] == '.':
                right_mismatch += 1
            else: # 遇到 '(' 停止延伸
                break
            idx_r += 1
            
        # 4. 判定与序列切片提取
        if left_pairs >= min_stem and right_pairs >= min_stem:
            # 根据找到的边界，在原始序列中切片
            left_stem_seq = seq[left_bound : loop_start]
            loop_seq = seq[loop_start : loop_end]
            right_stem_seq = seq[loop_end : right_bound + 1]
            
            return True, left_stem_seq, loop_seq, right_stem_seq
            
    return False, "", "", ""

def predict_and_extract(seq):
    """封装单条序列的预测与提取流程，便于多进程调用"""
    if pd.isna(seq) or len(str(seq)) < (MIN_STEM_LEN * 2 + MIN_LOOP_LEN):
        return (False, "None", 0.0, "", "", "")
    
    seq_str = str(seq).upper().replace('T', 'U') # RNA折叠需转为U
    md = RNA.md()
    md.temperature = TEMPERATURE
    
    fc = RNA.fold_compound(seq_str, md)
    (ss, mfe) = fc.mfe()
    
    # 提取特征
    found, l_stem, loop, r_stem = extract_hairpin_features(ss, seq_str, MIN_STEM_LEN, MIN_LOOP_LEN, MAX_LOOP_LEN, MAX_TOLERANCE)
    
    if found:
        return (True, ss, mfe, l_stem, loop, r_stem)
    else:
        return (False, ss, mfe, "", "", "")

# ==========================================
# 3. 并行计算与数据导出
# ==========================================

def main():
    print("Reading data...")
    df = pd.read_excel(INPUT_EXCEL)

    # 开启多进程池榨干计算节点性能
    with multiprocessing.Pool(processes=N_CORES) as pool:
        for side in ['LF', 'RF']:
            print(f"Running highly parallel thermodynamic prediction for {side} region...")
            
            # 使用 multiprocessing 映射任务
            results = pool.map(predict_and_extract, df[side].tolist())
            
            # 将结果解包到 DataFrame 的新列中
            df[f'{side}_Has_Hairpin'] = [r[0] for r in results]
            df[f'{side}_SS']          = [r[1] for r in results]
            df[f'{side}_MFE']         = [r[2] for r in results]
            df[f'{side}_Left_Stem']   = [r[3] for r in results]
            df[f'{side}_Loop']        = [r[4] for r in results]
            df[f'{side}_Right_Stem']  = [r[5] for r in results]

    output_csv = os.path.join(OUTPUT_DIR, "Hairpin_Features_Results.csv")
    df.to_csv(output_csv, index=False)
    print(f"Prediction done! Results saved to {output_csv}")

if __name__ == '__main__':
    main()