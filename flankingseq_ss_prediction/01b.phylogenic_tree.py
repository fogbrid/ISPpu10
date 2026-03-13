#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import math
import pandas as pd
from ete3 import Tree, TreeStyle, NodeStyle, TextFace, RectFace

# 🚑【防崩溃补丁】适配HPC及WSL无头环境
os.environ['QT_QPA_PLATFORM'] = 'offscreen'

# ================= 1. 全局变量与路径配置 =================

# --- 📁 输入输出文件 ---
NWK_FILE = "/home/cbt/pipeline/251/analysis/IS110_family.nwk"
# 使用上一步最新生成的独立结果文件
CSV_LF = "/home/cbt/pipeline/262/IS110/results/LF_with_hairpin.csv"
CSV_RF = "/home/cbt/pipeline/262/IS110/results/RF_with_hairpin.csv"
OUT_DIR  = "/home/cbt/pipeline/262/IS110/results/plots/"

# 如果输出目录不存在则创建
os.makedirs(OUT_DIR, exist_ok=True)

# --- 🎨 视觉与排版参数 ---
ZOOM_FACTOR = 6.0           # 缩放因子
RING_THICKNESS = 100        # 环外标记色块的厚度 (高度)
TARGET_RADIUS_PIXELS = 1000 # 目标半径像素
LINE_WIDTH = 5              # 树枝线条宽度

# --- 🔠 字体参数 ---
FONT_NAME = "Arial"
FONT_SIZE = 75              # 统一采用大字号
FONT_BOLD = True            # 字体加粗

# --- 🌈 Nature风格配色 (色系可调，与上一步脚本保持一致) ---
COLOR_LF = "#E64B35"  # NPG红 (用于LF)
COLOR_RF = "#4DBBD5"  # NPG蓝 (用于RF)

# ================= 2. 数据处理 =================

def load_hairpin_names(csv_path):
    """
    读取CSV文件，提取第一列（通常为序列Name或ID）作为集合返回
    由于新文件里只包含True的数据，所以只要名字在里面，就说明有发夹结构
    """
    if not os.path.exists(csv_path):
        print(f"⚠️ 警告: 找不到文件 {csv_path}")
        return set()
    
    df = pd.read_csv(csv_path)
    if df.empty:
        return set()
        
    id_col = df.columns[0]
    return set(df[id_col].astype(str))

print("正在读取含有Hairpin特征的数据...")
lf_has_hairpin_set = load_hairpin_names(CSV_LF)
rf_has_hairpin_set = load_hairpin_names(CSV_RF)

print(f"统计: LF检测到发夹结构 {len(lf_has_hairpin_set)} 个, RF检测到发夹结构 {len(rf_has_hairpin_set)} 个")

# ================= 3. 绘图主程序 =================

def render_hairpin_tree(tree_type):
    """
    根据给定的类型 ('LF' 或 'RF') 渲染进化树
    """
    is_lf = (tree_type == 'LF')
    
    # 动态分配当前树的参数
    target_set = lf_has_hairpin_set if is_lf else rf_has_hairpin_set
    mark_color = COLOR_LF if is_lf else COLOR_RF
    title_str  = f"IS110 {tree_type} Hairpin Structure Presence"
    
    # 读取进化树
    t = Tree(NWK_FILE)
    t.ladderize()

    # --- 布局与缩放计算 ---
    farthest, max_dist = t.get_farthest_node()
    optimal_scale = (TARGET_RADIUS_PIXELS / max_dist) * ZOOM_FACTOR
    
    effective_radius = max_dist * optimal_scale
    circumference = 2 * math.pi * effective_radius
    num_leaves = len(t)
    block_width = (circumference / num_leaves) * 1.05
    
    # --- 树枝样式设置 ---
    nstyle = NodeStyle()
    nstyle["size"] = 0
    nstyle["vt_line_width"] = LINE_WIDTH
    nstyle["hz_line_width"] = LINE_WIDTH
    for n in t.traverse():
        n.set_style(nstyle)

    # --- 遍历叶节点并添加标记 ---
    for leaf in t.iter_leaves():
        # 1. 添加名字
        name = TextFace(f"{leaf.name}", fsize=int(FONT_SIZE), ftype=FONT_NAME, bold=FONT_BOLD)
        name.margin_right = 30
        name.margin_left = 10
        leaf.add_face(name, column=0, position="aligned")
        
        # 2. 判断并添加色块标记 (名字如果在集合中，说明有发夹)
        if leaf.name in target_set:
            rect = RectFace(width=block_width, height=RING_THICKNESS, 
                            fgcolor=None, bgcolor=mark_color)
            rect.margin_left = 25
            leaf.add_face(rect, column=1, position="aligned")

    # --- 构建图例与样式 ---
    ts = TreeStyle()
    
    # 标题
    title = TextFace(title_str, fsize=int(FONT_SIZE*1.2), ftype=FONT_NAME, bold=FONT_BOLD)
    title.margin_bottom = 40
    ts.legend.add_face(title, column=0)
    
    # 图例色块
    leg_rect = RectFace(width=150, height=80, bgcolor=mark_color, fgcolor="black")
    leg_rect.margin_right = 15
    ts.legend.add_face(leg_rect, column=0) 
            
    # 图例文字
    legend_text = TextFace(f"   Has {tree_type} Stem-Loop", fsize=int(FONT_SIZE), ftype=FONT_NAME, bold=FONT_BOLD)
    legend_text.margin_left = 30
    ts.legend.add_face(legend_text, column=1)

    # --- 全局渲染设置 ---
    ts.mode = "c"
    ts.arc_start = -180
    ts.arc_span = 360
    ts.show_leaf_name = False
    ts.scale = optimal_scale 
    
    ts.margin_top = 80
    ts.margin_bottom = 80
    ts.margin_left = 80
    ts.margin_right = 80
    ts.legend_position = 3 
    
    # --- 三种格式导出 ---
    out_prefix = os.path.join(OUT_DIR, f"IS110_{tree_type}_Hairpin_Tree_basepair")
    
    print(f"[{tree_type}] 正在渲染 {tree_type} 进化树...")
    # PNG (高DPI)
    t.render(f"{out_prefix}.png", tree_style=ts, w=int(TARGET_RADIUS_PIXELS*5.0), units="px", dpi=300)
    # PDF
    t.render(f"{out_prefix}.pdf", tree_style=ts, w=int(TARGET_RADIUS_PIXELS*5.0), units="px")
    # SVG
    t.render(f"{out_prefix}.svg", tree_style=ts, w=int(TARGET_RADIUS_PIXELS*5.0), units="px")
    
    print(f"✅ {tree_type} 渲染完成！已生成 PNG, PDF, SVG 至 {OUT_DIR}")

if __name__ == "__main__":
    try:
        # 分别渲染 LF 和 RF 的进化树
        render_hairpin_tree('LF')
        print("-" * 40)
        render_hairpin_tree('RF')
    except Exception as e:
        print(f"❌ 运行错误: {e}")