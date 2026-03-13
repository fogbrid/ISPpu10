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
CSV_LF = "/home/cbt/pipeline/262/IS110/results/LF_with_hairpin.csv"
CSV_RF = "/home/cbt/pipeline/262/IS110/results/RF_with_hairpin.csv"
OUT_DIR  = "/home/cbt/pipeline/262/IS110/results/plots/"

os.makedirs(OUT_DIR, exist_ok=True)

# --- 🎨 视觉与排版参数 (全部变量化，随心调整) ---
ZOOM_FACTOR = 6.0           # 整体缩放因子
TARGET_RADIUS_PIXELS = 1000 # 树的目标半径基准像素

# 【核心调整变量】
LINE_WIDTH = 30              # 树枝线条的粗细 (默认调粗至8)
RING_DISTANCE = 50           # 环的半径控制 (控制扇形环距离树叶末端的空白距离)
RING_THICKNESS = 80        # 扇形环的厚度 (径向的高度)
RING_GAP_RATIO = 3       # 扇形块之间的宽度比例 (1.05保证无缝拼合成一个圆环)

# --- 🔠 字体参数 ---
# 严格按照需求采用指定绝对路径字体
FONT_FILE = "/home/cbt/.local/share/fonts/arial.ttf"
FONT_SIZE = 75              # 图例统一大字号
FONT_BOLD = True            # 字体加粗

# --- 🌈 Nature风格配色 (色系可调) ---
COLOR_HIT = "#E64B35"       # NPG红 (有hit，含发夹结构)
COLOR_NOHIT = "#CCCCCC"     # 高级灰 (无hit，无发夹结构)

# ================= 2. 数据处理 =================

def load_hairpin_names(csv_path):
    """
    读取CSV文件，提取第一列作为有Hit的集合。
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
    根据给定的类型 ('LF' 或 'RF') 渲染带有闭合外环的进化树
    """
    is_lf = (tree_type == 'LF')
    
    target_set = lf_has_hairpin_set if is_lf else rf_has_hairpin_set
    title_str  = ""
    
    # 读取进化树
    t = Tree(NWK_FILE)
    t.ladderize()

    # --- 布局与缩放计算 ---
    farthest, max_dist = t.get_farthest_node()
    optimal_scale = (TARGET_RADIUS_PIXELS / max_dist) * ZOOM_FACTOR
    
    effective_radius = max_dist * optimal_scale
    circumference = 2 * math.pi * effective_radius
    num_leaves = len(t)
    
    # 计算每个扇形块的宽度，使其刚好拼合成为一个圆环
    block_width = (circumference / num_leaves) * RING_GAP_RATIO
    
    # --- 树枝样式设置 (控制线宽) ---
    nstyle = NodeStyle()
    nstyle["size"] = 0
    nstyle["vt_line_width"] = LINE_WIDTH
    nstyle["hz_line_width"] = LINE_WIDTH
    for n in t.traverse():
        n.set_style(nstyle)

    # --- 遍历叶节点并添加环状色块 (不显示名字) ---
    for leaf in t.iter_leaves():
        
        # 判断当前转座子是否有 hit，分配对应颜色
        if leaf.name in target_set:
            current_color = COLOR_HIT
        else:
            current_color = COLOR_NOHIT
            
        # 生成对应的扇形色块
        rect = RectFace(width=block_width, height=RING_THICKNESS, 
                        fgcolor=None, bgcolor=current_color)
        
        # 控制扇形环的半径 (通过设置与叶节点的距离实现)
        rect.margin_left = RING_DISTANCE 
        
        # 将色块对齐添加到外围，形成完整的圈
        leaf.add_face(rect, column=0, position="aligned")

    # --- 构建图例与样式 ---
    ts = TreeStyle()
    
    # # 标题
    # title = TextFace(title_str, fsize=int(FONT_SIZE*1.2), ftype=FONT_FILE, bold=FONT_BOLD)
    # title.margin_bottom = 40
    # ts.legend.add_face(title, column=0)
    
    # # 图例：Hit (红色)
    # leg_hit = RectFace(width=150, height=80, bgcolor=COLOR_HIT, fgcolor="black")
    # leg_hit.margin_right = 15
    # ts.legend.add_face(leg_hit, column=0) 
    
    # text_hit = TextFace("  Has Stem-Loop (Hit)", fsize=int(FONT_SIZE), ftype=FONT_FILE, bold=FONT_BOLD)
    # text_hit.margin_bottom = 20
    # text_hit.margin_left = 30
    # ts.legend.add_face(text_hit, column=1)

    # # 图例：No Hit (灰色)
    # leg_nohit = RectFace(width=150, height=80, bgcolor=COLOR_NOHIT, fgcolor="black")
    # leg_nohit.margin_right = 15
    # ts.legend.add_face(leg_nohit, column=0) 
    
    # text_nohit = TextFace("  No Stem-Loop", fsize=int(FONT_SIZE), ftype=FONT_FILE, bold=FONT_BOLD)
    # text_nohit.margin_left = 30
    # ts.legend.add_face(text_nohit, column=1)

    # --- 全局渲染设置 ---
    ts.mode = "c"
    ts.arc_start = -180
    ts.arc_span = 360
    ts.show_leaf_name = False  # 彻底关闭系统默认的叶节点名字显示
    ts.scale = optimal_scale 
    
    ts.margin_top = 80
    ts.margin_bottom = 80
    ts.margin_left = 80
    ts.margin_right = 80
    ts.legend_position = 3 
    
    # --- 三种格式导出 (高DPI PNG, PDF, SVG) ---
    out_prefix = os.path.join(OUT_DIR, f"IS110_{tree_type}_Hairpin_Tree_Ring")
    
    print(f"[{tree_type}] 正在渲染 {tree_type} 进化树...")
    
    # 宽度的计算根据目标半径动态映射
    render_width = int(TARGET_RADIUS_PIXELS * 5.0)
    
    # PNG (高DPI 300)
    t.render(f"{out_prefix}.png", tree_style=ts, w=render_width, units="px", dpi=300)
    # PDF
    t.render(f"{out_prefix}.pdf", tree_style=ts, w=render_width, units="px")
    # SVG
    t.render(f"{out_prefix}.svg", tree_style=ts, w=render_width, units="px")
    
    print(f"✅ {tree_type} 渲染完成！已生成 PNG, PDF, SVG 至 {OUT_DIR}")

if __name__ == "__main__":
    try:
        render_hairpin_tree('LF')
        print("-" * 40)
        render_hairpin_tree('RF')
    except Exception as e:
        print(f"❌ 运行错误: {e}")