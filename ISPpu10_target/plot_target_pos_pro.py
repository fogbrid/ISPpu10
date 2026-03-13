import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib.colors as mcolors
import os

# ================= 全局配置变量 (Variables) =================
# 1. 文件路径配置
INPUT_CSV = "/home/cbt/pipeline/251/ISPpu10_target/ISPpu10_final_distribution.csv"
OUTPUT_DIR = "/home/cbt/pipeline/251/ISPpu10_target/pos"
FONT_PATH = "/home/cbt/.local/share/fonts/arial.ttf"

# 2. 基因组参数
GENOME_SIZE = 6181873       # 基因组总长度
MAX_PAIR_DIST = 200         # 判定为成对的最大距离 (bp)

# 3. 绘图几何参数
RING_INNER_RADIUS = 1.5     # 环内径
RING_WIDTH = 0.5            # 环宽度
MARKER_MIN_DEGREE = 0.5     # 标记最小角度

# 4. 配色生成参数 (10x10 = 100张图)
# 灰色范围 (0为黑, 1为白): 生成背景色
GRAY_START = 0.85
GRAY_END = 0.95
NUM_GRAYS = 10

# 蓝色范围 (Matplotlib Blues Colormap): 生成线条色
BLUE_START_VAL = 0.5
BLUE_END_VAL = 1.0
NUM_BLUES = 10

# 固定颜色
COLOR_RING_EDGE = 'none'    # 环边框颜色 (设为none以获得更干净的Nature风格)
COLOR_ZERO_LINE = 'red'     # 0点标记线颜色

# 5. 输出格式参数
DPI = 300                   # PNG DPI
LINE_WIDTH_ZERO = 1.5       # 0点线宽
OUTPUT_FORMATS = ['png', 'svg', 'pdf'] # 输出格式列表

# ==========================================================

def load_custom_font(path, size=20):
    """加载自定义字体"""
    try:
        prop = fm.FontProperties(fname=path, size=size, weight='bold')
        return prop
    except Exception as e:
        print(f"警告: 字体加载失败 {e}, 将使用默认字体")
        return None

def get_data_pairs(file_path):
    """读取CSV并计算成对位置，只需计算一次"""
    try:
        df = pd.read_csv(file_path)
    except FileNotFoundError:
        print(f"错误: 找不到文件 {file_path}")
        return []

    df = df.sort_values('Target_Start').reset_index(drop=True)
    pairs = []
    n = len(df)
    
    for i in range(n):
        curr_row = df.iloc[i]
        next_idx = (i + 1) % n
        next_row = df.iloc[next_idx]
        
        if next_idx == 0:
            dist = (GENOME_SIZE - curr_row['Target_End']) + next_row['Target_Start']
            is_wrap = True
        else:
            dist = next_row['Target_Start'] - curr_row['Target_End']
            is_wrap = False
            
        if dist < MAX_PAIR_DIST and curr_row['Target_Strand'] != next_row['Target_Strand']:
            if is_wrap:
                pairs.append((curr_row['Target_Start'], GENOME_SIZE))
                pairs.append((0, next_row['Target_End']))
            else:
                pairs.append((curr_row['Target_Start'], next_row['Target_End']))
    return pairs

def generate_color_palettes():
    """生成灰色和蓝色的梯度列表"""
    # 生成灰色梯度 (Hex)
    # 使用灰度值直接生成Hex，保持色调纯净
    gray_vals = np.linspace(GRAY_START, GRAY_END, NUM_GRAYS)
    grays = [mcolors.to_hex((g, g, g)) for g in gray_vals]
    
    # 生成蓝色梯度 (从Matplotlib Blues colormap提取)
    cmap_blue = plt.get_cmap('Blues')
    blue_vals = np.linspace(BLUE_START_VAL, BLUE_END_VAL, NUM_BLUES)
    blues = [mcolors.to_hex(cmap_blue(b)) for b in blue_vals]
    
    return grays, blues

def batch_plot(pairs, gray_palette, blue_palette):
    """批量绘图循环"""
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)
        print(f"创建输出目录: {OUTPUT_DIR}")

    # 预计算角度，避免循环内重复计算
    min_radian_width = np.deg2rad(MARKER_MIN_DEGREE)
    plot_data = []
    for start_bp, end_bp in pairs:
        if end_bp < start_bp: continue
        center_bp = (start_bp + end_bp) / 2
        length_bp = end_bp - start_bp
        theta = 2 * np.pi * (center_bp / GENOME_SIZE)
        width_radian = 2 * np.pi * (length_bp / GENOME_SIZE)
        final_width = max(width_radian, min_radian_width)
        plot_data.append((theta, final_width))

    total_plots = len(gray_palette) * len(blue_palette)
    count = 0

    print(f"开始生成 {total_plots} 组配色方案...")

    for g_idx, fill_color in enumerate(gray_palette):
        for b_idx, marker_color in enumerate(blue_palette):
            count += 1
            
            # --- 绘图核心 ---
            fig = plt.figure(figsize=(10, 10))
            ax = fig.add_subplot(111, projection='polar')
            ax.set_theta_zero_location('N')
            ax.set_theta_direction(-1)
            ax.set_axis_off() # Nature风格：去除多余坐标轴

            # 1. 绘制背景环
            ax.bar(0, RING_WIDTH, width=2*np.pi, bottom=RING_INNER_RADIUS,
                   color=fill_color, edgecolor=COLOR_RING_EDGE, 
                   linewidth=0, align='center')

            # 2. 绘制Marker (向量化操作优化性能困难，保持循环即可)
            # 为了速度，这里不使用循环add_patch，而是使用bar一次性传入列表(如果数据量非常大建议优化，此处保留逻辑)
            # 实际上matplotlib bar可以接受数组，这里为了逻辑清晰沿用循环，但为了性能我们在外层计算好了数据
            thetas = [x[0] for x in plot_data]
            widths = [x[1] for x in plot_data]
            
            # 批量绘制所有Marker以提高速度
            ax.bar(thetas, RING_WIDTH, width=widths, bottom=RING_INNER_RADIUS,
                   color=marker_color, edgecolor=None, align='center')

            # # 3. 绘制0点线
            # ax.plot([0, 0], [RING_INNER_RADIUS, RING_INNER_RADIUS + RING_WIDTH], 
            #         color=COLOR_ZERO_LINE, linewidth=LINE_WIDTH_ZERO, zorder=10)

            # --- 保存 ---
            # 命名规则: G{索引}_B{索引}.png
            file_base = f"Ring_Gray{g_idx}_Blue{b_idx}"
            full_base = os.path.join(OUTPUT_DIR, file_base)
            
            # 保存三种格式
            for fmt in OUTPUT_FORMATS:
                plt.savefig(f"{full_base}.{fmt}", dpi=DPI, bbox_inches='tight', transparent=True)
            
            plt.close(fig) # 必须关闭，否则内存溢出
            
            if count % 10 == 0:
                print(f"进度: {count}/{total_plots}")

if __name__ == "__main__":
    # 1. 准备字体 (虽未画字，但按需求加载)
    custom_font = load_custom_font(FONT_PATH)
    
    # 2. 计算数据
    pair_data = get_data_pairs(INPUT_CSV)
    
    if pair_data:
        print(f"数据加载完毕，共 {len(pair_data)} 个成对位点。")
        
        # 3. 生成颜色
        grays, blues = generate_color_palettes()
        
        # 4. 执行批量绘图
        batch_plot(pair_data, grays, blues)
        
        print(f"所有图片已保存至: {OUTPUT_DIR}")
    else:
        print("未发现有效数据，程序终止。")