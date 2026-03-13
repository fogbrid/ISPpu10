import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def draw_genome_ring(file_path, output_prefix="/home/cbt/pipeline/251/ISPpu10_target/genome_ring_with_zero"):
    # ================= 配置参数 (可在此处调节) =================
    GENOME_SIZE = 6181873       # 基因组总长度
    MAX_PAIR_DIST = 200         # 判定为成对的最大距离 (bp)
    
    # 绘图视觉参数
    RING_INNER_RADIUS = 1.5     # 环的内径 (控制环的大小)
    RING_WIDTH = 0.4            # 环的宽度 (即“调节环形宽度”)
    MARKER_MIN_DEGREE = 0.5     # 标记的最小视觉角度 (即“长度可调”)
    
    # 颜色设置
    COLOR_RING_FILL = '#B9DBF4' # 环内部颜色
    COLOR_RING_EDGE = '#8AA3B7' # 环框线颜色
    COLOR_MARKER = "#000000"    # 标记颜色
    COLOR_ZERO_LINE = 'red'     # 0点标记线颜色
    
    DPI = 300                   # PNG清晰度
    # ========================================================

    # 1. 读取并预处理数据
    try:
        df = pd.read_csv(file_path)
    except FileNotFoundError:
        print(f"错误: 找不到文件 {file_path}")
        return

    # 按起始位置排序
    df = df.sort_values('Target_Start').reset_index(drop=True)
    
    pairs = [] # 存储符合条件的位置区间 [(start, end), ...]
    n = len(df)

    print("正在统计反向成对位置...")
    for i in range(n):
        curr_row = df.iloc[i]
        
        # 获取下一个motif (处理环形基因组的首尾相接)
        next_idx = (i + 1) % n
        next_row = df.iloc[next_idx]
        
        # 计算间距
        if next_idx == 0: # 跨越基因组终点和起点
            dist = (GENOME_SIZE - curr_row['Target_End']) + next_row['Target_Start']
            is_wrap = True
        else:
            dist = next_row['Target_Start'] - curr_row['Target_End']
            is_wrap = False
            
        # 判断条件: 距离 < 200 且 链方向相反 (+/- 或 -/+)
        if dist < MAX_PAIR_DIST and curr_row['Target_Strand'] != next_row['Target_Strand']:
            # 记录位置：从当前motif起点 到 下一个motif终点
            if is_wrap:
                # 跨越原点，拆分为两段
                pairs.append((curr_row['Target_Start'], GENOME_SIZE))
                pairs.append((0, next_row['Target_End']))
            else:
                pairs.append((curr_row['Target_Start'], next_row['Target_End']))

    print(f"共找到 {len(pairs)} 个成对区域。")

    # 2. 绘图初始化
    fig = plt.figure(figsize=(10, 10))
    ax = fig.add_subplot(111, projection='polar')

    # 设置极坐标系的0度方向和旋转方向
    # 0 在正上方 (N), 顺时针旋转 (-1)
    ax.set_theta_zero_location('N') 
    ax.set_theta_direction(-1)

    # 3. 绘制基因组背景环
    ax.bar(0, RING_WIDTH, width=2*np.pi, bottom=RING_INNER_RADIUS,
           color=COLOR_RING_FILL, edgecolor=COLOR_RING_EDGE, 
           linewidth=1.0, align='center')

    # 4. 绘制成对位置标记
    min_radian_width = np.deg2rad(MARKER_MIN_DEGREE)

    for start_bp, end_bp in pairs:
        if end_bp < start_bp: continue
             
        center_bp = (start_bp + end_bp) / 2
        length_bp = end_bp - start_bp
        
        # 映射到角度
        theta = 2 * np.pi * (center_bp / GENOME_SIZE)
        width_radian = 2 * np.pi * (length_bp / GENOME_SIZE)
        
        # 应用最小视觉宽度
        final_width = max(width_radian, min_radian_width)
        
        # 绘制
        ax.bar(theta, RING_WIDTH, width=final_width, bottom=RING_INNER_RADIUS,
               color=COLOR_MARKER, edgecolor=None, align='center')

    # 5. 绘制 0点 标记线 (新功能)
    # 在角度0处画一条红线，覆盖环的内外径
    # 可以通过稍微调整y值的范围让线稍微突出一点，这里设为刚好覆盖环宽
    ax.plot([0, 0], [RING_INNER_RADIUS, RING_INNER_RADIUS + RING_WIDTH], 
            color=COLOR_ZERO_LINE, linewidth=2, zorder=10)

    # 6. 去除多余的坐标轴和标签
    ax.set_axis_off()
    
    # 7. 保存图片
    png_file = f"{output_prefix}.png"
    svg_file = f"{output_prefix}.svg"
    
    plt.savefig(png_file, dpi=DPI, bbox_inches='tight', transparent=True)
    plt.savefig(svg_file, bbox_inches='tight', transparent=True)
    
    print(f"图片已保存: {png_file}, {svg_file}")
    # plt.show()

if __name__ == "__main__":
    csv_file = "/home/cbt/pipeline/251/ISPpu10_target/ISPpu10_final_distribution.csv" 
    draw_genome_ring(csv_file)