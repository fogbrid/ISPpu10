import cv2
import numpy as np
from skimage.feature import peak_local_max
from skimage.segmentation import watershed
from scipy import ndimage
import matplotlib.pyplot as plt
import os
import csv 
import math  # 【新增】用于计算鼠标点击位置与标记点的距离

# ==========================================
# 1. 核心目录配置
# ==========================================
BASE_DIR = '/home/cbt/pipeline/266/colony_test'

# ==========================================
# 2. 全局参数配置区
# ==========================================
HOUGH_MIN_DIST = 500       
HOUGH_PARAM1 = 50          
HOUGH_PARAM2 = 30          
PLATE_MIN_RADIUS = 200     
PLATE_MARGIN = 20          

TOPHAT_KERNEL_SIZE = 25    
COLONY_MIN_INTENSITY = 12  
PEAK_MIN_DISTANCE = 3      

MAX_COLONY_AREA = 800      
MIN_COLONY_AREA = 20       
MIN_CIRCULARITY = 0.5      

# ==========================================
# 3. 核心处理函数
# ==========================================
def process_plate(image_path, output_dir):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    filename = os.path.basename(image_path)
    print(f"\n[{filename}] 开始处理...")
    
    img = cv2.imread(image_path)
    if img is None:
        print(f"  [错误] 无法加载图片: {image_path}，跳过。")
        return

    original_img = img.copy()

    step3_cache_path = os.path.join(output_dir, 'step3_tophat_blurred.jpg')
    circle_cache_path = os.path.join(output_dir, 'circle_params.txt')

    if os.path.exists(step3_cache_path) and os.path.exists(circle_cache_path):
        print("  -> 检测到 step3 缓存与平板参数，跳过前置计算...")
        tophat_blurred = cv2.imread(step3_cache_path, cv2.IMREAD_GRAYSCALE)
        with open(circle_cache_path, 'r') as f:
            cX, cY, cR = map(int, f.read().split(','))
    else:
        print("  -> 未检测到完整缓存，开始执行全流程...")
        gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
        gray_blurred = cv2.medianBlur(gray, 5)

        circles = cv2.HoughCircles(gray_blurred, cv2.HOUGH_GRADIENT, dp=1, minDist=HOUGH_MIN_DIST,
                                   param1=HOUGH_PARAM1, param2=HOUGH_PARAM2, 
                                   minRadius=PLATE_MIN_RADIUS, maxRadius=0)

        if circles is None:
            print(f"  [错误] 未检测到培养皿，跳过。")
            return

        circles = np.round(circles[0, :]).astype("int")
        (cX, cY, cR) = circles[0]

        with open(circle_cache_path, 'w') as f:
            f.write(f"{cX},{cY},{cR}")

        plate_mask = np.zeros_like(gray)
        cv2.circle(plate_mask, (cX, cY), max(1, cR - PLATE_MARGIN), 255, -1)

        kernel_tophat = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (TOPHAT_KERNEL_SIZE, TOPHAT_KERNEL_SIZE))
        tophat = cv2.morphologyEx(gray, cv2.MORPH_TOPHAT, kernel_tophat)

        tophat_clean = cv2.bitwise_and(tophat, tophat, mask=plate_mask)
        tophat_blurred = cv2.GaussianBlur(tophat_clean, (3, 3), 0)
        cv2.imwrite(step3_cache_path, tophat_blurred)

    _, thresh = cv2.threshold(tophat_blurred, COLONY_MIN_INTENSITY, 255, cv2.THRESH_BINARY)
    thresh_closed = ndimage.binary_fill_holes(thresh).astype(np.uint8) * 255
    cv2.imwrite(os.path.join(output_dir, 'step3.1_thresh_closed.jpg'), thresh_closed)

    filtered_thresh = np.zeros_like(thresh_closed)
    contours, _ = cv2.findContours(thresh_closed, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)

    for cnt in contours:
        area = cv2.contourArea(cnt)
        if area > MAX_COLONY_AREA or area < MIN_COLONY_AREA: continue
        perimeter = cv2.arcLength(cnt, True)
        if perimeter > 0:
            circularity = 4 * np.pi * (area / (perimeter * perimeter))
            if circularity < MIN_CIRCULARITY: continue 
        cv2.drawContours(filtered_thresh, [cnt], -1, 255, -1)

    cv2.imwrite(os.path.join(output_dir, 'step3.5_filtered_thresh.jpg'), filtered_thresh)

    D = ndimage.distance_transform_edt(filtered_thresh)
    coordinates = peak_local_max(D, min_distance=PEAK_MIN_DISTANCE, labels=filtered_thresh)

    # ==========================================
    # 步骤四：动态增删交互逻辑 (Human-in-the-loop)
    # ==========================================
    # 使用两个列表分别存储机器和人工的像素坐标 (x, y)
    auto_points = []
    manual_points = []
    viz_base = original_img.copy() # 干净的底图，用于重绘

    if len(coordinates) > 0:
        local_max = np.zeros_like(D, dtype=bool)
        local_max[tuple(coordinates.T)] = True
        markers = ndimage.label(local_max, structure=np.ones((3, 3)))[0]
        labels = watershed(-D, markers, mask=filtered_thresh) 
        
        print(f"  [机器] 自动提取到 {len(np.unique(labels)) - 1} 个有效菌落。")
        for label in np.unique(labels):
            if label == 0: continue
            y_idx, x_idx = np.where(labels == label)
            if len(y_idx) == 0: continue
            fX, fY = int(np.mean(x_idx)), int(np.mean(y_idx))
            auto_points.append((fX, fY))

    # 声明全局图像变量，供回调函数实时更新
    current_viz = viz_base.copy()

    # 封装重绘函数
    def redraw_image():
        nonlocal current_viz
        current_viz = viz_base.copy()
        # 画机器点：橘色 (0, 165, 255)
        for pt in auto_points:
            cv2.drawMarker(current_viz, pt, (0, 165, 255), markerType=cv2.MARKER_CROSS, markerSize=6, thickness=1)
        # 画人工点：红色 (0, 0, 255)
        for pt in manual_points:
            cv2.drawMarker(current_viz, pt, (0, 0, 255), markerType=cv2.MARKER_CROSS, markerSize=8, thickness=2)
        cv2.imshow(window_name, current_viz)

    # 鼠标交互回调函数
    def mouse_click(event, x, y, flags, param):
        if event == cv2.EVENT_LBUTTONDOWN:
            # 左键：增加人工点
            manual_points.append((x, y))
            redraw_image()
            
        elif event == cv2.EVENT_RBUTTONDOWN:
            # 右键：删除点击位置附近 15 像素内的点
            delete_radius = 15
            # 先检查人工点列表
            for pt in manual_points:
                if math.dist((x, y), pt) <= delete_radius:
                    manual_points.remove(pt)
                    redraw_image()
                    return # 删掉一个就返回，避免重叠点一次删多个
            # 再检查机器点列表 (如果觉得机器标错了，可以直接右键删掉机器的点)
            for pt in auto_points:
                if math.dist((x, y), pt) <= delete_radius:
                    auto_points.remove(pt)
                    redraw_image()
                    return

    print(f"  >>> 请在弹出的窗口中进行复核：")
    print(f"  >>> 【鼠标左键】：添加漏掉的菌落 (红色标记)")
    print(f"  >>> 【鼠标右键】：删除点错或多余的菌落")
    print(f"  >>> 完成后，按【q】键或【Esc】键保存并退出...")

    window_name = f"QA: {filename} (Left:Add, Right:Delete, 'q':Finish)"
    cv2.namedWindow(window_name, cv2.WINDOW_NORMAL)
    cv2.resizeWindow(window_name, 1000, 1000) 
    cv2.setMouseCallback(window_name, mouse_click)

    # 首次绘制并进入等待循环
    redraw_image()
    while True:
        key = cv2.waitKey(1) & 0xFF
        if key == ord('q') or key == 27:
            break
    cv2.destroyAllWindows()

    # ==========================================
    # 步骤五：数据合并与导出
    # ==========================================
    print(f"  [复核结果] 机器点剩余: {len(auto_points)}, 人工点: {len(manual_points)}")
    # 保存带有你最终修改的图像
    cv2.imwrite(os.path.join(output_dir, 'final_detection.jpg'), current_viz)

    csv_data_rows = []
    colony_id = 1
    
    # 将像素坐标统一转换为相对坐标并存入 CSV 待写列表
    def process_points_to_csv(points_list, source_label):
        nonlocal colony_id
        coords_relative = []
        for (px, py) in points_list:
            relX, relY = (px - cX) / cR, (py - cY) / cR 
            coords_relative.append((relX, relY))
            csv_data_rows.append([colony_id, px, py, round(relX, 4), round(relY, 4), source_label])
            colony_id += 1
        return coords_relative

    coords_auto_rel = process_points_to_csv(auto_points, 'Auto')
    coords_manual_rel = process_points_to_csv(manual_points, 'Manual')

    csv_file_path = os.path.join(output_dir, 'colony_coordinates.csv')
    with open(csv_file_path, mode='w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['Colony_ID', 'Absolute_X_pixel', 'Absolute_Y_pixel', 'Relative_X', 'Relative_Y', 'Source'])
        writer.writerows(csv_data_rows)

    # 绘制最终示意图
    fig, ax = plt.subplots(figsize=(8, 8))
    ax.add_artist(plt.Circle((0, 0), 1.0, color='black', fill=False, linewidth=2, linestyle='--'))
    ax.plot(0, 0, 'kx', markersize=8) 

    if coords_auto_rel:
        x_auto, y_auto = zip(*coords_auto_rel)
        ax.scatter(x_auto, y_auto, color='orange', s=30, alpha=0.8, label=f'Auto ({len(coords_auto_rel)})')
        
    if coords_manual_rel:
        x_man, y_man = zip(*coords_manual_rel)
        ax.scatter(x_man, y_man, color='red', marker='*', s=80, alpha=0.9, label=f'Manual ({len(coords_manual_rel)})')

    ax.set_xlim(-1.1, 1.1)
    ax.set_ylim(1.1, -1.1) 
    ax.set_aspect('equal', adjustable='box') 
    total_count = len(coords_auto_rel) + len(coords_manual_rel)
    plt.title(f"Colony Distribution (Total: {total_count})")
    plt.xlabel("Relative X")
    plt.ylabel("Relative Y")
    plt.grid(True, linestyle=':', alpha=0.5)
    plt.legend()

    plt.savefig(os.path.join(output_dir, 'colony_schematic.png'), dpi=300)
    plt.close(fig) 
    print(f"  [{filename}] 最终数据已保存！")

# ==========================================
# 4. 批量执行逻辑
# ==========================================
if __name__ == "__main__":
    print("="*50)
    print(" 开始交互式批量分析 (Group 1 - 4)")
    print("="*50)

    for i in range(1, 5):
        img_path = os.path.join(BASE_DIR, f'group{i}.jpg')
        out_dir = os.path.join(BASE_DIR, f'group{i}_analysis_output')
        process_plate(img_path, out_dir)

    print("\n" + "="*50)
    print(" 所有任务批量处理完毕！")
    print("="*50)