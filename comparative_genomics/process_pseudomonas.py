"""
环境要求：python;bedtools;MUMmer;blast 
cbt在WSL2的{work}conda环境下使用

输入：1.包含多个同一类型的fna基因组的文件夹路径（pseudomonas数据库中根据种名分。GTDB数据库需要先用mmseqs2）
     2.寻找的target_IS
输出：每个基因组生成一个filtered_{prefix}_hits.fasata,里面包含所有与target_IS类似的IS的插入事件的前20bp+插入序列+后20bp

处理流程：
1.找到分好类的同一种菌的文件夹中文件大小最小的那一个作为ref-genome
2....

"""

import os
import subprocess
import re

def find_smallest_fna(folder):
    # 获取文件夹内所有的 .fna 文件及其大小。找到分好类的同一种菌的文件夹中文件大小最小的那一个作为ref-genome
    fna_files = [f for f in os.listdir(folder) if f.endswith('.fna')]
    
    if not fna_files:
        raise ValueError("指定文件夹内没有找到 .fna 文件")
    
    # 获取最小的 fna 文件
    smallest_fna = None
    smallest_size = float('inf')
    
    for fna in fna_files:
        file_path = os.path.join(folder, fna)
        file_size = os.path.getsize(file_path)
        
        if file_size < smallest_size:
            smallest_size = file_size
            smallest_fna = file_path
    
    return smallest_fna

def run_nucmer(ref_genome, query_genome, prefix):
    # 运行 nucmer 比对  比较当前基因组和ref-genome生成delta文件
    nucmer_cmd = f"nucmer -p {prefix} {ref_genome} {query_genome}"
    print(f"Running nucmer with command: {nucmer_cmd}")
    subprocess.run(nucmer_cmd, shell=True, check=True)


def run_show_diff(prefix):
    # 使用 shell=True 来处理重定向 只生成query的插入事件，这里实际上还可以处理ref-genome相对于query的插入show-diff -r pseudotest.delta >ref.txt
    #但是我们选择的ref-genome是最小的一个，理论上是插入最少的
    show_diff_cmd = f"show-diff -q {prefix}.delta > {prefix}.txt"
    print(f"Running show-diff with command: {show_diff_cmd}")
    subprocess.run(show_diff_cmd, shell=True, check=True)


def run_awk_filter(prefix):
    # 运行 awk 过滤比对结果  筛选出插入大小从1000-3000的
    awk_filter_cmd = f"awk '$5 >= 1000 && $5 <= 3000' {prefix}.txt > filtered_{prefix}.txt"
    print(f"Running awk filter with command: {awk_filter_cmd}")
    subprocess.run(awk_filter_cmd, shell=True, check=True)


def run_awk_bed(prefix):
    # 运行 awk 将插入片段的txt文件转换为 bed 格式
    awk_bed_cmd = f"awk '{{print $1\"\\t\"$3-1\"\\t\"$4}}' filtered_{prefix}.txt > filtered_{prefix}.bed"
    print(f"Running awk bed conversion with command: {awk_bed_cmd}")
    subprocess.run(awk_bed_cmd, shell=True, check=True)

def run_bedtools_getfasta(prefix):
    #此功能用于根据筛选出来的插入，从原始的fasta文件中找出插入边界的前后20bp
    # 先检查 filtered_{prefix}.bed 是否为空
    bed_file = f"filtered_{prefix}.bed"
    if os.stat(bed_file).st_size == 0:
        print(f"Warning: {bed_file} is empty. Skipping further processing.")
        return False  # 文件为空，跳过后续处理
    
    # 读取 fna 文件并存储每个序列的名字和序列本身
    fasta_file = f"{prefix}.fna"
    sequences = {}
    current_seq_name = None
    current_seq = []
    
    # 正则表达式用来从序列头中提取序列ID
    seq_name_pattern = re.compile(r"^[^|>]*\|([^|]+)")  # 提取第一个|和|之间的部分

    with open(fasta_file, 'r') as f:
        for line in f:
            if line.startswith(">"):
                # 提取序列名部分，去掉所有后面的描述
                match = seq_name_pattern.match(line.strip())
                if match:
                    current_seq_name = match.group(1)  # 提取序列 ID
                else:
                    current_seq_name = line[1:].split()[0]  # 若没有匹配则用空格分隔后的第一个部分作为序列 ID
                current_seq = []
            else:
                current_seq.append(line.strip())
        
            if current_seq_name:
                sequences[current_seq_name] = ''.join(current_seq)
    
    # 创建一个新的临时 bed 文件来存储处理过的区域
    temp_bed_file = f"processed_{prefix}.bed"
    with open(bed_file, 'r') as bed_in, open(temp_bed_file, 'w') as bed_out:
        for line in bed_in:
            columns = line.strip().split('\t')
            bed_seq_name, start, end = columns[0], int(columns[1]), int(columns[2])

            # 在 fasta 文件中寻找完整的序列名
            matching_seq_name = None
            for seq_name in sequences:
                if seq_name.startswith(bed_seq_name):  # 检查是否前缀匹配
                    matching_seq_name = seq_name
                    break

            # 如果找到了匹配的序列
            if matching_seq_name:
                sequence = sequences[matching_seq_name]
                sequence_length = len(sequence)

                # 判断该区域是否可以添加前后 20bp
                if start >= 20 and end + 20 <= sequence_length:
                    # 更新bed文件为扩展后的区域
                    new_start = start - 20  # 加前20bp
                    new_end = end + 20  # 加后20bp
                    bed_out.write(f"{matching_seq_name}\t{new_start}\t{new_end}\n")
                else:
                    print(f"Skipping region {matching_seq_name}:{start}-{end} due to insufficient sequence length for extension.")
            else:
                print(f"Warning: Sequence {bed_seq_name} not found in {fasta_file}. Skipping this entry.")
    
    # 如果经过处理后没有有效的区域，则返回 False
    if os.stat(temp_bed_file).st_size == 0:
        print(f"Warning: No valid regions after processing. Skipping further processing.")
        return False

    # 运行 bedtools getfasta 提取序列
    bedtools_cmd = f"bedtools getfasta -fi {fasta_file} -bed {temp_bed_file} -fo filtered_{prefix}.fasta"
    print(f"Running bedtools getfasta with command: {bedtools_cmd}")
    subprocess.run(bedtools_cmd, shell=True, check=True)
    
    # 检查生成的 filtered_{prefix}.fasta 是否为空
    if os.stat(f"filtered_{prefix}.fasta").st_size == 0:
        print(f"Warning: filtered_{prefix}.fasta is empty. Skipping BLAST.")
        return False  # 文件为空，跳过后续处理
    
    print(f"Sequences extracted and written to: filtered_{prefix}.fasta")
    return True  # 返回 True，表示文件有效，可以继续后续处理

def cleanup_files(prefix):
    # 清理中间生成的文件
    files_to_remove = [
        f"{prefix}.delta", f"{prefix}.txt", f"filtered_{prefix}.txt", f"filtered_{prefix}.bed",f"processed_{prefix}.bed"
    ]
    for file in files_to_remove:
        if os.path.exists(file):
            print(f"Removing file: {file}")
            os.remove(file)

#运行tblastn,进一步晒出与ISPpu10相关的插入
def run_makeblastdb(fasta_file):
    # 创建 BLAST 数据库，使用文件名（不带扩展名）作为数据库名
    db_name = os.path.splitext(fasta_file)[0]  # 去掉 .fasta 扩展名作为数据库名
    makeblastdb_cmd = f"makeblastdb -in {fasta_file} -dbtype nucl -out {db_name}"
    print(f"Running makeblastdb with command: {makeblastdb_cmd}")
    subprocess.run(makeblastdb_cmd, shell=True, check=True)
    return db_name  # 返回数据库名称，以便后续使用

def run_tblastn(query_file, db_name, output_file):
    # 运行 tblastn，限定 e-value 为 1e-5
    tblastn_cmd = f"tblastn -query {query_file} -db {db_name} -evalue 1e-5 -outfmt 6 -out {output_file}"
    print(f"Running tblastn with command: {tblastn_cmd}")
    subprocess.run(tblastn_cmd, shell=True, check=True)

def extract_hits_from_tblastn(tblastn_output, fasta_file, output_fasta):
    # 解析 tblastn 输出并提取有 hits 的序列
    hits = set()
    with open(tblastn_output, 'r') as f:
        for line in f:
            columns = line.strip().split('\t')
            hit_seq_id = columns[1]  # 获取比对的序列 ID
            hits.add(hit_seq_id)
    
    # 提取有 hits 的序列到新的 fasta 文件
    with open(fasta_file, 'r') as f_in, open(output_fasta, 'w') as f_out:
        save = False
        for line in f_in:
            if line.startswith(">"):  # 以“>”开头是序列的标题行
                save = line[1:].strip() in hits  # 如果序列 ID 在 hits 中则保存
            if save:
                f_out.write(line)

def cleanup_blast_files(fasta_file):
    # 删除 makeblastdb 和 tblastn 生成的临时文件
    db_name = os.path.splitext(fasta_file)[0]
    db_files = [f"{db_name}.nsq", f"{db_name}.nin", f"{db_name}.nhr", f"{db_name}.fai",f"{db_name}.fna.fai"]
    for file in db_files:
        if os.path.exists(file):
            print(f"Removing file: {file}")
            os.remove(file)
    
    tblastn_output = f"{db_name}.blastout"
    if os.path.exists(tblastn_output):
        print(f"Removing file: {tblastn_output}")
        os.remove(tblastn_output)

#总的调用函数

def process_genomes(folder):
    # 找到最小的 ref-genome
    ref_genome = find_smallest_fna(folder)
    print(f"Selected reference genome: {ref_genome}")
    
    # 获取其他所有的 fna 文件作为 query-genome
    fna_files = [f for f in os.listdir(folder) if f.endswith('.fna') and os.path.join(folder, f) != ref_genome]
    
    # 遍历所有的 query-genome，并调用你的处理程序
    for query_genome in fna_files:
        query_genome_path = os.path.join(folder, query_genome)
        print(f"Processing query genome: {query_genome_path}")
        
        # 设置遍历文件的前缀
        prefix = query_genome.split('.')[0]  # 假设前缀是文件名的第一部分
        output_fasta = f"filtered_{prefix}_hits.fasta"#先定义以下输出的文件名
        #这里由于中间停电了，运行到一半，不知道跑到哪里了，判断一下，如果folder中存在当前遍历的prefix的output_fasta，那么就不执行下面的操作
        if os.path.exists(output_fasta):
            print(f"文件 {output_fasta} 已存在，跳过处理。")
            continue  # 直接跳到下一个文件

        # 执行各个命令
        run_nucmer(ref_genome, query_genome_path, prefix)
        run_show_diff(prefix)
        run_awk_filter(prefix)
        run_awk_bed(prefix)
        judgement = run_bedtools_getfasta(prefix)
         # 清理中间文件,避免空间占用
        cleanup_files(prefix)
        if not judgement:
            # 如果提取的 fasta 文件为空，跳过后续的 BLAST 过程
            print(f"Skipping BLAST for {prefix} due to empty fasta file.")
            continue
        # 处理 tblastn 筛选
        fasta_file = f"filtered_{prefix}.fasta"
        db_name = run_makeblastdb(fasta_file)  # 创建数据库并返回数据库名
        tblastn_output = f"{db_name}.blastout"
        
        
        # 运行 tblastn 筛选
        run_tblastn(query_file, db_name, tblastn_output)
        
        # 提取有 hits 的序列
        extract_hits_from_tblastn(tblastn_output, fasta_file, output_fasta)
        
       

if __name__ == "__main__":
    # 设置父文件夹路径
    parent_folder_path = '/home/cbt/pipeline/psedumonas_database/fna'  # 请替换为你的父文件夹路径
    query_file = '/home/cbt/pipeline/MUMmer/ISPpu10_p.fa'  # 请替换为 ISPpu10 蛋白序列文件路径

    # 获取当前工作目录，以便后续切换回来
    original_dir = os.getcwd()

    # 遍历父文件夹下的所有子文件夹
    for root, dirs, files in os.walk(parent_folder_path):
        for dir_name in dirs:
            # 获取子文件夹的完整路径
            subfolder_path = os.path.join(root, dir_name)
            # 切换到子文件夹,这里因为我们在编写程序时给自己挖了一个坑，测试代码时此文件和处理对象处于同一文件夹下，
            # 使用prefix时太过随意，没有考虑要在前面加路径的问题，所以要在遍历父文件夹时，将工作目录切换到工作子文件夹下
            os.chdir(subfolder_path)
            # 调用处理函数
            process_genomes(subfolder_path)
            # 切换回父文件夹
            os.chdir(original_dir)
        break  # 只遍历父文件夹下的直接子文件夹，不递归进入更深层
