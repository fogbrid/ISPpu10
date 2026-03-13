import argparse
import subprocess
import logging
import os


#需要在work环境下使用，依赖 samtools,bwa,
#会生成sorted_bam,sorted.bam.bai,depth,SA.xlsx,log文件，中间的sam文件和bam文件会被删除。保留了sorted.bam文件



def main():
    # 解析命令行参数
    parser = argparse.ArgumentParser(description='Align query to reference genome')
    parser.add_argument('--reference', required=True, help='Path to reference genome FASTA file')
    parser.add_argument('--query', required=True, help='Path to query file')
    parser.add_argument('--output', default='aligned_reads', help='Output file prefix')
    args = parser.parse_args()

    # 设置日志配置
    log_file = f"{args.output}_alignment.log"
    logging.basicConfig(filename=log_file, level=logging.INFO, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y-%m-%d %H:%M:%S')

    # 记录输入参数
    logging.info(f"Reference genome: {args.reference}")
    logging.info(f"Read1 file: {args.query}")
    logging.info(f"Output prefix: {args.output}")
    
    # 参考基因组的index建立
    refindex_command = f"bwa index -a bwtsw {args.reference}"
    logging.info(f"Running refgenome index: {refindex_command}")
    subprocess.run(refindex_command,shell=True,check=True)

    # 运行BWA双端比对
    bwa_command = f"bwa mem {args.reference} {args.query} > {args.output}.sam"
    logging.info(f"Running BWA alignment: {bwa_command}")
    subprocess.run(bwa_command, shell=True, check=True)

    # 将SAM文件转为BAM格式
    samtools_view_command = f"samtools view -bS {args.output}.sam > {args.output}.bam"
    logging.info(f"Converting SAM to BAM: {samtools_view_command}")
    subprocess.run(samtools_view_command, shell=True, check=True)

    # 对BAM文件进行排序和索引
    samtools_sort_command = f"samtools sort {args.output}.bam -o {args.output}_sorted.bam"
    logging.info(f"Sorting BAM file: {samtools_sort_command}")
    subprocess.run(samtools_sort_command, shell=True, check=True)
    #排序
    samtools_index_command = f"samtools index {args.output}_sorted.bam"
    logging.info(f"Indexing BAM file: {samtools_index_command}")
    subprocess.run(samtools_index_command, shell=True, check=True)

    # #根据bam文件计算深度
    # depth_command = f"samtools depth -a {args.output}_sorted.bam > {args.output}.depth"
    # logging.info(f"generate the base-level depth file :{depth_command}")
    # subprocess.run(depth_command,shell=True,check=True)

    #根据bam文件计算SA文件
    find_SA_command = f"python /home/cbt/code/script/find_sup_align.py {args.output}_sorted.bam {args.output}_SA.xlsx"
    logging.info(f"Finding sup alignment:{find_SA_command}")
    subprocess.run(find_SA_command, shell=True, check=True)
    
    #SA文件的计算
    count_SA_command = f"python /home/cbt/code/script/count_sa.py {args.output}_SA.xlsx"
    logging.info(f"counting sup alignment:{count_SA_command}")
    subprocess.run(count_SA_command, shell=True, check=True)

    #删除SAM和bam文件
    del_sam_command = f"rm {args.output}.sam {args.output}.bam"
    logging.info(f"delete sam file") 
    subprocess.run(del_sam_command,shell=True,check=True)

    #根据bam文件计算SNP结果
    find_vari_command = f"samtools mpileup -ugf {args.reference} {args.output}_sorted.bam | bcftools call -vmO v -o  {args.output}_variant.vcf"
    find_snp_command = f"bcftools filter -i \'%TYPE=\"snp\"\' {args.output}_variant.vcf -O v -o {args.output}_snp.vcf"
    logging.info(f"Finding vari:{find_snp_command}")
    logging.info(f"Finding SNP:{find_snp_command}")
    subprocess.run(find_vari_command, shell=True, check=True)
    subprocess.run(find_snp_command, shell=True, check=True)

    #完成提示
    logging.info("Alignment process completed.")
    print(f"Alignment log file: {os.path.abspath(log_file)}")

if __name__ == '__main__':
    main()


"""
计算coverage 
samtools depth sample.bam > coverage.txt
awk '{ total += $3; count++ } END { print total/count }' coverage.txt

"""