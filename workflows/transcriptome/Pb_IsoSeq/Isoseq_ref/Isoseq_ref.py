from collections import defaultdict
import json
import optparse  
import os
import glob
import sys
import time
import configparser
import queue
import multiprocessing as mp


def Time():
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())

def excute(cmd, quick_sh,dir,name,p=2,tmp_sh=1,cmdout=False,mem="8G"):
    if not cmdout:
        dir=os.path.expanduser(dir)
        make_dir(dir)
        make_dir(dir+"/SH")
        with open(dir+"/SH/"+quick_sh, 'w') as f:
            f.write(cmd)
        if tmp_sh==1:
            with open(dir+"/SH/Bsub_"+quick_sh, 'w') as f_bsub:
                f_bsub.write(f'sh {dir}/SH/{quick_sh}' )
            os.system(f'Quick_Sbatch.pl -i {dir}/SH/Bsub_{quick_sh}  -n {p} -J {name} -o {dir}/LOG/ -m {mem} ')
        else :
            os.system(f'Quick_Sbatch.pl -i {dir}/SH/{quick_sh}  -n {p} -J {name} -o {dir}/LOG/ -m {mem} ')
    else:
        with open(dir+"/isoseq_Only_cmd.sh", 'a') as f_cmd:
            f_cmd.write(f"###{name}\n")
            f_cmd.write(cmd+"\n\n")

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)



scriptDir=os.path.dirname(os.path.realpath(__file__))

RawFastqDir="/PERSONALBIO/work/transcriptome/Datum/DATA/Transcriptome/"
FilterscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//RawdataQC/RNASeq_Filter/"
ScriptManagerDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib"


#二代数据过滤
def filterData(outDir):
    rawfastq_txt=cf.get('Global', 'raw_fastq')
    clean_num=cf.get('ModuleParam', 'rawbases')
    filterCommand="perl {}/RNASeq_Filter.pl -raw {} -t 8 -clean {} -o {}/02_Filter".format(FilterscriptDir,rawfastq_txt,clean_num,outDir)
    
    filter_dir=outDir+"/02_Filter" if not only_cmdout else  f'{outdir}'
    excute(filterCommand,"rawDataFilter.sh",filter_dir,"rawDataFilter",p=6,cmdout=only_cmdout)
    fastqcCommand="ls {}/02_Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/02_Filter/FastQC".format(outDir,FilterscriptDir,outDir)
    excute(fastqcCommand,"FastQC.sh",filter_dir,"FastQC",p=6,cmdout=only_cmdout)
#比对
def Map_sample(sample,outdir):
    genome_fa=cf.get('Genome', 'DNA')
    
    map_cmd=f"""
gzip -cd {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.hq.fasta.gz > {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.hq.fasta
minimap2 -ax splice -t 8 -uf --secondary=no -C5   {genome_fa} {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.hq.fasta  -o {outdir}/03_Map/{sample}/hq_isoforms.sam

samtools view -bS -o {outdir}/03_Map/{sample}/hq_isoforms.bam {outdir}/03_Map/{sample}/hq_isoforms.sam 

samtools sort -o {outdir}/03_Map/{sample}/hq_isoforms.sorted.bam {outdir}/03_Map/{sample}/hq_isoforms.bam 

samtools view -h {outdir}/03_Map/{sample}/hq_isoforms.sorted.bam  > {outdir}/03_Map/{sample}/hq_isoforms.sorted.sam

source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate isoseq_downanalysis
cd {outdir}/03_Map/{sample}/
collapse_isoforms_by_sam.py --input {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.hq.fasta  -s {outdir}/03_Map/{sample}/hq_isoforms.sorted.sam --dun-merge-5-shorter -o {outdir}/03_Map/{sample}/map

get_abundance_post_collapse.py map.collapsed {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.cluster_report.csv

filter_away_subset.py map.collapsed

python /PERSONALBIO/work/transcriptome/t00/software/biosoftware/cDNA_Cupcake/annotation/make_file_for_subsampling_from_collapsed.py -i map.collapsed -o map.collapsed.for_subsampling.txt
sh {scriptDir}/03_Map/plot.sh
Rscript {scriptDir}/03_Map/test.r
"""
    map_dir=outdir+"/03_Map/"+sample  if not only_cmdout else  f'{outdir}'
    excute(map_cmd,"map.sh",map_dir,"Map",p=6,cmdout=only_cmdout,mem="40G") 


def Map_Merge(outdir):
    cmd=f"""cd {outdir}
source  /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate isoseq_downanalysis
chain_samples.py chain.config count_fl
python3 {scriptDir}/03_Map/venn.py {outdir} {outdir}
"""
    excute(cmd,"Map_Merge.sh",outdir,"Map_Merge",p=2,cmdout=only_cmdout)

def STAR_map(outdir,**RNA_sample):
    STAR_index=cf.get('Genome','STAR_index')
    total_cmd=""
    for sample in RNA_sample:
        cmd=f"""source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/miniconda3/bin/activate  starfusion2 && STAR \
--runThreadN 8 --genomeDir {STAR_index} --outSAMtype BAM SortedByCoordinate --twopassMode Basic \
--outFileNamePrefix {outdir}/04_SQANTI/STAR/{sample} \
--readFilesIn {outdir}/02_Filter/Clean_cutData/{sample}_clean_R1.fq.gz \
{outdir}/02_Filter/Clean_cutData/{sample}_clean_R2.fq.gz \
--readFilesCommand zcat
"""
        total_cmd+=cmd
    STAR_dir=outdir+"/04_SQANTI/STAR" if not only_cmdout else  f'{outdir}'
    excute(total_cmd,"STAR_map.sh",STAR_dir,"STAR_map",p=6,tmp_sh=0,cmdout=only_cmdout,mem="30G")

def SQANTI(outdir,sample):
    gtf=cf.get('Genome','GTF')
    genome_fa=cf.get('Genome','DNA')
    if sample == "Merge":
        gff="all_samples.chained"
        fl_count="all_samples.chained_count.txt"
    else:
        gff="map.collapsed.filtered"
        fl_count="map.collapsed.abundance.txt"
    if cf.get('ModuleParam', 'mRNA_NGS_analysis') == "1":
        cmd=f'''cd {outdir}/04_SQANTI/{sample}
source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate SQANTI3.env
#运行SQANTI前要把cDNA_cupcake的脚本加到PYTHONPATH中
export PYTHONPATH=$PYTHONPATH:/PERSONALBIO/work/transcriptome/t00/software/cDNA_Cupcake/sequence/
sqanti3_qc.py -t 30  --gtf {outdir}/03_Map/{sample}/{gff}.gff {gtf} {genome_fa} \
--fl_count  {outdir}/03_Map/{sample}/{fl_count} \
--polyA_motif_list /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/envs/tofu_sqanti/gitSource/SQANTI3-master/example/polyA.list \
-c "{outdir}/04_SQANTI/STAR/*out.tab"
'''
    else:
        cmd=f'''cd {outdir}/04_SQANTI/{sample}
source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate SQANTI3.env
export PYTHONPATH=$PYTHONPATH:/PERSONALBIO/work/transcriptome/t00/software/cDNA_Cupcake/sequence/
sqanti3_qc.py -t 30  --gtf {outdir}/03_Map/{sample}/{gff} {gtf} {genome_fa} \
--fl_count  {outdir}/03_Map/{sample}/{fl_count} \
--polyA_motif_list /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/envs/tofu_sqanti/gitSource/SQANTI3-master/example/polyA.list
'''
    cmd+=f'''Rscript {scriptDir}/SQANTI/modify_report.r {outdir}/04_SQANTI/{sample}/{gff}_classification.txt {outdir}/04_SQANTI/{sample}/{gff}_junctions.txt   
    '''
    sqanti_dir=outdir+"/04_SQANTI/"+sample if not only_cmdout else  f'{outdir}'
    excute(cmd,"SQANTI.sh",sqanti_dir,"SQANTI",p=4,cmdout=only_cmdout)

def SQANTI_summary():
    return None

def Fusion(outdir,sample):
    gtf=cf.get('Genome','GTF')
    hrds=cf.get('Genome','hrds')
    genome_fa=cf.get('Genome','DNA')
    cmd=f'''cd {outdir}/05_Fusion/{sample}/
source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate SQANTI3.env

fusion_finder.py --input {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.hq.fasta  -s {outdir}/03_Map/{sample}/hq_isoforms.sorted.sam  -o {outdir}/05_Fusion/{sample}/hq_isoforms.fasta.fusion --cluster_report_csv {outdir}/01_IsoSeq/{sample}/04_Cluster/clustered.cluster_report.csv

perl {scriptDir}/Fusion/filter_fusion_by_sam.pl -s {outdir}/03_Map/{sample}/hq_isoforms.sorted.sam \
-f {outdir}/05_Fusion/{sample}/hq_isoforms.fasta.fusion.rep.fa \
-g {outdir}/05_Fusion/{sample}/hq_isoforms.fasta.fusion.group.txt \
-c {outdir}/05_Fusion/{sample}/hq_isoforms.fasta.fusion.abundance.txt \
-gff {outdir}/05_Fusion/{sample}/hq_isoforms.fasta.fusion.gff \
-o {outdir}/05_Fusion/{sample}/filtered
export PYTHONPATH=$PYTHONPATH:/PERSONALBIO/work/transcriptome/t00/software/cDNA_Cupcake/sequence/
sqanti3_qc.py --gtf {outdir}/05_Fusion/{sample}/filtered.fusion.gff --is_fusion {gtf} {genome_fa}  --skipORF
sh {scriptDir}/Fusion/Fusion_circos.sh {outdir}/05_Fusion/{sample}/ {hrds}
'''
    fusion_dir=outdir+"/05_Fusion/"+ sample  if not only_cmdout else  f'{outdir}'
    excute(cmd,"Fusion.sh",fusion_dir,"Fusion",p=4,cmdout=only_cmdout)

def Fusion_Merge(outdir):
    hrds=cf.get('Genome','hrds')
    gtf=cf.get('Genome','GTF')
    genome_fa=cf.get('Genome','DNA')
    make_dir(outdir+"/05_Fusion/Merge/")
    chain_config='''GROUP_FILENAME=filtered.fusion.group.txt
GFF_FILENAME=filtered.fusion.gff
COUNT_FILENAME=filtered.fusion.abundance.txt
FASTQ_FILENAME=filtered.fusion.rep.fa
    
'''
    with open(outdir+"/05_Fusion/Merge/chain.config","w") as fi:
        [fi.write(f"SAMPLE={i};{outdir}/05_Fusion/{i}\n") for i in Iso_sample]
        fi.write(chain_config)
    cmd=f'''cd {outdir}/05_Fusion/Merge/
source  /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate SQANTI3.env
export PYTHONPATH=$PYTHONPATH:/PERSONALBIO/work/transcriptome/t00/software/cDNA_Cupcake/sequence/
chain_fusion_samples.py chain.config count_fl
sqanti3_qc.py --gtf {outdir}/05_Fusion/Merge/all_samples.chained.gff  --is_fusion {gtf} {genome_fa}  --skipORF
sh {scriptDir}/Fusion/Fusion_circos.sh {outdir}/05_Fusion/Merge/ {hrds}
    '''
    fusion_merge_dir=outdir+"/05_Fusion/Merge"  if not only_cmdout else  f'{outdir}'
    excute(cmd,"Fusion_Merge.sh",fusion_merge_dir,"Fusion_Merge",p=4,cmdout=only_cmdout)

def AS(outdir,sample):
    gtf=cf.get('Genome','GTF')
    cmd=f'''source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate tapis
mkdir {outdir}/06_AS/{sample}/out_splicegraph
gene_model_to_splicegraph.py -a -A -d {outdir}/06_AS/{sample}/out_splicegraph -m {outdir}/04_SQANTI/{sample}/map.collapsed.filtered_corrected.gtf.cds.gff

splicegraph_statistics.py -a {outdir}/06_AS/{sample}/out_splicegraph -o {outdir}/06_AS/{sample}/AS_statistics.txt
conda deactivate
perl /PERSONALBIO/work/transcriptome/t00/software/pipline/Pb_IsoSeq/AS/splicegrapher_plotter.pl -o {outdir}/06_AS/{sample}/ -AS_model {outdir}/06_AS/{sample}/out_splicegraph -pb_gtf {outdir}/04_SQANTI/{sample}/map.collapsed.filtered_corrected.gtf -ref {gtf}  -AS_list {outdir}/06_AS/{sample}/GeneWithAs.txt
'''
    AS_dir=f'{outdir}/06_AS/{sample}/' if not  only_cmdout else  f'{outdir}'
    excute(cmd,"AS.sh",AS_dir,"AS",p=6,cmdout=only_cmdout)

def APA(outdir,sample):
    genome_fa=cf.get('Genome','DNA')
    gtf=cf.get('Genome','GTF')
    genome_fa_dir_prefix=cf.get('Genome','gmap_index')
    #genome_fa_dir_prefix=os.path.splitext(genome_fa)[0]
    genome_fa_prefix=os.path.basename(genome_fa_dir_prefix)
    cmd=f'''samtools fasta -0 {outdir}/07_APA/{sample}/{sample}.flnc.fasta -n {outdir}/01_IsoSeq/{sample}/03_Refine/{sample}.flnc.bam
source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate tapis
cd {outdir}/07_APA/{sample}/
alignPacBio.py -v -p 4 {genome_fa_dir_prefix} {genome_fa_prefix}  {genome_fa} {outdir}/07_APA/{sample}/{sample}.flnc.fasta
run_tapis.py -v -s 1 -p {gtf}  {outdir}/07_APA/{sample}/filtered/aligned.bam
'''
    APA_dir=f'{outdir}/07_APA/{sample}/' if not only_cmdout else  f'{outdir}'
    #excute(cmd,"APA.sh",APA_dir,"APA",p=4,cmdout=only_cmdout,mem="30G")
    excute(cmd,"APA.sh",APA_dir,"APA",p=4,cmdout=only_cmdout)
   
def ORF(outdir,species):
    if species== "animal":
        nr_data="/PERSONALBIO/work/transcriptome/Datum/Database/NR//Metazoa.fa.dmnd"
    elif species== "plant":
        nr_data="/PERSONALBIO/work/transcriptome/Datum/Database/NR//Viridiplantae.fa.dmnd"
    elif species== "fungi":
        nr_data="/PERSONALBIO/work/transcriptome/Datum/Database/NR//Fungi.fa.dmnd"
    else :
        print("input kindom Error,Please Check!!!!!")
    cmd=f'''cp {outdir}/03_Map/Merge/all_samples.chained.rep.fq {outdir}/03_Map/Merge/all_samples.chained.rep.fa
/PERSONALBIO/work/transcriptome/t00/software/biosoftware/TransDecoder/TransDecoder-TransDecoder-v5.7.0//TransDecoder.LongOrfs -t {outdir}/03_Map/Merge/all_samples.chained.rep.fa -S --output_dir {outdir}/08_Annotation/ORF/

diamond blastp -q {outdir}/08_Annotation/ORF/longest_orfs.pep -d {nr_data} -o {outdir}/08_Annotation/ORF/blastp.outfmt6 -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5

hmmscan --cpu 20 --domtblout {outdir}/08_Annotation/ORF/pfam.domtblout /PERSONALBIO/work/transcriptome/Datum/Database/PfamScan/Pfam-A.hmm {outdir}/08_Annotation/ORF/longest_orfs.pep

/PERSONALBIO/work/transcriptome/t00/software/biosoftware/TransDecoder/TransDecoder-TransDecoder-v5.7.0/TransDecoder.Predict --single_best_only -t {outdir}/03_Map/Merge/all_samples.chained.rep.fa --retain_pfam_hits {outdir}/08_Annotation/ORF/pfam.domtblout \
--retain_blastp_hits {outdir}/08_Annotation/ORF/blastp.outfmt6 --output_dir {outdir}/08_Annotation/ORF

perl -ne '$_=~s/\.p\d+// if $_=~/^>/;print $_' {outdir}/08_Annotation/ORF/all_samples.chained.rep.fa.transdecoder.cds > {outdir}/08_Annotation/ORF/transdecoder.cds.fa
perl -ne '$_=~s/\.p\d+// if $_=~/^>/;print $_' {outdir}/08_Annotation/ORF/all_samples.chained.rep.fa.transdecoder.pep > {outdir}/08_Annotation/ORF/transdecoder.protein.fa
sh {scriptDir}/ORF/orf_summary.sh {outdir}
    '''
    ORF_dir=f'{outdir}/08_Annotation/ORF/' if not only_cmdout else  f'{outdir}'
    excute(cmd,"ORF.sh",ORF_dir,"ORF",p=4,cmdout=only_cmdout)


def UTR(outdir):
    genome_fa=cf.get('Genome','DNA')
    gtf=cf.get('Genome','GTF')
    cmd=f'''
    cd {outdir}/12_UTR/
    gffcompare -r  {gtf} -s {genome_fa} -o {outdir}/12_UTR/gffcmp {outdir}/04_SQANTI/Merge/all_samples.chained_corrected.gtf.cds.gff
perl {ScriptManagerDir}//Structure/UTR_search/UTR_search.pl -loci gffcmp.loci -gtf {gtf} -o {outdir}/12_UTR/UTR_result
    '''
    UTR_dir=f'{outdir}/12_UTR/' if not only_cmdout else  f'{outdir}'
    excute(cmd,"UTR.sh",UTR_dir,"UTR",p=4,cmdout=only_cmdout)
    
def LncRNA(outdir):
    
    cmd=f'''perl {scriptDir}/LncRNA/getUnannotSeq.pl --out {outdir}/13_LncRNA/unannot.fa --annotation {outdir}/08_Annotation/Annotation/Annotation.result.xls -t {outdir}/03_Map/Merge/all_samples.chained.rep.fa
sh /PERSONALBIO/work/transcriptome/t00/software/biosoftware/cpc-0.9-r2/bin/run_predict_local.sh {outdir}/13_LncRNA/unannot.fa {outdir}/13_LncRNA/result.txt {outdir}/13_LncRNA/
    '''
    LncRNA_dir=f'{outdir}/13_LncRNA' if not only_cmdout else  f'{outdir}'
    excute(cmd,"LncRNA.sh",LncRNA_dir,"LncRNA",p=4,cmdout=only_cmdout)

def Annotation(outdir):
    speciese=cf.get("Genome","kingdom")
    cmd=f'''mkdir -p {outdir}/08_Annotation/Annotation/tmp/01_Assembly
    cp {outdir}/08_Annotation/ORF/transdecoder.cds.fa {outdir}/08_Annotation/Annotation/tmp/01_Assembly/Unigene.fa
    python3 {scriptDir}/Annotation/08_Annotation.py -s {speciese} -p TPL -o {outdir}/08_Annotation/Annotation/tmp
    ln -s {outdir}/08_Annotation/Annotation/tmp/02_Annotation/* {outdir}/08_Annotation/Annotation/
    '''
    Annotaion_dir=f'{outdir}/08_Annotation/Annotation' if not only_cmdout else  f'{outdir}'
    excute(cmd,"Annotaion.sh",Annotaion_dir,"Annotaion",p=4,cmdout=only_cmdout)

def Novel(outdir):
    cmd=f'''less -S {outdir}/04_SQANTI/Merge/all_samples.chained_classification.txt | cut -f1,7 | grep -v gene- | cut -f1 > {outdir}/08_Annotation/Novel/novel_id.txt

perl {ScriptManagerDir}/Annotation/add_Annotation/add_Annotation.pl -i {outdir}/08_Annotation/Novel/novel_id.txt -a {outdir}/08_Annotation/Annotation/Annotation.result.xls -o {outdir}/08_Annotation/Novel/NovelGene_Annotation.xls
    '''
    Novel_dir= f'{outdir}/08_Annotation/Novel' if not only_cmdout else  f'{outdir}'
    excute(cmd,"Novel.sh",Novel_dir,"Novel",p=1,cmdout=only_cmdout)

def RSEM_index(outdir):
    cmd=f'''cp {outdir}/03_Map/Merge/all_samples.chained.rep.fa {outdir}/09_Expression/index
less {outdir}/04_SQANTI/Merge/all_samples.chained_classification.txt | csvtk -t cut -f 7,1 > {outdir}/09_Expression/gene2transcript
perl /PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq_r20140717/util/align_and_estimate_abundance.pl \
--transcripts {outdir}/09_Expression/index/all_samples.chained.rep.fa \
--seqType fa --est_method RSEM --prep_reference \
--gene_trans_map {outdir}/09_Expression/gene2transcript \
--aln_method bowtie2 --output_dir  {outdir}/09_Expression/index
    '''
    RSEM_index_dir=f'{outdir}/09_Expression/index' if not only_cmdout else  f'{outdir}'
    excute(cmd,"RSEM_index.sh",RSEM_index_dir,"RSEM_index",p=2,cmdout=only_cmdout)

def RSEM(outdir,**RNA_sample):
    total_cmd=""
    for sample in RNA_sample:
        cmd=f"""perl /PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq_r20140717/util/align_and_estimate_abundance.pl \
--transcripts  {outdir}/09_Expression/index//all_samples.chained.rep.fa \
--seqType fq --left {outdir}/02_Filter//Clean_cutData/{sample}_clean_R1.fq.gz \
--right {outdir}/02_Filter//Clean_cutData/{sample}_clean_R2.fq.gz --est_method RSEM \
--aln_method bowtie2 --output_dir {outdir}/09_Expression/RSEM/{sample} \
--gene_trans_map {outdir}/09_Expression/gene2transcript
"""
        total_cmd+=cmd
    RSEM_dir=outdir+"/09_Expression/RSEM/" if not only_cmdout else  f'{outdir}'
    excute(total_cmd,"RSEM.sh",RSEM_dir,"RSEM",p=4,tmp_sh=0,cmdout=only_cmdout)

def Expression(outdir):
    mRNA_group_file=cf.get('Global', 'mRNA_group')
    make_dir(f'{outdir}/09_Expression/Picture')
    cmd=f'''ls -d {outdir}/09_Expression/RSEM/*/RSEM.isoforms.results >  {outdir}/09_Expression/rsem.isoforms.list
perl /PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq_r20140717/util/abundance_estimates_to_matrix.pl --est_method RSEM --out_prefix {outdir}/09_Expression/transcript --name_sample_by_basedir  {outdir}/09_Expression/rsem.isoforms.list
mv {outdir}/09_Expression/transcript.counts.matrix {outdir}/09_Expression/transcript.reads_counts.xls
mv {outdir}/09_Expression/transcript.TMM.fpkm.matrix {outdir}/09_Expression/transcript.fpkm.xls
less {outdir}/09_Expression/transcript.reads_counts.xls | sed '1,1s/^/Gene_ID/' > {outdir}/09_Expression/Picture/transcript.reads_counts.xls
Rscript {ScriptManagerDir}/Expression/PCA_DESeq/PCA_DESeq.r {outdir}/09_Expression/Picture/transcript.reads_counts.xls   {mRNA_group_file} {outdir}/09_Expression/Picture
Rscript {ScriptManagerDir}/Expression/violin/violin.r -i {outdir}/09_Expression//transcript.fpkm.xls -o {outdir}/09_Expression/Picture
Rscript {ScriptManagerDir}/Expression/density/density.r -i {outdir}/09_Expression//transcript.fpkm.xls  -o {outdir}/09_Expression/Picture
Rscript {ScriptManagerDir}/Expression/cor_pearson/cor_pearson.r  {outdir}/09_Expression//transcript.fpkm.xls   {outdir}/09_Expression/Picture

'''
    Expression_dir=f'{outdir}/09_Expression'  if not only_cmdout else  f'{outdir}'
    excute(cmd,"Expression.sh",Expression_dir,"Expression",p=2,cmdout=only_cmdout)
    
def DESeq(outdir):
    mRNA_group_file=cf.get('Global', 'mRNA_group')
    mRNA_contrast_file=cf.get('Global', 'mRNA_contrast')
    cmd=f'''sh {scriptDir}/10_DESeq/10_DESeq.sh {outdir} {mRNA_group_file} {mRNA_contrast_file}'''
    DESeq_dir=f'{outdir}/10_DEG' if not only_cmdout else  f'{outdir}'
    excute(cmd,"DESeq.sh",DESeq_dir,"DEseq",p=2,tmp_sh=0,cmdout=only_cmdout)

def Enrichment(outdir):
    mRNA_contrast_file=cf.get('Global', 'mRNA_contrast')
    org=cf.get('Genome', 'org')
    cmd_total=""
    with open(mRNA_contrast_file,"r") as fi:
        for line in fi.readlines():
            compare="_vs_".join(line.strip().split("\t"))
            cmd=f'''perl {ScriptManagerDir}/Enrichment/Gene_enrichment/Gene_enrichment.pl -o {outdir}/11_Enrichment/{compare} \
-Annotation {outdir}/08_Annotation/Annotation/Annotation.result.xls \
-up {outdir}/10_DEG/DE_list/{compare}.Up_list -down {outdir}/10_DEG/DE_list/{compare}.Down_list -org {org} &&  \
perl {ScriptManagerDir}/Tools/write_excel/write_excel.pl -i {outdir}/11_Enrichment/{compare}/GO_enrichment.xls -o {outdir}/11_Enrichment/{compare}/GO_enrichment.xlsx && \
perl {ScriptManagerDir}/Tools/write_excel/write_excel.pl -i {outdir}/11_Enrichment/{compare}/KEGG_enrichment.xls -o {outdir}/11_Enrichment/{compare}/KEGG_enrichment.xlsx
'''
            cmd_total+=cmd
    Enrichment_dir=f'{outdir}/11_Enrichment' if not only_cmdout else  f'{outdir}'
    excute(cmd_total,"Enrichment.sh",Enrichment_dir,"Enrichment",p=2,tmp_sh=0,cmdout=only_cmdout)
        
    
def isoSeq_sum(outdir,sample):
    iso_sample=",".join(sample)
    cmd=f'''python3 {scriptDir}/IsoSeq/IsoSeq.py -i {outdir}/01_IsoSeq  -o {outdir}/01_IsoSeq -s {iso_sample}
    '''
    isoSeq_sum_dir=f'{outdir}/01_IsoSeq' if not only_cmdout else  f'{outdir}'
    excute(cmd,"isoSeq_sum.sh",isoSeq_sum_dir,"isoSeq_sum",p=4,cmdout=only_cmdout)

def Map_summary(outdir):
    cmd=f'perl {scriptDir}/03_Map/map_summary.pl -i {outdir}/03_Map/ --out1 {outdir}/03_Map/map_summary.txt --out2 {outdir}/03_Map/HQ_collapsed_summary.txt'
    map_summary_dir=f'{outdir}/03_Map/' if not only_cmdout else  f'{outdir}'
    excute(cmd,"Map_summary.sh",map_summary_dir,"Map_summary",p=1,cmdout=only_cmdout)

def squanti_summary(outdir,Iso_sample):
    # input_file="  ".join(glob.glob(f'{outdir}/04_SQANTI/*/SpliceJunctionClassification.xls'))
    # cmd=f'csvtk -t join -f 1  {input_file} |cut -f1,2,4,6 > {outdir}/04_SQANTI/SpliceJunctionClassification.xls'
    #SpliceJunctionClassification.xls
    SpliceJunctionClassification_file=" ".join([f'{outdir}/04_SQANTI/{i}/SpliceJunctionClassification.xls' for i in Iso_sample ]+[f'{outdir}/04_SQANTI/Merge/SpliceJunctionClassification.xls'])
    # [sed '1i Category\tDevelopment\tMerge\tTissue']
    sample="\\t".join(["Category"]+Iso_sample+["Merge"])
    cmd=f"csvtk -t join -f 1  {SpliceJunctionClassification_file} |cut -f1,2,4,6 |sed '1d'|sed '1i {sample}' > {outdir}/04_SQANTI/SpliceJunctionClassification.xls"
    TranscriptGeneClassification_file=" ".join([f'{outdir}/04_SQANTI/{i}/TranscriptGeneClassification.xls' for i in Iso_sample ]+[f'{outdir}/04_SQANTI/Merge/TranscriptGeneClassification.xls'])
    cmd+="\n"
    cmd+=f"csvtk -t join -f 1  {TranscriptGeneClassification_file} |sed '1d'|sed '1i {sample}'> {outdir}/04_SQANTI/TranscriptGeneClassification.xls"
    cmd+="\n"
    TranscriptPerSqantiType_file=" ".join([f'{outdir}/04_SQANTI/{i}/TranscriptPerSqantiType.xls' for i in Iso_sample ]+[f'{outdir}/04_SQANTI/Merge/TranscriptPerSqantiType.xls'])
    cmd+=f"csvtk -t join -f 1  {TranscriptPerSqantiType_file} |sed '1d'|sed '1i {sample}'> {outdir}/04_SQANTI/TranscriptPerSqantiType.xls"
    cmd+="\n"
    cmd+=f'sh {scriptDir}/SQANTI/junctionSupported.summary.sh  {outdir}'
    squanti_summary_dir=f'{outdir}/04_SQANTI' if not only_cmdout else  f'{outdir}'
    excute(cmd,"squanti_summary.sh",squanti_summary_dir,"squanti_summary",p=1,cmdout=only_cmdout)
    
    #junctionSupported.summary
def AS_summary(outdir,Iso_sample):
    AS_file=",".join([f'{outdir}/06_AS/{i}/AS_statistics.txt' for i in Iso_sample ])
    cmd=f'perl {scriptDir}/AS/AS_stat.pl -i {AS_file} -o {outdir}/06_AS'
    AS_summary_dir=f'{outdir}/AS' if not only_cmdout else  f'{outdir}'
    excute(cmd,"AS_summary.sh",AS_summary_dir,"AS_summary",p=1,cmdout=only_cmdout)

def APA_summary(outdir,Iso_sample):
    APA_file=",".join([f'{outdir}/07_APA/{i}/tapis_out/polyA_summary.csv' for i in Iso_sample ])
    cmd=f'perl {scriptDir}/APA/APA_stat.pl -i {APA_file} -o {outdir}/07_APA'
    APA_summary_dir=f'{outdir}/APA' if not only_cmdout else  f'{outdir}'
    excute(cmd,"APA_summary.sh",APA_summary_dir,"APA_summary",p=1,cmdout=only_cmdout)

def report(outdir,Iso_sample,**RNA_sample):
    mRNA_contrast_file=cf.get('Global', 'mRNA_contrast')
    with open(mRNA_contrast_file,"r") as fi:
        compare="_vs_".join(fi.readline().strip().split("\t"))
    Iso_sample_example=Iso_sample[0]
    mRNA_sample_example=list(RNA_sample.keys())[0]
    cmd=f"sh {scriptDir}/report/report.sh {outdir} {Iso_sample_example} {mRNA_sample_example} {compare} "
    
    excute(cmd,"report.sh",outdir,"report",p=2,cmdout=only_cmdout)
    
    
class ConfigParser():
    config_dic = {}
    @classmethod
    def get_config(cls, sector, item):
        value = None
        try:
            value = cls.config_dic[sector][item]
        except KeyError:
            cf = configparser.ConfigParser()
            cf.read('pipline.ini', encoding='utf8')  
            value = cf.get(sector, item)
            cls.config_dic = value
        finally:
            return value


if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-c','--config',  
                    action='store',dest='config',  
                    help='config file')
    parser.add_option('--cmdout',  
                    action='store_true',dest='cmdout', 
                    help='Output commands but not execute them')
    parser.add_option('-p','--project',  
                    action='store',dest='project',  
                    help='project info') 
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    
    options,args=parser.parse_args()  
    if not options.config:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    outdir=os.path.realpath(options.output)
    only_cmdout=options.cmdout
    if only_cmdout:
        f_onlycmd=open(f"{outdir}/isoseq_Only_cmd.sh",'w')
        f_onlycmd.close()
    
        
    
    #读取配置文件    
    cf = configparser.ConfigParser()
    cf.read(options.config, encoding='utf8')
    #############################################Step 1 Begin ##########################################################################
    #############################################Filter Map APA
    # outdir=cf.get('Global', 'outdir')
    if cf.get('ModuleParam', 'mRNA_NGS_analysis') == "1":
        if cf.get('AnalysisModules', 'rawDataFilter') == "1":
            p_filter=mp.Process(target=filterData,args=(outdir,))
            p_filter.start()
        # filterData(outdir)
    #三代样本读取
    with open(cf.get('Global', 'IsoSeq_sample'),"r") as Iso_sample_file:
        Iso_sample=[]
        for line in Iso_sample_file.readlines():
            lines=line.strip().split("\t")
            Iso_sample.append(lines[0])
    if cf.get('AnalysisModules', 'Map') == "1":
        p_map_pool=mp.Pool()
        for sample_iso in Iso_sample:
            time.sleep(0.5)
            p_map_pool.apply_async(Map_sample,args=(sample_iso,outdir))
        # p_map=mp.Process(target=Map_sample,args=(lines[0],outdir))
        # p_map.start()
        # Map_sample(lines[0],outdir)
    if cf.get('AnalysisModules', 'APA') == "1":
        p_APA_pool=mp.Pool()
        for sample_iso in Iso_sample:
            time.sleep(0.5)
            p_APA_pool.apply_async(APA,args=(outdir,sample_iso))
        # p_APA=mp.Process(target=Map_sample,args=(outdir,lines[0]))
        # p_APA.start()
        # APA(outdir,sample)
    if cf.get('AnalysisModules', 'IsoSeq_sum') == "1":
        isoSeq_sum(outdir,Iso_sample)
    if cf.get('AnalysisModules', 'rawDataFilter') == "1":
        p_filter.join()
    if cf.get('AnalysisModules', 'Map') == "1":
        p_map_pool.close()
        p_map_pool.join()
        # p_map.join()
    ###APA 跟其他结果没有任何上下级关系，不考虑这一步是否做完
    # if cf.get('AnalysisModules', 'APA') == "1":
    #     p_APA.join()
    ###############################################Step 2 Begin #####################################################################
    #####################################STAR 03_Merge 05_Fusion
    #STAR
    if cf.get('ModuleParam', 'mRNA_NGS_analysis') == "1":
        with open(cf.get('Global', 'mRNA_group'),"r") as RNA_sample_file:
            RNA_sample=defaultdict(dict)
            for line in RNA_sample_file.readlines():
                lines=line.strip().split("\t")
                RNA_sample[lines[1]][lines[0]]=1
    if cf.get('AnalysisModules', 'SQANTI') == "1":
        if cf.get('ModuleParam', 'mRNA_NGS_analysis') == "1":
                # sqanti_star_filter_pool=mp.Pool(processes=1)
                # sqanti_star_filter_pool.apply_async()
                p_STAR_map=mp.Process(target=STAR_map,args=(outdir,),kwargs=RNA_sample)#进程参数为字典
                p_STAR_map.start()
                # STAR_map(outdir,**RNA_sample)
    #03_Merge
    if cf.get('AnalysisModules', 'Map') == "1" and len(Iso_sample) > 1:
        chain_config="""GROUP_FILENAME=map.collapsed.group.txt
GFF_FILENAME=map.collapsed.filtered.gff
COUNT_FILENAME=map.collapsed.filtered.abundance.txt
FASTQ_FILENAME=map.collapsed.filtered.rep.fa
"""
        make_dir(outdir+"/03_Map/Merge")
        with open(outdir+"/03_Map/Merge/chain.config","w") as fi:
            [fi.write(f"SAMPLE={i};{outdir}/03_Map/{i}\n") for i in Iso_sample]
            fi.write(chain_config)
        outdir_Map_Merge=outdir+"/03_Map/Merge"
        p_Map_Merge=mp.Process(target=Map_Merge,args=(outdir_Map_Merge,))
        p_Map_Merge.start()
    #05_Fusion
    if cf.get('AnalysisModules', 'Fusion') == "1":
        p_fusion_pool=mp.Pool()
        for sample in Iso_sample:
            p_fusion_pool.apply_async(Fusion,args=(outdir,sample))
    
    if cf.get('AnalysisModules', 'Fusion') == "1":
        p_fusion_pool.close()
        p_fusion_pool.join()
    if cf.get('AnalysisModules', 'Map') == "1" and len(Iso_sample) > 1:
        p_Map_Merge.join()
        Map_summary(outdir)
    if cf.get('AnalysisModules', 'SQANTI') == "1":
        p_STAR_map.join()

    #########################################################Step 3 Begin##############################################
    ##########05_Fusion_Merge SQANTI
    #05_Fusion_Merge
    if cf.get('AnalysisModules', 'Fusion') == "1" and len(Iso_sample) > 1:
        p_fusion_merge=mp.Process(target=Fusion_Merge,args=(outdir,))
        p_fusion_merge.start()
    #SQANTI
    SQANTI_sample=Iso_sample+["Merge"]
    if cf.get('AnalysisModules', 'SQANTI') == "1":
        p_sqanti_pool=mp.Pool()
        for sample in SQANTI_sample:
            p_sqanti_pool.apply_async(SQANTI,args=(outdir,sample))
    
    if cf.get('AnalysisModules', 'Fusion') == "1" and len(Iso_sample) > 1:
        p_fusion_merge.join()
    if cf.get('AnalysisModules', 'SQANTI') == "1":
        p_sqanti_pool.close()
        p_sqanti_pool.join()
        squanti_summary(outdir,Iso_sample)
    ####################################################Step 4 Begin########################################################
    ################06_AS 12_UTR 08_ORF 
    #06_AS
    if cf.get('AnalysisModules', 'AS') == "1":
        p_AS_pool=mp.Pool()
        for sample in Iso_sample:
            p_AS_pool.apply_async(AS,args=(outdir,sample))
    
    #12_UTR
    if cf.get('AnalysisModules', 'UTR') == "1":
        p_UTR=mp.Process(target=UTR,args=(outdir,))
        p_UTR.start()
    # 08_ORF
    if cf.get('AnalysisModules', 'ORF') == "1":
        p_ORF=mp.Process(target=ORF,args=(outdir,cf.get('Genome', 'kingdom')))
        p_ORF.start()
    
    if cf.get('AnalysisModules', 'AS') == "1":
        p_AS_pool.close()
        p_AS_pool.join()
        AS_summary(outdir,Iso_sample)
    if cf.get('AnalysisModules', 'ORF') == "1":
        p_ORF.join()
    if cf.get('AnalysisModules', 'UTR') == "1":
        p_UTR.join()
    ####################################################Step 5 Begin########################################################
    ##############################08_Annotation 08_Novel RSEM Expression DESeq Enrichment
    #08_Annotation
    if cf.get('AnalysisModules', 'Annotation') == "1":
        p_Annotation=mp.Process(target=Annotation,args=(outdir,))
        p_Annotation.start()
        # Annotation(outdir)
    #09_Expression
    if cf.get('AnalysisModules', 'Expression') == "1":
        P_Expression=mp.Pool(processes=1)
        P_Expression.apply_async(RSEM_index,args=(outdir,))
        P_Expression.apply_async(RSEM,args=(outdir,),kwds=RNA_sample)
        P_Expression.apply_async(Expression,args=(outdir,))

    if cf.get('AnalysisModules', 'Annotation') == "1":
        p_Annotation.join()
    if cf.get('AnalysisModules', 'Expression') == "1":
        P_Expression.close()
        P_Expression.join()

    #08_Novel
    if cf.get('AnalysisModules', 'Novel') == "1":
        p_novel=mp.Process(target=Novel,args=(outdir,))
        p_novel.start()
    #13_LncRNA
    if cf.get('AnalysisModules', 'LncRNA') == "1":
        p_lncRNA=mp.Process(target=LncRNA,args=(outdir,))
        p_lncRNA.start()

    if cf.get('AnalysisModules', 'DEG') == "1":
        DESeq(outdir)
        Enrichment(outdir)
    if cf.get('AnalysisModules', 'APA') == "1":
        p_APA_pool.close()
        p_APA_pool.join()
        APA_summary(outdir,Iso_sample)    
    if cf.get('AnalysisModules', 'report') == "1":
        report(outdir,Iso_sample,**RNA_sample)
        
    
        
        
        
    #map_summary
        # map_summary_cmd=f'perl {scriptDir}/03_Map/map_summary.pl -i {outdir}/03_Map/ -o {outdir}/03_Map/map_summary.txt'
    # LncRNA(outdir)


