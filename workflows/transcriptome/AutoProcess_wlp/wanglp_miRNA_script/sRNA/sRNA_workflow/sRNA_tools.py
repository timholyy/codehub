#! /usr/bin/ython
# -*- coding:utf-8 -*- 
import multiprocessing
import time
import os
import sys
import re
import argparse
import HTSeq
import commands
import urllib
import urllib2
import glob


SCRIPTS_PATH = '/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/wanglp_miRNA_script/sRNA/sRNA_workflow'
RS = '/PERSONALBIO/work/transcriptome/t00/software/local/bin/Rscript'
DE_analysis = "/PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl"
miRbase21_PATH = "/PERSONALBIO/work/transcriptome/Datum/Database/miRBase22//"
mireap_PATH = "/PERSONALBIO/work/transcriptome/t00/software/biosoftware/mireap/mireap_0.2/bin/mireap.pl"
Rfam = "/PERSONALBIO/work/transcriptome/Datum/Database/Rfam13"


#SCRIPTS_PATH = '/home/R05/bin/miRNA/sRNA/sRNA_workflow'
#RS = '/usr/local/bin/Rscript'
#DE_analysis = "/home/R01/YZ_data_software/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl"
#miRbase21_PATH = "/home/R05/Database/miRBase22/"
#mireap_PATH = "/software/mireap/mireap_0.2/bin/mireap.pl"
#Rfam = "/home/R05/Database/Rfam13/"


#SCRIPTS_PATH = '/home/transcriptome/Work/wanglp/script/script_flzx'
#RS = '/usr/bin/Rscript'
#DE_analysis = '/home/bio_software/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl'
#miRbase21_PATH = '/home/transcriptome/Database/miRBase21/'
#mireap_PATH = '/home/transcriptome/software/mireap_0.2/bin/mireap.pl'
#Rfam = '/home/transcriptome//Database/Rfam11'


#SCRIPTS_PATH = '/home/transcriptome/work/flzx/scripts/sRNA/'
#RS = '/usr/lib/R/bin/Rscript'
#DE_analysis = '/home/transcriptome/software/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl'
#miRbase21_PATH = '/home/transcriptome/database/miRBase21/'
#mireap_PATH = '/home/transcriptome/software/mireap_0.2/bin/mireap.pl'
#Rfam = '/home/transcriptome/database/Rfam11/'

class Config(object):

    raw_data_path_dict = {}
    groups_dict = {}
    mirdeep2id_dict = {}
    clean_data_path_dict = {}
    adapter = 'AGATCGGAA'
    quality_th = 20
    length_th1 = 18
    length_th2 = 36
    filter_raw_data_out = './'

    def __init__(self, sample_list):
        self.sample_list = sample_list

def Time():
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())

def excute(cmd, log_file):
    with open(log_file, 'a') as f:
        f.write('%s: %s\n' % (Time(), cmd))
    os.system(cmd)


def getargs():
    parser = argparse.ArgumentParser(formatter_class = argparse.RawTextHelpFormatter)
    parser.add_argument('config', help = '''config file format:
SampleID\tPath\tGroup\tmirdeep2ID\tclean data path(optional)
if one sample belongs to more than one group, separate by ";", eg. G1;G2;G3''')
    parser.add_argument('--type', help = 'generic or plant')
    parser.add_argument('--species', help = '')
    parser.add_argument('--thr_letter', help = 'eg. hsa mmu')
    parser.add_argument('-a', default = 'AGATCGGAA', help = '''adapter sequence used to clip adapter
default is AGATCGGAA''')
    parser.add_argument('-o', help = '''output directory''')
    parser.add_argument('--quality_th', default = 20, help = '''quality threahold
default is 20''')    
    parser.add_argument('--length_th1', default = 18, help = '''discard reads shorter than int nts
default is 18''')
    parser.add_argument('--length_th2', default = 36, help = '''discard reads longer than int nts
default is 36''')
    parser.add_argument('-g', help = 'GTF file')
    parser.add_argument('-b', help = 'bowtie index prefix')
    parser.add_argument('-f', help = 'Reference file, fasta format')
    parser.add_argument('-m', help = 'miRNA sequences from miRBase')
    parser.add_argument('-p', help = 'miRNA precursor sequences from miRBase')
    parser.add_argument('--piRNA', help = '''''')
    parser.add_argument('--repeat', nargs = 3, help = '''repeat sequence related file, downloaded from mysql of ensembl
the order is:
repeat_consensus.txt
repeat_feature.txt
seq_region.txt''')
    parser.add_argument('--contrasts', help = 'file (tab-delimited) containing the pairs of sample comparisons to perform.')
    parser.add_argument('--target_gene', help = ' ')
    parser.add_argument('--anno', help = 'gene GO and KO information')
    parser.add_argument('--conservation', nargs = '*', help = 'fasta format')
    return parser.parse_args()

def test_args(args):
    pass

def group_sample(path):
    #建立输入文件第一列与第二列的对应关系，存储在字典d中，d的key为第一列，value为相应的第二列元素组成的list。
    #返回d
    f = open(path, 'r')
    d = {}
    for line in f.readlines():
        line = line.strip()
        temp = re.split('\t| +', line)
        if(d.has_key(temp[0])):
            d[temp[0]].append(temp[1])
        else:
            d[temp[0]] = []
            d[temp[0]].append(temp[1])
    f.close
    return d

def plot_venn(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'venn.log'
    split_unique_cmd = 'perl %s/sRNA_split_unique_reads.pl %s %s' % (SCRIPTS_PATH, 
                                                                     config.config_path, 
                                                                     config.reads_path)
    excute(split_unique_cmd, log)
    d = group_sample(config.DE_sample_path)
    groups = d.keys()
    if(len(groups) > 5):
        print 'more than 5 groups, venn skip'
        with open(log, 'a') as f:
            f.write('more than 5 groups, venn skip\n')
        return
    pre_cmd = 'perl %s/sRNA_prepare_venn_file.pl' % SCRIPTS_PATH
    for key in groups:
        for sample in d[key]:
            pre_cmd = pre_cmd + ' ' + sample + '_unique.fa'
        pre_cmd = pre_cmd + ' @'
    strinfo = re.compile('@$')
    pre_cmd = strinfo.sub('venn_pre', pre_cmd)
    excute(pre_cmd, log)
    venn_cmd = '%s %s/sRNA_plot_venn_graph.R venn_pre ' % (RS, SCRIPTS_PATH)
    venn_cmd = venn_cmd + ' '.join(groups) + ' ' + '_'.join(groups)
    excute(venn_cmd, log)
    os.chdir(cwd)

def annotate(database, arf, out):

    f_db = open(database, "r")
    db = HTSeq.GenomicArrayOfSets("auto", stranded = True)
    for line in f_db.readlines():
        line = line.strip('\n')
        fields = line.split("\t")
        if(fields[3] <> '.'):
            iv = HTSeq.GenomicInterval(fields[0], int(fields[1]) - 1, int(fields[2]), fields[3])
            db[iv] += fields[4]
        else:
            iv = HTSeq.GenomicInterval(fields[0], int(fields[1]) - 1, int(fields[2]), '+')
            db[iv] += fields[4]
            iv = HTSeq.GenomicInterval(fields[0], int(fields[1]) - 1, int(fields[2]), '-')
            db[iv] += fields[4]
    f_db.close()

    f_o = open(out, 'w')
    f_arf = open(arf, 'r')
    for line in f_arf.readlines():
        line = line.strip('\n')
        fields = line.split('\t')
        iv = HTSeq.GenomicInterval(fields[5], int(fields[7]) - 1, int(fields[8]), fields[10])
        temp = list(db[iv].steps())
        target = temp[0][1]
        if(len(temp) > 1):
            for i in range(1, len(temp)):
                target = target & temp[i][1]
        if(len(target) > 0):
            for i in target:
                f_o.write('%s\t%s\t%s\t%s\t%s\t%s' % (fields[0], 
                                                      fields[5], 
                                                      int(fields[7]), 
                                                      int(fields[8]), 
                                                      fields[10], 
                                                      i))
    f_arf.close()
    f_o.close()

def run_DE(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'DE.log'
    os.system('cp %s .' % config.compare_path)
    os.system('cp %s .' % config.DE_sample_path)
    f_ = open(config.compare_path, 'r')
    compare_groups = f_.readlines()
    f_.close()
    for i in compare_groups:
        ff = open('compare_temp', 'w')
        ff.write(i)
        ff.close()
        DE_command = ('perl %s --matrix %s --method DESeq --samples_file %s --min_rowSum_counts 0 --contrasts %s') % (DE_analysis,
                                                                                                                                    config.expression, 
                                                                                                                                    config.DE_sample_path, 
                                                                                                                                    'compare_temp')
        status, output = commands.getstatusoutput(DE_command)
        with open(log, 'a') as ff:
            ff.write('%s: Try %s\n' % (Time(), DE_command))
        if(status > 0):
            DE_command = DE_command + ' --DESEQ_fitType local'
            status, output = commands.getstatusoutput(DE_command)
            with open(log, 'a') as ff:
                ff.write('%s: Try %s\n' % (Time(), DE_command))
            if(status > 0):
                raise Exception('%s failed!\n' % DE_command)
    for path in glob.glob(r'DESeq*/*.DE_results'):
        label = re.search(r'[^\.]+_vs_[^\.]+',path).group()
        cmd1 = '%s %s/sRNA_plot_volcano_MA_graph.R %s %s' % (RS,
                                                            SCRIPTS_PATH,
                                                            path,
                                                            label)
        excute(cmd1, log)
        cmd2 = '%s %s/sRNA_filter_DE_miRNA.R %s %s >%s_DE.summary' % (RS,
                                                                      SCRIPTS_PATH,
                                                                      path,
                                                                      label,
                                                                      label)
        excute(cmd2, log)

    excute('cat *_DE.summary > all_DE.summary', log)
    excute('cat *_DE_miR_id.txt|sort|uniq > all.DE_miR_id.txt', log)
    extract_fasta_cmd = ('perl %s/extract_fasta.pl all.DE_miR_id.txt %s/mature.fa >all_DE_miR.fa' % (SCRIPTS_PATH,
                                                                                                    miRbase21_PATH))
    excute(extract_fasta_cmd, log)
    config.all_DE_miR_fa = os.path.abspath('all_DE_miR.fa')
    config.all_DE_miR_id = os.path.abspath('all.DE_miR_id.txt')
    os.chdir(cwd)

def sub_enrichment(config, prefix, DE_gene_list):
    log = prefix + '_enrichment.log'
    cmd1 = 'perl %s/DEG/Enrichment_by_genelist.pl -input %s -out_dir %s_result -Annotation %s -slim_type %s' % (SCRIPTS_PATH,
                                                                                                                DE_gene_list,
                                                                                                                prefix,
                                                                                                                config.anno,
                                                                                                                config.type)
    with open(log, 'a') as f:
        f.write('%s: %s\n' % (Time(), cmd1))
    status, output = commands.getstatusoutput(cmd1)
    if(status > 0):
        raise Exception('%s failed!\n' % cmd)
    cmd2 = '%s %s/sRNA_reshape_enrichment_go_output.R %s/go.txt %s %s' % (RS,
                                                                        SCRIPTS_PATH,
                                                                        prefix + '_result',
                                                                        config.type,
                                                                        prefix + '_go.xls')
    excute(cmd2, log)
    cmd3 = '%s %s/sRNA_plot_go_enrichment.R %s %s' % (RS,
                                                    SCRIPTS_PATH,
                                                    prefix + '_go.xls',
                                                    prefix)
    excute(cmd3, log)
    cmd4 = '%s %s/sRNA_reshape_enrichment_kegg_output.R %s/kegg.txt %s' % (RS,
                                                                        SCRIPTS_PATH,
                                                                        prefix + '_result',
                                                                        prefix + '_kegg.xls')
    excute(cmd4, log)
    cmd5 = '%s %s/sRNA_plot_kegg_enrichment.R %s %s' % (RS,
                                                        SCRIPTS_PATH,
                                                        prefix + '_kegg.xls',
                                                        prefix)
    excute(cmd5, log)

def enrichment(config, result_dir, DE_dir, mi2tar):
    #富集分析
    cwd = os.getcwd()
    os.chdir(result_dir)
    pathes = glob.glob(DE_dir + '/*_DE_miR_id.txt')
    pool = multiprocessing.Pool(processes = len(pathes))
    for path in pathes:
        temp, name = os.path.split(path)
        prefix = re.split('_DE', name)[0]
        f = open(path, 'r')
        miRNA_list = f.readlines()
        f.close()
        if(miRNA_list == ['\n']):
            continue
        DE_gene_list_path = prefix + '_DE_gene_list'
        de = open('genelist', 'w')
        for miRNA in miRNA_list:
            miRNA = miRNA.strip('\n')
            if(mi2tar.has_key(miRNA)):
                for gene in mi2tar[miRNA]:
                    de.write(gene + '\n')
        de.close()
        os.system('sort genelist|uniq > %s' % DE_gene_list_path)
        pool.apply_async(sub_enrichment, (config, prefix, DE_gene_list_path))
    pool.close()
    pool.join()
    os.chdir(cwd)

def genome_distribution(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'genome_distribution.log'
    get_chr_id_cmd = 'cut -f 6 %s |uniq|sort|uniq >chromosome_temp' % config.arf_path
    excute(get_chr_id_cmd, log)
    with open(log, 'a') as f:
        f.write('%s: sort chromosome and remove saffold\n' % Time())
    f = open('chromosome_temp', 'r')
    chr_id = f.read()
    f.close()
    chr_id = chr_id.split()
    for i in xrange(len(chr_id)):
        try:
            chr_id[i] = int(chr_id[i])
        except:
            pass
    f = open('chromosome', 'w')
    for i in chr_id:
        i = str(i)
        if(len(i) < 7):
            f.write(i + '\n')
    f.close()
    split_arf_cmd = 'perl %s/sRNA_split_arf.pl %s %s' % (SCRIPTS_PATH,
                                                     config.config_path,
                                                     config.arf_path)
    excute(split_arf_cmd, log)
    for sample in config.raw_data_path_dict.keys():
        plot_cmd = '%s %s/sRNA_plot_distribution_in_genome.R %s %s chromosome' % (RS,
                                                                                  SCRIPTS_PATH,
                                                                                  sample + '.arf',
                                                                                  sample)
        excute(plot_cmd, log)
    os.chdir(cwd)

def miRNA_editing(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = os.path.abspath('miRNA_editing.log')
    cmd1 = 'perl %s/sRNA_split_mrd.pl %s %s' % (SCRIPTS_PATH, config.config_path, config.mrd_path)
    excute(cmd1, log)
    for sample in config.sample_list:
        os.mkdir(sample)
        excute('mv %s_miRBase.mrd %s' % (sample, sample), log)
        os.chdir(sample)
        cmd2 = 'perl %s/sRNA_editing_summary.pl %s_miRBase.mrd %s_miR_editing.txt' % (SCRIPTS_PATH, sample, sample)
        excute(cmd2, log)
        os.chdir('..')
    os.chdir(cwd)

def family(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'family.log'
    cmd = 'perl %s/sRNA_miR_family_analyse.pl %s %s/miFam.dat family.txt' % (SCRIPTS_PATH, config.expressed_pre_path, miRbase21_PATH)
    excute(cmd, log)
    os.chdir(cwd)

def conservation(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'conservation.log'
    temp = ' '.join(config.conservation)
    excute('cat %s > all.fa' % temp, log)
    cmd1 = 'perl %s/sRNA_add_length.pl all.fa >db.fa' % SCRIPTS_PATH
    excute(cmd1, log)
    cmd2 = 'perl %s/sRNA_add_length.pl %s >query.fa' % (SCRIPTS_PATH, config.expressed_miR_fa)
    excute(cmd2, log)
    cmd3 = 'makeblastdb -in db.fa -dbtype nucl'
    excute(cmd3, log)
    cmd4 = 'blastn -query query.fa -db db.fa -word_size 4 -outfmt 6 -max_target_seqs 10 -num_threads 40 -out blast_outn -evalue 0.001'
    excute(cmd4, log)
    cmd5 = 'perl %s/Conservation.pl blast_outn' % SCRIPTS_PATH
    excute(cmd5, log)
    os.chdir(cwd)

def TPM_and_heatmap(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'TPM_and_heatmap.log'
    cmd1 = '%s %s/sRNA_plot_TPM.R %s %s' % (RS,
                                            SCRIPTS_PATH,
                                            config.expression,
                                            config.reads_count_path)
    excute(cmd1, log)
    cmd2 = '%s %s/sRNA_plot_heatmap.R %s TPM.txt' % (RS, SCRIPTS_PATH, config.all_DE_miR_id)
    excute(cmd2, log)
    os.chdir(cwd)
