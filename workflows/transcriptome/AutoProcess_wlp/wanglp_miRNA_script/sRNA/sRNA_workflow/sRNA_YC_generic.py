#! /usr/bin/python
# -*- coding:utf-8 -*- 
import multiprocessing
import time
import os
import sys
import re
import argparse
import glob
import commands
import urllib
import urllib2
import sRNA_tools
import filter_data
from psRNATarget import psRNATarget
from annotate_using_HTSeq import annotate
 
def map_to_genome(config):
    '''去冗余，基因组比对'''
    mapper_command = 'mapper.pl %s -d -e -h -l 18 -m -r 10 -p %s -s reads_collapsed.fa -t reads_collapsed_vs_genome.arf -v -n -o 40' % (config.config_mirdeep2, config.b)
    #mapper_command = 'cp ../all_test11/reads_collapsed* .'
    status, output = commands.getstatusoutput(mapper_command)
    if(status > 0):
        raise Exception('%s failed!\n' % mapper_command)
    config.reads_path = os.path.abspath('reads_collapsed.fa')
    config.arf_path = os.path.abspath('reads_collapsed_vs_genome.arf')

def cal_exp(config, result_dir):
    '''miRNA表达量计算'''
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'cal_exp.log'
    quantifier_command = 'quantifier.pl -p %s -m %s -r %s' % (config.precursor_path,
                                                              config.mature_path, 
                                                              config.reads_path)
    #后续分析依赖于miRNAs_expressed_all_samples_*.csv，不需要等quantifier完全结束
    def quantifier(cmd):
        status, output = commands.getstatusoutput(cmd)
        with open(log, 'a') as f:
            f.write('%s: %s\n' % (sRNA_tools.Time(), cmd))
        if(status > 0):
            raise Exception('%s failed!\n' % cmd)
    quantifier_proc = multiprocessing.Process(target = quantifier, args = (quantifier_command,))
    quantifier_proc.start()
    quantifier_proc.join()
    while not glob.glob(r'miRNAs_expressed_all_samples_*.csv'):
        pass
    #3 output files, file 'expression' is required by DE analyse, file 'expressed_miR', 'expressed_pre'
    cmd1 = ('%s %s/sRNA_prepare_file_for_DE.R '
               'miRNAs_expressed_all_samples_*.csv %s') % (sRNA_tools.RS, 
                                                           sRNA_tools.SCRIPTS_PATH, 
                                                           config.config_path)
    sRNA_tools.excute(cmd1, log)
    cmd2 = 'perl %s/extract_fasta.pl expressed_miR %s >expressed_miR.fa' % (sRNA_tools.SCRIPTS_PATH, config.mature_path)
    sRNA_tools.excute(cmd2, log)
    config.expressed_miR_fa = os.path.abspath('expressed_miR.fa')
    cmd3 = '%s %s/sRNA_plot_bias.R expressed_miR.fa' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH)
    sRNA_tools.excute(cmd3, log)
    config.expression = os.path.abspath('expression')
    config.miR_anno_path = os.path.abspath('expression_analyses/expression_analyses*/reads_collapsed.fa_mapped.arf')
    config.mrd_path = os.path.abspath('expression_analyses/expression_analyses*/miRBase.mrd')
    config.expressed_pre_path = os.path.abspath('expressed_pre')
    os.chdir(cwd)

def target_predict_generic(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'target_predict_generic.log'
    sRNA_tools.excute('perl %s/sRNA_format_3UTR.pl %s > target.fa' % (sRNA_tools.SCRIPTS_PATH, config.target_gene), log)
    miranda_cmd = 'miranda %s target.fa -strict -out miranda.out' % config.all_DE_miR_fa
    #miranda_cmd = 'cp ~/work/flzx/small_RNA/test_project/miranda.out .'
    sRNA_tools.excute(miranda_cmd, log)
    sRNA_tools.excute('grep ">>" miranda.out |sed "s/>>//g" >target_gene.txt', log)
    sRNA_tools.excute('grep ">" miranda.out|sed "s/>>/@/g"|grep ">"|sed "s/>//g" >target_site.txt', log)
    d = sRNA_tools.group_sample('target_gene.txt')
    os.chdir(cwd)
    return d

def piRNA_annotation(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'piRNA.log'
    with open(log, 'a') as f:
        f.write('%s: annotating\n' % sRNA_tools.Time())
    annotate(config.piRNA, config.arf_path, 'piRNA_annotation.txt')
    config.piR_anno_path = os.path.abspath('piRNA_annotation.txt')
    split_result_cmd = 'perl %s/sRNA_split_annotation_result.pl %s piRNA_annotation.txt piRNA' % (sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(split_result_cmd, log)
    summary_cmd = '%s %s/sRNA_piR_or_novel_annotation_summary.R %s piRNA_annotation.txt piR' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(summary_cmd, log)
    os.chdir(cwd)

def ncRNA_annotation(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'ncRNA.log'
    cmd1 = 'grep -P "\\tgene\\t" %s|grep -P "snRNA|snoRNA|rRNA|tRNA" >ncRNA_gtf' % config.gtf
    sRNA_tools.excute(cmd1, log)
    cmd2 = 'cut -f 1,4,5,7,9 ncRNA_gtf >ncRNA.database_temp'
    sRNA_tools.excute(cmd2, log)
    #tRNA的注释信息不在GTF文件中，由ensembl perl api 提取
    cmd3 = 'perl %s/sRNA_extract_tRNA_annotation_through_ensembl_api.pl %s >tRNAscan' % (sRNA_tools.SCRIPTS_PATH, config.species)
    #cmd3 = 'cp /home/transcriptome/work/flzx/small_RNA/test_project/t5/ncRNA_annotation/tRNAscan .'
    sRNA_tools.excute(cmd3, log)
    cmd4 = 'cat ncRNA.database_temp tRNAscan > ncRNA.database'
    sRNA_tools.excute(cmd4, log)
    os.system('rm ncRNA.database_temp')
    annotate('ncRNA.database', config.arf_path, 'ncRNA_annotation.txt')
    with open(log, 'a') as f:
        f.write('%s: annotating\n' % sRNA_tools.Time())
    split_result_cmd = 'perl %s/sRNA_split_annotation_result.pl %s ncRNA_annotation.txt ncRNA' % (sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(split_result_cmd, log)
    summary_cmd = '%s %s/sRNA_ncRNA_summary.R %s ncRNA_annotation.txt' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(summary_cmd, log)
    config.ncRNA_anno_path = os.path.abspath('ncRNA_annotation.txt')
    os.chdir(cwd)

def novel_miRNA_predict(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = os.path.abspath('novel_miRNA.log')
    temp = ' '.join([config.miR_anno_path, config.ncRNA_anno_path])
    if config.piRNA:
        temp = temp + ' ' + config.piR_anno_path
    cmd1 = 'cat %s |cut -f 1|sort|uniq > all_known_id' % temp
    sRNA_tools.excute(cmd1, log)
    cmd2 = 'perl %s/sRNA_prepare_files_for_mireap.pl all_known_id %s' % (sRNA_tools.SCRIPTS_PATH, 
                                                                         config.arf_path)
    sRNA_tools.excute(cmd2, log)
    cmd3 = 'perl %s -i mireap.fa -m mireap.map -r %s -o mireap_out -t %s' % (sRNA_tools.mireap_PATH,
                                                                             config.f,
                                                                             config.thr_letter)
    sRNA_tools.excute(cmd3, log)
    os.chdir('mireap_out')
    cmd4 = "perl %s/sRNA_extract_novel_precursor.pl mireap-%s.aln >novel_precursor.fa" % (sRNA_tools.SCRIPTS_PATH, config.thr_letter)
    sRNA_tools.excute(cmd4, log)
    cmd5 = r'''cat mireap-*.gff |awk '{if($3~/^mature/) print $9}'|sed 's/;/ /g'|awk '{print $1,$4}'|sed 's/ID=/>/'|sed 's/Seq=//'|awk '{print $1,"\n",$2}'|sed 's/ //'>novel_mature.fa'''
    sRNA_tools.excute(cmd5, log)
    os.mkdir('structure')
    os.chdir('structure')
    cmd6 = "RNAfold <../novel_precursor.fa >../structure.txt"
    sRNA_tools.excute(cmd6, log)
    os.chdir('../')
    cmd7 = '%s %s/sRNA_filter_novel_miRNA_according_MFEI.R structure.txt 0.85' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH)
    sRNA_tools.excute(cmd7, log)
    cmd8 = 'perl %s/sRNA_novel_miR_annotation.pl MFEI_0.85.id mireap-*.aln > novel_annotation.txt' % sRNA_tools.SCRIPTS_PATH
    sRNA_tools.excute(cmd8, log)
    cmd9 = '%s %s/sRNA_piR_or_novel_annotation_summary.R %s novel_annotation.txt novel' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(cmd9, log)
    split_result_cmd = 'perl %s/sRNA_split_annotation_result.pl %s novel_annotation.txt novel' % (sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(split_result_cmd, log)
    summary_cmd = '%s %s/sRNA_piR_or_novel_annotation_summary.R %s novel_annotation.txt novel' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(summary_cmd, log)
    config.novel_anno_path = os.path.abspath('novel_annotation.txt')
    os.chdir(cwd)

def all_annotation(config, result_dir):
    cwd = os.getcwd()
    os.chdir(result_dir)
    log = 'all_annotation.log'
    if config.piRNA:
        cmd1 = 'perl %s/sRNA_all_annotation_generic.pl %s %s %s %s %s all_annotation.txt' % (sRNA_tools.SCRIPTS_PATH,
                                                                                    config.reads_path, 
                                                                                    config.miR_anno_path, 
                                                                                    config.piR_anno_path, 
                                                                                    config.ncRNA_anno_path, 
                                                                                    config.novel_anno_path)
    else:
        cmd1 = 'perl %s/sRNA_all_annotation_generic.pl %s %s %s %s %s all_annotation.txt' % (sRNA_tools.SCRIPTS_PATH,
                                                                                    config.reads_path, 
                                                                                    config.miR_anno_path, 
                                                                                    'none', 
                                                                                    config.ncRNA_anno_path, 
                                                                                    config.novel_anno_path)
    sRNA_tools.excute(cmd1, log)
    cmd2 = '%s %s/sRNA_plot_all_annotation_result.R %s all_annotation.txt' % (sRNA_tools.RS,
                                                                              sRNA_tools.SCRIPTS_PATH,
                                                                              config.config_path)
    sRNA_tools.excute(cmd2, log)
    cmd3 = '%s %s/sRNA_all_annotation_summary.R %s all_annotation.txt' % (sRNA_tools.RS,
                                                                          sRNA_tools.SCRIPTS_PATH,
                                                                          config.config_path)
    sRNA_tools.excute(cmd3, log)
    cmd4 = 'perl %s/sRNA_split_annotation_result.pl %s all_annotation.txt all' % (sRNA_tools.SCRIPTS_PATH, config.config_path)
    sRNA_tools.excute(cmd4, log)
    os.chdir(cwd)

def main():

    #构建参数对象config
    
    args = sRNA_tools.getargs()
    f = open(args.config, 'r')
    lines = f.readlines()
    f.close()
    sample_list = []
    raw_data_path_dict = {}
    groups_dict = {}
    mirdeep2id_dict = {}
    clean_data_path_dict = {}
    filtered = False
    for line in lines:
        line = line.strip('\n')
        temp = re.split(' +|\t', line)
        sample_list.append(temp[0])
        raw_data_path_dict[temp[0]] = os.path.abspath(temp[1])
        groups_dict[temp[0]] = temp[2]
        mirdeep2id_dict[temp[0]] = temp[3]
        if(len(temp) > 4):
            clean_data_path_dict[temp[0]] = temp[4]
            filtered = True
            reads_count_path = os.path.join(os.path.split(temp[4])[0], 'reads_count.summary')
    config = sRNA_tools.Config(sample_list)
    config.raw_data_path_dict = raw_data_path_dict
    config.groups_dict = groups_dict
    config.mirdeep2id_dict = mirdeep2id_dict
    if filtered:
        config.clean_data_path_dict = clean_data_path_dict
    config.adapter = args.a
    config.quality_th = args.quality_th
    config.length_th1 = args.length_th1
    config.length_th2 = args.length_th2
    config.o = os.path.abspath(args.o)
    config.mature_path = os.path.abspath(args.m)
    config.precursor_path = os.path.abspath(args.p)
    config.compare_path = os.path.abspath(args.contrasts)
    config.config_path = os.path.abspath(args.config)
    config.type = args.type
    config.target_gene = os.path.abspath(args.target_gene)
    config.anno = os.path.abspath(args.anno)
    config.b = os.path.abspath(args.b)
    config.f = os.path.abspath(args.f)
    config.gtf = os.path.abspath(args.g)
    config.conservation = []
    for i in args.conservation:
        config.conservation.append(os.path.abspath(i))
    if args.piRNA:
        config.piRNA = args.piRNA
    else:
        config.piRNA = False
    if args.species:
        config.species = args.species
    else:
        raise Exception('option --species is required')
    if args.thr_letter:
        config.thr_letter = args.thr_letter
    else:
        raise Exception('three letter label is required')
    #########################################################
    #测试输出路径是否已经存在
    if(os.path.exists(config.o)):
        raise Exception('output dir has already existed')
    else:
        os.mkdir(config.o)

    ##########################################################
    #若配置文件第五列为cleandata的路径，运行过filter_rawdata.py的
    #会自动添加第五列。若无第五列则首先过滤数据
    os.chdir(config.o)
    log = os.path.abspath('main.log')
    if(not filtered):
        with open(log, 'a') as flog:
            flog.write('%s: filter raw data\n' % sRNA_tools.Time())
        all_out = config.o
        config.o = os.path.abspath(os.path.join(all_out, 'cleandata'))
        filter_data.assign_task(config)
        reads_count_path = os.path.abspath(os.path.join(config.o, 'reads_count.summary'))
        for i in config.sample_list:
            config.clean_data_path_dict[i] = os.path.abspath(os.path.join(config.o, i + '.fq'))
        config.o = all_out
    else:
        with open(log, 'a') as flog:
            flog.write('%s: raw data has been filtered, skip filter process\n' % sRNA_tools.Time())
    config.reads_count_path = reads_count_path

    ############################################################
    #输出mirdeep2的配置文件
    f = open('config_mirdeep2', 'w')
    for i in config.sample_list:
        f.write('%s\t%s\n' % (config.clean_data_path_dict[i], config.mirdeep2id_dict[i]))
    f.close()
    config.config_mirdeep2 = os.path.abspath('config_mirdeep2')
    with open(log, 'a') as flog:
        flog.write('%s: generate config_mirdeep2, path %s\n' % (sRNA_tools.Time(), config.config_mirdeep2))

    ###############################################################
    #输出差异分析的分组文件sample
    f = open('sample', 'w')
    for i in config.sample_list:
        temp = re.split(';', config.groups_dict[i])
        for j in temp:
            f.write('%s\t%s\n' % (j, i))
    f.close()
    config.DE_sample_path = os.path.abspath('sample')
    with open(log, 'a') as flog:
        flog.write('%s: generate sample file for DE analysis, path %s\n' % (sRNA_tools.Time(), config.DE_sample_path))

    ###############################################################
    #基因组比对
    with open(log, 'a') as flog:
        flog.write('%s: map reads to genome\n' % sRNA_tools.Time())
    map_to_genome(config)

    #表达量分析
    with open(log, 'a') as flog:
        flog.write('%s: calculate expression\n' % sRNA_tools.Time())
    os.mkdir('expression')
    cal_exp(config, 'expression')
    
    #venn graph
    with open(log, 'a') as flog:
        flog.write('%s: plot venn graph\n' % sRNA_tools.Time())
    os.mkdir ('Venn')
    venn_proc = multiprocessing.Process(target = sRNA_tools.plot_venn, args = (config, 'Venn'))
    venn_proc.start()

    #genome distribution
    with open(log, 'a') as flog:
        flog.write('%s: plot distribution graph\n' % sRNA_tools.Time())
    os.mkdir('Distribution')
    distri_proc = multiprocessing.Process(target = sRNA_tools.genome_distribution, args = (config, 'Distribution'))
    distri_proc.start()

    #piRNA annotation
    if config.piRNA:
        with open(log, 'a') as flog:
            flog.write('%s: annotate piRNA\n' % sRNA_tools.Time())
        os.mkdir('piRNA_annotation')
        piRNA_annotation(config, 'piRNA_annotation')

    #ncRNA annotation
    with open(log, 'a') as flog:
        flog.write('%s: annotate ncRNA\n' % sRNA_tools.Time())
    os.mkdir('ncRNA_annotation')
    ncRNA_annotation(config, 'ncRNA_annotation')

    #novel miRNA
    with open(log, 'a') as flog:
        flog.write('%s: predict novel miRNA\n' % sRNA_tools.Time())
    os.mkdir('novel_miRNA')
    novel_miRNA_predict(config, 'novel_miRNA')

    #all annotation
    with open(log, 'a') as flog:
        flog.write('%s: merge annotation results above\n' % sRNA_tools.Time())
    os.mkdir('all_annotation')
    all_anno_proc = multiprocessing.Process(target = all_annotation, args = (config, 'all_annotation'))
    all_anno_proc.start()

    #miRNA editing
    with open(log, 'a') as flog:
        flog.write('%s: miRNA editing\n' % sRNA_tools.Time())
    os.mkdir('miRNA_editing')
    editing_proc = multiprocessing.Process(target = sRNA_tools.miRNA_editing, args = (config, 'miRNA_editing'))
    editing_proc.start()

    #family analyse
    with open(log, 'a') as flog:
        flog.write('%s: family analysis\n' % sRNA_tools.Time())
    os.mkdir('family')
    family_proc = multiprocessing.Process(target = sRNA_tools.family, args = (config, 'family'))
    family_proc.start()

    #conservation
    with open(log, 'a') as flog:
        flog.write('%s: conserrvation analysis\n' % sRNA_tools.Time())
    os.mkdir('conservation')
    conservation_proc = multiprocessing.Process(target = sRNA_tools.conservation, args = (config, 'conservation'))
    conservation_proc.start()

    #差异分析
    with open(log, 'a') as flog:
        flog.write('%s: DE analysis\n' % sRNA_tools.Time())
    os.mkdir('DE_analysis')
    config.DE_dir = os.path.abspath('DE_analysis')
    sRNA_tools.run_DE(config, 'DE_analysis')

    #TPM_and_heatmap
    with open(log, 'a') as flog:
        flog.write('%s: plot TPM and heatmap graph\n' % sRNA_tools.Time())
    os.mkdir('TPM_and_heatmap')
    TPM_and_heatmap_proc = multiprocessing.Process(target = sRNA_tools.TPM_and_heatmap, args = (config, 'TPM_and_heatmap'))
    TPM_and_heatmap_proc.start()

    #靶基因预测
    with open(log, 'a') as flog:
        flog.write('%s: predict target gene\n' % sRNA_tools.Time())
    os.mkdir('Target_gene_predict')
    mi2tar = target_predict_generic(config, 'Target_gene_predict')
    os.mkdir('Enrichment')
    sRNA_tools.enrichment(config, 'Enrichment', config.DE_dir, mi2tar)
    
if __name__ == '__main__':
    main()