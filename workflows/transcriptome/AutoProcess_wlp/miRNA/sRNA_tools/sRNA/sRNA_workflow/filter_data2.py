#! /usr/bin/python
# -*- coding:utf-8 -*- 
import multiprocessing
import time
import os
import sys
import re
import argparse
import commands
import sRNA_tools

def get_reads_count_from_fq(file_path):
    command = 'wc -l %s' % file_path
    line, useless = os.popen(command).read().split()
    line = int(line)
    return(line / 4)

def filter_raw_data(raw_data_path,
                    sample_id,
                    adapter,
                    quality_th = 20,
                    length_th1 = 18,
                    length_th2 = 36,
                    out_dir = './'):
    raw_data_path = os.path.abspath(raw_data_path)
    os.chdir(out_dir)
    log = open('%s_filter_data.log_temp' % sample_id, 'w')
    clip_adapter = 'perl %s/sRNA_clip_adapter.pl %s %s %s' % (sRNA_tools.SCRIPTS_PATH, 
                                                                raw_data_path, 
                                                                adapter, 
                                                                sample_id)
    log.write('%s %s\n' % (sRNA_tools.Time(), clip_adapter))
    os.system(clip_adapter)

    quality_filter = 'perl %s/sRNA_quality_filter.pl %s_trimed.fq %s %s %s %s' % (sRNA_tools.SCRIPTS_PATH, 
                                                                                sample_id, 
                                                                                sample_id, 
                                                                                quality_th, 
                                                                                length_th1, 
                                                                                length_th2)
    log.write('%s %s\n' % (sRNA_tools.Time(), quality_filter))
    os.system(quality_filter)

    length_summary = 'perl %s/sRNA_length_summary.pl %s.fq > %s.count' % (sRNA_tools.SCRIPTS_PATH, 
                                                                                sample_id, 
                                                                                sample_id)
    log.write('%s %s\n' % (sRNA_tools.Time(), length_summary))
    os.system(length_summary)

    reads_length_distribution_plot = '%s %s/sRNA_plot_length_distribution.R %s.count %s' % (sRNA_tools.RS, 
                                                                                            sRNA_tools.SCRIPTS_PATH, 
                                                                                            sample_id, 
                                                                                            sample_id)
    log.write('%s %s\n' % (sRNA_tools.Time(), reads_length_distribution_plot))
    os.system(reads_length_distribution_plot)
    log.write('%s %s done\n' % (sRNA_tools.Time(), sample_id))
    log.close()

    read_count_summary = open('%s_read_count.summary_temp' % sample_id, 'w')
    read_count_summary.write('%s\t%s\t%s\n' % (sample_id, 
                                                get_reads_count_from_fq(raw_data_path), 
                                                get_reads_count_from_fq('%s.fq' % sample_id)))
    read_count_summary.close()

def assign_task(config):
    if(not config.raw_data_path_dict):
        raise Exception('raw data pathes are wrong')
    print config.o
    try:
        os.mkdir(config.o)
    except OSError, e:
        raise e

    # log = open('%s/filter_data.log_head' % config.o, 'w')
    # log.write('Process begins at %s\n' % sRNA_tools.Time())
    # log.write('adapter:%s\n' % config.adapter)
    # log.close()
    # read_count_summary = open('%s/read_count.summary_head' % config.o, 'w')
    # read_count_summary.write("Length\traw reads\tclean reads\n")
    # read_count_summary.close()

    # pool = multiprocessing.Pool(processes = len(config.sample_list))
    # for sample, path in config.raw_data_path_dict.items():
        # pool.apply_async(filter_raw_data, (path, 
                                           # sample, 
                                           # config.adapter, 
                                           # config.quality_th,
                                           # config.length_th1,
                                           # config.length_th2,
                                           # config.o))
    # pool.close()
    # pool.join()
    # org_wd = os.getcwd()
    # os.chdir(config.o)
    # all_len_dis_cmd = '%s %s/sRNA_plot_all_length_distribution.R %s .' % (sRNA_tools.RS, sRNA_tools.SCRIPTS_PATH, config.config_path)
    # os.system(all_len_dis_cmd)
    # os.system('cat filter_data.log_head *.log_temp > filter_data.log;rm *.log_temp filter_data.log_head')
    # log = open('filter_data.log', 'a')
    # log.write('%s %s\n' % (sRNA_tools.Time(), all_len_dis_cmd))
    # log.write("Process ends at %s\n" % sRNA_tools.Time())
    # log.close()
    # os.system('cat read_count.summary_head *.summary_temp > reads_count.summary;rm *.summary_temp read_count.summary_head')

    # os.chdir(org_wd)
    print 'data filter finished'

def main():
    args = sRNA_tools.getargs()
    f = open(args.config, 'r')
    lines = f.readlines()
    f.close()
    sample_list = []
    raw_data_path = {}
    for line in lines:
        line = line.strip('\n')
        temp = re.split(' +|\t', line)
        sample_list.append(temp[0])
        #raw_data_path[temp[0]] = os.path.abspath(temp[1])
	raw_data_abspath = os.path.abspath(temp[1])
        if os.path.splitext(raw_data_abspath)[1] == '.gz':
                gunzip_cmd='gunzip -c %s > %s' %(raw_data_abspath,os.path.splitext(raw_data_abspath)[0])
                os.system(gunzip_cmd)
                raw_data_path[temp[0]] = os.path.splitext(raw_data_abspath)[0]
        else:
                raw_data_path[temp[0]] = raw_data_abspath

    config = sRNA_tools.Config(sample_list)
    config.raw_data_path_dict = raw_data_path
    config.adapter = args.a
    config.quality_th = args.quality_th
    config.length_th1 = args.length_th1
    config.length_th2 = args.length_th2
    config.o = os.path.abspath(args.o)
    config.config_path = os.path.abspath(args.config)
    assign_task(config)
    
    # #add clean data path to config file
    # f = open(args.config, 'w')
    # for line in lines:
        # line = line.strip('\n')
        # temp = re.split(' +|\t', line)
        # clean_data_path = os.path.abspath(os.path.join(args.o, temp[0] + '.fq'))
        # f.write('%s\t%s\n' % (line, clean_data_path))
    # f.close()


if __name__ == '__main__':
    main()
