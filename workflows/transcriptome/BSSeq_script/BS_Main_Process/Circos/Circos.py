import optparse
import os,sys
import configparser
from collections import defaultdict
import yaml

group_info = defaultdict(list)

scriptDir=os.path.dirname(os.path.realpath(__file__))

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)

# 获取样品分组字典
def Sample_Group(group_file):
    sample_list=[]
    with open(group_file,'r') as f:
        for line in f.readlines():
            lines = line.strip().split("\t")
            group_info[lines[0]].append(lines[1])
            sample_list.append(lines[1])
        return group_info,sample_list

# 获取染色体信息
def chr(chr_file):
    chr_list=[]
    with open(chr_file,'r') as f:
        for line in f.readlines():
            chr_list.append(line.strip())
    chr_list.sort()
    chr_str = ",".join(chr_list)
    return chr_str


# circos plot 配置文件
def write_conf(sample_list,ref_ini,circos_Methyl_dir,ref_cf):
    
    
    chr_str=chr(ref_cf['chr_list'])
    gc_rate=ref_cf['GC_rate']
    karyotype=ref_cf['karyotype']
    gene_plus=ref_cf['gene_plus']
    gene_negative=ref_cf['gene_negative']
    plot_sample_list=[]
    conf_head=f"""karyotype = {karyotype}
chromosomes_units = 1000000
chromosomes_display_default = yes
chromosomes =  {chr_str}
chromosomes_order = {chr_str}

<ideogram>

<spacing>
default = 0.005r
</spacing>

radius = 0.80r
thickness = 10p
fill = no
stroke_color = black
stroke_thickness = 2p

show_label       = yes
label_radius     = dims(ideogram,radius)+120p 
label_size       = 24
label_parallel   = yes

</ideogram>

show_ticks          = yes
show_tick_labels    = yes  
  
<ticks>  
radius           = dims(ideogram,radius_outer) 
color            = black
thickness        = 2p  
multiplier       = 1e-6
format           = %d 

<tick>
spacing        = 2u
size           = 10p
color          = grey
</tick>

<tick>  
spacing        = 20u
size           = 15p
show_label     = yes
label_size     = 20p
label_offset   = 10p
format         = %d
suffix         = M
</tick>

</ticks>

<plots>

<plot>
type           = histogram
file           = {gc_rate}
r1             = 0.95r
r0             = 0.85r
fill_color     = blue
thickness      = 0
extend_bin     = no
</plot>
"""
    conf_tail=f"""</plots>

<image>
<<include etc/image.conf>>
</image>

<highlights>
<highlight>
file       = {gene_negative}
r0         = 0.95r
r1         = 0.97r
z          = 5
fill_color = green
</highlight>
<highlight>
file       = {gene_plus}
r0         = 0.97r
r1         = 0.99r
z          = 5
fill_color = red
</highlight>
</highlights>

<<include colors_fonts_patterns.conf>>
<<include housekeeping.conf>>
"""
    if len(sample_list) <= 8:
        size = 0.1
    elif len(sample_list) <= 12:
        size = 0.07
    elif len(sample_list) <= 16:
        size = 0.05
    else:
        print(f"sample number is more than {len(sample_list)};select 16 samples to plot\n")
        sample_list=sample_list[0:16]
        size = 0.05
    r1 = 0.85
    r0 = r1 - size

    for sample in sample_list:
        sample_plot=f"""
<plot>
type           = histogram
file           = {circos_Methyl_dir}/{sample}/1D.Methyl.stranded.Cov.txt
r1             = {r1}r
r0             = {r0}r
fill_color     = purple,orange
thickness      = 0
extend_bin     = no
</plot>

"""
        plot_sample_list.append(sample_plot)
        r1 -= size
        r0 -= size
    conf_all=conf_head+"\n"+"\n".join(plot_sample_list)+"\n"+conf_tail
    return conf_all

# 每个组画圈图
def main(group_file,ref_ini,Methyl_sorted_dir,outdir):
    f_ref=open(ref_ini,"r")
    cont=f_ref.read()
    f_ref.close()
    ref_cf=yaml.load(cont)
    
    
    group_info, sample_list = Sample_Group(group_file)
    sample_list = list(set(sample_list))
    make_dir(outdir+"/conf")
    with open(f"{outdir}/sample_stat.sh","w") as fw:
        for sample in sample_list:
            fw.write(f"sh  {scriptDir}/stat.sh {sample} {Methyl_sorted_dir} {outdir} {ref_cf['genome_sorted_bed']}\n")
    
    os.system(f"Quick_Sbatch.pl -i {outdir}/sample_stat.sh  -n 2  -o {outdir}/LOG")
    
    os.system(f"cp -r {scriptDir}/conf/* {outdir}/conf/ ")
    cmd="""circos -conf conf/circos.conf"""
    with open(outdir+"/conf/circos.conf","w") as f:
        circos_Methyl_dir=f'{outdir}'
        f.write(write_conf(sample_list,ref_ini,circos_Methyl_dir,ref_cf))
    with open(outdir+"/plot.sh","w") as s:
        s.write(f"cd {outdir}/\n{cmd}")
    os.system(f"sh {outdir}/plot.sh")
    print(f"sh {outdir}/plot.sh")
    
    #画每个组的circos
    # for group in group_info.keys():
    #     make_dir(f"{outdir}/{group}/conf")
    #     os.system(f"cp -r {scriptDir}/* {outdir}/{group}/conf/ ")
    #     with open(f"{outdir}/{group}/conf/circos.conf", "w") as f:
    #         f.write(write_conf(group_info[group],ref_ini,circos_Methyl_dir,ref_cf))
    #     with open(f"{outdir}/{group}/plot.sh", "w") as s:
    #         s.write(f"cd {outdir}/{group}/\n{cmd}")
    #     os.system(f"sh {outdir}/{group}/plot.sh")
    #     print(f"sh {outdir}/{group}/plot.sh")

if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2,arg3"',version="%prog 1.2")
    parser.add_option('-r','--refcfg',
                    action='store',dest='refcfg',
                    help='genome config file;example:/Business/psn_company/t04/hudabang/project/Enj202110001/EPL2021101113/test1/refcfg.ini [default:%default]')
    parser.add_option('-o','--outdir',
                    action='store',dest='outdir',default = './',
                    help='output dir  [default:%default]')
    parser.add_option('-d','--Methyl_sorted_dir',
                    action='store',dest='Methyl_sorted_dir',
                    help='sample Methyl stat information dir')
    parser.add_option('-g','--group',
                    action='store',dest='group_info',
                    help='sample group information col1:group col2:sample')

    options, args = parser.parse_args()
    if not options.refcfg or not options.group_info or not options.Methyl_sorted_dir:
        os.system("python3 " + sys.argv[0] + " -h")
        sys.exit(1)
    options.outdir = os.path.realpath(options.outdir)
    options.Methyl_sorted_dir = os.path.realpath(options.Methyl_sorted_dir)
    main(options.group_info,options.refcfg,options.Methyl_sorted_dir,options.outdir)


