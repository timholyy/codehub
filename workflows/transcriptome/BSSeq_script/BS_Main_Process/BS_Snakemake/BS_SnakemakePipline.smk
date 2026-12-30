shell.prefix("set -eo pipefail; echo BEGIN at $(date); ")
shell.suffix("; exitstat=$?; echo END at $(date); echo exit status was $exitstat; exit $exitstat")
configfile: "config.yaml"


WORK_dir=config["Work_dir"] +"/"
# fq,=glob_wildcards(WORK_dir + "01_RawData/Clean_Data/{sample}_clean_R1.fq.gz")
# print(fq)
ALL_filter_R1_file=expand(WORK_dir + "01_RawData/Clean_Data/{sample}_clean_R1.fq.gz",sample=config["samples"])
ALL_filter_R2_file=expand(WORK_dir + "01_RawData/Clean_Data/{sample}_clean_R2.fq.gz",sample=config["samples"])
ALL_bs_conversion_rate_file=expand(WORK_dir + "01_RawData/BS_conversion_rate/{sample}_clean_R1_bismark_bt2_PE_report.txt",sample=config["samples"])
ALL_map_genome_file=expand(WORK_dir + "02_Map/Map/{sample}_clean_R1_bismark_bt2_PE_report.txt",sample=config["samples"])
ALL_Deduplicate_file=expand(WORK_dir + "02_Map/Deduplicate/{sample}_clean_R1_bismark_bt2_pe.deduplicated.bam",sample=config["samples"])
ALL_sorted_file=expand(WORK_dir + "02_Map/Sort/{sample}.sorted.bam",sample=config["samples"])
ALL_genome_Coverage=expand(WORK_dir + "02_Map/Coverage/genome/{sample}.cov.txt",sample=config["samples"])
ALL_cytosine_Coverage=expand(WORK_dir + "02_Map/Coverage/cytosine/{sample}/Cytosine_cumulate_Coverage.pdf",sample=config["samples"])
ALL_call_methylation_file=expand(WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt",sample=config["samples"])
ALL_corr_file= [WORK_dir + "04_Sample_methylation_analysis/correlation/correlation.pdf"]
ALL_circos_file = [WORK_dir + "04_Sample_methylation_analysis/circos/circos.svg"]
ALL_chrMethylation_file=expand(WORK_dir + "04_Sample_methylation_analysis/chrMethylation/{sample}/average_methylate_level",sample=config["samples"])
ALL_area_file1=expand(WORK_dir + "04_Sample_methylation_analysis/area/{sample}.cx.txt",sample=config["samples"])
ALL_area_file2=expand(WORK_dir + "04_Sample_methylation_analysis/area/{sample}.exon.stat",sample=config["samples"])
ALL_DMR_file=expand(WORK_dir + "05_DMR_Analysis/DMR_result/{contrast}.DSS.result.txt",contrast=config["contrast"])
ALL_gene_DMR_file=expand(WORK_dir + "05_DMR_Analysis/DMR_gene/{contrast}.DSS.result.txt",contrast=config["contrast"])
ALL_promoter_DMR_file=expand(WORK_dir + "05_DMR_Analysis/DMR_promoter/{contrast}.DSS.result.txt",contrast=config["contrast"])
ALL_Enrichment_file=expand(WORK_dir + "06_Enrichment_gene/{contrast}/GO_enrichment.xls",contrast=config["contrast"])



localrules: all
# localrules will let the rule run locally rather than submitting to cluster
# computing nodes, this is for very small jobs

rule all:
    #input:ALL_filter_R1_file + ALL_filter_R2_file+ ALL_bs_conversion_rate_file
    input: ALL_filter_R1_file + ALL_filter_R2_file + ALL_bs_conversion_rate_file + ALL_map_genome_file +ALL_sorted_file + ALL_Deduplicate_file + ALL_genome_Coverage\
    + ALL_cytosine_Coverage + ALL_call_methylation_file + ALL_corr_file +  ALL_chrMethylation_file + ALL_area_file1 +ALL_circos_file+\
    ALL_area_file2 + ALL_DMR_file+ALL_gene_DMR_file+ALL_promoter_DMR_file+ ALL_Enrichment_file

rule Filter:
    input: 
        config["raw_fastq"],
    output:
        #R1 = lambda wildcards: WORK_dir+"01_RawData/Clean_Data/"+config['samples'][wildcards.sample]+"_clean_R1.fq.gz",
        #R2 = lambda wildcards: WORK_dir+"01_RawData/Clean_Data/"+config['samples'][wildcards.sample]+"_clean_R2.fq.gz"
        R1 = expand(WORK_dir + "01_RawData/Clean_Data/{sample}_clean_R1.fq.gz",sample=config["samples"]),
        R2 = expand(WORK_dir + "01_RawData/Clean_Data/{sample}_clean_R2.fq.gz",sample=config["samples"])
    params:
        raw=config["raw_fastq"],
        out_dir=WORK_dir+ "01_RawData/"
    threads: 4
    priority: 30
    message: "# Filter"
    log:
        WORK_dir+"LOG/01_RawData/Filter.o"
    shell:
        """
        python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/BS_filter/BS_Filter.py  -r {input} -o {params.out_dir} 2> {log} 
        """

rule bs_conversion_rate:
    input:
        # R1 =expand(WORK_dir+"01_RawData/Clean_Data/{sample}/_clean_R1.fq.gz",sample=config["samples"]),
        # R2 =expand(WORK_dir+"01_RawData/Clean_Data/{sample}/_clean_R2.fq.gz",sample=config["samples"])
        #R1 = lambda wildcards: WORK_dir+"01_RawData/Clean_Data/"+config['samples'][wildcards.sample]+"_clean_R1.fq.gz",
        #R2 = lambda wildcards: WORK_dir+"01_RawData/Clean_Data/"+config['samples'][wildcards.sample]+"_clean_R2.fq.gz"
        R1 = WORK_dir+"01_RawData/Clean_Data/{sample}_clean_R1.fq.gz",
        R2 = WORK_dir+"01_RawData/Clean_Data/{sample}_clean_R2.fq.gz"
    output:
        WORK_dir+ "01_RawData/BS_conversion_rate/{sample}_clean_R1_bismark_bt2_PE_report.txt"
    params:
        jobname = "{sample}_bs_conversion_rate",
        output_dir = WORK_dir+ "01_RawData/BS_conversion_rate/"
    threads: 4 
    priority: 20
    message: "# {wildcards.sample} bs_conversion_rate"
    log:
        WORK_dir+"LOG/01_RawData/BS_conversion_rate/{sample}_BS_conversion_rate.o" 
    shell:
        """
        cd {params.output_dir}
        /PERSONALBIO/work/transcriptome/t00/software/biosoftware/bismark_v0.21.0/bismark  \
        -X 700 -p 4 --genome {config[lamda_phage_ref]} -1 {input.R1} -2 {input.R2} -o {params.output_dir} 2> {log} 
        """

#rule bs_conversion_rate_statistic:
#    input:
#        expand(WORK_dir+ "01_RawData/BS_conversion_rate/{sample}_clean_R1_bismark_bt2_PE_report.txt",sample=config["samples"])
#    output:
#        WORK_dir+ "01_RawData/BS_conversion_rate/bs_conversion_rate.xls"
#    priority: 19
#    params:
#        input_dir=WORK_dir+ "01_RawData/BS_conversion_rate/"
#    shell:
#        "perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_conversion/BS_conversion_rate.pl -i {params.input_dir}  -o {output} 2> {log}"

rule map_genome:
    input:
        #R1=expand(WORK_dir+"01_RawData/Clean_Data/{sample}/_clean_R1.fq.gz",sample=config["samples"]),
        #R2=expand(WORK_dir+"01_RawData/Clean_Data/{sample}/_clean_R2.fq.gz",sample=config["samples"])
        #R1 = lambda wildcards: WORK_dir + "01_RawData/Clean_Data/"+config['samples'][wildcards.sample]+"_clean_R1.fq.gz",
        #R2 = lambda wildcards: WORK_dir + "01_RawData/Clean_Data/"+config['samples'][wildcards.sample]+"_clean_R2.fq.gz"
        R1 = WORK_dir + "01_RawData/Clean_Data/"+"{sample}"+"_clean_R1.fq.gz",
        R2 = WORK_dir + "01_RawData/Clean_Data/"+"{sample}"+"_clean_R2.fq.gz",
    output:
        WORK_dir + "02_Map/Map/{sample}_clean_R1_bismark_bt2_PE_report.txt",
        WORK_dir + "02_Map/Map/{sample}_clean_R1_bismark_bt2_pe.bam"
    params:
        jobname = "{sample}_map_genome",
        output_dir = WORK_dir + "02_Map/Map/"
    threads: 4 
    priority: 18
    message: "# {wildcards.sample} map_genome"
    log:
        WORK_dir + "LOG/02_Map/Map/{sample}_map.o" 
    shell:
        """
        cd {params.output_dir}
        /PERSONALBIO/work/transcriptome/t00/software/biosoftware/bismark_v0.21.0/bismark  \
        -X 700 -p 4 --genome {config[genome_ref]} -1 {input.R1} -2 {input.R2} -o {params.output_dir}  2> {log}
        """

rule deduplicate:
    input:
        WORK_dir + "02_Map/Map/{sample}_clean_R1_bismark_bt2_pe.bam"
    output:
        WORK_dir + "02_Map/Deduplicate/{sample}_clean_R1_bismark_bt2_pe.deduplication_report.txt",
        WORK_dir + "02_Map/Deduplicate/{sample}_clean_R1_bismark_bt2_pe.deduplicated.bam"
    params:
        jobname = "{sample}_deduplicate",
        output_dir = WORK_dir + "02_Map/Deduplicate"
    threads: 4 
    priority: 17
    message: "# {wildcards.sample}_deduplicate"
    log:
        WORK_dir + "LOG/02_Map/Deduplicate/{sample}_deduplicate.o"
    shell:
        """
        cd {params.output_dir}
        /PERSONALBIO/work/transcriptome/t00/software/biosoftware/bismark_v0.21.0/deduplicate_bismark -p --bam {input}   --output_dir  {params.output_dir} 2> {log}
        """

rule sort:
    input:
        WORK_dir + "02_Map/Map/{sample}_clean_R1_bismark_bt2_pe.bam"
    output:
        WORK_dir + "02_Map/Sort/{sample}.sorted.bam",
    params:
        jobname = "{sample}_sort"
    threads: 4
    priority: 17 
    message: "# {wildcards.sample} sort"
    log:
        WORK_dir + "LOG/02_Map/Sort/{sample}_map.o"
    shell:
        "samtools sort -m 4G -T {wildcards.sample} -o {output[0]} {input} 2> {log}"
    

rule genome_coverage:
    input:
#        WORK_dir + "02_Map/Sort/",
        expand(WORK_dir + "02_Map/Sort/{sample}.sorted.bam",sample=config["samples"])
        #WORK_dir + "02_Map/Sort/{sample}.sorted.bam"
    output:
        expand(WORK_dir + "02_Map/Coverage/genome/{sample}.cov.txt",sample=config["samples"])
    params:
        jobname = "Coverage_Genome",
        input_dir=WORK_dir +"02_Map/Sort/",
        output_dir = WORK_dir + "02_Map/Coverage/genome"
    threads: 1 
    priority: 16
    message: "# Coverage_Genome"
    log:
        WORK_dir + "LOG/02_Map/Coverage/genome/Coverage.o"
    shell:
        """
        #mkdir -p 02_Map/Coverage/genome
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/Coverage/sample_map_coverage.pl -i {params.input_dir} -o {params.output_dir} 2> {log}
        """
rule call_methylation:
    input:
        WORK_dir + "02_Map/Deduplicate/{sample}_clean_R1_bismark_bt2_pe.deduplicated.bam"
    output:
        bedGraph=WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.bedGraph.gz",
        bismark_cov=WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.bismark.cov.gz",
        cx_report=WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt",
        methylation_sorted=WORK_dir + "03_Methylation/Sorted/{sample}_sorted.cx.txt"
    params:
        jobname = "{sample}_call_methylation",
        output_dir= WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/"
    threads: 4
    priority: 16
    message: "# {wildcards.sample} call methylation"
    log:
        WORK_dir + "LOG/03_Methylation/Methylation_Extractor/{sample}/{sample}_call_methylation.o"
    shell:
        """
        #mkdir -p 03_Methylation/Methylation_Extractor/{wildcards.sample}

        /PERSONALBIO/work/transcriptome/t00/software/biosoftware/bismark_v0.21.0/bismark_methylation_extractor \
        -p --multicore 8 --comprehensive -ignore 5 --ignore_r2 5 --cytosine_report --ample_memory --CX \
        --genome_folder {config[genome_ref]} {input} -o {params.output_dir} 2> {log}
        
        sort -S 8G -k1,1 -k2,2n  {output.cx_report} > {output.methylation_sorted} 2>> {log}
        """

rule cytosine_coverage:
    input:
        WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt"
    output:
        WORK_dir + "02_Map/Coverage/cytosine/{sample}/Cytosine_Coverage.pdf",
        WORK_dir + "02_Map/Coverage/cytosine/{sample}/Cytosine_cumulate_Coverage.pdf",
        WORK_dir + "02_Map/Coverage/cytosine/{sample}/Methylated_Cytosine_Coverage.pdf"
    params:
        jobname = "{sample}_cytosine_coverage",
        output_dir = WORK_dir + "02_Map/Coverage/cytosine/{sample}/"
    threads: 1
    priority: 15
    message: "# {wildcards.sample}_cytosine_coverage"
    log:
        WORK_dir + "LOG/02_Map/Coverage/cytosine/{sample}_cytosine_coverage.o"
    shell:
        "perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/Coverage/Cytosine_depth.pl -i {input} -o {params.output_dir} 2> {log}"


rule cor:
    input:
        expand(WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt",sample=config["samples"])
    output:
        WORK_dir + "04_Sample_methylation_analysis/correlation/correlation.pdf"
    params:
        output_dir= WORK_dir + "04_Sample_methylation_analysis/correlation",
        jobname = "correlation"
    threads: 1
    priority: 15
    message: "# correlation analysis"
    log:
        WORK_dir + "LOG/04_Sample_methylation_analysis/correlation.o"
    shell:
        """
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/Correlation/sample_correlation.pl \
        -i 03_Methylation/Methylation_Extractor/ -o {params.output_dir} -group {config[group]}  2> {log}
        """

rule chrMethylation:
    input:
        WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt"
    output:
        WORK_dir + "04_Sample_methylation_analysis/chrMethylation/{sample}/average_methylate_level"
    params:
        jobname = "{sample}_chrMethylation",
        output_dir = WORK_dir + "04_Sample_methylation_analysis/chrMethylation/{sample}",
    threads: 2
    priority: 15
    message: "# {wildcards.sample}_chrMethylation"
    log:
        WORK_dir + "LOG/04_Sample_methylation_analysis/chrMethylation/{sample}.o"
    shell:
        """
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/Chr_Methylation_stat/Chr_Methylat_stat.pl -i {input} -o {params.output_dir} -chr_list {config[chr_list]}  2> {log}
        """

rule genomic_region_methyl_stat1:
    input:
        WORK_dir + "03_Methylation/Sorted/{sample}_sorted.cx.txt"
    output:
        WORK_dir + "04_Sample_methylation_analysis/area/{sample}.cx.txt"
    params:
        jobname = "{sample}_genomic_region_methyl_stat1"
    threads: 2
    priority: 15
    message: "# {wildcards.sample}_genomic_region_methyl_stat1"
    log:
        WORK_dir + "LOG/04_Sample_methylation_analysis/area/{sample}_genomic_region_methyl_stat1.o"
    shell:
        """
        sh /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/genomeRegion/add.sh {input} > {output} 2> {log}
        """

rule genomic_region_methyl_stat2:
    input:
        WORK_dir + "04_Sample_methylation_analysis/area/{sample}.cx.txt"
    output:
        WORK_dir + "04_Sample_methylation_analysis/area/{sample}.exon.stat",
        WORK_dir + "04_Sample_methylation_analysis/area/{sample}.intron.stat",
        WORK_dir + "04_Sample_methylation_analysis/area/{sample}.promoter.stat"
    params:
        jobname = "{sample}_genomic_region_methyl_stat2"
    threads: 1
    priority: 14
    message: "# {wildcards.sample}_genomic_region_methyl_stat2"
    log:
        WORK_dir + "LOG/04_Sample_methylation_analysis/area/{sample}_genomic_region_methyl_stat2.o"
    shell:
        """
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/genomeRegion/genomic_region_methyl_stat.pl -region {config[exon_bed]} -CX {input} -o {output[0]} 2> {log}
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/genomeRegion/genomic_region_methyl_stat.pl -region {config[intron_bed]} -CX {input} -o {output[1]} 2>> {log}
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/genomeRegion/genomic_region_methyl_stat.pl -region {config[promoter_bed]} -CX {input} -o {output[2]} 2>> {log}
        """

rule circos:
    input:
        expand(WORK_dir + "03_Methylation/Sorted/{sample}_sorted.cx.txt",sample=config["samples"])
    output:
        WORK_dir + "04_Sample_methylation_analysis/circos/circos.png",
        WORK_dir + "04_Sample_methylation_analysis/circos/circos.svg"
    params:
        jobname = "Circos",
        outdir= WORK_dir + "04_Sample_methylation_analysis/circos/",
        Methylation_sort_dir=WORK_dir + "03_Methylation/Sorted/"
    threads: 1
    priority: 14
    message: "# Circos"
    log:
        WORK_dir + "LOG/04_Sample_methylation_analysis/circos/circos.o"
    shell:
        """
        python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Circos/Circos.py -r config.yaml -o {params.outdir} -d {params.Methylation_sort_dir} -g {config[group]}
        """
    
rule DMR_Analysis1:
    input:
        config["group"],
        config["contrast_file"],
        infile=expand(WORK_dir + "03_Methylation/Methylation_Extractor/{sample}/{sample}_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt",sample=config["samples"])
    output:
        #contrast=lambda wildcards: WORK_dir+" "05_DMR_Analysis/DMR_result/"+config['contrast'][wildcards.contrast]+".DSS.result.txt"
        #WORK_dir + "05_DMR_Analysis/DMR_result/{contrast}.DSS.result.txt"
        expand(WORK_dir + "05_DMR_Analysis/DMR_result/{contrast}.DSS.result.txt",contrast=config["contrast"])
    params:
        jobname = "DMR_Analysis1",
        output_dir = WORK_dir + "05_DMR_Analysis/DMR_result",
    threads: 1
    priority: 15
    message: "# DMR_Analysis1"
    log:
        WORK_dir + "LOG/DMR_Analysis1.o"
    shell:
        """
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/DMR_analysis/DSS_main.pl -i {config[dmr_infile]} -group {config[group]} -contrast  {config[contrast_file]} -o {params.output_dir}  2> {log}
        """

rule gene_and_promoter_DMR:
    input:
        expand(WORK_dir + "05_DMR_Analysis/DMR_result/{contrast}.DSS.result.txt",contrast=config["contrast"])
    output:
        WORK_dir + "05_DMR_Analysis/DMR_gene/{contrast}.DSS.result.txt",
        WORK_dir + "05_DMR_Analysis/DMR_promoter/{contrast}.DSS.result.txt"
    params:
        jobname = "gene_and_promoter_DMR",
        input_file=WORK_dir + "05_DMR_Analysis/DMR_result/{contrast}.DSS.result.txt",
        DMR_gene_output_dir= WORK_dir + "05_DMR_Analysis/DMR_gene",
        DMR_promoter_output_dir= WORK_dir + "05_DMR_Analysis/DMR_promoter"
    threads: 2
    priority: 12
    message: "# gene_and_promoter_DMR "
    log:
        WORK_dir + "LOG/05_DMR_Analysis/{contrast}.gene_and_promoter_DMR.o"
    shell:
        """
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/DMR_analysis/DMRs_relative_region.pl -i {params.input_file} -g {config[gene_annotation]} -annotation {config[Annotation]} -o {params.DMR_gene_output_dir}
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/DMR_analysis/DMRs_relative_region.pl -i {params.input_file} -g {config[gene_promoter]} -annotation {config[Annotation]} -o {params.DMR_promoter_output_dir}
        #perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/DMR_analysis/DMRs_relative_region.pl -i  -g {config[gene_promoter]} -annotation {config[Annotation]} -o {params.DMR_gene_output_dir}
        #perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/DMR_analysis/DMRs_relative_region.pl -i  -g {config[gene_annotation]} -annotation {config[Annotation]} -o {params.DMR_promoter_output_dir}

        """

rule Enrichment_gene_and_promoter:
    input:
        DMR_gene=expand(WORK_dir + "05_DMR_Analysis/DMR_gene/{contrast}.DSS.result.txt",contrast=config["contrast"]),
        DMR_promoter=expand(WORK_dir + "05_DMR_Analysis/DMR_promoter/{contrast}.DSS.result.txt",contrast=config["contrast"])
    output:
        WORK_dir + "06_Enrichment_gene/{contrast}/GO_enrichment.xls",
        WORK_dir + "06_Enrichment_gene/{contrast}/KEGG_enrichment.xls",
        WORK_dir + "06_Enrichment_promoter/{contrast}/GO_enrichment.xls",
        WORK_dir + "06_Enrichment_promoter/{contrast}/KEGG_enrichment.xls",
    params:
        gene_input_file=WORK_dir + "05_DMR_Analysis/DMR_gene/{contrast}.DSS.result.txt",
        promoter_input_file=WORK_dir + "05_DMR_Analysis/DMR_promoter/{contrast}.DSS.result.txt",
        jobname = "{contrast}_Enrichment",
        gene_enrichment_output_dir= WORK_dir + "06_Enrichment_gene/{contrast}",
        promoter_enrichment_output_dir=WORK_dir + "06_Enrichment_promoter/{contrast}"
    threads: 2
    priority: 13
    message: "# {wildcards.contrast}_Enrichment_gene"
    log:
        WORK_dir + "LOG/06_Enrichment_gene/{contrast}.o"
    shell:
        """
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl \
            -l {params.gene_input_file} -Annotation {config[Annotation]} -org {config[org]} -o {params.gene_enrichment_output_dir} -list_col 10
        perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl \
            -l {params.promoter_input_file} -Annotation {config[Annotation]} -org {config[org]} -o {params.promoter_enrichment_output_dir} -list_col 10
        
        """


