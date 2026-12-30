rule get_genome:
    output:
        Path(OUT_DIR).joinpath("genome.fa")
    log:
        "logs/get_genome.log"
    params:
        species=config["species"],
        datatype='dna',
        build=config["build"],
        release=config["release"]
    cache: "omit-software" # allowed values: "all", "omit-software", True
    retries: 50
    wrapper:
        config["warpper_mirror"] + "bio/reference/ensembl-sequence"


rule get_annotation:
    output:
        Path(OUT_DIR).joinpath("annotation.gtf")
    params:
        species=config["species"],
        release=config["release"],
        build=config["build"],
        fmt="gtf",
        flavor=config["gtf_flavor"]
    log: "logs/get_annotation.log"
    cache: "omit-software"
    retries: 50
    wrapper: config["warpper_mirror"] + "bio/reference/ensembl-annotation"

rule genome_faidx:
    input:
        Path(OUT_DIR).joinpath("genome.fa")
    output:
        Path(OUT_DIR).joinpath("genome.fa.fai")
    log:
        "logs/genome_faidx.log",
    cache: "omit-software"
    wrapper:
        config["warpper_mirror"] + "bio/samtools/faidx"

rule chromosome_size:
    input:
        Path(OUT_DIR).joinpath("genome.fa.fai")
    output:
        Path(OUT_DIR).joinpath("genome.chr_size")
    log:
        "logs/chr_size.log"
    shell:
        "cut -f 1,2 {input} 1> {output} 2> {log}"

rule bedtools_sort_blacklist:
    input:
        in_file=config["black_list"]
    output:
        Path(OUT_DIR).joinpath("black_list.sorted")
    params:
        extra=""
    log:
        "logs/bedtools_sort_blacklist.log"
    wrapper:
        config["warpper_mirror"] + "bio/bedtools/sort"

rule bedtools_complement_blacklist:
    input:
        genome=Path(OUT_DIR).joinpath("genome.chr_size"),
        in_file=Path(OUT_DIR).joinpath("black_list.sorted")
    output:
        Path(OUT_DIR).joinpath("sorted.complement")
    params:
        extra=""
    log:
        "logs/bedtools_complement_blacklist.log"
    wrapper:
        config["warpper_mirror"] + "bio/bedtools/complement"


rule gene_info:
    input:
        Path(OUT_DIR).joinpath("annotation.gtf")
    output:
        Path(OUT_DIR).joinpath("gene_info.csv")
    conda:
        "gtf.yml"
    script:
        "gene_info.py"

rule star_index:
    input:
        fasta=Path(OUT_DIR).joinpath("genome.fa"),
        gtf=Path(OUT_DIR).joinpath("annotation.gtf")
    output:
        directory(f"{OUT_DIR}/STAR")
    message: "STAR index"
    threads: 16
    conda: "star.yml"
    params:
        extra=""
    log:
        "logs/star_index.log",
    cache: True
    # wrapper:
    #     config["warpper_mirror"] + "bio/star/index"
    script: "star_index.py"

rule bwa_index:
    input:
        Path(OUT_DIR).joinpath("genome.fa")
    output:
        multiext(
        f"{OUT_DIR}/genome",
        ".amb",
        ".ann",
        ".bwt",
        ".pac",
        ".sa"
        )
    log: "logs/bwa_index.log"
    cache: True
    params:
        algorithm="bwtsw"
    wrapper:
        config["warpper_mirror"] + "bio/bwa/index"


rule bowtie2_index:
    input:
        ref=Path(OUT_DIR).joinpath("genome.fa")
    output:
        multiext(
            f"{OUT_DIR}/genome",
            ".1.bt2l",
            ".2.bt2l",
            ".3.bt2l",
            ".4.bt2l",
            ".rev.1.bt2l",
            ".rev.2.bt2l",
        )
    log:
        "logs/bowtie2_index.log"
    params:
        extra="--large-index"  # optional parameters
    threads: 8
    cache: True
    wrapper:
        config["warpper_mirror"] + "bio/bowtie2/build"
