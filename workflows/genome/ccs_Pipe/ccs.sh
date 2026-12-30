#用于把ccs步骤拆开运行，chunknum是拆开的总数，name是拆开的序号1..chunknum
rawbam=$1
name=$2
chunknum=$3
CCS="/PERSONALBIO/work/genome/g00/software/biosoftware/smrtlink/smrtlink_11.0.0.146107/install/smrtlink-release_11.0.0.146107/bundles/smrttools/install/smrttools-release_11.0.0.146107/private/pacbio/unanimity/binwrap/ccs"
$CCS  ${rawbam} movie.ccs.${name}.bam --chunk ${name}/${chunknum} -j 8
