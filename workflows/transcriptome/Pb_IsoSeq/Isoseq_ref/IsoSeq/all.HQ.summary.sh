Cluster=$1
sample=$2

seq_num=`less ${Cluster}/clustered.hq.fasta.gz|grep ">"|wc -l`
seq_length=`perl $SCRIPTMANAGER_LIB/PrepRef/calculate_fasta_basepair/calculate_fasta_basepair.pl -i ${Cluster}/clustered.hq.fasta|sed 's/.*: //'`
echo -e "Sample\tHigh qulity isoforms\tHigh qulity isoforms total bases\n${sample}\t${seq_num}\t${seq_length}" > ${Cluster}/cluster_summary.xls
