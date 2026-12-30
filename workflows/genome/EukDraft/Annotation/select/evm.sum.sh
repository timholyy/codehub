touch ../protein.summary
echo -e "ABINITIO_PREDICTION\tAugustus\t`cat augustus.evm.gff3 |grep 'ID=gene' |wc -l `\nABINITIO_PREDICTION\tGeneMark.hmm3\t`cat genemark.gff3|grep 'gene' |wc -l `\nABINITIO_PREDICTION\tGlimmerHMM\t`cat glimmerHMM.evm.gff3 |grep 'ID=gene' |wc -l `\nABINITIO_PREDICTION\tSNAP\t`cat snap.evm.gff3 |grep 'ID=gene' |wc -l `\nPROTEIN\texonerate\t`tail -2 exonerate.evm.gff3|head -1 |cut -f 9 |sed "s/ID=exonerate\.//g" |sed "s/;Target=.*//g"`"  >  ../protein.summary
cat ../protein.summary  |sort -k  3  -n   |awk '{print $1"\t"$2"\t"NR+1}' |sed "/exonerate/d"  |sed "1iPROTEIN\texonerate\t5"> weight.txt


