protein=`realpath $1`
export PATH=$PATH:/PERSONALBIO/work/genome/g09/software/signalp-5.0b/bin/

mkdir -p tmp

#'long' for generating the predictions with plots, 'short' for the predictions without plots.

signalp_5.0 -fasta ${protein} -format short -org euk -tmp ./tmp -stdout  >signalp_raw.xls

grep "SP(Sec/SPI)" signalp_raw.xls > signalp.xls



