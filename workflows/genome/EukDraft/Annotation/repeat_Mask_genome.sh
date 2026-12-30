asm=$1
#families=$2
#source /PERSONALBIO/Work/Genome/G05/local/python2.7/bin/activate
export PERL5LIB=/PERSONALBIO/work/genome/g00/software/biosoftware/pfamScan/:/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/:/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/tRNAscan-SE-1.3.1:/PERSONALBIO/work/genome/g00/software/biosoftware/Perl/perl-5.36.0:/PERSONALBIO/work/genome/g00/perl5/lib/perl5/:/PERSONALBIO/work/genome/g00/perl5/lib/perl5/File/Which.pm
#python /PERSONALBIO/work/genome/g10/proj_doing/04_FungiDraft/Mg202101018/MgPA2023092164/Lanmao74/5_FunctionalElements/Repeat/Repeat_detected.py  ${asm}
mkdir Masker
cd Masker
cp ${asm} scaffold.fasta

/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/RepeatMasker -lib /PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/Libraries/RepeatMasker.lib -pa 16 -gff -norna -excln -nolow scaffold.fasta &> list1

cd ../
mkdir RepeatModeler
cd RepeatModeler
cp ../Masker/scaffold.fasta.masked .
/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmoder/RepeatModeler-2.0.4/BuildDatabase -name scaffold  -engine ncbi  scaffold.fasta.masked &> list2

/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmoder/RepeatModeler-2.0.4/RepeatModeler -engine ncbi -database scaffold -threads 16 &> list3

/PERSONALBIO/work/genome/g00/software/local/bin/diamond blastx -q RM*/consensi.fa -d /PERSONALBIO/work/genome/g01/database/Swissprot/uniprot_sprot_SL.dmnd -e 1e-5 -p 5 -o consensi.blast -f 5


perl /PERSONALBIO/work/genome/g05/Script_project/02_GenePrediction/xml_blast_parser.pl consensi.blast consensi.result
cat consensi.result | grep -v 'Query_description\|transposon\|Transposon\|Retrovirus\|retrotranspos\|transposase\|Copia\|\(Uncharacterized protein\)' |cut -f 2 >consensi.hitgene.result

perl /PERSONALBIO/work/genome/g05/Script_project/02_GenePrediction/Remove_TElibrary_hitgene.pl -l consensi.hitgene.result -c RM*/consensi.fa -o consensi.final.fa

cd ../
mkdir RepeatMasker
cd RepeatMasker
cp ${asm} scaffold.fasta
#mkdir Libraries
#cd Libraries
#cp ${asm} scaffold.fasta
#/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/famdb.py -i /PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/Libraries/RepeatMaskerLib.h5 families -ad ${families} -f embl >${families}.embl
#/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/util/buildRMLibFromEMBL.pl ${families}.embl>${families}.fasta
#cd ../
cp ../RepeatModeler/consensi.final.fa .
cat   consensi.final.fa  /PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/Libraries/RepeatMasker.lib > total.fa
/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/RepeatMasker -lib total.fa -pa 20 -gff -norna -excln -nolow  scaffold.fasta -dir ./
cd ../

