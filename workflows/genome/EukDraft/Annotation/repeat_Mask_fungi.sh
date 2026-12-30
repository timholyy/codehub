asm=$1
#source /PERSONALBIO/Work/Genome/G05/local/python2.7/bin/activate
export PERL5LIB=/PERSONALBIO/work/genome/g00/software/biosoftware/pfamScan/:/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/:/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/tRNAscan-SE-1.3.1:/PERSONALBIO/work/genome/g00/software/biosoftware/Perl/perl-5.36.0:/PERSONALBIO/work/genome/g00/perl5/lib/perl5/:/PERSONALBIO/work/genome/g00/perl5/lib/perl5/File/Which.pm
#python /PERSONALBIO/work/genome/g10/proj_doing/04_FungiDraft/Mg202101018/MgPA2023092164/Lanmao74/5_FunctionalElements/Repeat/Repeat_detected.py  ${asm}
cp ${asm} scaffold.fasta

/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/RepeatMasker -lib /PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/Libraries/RepeatMasker.lib -pa 16 -gff -norna -excln -nolow scaffold.fasta &> list1



/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmoder/RepeatModeler-2.0.4/BuildDatabase -name scaffold  -engine ncbi  scaffold.fasta.masked &> list2
/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmoder/RepeatModeler-2.0.4/RepeatModeler -engine ncbi -database scaffold -threads 16 &> list3


/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/RepeatMasker  -lib RM*/consensi.fa.classified -pa 16 -gff -norna -excln -nolow scaffold.fasta.masked -dir ./


mkdir temp
mv * temp
python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Repeat_report.py

mv temp/TRF .
