asm=$1
export PERL5LIB=/PERSONALBIO/work/genome/g00/software/biosoftware/pfamScan/:/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/:/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/tRNAscan-SE-1.3.1:/PERSONALBIO/work/genome/g00/software/biosoftware/Perl/perl-5.36.0:/PERSONALBIO/work/genome/g00/perl5/lib/perl5/:/PERSONALBIO/work/genome/g00/perl5/lib/perl5/File/Which.pm
python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Repeat_detected_fungi.py $asm

