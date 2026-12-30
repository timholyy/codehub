seq=`realpath $1`

#source /PERSONALBIO/Work/Genome/G08/.bashrc
#export PERL5LIB=/PERSONALBIO/Work/Genome/G05/perl5/lib/perl5:/PERSONALBIO/Work/Genome/G05/Soft/PfamScan:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1/lib:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1:/PERSONALBIO/Work/Genome/G05/Soft/ScriptManager.v2.0/bin:/PERSONALBIO/Work/Genome/G05/Script/cpAssembly_auto/modules

#Logger/Simple.pm
#/PERSONALBIO/Publicsoftware/miniconda2/lib/site_perl/5.26.2/ 




perl /PERSONALBIO/work/genome/g00/software/biosoftware/gmes/gmes_linux_64_4/gmes_petap.pl --ES --fungus --max_intron 3000 --min_gene_in_predict 100 --cores 8 --sequence $seq
/PERSONALBIO/work/genome/g11/script/tools/gtf2gff3.pl genemark.gtf >genemark.gff3

#perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/gff3_file_to_proteins.pl genemark.gff3 $seq prot > genemark.faa
