name=$1
echo -e "zcat `realpath ../2_HQData/${name}.SOAP_cor_R1.fq.gz`\nzcat `realpath ../2_HQData/${name}.SOAP_cor_R2.fq.gz`" > generators
/PERSONALBIO/work/genome/g00/software/local/bin/jellyfish count -m 19 -C -t 12 -s 3G -o 19_kmer -g generators -G 1
/PERSONALBIO/work/genome/g00/software/local/bin/jellyfish histo -v -o 19_kmer.histo 19_kmer -t 12 -h 150000
/PERSONALBIO/work/genome/g00/software/local/bin/jellyfish stats 19_kmer -o 19_kmer.stat

#/PERSONALBIO/Work/Genome/G05/local/miniconda2/bin/Rscript /PERSONALBIO/Work/Genome/G05/Soft/Repository/genomescope2.0/genomescope.R -i 19_kmer.histo -o ./ -p 1 -k 19
Rscript /PERSONALBIO/work/genome/g00/software/biosoftware/genomescope/genomescope-1.0.0/genomescope.R 19_kmer.histo 19 150 .
python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Survey/kmer_summary.py ${name}
mkdir test;
mv 19_kmer generators model.txt transformed_linear_plot.png 19_kmer.stat log_plot.png progress.txt transformed_log_plot.png test/
/usr/bin/convert  linear_plot.png linear_plot.pdf
cd ..

#Rscript /PERSONALBIO/work/genome/g00/software/biosoftware/genomescope/genomescope2.0/genomescope.R -i 19_kmer.histo -o ./ -p 1 -k 19

#mv 19_kmer.histo_p4out/* .

