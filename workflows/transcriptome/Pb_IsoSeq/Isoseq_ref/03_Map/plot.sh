source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/anaconda3/bin/activate  SQANTI3.env
python /PERSONALBIO/work/transcriptome/t00/software/biosoftware/cDNA_Cupcake/annotation/subsample.py --by pbgene --min_fl_count 2 --step 1000 --range "(1000,3000)" map.collapsed.for_subsampling.txt.all.txt > test.1to3k.by_pbgene.rarefaction.txt
python /PERSONALBIO/work/transcriptome/t00/software/biosoftware/cDNA_Cupcake/annotation/subsample.py --by pbid --min_fl_count 2 --step 1000 map.collapsed.for_subsampling.txt.all.txt > map.collapsed.rarefaction_pbid.min_fl_2.txt

#Rscript test.r
