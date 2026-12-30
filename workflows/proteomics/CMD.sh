perl title.pl  Rawdata/20221025_140557_P20220804802-LibraryDIA_Report-protein.xls | cut -f 3 | perl -ne 'chomp;$_=~/P20220804802_(\S+)_S3/;$_=~/P20220804802_(\S+)_S6/;print $_,"\t",$1,"\n";' | grep P20220804802 > sample_raws.txt
cp sample_raws.txt sample_raw.txt
less -S sample_raw.txt | perl -ne 'BEGIN{open(IN,"sample_raw.txt");while(<IN>){chomp;@line=split(/\t/);$Gene{$line[0]}=$line[1]}}chomp;@line=split(/\t/);if($Gene{$line[1]}){print $line[0],"\t",$line[1],"\t",$Gene{$line[1]},"\n";}elsif($line[1]=~/QC/){print $_,"\tQC\n";}' > samples.txt

perl title.pl  Rawdata/20221025_140557_P20220804802-LibraryDIA_Report-protein.xls | cut -f 1,3 | perl -ne 'BEGIN{open(IN,"sample_raw.txt");while(<IN>){chomp;@line=split(/\t/);$Gene{$line[0]}=$line[1]} print "cut -f 1,2,3,4,5,6,7,8"}chomp;@line=split(/\t/);$line[1]=~/P20220804802_(\S+)_S3/;$line[1]=~/P20220804802_(\S+)_S6/;if($Gene{$1} || $line[1]=~/QC/ ){print ",",$line[0];}END{print " Rawdata/20221025_140557_P20220804802-LibraryDIA_Report-protein.xls > Rawdata/Depleted_P20220804802-LibraryDIA_Report-protein.xls\n"}' 
perl title.pl  Rawdata/20221025_135648_P20220804802-LibraryDIA_Report-Peptide.xls | cut -f 1,3 | perl -ne 'BEGIN{open(IN,"sample_raw.txt");while(<IN>){chomp;@line=split(/\t/);$Gene{$line[0]}=$line[1]} print "cut -f 1,2,3,4,5,6,7,8,9,10"}chomp;@line=split(/\t/);$line[1]=~/P20220804802_(\S+)_S3/;$line[1]=~/P20220804802_(\S+)_S6/;if($Gene{$1} || $line[1]=~/QC/ ){print ",",$line[0];}END{print " Rawdata/20221025_135648_P20220804802-LibraryDIA_Report-Peptide.xls > Rawdata/Depleted_P20220804802-LibraryDIA_Report-Peptide.xls\n"}'
cp Rawdata/Depleted_P20220804802-LibraryDIA_Report-Peptide.xls ./

less -S samples.txt  | perl -ne 'BEGIN{open(IN,"sample_raw.txt");while(<IN>){chomp;@line=split(/\t/);$Gene{$line[0]}=$line[2]}}chomp;@line=split(/\t/);$i+=1;if($Gene{$line[1]}){print $_,"\t",$Gene{$line[1]},"\t",$i,"\n";}else{print $_,"\t",$i,"\n";}' > Normalize/samples.txt


cp Rawdata/Depleted_P20220804802-LibraryDIA_Report-protein.xls  Normalize/

Rscript \
    normalize_pipeline.R \
    /home/cywang/Project/01YHDXY/P20220804802_20230918_normalize/Normalize \
    20221025_140557_P20220804802-LibraryDIA_Report-protein.xls \
    3 1 0.5

less -S Normalize/QC-svr-normalized_data.csv| perl -ne 'chomp;@line=split(/,/);if(scalar(@line)==246){print join("\t",@line),"\n";}elsif(scalar(@line)==247){$line1=join("",@line[4..5]);print join("\t",@line[0..3]),"\t",$line1,"\t",join("\t",@line[6..scalar(@line)-1]),"\n";}elsif(scalar(@line)==294){$line1=join("",@line[4..6]);print join("\t",@line[0..3]),"\t",$line1,"\t",join("\t",@line[7..scalar(@line)-1]),"\n";}'  > Depleted_P20220804802-LibraryDIA_QC-SVR_Data.xls

sed -i 's/"//g;' Depleted_P20220804802-LibraryDIA_QC-SVR_Data.xls

less -S Depleted_P20220804802-LibraryDIA_QC-SVR_Data.xls \
    | perl -ne \
    'BEGIN{open(IN,"samples.txt");while(<IN>){chomp;@line=split(/\t/);$gene{$line[1]}=$line[0]}}chomp;@line=split(/\t/);if($_=~/PG.ProteinGroups/){for($i=1;$i<scalar(@line);$i++){if($gene{$line[$i]}){$line[$i]=$gene{$line[$i]}}}print join("\t",@line),"\n";}else{print $_,"\n";}' \
    > Depleted_QC-SVR_P20220804802-LibraryDIA_Report-protein.xls

Rscript ./src/DIA_SNS_Sta_new3dPCA_MC.R -i ./