#准备faa文件，放入1_geneFamily下

cp  /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/genefamily_tree_2.2.7.sh .
num=$1
sed -i '/^>/s/ .*//' ./1_geneFamily/*.faa
/PERSONALBIO/work/genome/g00/software/biosoftware/OrthoFinder/OrthoFinder2.2.7/OrthoFinder-2.2.7/orthofinder -f 1_geneFamily -og -t 32 -a 8

cd 1_geneFamily
cp Results_*/Orthogroups.csv Orthogroups.xls

sed -i 's/\r//g' Orthogroups.xls
perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/orfinder2orthomcl.pl Orthogroups.xls > mcl.out
ls -d *.faa |sed 's/.faa//' |xargs -i echo -e "{}\t{}.faa" >faa.list
perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/orthomcl2species.pl mcl.out faa.list
if [ $num -gt 5 ];then
    perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/tr_orthomcl_out2venn_input.pl faa.list mcl.out >  venn.sh
    awk -F "\t" '{print $1"\t./log/"$1".imp"}' faa.list > imp.list
	perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/Draw_largeSample_venn.pl -infile imp.list -prefix $num
else
 
   perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/tr_orthomcl_out2venn_input.pl faa.list mcl.out >  venn.sh
    sh venn.sh
    /usr/bin/convert *.svg $num.png
    mv *.svg $num.svg
fi
export MAFFT_BINARIES=/PERSONALBIO/work/genome/g00/software/biosoftware/mafft/mafft-7.429-with-extensions/binaries
perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/mafft.uniq7.429.pl faa.list ortho2species.xls ${num}
sed -i "s/(//g" msa_merge_uniq.fa
sed -i "s/)//g" msa_merge_uniq.fa
/PERSONALBIO/work/genome/g00/software/biosoftware/FastTree/FastTreeMP msa_merge_uniq.fa > tree.nwk 
cd ..
mkdir 2_Tree
cp 1_geneFamily/tree.nwk 2_Tree/


