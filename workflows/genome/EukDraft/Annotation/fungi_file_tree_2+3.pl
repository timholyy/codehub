#read sample list
open(IN,$ARGV[0]);
my @list;

while(<IN>){
        chomp;
        my @a=split(/\t/,$_);
        push(@list,$a[0]);
}
my $outdir="result_tmp";
mkdir $outdir unless -d $outdir;

chomp(my $dir=`pwd`);

foreach my $x (@list) {

	`mkdir -p result_tmp/$x/1_RawData`;
	`mkdir -p result_tmp/$x/2_HQData`;
	`mkdir -p result_tmp/$x/3_Survey`;
	`mkdir -p result_tmp/$x/4_Assembly/1_AssemblyResult`;
	`mkdir -p result_tmp/$x/4_Assembly/2_BUSCO`;
	`mkdir -p result_tmp/$x/5_FunctionalElements/1_RepeatSequence`;
	`mkdir -p result_tmp/$x/5_FunctionalElements/2_RNA`;
	`mkdir -p result_tmp/$x/5_FunctionalElements/3_Gene`;
	`mkdir -p result_tmp/$x/6_CAZy`;
	`mkdir -p result_tmp/$x/7_Annotation/1_NR`;
	`mkdir -p result_tmp/$x/7_Annotation/2_eggNOG`;
	`mkdir -p result_tmp/$x/7_Annotation/3_KEGG`;
	`mkdir -p result_tmp/$x/7_Annotation/4_SwissProt`;
	`mkdir -p result_tmp/$x/7_Annotation/5_GO`;


	`ln -s $dir/$x/1_RawData/*PE400_R[12]*q.gz result_tmp/$x/1_RawData/`;
	`ln -s $dir/$x/1_RawData/*.summary result_tmp/$x/1_RawData/`;
	`ln -s $dir/$x/1_RawData/fastQC result_tmp/$x/1_RawData/`;
	`ln -s $dir/$x/1_RawData/*PE400_R[12]*q.gz.md5 result_tmp/$x/1_RawData/`;
	`ln -s $dir/$x/1_RawData/pacbio result_tmp/$x/1_RawData/`;

	
	`ln -s $dir/$x/2_HQData/*q.gz result_tmp/$x/2_HQData/`;
	`ln -s $dir/$x/2_HQData/*q.gz.md5 result_tmp/$x/2_HQData/`;
	`ln -s $dir/$x/2_HQData/*summary result_tmp/$x/2_HQData/`;

	`ln -s $dir/$x/3_Survey/result/k17_*_knum*png result_tmp/$x/3_Survey/ `;
	`ln -s $dir/$x/3_Survey/result/k17_*_result.xls result_tmp/$x/3_Survey/ `;

	`ln -s $dir/$x/4_Assembly/*fna  result_tmp/$x/4_Assembly/1_AssemblyResult/ `;
	`ln -s $dir/$x/4_Assembly/*summary  result_tmp/$x/4_Assembly/1_AssemblyResult/ `;
	`ln -s $dir/$x/4_Assembly/*agp  result_tmp/$x/4_Assembly/1_AssemblyResult/ `;
	`ln -s $dir/$x/4_Assembly/*fasta  result_tmp/$x/4_Assembly/1_AssemblyResult/ `;

	`ln -s $dir/$x/5_FunctionalElements/1_BUSCO/run_*/full_table*.tsv  result_tmp/$x/4_Assembly/2_BUSCO/`;
	`ln -s $dir/$x/5_FunctionalElements/1_BUSCO/run_*/missing_busco*.tsv result_tmp/$x/4_Assembly/2_BUSCO/`;
	`ln -s $dir/$x/5_FunctionalElements/1_BUSCO/run_*/short_summary*txt result_tmp/$x/4_Assembly/2_BUSCO/`;
	`ln -s $dir/$x/5_FunctionalElements/1_BUSCO/run_*/single_copy_busco_sequences result_tmp/$x/4_Assembly/2_BUSCO/`;

	`ln -s $dir/$x/5_FunctionalElements/3_RepeatSequence/chr.fasta.masked.masked  result_tmp/$x/5_FunctionalElements/1_RepeatSequence/ `;
	`ln -s $dir/$x/5_FunctionalElements/3_RepeatSequence/Readme.txt  result_tmp/$x/5_FunctionalElements/1_RepeatSequence/ `;
	`ln -s $dir/$x/5_FunctionalElements/3_RepeatSequence/result_file  result_tmp/$x/5_FunctionalElements/1_RepeatSequence/ `;
	
	`ln -s $dir/$x/5_FunctionalElements/2_RNA/*gff3  result_tmp/$x/5_FunctionalElements/2_RNA/ `;
	`ln -s $dir/$x/5_FunctionalElements/2_RNA/*fas  result_tmp/$x/5_FunctionalElements/2_RNA/`;
	`ln -s $dir/$x/5_FunctionalElements/2_RNA/*summary  result_tmp/$x/5_FunctionalElements/2_RNA/ `;

	`ln -s $dir/$x/5_FunctionalElements/10_Final_result/*fas result_tmp/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/$x/5_FunctionalElements/10_Final_result/*faa result_tmp/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/$x/5_FunctionalElements/10_Final_result/*xls result_tmp/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/$x/5_FunctionalElements/10_Final_result/*gff3 result_tmp/$x/5_FunctionalElements/3_Gene/ `;
	
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/6_CAZy/CAZy.pdf  result_tmp/$x/6_CAZy/`;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/6_CAZy/CAZy.png  result_tmp/$x/6_CAZy/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/6_CAZy/*cazy.class.stat.xls  result_tmp/$x/6_CAZy/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/6_CAZy/*.parse.anno.xls  result_tmp/$x/6_CAZy/ `;
	
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/1_NR/*.blastnr_fmt0.result.xls   result_tmp/$x/7_Annotation/1_NR/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/2_KOG/KOG.pdf   result_tmp/$x/7_Annotation/2_eggNOG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/2_KOG/KOG.png   result_tmp/$x/7_Annotation/2_eggNOG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/2_KOG/*.KOG_annotations.xls   result_tmp/$x/7_Annotation/2_eggNOG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/2_KOG/*.KOG_summary.xls   result_tmp/$x/7_Annotation/2_eggNOG/ `;

	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/3_KEGG/KEGG.pdf   result_tmp/$x/7_Annotation/3_KEGG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/3_KEGG/KEGG.png   result_tmp/$x/7_Annotation/3_KEGG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/3_KEGG/map   result_tmp/$x/7_Annotation/3_KEGG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/3_KEGG/*.kegg.summary.xls   result_tmp/$x/7_Annotation/3_KEGG/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/3_KEGG/*.kegg.xls   result_tmp/$x/7_Annotation/3_KEGG/ `;

	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/4_SwissProt/*.swiss_fmt0.result.xls   result_tmp/$x/7_Annotation/4_SwissProt/ `;

	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/5_GO/GO.pdf   result_tmp/$x/7_Annotation/5_GO/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/5_GO/GO.png   result_tmp/$x/7_Annotation/5_GO/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/5_GO/*.GO_annotation.xls   result_tmp/$x/7_Annotation/5_GO/ `;
	`ln -s $dir/$x/5_FunctionalElements/11_Annotation/5_GO/*.GO_summary.xls   result_tmp/$x/7_Annotation/5_GO/ `;

}


