#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;

my $BEGIN_TIME=time();

my ($out_dir,$item_id,$log,$command_file,
	$nr,$egg,$swiss,$unigene,$species,
	$b2g,$nr_xml,
	$merge,$nr_result,$egg_result,$swiss_result,$ko,$noann,$b2g_result);
&getopt;
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

if($nr || $egg || $swiss){
        INFO("blast begins.");

        my %config=(
        NR        => {
                plant  => $PATH_IN_ENV->{'nr_plant'},
                animal => $PATH_IN_ENV->{'nr_animal'},
                fungi  => $PATH_IN_ENV->{'nr_fungi'},
                rho    => $PATH_IN_ENV->{'nr_rho'}
        },
        eggNOG    => {
                plant  => $PATH_IN_ENV->{'eggNOG_plant'},
                animal => $PATH_IN_ENV->{'eggNOG_animal'},
                fungi  => $PATH_IN_ENV->{'eggNOG_fungi'},
	},
        swissprot => $PATH_IN_ENV->{'swissprot'}
);

	my @commands;
	if($nr){
		mkdir "$out_dir/NR" unless -d "$out_dir/NR";
		my $command ="$PATH_IN_ENV->{'blastx'} -query $unigene -db $config{'NR'}{$species} -out $out_dir/NR/blast.nr.xml -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads 16 && perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $out_dir/NR/blast.nr.xml $out_dir/NR/table && perl $SCRIPT_PATH->{'Annotation-NR_tophit_stat'} -i $out_dir/NR/table -o $out_dir/NR";
		push @commands,$command;
	}

	if($egg){
		mkdir "$out_dir/eggNOG" unless -d "$out_dir/eggNOG";
		my $command ="$PATH_IN_ENV->{'blastx'} -query $unigene -db $config{'eggNOG'}{$species} -out $out_dir/eggNOG/blast.eggNOG.result -outfmt 6 -evalue 1e-5 -max_target_seqs 5 -num_threads 16 && perl $SCRIPT_PATH->{'Annotation-eggNOG_summary'} -i $out_dir/eggNOG/blast.eggNOG.result -o $out_dir/eggNOG && Rscript $SCRIPT_PATH->{'Annotation-eggNOGClassBarplot'} $out_dir/eggNOG/eggNOG.catogery.txt $out_dir/eggNOG/eggNOG.catogery.png";
		push @commands,$command;
	}

	if($swiss){
		mkdir "$out_dir/Swissprot" unless -d "$out_dir/Swissprot";
                my $command ="$PATH_IN_ENV->{'blastx'} -query $unigene -db $config{'swissprot'} -out $out_dir/Swissprot/blast.swissprot.xml -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads 16 && perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $out_dir/Swissprot/blast.swissprot.xml $out_dir/Swissprot/swissprot.table && awk '{if(!a[\$1]){print;a[\$1]=1}}' $out_dir/Swissprot/swissprot.table > $out_dir/Swissprot/swissprot.tophit";
                push @commands,$command;
	}
        exec_command(\@commands,sh_name=>$item_id.".blast",p=>4);
	$nr_xml="$out_dir/NR/blast.nr.xml" if $nr;
	$nr_result="$out_dir/NR/table" if $nr;
	$egg_result="$out_dir/eggNOG/eggNOG.result" if $egg;
	$swiss_result="$out_dir/Swissprot/swissprot.tophit" if $swiss;
        INFO("blast done.\n\n");
}

if($b2g){
	INFO("GO begin.");
	mkdir "$out_dir/GO" unless -d "$out_dir/GO";
	my $b2g_dir=$PATH_IN_ENV->{'blast2go'};
	my $command="perl $SCRIPT_PATH->{'Annotation-correctBlastXml2.26Bug'} $nr_xml > $out_dir/GO/correct.nr.xml && java -cp $b2g_dir/*:$b2g_dir/ext/*: es.blast2go.prog.B2GAnnotPipe -in $out_dir/GO/correct.nr.xml -out $out_dir/GO/b2g_result -prop $b2g_dir/blast2go.properties -v -annot";
	exec_command($command, sh_name=>$item_id.".b2g");
	$b2g_result="$out_dir/GO/b2g_result.annot";
	INFO("GO done.\n\n");
}

if($merge){
	INFO("merge annotation begin.");
	mkdir "$out_dir/GO" unless -d "$out_dir/GO";
	mkdir "$out_dir/KEGG" unless -d "$out_dir/KEGG";
	my $command="perl $SCRIPT_PATH->{'Annotation-mergeAnnotation'} -o $out_dir -u $unigene -n $nr_result -g $b2g_result -k $ko -e $egg_result -s $swiss_result && perl $SCRIPT_PATH->{'Enrichment-creat_gaf'} -annotation $out_dir/Annotation.result.xls -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $out_dir/GO/annotation.gaf && perl $SCRIPT_PATH->{'Annotation-GO_level2'} -gaf $out_dir/GO/annotation.gaf -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $out_dir/GO && perl $SCRIPT_PATH->{'Annotation-kegg_level2'} -Annotation $out_dir/Annotation.result.xls -out_dir $out_dir/KEGG";
	exec_command($command);
	if($noann){
		$command="perl $Bin/add_position_to_novel_annotation.pl -novel_anno $out_dir/Annotation.result.xls -noann $noann -o $out_dir/Annotation.novel.xls";
		exec_command($command);
	}
	INFO("merge annotation done.\n\n");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO( "---------------------------------------------------------------");
INFO("Done. Total elapsed time : ",time()-$BEGIN_TIME,"s\n");
################################################
##sub
################################################

sub getopt{
        my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt] [-unigene novel_unigene.fasta -species animal -nr -egg -swiss | -nr_xml blast.nr.xml -b2g | -nr_result table -egg_result eggNOG.result -swiss swissprot.tophit -b2g_result b2g_result.annot -ko ko.txt -merge ]");
        $opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
        $opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id, optional, default submit time");
        $opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");

        $opt->add_opt("unigene:s"=>\$unigene, type_tip=>"file",help_text=>"novel_unigene.fasta", group =>["NR","eggNOG","Swissprot","merge annotation"]);
        $opt->add_opt("species:s"=>\$species, type_tip=>"str",help_text=>"animal or plant or fungi", group=>["NR","eggNOG"]);
        $opt->add_opt("nr"=>\$nr, help_text=>"use this option to run blast with NR database",group => "NR");
        $opt->add_opt("egg"=>\$egg, help_text=>"use this option to run blast with eggNOG database",group => "eggNOG");
        $opt->add_opt("swiss"=>\$swiss, help_text=>"use this option to run blast with Swissprot database",group =>"Swissprot");

	$opt->add_opt("nr_xml:s"=>\$nr_xml, type_tip=>"file",help_text=>"blast.nr.xml", group=>"blast2go");
        $opt->add_opt("b2g"=>\$b2g, help_text=>"use this option to run blast2go", group=>"blast2go");

	$opt->add_opt("nr_result:s"=>\$nr_result, type_tip=>"file",help_text=>"table", group=>"merge annotation");
	$opt->add_opt("b2g_result:s"=>\$b2g_result, type_tip=>"file",help_text=>"b2g_result.annot", group=>"merge annotation");
	$opt->add_opt("egg_result:s"=>\$egg_result, type_tip=>"file",help_text=>"eggNOG.result", group=>"merge annotation");
	$opt->add_opt("swiss_result:s"=>\$swiss_result, type_tip=>"file",help_text=>"swissprot.tophit", group=>"merge annotation");
	$opt->add_opt("ko:s"=>\$ko, type_tip=>"file",help_text=>"ko.txt", group=>"merge annotation");
	$opt->add_opt("noann:s"=>\$noann, type_tip=>"file",help_text=>"mapped_isoforms_without_annotation.txt", group=>"merge annotation");
        $opt->add_opt("merge"=>\$merge, help_text=>"use this option to merge annotaion, plot GO_level2 and KEGG level2 barplot", group=>"merge annotation");

        $opt->add_depend(["nr", "egg","swiss"] => "unigene");
	$opt->add_depend(["nr", "egg"] => "species");
	$opt->add_depend_alt("b2g" => ["nr","nr_xml"]);
	$opt->add_depend("merge"=> [["nr","nr_result"],["egg","egg_result"],["swiss","swiss_result"],["b2g","b2g_result"],"ko"]);
        $opt->accept_opt();
}

