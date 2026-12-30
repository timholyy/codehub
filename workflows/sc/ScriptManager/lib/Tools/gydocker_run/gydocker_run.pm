package Tools::gydocker_run::gydocker_run;
#package gydocker_run;

use strict;
use warnings;
use ScriptManager;
use Exporter;
use Carp qw(confess);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
use Data::Dumper;
use Tools::Quick_Bsub::Quick_Bsub;

our @ISA = qw(Exporter); 
our @EXPORT = qw(gydocker_run);
our @EXPORT_OK = qw(gydocker_run);

sub gydocker_run {
	my %opt = @_;

	confess "opt in is not offered!" if !$opt{"in"};
	confess $opt{"in"}." is not a file!" if ! -f $opt{"in"};

	# initial variables
	$opt{"in"} = abs_path($opt{"in"});
	$opt{"cpu"} ||=1;
	$opt{"memory"} ||="8G";
	$opt{"name"} ||= basename($opt{"in"});

	$opt{"outdir"} ||=".";
	mkdir $opt{"outdir"} unless(-d $opt{"outdir"});

	# set environment variables
	my %back_ENV=%ENV;
	%ENV=(
	          'SSH_CLIENT' => '172.18.10.1 6246 22',
	          'BASH_FUNC_module()' => '() {  eval `/usr/bin/modulecmd bash $*`
	}',
	          'BINARY_TYPE_HPC' => '',
	          'LSF_ENVDIR' => '/YZGROUP4/ibm/LSF_20181010/RUN/conf',
	          'LESSOPEN' => '||/usr/bin/lesspipe.sh %s',
	          'PWD' => '/YZGROUP4/home/T01',
	          'LANG' => 'en_US.UTF-8',
	          'USER' => 'T01',
	          'LOGNAME' => 'T01',
	          'SHLVL' => '1',
	          'PATH' => '/YZGROUP4/PKG/gydocker:/YZGROUP4/ibm/LSF_20181010/RUN/10.1/linux3.10-glibc2.17-x86_64/etc:/YZGROUP4/ibm/LSF_20181010/RUN/10.1/linux3.10-glibc2.17-x86_64/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin:/YZGROUP4/home/T01/.local/bin:/YZGROUP4/home/T01/bin',
	          'MODULEPATH' => '/usr/share/Modules/modulefiles:/etc/modulefiles:/YZGROUP4/modulefiles',
	          'HISTSIZE' => '2000',
	          'TERM' => 'xterm',
	          'LSF_SERVERDIR' => '/YZGROUP4/ibm/LSF_20181010/RUN/10.1/linux3.10-glibc2.17-x86_64/etc',
	          'SSH_TTY' => '/dev/pts/97',
	          'HOME' => '/YZGROUP4/home/T01',
	          'LD_LIBRARY_PATH' => '/YZGROUP4/ibm/LSF_20181010/RUN/10.1/linux3.10-glibc2.17-x86_64/lib',
	          'SSH_CONNECTION' => '172.18.10.1 6246 172.18.10.4 22',
	          'MANPATH' => '/YZGROUP4/ibm/LSF_20181010/RUN/10.1/man:',
	          'MODULESHOME' => '/usr/share/Modules',
	          'MAIL' => '/var/spool/mail/T01',
	          'XDG_SESSION_ID' => '182246',
	          'LOADEDMODULES' => 'applications/gydocker/1.0.0',
	          'HOSTNAME' => 'njmgt02-07-hs',
	          'LSF_BINDIR' => '/YZGROUP4/ibm/LSF_20181010/RUN/10.1/linux3.10-glibc2.17-x86_64/bin',
	          'XDG_RUNTIME_DIR' => '/run/user/3072',
	          'LSF_LIBDIR' => '/YZGROUP4/ibm/LSF_20181010/RUN/10.1/linux3.10-glibc2.17-x86_64/lib',
	          '_' => '/usr/bin/perl',
	          'LS_COLORS' => 'rs=0:di=01;34:ln=01;36:mh=00:pi=40;33:so=01;35:do=01;35:bd=40;33;01:cd=40;33;01:or=40;31;01:mi=01;05;37;41:su=37;41:sg=30;43:ca=30;41:tw=30;42:ow=34;42:st=37;44:ex=01;32:*.tar=01;31:*.tgz=01;31:*.arc=01;31:*.arj=01;31:*.taz=01;31:*.lha=01;31:*.lz4=01;31:*.lzh=01;31:*.lzma=01;31:*.tlz=01;31:*.txz=01;31:*.tzo=01;31:*.t7z=01;31:*.zip=01;31:*.z=01;31:*.Z=01;31:*.dz=01;31:*.gz=01;31:*.lrz=01;31:*.lz=01;31:*.lzo=01;31:*.xz=01;31:*.bz2=01;31:*.bz=01;31:*.tbz=01;31:*.tbz2=01;31:*.tz=01;31:*.deb=01;31:*.rpm=01;31:*.jar=01;31:*.war=01;31:*.ear=01;31:*.sar=01;31:*.rar=01;31:*.alz=01;31:*.ace=01;31:*.zoo=01;31:*.cpio=01;31:*.7z=01;31:*.rz=01;31:*.cab=01;31:*.jpg=01;35:*.jpeg=01;35:*.gif=01;35:*.bmp=01;35:*.pbm=01;35:*.pgm=01;35:*.ppm=01;35:*.tga=01;35:*.xbm=01;35:*.xpm=01;35:*.tif=01;35:*.tiff=01;35:*.png=01;35:*.svg=01;35:*.svgz=01;35:*.mng=01;35:*.pcx=01;35:*.mov=01;35:*.mpg=01;35:*.mpeg=01;35:*.m2v=01;35:*.mkv=01;35:*.webm=01;35:*.ogm=01;35:*.mp4=01;35:*.m4v=01;35:*.mp4v=01;35:*.vob=01;35:*.qt=01;35:*.nuv=01;35:*.wmv=01;35:*.asf=01;35:*.rm=01;35:*.rmvb=01;35:*.flc=01;35:*.avi=01;35:*.fli=01;35:*.flv=01;35:*.gl=01;35:*.dl=01;35:*.xcf=01;35:*.xwd=01;35:*.yuv=01;35:*.cgm=01;35:*.emf=01;35:*.axv=01;35:*.anx=01;35:*.ogv=01;35:*.ogx=01;35:*.aac=01;36:*.au=01;36:*.flac=01;36:*.mid=01;36:*.midi=01;36:*.mka=01;36:*.mp3=01;36:*.mpc=01;36:*.ogg=01;36:*.ra=01;36:*.wav=01;36:*.axa=01;36:*.oga=01;36:*.spx=01;36:*.xspf=01;36:',
	          'SHELL' => '/bin/bash',
	          '_LMFILES_' => '/YZGROUP4/modulefiles/applications/gydocker/1.0.0',
	          'HISTCONTROL' => 'ignoredups'

	);

	$ENV{"SSH_CLIENT"}=$back_ENV{"SSH_CLIENT"};
	$ENV{"SSH_TTY"}=$back_ENV{"SSH_TTY"};
	$ENV{"PWD"}=$back_ENV{"PWD"};
	$ENV{"USER"}=$back_ENV{"USER"};
	$ENV{"LOGNAME"}=$back_ENV{"LOGNAME"};
	$ENV{"HOME"}=$back_ENV{"HOME"};
	$ENV{"SSH_CONNECTION"}=$back_ENV{"SSH_CONNECTION"};
	$ENV{"HOSTNAME"}=$back_ENV{"HOSTNAME"};
	$ENV{"XDG_RUNTIME_DIR"}=$back_ENV{"XDG_RUNTIME_DIR"};
	$ENV{"_"}=$back_ENV{"_"};
	$ENV{"LS_COLORS"}=$back_ENV{"LS_COLORS"};


	# add gydocker-run before commands
	open IN, $opt{"in"} or die $!;
	open OUT, ">$opt{'outdir'}/$opt{'name'}.gydocker.sh";
	while (<IN>) {
		chomp;
		next if(/^\s*$/ || /^\#/);
		print OUT "gydocker-run $opt{'image'} \"$_\"\n";
	}
	close IN;
	close OUT;

	return quick_bsub(
		in => "$opt{'outdir'}/$opt{'name'}.gydocker.sh",
		outdir => $opt{"outdir"},
		cpu => $opt{"p"},
		queue => "gydocker",
		memory => $opt{"memory"}
	);
}
