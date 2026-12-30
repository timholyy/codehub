indir=$1
outdir=$2
tmpdir=$3

ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/A3SS.txt $outdir/7_structure/7.4_diffAS/{}.A3SS.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/A5SS.txt $outdir/7_structure/7.4_diffAS/{}.A5SS.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/MXE.txt $outdir/7_structure/7.4_diffAS/{}.MXE.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/RI.txt $outdir/7_structure/7.4_diffAS/{}.RI.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/SE.txt $outdir/7_structure/7.4_diffAS/{}.SE.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/summary.txt $outdir/7_structure/7.4_diffAS/{}.summary.txt
