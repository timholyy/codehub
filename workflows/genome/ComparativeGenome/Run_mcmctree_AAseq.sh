seqfile=$1
treefile=$2
rootage=$3
export PATH=/PERSONALBIO/work/genome/g00/software/biosoftware/paml/paml-4.10.6/bin:$PATH
#cp /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/Compare_2run_divtime.r .
cp /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/mcmctree.ctl .
cp /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/wag.dat .

sed -i "s/seqfile = .*/seqfile = $seqfile/" mcmctree.ctl
sed -i "s/treefile = .*/treefile = $treefile/" mcmctree.ctl
sed -i "s/seqtype = .*/seqtype = 2/" mcmctree.ctl
sed -i "s/RootAge = .*/RootAge = \'$rootage\'/" mcmctree.ctl
sed -i "s/usedata = .* \(\*.*\)/usedata = 3    \1/" mcmctree.ctl
mkdir -p run01
cp $seqfile run01
cp $treefile run01
cp mcmctree.ctl run01
cp wag.dat run01
cd run01
export PATH=/PERSONALBIO/work/genome/g00/software/biosoftware/paml/paml-4.10.6/bin:$PATH
/PERSONALBIO/work/genome/g00/software/biosoftware/paml/paml-4.10.6/bin/mcmctree mcmctree.ctl > mcmctree_usedata3.out
cp out.BV ../in.BV
cd ..
sed -i "s/usedata = .* \(\*.*\)/usedata = 2    \1/" mcmctree.ctl
/PERSONALBIO/work/genome/g00/software/biosoftware/paml/paml-4.10.6/bin/mcmctree mcmctree.ctl > mcmctree_usedata2.out
perl -ne '$_=~s/:\s+([\d\.]+)/$a=$1*100; ": $a";/ge;print $_' FigTree.tre >in.tree
perl -ne '$_=~s/{([\d\.]+), ([\d\.]+)}/$a=$1*100; $b=$2*100; "{$a, $b}";/ge;print $_' in.tree >FigTree_result.tre




