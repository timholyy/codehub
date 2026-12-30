kmer=$1
xls=$2
awk '{print NR,$1}' $xls >$kmer.xls
ksp=`awk '{x+=$2}END{print x}' $kmer.xls`
kn=`awk '{x+=$1*$2}END{print x}' $kmer.xls`
k1=`awk 'NR==1AND{print $2}' $kmer.xls`
k1p=`awk 'BEGIN{printf "%.2f%\n",('$k1'/'$ksp')*100}'`
k2=`awk 'NR==2AND{print $2}' $kmer.xls`
k2p=`awk 'BEGIN{printf "%.2f%\n",('$k2'/'$ksp')*100}'`
k3=`awk 'NR==3AND{print $2}' $kmer.xls`
k3p=`awk 'BEGIN{printf "%.2f%\n",('$k3'/'$ksp')*100}'`
echo kn= $kn ,ksp= $ksp ,k1= $k1 ,k1%= $k1p ,k2= $k2 ,k2%= $k2p ,k3= $k3 ,k3%= $k3p
