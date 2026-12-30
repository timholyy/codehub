#for i in green magenta black red brown turquoise pink blue yellow
for i in purple greenyellow tan salmon cyan
do 
Rscript /home/R05/216_194/Development/WGCNA/5_cytpscape.R  0.1 $1 ${i}
done

#for i in green magenta black red brown turquoise pink blue yellow
for i in purple greenyellow tan salmon cyan
do 
perl /home/R05/216_194/script/degree.pl  CytoscapeInput-edges-${i}.0.1.txt CytoscapeInput-nodes-${i}.0.1.txt
done
