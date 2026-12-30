argv <- commandArgs(TRUE)
if(length(argv)<1){
        cat("\nUsage:\n\tRscript count_inter_DEGs_list.R file1 file2 file3 ... \n\t(file count > 2)\n")
        quit()
        n

        cat("\n")
}
#argv <- c("F133_1" ,"F133_2"  ,"F133_3"  )

  length=c()
  all_gene=list()
  df=data.frame()

for (file in argv){
        compare=file
        exp=read.table(file,head=F)
        gene=as.character(exp[,1])
        all_gene[[compare]]=gene

}
DEG_group=list()
venn=data.frame()
for(i in names(all_gene)){
        for(j in names(all_gene)){
                DEG=intersect((all_gene[[i]]),(all_gene[[j]]))
                venn[i,j]=length(DEG)
                DEG_group[[paste("intersect(",i,",",j,")",sep="")]]=DEG
        }
}
cellwidth=350/dim(venn)[1]
if(dim(venn)[1]<5){cellwidth=50}
fs_max=7
height=600*dim(venn)[1]/3
width=600*dim(venn)[1]/3
res=72*dim(venn)[1]/3
if(res<152){res=152}

library(pheatmap)
#pdfout=paste( c(argv,"venn_table.pdf"),collapse="__")
#pngout=paste( c(argv,"venn_table.png"),collapse="__")
pdfout="venn_table.pdf"
pngout="venn_table.png"
pdf(pdfout, width = 10, height = 10, onefile = F)
pheatmap(venn,fontsize=fs_max,cellwidth=cellwidth,cellheight=cellwidth,fontsize_row=fs_max,fontsize_col=fs_max,display_numbers=T,number_format="%d",cluster_rows=F,cluster_cols=F)
dev.off()
#png(pngout,height=height,width=width,res=res)
#pheatmap(venn,fontsize=fs_max,cellwidth=cellwidth,cellheight=cellwidth,fontsize_row=fs_max*0.8,fontsize_col=fs_max*0.8,display_numbers=T,number_format="%d",cluster_rows=F,cluster_cols=F)
#dev.off()
write.table(venn,"inner_DEGs_count.txt",sep="\t",quote=F)


