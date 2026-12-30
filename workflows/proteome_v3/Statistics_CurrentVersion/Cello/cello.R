library(openxlsx)
library(stringr)
library(dplyr)
library(Biostrings)
library(seqinr)

Args <- commandArgs(T)

Path <- "/database/qzhou/P20221006803cello/"
setwd(Path)
#Type <- ""


  ###################读取all.fasta########################
Fas <- as.data.frame(readAAStringSet("all.fasta",format = "fasta"))
system(paste0("mkdir ", getwd(), "/cello/"))
  ###################单条肽段sequence分析########################
for( i in 1:nrow(Fas)){
  write.fasta(Fas[i,] %>% as.character(), rownames(Fas)[i], paste0(Path,"cello/a",i,".fasta"), open = "w", nbchar = 60, as.string = TRUE)
  ###################建立PSSM矩阵########################
  #system(paste0("/database/proteome/Statistics/CurrentVersion/Cello/blast.sh -d ",Path,"cello/a",i,".fasta -e ",Path,"cello/a",i,".blast"))
  system(paste0("psiblast -db /database/blastdb/swiss-prot/uniprot_sprot/swissprot -query ",Path,"cello/a",i,".fasta -num_iterations 3 -out_ascii_pssm ",Path,"cello/a",i,".blast"))


}

###################上传Loctree3 Docker运行########################
#system("docker start loctree3")
#system(paste0("docker cp ", getwd(), "/cello/a.fasta 19a78b50702a:/home/"))
#system(paste0("docker cp ", getwd(), "/cello/a.blast 19a78b50702a:/home/"))
#system(paste0("docker cp ", getwd(), "/cello/a.profile ", "19a78b50702a:/home/"))
#system("sudo docker exec 19a78b50702a /bin/bash -c 'bash /home/Subcellular_annotation.sh'")
###################读取结果########################
#system(paste0("docker cp 19a78b50702a:/home/euka_output.lc3 ", getwd(), "/" ))

#output <- 