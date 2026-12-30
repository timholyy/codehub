library("optparse")

option_list <- list(
        make_option(c("-a", "--Annotation"), help="input file, matrix file, must GO info with colum name <GO>, the first colum must be Gene "),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default="."),
	make_option(c("-l", "--level"), help="the GO level you want to show ,default %default",default=2),
	make_option(c("-g", "--keepGene"), help="show gene list in table, default %default",action="store_true",default= FALSE)
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

if(is.null(opt$Annotation)){
  print_help(opt_parser);
  stop("must give -a/--Annotation", call.=FALSE)
 }


library(tidyverse)
library(dplyr)
library("GO.db")
library(clusterProfiler)

godb <- AnnotationDbi::select(GO.db, keys(GO.db), columns(GO.db))

annotation = read.table(opt$Annotation,header=T,stringsAsFactors=F,sep="\t")

colnames(annotation)[1]="ID"

annotation=annotation[annotation$GO !="-",]

gene2go <- annotation %>% dplyr::select(Gene = ID, GOID = GO) %>% separate(GOID, paste0("X", 1:(max(str_count(.$GOID,";"))+1), seq = ""), sep = ";")%>% gather(key = "X", value = "GOID", -Gene)%>%dplyr::select(Gene, GOID)%>%na.omit() %>% base::unique()

new_go=buildGOmap(data.frame(GO=gene2go$GOID,Gene=gene2go$Gene))

colnames(new_go)=c("GOID","Gene")


go2gene <- new_go %>% group_by(GOID) %>% summarise(Gene = str_c(Gene, collapse = ",")) %>% mutate(Count = str_count(Gene, ",")+1) %>% arrange(desc(Count)) %>% left_join(godb)






getGOLevel <- function(ont, level) {
    switch(ont,
           MF = {
               topNode <- "GO:0003674"
               Children <- GOMFCHILDREN
           },
           BP = {
               topNode <- "GO:0008150"
               Children <- GOBPCHILDREN
           },
           CC = {
               topNode <- "GO:0005575"
               Children <- GOCCCHILDREN
           }
           )

    max_level <- max(level)
    if (any(level == 1)) {
        all_nodes <- topNode
    } else {
        all_nodes <- c()
    }

    Node <- topNode
    for (i in seq_len(max_level-1)) {
        Node <- mget(Node, Children, ifnotfound=NA)
        Node <- unique(unlist(Node))
        Node <- as.vector(Node)
        Node <- Node[!is.na(Node)]
        if ((i+1) %in% level) {
            all_nodes <- c(all_nodes, Node)
        }
    }
    return(all_nodes)
}


go_level2 <- union(getGOLevel("MF", opt$level), getGOLevel("CC", opt$level)) %>% union(getGOLevel("BP", opt$level))

go2gene_level <- go2gene %>% filter(GOID %in% go_level2)

result <- data.frame(ONTOLOGY=go2gene_level$ONTOLOGY,GOID=go2gene_level$GOID,TERM=go2gene_level$TERM,Count=go2gene_level$Count,Gene=go2gene_level$Gene)
if(!opt$keepGene ){
    result=result[,-5]
}

write_tsv(result, paste(opt$outdir,paste("GO_level",opt$level,".txt",sep=""),sep=""), na = "")
