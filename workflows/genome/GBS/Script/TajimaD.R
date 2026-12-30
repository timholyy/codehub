# /PERSONALBIO/Work/Genome/G03/.conda/envs/R36/bin/Rscript TajimaD.R out.Tajima.D 
library(ggplot2)

args <- commandArgs(TRUE)
infile <- args[1]
pop_mark <- args[2]

if(is.na(pop_mark)){
  pop_mark <- FALSE
}

mydata <- read.table(infile, header = TRUE,stringsAsFactor=F)
for(chr in unique(mydata$CHROM)){
  chrdata=subset(mydata,CHROM == chr)
  if(pop_mark == FALSE){
    ggplot(chrdata) +
    geom_line(aes(x = BIN_START / 1000000, y = TajimaD, group = factor(CHROM), color = CHROM), stat = "identity", alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
    scale_x_continuous(expand = c(0, 0)) +
    facet_wrap(CHROM ~ ., nrow = 1, scales = "free_x") +
    labs(y = "Tajima's D", x = "Position(M)") +
    theme_bw() +
    theme(
      panel.border = element_blank(),
      panel.grid = element_blank(),
      panel.spacing = unit(0.4, "cm"),
      axis.line = element_line(color = "black"),
      axis.text = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      legend.position = "none",
    )
  }else{
    ggplot(chrdata) +
    geom_line(aes(x = BIN_START / 1000000, y = TajimaD, group = factor(POP), color = POP), stat = "identity", alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
    scale_x_continuous(expand = c(0, 0)) +
    facet_wrap(CHROM ~ ., nrow = 1, scales = "free_x") +
    labs(y = "Tajima's D", x = "Position(M)") +
    theme_bw() +
    theme(
      panel.border = element_blank(),
      panel.grid = element_blank(),
      panel.spacing = unit(0.4, "cm"),
      axis.line = element_line(color = "black"),
      axis.text = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      # legend.position = "none",
    )
  }
  ggsave(paste("TajimaD_",chr,".png",sep=''), width = 8, height = 5, dpi = 300)
  ggsave(paste("TajimaD_",chr,".pdf",sep=''), width = 8, height = 5)
}