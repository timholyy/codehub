library(ggplot2)
library(gtable)
library(grid)
argv=commandArgs(TRUE)

ggplot2.two_y_axis <- function(g1, g2) {
    g1 <- ggplotGrob(g1)
    g2 <- ggplotGrob(g2)
 
# Get the location of the plot panel in g1.
# These are used later when transformed elements of g2 are put back into g1
    pp <- c(subset(g1$layout, name == 'panel', se = t:r))
 
# Overlap panel for second plot on that of the first plot
    g1 <- gtable_add_grob(g1, g2$grobs[[which(g2$layout$name == 'panel')]], pp$t, pp$l, pp$b, pp$l)
 
# Then proceed as before:
 
# ggplot contains many labels that are themselves complex grob; 
# usually a text grob surrounded by margins.
# When moving the grobs from, say, the left to the right of a plot,
# Make sure the margins and the justifications are swapped around.
# The function below does the swapping.
# Taken from the cowplot package:
# https://github.com/wilkelab/cowplot/blob/master/R/switch_axis.R 
 
    hinvert_title_grob <- function(grob){
 
    # Swap the widths
        widths <- grob$widths
        grob$widths[1] <- widths[3]
        grob$widths[3] <- widths[1]
        grob$vp[[1]]$layout$widths[1] <- widths[3]
        grob$vp[[1]]$layout$widths[3] <- widths[1]
 
    # Fix the justification
        grob$children[[1]]$hjust <- 1 - grob$children[[1]]$hjust 
        grob$children[[1]]$vjust <- 1 - grob$children[[1]]$vjust 
        grob$children[[1]]$x <- unit(1, 'npc') - grob$children[[1]]$x
        grob
}
 
# Get the y axis title from g2
    index <- which(g2$layout$name == 'ylab-l') # Which grob contains the y axis title?
    ylab <- g2$grobs[[index]]        # Extract that grob
    ylab <- hinvert_title_grob(ylab)     # Swap margins and fix justifications
 
# Put the transformed label on the right side of g1
    g1 <- gtable_add_cols(g1, g2$widths[g2$layout[index, ]$l], pp$r)
    g1 <- gtable_add_grob(g1, ylab, pp$t, pp$r + 1, pp$b, pp$r + 1, clip = 'off', name = 'ylab-r')
 
# Get the y axis from g2 (axis line, tick marks, and tick mark labels)
    index <- which(g2$layout$name == 'axis-l')  # Which grob
    yaxis <- g2$grobs[[index]]          # Extract the grob
 
# yaxis is a complex of grobs containing the axis line, the tick marks, and the tick mark labels.
# The relevant grobs are contained in axis$children:
#   axis$children[[1]] contains the axis line;
#   axis$children[[2]] contains the tick marks and tick mark labels.
 
# First, move the axis line to the left
    yaxis$children[[1]]$x <- unit.c(unit(0, 'npc'), unit(0, 'npc'))
 
# Second, swap tick marks and tick mark labels
    ticks <- yaxis$children[[2]]
    ticks$widths <- rev(ticks$widths)
    ticks$grobs <- rev(ticks$grobs)
 
# Third, move the tick marks
    ticks$grobs[[1]]$x <- ticks$grobs[[1]]$x - unit(1, 'npc') + unit(3, 'pt')
 
# Fourth, swap margins and fix justifications for the tick mark labels
    ticks$grobs[[2]] <- hinvert_title_grob(ticks$grobs[[2]])
 
# Fifth, put ticks back into yaxis
    yaxis$children[[2]] <- ticks
 
# Put the transformed yaxis on the right side of g1
    g1 <- gtable_add_cols(g1, g2$widths[g2$layout[index, ]$l], pp$r)
    g1 <- gtable_add_grob(g1, yaxis, pp$t, pp$r + 1, pp$b, pp$r + 1, clip = 'off', name = 'axis-r')
    grid.newpage()
    grid.draw(g1)
}

in_file <- argv[1]
out_dir <- argv[2]

df<-read.table(in_file,sep="\t",header=T,quote="",comment.char = "")
df=df[1:30,]
df<-df[!is.na(df$Pathway),]
df=df[order(df$Level1),]

df$Category=df$Level1

df$Category <- factor(df$Category, levels = unique(df$Category))
df$Pathway <- factor(df$Pathway, levels = df$Pathway)

g1<- ggplot(df,aes(Pathway,list_number),color="black")+
  geom_col(position="dodge",width=0.7)+
  labs(x=NULL,y="Gene count")+
#  labs(x=NULL,y="Gene count",title=argv[3])+
  theme_bw()+
  theme(axis.text.x=element_text(size=10,angle=90,hjust=1),plot.title=element_text(hjust=0.5))+
  theme(panel.grid=element_blank())
#  coord_flip()

g2<- ggplot(df,aes(Pathway,-log10(as.numeric(Pvalue))),color="black")+
  geom_line(group=1)+geom_point(size=3,shape=20,color="#FFDEAD")+
  labs(x=NULL,y="-lgP-value")+
#  labs(x=NULL,y="-lgP-value",title=argv[3])+
  theme_bw()%+replace%
  theme(panel.background = element_rect(fill = NA),panel.grid=element_blank())+
  theme(axis.text.x=element_text(size=10,angle=90,hjust=1),plot.title=element_text(hjust=0.5))
#  coord_flip()


ggsave(paste(out_dir,"kegg_enrichment_barplot.pdf",sep="/"), width = 10, height = 10, ggplot2.two_y_axis(g1, g2))
ggsave(paste(out_dir,"kegg_enrichment_barplot.png",sep="/"), width = 10, height = 10, ggplot2.two_y_axis(g1, g2))

