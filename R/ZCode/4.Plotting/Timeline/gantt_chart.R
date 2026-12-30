#' @TODO 输出甘特图 (gantt-charts)
#' @param  outfile, 输出文件路径
#' @returnType
#' @return
#'
#' @author ZGX
#
# https://stackoverflow.com/questions/3550341/gantt-charts-with-r
# https://stackoverflow.com/questions/44265512/creating-a-timeline-in-r


# librar(timelineS)
# timelineG(df=life_country, start="Start", end="End", names="Name", 
# phase="Phase", group1="Country", group2="Gender")



# https://stats.stackexchange.com/questions/20421/plotting-events-on-a-timeline-in-r
# zucchini <- function(st, en, mingap=1)
# {
#   i <- order(st, en-st);
#   st <- st[i];
#   en <- en[i];
#   last <- r <- 1
#   while( sum( ok <- (st > (en[last] + mingap)) ) > 0 )
#   {
#     last <- which(ok)[1];
#     r <- append(r, last);
#   }
#   if( length(r) == length(st) )
#     return( list(c = list(st[r], en[r]), n = 1 ));

#   ne <- zucchini( st[-r], en[-r]);
#   return(list( c = c(list(st[r], en[r]), ne$c), n = ne$n+1));
# }

# coliflore <- function(st, en, mingap = 1)
# {
#   zu <- zucchini(st, en, mingap);
#   plot.new();
#   plot.window( xlim=c(min(st), max(en)), ylim = c(0, zu$n+1));
#   box(); axis(1);
#   for(i in seq(1, 2*zu$n, 2))
#   {
#     x1 <- zu$c[[i]];
#     x2 <- zu$c[[i+1]];
#     for(j in 1:length(x1))
#       rect( x1[j], (i+1)/2,  x2[j], (i+1)/2+0.5, col="gray", border=NA );
#   }
# }
# https://stats.stackexchange.com/questions/20421/plotting-events-on-a-timeline-in-r



# library(TraMineR)
# http://traminer.unige.ch/doc/seqplot.html
# https://stackoverflow.com/questions/28965909/plot-event-sequences-event-sequences-clustering
# seqrplot(biofam.seq, group=biofam$sex, criterion="dist", diss=biofam.om)