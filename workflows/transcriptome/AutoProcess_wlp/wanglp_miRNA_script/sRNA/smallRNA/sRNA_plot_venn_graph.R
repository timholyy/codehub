#!/public/opt/bin/R-3.2.0/bin/Rscript
library(VennDiagram)
library(data.table)
argv <- commandArgs(TRUE)
#in_file <- "venn_all.txt"
in_file <- argv[1]
ve <- readLines(in_file)
li <- lapply(ve, function(x) strsplit(x, split = " ")[[1]])
li_unique <- li[(1:(length(li) %/% 2)) * 2 - 1]
f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f <- list(f2, f3, f4, f5)
pdf(paste(argv[length(argv)], "_unique.pdf", sep = ''))
p <- venn.diagram(x = li_unique, 
             category = argv[2:(length(argv) - 1)], 
             filename = NULL, 
             reverse = TRUE, 
             lty = "blank",
             margin = 0.3, 
             fill = f[[length(li_unique) - 1]], 
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
grid.draw(p)
dev.off()
dt <- data.table(seqs = li[[1]], counts = li[[2]], key = "seqs")
for (i in 2:(length(li) %/% 2)){
    dtt <- data.table(seqs = li[[2 * i - 1]], counts = li[[2 * i]], key = "seqs")
    dt <- merge(dt, dtt, all = TRUE)
}
dt$seqs <- NULL
dt <- apply(dt, c(1,2), as.numeric)
s <- apply(dt, 1, sum, na.rm = T)
if(ncol(dt) == 2){
    venn.plot <- draw.pairwise.venn(
        area1 = sum(s[complete.cases(dt[,1])]),
        area2 = sum(s[complete.cases(dt[,2])]),
        cross.area = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2]))]),
        category = argv[2:(length(argv) - 1)],
        fill = f[[1]],
        reverse = TRUE, 
        lty = "blank",
        margin = 0.3, 
        cat.cex = 1,
        cex = 0.9,
	#ext.text = F,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    pdf(file = paste(argv[length(argv)], "_total.pdf", sep = ''))
    grid.draw(venn.plot)
    dev.off()
}
if(ncol(dt) == 3){
    venn.plot <- draw.triple.venn(
        area1 = sum(s[complete.cases(dt[,1])]),
        area2 = sum(s[complete.cases(dt[,2])]),
        area3 = sum(s[complete.cases(dt[,3])]),
        n12 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2]))]),
        n23 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3]))]),
        n13 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3]))]),
        n123 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3]))]),
        category = argv[2:(length(argv) - 1)],
        #filename = paste(argv[length(argv)], "_total.png", sep = ''),
        fill = f[[2]],
        reverse = TRUE, 
        lty = "blank",
        margin = 0.3, 
        cat.cex = 1,
        cex = 0.9,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    pdf(file = paste(argv[length(argv)], "_total.pdf", sep = ''))
    grid.draw(venn.plot)
    dev.off()
}
if(ncol(dt) == 4){
    venn.plot <- draw.quad.venn(
        area1 = sum(s[complete.cases(dt[,1])]),
        area2 = sum(s[complete.cases(dt[,2])]),
        area3 = sum(s[complete.cases(dt[,3])]),
        area4 = sum(s[complete.cases(dt[,4])]),
        n12 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2]))]),
        n13 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3]))]),
        n14 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,4]))]),
        n23 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3]))]),
        n24 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,4]))]),
        n34 = sum(s[(complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n123 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3]))]),
        n124 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,4]))]),
        n134 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n234 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n1234 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        category = argv[2:(length(argv) - 1)],
        #filename = paste(argv[length(argv)], "_total.png", sep = ''),
        fill = f[[3]],
        reverse = TRUE, 
        lty = "blank",
        margin = 0.3, 
        cat.cex = 1,
        cex = 0.9,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    pdf(file = paste(argv[length(argv)], "_total.pdf", sep = ''))
    grid.draw(venn.plot)
    dev.off()
}
if(ncol(dt) == 5){
    venn.plot <- draw.quintuple.venn(
        area1 = sum(s[complete.cases(dt[,1])]),
        area2 = sum(s[complete.cases(dt[,2])]),
        area3 = sum(s[complete.cases(dt[,3])]),
        area4 = sum(s[complete.cases(dt[,4])]),
        area5 = sum(s[complete.cases(dt[,5])]),
        n12 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2]))]),
        n13 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3]))]),
        n14 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,4]))]),
        n15 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,5]))]),
        n23 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3]))]),
        n24 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,4]))]),
        n25 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,5]))]),
        n34 = sum(s[(complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n35 = sum(s[(complete.cases(dt[,3])) & (complete.cases(dt[,5]))]),
        n123 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3]))]),
        n124 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,4]))]),
        n125 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,5]))]),
        n134 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n135 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3])) & (complete.cases(dt[,5]))]),
        n145 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        n234 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n235 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,5]))]),
        n245 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        n345 = sum(s[(complete.cases(dt[,3])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        n1234 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4]))]),
        n1235 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,5]))]),
        n1245 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        n1345 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        n2345 = sum(s[(complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        n12345 = sum(s[(complete.cases(dt[,1])) & (complete.cases(dt[,2])) & (complete.cases(dt[,3])) & (complete.cases(dt[,4])) & (complete.cases(dt[,5]))]),
        category = argv[2:(length(argv) - 1)],
        #filename = paste(argv[length(argv)], "_total.png", sep = ''),
        fill = f[[4]],
        reverse = TRUE, 
        lty = "blank",
        margin = 0.3, 
        cat.cex = 1,
        cex = 0.9,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    pdf(file = paste(argv[length(argv)], "_total.pdf", sep = ''))
    grid.draw(venn.plot)
    dev.off()
}
