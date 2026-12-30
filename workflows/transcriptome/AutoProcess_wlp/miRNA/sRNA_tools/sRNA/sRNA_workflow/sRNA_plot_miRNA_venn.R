#input files:expression,venn_map.txt
#venn_map.txt
#3	CK:CK	H1,H2,H3:H1-H3	N1,N2,N3:N1-N3
#4	H1:H1	H2:H2	H3:H3	CK:CK
#4	N1:N1	N2:N2	N3:N3	CK:CK
library(VennDiagram)
map_file <- "venn_map.txt"
in_file <- "expression"
output_filepath <- ""
argv <- commandArgs(TRUE)
if(length(argv) > 0){
    if (length(argv) != 2) stop ('The script needs two files: venn_map.txt expression')
    map_file <- argv[1]
    in_file <- argv[2]
}
venn <- readLines(map_file)
df <- read.table(in_file, sep = "\t", stringsAsFactors = F,
                 header = TRUE, check.names = F, quote = "",)
count = 0
f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f <- list(f2, f3, f4, f5)
for(k in venn){
    count <- count + 1
    l <- strsplit(k, split = "\t")[[1]]
    groups <- as.numeric(l[1])
    data <- data.frame(row.names = rownames(df))
    for (i in 1:groups){
        ll <- strsplit(l[i+1], split = ":")[[1]]
        samples <- ll[1]
        lab <- ll[2]
        sample <- strsplit(samples, split = ",")[[1]]
        for (j in 1:length(sample)){
            if(j == 1){
                data[[lab]] <- df[[sample[j]]]
            }else{
                data[[lab]] <- data[[lab]] + df[[sample[j]]]
            }
        }
    }
    data2 <- data
    data$OTU <- c(1:nrow(data))
    for (i in 1:(ncol(data)-1)){
        for (j in 1:nrow(data)){
            if (data[j,i] != 0){
                data[j,i] <- data[j,ncol(data)]
            }else{
                data[j,i] <- NA
            }
        }
    }
    data$OTU <- NULL
    data <- lapply(data, sort, decreasing = T, na.last = NA)
    file <- names(data)[1]
    for (i in 2:length(names(data))){
        file <- paste(file, "_", names(data)[i], sep = "")
    }
    file1 <- paste(file, "_unique.pdf", sep = "")
    file1_png <- paste(file, "_unique.png", sep = "")

    pdf(file1)
    p <- venn.diagram(x = data, 
                      category = names(data), 
                      filename = NULL, 
                      reverse = TRUE, 
                      lwd = 0,
                      lty = "blank",
                      col = "white",
                      margin = 0.3, 
                      fill = f[[groups - 1]], 
                      #height = 2500,
                      #width = 2500,
                      cat.cex = 1,
                      #cat.dist = 0.23,
                      #cat.pos = c(0, 10, 7, 5, 2),
                      cex = 0.9,
                      sub.cex = 0.7,
                      #alpha = 0.5,
                      #rotation.degree = 60,
    )
    grid.draw(p)
    dev.off()

    png(file1_png)
    p <- venn.diagram(x = data,
                      category = names(data),
                      filename = NULL,
                      reverse = TRUE,
                      lwd = 0,
                      lty = "blank",
                      col = "white",
                      margin = 0.3,
                      fill = f[[groups - 1]],
                      #height = 2500,
                      #width = 2500,
                      cat.cex = 1,
                      #cat.dist = 0.23,
                      #cat.pos = c(0, 10, 7, 5, 2),
                      cex = 0.9,
                      sub.cex = 0.7,
                      #alpha = 0.5,
                      #rotation.degree = 60,
    )
    grid.draw(p)
    dev.off()
	
    #venn of total
    sums = rowSums(data2)
    ID = as.character(c(1:nrow(data2)))
    l <- list()
    for (lab in colnames(data2)){
        for (i in 1:nrow(data2)){
            if(data2[[lab]][i] != 0){
                l[[lab]] <- c(l[[lab]], paste(ID[i], as.character(c(1:sums[i])), sep = "_"))
            }
        }
    }
    file2 <- paste(file, "_total.pdf", sep = "")
    file2_ng <- paste(file, "_total.png", sep = "")
    pdf(file2)
    p <- venn.diagram(x = l, 
                      category = names(l), 
                      filename = NULL, 
                      reverse = TRUE, 
                      lwd = 0,
                      lty = "blank",
                      col = "white",
                      margin = 0.3, 
                      fill = f[[groups - 1]], 
                      #height = 2500,
                      #width = 2500,
                      cat.cex = 1,
                      #cat.dist = 0.23,
                      #cat.pos = c(0, 10, 7, 5, 2),
                      cex = 0.9,
                      sub.cex = 0.7,
                      #alpha = 0.5,
                      #rotation.degree = 60,
    )
    grid.draw(p)
    dev.off()

    png(file2_png)
    p <- venn.diagram(x = l,
                      category = names(l),
                      filename = NULL,
                      reverse = TRUE,
                      lwd = 0,
                      lty = "blank",
                      col = "white",
                      margin = 0.3,
                      fill = f[[groups - 1]],
                      #height = 2500,
                      #width = 2500,
                      cat.cex = 1,
                      #cat.dist = 0.23,
                      #cat.pos = c(0, 10, 7, 5, 2),
                      cex = 0.9,
                      sub.cex = 0.7,
                      #alpha = 0.5,
                      #rotation.degree = 60,
    )
    grid.draw(p)
    dev.off()


}

