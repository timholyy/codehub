library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[2]
config_file <- argv[1]
df <- read.table(in_file, sep = "\t", header = F, stringsAsFactors = F)
config <- read.table(config_file, header = F, sep = "\t", stringsAsFactors = F,
                     quote = "", row.names = 2)
config[, 1] <- sapply(config[, 1], function(x) strsplit(x, split = ".", fixed = T)[[1]][1])
config <- t(config)
config <- config[1,]
colnames(df) <- c("sample", "count", "type")
df$sample <- sapply(df$sample, function(x) config[x])
summ_unique <- tapply(df$count, list(df$sample, df$type), length)
summ_total <- tapply(df$count, list(df$sample, df$type), sum)
summ_unique <- cbind(sample = rownames(summ_unique), summ_unique)
summ_total <- cbind(sample = rownames(summ_total), summ_total)
write.table(summ_unique, "rfam_unique.summary", sep = "\t", quote = F, row.names = F)
write.table(summ_total, "rfam_total.summary", sep = "\t", quote = F, row.names = F)
df$t_u <- "total"
dff <- df
dff$count <- 1
dff$t_u <- "unique"
df <- rbind(df,dff)
df$temp <- "A"
q <- ggplot(data = df, aes(x = temp, weight = count, fill = type)) + 
    geom_bar(position = "fill", width = 1) +
    facet_grid(sample ~ t_u, scale = "free") +
    coord_polar(theta = "y") + 
    xlab(NULL) + ylab(NULL) +
    theme(axis.text = element_blank(), 
    	axis.ticks = element_blank(),
    	panel.grid = element_blank()
    	)
ggsave("Rfam_pie.pdf", width = 3 * 2 + 0.35 * 5,height = 3 * length(config) + 0.35)
ggsave("Rfam_pie.png", width = 3 * 2 + 0.35 * 5,height = 3 * length(config) + 0.35)

