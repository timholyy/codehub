using(clusterProfiler,gson,org.Hs.eg.db,org.Mm.eg.db)
kk <- clusterProfiler::gson_KEGG("hsa", KEGG_Type = "KEGG", keyType = "kegg")
    gson::write.gson(file ="hsa_KEGG.gson")
clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "BP") %>%
    gson::write.gson(file ="hsa_GOBP.gson")
clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "MF") %>%
    gson::write.gson(file ="hsa_GOMFgson")
clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "CC") %>%
    gson::write.gson(file ="hsa_GOCC.gson")

clusterProfiler::gson_KEGG("mmu", KEGG_Type = "KEGG", keyType = "kegg") %>% 
    gson::write.gson(file ="mmu_KEGG.gson")
clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "BP") %>%
    gson::write.gson(file ="mmu_GOBP.gson")
clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "MF") %>%
    gson::write.gson(file ="mmu_GOMFgson")
clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "CC") %>%
    gson::write.gson(file ="mmu_GOCC.gson")