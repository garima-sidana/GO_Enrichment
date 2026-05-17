library(clusterProfiler)
library(org.Hs.eg.db)

#step1: loading gene list
nrf1_target_genes <- read.table(
    "genes_with_nrf1.txt",
    sep             = "\t",
    header          = FALSE,
    stringsAsFactors = FALSE
)$V1

cat("Genes loaded:", length(nrf1_target_genes), "\n")

#step2: go enrichment
go_enrichment_result <- enrichGO(
    gene          = nrf1_target_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.01,
    readable      = TRUE   
)

cat("Enriched GO terms found:", nrow(as.data.frame(go_enrichment_result)), "\n")

#saving results in csv format
write.csv(
    as.data.frame(go_enrichment_result),
    file      = "GO_results.csv",
    row.names = FALSE
)

#dot plot visualization
pdf("nrf1_go_dotplot.pdf", width = 10, height = 9)
dotplot(
    go_enrichment_result,
    showCategory = 20,   # display the top 20 enriched terms
    font.size    = 7,
    title        = "GO Biological Process – NRF1 target genes (hg38 promoters)"
)
dev.off()

cat("Results saved: GO_results.csv  ,  nrf1_go_dotplot.pdf\n")
