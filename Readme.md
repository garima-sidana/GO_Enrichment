# GO Enrichment

First, we found all human genes with a NRF1 binding motif (`GCGC..GCGC`) in their promoter regions then run GO enrichment to see what biological functions these genes share

## Steps I followed

| Step | Tool | Input → Output | Result |
|------|------|---------------|--------|
| 1 | Python | `human_gene_annotation.tsv.gz` → `tss_sites.bed` | 254,070 TSS sites |
| 2 | bedtools slop | `tss_sites.bed` → `promoter_windows.bed` | 254,033 promoter windows (500bp upstream) |
| 3 | bedtools getfasta | `promoter_windows.bed` + `hg38.fa` → `promoter_seqs.fa` | DNA sequences for all promoters |
| 4 | dreg | `promoter_seqs.fa` → `nrf1_hits.dreg` | 291,863 motif hit lines |
| 5 | Python | `nrf1_hits.dreg` → `nrf1_dreg_hits.bed` | 43,170 hit windows in genomic coords |
| 6 | bedtools intersect | `promoter_windows.bed` + `nrf1_dreg_hits.bed` → `nrf1_genes_intersected.bed` | 27,360 promoter windows with NRF1 hits |
| 7 | cut + sort | `nrf1_genes_intersected.bed` → `genes_with_nrf1.txt` | **4,557 unique genes** |
| 8 | clusterProfiler (R) | `genes_with_nrf1.txt` → `GO_results.csv` + dotplot | **161 enriched GO terms** |

## Results

![GO Enrichment Dotplot](nrf1_go_dotplot.png)

Here, each dot's size = number of genes, color = adjusted p-value (red = most significant)

## Problems I faced

- `bedtools` wouldn't install on Windows Anaconda so I had to switch to WSL where it works simply as a Linux tool
- `hg38.chrom.sizes` uses `chrM` but Ensembl annotation uses `chrMT` so fixed this by excluding MT chromosome entries before running `bedtools slop`
- `org.Hs.eg.db` and `clusterProfiler` installed in two different R environments (RStudio on Windows and R in WSL). This took me the most time.
- Then the generated PDF dotplot was corrupted so I generated it as PNG directly from RStudio