#create project folder 
mkdir pathway_enrichment_project
cd pathway_enrichment_project

#subfolders
mkdir data scripts results plots

#R running 
#set paths 
data_dir <- "/home/pandu/anusree/pathway_enrichment_project/data"
results_dir <- "/home/pandu/anusree/pathway_enrichment_project/results"
plots_dir <- "/home/pandu/anusree/pathway_enrichment_project/plots"
#load libraries 
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)
library(ggplot2)
#read significant genes 
sig_genes <- read.csv(
  paste0(data_dir, "/significant_genes.csv")
)
#if your DEG result is in ensembl id’s 
#clean ensembl id ‘s 
sig_genes$clean_id <- sub(
  "\\..*",
  "",
  sig_genes[["Ensembl.gene.ID"]]
)
#Convert to ENTREZ IDs
gene_mapping <- bitr(
  sig_genes$clean_id,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
#GO ENRICHMENT 
ego <- enrichGO(
  gene          = gene_mapping$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)
#SAVE GO RESULTS 
write.csv(
  as.data.frame(ego),
  paste0(results_dir, "/GO_enrichment_results.csv"),
  row.names = FALSE
)
#KEGG ENRICHMENT 
ekegg <- enrichKEGG(
  gene         = gene_mapping$ENTREZID,
  organism     = "hsa",
  pvalueCutoff = 0.05
)
#SAVE KEGG RESULTS 
write.csv(
  as.data.frame(ekegg),
  paste0(results_dir, "/KEGG_enrichment_results.csv"),
  row.names = FALSE
)
#SAVE GO PLOT 
png(
  paste0(plots_dir, "/GO_dotplot.png"),
  width = 1200,
  height = 1000,
  res = 150
)

dotplot(ego, showCategory = 15)

dev.off()

#Save KEGG Dotplot
png(
  paste0(plots_dir, "/KEGG_dotplot.png"),
  width = 1200,
  height = 1000,
  res = 150
)
dotplot(ekegg, showCategory = 15)
dev.off()

#Save GO Barplot
png(
  paste0(plots_dir, "/GO_barplot.png"),
  width = 1200,
  height = 1000,
  res = 150
)

barplot(ego, showCategory = 15)

dev.off()
#Save Enrichment Map
png(
  paste0(plots_dir, "/GO_emapplot.png"),
  width = 1400,
  height = 1200,
  res = 150
)

emapplot(pairwise_termsim(ego))

dev.off()

