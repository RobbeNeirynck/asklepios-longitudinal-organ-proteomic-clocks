library(tidyverse)
library(fgsea)
library(msigdbr)

set.seed(201)

data <- read_csv("../Data/Supplementary_Data_1_S1.csv", show_col_types = FALSE)

stats <- data %>%
  rename(gene = "Gene symbol") %>%
  mutate(gene = coalesce(gene, "None")) %>%
  group_by(gene) %>%
  slice_max(abs(age_t_statistic), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(age_t_statistic)) %>%
  select(gene, age_t_statistic) %>%
  deframe()

c5 <- msigdbr(species = "Homo sapiens", collection = "C5")
c2 <- msigdbr(species = "Homo sapiens", collection = "C2")

pathways <- list(
  GO_BP = c5 %>% filter(gs_subcollection == "GO:BP") %>% split(x = .$gene_symbol, f = .$gs_name),
  GO_CC = c5 %>% filter(gs_subcollection == "GO:CC") %>% split(x = .$gene_symbol, f = .$gs_name),
  GO_MF = c5 %>% filter(gs_subcollection == "GO:MF") %>% split(x = .$gene_symbol, f = .$gs_name),
  KEGG = c2 %>% filter(gs_subcollection %in% c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS")) %>%
    split(x = .$gene_symbol, f = .$gs_name)
)

results <- imap_dfr(pathways, function(pw, collection) {
  res <- fgsea(pathways = pw, stats = stats, minSize = 15, maxSize = 500,
               nPermSimple = 10000, nproc = 4)
  main <- collapsePathways(res, pw, stats)$mainPathways
  as_tibble(res) %>%
    mutate(database = collection, retained = pathway %in% main,
           leadingEdge = map_chr(leadingEdge, paste, collapse = ";"))
})

dir.create("../Results/Pathway_Enrichment", recursive = TRUE, showWarnings = FALSE)
write_csv(results, "../Results/Pathway_Enrichment/all_results.csv")
write_csv(filter(results, retained), "../Results/Pathway_Enrichment/collapsed_results.csv")
write_csv(filter(results, retained, padj < 0.05) %>% arrange(padj),
          "../Results/Pathway_Enrichment/significant_collapsed_results.csv")
