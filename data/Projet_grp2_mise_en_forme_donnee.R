library(ggplot2)
library(dplyr)


#### GOA_huma.gas ####
# csv = gaf sans les première lignes
GAF = read.csv("HUMAN-uniprot.gaf/HUMAN-uniprot.csv",h=F, sep = "\t")

#verifications
unique(GAF$V9)
unique(GAF$V12)
# filtre
GAF = GAF %>%
  filter(V1 == "UniProtKB" & V9 == "P")%>%
  select(V2, V3, V5, V6,V7, V8, V14, V15)

colnames(GAF) = c("DB_ID","Generic_name","GO_ID","Ref","ECO","ECO_info","Date","Name_DB")
# visualisation 
ECO_proportions <- GAF %>%
  count(ECO, name = "n") %>%
  mutate(proportion = n / sum(n),
         percentage = proportion * 100) %>%
  arrange(desc(n))

ggplot(ECO_proportions, aes(x = reorder(ECO, percentage),
                            y = percentage)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "Evidence Code",
    y = "Proportion (%)",
    title = "Distribution des Evidence code (ECO) dans le GAF"
  ) +
  theme_minimal()

#### UniproToAllPathways ####

UNI_2_allpath = read.table("UniProt2Reactome_All_Levels.txt", h = F, sep ="\t", comment.char = "", fill = T, quote = "")

UNI_2_allpath = UNI_2_allpath%>%
  filter(V6 == "Homo sapiens")%>%
  select(V1,V2,V4,V5)

colnames(UNI_2_allpath) = c("gen_ID","Reactome_ID","Function","ECO")

# visualisation 
ECO_proportions <- UNI_2_allpath %>%
  count(ECO, name = "n") %>%
  mutate(proportion = n / sum(n),
         percentage = proportion * 100) %>%
  arrange(desc(n))

ggplot(ECO_proportions, aes(x = reorder(ECO, percentage),
                            y = percentage)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "Evidence Code",
    y = "Proportion (%)",
    title = "Distribution des Evidence code (ECO) dans le UniToAllPathways"
  ) +
  theme_minimal()

####  gene_association.reactome ####
gene_reactome = read.csv("gene_association.reactome/gene_association.reactome.csv", h=F, sep = "\t")

gene_reactome = gene_reactome%>%
  filter(V13 == "taxon:9606" & V9 =="P")%>%
  select(V2,V3,V5,V6, V7,V14)

gene_reactome$V3 = gsub("_HUMAN","",gene_reactome$V3)
colnames(gene_reactome) = c("Uniprot_ID","Uniprot_name","GO_ID","Ref","ECO","Date")

# visualisation 
ECO_proportions <- gene_reactome %>%
  count(ECO, name = "n") %>%
  mutate(proportion = n / sum(n),
         percentage = proportion * 100) %>%
  arrange(desc(n))

ggplot(ECO_proportions, aes(x = reorder(ECO, percentage),
                            y = percentage)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "Evidence Code",
    y = "Proportion (%)",
    title = "Distribution des Evidence code (ECO) dans le Gene_to_Reactome"
  ) +
  theme_minimal()

#### Merge GAF gene-to-reactome ####
#combien de GO_ID ont le meme ECO dans les deux tableaux, utile ?
comparison <- GAF %>%
  inner_join(gene_reactome, by = "GO_ID",
             suffix = c("_GAF", "_Reactome"))

comparison <- comparison %>%
  mutate(ECO_match = ECO_GAF == ECO_Reactome)

table(comparison$ECO_match)
