
pc_matrix <- load('ukb_data.Rdata')

##kmeans
set.seed(123)
km <- kmeans(pc_matrix, centers=3)

##mclust
library(mclust)
mc <- Mclust(pc_matrix)


##谱聚类
library(kernlab)
spc <- specc(pc_matrix, centers=3)


##ConsensusCluster
library(ConsensusClusterPlus)
cc_res <- ConsensusClusterPlus(
  d = t(pc_matrix),
  maxK = 6,
  reps = 100,
  pItem = 0.8,
  clusterAlg = "hc",
  distance = "euclidean",
  seed = 1234,
  plot = "pdf"
)

##leiden
library(Seurat)
sce <- load('ukbiobank_analysed_data.Rdata')
sce <- RunPCA(sce)
Dims <- 15
Resolution <- 0.2
sce <- FindNeighbors(object = sce, dims = 1:Dims)
sce <- FindClusters(object = sce, resolution = Resolution, algorithm = 4)
sce <- RunTSNE(sce, dims=1:Dims, reduction="pca")


##
cluster_list <- list(
  KMeans = km$cluster,
  Mclust = mc$classification,
  Spectral = as.vector(spc),
  Consensus = consensus_clusters,
  Leiden = as.vector(leiden_clusters)
)

library(cluster)  # silhouette
library(fpc)      # calinhara
library(clValid)  # dunn

d <- dist(pc_matrix)

results_df <- data.frame(
  Method = character(),
  Silhouette = numeric(),
  CH = numeric(),
  Dunn = numeric(),
  stringsAsFactors = FALSE
)
cluster_list$Leiden <- as.numeric(cluster_list$Leiden)
for (name in names(cluster_list)) {
  clus <- cluster_list[[name]]
  
  # Silhouette
  sil <- silhouette(clus, d)
  sil_mean <- mean(sil[, 3])
  
  # Calinski-Harabasz
  ch <- calinhara(pc_matrix, clus)
  
  # Dunn
  dunn_idx <- dunn(d, clus)
  
  results_df <- rbind(
    results_df,
    data.frame(
      Method = name,
      Silhouette = sil_mean,
      CH = ch,
      Dunn = dunn_idx
    )
  )
}

library(mclust)

ari_vec <- sapply(cluster_list, function(x) {
  adjustedRandIndex(x, cluster_list$Leiden)
})

print(results_df)
library(tidyr)
results_long <- pivot_longer(
  results_df,
  cols = c("Silhouette", "CH", "Dunn"),
  names_to = "Metric",
  values_to = "Value"
)

ggplot(results_long, aes(x=Method, y=Value, fill=Method)) +
  geom_bar(stat="identity") +
  theme_minimal(base_size=14) +
  facet_wrap(~ Metric, scales="free_y") +
  labs(
    title="Clustering Evaluation Metrics by Method",
    y="Value",
    x="Method"
  ) +
  scale_fill_brewer(palette="Set2") +
  theme(axis.text.x = element_text(angle=45, hjust=1))
ggsave('Silhouette_CH_Dunn.pdf',width = 7,height = 7)

