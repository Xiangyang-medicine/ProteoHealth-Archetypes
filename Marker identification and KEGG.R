library(limma)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(ggplot2)
library(ggrepel)


out_dir <- "train_Wilcox_DiffExp"
if(!dir.exists(out_dir)) dir.create(out_dir)

bd_zscore <- t(scale(t(bd_train)))
bd_zscore <- as.matrix(t(ac))
bd_zscore[1:4,1:4]
table(sce$RNA_snn_res.0.15)
cluster <- sce@meta.data

group_labels <- factor(paste0("C", cluster$RNA_snn_res.0.15))

for (grp in levels(group_labels)) {
  cat("Processing group:", grp, "\n")
  
  group_idx <- which(group_labels == grp)
  other_idx <- which(group_labels != grp)
  

  res_list <- lapply(1:nrow(bd_zscore), function(i) {
    x1 <- as.numeric(bd_zscore[i, group_idx])
    x2 <- as.numeric(bd_zscore[i, other_idx])
    if (all(is.na(x1)) | all(is.na(x2))) {
      pval <- NA
      mean1 <- NA
      mean2 <- NA
    } else {
      pval <- tryCatch(wilcox.test(x1, x2)$p.value, error=function(e) NA)
      mean1 <- mean(x1, na.rm=TRUE)
      mean2 <- mean(x2, na.rm=TRUE)
    }
    data.frame(
      Protein=rownames(bd_zscore)[i],
      Mean_Group=mean1,
      Mean_Others=mean2,
      logFC=mean1 - mean2,
      pvalue=pval
    )
  })
  
  res_df <- do.call(rbind, res_list)
  res_df$FDR <- p.adjust(res_df$pvalue, method="BH")
  

  volcano_df <- res_df %>%
    mutate(
      group = case_when(
        pvalue < 0.05 & logFC > 0.1 ~ "upper",
        pvalue < 0.05 & logFC < -0.1 ~ "low",
        TRUE ~ "no"
      ),
      name_up = ifelse(group=="upper", Protein, " "),
      name_low = ifelse(group=="low", Protein, " ")
    )
  

  csv_path <- file.path(out_dir, paste0("Wilcox_DiffExp_Group", grp, "_vs_Others.csv"))
  write.csv(volcano_df, csv_path, row.names=FALSE)
  

  p <- ggplot(volcano_df, aes(x=logFC, y=-log10(pvalue))) +
    geom_vline(xintercept=c(-0.1,0.1), linetype="dashed", color="grey50") +
    geom_hline(yintercept=-log10(0.05), linetype="dashed", alpha=0.5) +
    geom_point(aes(color=group), size=2.5, alpha=0.8) +
    scale_color_manual(
      values=c(upper="#A33D2E", no="gray70", low="#4682B4"),
      breaks=c("upper","no","low")
    )  +
    labs(
      title=paste0("Group ", grp, " vs Others"),
      x="Mean Difference (logFC)",
      y="-log10(pvalue)",
      color="Type"
    ) +
    theme(
      panel.border = element_blank(),
      axis.line = element_line(color="black", linewidth=0.5),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      plot.background = element_blank(),
      axis.title = element_text(face="bold", color="black", size=10),
      axis.text = element_text(color="black", size=9, face="bold"),
      legend = element_blank()
    )
  
  
  pdf_path <- file.path(out_dir, paste0("Wilcox_Volcano_Group", grp, "_vs_Others.pdf"))
  ggsave(pdf_path, plot=p, width=7, height=6)
  
  cat("Finished group:", grp, "\n\n")
}

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

kegg_dir <- "KEGG_Enrichment"
if(!dir.exists(kegg_dir)) dir.create(kegg_dir)


group_labels <- factor(paste0("C", cluster$RNA_snn_res.0.15))


for (grp in levels(group_labels)) {
  cat("Processing KEGG for group:", grp, "\n")
  
  # 读取每组差异分析结果
  csv_path <- file.path("train_Wilcox_DiffExp", paste0("Wilcox_DiffExp_Group", grp, "_vs_Others.csv"))
  diff_data <- read.csv(csv_path)
  

  sig_genes <- diff_data %>% filter(pvalue < 0.05) %>% pull(Protein)
  

  sig_entrez <- bitr(sig_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")$ENTREZID
  

  enrich_result <- enrichKEGG(gene = sig_entrez, 
                              organism = "hsa", 
                              pvalueCutoff = 0.05)
  

  enrich_result <- setReadable(enrich_result, 
                               OrgDb = org.Hs.eg.db, 
                               keyType = "ENTREZID")
  

  write.csv(as.data.frame(enrich_result), 
            file.path(kegg_dir, paste0("KEGG_All_Group", grp, ".csv")), 
            row.names = FALSE)
  

  if(nrow(as.data.frame(enrich_result)) > 0){
    pdf_file <- file.path(kegg_dir, paste0("KEGG_Dotplot_Group", grp, ".pdf"))
    pdf(pdf_file, width = 8, height = 6)
    print(dotplot(enrich_result, 
                  showCategory = 15, 
                  title = paste0("KEGG Enrichment - Group ", grp)))
    dev.off()
  } else {
    cat("No significant KEGG pathways found for group:", grp, "\n")
  }
  
  cat("Finished KEGG for group:", grp, "\n\n")
}
