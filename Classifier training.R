
remotes::install_github("pcahan1/singleCellNet")
library(singleCellNet)
library(SingleCellExperiment)
sce <- sce[,!(sce$RNA_snn_res.0.2==6)]

cell_meta <- sce@meta.data
cell_types <- cell_meta$RNA_snn_res.0.2

set.seed(123)

cell_types <- sce$RNA_snn_res.0.15
unique_types <- unique(cell_types)


set.seed(123) 
table(sce$RNA_snn_res.0.15)
train_idx <- unlist(lapply(unique_types, function(type){
  cells_of_type <- which(cell_types == type)
  sample(cells_of_type, min(100, length(cells_of_type)))
}))


train_data <- sce[, train_idx]
exprs_mat <- sce@assays$RNA$data
exprs_mat <- as.data.frame(exprs_mat)
exprs_mat <- exprs_mat[,colnames(sce)]
colnames(exprs_mat) == colnames(sce)
train_exp <- exprs_mat[, train_idx]
test_data <- sce[, -train_idx]
test_exp <- exprs_mat[, -train_idx]

meta_data <- data.frame(
  cell_id = colnames(train_data),
  cluster = train_data$RNA_snn_res.0.15,
  row.names = colnames(train_data)
)
meta_data <- meta_data[colnames(train_exp),]
rownames(meta_data) == colnames(train_exp)
table(rownames(meta_data) == colnames(train_exp))


gene_names <- rownames(train_exp)
problem_chars <- grepl("[^[:alnum:].]", gene_names)
if(any(problem_chars)){
  warning( which(problem_chars))
  rownames(train_exp) <- make.names(gene_names, unique=TRUE)
}

original_genes <- rownames(train_exp)


clean_genes <- gsub("[^[:alnum:]]", ".", original_genes)  
clean_genes <- make.names(clean_genes, unique = TRUE)    


changed_genes <- original_genes != clean_genes

print(cbind(Original=original_genes[changed_genes], New=clean_genes[changed_genes])[1:10,])


rownames(train_exp) <- clean_genes

if(!is.matrix(train_exp) || !is.numeric(train_exp[1,1])){
  train_exp <- as.matrix(train_exp)
  mode(train_exp) <- "numeric"
}


if(!is.factor(meta_data$cluster)){
  meta_data$cluster <- as.factor(meta_data$cluster)
}
str(meta_data)


classifier <- scn_train(
  stTrain = meta_data,
  expTrain = train_exp,
  dLevel = "cluster",
  nTopGenes = 50,
  nTopGenePairs = 100,
  nTrees = 1000
)


rownames(test_exp) <- clean_genes
# 4. 预测测试集
if(!is.matrix(test_exp) || !is.numeric(test_exp[1,1])){
  test_exp <- as.matrix(test_exp)
  mode(test_exp) <- "numeric"
}

stTest <- data.frame(
  cell_id = colnames(test_data),
  cluster = test_data$RNA_snn_res.0.2,
  row.names = colnames(test_data)
)
classRes_val_all = scn_predict(cnProc=classifier[['cnProc']], expDat=test_exp, nrand = 50)
tm_heldoutassessment = assess_comm(ct_scores = classRes_val_all, stTrain = meta_data, stQuery = stTest, dLevelSID = "cell_id", classTrain = "cluster", classQuery = "cluster", nRand = 50)

plot_PRs(tm_heldoutassessment)
plot_metrics(tm_heldoutassessment)
#Create a name vector label used later in classification heatmap where the values are cell types/ clusters and names are the sample names

nrand = 50
sla = as.vector(stTest$cluster)
names(sla) = as.vector(stTest$cell_id)
slaRand = rep("rand", nrand) 
names(slaRand) = paste("rand_", 1:nrand, sep='')
sla = append(sla, slaRand) #include in the random cells profile created

sc_hmClass(classMat = classRes_val_all,grps = sla, max=300, isBig=TRUE)
plot_attr(classRes=classRes_val_all, sampTab=stTest, nrand=nrand, dLevel="cluster", sid="cell_id")

gpTab = compareGenePairs(query_exp = test_exp, training_exp = train_exp, training_st = meta_data, classCol = "cluster", sampleCol = "cell_id", RF_classifier = classifier$cnProc$classifier, numPairs = 1000, trainingOnly= TRUE)

train = findAvgLabel(gpTab = gpTab, stTrain = meta_data, dLevel = "cluster")

hm_gpa_sel(gpTab, genes = classifier$cnProc$xpairs, grps = train, maxPerGrp = 50,limits = c(0:2))

colnames(gpTab)
heatmap(gpTab)

correct_order <- c("3_Avg", "1_Avg", "2_Avg", "4_Avg", "5_Avg")
gpTab_ordered <- gpTab[, correct_order]
heatmap(gpTab_ordered,Colv = NULL)


pdf("heatmap_genepaires.pdf", width = 8, height = 8)
heatmap(gpTab_ordered, Rowv = TRUE, Colv = NA)
dev.off()
