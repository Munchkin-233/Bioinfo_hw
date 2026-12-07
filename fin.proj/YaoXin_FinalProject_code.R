## Final Project ###
## Yao Xin ###



#  (I) prepare packages and dirs ------

## ---- Packages ----

# Load basic
library(matrixStats)    # rowVars / rowMeans for gene filtering
library(gtsummary)      # Table 1 
library(ggrepel)        # non-overlapping plot labels
library(RColorBrewer)   # colour palettes (used by plotC1C2Heatmap)
library(ggplot2)
library(knitr)

# biobase ?  library(Biobase)  
# scRNAseq 
library(scRNAseq); library(SingleCellExperiment); library(scuttle); library(scran)
library(slingshot)
library(scater)

##  -----data --------
#sce <- LaMannoBrainData("mouse-embryo")
sce                # class: SingleCellExperiment; dim: 24377 1907 
names(colData(sce))            # "Cell_ID","Cell_type","Timepoint","Total_Molecules"
head(colData(sce))


## ------seed, dir------
set.seed(20261026)
out_root <- file.path("outputs")                       # relative to the project folder (fin.proj/)
dir.create(out_root,recursive=TRUE,showWarnings=FALSE)
out_traj <- file.path(out_root,"01_trajectory")        # Slingshot + pseudotime checks
out_ts   <- file.path(out_root,"02_tradeseq")          # tradeSeq fits and tests
out_ptde <- file.path(out_root,"03_pseudotimeDE")      # PseudotimeDE results
for (d in c(out_traj,out_ts,out_ptde)) dir.create(d,recursive=TRUE,showWarnings=FALSE)

# -----(II) data prep, QC, slingshot---------
## ---- 1. Inspect group sizes ----
table(sce$Cell_type)
table(sce$Cell_type, sce$Timepoint)       # cell types by embryonic day

## ---- 2. Subset to the DA lineage ----
da_types <- c("mNProg", "mNbM", "mNbDA", "mDA0", "mDA1", "mDA2")
sce_da <- sce[, sce$Cell_type %in% da_types]
sce_da$Cell_type <- factor(sce_da$Cell_type, levels = da_types)  # keep lineage order in plots
table(sce_da$Cell_type)
table(sce_da$Cell_type, sce_da$Timepoint)      # later used to check pseudotime against real time

## ---- 3. Light QC   ----
summary(sce_da$Total_Molecules)
sce_da <- sce_da[rowSums(counts(sce_da) > 0) >= 10, ]   # genes detected in >= 10 cells
dim(sce_da)

## ---- 4. Normalize, HVGs, PCA (based on lab code) ----
colnames(sce_da) <- sce_da$Cell_ID    
mat <- Matrix::Matrix(as.matrix(SummarizedExperiment::assay(sce_da,"counts")),sparse=TRUE)
seu <- Seurat::CreateSeuratObject(counts=mat,min.cells=0,min.features=0,
                                  project="LaManno_mDA")
seu$Cell_type <- as.character(sce_da$Cell_type)
seu$Timepoint <- as.character(sce_da$Timepoint)
seu <- Seurat::NormalizeData(seu,verbose=FALSE)
seu <- Seurat::FindVariableFeatures(seu,nfeatures=min(2000L,nrow(seu)),verbose=FALSE)
seu <- Seurat::ScaleData(seu,features=Seurat::VariableFeatures(seu),verbose=FALSE)
seu <- Seurat::RunPCA(seu,npcs=20,verbose=FALSE,seed.use=20261021)
Seurat::ElbowPlot(seu,ndims=20)        # check that ~10 PCs capture the structure
seu

## ---- 5. Root: set from biology (La Manno Fig. 5), then check with markers ----
rd <- Seurat::Embeddings(seu,"pca")[,1:10,drop=FALSE]   # 10 PCs; class demo used 2, real data needs more
cl <- as.character(seu$Cell_type)
root_cluster <- "mNProg"           # DA (dopaminergic) progenitors

root_markers <- intersect(c("Sox2","Hes5","Neurog2"),rownames(seu))  # progenitor markers
expr <- Seurat::FetchData(seu,vars=root_markers)
cluster_score <- tapply(rowMeans(expr),cl,mean)
round(sort(cluster_score,decreasing=TRUE),3)        # mNProg   mNbM   mDA0  mNbDA   mDA2   mDA1   

## ---- 6. Fit Slingshot ----
out_traj <- file.path(out_root,"01_trajectory")       
dir.create(out_traj,recursive=TRUE,showWarnings=FALSE)

traj <- slingshot::slingshot(rd,clusterLabels=cl,start.clus=root_cluster,
                             end.clus = c("mDA1","mDA2")) # ask for 2 lineage:...mDA1; ...mDA2
print(slingshot::slingLineages(traj))             
pt <- slingshot::slingPseudotime(traj)
weights <- slingshot::slingCurveWeights(traj)
colSums(!is.na(pt))                 # valid cells on each lineage

pdf(file.path(out_traj,"01_slingshot_pca_curves.pdf"),width=8,height=6)
cols <- grDevices::rainbow(length(unique(cl)))
plot(rd[,1:2],col=cols[as.integer(factor(cl))],pch=16,cex=0.55,
     xlab="PC1",ylab="PC2",main="La Manno mouse DA lineage: Slingshot (PCA space)")
lines(slingshot::SlingshotDataSet(traj),lwd=1,col="black")
legend("topright",legend=sort(unique(cl)),col=cols,pch=16,cex=0.65,bty="n")
dev.off()


### validate -----
#order in the paper - 
lineage_order <- c("mNProg","mNbM","mNbDA","mDA0","mDA1","mDA2")


## ---- 7. Validate pseudotime against real embryonic day ----
# if Slingshot ordered the cells correctly, pseudotime should rise with real age.

### 7a. Collapse each cell's lineage-specific pseudotimes into one number------
# take a weighted average of the lineage pseudotimes, weighting by how strongly
p  <- slingshot::slingPseudotime(traj,na=FALSE)    # cells x lineages pseudotime (off-lineage cells get a value, weight ~0)
w  <- slingshot::slingCurveWeights(traj)           # assignment weights
ws <- rowSums(w)                                   # total weight per cell
pt_avg <- ifelse(ws>0,rowSums(p*w)/ws,NA_real_)    # weighted mean over lineages; NA if on no lineage
summary(pt_avg)                                  

### 7b. true age labels----
day <- as.numeric(sub("E","",seu$Timepoint))       # "E11.5" -> 11.5
table(day,useNA="ifany")                           #   no NAs, six ages

### 7c. Rank correlation between pseudotime and real age---
rho <- stats::cor(pt_avg,day,method="spearman",use="complete.obs") #spearman corr
ct  <- stats::cor.test(pt_avg,day,method="spearman",exact=FALSE)  # exact=FALSE: ties present
rho    # rho>0; later pseudotime ~ older days
ct$p.value # ***

### ---- 7d plots checking ----
lineage_order <- c("mNProg","mNbM","mNbDA","mDA0","mDA1","mDA2")
# one row per cell
plot_df <- data.frame(
  pt_avg    = pt_avg,
  cell_type = factor(cl,levels=lineage_order),   # x-axis order = expected lineage ("truth")
  timepoint = factor(seu$Timepoint)              # E11.5 ... E18.5
)

# left: pseudotime should be ordered like the known cell type lineage
p_type <- ggplot(plot_df,aes(x=cell_type,y=pt_avg)) +
  geom_boxplot(fill="lightblue2",outlier.size=0.6) +
  labs(title="Pseudotime by cell type",x=NULL,
       y="Slingshot pseudotime (weighted average)") +
  theme_bw(base_size=12) +
  theme(axis.text.x=element_text(angle=45,hjust=1))
print(p_type)
ggsave(file.path(out_traj,"02a_pseudotime_by_celltype.png"),p_type,width=6,height=5,dpi=300)

# right: pseudotime rises by embryonic day
ct$p.value
p_time <- ggplot(plot_df,aes(x=timepoint,y=pt_avg)) +
  geom_boxplot(fill="lightblue2",outlier.size=0.6) +
  labs(title="Pseudotime vs real time",
       subtitle=sprintf("Spearman rho = %.2f, p %s", rho, 
                    format.pval(ct$p.value, digits = 2, eps = 1e-16)),
       x="Embryonic day",y="Slingshot pseudotime (weighted average)") +
  theme_bw(base_size=12)
print(p_time)
ggsave(file.path(out_traj,"02b_pseudotime_by_day.png"),p_time,width=6,height=5,dpi=300)


### 7e. Composition check: which cell types are present at each age?----
# Helps explain the right panel: if late embryos still contain many mNProg
# cells, their pseudotime spread will be wide even if the ordering is correct.
round(prop.table(table(cl,seu$Timepoint),margin=2),2)  # column = age, values sum to 1

### 7f. Save per-cell results (for later) ------
# Each lineage keeps its own pseudotime column (NA = not on that lineage),
# plus the weighted average and real age
pt_df <- data.frame(cell=rownames(rd),cluster=cl,timepoint=seu$Timepoint,
                    pt_avg=pt_avg,pt,check.names=FALSE)
write.csv(pt_df,file.path(out_traj,"cell_lineage_pseudotime.csv"),row.names=FALSE)
write.csv(data.frame(cell=rownames(rd),weights,check.names=FALSE),
          file.path(out_traj,"cell_lineage_weights.csv"),row.names=FALSE)
saveRDS(list(seurat=seu,trajectory=traj,root_cluster=root_cluster,rho_time=rho),
        file.path(out_traj,"lamanno_trajectory.rds"))


# ---- (III) tradeseq ---------
# tradeSeq (Van den Berge et al. 2020): per gene, a negative binomial GAM
# (generalized additive model) with one smoother per Slingshot lineage,
#   log(mu_gi) = eta_g + sum_l s_gl(T_li) * Z_li + log(N_i)
# then Wald tests on contrasts of the spline coefficients (class lab Part 2).

## ---- 8. Inputs for tradeSeq ----  
# raw UMI counts from the Seurat object (same cells, same order as Slingshot)
counts_mat <- SeuratObject::LayerData(seu,assay="RNA",layer="counts")

# genes to fit: top 500 HVGs (highly variable genes) + La Manno Fig. 5B DA markers
da_markers <- c("Nr4a2","Th","Pbx1","Pitx3","Lmx1a","Ddc",
                "Slc6a3","Neurog2","Nhlh1","Igfbpl1")
setdiff(da_markers,rownames(counts_mat))          # any marker missing?  
ts_genes <- union(head(Seurat::VariableFeatures(seu),500),
                  intersect(da_markers,rownames(counts_mat)))
length(ts_genes)

# Slingshot output for every cell: reuse p and w from step 7a
# (p = slingPseudotime(traj, na=FALSE); w = lineage weights)
ts_pt <- p                                           
ts_w  <- w                                          
(identical(rownames(ts_pt),colnames(counts_mat)))  # same cell order
slingshot::slingLineages(traj)

## ---- 9. Choose number of knots ----
# pick k where the AIC (Akaike information criterion) curve levels off
run_evalK <- FALSE
if (run_evalK) {
  set.seed(20261021)
  tradeSeq::evaluateK(counts=counts_mat[ts_genes,],pseudotime=ts_pt,
                      cellWeights=ts_w,k=3:8,nGenes=100)
}  
# reading off the plot, picking k:
nknots <- 7                                     

## ---- 10. Fit the GAMs (cached) ----
gam_file <- file.path(out_ts,"tradeseq_fit.rds")
if (file.exists(gam_file)) {
  gam_fit <- readRDS(gam_file)
} else {
  set.seed(20261021)            # lineage assignment Z is sampled from the weights
  gam_fit <- tradeSeq::fitGAM(counts=counts_mat[ts_genes,],
                              pseudotime=ts_pt,cellWeights=ts_w,
                              nknots=nknots,verbose=FALSE)
  saveRDS(gam_fit,gam_file)
}
gam_fit
table(SummarizedExperiment::rowData(gam_fit)$tradeSeq$converged)  # converged

## ---- 11. Within a lineage: does expression change at all? ----
# associationTest: H0 = smoother is constant along pseudotime
# lineages=TRUE also reports a separate test for each lineage
assoc <- tradeSeq::associationTest(gam_fit,lineages=TRUE)
assoc$padj <- p.adjust(assoc$pvalue,method="fdr")
assoc <- assoc[order(-assoc$waldStat),]
write.csv(assoc,file.path(out_ts,"associationTest.csv"))
cat("associationTest genes with FDR < 0.05:",sum(assoc$padj<0.05,na.rm=TRUE),
    "of",nrow(assoc),"\n")
head(assoc[,c("waldStat","df","pvalue","padj","meanLogFC")],10)
assoc[intersect(da_markers,rownames(assoc)),c("waldStat","pvalue","padj")]  # markers should be significant

## ---- 12. Between lineages: do mDA1 and mDA2 end differently? ----
# diffEndTest: H0 = expression at end of lineage 1 = end of lineage 2
ends <- tradeSeq::diffEndTest(gam_fit)
ends$padj <- p.adjust(ends$pvalue,method="fdr")
ends <- ends[order(-ends$waldStat),]
write.csv(ends,file.path(out_ts,"diffEndTest.csv"))
cat("diffEndTest genes with FDR < 0.05:",sum(ends$padj<0.05,na.rm=TRUE),"\n")

head(ends[,c("waldStat","df","pvalue","padj","logFC1_2")],10)
# logFC1_2 > 0: higher at end of lineage 1;< 0: higher at end of lineage 2

### ---- 12a. Why no diffEnd genes? diagnostics ----
slingshot::slingLineages(traj)                          # which lineage ends in mDA1 vs mDA2?
table(cl, lineage1 = ts_w[,1] > 0.5)                    # cells mostly on lineage 1, by type
table(cl, lineage2 = ts_w[,2] > 0.5)                    # cells mostly on lineage 2, by type
table(cl)[c("mDA1","mDA2")]                             # how many cells at each end?

# do the mDA1 and mDA2 clusters differ at all? (simple cluster-level DE, no trajectory)
seu_end <- subset(seu, subset = Cell_type %in% c("mDA1","mDA2"))
Seurat::Idents(seu_end) <- "Cell_type"
end_markers <- Seurat::FindMarkers(seu_end, ident.1 = "mDA1", ident.2 = "mDA2",
                                   logfc.threshold = 0.25, verbose = FALSE)
sum(end_markers$p_val_adj < 0.05)
head(end_markers, 10)

# patternTest compares the WHOLE curves, not just the endpoints: more power
pat <- tradeSeq::patternTest(gam_fit)
pat$padj <- p.adjust(pat$pvalue, method = "fdr")
pat <- pat[order(-pat$waldStat), ]
write.csv(pat, file.path(out_ts, "patternTest.csv"))
sum(pat$padj < 0.05, na.rm = TRUE)

# look at the top candidates
tradeSeq::plotSmoothers(gam_fit, counts_mat[ts_genes,], gene = "Pcp4")
tradeSeq::plotSmoothers(gam_fit, counts_mat[ts_genes,], gene = "Pax6")

### ---- 12b . Aldh1a1 -----
ends["Aldh1a1",c("waldStat","pvalue","padj","logFC1_2")]   #  logFC1_2 < 0
which(rownames(ends)=="Aldh1a1")                        # its rank among all genes
pat["Aldh1a1",c("waldStat","pvalue","padj")]            # is it one of the 11 patternTest genes?
tradeSeq::plotSmoothers(gam_fit,counts_mat[ts_genes,],gene="Aldh1a1")


### ---- 12c. Check: hard-assign terminal clusters to their own lineage ----
table(cl,lineage2=ts_w[,2]>0.5)[c("mDA1","mDA2"),] 
table(cl,lineage1=ts_w[,1]>0.5)[c("mDA1","mDA2"),]
# Slingshot puts most mDA1 AND mDA2 cells on BOTH lineages (weights not exclusive),
# so the two endpoints overlap.
# Here mDA1 cells get weight only on Lineage1 and mDA2 cells only on Lineage2
ts_w_hard <- ts_w
ts_w_hard[cl=="mDA1",2] <- 0
ts_w_hard[cl=="mDA2",1] <- 0
table(cl,lineage1=ts_w_hard[,1]>0.5)[c("mDA1","mDA2"),]   # now exclusive
table(cl,lineage2=ts_w_hard[,2]>0.5)[c("mDA1","mDA2"),]

gam_file_hard <- file.path(out_ts,"tradeseq_fit_hardEnds.rds")
if (file.exists(gam_file_hard)) {
  gam_hard <- readRDS(gam_file_hard)
} else {
  set.seed(20261021)
  gam_hard <- tradeSeq::fitGAM(counts=counts_mat[ts_genes,],
                               pseudotime=ts_pt,cellWeights=ts_w_hard,
                               nknots=nknots,verbose=FALSE)
  saveRDS(gam_hard,gam_file_hard)
}

ends_hard <- tradeSeq::diffEndTest(gam_hard)
ends_hard$padj <- p.adjust(ends_hard$pvalue,method="fdr")
ends_hard <- ends_hard[order(-ends_hard$waldStat),]
write.csv(ends_hard,file.path(out_ts,"diffEndTest_hardEnds.csv"))
sum(ends_hard$padj<0.05,na.rm=TRUE)
ends_hard["Aldh1a1",c("waldStat","pvalue","padj","logFC1_2")]   # expect logFC1_2 < 0
which(rownames(ends_hard)=="Aldh1a1")
tradeSeq::plotSmoothers(gam_hard,counts_mat[ts_genes,],gene="Aldh1a1")

#tradeSeq's endpoint test is limited by (1) the two lineages sharing most of their terminal cells and (2) only about 25 cells per endpoint. Separating the endpoints recovers the right gene at the top of the ranking, but this sample size doesn't give enough power for FDR-controlled calls. tradeSeq's p-values are best used to rank genes 

# ---- (IV) pseudotimeDE ---------




