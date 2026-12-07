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


# ---- (III) pseudotimeDE ---------




