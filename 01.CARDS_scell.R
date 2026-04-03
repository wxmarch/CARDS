# Remove non-immune cells and rerun the clustering workflow.

library(Seurat)
library(dplyr)
library(ggplot2)
library(harmony)

obj = "01.obj.Rdata"
load(obj)

print('load obj sucess -------------')
table(sce.all$seurat_clusters)

DimPlot(sce.all, reduction = 'umap')

non.immune.cluster = c(12,13,16,18,20,23,29)

sce.immune <- subset(sce.all, idents = non.immune.cluster, invert = TRUE)
table(sce.immune$seurat_clusters)
sce.immune

# Step 1: Reprocess the immune-cell subset after removing non-immune cells.
print('re-normalization begain ---------------')
sce.immune <- NormalizeData(sce.immune) %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)

# Step 2: Evaluate batch effects and inspect PCA dimensions if needed.
# ElbowPlot(sce.immune, ndims = 50)  # Inspect the number of informative PCs.

### harmony -------
print('harmony ------')

sce.immune.harmony <- RunHarmony(sce.immune, group.by.vars = "orig.ident") %>%
  RunUMAP(reduction = "harmony", dims = 1:30)

# Step 3: Perform clustering on the Harmony embedding.
sce.immune.harmony <- FindNeighbors(sce.immune.harmony, reduction = "harmony", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1.0, 0.2))  # Test multiple clustering resolutions.
sce.immune.harmony
save(sce.immune.harmony, file = "sce.immune.harmony.RData")

## pca --------
print('pca -------')
sce.immune.pca <- RunUMAP(sce.immune, reduction = "pca", dims = 1:30)

# Step 3: Perform clustering on the PCA embedding.
sce.immune.pca <- FindNeighbors(sce.immune.pca, reduction = "pca", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1.0, 0.2))  # Test multiple clustering resolutions.
sce.immune.pca

# Optional branch for choosing whether batch correction is necessary.
# if (batch_correction_needed) {
#   library(harmony)
#   sce.immune.harmony <- RunHarmony(sce.immune, group.by.vars = "orig.ident") %>%
#     RunUMAP(reduction = "harmony", dims = 1:30)
#
#   # Step 3: Perform clustering on the Harmony embedding.
#   sce.immune.harmony <- FindNeighbors(sce.immune.harmony, reduction = "harmony", dims = 1:30) %>%
#     FindClusters(resolution = seq(0.1, 1.0, 0.2))  # Test multiple clustering resolutions.
# } else {
#   sce.immune.pca <- RunUMAP(sce.immune, reduction = "pca", dims = 1:30)
#
#   # Step 3: Perform clustering on the PCA embedding.
#   sce.immune.pca <- FindNeighbors(sce.immune.pca, reduction = "pca", dims = 1:30) %>%
#     FindClusters(resolution = seq(0.1, 1.0, 0.2))  # Test multiple clustering resolutions.
# }
#
# DimPlot(sce.immune.pca, group.by = "RNA_snn_res.0.1", label = TRUE) + NoLegend() | DimPlot(sce.immune.harmony, group.by = "RNA_snn_res.0.1", label = TRUE) + NoLegend()
# DimPlot(sce.immune.pca, group.by = "RNA_snn_res.0.3", label = TRUE) + NoLegend() | DimPlot(sce.immune.harmony, group.by = "RNA_snn_res.0.3", label = TRUE) + NoLegend()
# DimPlot(sce.immune.pca, group.by = "RNA_snn_res.0.5", label = TRUE) + NoLegend() | DimPlot(sce.immune.harmony, group.by = "RNA_snn_res.0.5", label = TRUE) + NoLegend()
# DimPlot(sce.immune.pca, group.by = "RNA_snn_res.0.7", label = TRUE) + NoLegend() | DimPlot(sce.immune.harmony, group.by = "RNA_snn_res.0.7", label = TRUE) + NoLegend()
# DimPlot(sce.immune.pca, group.by = "RNA_snn_res.0.9", label = TRUE) + NoLegend() | DimPlot(sce.immune.harmony, group.by = "RNA_snn_res.0.9", label = TRUE) + NoLegend()

# Assume 0.1 is used as the working resolution in the current loop.
mks = c("Ptprc","Fabp1","Mertk","Car4","Cd3g","Cd3e","Pax5","Cd79a","Cd19","Gzma","Ncr1","Nkg7","Cd209a","Clec9a","S100a8","Lcn2","Retnla","Arg1","Ly6c","Cx3cr1","Fcer1a","Cd200r3",
        "Cd79b","Ms4a1","Cd3d","Cd3e","Cd40lg","Cd3d","Cd8a","Cd8b","Trdv2","Trgv9","Klrf1","Tyrobp","Cd68","Cd163","Fcn1","Spp1","Fabp4","Cst3","Lyz","Cd1c","Itgax","Fcgr3b","Mzb1","Ighg1","Igha1")

res <- seq(0.1, 1.0, 0.2)
for(r in res){

  r = 0.1
  print(r)
  optimal_res = paste0("RNA_snn_res.", r)
  print(optimal_res)

  print('harmony marker---------------------')
  sce = sce.immune.harmony
  sce

  reduc =  "harmony"
  print(reduc)

  Idents(sce) <- optimal_res

  immu.marker = FindAllMarkers(
    object = JoinLayers(sce),
    only.pos = TRUE,
    min.pct = 0.25
  )
  write.csv(immu.marker, paste0('marker_',reduc,'_', optimal_res, '.csv'), row.names = T)

  # Save DimPlot outputs for the Harmony result.
  p = DimPlot(sce, group.by = optimal_res, label = T)+NoLegend() | DimPlot(sce, group.by = optimal_res,split.by = 'sample_group', label = T)
  print(p)
  ggsave(paste0('dimplot_',reduc,'_', optimal_res, '.pdf'), p, width = 11)

  p =  DimPlot(sce, group.by = optimal_res, label = T)+NoLegend() |FeaturePlot(sce, features = 'Il17a',repel = T, split.by = 'sample_group', min.cutoff = 0, max.cutoff = 3)+theme(legend.position  = "right")
  print(p)
  ggsave('featurePlot_il17a.pdf', p)

  # Save DotPlot outputs for the Harmony result.
  g = intersect(rownames(immu.marker), mks)
  p1 = DotPlot(sce, features = g, cluster.idents = T,cols = c("lightgrey", "red"),
          col.min = 0, col.max = 3,
          scale.min = 10, scale.max = 40) + RotatedAxis()
  ggsave(paste0('dotplot_',reduc,'_', optimal_res, '.pdf'), p1, width = 14)

  ###-----------------
  print('pca  marker ----------------------')
  sce = sce.immune.pca
  sce

  reduc =  "pca"
  print(reduc)

  Idents(sce) <- optimal_res

  immu.marker = FindAllMarkers(
    object = JoinLayers(sce),
    only.pos = TRUE,
    min.pct = 0.25
  )
  write.csv(immu.marker, paste0('marker_',reduc,'_', optimal_res, '.csv'), row.names = T)

  # Save DimPlot outputs for the PCA result.
  p = DimPlot(sce, group.by = optimal_res, label = T)+NoLegend() | DimPlot(sce, group.by = optimal_res,split.by = 'sample_group', label = T)
  ggsave(paste0('dimplot_',reduc,'_', optimal_res, '.pdf'), p, width = 11)

  # Save DotPlot outputs for the PCA result.
  g = intersect(rownames(immu.marker), mks)
  p1 = DotPlot(sce, features = g, cluster.idents = T,cols = c("lightgrey", "red"),
               col.min = 0, col.max = 3,
               scale.min = 10, scale.max = 40) + RotatedAxis()
  ggsave(paste0('dotplot_',reduc,'_', optimal_res, '.pdf'), p1, width = 14)

  print('all done -----------')
}

### Use harmony_0.1 as the final display setting.
dir.create('./harmony_0.1')
sce = subset(sce.immune.harmony, subset = RNA_snn_res.0.1 %in% c(0,1,2,3,4,5,6,7,9,10,11,12,13))  # Remove cluster 8.
table(sce$RNA_snn_res.0.1)

Idents(sce) = sce$RNA_snn_res.0.1
sce <- RenameIdents(sce,
                    "0" = "Macrophage",
                    "1" = "T cell",
                    "2" = "Macrophage",
                    "3" = "Neutrophil",
                    "4" = "B cell",
                    "5" = "NK cell",
                    "6" = "Monocyte",
                    "7" = "Macrophage",
                    "9" = "Macrophage",
                    "10" = "Macrophage",
                    "11" = "Basophil",
                    "12" = "DC",
                    "13" = "Macrophage")

sce@meta.data$celltype <- Idents(sce)
table(sce$celltype)

p = DimPlot(sce, group.by = "celltype", label = T)+NoLegend() | DimPlot(sce, group.by = "celltype", split.by = 'sample_group', label = T)
p
ggsave(paste0('./harmony_0.1/01.dimplot.pdf'), p, width = 11)

# Manually selected marker genes for annotation.
mk = c("Mertk","Fabp1","Car4","Cd3g","Cd3e","Cd3d","Cd19","Cd79a","Pax5","Gzma","Ncr1","Nkg7","Siglech","Cd209a","S100a8","S100a9","Lcn2","C1qa","C1qc","Retnla","Arg1","Ly6c2","Cd300e","Fcer1a","Cd200r3")

marker = fread(paste0('./marker_',reduc,'_', optimal_res, '.csv'))

g = intersect(marker$V1, mk)
p1 = DotPlot(sce, features = g, cluster.idents = T,cols = c("lightgrey", "red"),
             # col.min = 0, col.max = 3,
             scale.min = 10, scale.max = 40) + RotatedAxis()
p1
ggsave('./harmony_0.1/02.dotplot.pdf', p1, width = 10)

p = FeaturePlot(sce, features = 'Il17a',repel = T, split.by = 'sample_group', min.cutoff = 0, max.cutoff = 3)+theme(legend.position  = "right")
ggsave('./harmony_0.1/03.featurePlot_il17a.pdf', p)

p = VlnPlot(sce, features = "Il17a")
ggsave('./harmony_0.1/04.VlnPlot_il17a.pdf', p)

library(dplyr)

# Calculate cell-type proportions.
prop_df <- sce@meta.data %>%
  group_by(sample_group, celltype) %>%   # Summarize counts by group and cell type.
  summarise(n = n(), .groups = "drop") %>%
  group_by(sample_group) %>%
  mutate(prop = n / sum(n)) %>%          # Calculate within-group proportions.
  ungroup()

# Inspect the summarized proportion table.
head(prop_df)

library(ggplot2)

p1 = ggplot(prop_df, aes(x = sample_group, y = prop, fill = celltype)) +
  geom_col(width = 0.7) +
  labs(x = "Group", y = "Proportion", fill = "Cell Type") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(expand = c(0, 0))  # Remove extra whitespace at the bottom of the y-axis.
ggsave('./harmony_0.1/05.celltype_proportion_col.pdf', p1)

p2 = ggplot(prop_df, aes(x = celltype, y = prop, fill = sample_group)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  coord_flip() +  # Display the comparison horizontally.
  labs(x = "Cell Type", y = "Proportion", fill = "Group") +
  scale_fill_manual(values = c("CARDS" = "#E64B35", "Ctrl" = "#4DBBD5")) +  # Define custom group colors.
  theme_minimal()

ggsave('./harmony_0.1/06.celltype_proportion_row.pdf', p2)

## Save the annotated cell-type Seurat object.
save(sce, file = './harmony_0.1/sce.RData')

###### T-cell subclustering -----------------------------------------------
sce.all.Tcell = subset(sce, subset = celltype == "T cell" )
table(sce.all.Tcell$orig.ident)

sce.all.Tcell = sce.all.Tcell %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData(features = rownames(.)) %>%
  RunPCA(pc.genes = VariableFeatures(.)) %>%
  RunHarmony("orig.ident")

## Use the elbow plot to determine the number of PCs to keep.
ElbowPlot(sce.all.Tcell)

sce.all.Tcell = sce.all.Tcell %>%
  FindNeighbors(dims = 1:20, reduction = "harmony") %>%
  FindClusters(resolution = seq(0.1, 1.0, 0.2)) %>%
  RunUMAP(reduction = "harmony",dims = 1:20,
          n.neighbors = 40L, min.dist = 0.1)

# save(sce.all.Tcell, file = "Tcell/Tcell.obj.Rdata")
# load("Tcell/Tcell.obj.Rdata")
dir.create('./harmony_0.1/Tcell')

save(sce.all.Tcell, file = './harmony_0.1/Tcell/sce_Tcell.RData')

res <- seq(0.1, 1.0, 0.2)
for(r in res){

  r = 0.1
  print(r)
  optimal_res = paste0("RNA_snn_res.", r)
  print(optimal_res)

  Idents(sce.all.Tcell) = optimal_res

  Tcell.marker = FindAllMarkers(
    object = JoinLayers(sce.all.Tcell),
    only.pos = TRUE,
    min.pct = 0.25
  )
  write.csv(Tcell.marker, paste0('./harmony_0.1/Tcell/Tcell_marker_', optimal_res, '.csv'), row.names = T)

  # Save T-cell DimPlot outputs.
  p = DimPlot(sce.all.Tcell, group.by = optimal_res, label = T)+NoLegend() | DimPlot(sce.all.Tcell, group.by = optimal_res,split.by = 'sample_group', label = T)
  # print(p)
  ggsave(paste0('./harmony_0.1/Tcell/Tcell_dimplot_', optimal_res, '.pdf'), p, width = 11)

  p =  DimPlot(sce.all.Tcell, group.by = optimal_res, label = T)+NoLegend() |FeaturePlot(sce.all.Tcell, features = 'Il17a',repel = T, split.by = 'sample_group', min.cutoff = 0, max.cutoff = 3)+theme(legend.position  = "right")
  print(p)
  ggsave('./harmony_0.1/Tcell/Tcell_featurePlot_il17a_',optimal_res, '.pdf', p)

  # Placeholder for T-cell DotPlot output if needed later.
  # g = intersect(rownames(immu.marker), mks)
  # p1 = DotPlot(sce, features = g, cluster.idents = T,cols = c("lightgrey", "red"),
  #              col.min = 0, col.max = 3,
  #              scale.min = 10, scale.max = 40) + RotatedAxis()
  # ggsave(paste0('./harmony_0.1/Tcell/Tcell_dotplot_', optimal_res, '.pdf'), p1, width = 14)

}

p1 =  DimPlot(sce.all.Tcell, group.by = "RNA_snn_res.0.1",reduction = "umap",label = T)+ theme(legend.position = "right");p1
ggsave('./harmony_0.1/07.dimplot_Tcell.pdf')

# Identify marker genes for T-cell clusters.
markers.Tcell <- FindAllMarkers(JoinLayers( sce.all.Tcell), only.pos = TRUE, min.pct = 0.25)
fwrite(markers.Tcell,'Tcell/scell.mouse.Tcell.marker.csv', row.names = F)

# 0618: Annotate T-cell subclusters.
load("Tcell/Tcell.obj.Rdata")
p1 =  DimPlot(sce.all.Tcell, reduction = "umap",label = T)+ theme(legend.position = "right");p1
table(sce.all.Tcell$seurat_clusters)
sce.all.Tcell.celltype <- RenameIdents(sce.all.Tcell,
                                       "0" = "Naive T",
                                       "1" = "Naive T",
                                       "2" = "NKT",
                                       "3" = "Memory T",
                                       "4" = "Treg",
                                       "5" = "Gamma delta T",
                                       "6" = "TH17",
                                       "7" = "Exhausted T",
                                       "8" = "T",
                                       "9" = "T",
                                       "10" = "T")

#head(Idents(scobj))
sce.all.Tcell.celltype@meta.data$celltype <- Idents(sce.all.Tcell.celltype)
table(Idents(sce.all.Tcell.celltype))
sce.all.Tcell.celltype.umap = subset(sce.all.Tcell.celltype, celltype != "T")  # Hide clusters 8, 9, and 10 in the UMAP display.
save(sce.all.Tcell.celltype.umap, file = "Tcell/Tcell.obj.celltype.Rdata")

pdf("Tcell/04.DimPlot_Tcell_celltype.pdf", width = 8, height = 5)
p1 =  DimPlot(sce.all.Tcell.celltype.umap, reduction = "umap",label = T)+ theme(legend.position = "right");p1
dev.off()

pdf("Tcell/04.DimPlot_Tcell_celltype_nolabel.pdf", width = 8, height = 5)
p1 =  DimPlot(sce.all.Tcell.celltype.umap, reduction = "umap")+ theme(legend.position = "right");p1
dev.off()
