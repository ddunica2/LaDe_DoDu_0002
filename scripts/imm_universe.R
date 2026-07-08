#-------------------------------------------------------------------------------
# Work in the seurat_env library
#-------------------------------------------------------------------------------
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library") 

source("scripts/libraries.R")

source("functions/functions.R")

set.seed(123L)

#===============================================================================
# If you are returning here, you can skip and load the imm_obj
#===============================================================================
imm_obj <- qread("data/imm_obj.qs")

# Load in integrated dataset
merged_library_donor <- qread("data/merged_library_donor.qs")

#===============================================================================
# Subset immune cell universe
#===============================================================================
Idents(merged_library_donor) <- "manual_anno"

# Clusters most likely to be PT or PT-like
imm_clusters <- c(
  "T/NK",
  "Macrophage"
)


# Assign hour column
time_col <- "hour" 

resident_mac_genes <- c("CD163","CSF1R","F13A1","MRC1","SELENOP","C1QA","C1QB","C1QC","VSIG4","LYVE1")
injury_myeloid_genes <- c("ITGAX","CCL2","TGFBI","GPNMB","TNFAIP2","CTSB","CTSL","DAB2","TYMP","NRP1")
inflam_mono_genes <- c("LYZ","S100A8","S100A9","CD14","FCER1G","TYROBP","C5AR1","FPR1","CTSS","IFI30")
apc_dc_genes <- c("LAMP3","CCR7","IDO1","IDO2","FLT3","FSCN1","CCL17","CCL19","CCL22","CD74")
tcell_genes <- c("CD2","TRAC","TRBC2","ZAP70","IL7R","ITK","IL2RG","CD96","ACAP1","TMC8")
bcell_plasma_genes <- c("CD79A","MS4A1","IGKC","IGHG1","FCRL5","MZB1","JCHAIN","TNFRSF13C","POU2AF1","TENT5C")
oxid_stress_genes <- c("HMOX1","FTH1","FTL","TXNRD1","NQO1","GPX1","GPX3","TXN","SAT1","SOD2")
heatshock_genes <- c("HSPA1A","HSPA1B","HSPA6","DNAJB1","HSP90AA1","HSPH1","HSPB1","JUN","FOS","DUSP1")

# Keep only genes present in object
resident_mac_genes <- intersect(resident_mac_genes, rownames(merged_library_donor))
injury_myeloid_genes <- intersect(injury_myeloid_genes, rownames(merged_library_donor))
inflam_mono_genes <- intersect(inflam_mono_genes, rownames(merged_library_donor))
apc_dc_genes <- intersect(apc_dc_genes, rownames(merged_library_donor))
tcell_genes <- intersect(tcell_genes, rownames(merged_library_donor))
bcell_plasma_genes <- intersect(bcell_plasma_genes, rownames(merged_library_donor))
oxid_stress_genes <- intersect(oxid_stress_genes, rownames(merged_library_donor))
heatshock_genes <- intersect(heatshock_genes, rownames(merged_library_donor))

# Subset imm clusters - n = 11017 nuclei
imm_obj <- subset(merged_library_donor, idents = imm_clusters)

# sanity check
table(Idents(imm_obj))
# macrophage       t_nk 
#       6825       4230 
table(imm_obj[[time_col]][,1])
#     0    24 
# 5076 5979

#===============================================================================
# Recluster. RunPCA,FN,FC,RU. Note due to low numbers (often zero) of nuclei
# in samples, coulnt run RunHarmony/PrepSCTFindMarkers. Switched to std workflow
DefaultAssay(imm_obj) <- "SCT"

# Recluster. RunPCA,FN,FC,RU
imm_obj <- RunPCA(imm_obj, assay = "SCT", verbose = TRUE, seed.use = 123L)
set.seed(123L)
imm_obj <- RunHarmony(
    imm_obj, 
    group.by.vars = c("library", "donor"), 
    reduction.use = "pca",
    verbose = TRUE
    )

imm_obj <- FindNeighbors(imm_obj, reduction = "harmony", dims = 1:10)
imm_obj <- FindClusters(imm_obj, resolution = 0.2, random.seed = 123L)
imm_obj <- RunUMAP(imm_obj, reduction = "harmony", dims = 1:10, seed.use = 123L)

imm_obj <- PrepSCTFindMarkers(imm_obj, assay = "SCT", verbose = T)

qsave(imm_obj, "data/imm_obj.qs")

DimPlot(imm_obj, label = TRUE, repel = TRUE) + ggtitle("Imm universe: reclustered") + coord_fixed(ratio = 1)
#`data/plot/imm_universe/dimplot_seurat_clusters.png`

# Define cluster number
myClus <- sort(unique(imm_obj$seurat_clusters))

# Isolating individual clusters. 
dimp_plots <- list()

for(i in myClus){ 
    dimp_plots[[as.character(i)]] <- DimPlot(
        imm_obj,
        cells.highlight = WhichCells(imm_obj, idents = i),
        cols = "grey65", cols.highlight = "steelblue4", pt.size = 0.4) + 
        ggtitle(paste("Cluster", i, sep = "_")) + coord_fixed(ratio = 1)
} 

wrap_plots(dimp_plots, ncol = 3, nrow = 3)
#`data/plot/imm_universe/dimplot_individual_seurat_clusters.png`

# Coding by 0 v 24hr
# highlight the clusters in isolation around Imm cells
dimp_plots_0 <- list()

imm_obj_0 <- subset(imm_obj, subset = hour == "0")

for(i in myClus){
    dimp_plots_0[[as.character(i)]] <- DimPlot(
        imm_obj_0,
        cells.highlight = WhichCells(imm_obj_0, idents = i),
        cols = "grey65", cols.highlight = "steelblue4", pt.size = 0.4) + 
        ggtitle(paste0("0hr_Cluster_", i, "Imm"))
}

wrap_plots(dimp_plots_0, ncol = 3, nrow = 3)
#`data/plot/imm_universe/dimplot_individual_seurat_clusters_0hr.png`

dimp_plots_24 <- list()

imm_obj_24 <- subset(imm_obj, subset = hour == "24")

for(i in myClus){
    dimp_plots_24[[as.character(i)]] <- DimPlot(
        imm_obj_24,
        cells.highlight = WhichCells(imm_obj_24, idents = i),
        cols = "grey65", cols.highlight = "darkolivegreen4", pt.size = 0.4) + 
        ggtitle(paste0("24hr_Cluster_", i, "Imm"))
}

wrap_plots(dimp_plots_24, ncol = 3, nrow = 3)
#`data/plot/imm_universe/dimplot_individual_seurat_clusters_24hr.png`


#===============================================================================
# Score programs
#===============================================================================
# AddModuleScore appends numbers to names, e.g. resident_mac
imm_obj <- AddModuleScore(imm_obj, features = list(resident_mac_genes), name = "Macrophage_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(injury_myeloid_genes), name = "InjuryMyeloid_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(inflam_mono_genes), name = "InflamMono_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(apc_dc_genes), name = "APC_DC_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(tcell_genes), name = "TCell_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(bcell_plasma_genes), name = "BCell_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(oxid_stress_genes), name = "OxidStre_Imm")
imm_obj <- AddModuleScore(imm_obj, features = list(heatshock_genes), name = "HeatSh_Imm")

# Inspect distributions
VlnPlot(
    imm_obj,
    features = c("Macrophage_Imm1","InjuryMyeloid_Imm1","InflamMono_Imm1", "APC_DC_Imm1",
                 "TCell_Imm1","BCell_Imm1","OxidStre_Imm1","HeatSh_Imm1"),
    group.by = "seurat_clusters",
    pt.size = 0
)

#`data/plot/imm_universe/vlnplot_imm_modules.png`

FeaturePlot(imm_obj, features = c("Macrophage_Imm1","InjuryMyeloid_Imm1","InflamMono_Imm1", "APC_DC_Imm1",
                                 "TCell_Imm1","BCell_Imm1","OxidStre_Imm1","HeatSh_Imm1"), ncol = 3) + coord_fixed()
#`data/plot/imm_universe/featureplot_imm_modules.png`
 
#===============================================================================
# Marker analysis and annotation 
#===============================================================================

# Use if Idents is seurat_clusters, need to change for range in loop from 0:num_clus
myClus <- sort(unique(imm_obj$seurat_clusters))

#
DefaultAssay(imm_obj) <- "RNA"
imm_obj <- NormalizeData(imm_obj, verbose = FALSE)

# Grab strict and relaxed set of differential markers
fm_strict_seurat_clusters <- FindAllMarkers(imm_obj, assay = "RNA", slot = "data", only.pos = T, min.pct = 0.5, logfc.threshold = 0.5)
fm_relax_seurat_clusters <- FindAllMarkers(imm_obj, assay = "RNA", slot = "data", only.pos = T, min.pct = 0.3, logfc.threshold = 0.5)

# print top markers per cluster
for(i in myClus){print(i); 
    print(fm_strict_seurat_clusters |> 
              dplyr::filter(cluster == i) |> 
              head(n = 20) |> 
              pull(gene))}

# Input genes to ELM UOE AI
imm_sub_anno <- c(
    "0" = "injury_associated_macrophage",
    "1" = "T_cell",
    "2" = "resident_macrophage",
    "3" = "inflammatory_monocyte_macrophage",
    "4" = "T_cell_cytotoxic",
    "5" = "plasma_cell",
    "6" = "B_cell"
)

# Add pt_sub_anno to metadata
imm_obj$man_imm_sub_anno <- unname(imm_sub_anno[as.character(Idents(imm_obj))])
Idents(imm_obj) <- "man_imm_sub_anno"

# Grab strict and relaxed set of differential markers
fm_strict_man_anno <- FindAllMarkers(imm_obj, assay = "RNA", slot = "data", only.pos = T, min.pct = 0.5, logfc.threshold = 0.5)
fm_relax_man_anno <- FindAllMarkers(imm_obj, assay = "RNA", slot = "data", only.pos = T, min.pct = 0.3, logfc.threshold = 0.5)

# Use if Idents are man_pt_sub_anno
myClus <- unique(imm_obj@meta.data$man_imm_sub_anno)

# Test is
DimPlot(imm_obj, reduction = "umap", group.by = "man_imm_sub_anno", label = T, repel = T, label.size = 3) +
    ggtitle("Imm universe: reclustered annotated") + coord_fixed(ratio = 1)
#`data/plot/imm_universe/dimplot_seurat_clusters_annotated.png`

#-------------------------------------------------------------------------------
# Inspect distributions with celltype labels
p1 <- VlnPlot(
    imm_obj,
    features = "Macrophage_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p2 <- VlnPlot(
    imm_obj,
    features = "InjuryMyeloid_Imm1", 
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p3 <- VlnPlot(
    imm_obj,
    features = "InflamMono_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p4 <- VlnPlot(
    imm_obj,
    features = "APC_DC_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p5 <- VlnPlot(
    imm_obj,
    features = "TCell_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p6 <- VlnPlot(
    imm_obj,
    features = "BCell_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p7 <- VlnPlot(
    imm_obj,
    features = "OxidStre_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p8 <- VlnPlot(
    imm_obj,
    features = "HeatSh_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
    ) + NoLegend()

p9 <- VlnPlot(
    imm_obj,
    features = "HeatSh_Imm1",
    group.by = "man_imm_sub_anno",
    pt.size = 0) + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )


p_leg <- get_legend(p9)

(p1 | p2 | p3) / (p4 | p5 | p6)/ (p7 | p8 | p_leg)

#`data/plot/imm_universe/vlnplot_imm_modules.png`


# Sanity check cluster 4 for excessive scrublet scores
p1 <- FeaturePlot(
    imm_obj,
    reduction = "umap",
    features = "scrublet_doublet_score") +
    theme(plot.title = element_text(size = 12))  

p2 <- DimPlot(imm_obj, reduction = "umap", group.by = "man_imm_sub_anno", label = TRUE, repel = TRUE, label.size = 3) + 
    ggtitle("Imm universe: reclustered annotated") +
    theme(plot.title = element_text(size = 12)) + 
    NoLegend()

p3 <- VlnPlot(
    imm_obj,
    features = "scrublet_doublet_score",
    group.by = "man_imm_sub_anno",
    pt.size = 0
)  + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          plot.title = element_text(size = 12)
    ) + NoLegend()

p4 <- VlnPlot(
    imm_obj,
    features = "scrublet_doublet_score",
    group.by = "man_imm_sub_anno",
    pt.size = 0
) +  theme(axis.text.x = element_blank(),
           axis.ticks.x = element_blank(),
           legend.text = element_text(size = 9),
           legend.title = element_text(size = 9),
           legend.key.size = unit(0.4, "cm")
)

p_leg <- get_legend(p4)

(p1 | p2) / (p3 | p_leg)
#`data/plot/imm_universe/scrublet_doublet_scores_per_cluster.png``

qsave(imm_obj, "data/imm_obj.qs")

#===============================================================================
# Cross-tab with time
#===============================================================================
# Proportions of Imm subclusters by timepoint
imm_meta <- imm_obj@meta.data %>%
    mutate(cell = rownames(.),
           imm_cluster = as.character(Idents(imm_obj)),
           timepoint = .data[[time_col]])

# Counts
imm_counts <- imm_meta %>%
    dplyr::count(timepoint, imm_cluster)

imm_counts <- pivot_wider(imm_counts, names_from = timepoint, values_from = n)

# Proportions within each timepoint
imm_props <- imm_meta %>%
    dplyr::count(timepoint, imm_cluster) %>%
    dplyr::group_by(timepoint) %>%
    dplyr::mutate(prop = n / sum(n))

imm_props_wide <- pivot_wider(imm_props, 
                             names_from = timepoint, 
                             values_from = c(n, prop
                             ))

#
imm_cols <- c(
    "injury_associated_macrophage" = blues[8],
    "T_cell" = light_blues[7],
    "resident_macrophage" = greens[8],
    "inflammatory_monocyte_macrophage" = oranges[8],
    "T_cell_cytotoxic" = reds[8],
    "plasma_cell" = browns[8],
    "B_cell" = purples[8]
)

imm_cols_pastel <- sapply(imm_cols, pastellize, p = 0.5)

ggplot(imm_props, aes(x = timepoint, y = prop, fill = imm_cluster)) +
    geom_col(position = "fill") +
    scale_fill_manual(values = imm_cols_pastel) +
    ylab("Proportion within timepoint") +
    xlab("Time") +
    ggtitle("Imm state composition across time") +
    theme_bw() + coord_fixed(ratio = 1)
#`data/plot/imm_universe/plot_imm_universe_cluster_proportions_by_hour.png`

# Alternative: dodge
ggplot(imm_props, aes(x = imm_cluster, y = prop, fill = timepoint)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = c("0" = "grey65", "24" = "steelblue4")) +
    ylab("Proportion") +
    xlab("Imm subcluster") +
    ggtitle("Imm subcluster proportions by time") +
    theme_bw() +
    RotatedAxis()
#`data/plot/imm_universe/dodge_plot_imm_universe_cluster_proportions_by_hour.png`


# plot overlay of 0 and 24hr
DimPlot(imm_obj, reduction = "umap",
        group.by = time_col, 
        cols = c("grey65", "steelblue4"), 
        pt.size = 0.05, 
        alpha = 0.5
) +
    coord_fixed() +
    ggtitle("0hr and 24hr nuclei overlay") +
    theme(plot.title = element_text(size = 12)) +
    coord_equal(ratio = 1)
#`data/plot/imm_universe/dimplot_by_hour.png`

#===============================================================================
# Compare module scores by time
#===============================================================================
VlnPlot(
    imm_obj,
    features = c("Macrophage_Imm1","InjuryMyeloid_Imm1","InflamMono_Imm1", "APC_DC_Imm1",
                 "TCell_Imm1","BCell_Imm1","OxidStre_Imm1","HeatSh_Imm1"),
    group.by = time_col,
    pt.size = 0,
    ncol = 3,
    cols = c("grey65", "steelblue4")
) + theme(legend.position = "right") 

#`data/plot/imm_universe/module_score_by_time_all_clusters.png`

# Also by imm reclustered states
v1 <- VlnPlot(
    imm_obj,
    features = c("Macrophage_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )

v2 <- VlnPlot(
    imm_obj,
    features = c("InjuryMyeloid_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )


v3 <- VlnPlot(
    imm_obj,
    features = c("InflamMono_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )


v4 <- VlnPlot(
    imm_obj,
    features = c("APC_DC_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )

v5 <- VlnPlot(
    imm_obj,
    features = c("TCell_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )

v6 <- VlnPlot(
    imm_obj,
    features = c("BCell_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )


v7 <- VlnPlot(
    imm_obj,
    features = c("OxidStre_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )


v8 <- VlnPlot(
    imm_obj,
    features = c("HeatSh_Imm1"),
    group.by = "man_imm_sub_anno",
    split.by = time_col,
    pt.size = 0,
    cols = c("grey65", "steelblue4")) + 
    theme(axis.text.x = element_text(size = 8.5),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.key.size = unit(0.4, "cm")
    )


# v9 <- VlnPlot(
    # imm_obj,
    # features = c("Heatshock_imm1"),
    # group.by = "man_imm_sub_anno",
    # split.by = time_col,
    # pt.size = 0,
    # cols = c("grey65", "steelblue4")) + 
    # theme(axis.text.x = element_text(size = 8.5),
    #       legend.text = element_text(size = 8),
    #       legend.title = element_text(size = 9),
    #       legend.key.size = unit(0.4, "cm")
    # )

(v1|v2|v3)/(v4|v5|v6)/(v7|v8|plot_spacer())

#`data/plot/imm_universe/module_score_by_time_split_by_cluster.png`


# Summarise mean scores by time and PT subcluster
# This creates a summary table of module/program scores, averaged within each 
# PT cluster × timepoint group.

score_summary <- imm_obj@meta.data %>%
    mutate(imm_cluster = as.character(Idents(imm_obj)),
           timepoint = .data[[time_col]]) %>%
    group_by(timepoint, imm_cluster) %>%
    summarise(
        mean_Macrophage_Imm1 = mean(Macrophage_Imm1, na.rm = TRUE),
        mean_InjuryMyeloid_Imm1 = mean(InjuryMyeloid_Imm1, na.rm = TRUE),
        mean_InflamMono_Imm1 = mean(InflamMono_Imm1, na.rm = TRUE),
        mean_APC_DC_Imm1 = mean(APC_DC_Imm1, na.rm = TRUE),
        mean_TCell_Imm1 = mean(TCell_Imm1, na.rm = TRUE),
        mean_BCell_Imm1 = mean(BCell_Imm1, na.rm = TRUE),
        mean_OxidStre_Imm1 = mean(OxidStre_Imm1, na.rm = TRUE),
        mean_HeatSh_Imm1 = mean(HeatSh_Imm1, na.rm = TRUE),
        n = n(),
        .groups = "drop"
    )

score_summary

# Heatmap-like tile plot of mean scores
score_long <- score_summary %>%
    pivot_longer(cols = starts_with("mean_"),
                 names_to = "program",
                 values_to = "score") |> 
    mutate(program = factor(
        program, levels = c("mean_Macrophage_Imm1","mean_InjuryMyeloid_Imm1","mean_InflamMono_Imm1", "mean_APC_DC_Imm1",
                            "mean_TCell_Imm1","mean_BCell_Imm1","mean_OxidStre_Imm1","mean_HeatSh_Imm1")
    )
    )

ggplot(score_long, aes(x = imm_cluster, y = timepoint, fill = score)) +
    geom_tile() +
    facet_wrap(~program, scales = "free") +
    theme_bw() +
    theme(
        aspect.ratio = 0.3,
        axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    ggtitle("Mean Imm program scores by subcluster and time")
#`data/plot/imm_universe/module_score_heatmap_per_cluster.png`


#===============================================================================
# What Imm states accumulate over time?
#===============================================================================
# Already partly answered by imm_props, but you can print neatly:

imm_props %>%
    arrange(timepoint, desc(prop))

#===============================================================================
# 7. What mature Imm programs are lost? What injury programs are gained?
#===============================================================================
# Global Imm 24 hr vs 0 hr comparison

Idents(imm_obj) <- imm_obj[[time_col]][,1]

imm_time_markers <- FindMarkers(
    imm_obj,
    ident.1 = "24",
    ident.2 = "0",
    only.pos = FALSE,
    min.pct = 0.1,
    logfc.threshold = 0.1
)

head(imm_time_markers, 20) |> dplyr::arrange(avg_log2FC)
# p_val avg_log2FC pct.1 pct.2 p_val_adj
# ZBTB16     0  -4.345972 0.042 0.412         0
# FKBP5      0  -3.305759 0.135 0.467         0
# TXNIP      0  -3.054292 0.339 0.699         0
# CD44       0   1.380066 0.703 0.323         0
# MT-ND4     0   1.464009 0.546 0.212         0
# SQSTM1     0   1.537545 0.724 0.395         0
# SLC3A2     0   1.625808 0.520 0.191         0
# SREBF2     0   1.671729 0.536 0.149         0
# FTL        0   1.734253 0.708 0.309         0
# TXNRD1     0   2.000347 0.479 0.132         0
# HMOX1      0   2.377772 0.542 0.162         0
# ITGAX      0   2.513474 0.627 0.236         0
# LSS        0   2.514303 0.507 0.108         0
# INSIG1     0   2.628828 0.476 0.093         0
# FADS2      0   2.704540 0.448 0.077         0
# GPNMB      0   3.286184 0.450 0.093         0
# LDLR       0   3.602863 0.389 0.033         0
# CCL2       0   3.915338 0.505 0.048         0
# SCD        0   4.375387 0.364 0.023         0
# CTSL       0   4.420668 0.629 0.139         0


# Check mature Imm genes and injury genes directly
imm_time_markers %>%
    tibble::rownames_to_column("gene") %>%
    filter(gene %in% c(resident_mac_genes, injury_myeloid_genes, inflam_mono_genes, apc_dc_genes,
                       tcell_genes, bcell_plasma_genes, oxid_stress_genes, heatshock_genes)) %>%
    arrange(desc(avg_log2FC))

# gene         p_val avg_log2FC pct.1 pct.2     p_val_adj
# 1      CTSL  0.000000e+00  4.4206677 0.629 0.139  0.000000e+00
# 2      CCL2  0.000000e+00  3.9153379 0.505 0.048  0.000000e+00
# 3     GPNMB  0.000000e+00  3.2861842 0.450 0.093  0.000000e+00
# 4      NQO1 1.411147e-148  3.2073347 0.132 0.012 2.558268e-144
# 5     ITGAX  0.000000e+00  2.5134744 0.627 0.236  0.000000e+00
# 6      SOD2  0.000000e+00  2.5117895 0.457 0.162  0.000000e+00
# 7     HMOX1  0.000000e+00  2.3777723 0.542 0.162  0.000000e+00
# 8      CTSB 3.230143e-285  2.1577858 0.685 0.489 5.855927e-281
# 9    TXNRD1  0.000000e+00  2.0003473 0.479 0.132  0.000000e+00
# 10    TGFBI 8.687756e-193  1.8423097 0.610 0.432 1.575003e-188
# 11      FTL  0.000000e+00  1.7342531 0.708 0.309  0.000000e+00
# 12    IFI30 1.165246e-195  1.4360684 0.580 0.291 2.112474e-191
# 13    TRBC2  1.085263e-48  1.3424972 0.224 0.119  1.967473e-44
# 14     FTH1 1.714731e-199  1.2903263 0.642 0.371 3.108636e-195
# 15     TRAC  1.673166e-29  1.1334634 0.193 0.116  3.033283e-25
# 16     TYMP 7.671455e-192  1.0048070 0.676 0.394 1.390758e-187
# 17     NRP1 1.201392e-114  0.8280547 0.500 0.273 2.178004e-110
# 18  TNFAIP2  5.763879e-42  0.5752145 0.527 0.383  1.044934e-37
# 19    IL2RG  2.624768e-34  0.4574921 0.315 0.204  4.758442e-30
# 20   FCER1G  1.873829e-48  0.4403356 0.429 0.267  3.397064e-44
# 21     CD96  6.200752e-20  0.3574982 0.189 0.120  1.124134e-15
# 22    HSPA6  5.799765e-53  0.3397552 0.421 0.276  1.051439e-48
# 23   TYROBP  1.267821e-32  0.2847531 0.324 0.201  2.298433e-28
# 24     CD14  9.761167e-07  0.2834625 0.470 0.397  1.769602e-02
# 25     SAT1  1.783241e-21  0.2219919 0.692 0.578  3.232838e-17
# 26      CD2  8.512099e-07  0.1700138 0.215 0.173  1.543159e-02
# 27     CD74  1.018176e-04  0.1634170 0.624 0.536  1.000000e+00
# 28    C5AR1  1.127947e-18 -0.1253897 0.313 0.215  2.044856e-14
# 29    ACAP1  1.402917e-03 -0.1763614 0.305 0.258  1.000000e+00
# 30     TMC8  2.415142e-11 -0.1861587 0.466 0.344  4.378412e-07
# 31     C1QC  2.288843e-05 -0.3114109 0.398 0.317  4.149444e-01
# 32     FPR1  1.619448e-06 -0.4489269 0.180 0.134  2.935898e-02
# 33     GPX3  1.966792e-15 -0.5430326 0.199 0.181  3.565598e-11
# 34    ZAP70  2.307825e-01 -0.5570188 0.198 0.194  1.000000e+00
# 35    CSF1R  6.114739e-12 -0.5926695 0.520 0.501  1.108541e-07
# 36      ITK  9.663389e-02 -0.8613865 0.140 0.141  1.000000e+00
# 37    HSPH1  1.691481e-19 -0.8830212 0.137 0.093  3.066486e-15
# 38     C1QA  2.828268e-04 -0.8966872 0.317 0.306  1.000000e+00
# 39     IL7R  9.366886e-03 -0.9334393 0.230 0.187  1.000000e+00
# 40   S100A9  1.945513e-47 -0.9827591 0.277 0.146  3.527020e-43
# 41   S100A8  2.932880e-11 -0.9847078 0.136 0.090  5.317018e-07
# 42    CD163  7.459807e-54 -1.0686606 0.574 0.577  1.352388e-49
# 43   DNAJB1  4.099133e-25 -1.2010292 0.108 0.064  7.431318e-21
# 44     C1QB  1.613500e-23 -1.2116352 0.317 0.354  2.925114e-19
# 45      LYZ  7.219568e-01 -1.2499352 0.220 0.201  1.000000e+00
# 46     MRC1  3.771842e-20 -1.2790187 0.364 0.371  6.837972e-16
# 47    VSIG4  1.352580e-45 -1.5164929 0.297 0.364  2.452093e-41
# 48 HSP90AA1  1.477850e-25 -1.6228799 0.222 0.159  2.679194e-21
# 49   HSPA1B  5.985640e-40 -1.7930566 0.140 0.102  1.085137e-35
# 50  SELENOP  3.834876e-44 -2.2808768 0.217 0.297  6.952246e-40
# 51    F13A1 1.964087e-112 -2.3897346 0.214 0.362 3.560693e-108
# 52    DUSP1 7.679596e-251 -3.2557162 0.135 0.392 1.392234e-246
# 53      FOS 6.406453e-289 -3.8107072 0.165 0.432 1.161426e-284
# 54    LYVE1 1.189292e-236 -4.9166707 0.035 0.241 2.156067e-232

# Optional: average expression of key genes by time
DotPlot(
    imm_obj,
    features = unique(c(resident_mac_genes, injury_myeloid_genes, inflam_mono_genes, apc_dc_genes,
                        tcell_genes, bcell_plasma_genes, oxid_stress_genes, heatshock_genes)),
    group.by = time_col
) + RotatedAxis()
#`data/plot/imm_universe/dotplot_imm_programs_hour.png`

#===============================================================================
# Compare within specific Imm states if useful
# imm_props suggests `Macrophage_Imm` and `InjuryMyeloid_Imm` interesting 
#===============================================================================
# Example: compare 24hr vs 0hr inside one Imm subcluster
Idents(imm_obj) <- "man_imm_sub_anno"

# Replace "0" with the Imm subcluster of interest after reclustering
cells_subcluster <- WhichCells(imm_obj, idents = "resident_macrophage")
imm_sub <- subset(imm_obj, cells = cells_subcluster)

Idents(imm_sub) <- imm_sub[[time_col]][,1]

sub_markers <- FindMarkers(
    imm_sub,
    ident.1 = "24",
    ident.2 = "0",
    only.pos = FALSE,
    min.pct = 0.1,
    logfc.threshold = 0.1
)

head(sub_markers, 20) |> dplyr::arrange(avg_log2FC)
# p_val avg_log2FC pct.1 pct.2     p_val_adj
# FOS    5.815927e-105  -4.942219 0.109 0.702 1.054369e-100
# MS4A6A  6.163534e-88  -2.110108 0.466 0.832  1.117387e-83
# CD163  8.565148e-115  -1.852262 0.739 0.970 1.552776e-110
# HMOX1  5.142835e-104   2.453682 0.589 0.170 9.323445e-100
# INSIG1  2.014307e-88   2.574758 0.454 0.084  3.651737e-84
# IRF7    6.875929e-92   2.655256 0.487 0.093  1.246537e-87
# ITGAX  2.144572e-130   2.735233 0.770 0.239 3.887894e-126
# FADS2  5.575291e-112   2.814884 0.513 0.084 1.010744e-107
# MYO1G  6.483349e-103   2.837084 0.556 0.115  1.175366e-98
# CCL2   3.991513e-150   3.263824 0.563 0.070 7.236213e-146
# MVD    2.114921e-123   3.409374 0.463 0.056 3.834140e-119
# FDPS    5.542504e-99   3.433138 0.366 0.041  1.004801e-94
# LSS    1.451803e-137   3.489809 0.587 0.095 2.631975e-133
# FASN   1.124523e-127   3.518029 0.461 0.052 2.038648e-123
# HMGCR  5.818063e-104   3.707439 0.340 0.028  1.054757e-99
# IL4I1   3.164596e-91   3.734906 0.280 0.019  5.737096e-87
# LDLR   8.881444e-148   4.050238 0.432 0.029 1.610117e-143
# SCD    6.409951e-127   4.114870 0.330 0.018 1.162060e-122
# CTSL   1.885074e-185   4.179716 0.755 0.162 3.417450e-181
# HMGCS1 4.175408e-115   4.241745 0.356 0.030 7.569598e-111

# Do same for `injury_associated_macrophage`
Idents(imm_obj) <- "man_imm_sub_anno"
cells_subcluster <- WhichCells(imm_obj, idents = "injury_associated_macrophage")
imm_sub <- subset(imm_obj, cells = cells_subcluster)
Idents(imm_sub) <- imm_sub[[time_col]][,1]
sub_markers <- FindMarkers(
    imm_sub,
    ident.1 = "24",
    ident.2 = "0",
    only.pos = FALSE,
    min.pct = 0.1,
    logfc.threshold = 0.1
)
head(sub_markers, 20) |> dplyr::arrange(avg_log2FC)
# p_val avg_log2FC pct.1 pct.2     p_val_adj
# ZBTB16   7.269331e-59  -4.954006 0.019 0.195  1.317857e-54
# FOS      1.235546e-67  -3.736376 0.259 0.598  2.239922e-63
# JAML     1.698796e-59  -3.434513 0.071 0.337  3.079747e-55
# ARHGAP4  3.326651e-67  -1.725646 0.757 0.839  6.030885e-63
# SPP1    2.545902e-111   1.100351 0.216 0.108 4.615466e-107
# TGFBI    3.985434e-65   1.532685 0.939 0.637  7.225194e-61
# GRINA    7.745665e-57   1.627227 0.786 0.269  1.404212e-52
# SQSTM1   1.686068e-67   1.631500 0.834 0.340  3.056672e-63
# HMOX1    7.051776e-75   1.676475 0.669 0.161  1.278416e-70
# ITGAX   4.107057e-108   1.742169 0.993 0.408 7.445684e-104
# FTL      4.487378e-91   1.764128 0.887 0.292  8.135167e-87
# PFKFB3   4.712830e-60   1.781152 0.767 0.255  8.543889e-56
# CTSB    1.481374e-116   2.089164 0.973 0.598 2.685583e-112
# LHFPL2   2.127772e-61   2.192169 0.684 0.164  3.857438e-57
# LSS      7.090637e-62   2.439472 0.656 0.136  1.285462e-57
# FADS2    1.706724e-57   2.640899 0.568 0.082  3.094120e-53
# CCL2    9.746780e-103   2.798167 0.793 0.105  1.766994e-98
# SOD2     2.493711e-60   2.977495 0.580 0.153  4.520850e-56
# GPNMB    2.359041e-81   3.489672 0.709 0.116  4.276705e-77
# CTSL    3.486427e-154   4.045047 0.926 0.178 6.320543e-150


#===============================================================================
# Save useful tables
#===============================================================================
write.csv(imm_counts, "tables/imm_universe/imm_subcluster_counts_by_time.csv", row.names = FALSE)
write.csv(imm_props_wide, "tables/imm_universe/imm_subcluster_proportions_by_time.csv", row.names = FALSE)
write.csv(score_summary, "tables/imm_universe/imm_program_scores_by_time_and_subcluster.csv", row.names = FALSE)
write.csv(imm_time_markers, "tables/imm_universe/imm_24hr_vs_0hr_markers.csv")


# Some extra stuff: 08/07/26 

DimPlot(imm_obj, 
        reduction = "umap",
        group.by="man_imm_sub_anno", 
        split.by = "treatment", 
        label = T, 
        repel = T, 
        ncol = 2,
        label.size = 2) + 
    NoLegend() + 
    coord_fixed(ratio = 1)

DimPlot(imm_obj, 
        reduction = "umap",
        group.by="man_imm_sub_anno", 
        split.by = "hour", 
        label = T, 
        repel = T, 
        ncol = 2,
        label.size = 2) + 
    NoLegend() + 
    coord_fixed(ratio = 1)

# subset imm_obj by donor and plot annotated clusters split by treatment
# Sohws some donors have profound gains of heat_shock_stressed_imm

donor_plot_list <- list()

for(don in sort(unique(imm_obj@meta.data$donor))) {
    
    donor <- subset(imm_obj, subset = donor == don)
    
    myPlot<- DimPlot(donor, 
                     reduction = "umap",
                     group.by="man_imm_sub_anno", 
                     split.by = "treatment", 
                     label = T, 
                     repel = T, 
                     ncol = 2,
                     label.size = 2) + 
        NoLegend() + 
        coord_fixed(ratio = 1) +
        labs(title = don)
    
    donor_plot_list[[don]] <- myPlot
    # 
    
}

wrap_plots(donor_plot_list, ncol = 3)

# or without using list and writing to list, just print each one in loop
# and add to powerpnt......


# Followup from meeting 01/06/26 with LD

# How univerasl are the SPP1, CLU and heatshock expression. Are they truly
# limited to the clusters as annotated by EML

# Highlight some of the clusters to see where they are above other celltypes
imm_obj <- qread("data/imm_obj.qs")

d1 <- DimPlot(imm_obj, 
              cells.highlight = WhichCells(imm_obj, idents = "high_mito_SPP1+_PT"),  
              cols = "grey65", cols.highlight = "steelblue4", pt.size = 0.4, alpha = 0.5) + 
    coord_fixed(ratio = 1) + 
    ggtitle(paste("Cluster", "high_mito_SPP1+_PT", sep = ": ")) +
    NoLegend()

d2 <- DimPlot(imm_obj, 
              cells.highlight = WhichCells(imm_obj, idents = "high_mito_inflammatory_PT"),  
              cols = "grey65", cols.highlight = "steelblue4", pt.size = 0.4, alpha = 0.5) + 
    coord_fixed(ratio = 1) + 
    ggtitle(paste("Cluster", "high_mito_inflammatory_PT", sep = ": ")) +
    NoLegend()

d3 <- DimPlot(imm_obj, 
              cells.highlight = WhichCells(imm_obj, idents = "CLU+_injured_PT"),  
              cols = "grey65", cols.highlight = "steelblue4", pt.size = 0.4, alpha = 0.5) + 
    coord_fixed(ratio = 1) + 
    ggtitle(paste("Cluster", "CLU+_injured_PT", sep = ": ")) +
    NoLegend()

wrap_plots(d1, d2, d3) + 
    plot_annotation(title = "DimPlot of stressed clusters",
                    theme = theme(plot.title = element_text(hjust = 0.5))
    )
#`plots/imm_universe/dimplot_of_stressed_clusters.png`

# Look at genes CLU, SPP1 and a representative HSP
p <- FeaturePlot(imm_obj, features = c("CLU", "SPP1", "HSP90AA1"), combine = FALSE, cols = c("grey75", "steelblue4"))
wrap_plots(lapply(p, function(x) x + coord_fixed())) +
    plot_annotation(title = "FeaturePlots of key annotation genes") &
    theme(plot.title = element_text(hjust = 0.5))
#`plots/imm_universe/featureplots_of_stress_genes_CLU_SPP1_HSP90AA1.png`