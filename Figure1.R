library(Seurat)
library(SeuratDisk)
library(UCell)
library(destiny)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(ggsci)
library(scales)
library(tidyverse)
library(ggsignif)
library(patchwork)

set.seed(123)

# ---- Paths -------------------------------------------------------------------
root <- ""

kpmp_file     <- file.path(root, "KPMP_cells.h5Seurat")
multiome_file <- file.path(root, "seurat_object_multiome.rds")
out_dir       <- path.expand("~/Desktop")   # all figures are saved here
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

kpmp     <- LoadH5Seurat(kpmp_file)
multiome <- readRDS(multiome_file)

# Save helper: Fig1<panel>_<name>.pdf (size in cm; scale = 0.5 as in the original)
save_fig <- function(plot, panel, name, width, height, scale = 0.5) {
  ggsave(filename = file.path(out_dir, sprintf("Fig1%s_%s.pdf", panel, name)),
         plot = plot, scale = scale, width = width, height = height, units = "cm")
}

# Shared colours
cols_disease <- c("Reference" = "#B0B0B0", "AKI" = "#A52A2A", "CKD" = "#4682B4")
cols_uuo     <- c("Control" = "#B0B0B0", "UUO" = "red4")


# =============================================================================
# Fig 1A - UMAP of human kidney (KPMP) cells by cell type
# =============================================================================
p <- DimPlot(kpmp, group.by = "subclass.l1", label = TRUE, raster = TRUE) +
  scale_color_manual(values = c(
    "#4C72B0", "#55A868", "#C44E52", "#8172B2",
    "#CCB974", "#64B5CD", "#E377C2", "#F1A340",
    "#998EC3", "#F0E442", "#E41A1C", "#A6CEE3"
  )) + NoAxes() + ggtitle("")
save_fig(p, "A", "KPMP_celltypes", width = 24, height = 18)


# =============================================================================
# Fig 1B - Same UMAP coloured by sample type (Reference / AKI / CKD)
# =============================================================================
p <- DimPlot(kpmp, group.by = "diseasetype", label = FALSE, raster = TRUE) +
  scale_color_manual(values = cols_disease) + NoAxes() + ggtitle("")
save_fig(p, "B", "KPMP_sample_type", width = 24, height = 18)


# =============================================================================
# Fig 1C - CD47 expression in PT, TAL and DCT/CNT by sample type (KPMP)
# Per-donor mean of log-normalised expression (donor x cell type >= 30 cells)
# =============================================================================
kpmp$tissue.subclass <- paste(kpmp$diseasetype, kpmp$subclass.l1, sep = "-")
kpmp <- subset(kpmp, subset = diseasetype %in% c("AKI", "CKD", "Reference"))
Idents(kpmp) <- kpmp$tissue.subclass

kpmp_subset <- subset(kpmp, subset = subclass.l1 %in% c("PT", "TAL", "DCT/CNT"))
kpmp_subset <- NormalizeData(kpmp_subset)

expr_data <- FetchData(kpmp_subset, vars = c("CD47", "tissue.subclass", "donor_id"))
colnames(expr_data) <- c("Expression", "TissueSubclass", "Patient")

plot_data <- expr_data %>%
  group_by(TissueSubclass, Patient) %>%
  mutate(CellCount = n()) %>%
  ungroup() %>%
  filter(CellCount >= 30) %>%
  group_by(TissueSubclass, Patient) %>%
  summarise(Expression = mean(Expression), .groups = "drop") %>%
  separate(TissueSubclass, into = c("Condition", "CellType"), sep = "-", extra = "merge")

plot_data$CellType  <- factor(plot_data$CellType,  levels = c("PT", "TAL", "DCT/CNT"))
plot_data$Condition <- factor(plot_data$Condition, levels = c("Reference", "AKI", "CKD"))

p <- ggplot(plot_data, aes(x = Condition, y = Expression, fill = Condition)) +
  geom_violin(alpha = 0.6, color = NA, scale = "width") +
  geom_point(position = position_jitter(width = 0.1), size = 1, alpha = 0.8) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.7, color = "black", fatten = 1) +
  facet_wrap(~CellType, scales = "free") +
  scale_fill_manual(values = cols_disease) +
  ggsignif::geom_signif(comparisons = list(c("Reference", "AKI"), c("Reference", "CKD")),
                        map_signif_level = TRUE, textsize = 3,
                        step_increase = 0.12, tip_length = 0.02) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = expression(italic(CD47)~"(Log-normalised expression)")) +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        legend.position = "top", legend.title = element_blank())
save_fig(p, "C", "CD47_expression_KPMP", width = 24, height = 16)


# =============================================================================
# Fig 1D - UMAP of mouse multiome (snRNA/ATAC) cells by cell type;
#          the PT cluster is boxed manually in the final figure
# =============================================================================
purples <- pal_material("deep-purple", alpha = 0.5)(10)
blues <- pal_material("blue", alpha = 0.5)(10)
indigos <- pal_material("indigo", alpha = 0.5)(10)
reds <- pal_material("red", alpha = 0.5)(10)
greens <- pal_material("green", alpha = 0.5)(10)
oranges <- pal_material("orange", alpha = 0.5)(10)
blue_greys <- pal_material("blue-grey", alpha = 0.5)(10)
light_blues <- pal_material("light-blue", alpha = 0.5)(10)
greys <- pal_material("grey", alpha = 0.5)(10)
browns <- pal_material("brown", alpha = 0.5)(10)
pinks <- pal_material("pink", alpha = 0.5)(10)

colours_multiome_lvl1 <- c('TAL' = indigos[5],  'T Cell' = browns[7],
                           'Myeloid Cell' = oranges[8], 'Endothelia' = reds[5],
                           'PT' = purples[5],   'IC-B' = greens[3],
                           'IC-A' = greens[7],  'CNT' = blues[5],
                           'B Cell' = pinks[5], 'DCT' = blues[9],
                           'PC' = blues[2],     'Interstitium' = light_blues[3],
                           'PEC' = greys[6],    'ATL' = blue_greys[2],
                           'Podocyte' = greys[8], 'DTL' = blue_greys[4])

p <- DimPlot(multiome, group.by = "Annotation.Lvl1", label = TRUE,
             reduction = "umap_gex", raster = TRUE) +
  scale_color_manual(values = colours_multiome_lvl1) + NoAxes() + ggtitle("")
save_fig(p, "D", "multiome_celltypes", width = 26, height = 20)


# =============================================================================
# Fig 1E - Pseudotime of proximal tubule (PT) cells (diffusion map)
# =============================================================================
multiome_pt <- subset(multiome, subset = Annotation.Lvl1 %in% c("PT"))
dr <- multiome_pt@reductions[["umap_wnn"]]
multiome_pt <- CreateSeuratObject(counts = multiome_pt@assays$RNA@counts,
                                  meta.data = multiome_pt@meta.data)
multiome_pt@reductions[["umap"]] <- dr
multiome_pt <- SCTransform(multiome_pt, vst.flavor = "v2")
multiome_pt <- RunPCA(multiome_pt, npcs = 100)

multiome_pt$celltype <- multiome_pt$Annotation.Lvl2
multiome_pt$celltype[multiome_pt$celltype == "PT S1"] <- "S1"
multiome_pt$celltype[multiome_pt$celltype == "PT S2"] <- "S2"
multiome_pt$celltype[multiome_pt$celltype == "PT S3"] <- "S3"
multiome_pt$celltype[multiome_pt$celltype == "PT Injured"] <- "Altered"
multiome_pt$celltype[multiome_pt$celltype == "PT Inflammatory"] <- "Altered"

# Diffusion map on the first 50 PCs; DPT rooted at cell index 2746
pca <- as.data.frame(t(multiome_pt@reductions[["pca"]]@cell.embeddings))
colnames(pca) <- multiome_pt$Annotation.Lvl2

dm  <- DiffusionMap(t(pca[1:50, ]))
dpt <- DPT(dm, tips = c(2746))

dr <- multiome_pt@reductions[["umap"]]
dr@cell.embeddings[, 1] <- as.numeric(dm$DC1) * 100
dr@cell.embeddings[, 2] <- as.numeric(dm$DC2) * 100
dr@key <- "DC_"
colnames(dr@cell.embeddings) <- c("DC_1", "DC_2")
multiome_pt@reductions[["DM"]] <- dr

multiome_pt$pseudotime <- (rank(dpt$dpt) / length(dpt$dpt))
multiome_pt$pseudotime <- (-multiome_pt$pseudotime) + 1

p <- FeaturePlot(multiome_pt, reduction = "DM", features = "pseudotime",
                 order = TRUE, pt.size = 0.2) +
  scale_color_gradientn(colors = c("grey80", "#CF7D51", "#4234CF")) +
  NoAxes() + ggtitle("Pseudotime")
save_fig(p, "E", "PT_pseudotime", width = 24, height = 18)


# =============================================================================
# Fig 1F - Senescence signature scores (UCell, z-scored) along pseudotime
# =============================================================================
sen_mayo <- c('ACVR1B', 'ANG', 'ANGPT1', 'ANGPTL4', 'AREG', 'AXL', 'BEX3', 'BMP2', 'BMP6', 'C3', 'CCL1', 'CCL13', 'CCL16', 'CCL2', 'CCL20', 'CCL24', 'CCL26', 'CCL3', 'CCL3L1', 'CCL4', 'CCL5', 'CCL7', 'CCL8', 'CD55', 'CD9', 'CSF1', 'CSF2', 'CSF2RB', 'CST4', 'CTNNB1', 'CTSB', 'CXCL1', 'CXCL10', 'CXCL12', 'CXCL16', 'CXCL2', 'CXCL3', 'CXCL8', 'CXCR2', 'DKK1', 'EDN1', 'EGF', 'EGFR', 'EREG', 'ESM1', 'ETS2', 'FAS', 'FGF1', 'FGF2', 'FGF7', 'GDF15', 'GEM', 'GMFG', 'HGF', 'HMGB1', 'ICAM1', 'ICAM3', 'IGF1', 'IGFBP1', 'IGFBP2', 'IGFBP3', 'IGFBP4', 'IGFBP5', 'IGFBP6', 'IGFBP7', 'IL10', 'IL13', 'IL15', 'IL18', 'IL1A', 'IL1B', 'IL2', 'IL32', 'IL6', 'IL6ST', 'IL7', 'INHA', 'IQGAP2', 'ITGA2', 'ITPKA', 'JUN', 'KITLG', 'LCP1', 'MIF', 'MMP1', 'MMP10', 'MMP12', 'MMP13', 'MMP14', 'MMP2', 'MMP3', 'MMP9', 'NAP1L4', 'NRG1', 'PAPPA', 'PECAM1', 'PGF', 'PIGF', 'PLAT', 'PLAU', 'PLAUR', 'PTBP1', 'PTGER2', 'PTGES', 'RPS6KA5', 'SCAMP4', 'SELPLG', 'SEMA3F', 'SERPINB4', 'SERPINE1', 'SERPINE2', 'SPP1', 'SPX', 'TIMP2', 'TNF', 'TNFRSF10C', 'TNFRSF11B', 'TNFRSF1A', 'TNFRSF1B', 'TUBGCP2', 'VEGFA', 'VEGFC', 'VGF', 'WNT16', 'WNT2')
reactome_sen <- c("CDC27", "E2F2", "SCMH1", "MRE11", "MAP2K3", "MAPK9", "ANAPC4", "MAP2K4", "MAP4K4", "RPS6KA2", "UBE2D1", "EED", "MAP2K7", "TNRC6C", "MAPKAPK5", "ANAPC5", "TNRC6A", "TINF2", "AGO1", "CDC23", "CABIN1", "MAPK1", "HIRA", "TNRC6B", "E2F1", "RBBP7", "MAPK3", "ACD", "NBN", "CCNE1", "FZR1", "ERF", "CDK6", "H2AZ2", "EZH2", "MAPK8", "UBE2S", "MAP2K6", "NFKB1", "MAPK10", "ANAPC15", "CDKN1B", "PHC1", "ASF1A", "MAPK14", "E2F3", "LMNB1", "RAD50", "TFDP2", "MAPKAPK3", "IL1A", "RPS6KA1", "UBN1", "RNF2", "CDKN2C", "CDK2", "H1-3", "H1-1", "H2BC11", "CDKN1A", "ID1", "AGO3", "POT1", "CDKN2D", "CDC16", "H3-3B", "KDM6B", "TERF2", "CCNA1", "PHC2", "AGO4", "ETS1", "CDK4", "MDM2", "IL6", "TXN", "HMGA1", "RB1", "MINK1", "TP53", "ANAPC11", "CBX8", "CBX4", "RPS27A", "CCNA2", "H2BC1", "TERF1", "CDKN2B", "CDKN2A", "ATM", "HMGA2", "UBC", "VENTX", "ANAPC1", "TNIK", "MOV10", "ETS2", "H2BC5", "H4C8", "RBBP4", "MAPKAPK2", "H3-3A", "IGFBP7", "ANAPC10", "ANAPC16", "MAPK7", "TERF2IP", "H3-4", "BMI1", "H1-4", "STAT3", "CXCL8", "UBE2E1", "UBB", "FOS", "IFNB1", "CEBPB", "KAT5", "RELA", "PHC3", "CBX2", "UBE2C", "CCNE2", "ANAPC2", "CDC26", "RPS6KA3", "JUN", "SUZ12", "H2AC6", "H2BC4", "EHMT1", "EP400", "H3C13", "CBX6", "H2AC20", "H1-5", "H2BC21", "H2BC13", "MAPK11", "SP1", "H1-2", "H2AX", "H1-0", "ANAPC7", "H2AC7", "H2BC26", "H4C3", "H3C12", "H4C11", "H3C4", "MAP3K5", "H4C16", "H2BC12", "TFDP1", "MDM4", "H3C14", "H3C15", "RING1", "EHMT2", "UBA52", "H2BC15", "H2BC12L", "H2AJ", "H4C15", "H4C14", "H4C12", "H2BC14", "H2BC8", "H3C8", "H2AB1", "H2BC6", "H4C6", "H2BC17", "H3C6", "H4C13", "H3C11", "H2BC9", "H3C1", "H4C9", "H2AC14", "H2BC3", "H4C5", "H2AC8", "H4C4", "H2BC7", "H3C7", "H2AC4", "H2BC10", "H4C1", "H4C2", "H3C10", "RPS6KA1", "E2F2", "MIR24-2", "MIR24-1", "TINF2", "H3-4", "H2BC26", "H3C2", "H3C3", "H2AC18", "H2AC19")

multiome_pt <- AddModuleScore_UCell(multiome_pt, features = list("sen_mayo" = sen_mayo),
                                    chunk.size = 8000, ncores = 10, name = "")
multiome_pt <- AddModuleScore_UCell(multiome_pt, features = list("reactome_cellular_senescence" = reactome_sen),
                                    chunk.size = 8000, ncores = 10, name = "")

df_long <- FetchData(multiome_pt, vars = c("pseudotime", "sen_mayo", "reactome_cellular_senescence")) %>%
  pivot_longer(cols = c("sen_mayo", "reactome_cellular_senescence"),
               names_to = "Score", values_to = "Value") %>%
  group_by(Score) %>%
  mutate(Value_z = as.numeric(scale(Value))) %>%
  ungroup()

p <- ggplot(df_long, aes(x = pseudotime, y = Value_z, color = Score)) +
  geom_smooth(method = "loess", se = TRUE, linewidth = 1.5, span = 0.4) +
  scale_color_manual(values = c("sen_mayo" = "#9E58D6",
                                "reactome_cellular_senescence" = "#3CA54D")) +
  labs(x = "Pseudotime", y = "Signature score", color = NULL) +
  theme_bw() +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.background = element_blank())
save_fig(p, "F", "senescence_scores", width = 12, height = 12)


# =============================================================================
# Fig 1G - Control vs UUO cells along pseudotime, with CD47, CCL2 and CDKN1A
#          expression (scaled; density = expression-weighted cell density)
# =============================================================================
set.seed(123)

# Upper: distribution of Control / UUO cells
df <- data.frame(pseudotime = multiome_pt$pseudotime, Condition = multiome_pt$Condition)
df$Condition <- factor(df$Condition, levels = c("UUO", "Control"))

p_cond <- ggplot(df, aes(x = pseudotime, y = Condition, fill = Condition)) +
  geom_violin(scale = "width", alpha = 0.3, color = NA) +
  geom_jitter(aes(color = Condition), height = 0.1, alpha = 0.2, size = 0.3) +
  scale_fill_manual(values = cols_uuo) +
  scale_color_manual(values = cols_uuo) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(legend.position = "none", axis.text.x = element_blank(),
        panel.grid = element_blank())

# Lower: one density + one expression strip per gene
gene_track <- function(gene) {
  d <- FetchData(multiome_pt, vars = c("pseudotime", gene))
  colnames(d)[2] <- "expr"
  d <- d[order(d$expr), ]
  d$expr_z    <- as.numeric(scale(d$expr))
  d$y_jitter  <- jitter(rep(1, nrow(d)), amount = 0.15)

  dens <- density(d$pseudotime, weights = d$expr / sum(d$expr),
                  bw = "nrd0", from = 0, to = 1)
  dens_df <- data.frame(x = dens$x, y = dens$y / max(dens$y))

  p_dens <- ggplot(dens_df, aes(x = x, y = y)) +
    geom_area(fill = "grey30", alpha = 0.3) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()

  p_strip <- ggplot(d, aes(x = pseudotime, y = y_jitter, color = expr_z)) +
    geom_point(size = 0.1, alpha = 0.6) +
    scale_color_gradientn(colors = c("grey80", "navy"), limits = c(-1, 1),
                          oob = scales::squish, name = "Scaled\nexpression") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = gene) +
    theme_minimal() +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          axis.title.y = element_text(face = "italic", angle = 0, vjust = 0.5))

  p_dens / p_strip + plot_layout(heights = c(1, 1.2))
}

p <- wrap_plots(p_cond, gene_track("CD47"), gene_track("CCL2"), gene_track("CDKN1A"),
                ncol = 1, heights = c(1.2, 2.2, 2.2, 2.2), guides = "collect")
save_fig(p, "G", "pseudotime_dynamics", width = 20, height = 22)


# =============================================================================
# Fig 1H - CD47 in tubular epithelia; each segment shown healthy vs injured
# =============================================================================
multiome$class <- as.character(multiome$Annotation.Lvl2)
multiome$class[multiome$class %in% c("PT S1", "PT S2", "PT S3")] <- "PT"   # was 'PT S1' x3 in the original
multiome$class[multiome$class == "PT Inflammatory"]  <- "PT Injured"
multiome$class[multiome$class == "TAL Inflammatory"] <- "TAL Injured"
multiome$class[multiome$class %in% c("cTAL1", "cTAL2", "mTAL")] <- "TAL"
multiome$class[multiome$class %in% c("DCT1", "DCT2")] <- "DCT"

epi_levels <- c("PT", "PT Injured", "TAL", "TAL Injured",
                "DCT", "DCT Injured", "CNT", "CNT Injured")
multiome_subset <- subset(multiome, subset = class %in% epi_levels)
Idents(multiome_subset) <- factor(multiome_subset$class, levels = rev(epi_levels))

p <- DotPlot(multiome_subset, features = "CD47", idents = epi_levels,
             scale.min = 0, scale.max = 25, cols = c("grey80", "navy")) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(face = "italic"))
save_fig(p, "H", "CD47_dotplot", width = 20, height = 16)


# =============================================================================
# Fig 1I - STRING network of CD47 and its interactors
# Made on string-db.org (not in R) with the gene list below, which is also
# the input for panel J.
# =============================================================================
string_genes <- c("CD47", "SIRPA", "SIRPB1", "SIRPG", "THBS1", "THBS2", "THBS3",
                  "THBS4", "COMP", "LGALS9C", "RETREG3")


# =============================================================================
# Fig 1J - GO biological process enrichment of the CD47 network
# =============================================================================
to_entrez <- function(symbols) {
  unique(bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
              OrgDb = org.Hs.eg.db)$ENTREZID)
}

ego  <- enrichGO(to_entrez(string_genes), OrgDb = org.Hs.eg.db, ont = "BP",
                 pAdjustMethod = "BH", readable = TRUE)
slim <- clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)

write.csv(as.data.frame(ego),  file.path(out_dir, "Fig1J_GOBP_full.csv"), row.names = FALSE)
write.csv(as.data.frame(slim), file.path(out_dir, "Fig1J_GOBP_simplified.csv"), row.names = FALSE)

ratio <- function(x) sapply(strsplit(x, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))
go <- as.data.frame(slim)
go$GeneRatio <- ratio(go$GeneRatio)
go$Fold      <- go$GeneRatio / ratio(go$BgRatio)
go$logFDR    <- -log10(go$p.adjust)

go_top <- head(go[order(-go$GeneRatio, go$p.adjust), ], 5)
print(go_top[, c("ID", "Description", "Count", "GeneRatio", "Fold", "p.adjust")])

go_top$label <- sapply(go_top$Description, function(t) {
  t <- paste0(toupper(substr(t, 1, 1)), substring(t, 2))
  paste(strwrap(t, 24), collapse = "\n")
})
go_top <- go_top[order(go_top$Fold), ]
go_top$label <- factor(go_top$label, levels = go_top$label)

p <- ggplot(go_top, aes(x = Fold, y = label, fill = logFDR)) +
  geom_col(colour = "black", linewidth = 0.7, width = 0.85) +
  scale_fill_gradient(low = "#F2F0F7", high = "#451A80", limits = c(0, NA),
                      name = expression(-log[10](FDR))) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = "Fold enrichment", y = NULL) +
  theme_classic(base_size = 13)
save_fig(p, "J", "GOBP_enrichment", width = 12.7, height = 6.35, scale = 1)


# =============================================================================
# Fig 1K - CD47 (tubule segment) x SIRPA (immune cell type) interaction score
# score = mean CD47 in sender segment x mean SIRPA in receiver cell type
# =============================================================================
select <- dplyr::select
rename <- dplyr::rename
slice  <- dplyr::slice

multiome$Annotation.Lvl2 <- as.character(multiome$Annotation.Lvl2)
DefaultAssay(multiome) <- "RNA"
multiome <- NormalizeData(multiome)

seg_map <- tribble(
  ~lvl2,              ~segment,
  "PT S1",            "PT",
  "PT S2",            "PT",
  "PT S3",            "PT",
  "PT Injured",       "PT",
  "PT Inflammatory",  "PT",
  "cTAL1",            "TAL",
  "cTAL2",            "TAL",
  "mTAL",             "TAL",
  "Macula Densa",     "TAL",
  "TAL Injured",      "TAL",
  "TAL Inflammatory", "TAL",
  "DCT1",             "DCT",
  "DCT2",             "DCT",
  "DCT Injured",      "DCT",
  "CNT",              "CNT",
  "CNT Injured",      "CNT"
)
seg_levels <- c("PT", "TAL", "DCT", "CNT")
min_cells  <- 10

tub_meta <- multiome@meta.data %>%
  rownames_to_column("cell") %>%
  mutate(lvl2 = Annotation.Lvl2) %>%
  inner_join(seg_map, by = "lvl2")

tubule <- subset(multiome, cells = tub_meta$cell)
tubule$segment <- tub_meta$segment[match(colnames(tubule), tub_meta$cell)]
tubule$segment <- factor(tubule$segment, levels = seg_levels)

immune_lvl1 <- c("Myeloid Cell", "T Cell", "B Cell")

receiver_levels <- tribble(
  ~receiver,                 ~group,
  "CD14 Monocyte",           "Myeloid",
  "CD16 Monocyte",           "Myeloid",
  "Monocyte Transitioning",  "Myeloid",
  "Macrophage Resident",     "Myeloid",
  "Macrophage Activated",    "Myeloid",
  "Macrophage HIF1A+",       "Myeloid",
  "cDC1",                    "Myeloid",
  "cDC2",                    "Myeloid",
  "cDC CCR7+",               "Myeloid",
  "pDC",                     "Myeloid",
  "Mast Cell",               "Myeloid",
  "Treg",                    "T cell",
  "Naïve Th Cell",           "T cell",
  "Effector Th Cell",        "T cell",
  "Naïve Tc Cell",           "T cell",
  "Effector Tc Cell",        "T cell",
  "MAIT",                    "T cell",
  "NKT Cell",                "T cell",
  "Naïve B Cell",            "B cell",
  "Memory B Cell",           "B cell",
  "Plasma Cell",             "B cell"
)

immune <- subset(multiome, subset = Annotation.Lvl1 %in% immune_lvl1)
receiver <- FetchData(immune, vars = c("SIRPA", "Annotation.Lvl2")) %>%
  group_by(receiver = Annotation.Lvl2) %>%
  summarise(n = n(), SIRPA_mean = mean(SIRPA), .groups = "drop") %>%
  filter(n >= min_cells) %>%
  inner_join(receiver_levels, by = "receiver")

sender_seg <- FetchData(tubule, vars = c("CD47", "segment")) %>%
  group_by(segment) %>%
  summarise(n = n(), CD47_mean = mean(CD47), .groups = "drop") %>%
  filter(n >= min_cells)

score_seg <- sender_seg %>%
  select(segment, CD47_mean) %>%
  crossing(receiver %>% select(receiver, group, SIRPA_mean)) %>%
  mutate(score = CD47_mean * SIRPA_mean)

score_seg$segment  <- factor(score_seg$segment, levels = rev(seg_levels))   # PT on top
score_seg$receiver <- factor(score_seg$receiver, levels = receiver_levels$receiver)
score_seg$group    <- factor(score_seg$group, levels = c("Myeloid", "T cell", "B cell"))

p_dot <- ggplot(score_seg, aes(x = receiver, y = segment, size = score, colour = score)) +
  geom_point() +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_colour_gradientn(colours = c("grey80", "navy"), name = "Interaction\nscore") +
  scale_size_continuous(range = c(0.5, 6), name = "Interaction\nscore") +
  guides(colour = guide_colourbar(order = 1), size = guide_legend(order = 2)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    axis.text.y = element_text(size = 11),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95", colour = NA),
    strip.text = element_text(face = "bold"),
    legend.box = "vertical",
    legend.spacing.y = unit(0.4, "cm"),
    legend.key.size = unit(0.45, "cm"),
    legend.text = element_text(size = 9),
    legend.margin = margin(l = 10),
    plot.margin = margin(t = 10, r = 20, b = 20, l = 12)
  )
save_fig(p_dot, "K", "CD47_SIRPA_interaction_dotplot", width = 38, height = 18)


# =============================================================================
# Fig 1L - CD47-SIRPA interaction score per tubule segment, Control vs UUO
# (myeloid receivers only; SIRPA is a myeloid receptor)
# =============================================================================
myeloid_receiver <- receiver %>% filter(group == "Myeloid")
tubule$Condition <- as.character(tubule$Condition)

sender_cond <- FetchData(tubule, vars = c("CD47", "segment", "Condition")) %>%
  filter(Condition %in% c("Control", "UUO")) %>%
  group_by(segment, Condition) %>%
  summarise(n = n(), CD47_mean = mean(CD47), .groups = "drop") %>%
  filter(n >= min_cells)

score_cond <- sender_cond %>%
  select(segment, Condition, CD47_mean) %>%
  crossing(myeloid_receiver %>% select(receiver, SIRPA_mean)) %>%
  mutate(score = CD47_mean * SIRPA_mean) %>%
  group_by(segment, Condition) %>%
  summarise(score = mean(score), .groups = "drop")

score_cond$segment   <- factor(score_cond$segment, levels = rev(seg_levels))   # PT on top
score_cond$Condition <- factor(score_cond$Condition, levels = c("Control", "UUO"))

p_dumbbell <- ggplot(score_cond, aes(x = score, y = segment, group = segment)) +
  geom_line(colour = "grey85", linewidth = 1.2) +
  geom_point(aes(colour = Condition), size = 5, alpha = 0.75) +
  scale_colour_manual(values = cols_uuo) +
  labs(x = "Interaction score (CD47 x SIRPA)", y = NULL, colour = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 10, margin = margin(t = 10)),
    plot.margin = margin(t = 8, r = 20, b = 15, l = 20)
  )
save_fig(p_dumbbell, "L", "CD47_SIRPA_interaction_condition", width = 20, height = 14)


# ---- Reproducibility ---------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "Fig1_sessionInfo.txt"))
