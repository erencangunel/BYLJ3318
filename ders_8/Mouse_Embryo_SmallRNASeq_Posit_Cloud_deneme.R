# ==============================================================================
# R İLE BİYOİNFORMATİK DERSİ: SMALL RNA-SEQ (miRNA-SEQ) UÇTAN UCA İŞ AKIŞI (v2)
# Model: Fare Embriyonik Gelişimi (Blastula E3.5 -> Gastrula E6.5 -> Neurula E8.0 -> Somite E9.5)
# Örneklem: 4 Gelişim Evresi x 6 Biyolojik Replika = 24 Örnek (600 miRNA + 400 Eşleştirilmiş mRNA)
# ==============================================================================

# ------------------------------------------------------------------------------
# BÖLÜM 0: UPSTREAM (HAM FASTQ -> COUNT MATRİSİ) BASH / CLI İŞ AKIŞI REFERANSI
# (Bu blok R'da çalıştırılmaz; Linux/HPC sunucuda count matrisinin nasıl üretildiğini gösterir)
# ------------------------------------------------------------------------------
# 1) Ham Okuma Kalite Kontrolü:
#    fastqc raw_fastq/*.fastq.gz -o qc_raw/
#    multiqc qc_raw/ -o qc_raw/
#
# 2) 3' Adaptör Kesimi ve Uzunluk Filtreleme (Small RNA-Seq'te KRİTİK ADIM: 18-26 nt):
#    cutadapt -a TGGAATTCTCGGGTGCCAAGG -m 18 -M 26 -q 20 \
#      -o trimmed/Blast_Rep1_trim.fastq.gz raw_fastq/Blast_Rep1.fastq.gz
#
# 3) miRBase / Referans Genoma Hizalama ve Sayım (nf-core/smrnaseq veya miRDeep2):
#    nextflow run nf-core/smrnaseq -profile docker \
#      --input samplesheet.csv --genome GRCm39 --mirtrace_species mmu --outdir results/
#    # Alternatif: bowtie -n 0 -l 18 --best --strata -m 5 mmu_mature_miRNA ...
# ------------------------------------------------------------------------------

# Gerekli R / Bioconductor Paketlerinin Kurulumu (Kurulu değilse yorum satırlarını kaldırın):
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("DESeq2", "apeglm", "multiMiR", "clusterProfiler", "org.Mm.eg.db", "enrichplot"))
# install.packages(c("ggplot2", "ggrepel", "pheatmap", "dplyr", "ggalluvial", "fmsb",
#                    "igraph", "ggraph", "tidygraph", "RColorBrewer"))

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(dplyr)
library(ggalluvial)
library(fmsb)
library(igraph)
library(ggraph)
library(tidygraph)
library(RColorBrewer)

# CSV'leri çalışma dizininde tutun. Çıktılar bu alt klasöre yazılır.
out_dir <- "SmallRNASeq_Sonuclari"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

save_plot <- function(filename, plot, width = 10, height = 7) {
  ggsave(file.path(out_dir, filename), plot = plot, width = width, height = height,
         dpi = 200, bg = "white")
}

save_base_plot <- function(filename, draw, width = 10, height = 7) {
  grDevices::png(file.path(out_dir, filename), width = width, height = height,
                 units = "in", res = 200, bg = "white")
  on.exit(grDevices::dev.off())
  draw()
}

# ==============================================================================
# ADIM 1: COUNT MATRİSLERİ VE METADATA YÜKLEME + BÜTÜNLÜK KONTROLÜ
# ==============================================================================
mir_counts  <- as.matrix(read.csv("Mouse_Embryo_miRNA_Counts.csv", row.names = 1, check.names = FALSE))
mrna_counts <- as.matrix(read.csv("Mouse_Embryo_mRNA_Counts.csv",  row.names = 1, check.names = FALSE))
meta_df     <- read.csv("Mouse_Embryo_Metadata.csv", stringsAsFactors = FALSE)
rownames(meta_df) <- meta_df$SampleID
meta_df$Stage <- factor(meta_df$Stage, levels = c("Blastula", "Gastrula", "Neurula", "Somite"))
meta_df$Batch <- factor(meta_df$Batch)
stage_colors <- c(Blastula = "#1b9e77", Gastrula = "#7570b3",
                  Neurula = "#d95f02", Somite = "#e7298a")
stage_labels <- c("Blastula (E3.5)", "Gastrula (E6.5)", "Neurula (E8.0)", "Somite (E9.5)")

# Örnek isimlerinin count matrisi ve metadata arasında birebir eşleştiğini doğrula
stopifnot(all(colnames(mir_counts) == rownames(meta_df)))
stopifnot(all(colnames(mrna_counts) == rownames(meta_df)))

cat("Toplam miRNA sayısı:", nrow(mir_counts), "| Toplam Örnek:", ncol(mir_counts), "\n")
cat("Kütüphane büyüklükleri (Toplam okuma özeti):\n")
print(summary(colSums(mir_counts)))

# ==============================================================================
# ADIM 2: DESeq2 MODELİ, FİLTRELEME, WALD TESTİ + LFC SHRINKAGE VE LRT
# ==============================================================================
dds_mir <- DESeqDataSetFromMatrix(countData = mir_counts, colData = meta_df, design = ~ Stage)

# Ön Filtreleme: En az 6 örnekte (1 grup büyüklüğü) 10 ve üzeri okumaya sahip miRNA'lar
keep_mir <- rowSums(counts(dds_mir) >= 10) >= 6
dds_mir  <- dds_mir[keep_mir, ]
cat("Filtreleme sonrası aktif miRNA sayısı:", nrow(dds_mir), "\n")

# 2A. Standart DESeq2 (İkili Karşılaştırmalar için Wald Testi)
dds_mir <- DESeq(dds_mir)
resultsNames(dds_mir)

# Somite (E9.5) vs Blastula (E3.5) ham sonuçları
res_raw <- results(dds_mir, contrast = c("Stage", "Somite", "Blastula"), alpha = 0.05)
summary(res_raw)

# LFC Shrinkage (apeglm): Düşük okuma sayısına sahip miRNA'lardaki yapay log2FC şişmesini düzeltir
shrink_method <- if (requireNamespace("apeglm", quietly = TRUE)) "apeglm" else "normal"
res_shrunk <- lfcShrink(dds_mir, coef = "Stage_Somite_vs_Blastula", type = shrink_method)

# 2B. Gelişimsel Zaman Serisi Testi (Likelihood Ratio Test - LRT)
# Hangi miRNA'lar 4 evre boyunca genel olarak anlamlı değişim gösteriyor?
dds_lrt <- DESeq(dds_mir, test = "LRT", reduced = ~ 1)
res_lrt <- results(dds_lrt)
cat("4 gelişim evresi boyunca LRT ile anlamlı değişen miRNA sayısı (padj < 0.05):",
    sum(res_lrt$padj < 0.05, na.rm = TRUE), "\n")

# ==============================================================================
# ADIM 3: KALİTE KONTROL GÖRSELLEŞTİRMELERİ (PCA, SAMPLE DISTANCE, MA, VOLCANO)
# ==============================================================================
# Not: Small RNA-Seq'te özellik sayısı < 1000 olduğundan vst() yerine
#      varianceStabilizingTransformation() kullanılması önerilir.
vsd_mir <- varianceStabilizingTransformation(dds_mir, blind = FALSE)
vsd_mat <- assay(vsd_mir)

# 3A. PCA Grafiği
pca_feature_count <- min(500L, nrow(vsd_mat))
pca_data <- plotPCA(vsd_mir, intgroup = c("Stage", "Batch"),
                    ntop = pca_feature_count, returnData = TRUE)
pctVar   <- round(100 * attr(pca_data, "percentVar"), 1)

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Stage)) +
  geom_point(aes(shape = Batch), size = 3.8, alpha = 0.9) +
  stat_ellipse(aes(group = Stage, fill = Stage), geom = "polygon", alpha = 0.12, level = 0.90, show.legend = FALSE) +
  scale_color_manual(values = c("Blastula"="#1b9e77", "Gastrula"="#7570b3", "Neurula"="#d95f02", "Somite"="#e7298a")) +
  scale_fill_manual(values  = c("Blastula"="#1b9e77", "Gastrula"="#7570b3", "Neurula"="#d95f02", "Somite"="#e7298a")) +
  labs(title = "PCA: Fare Embriyo Gelişim Evrelerinde miRNA Profili",
       subtitle = sprintf("VST sonrası %d miRNA arasından varyansı en yüksek %d miRNA",
                          nrow(vsd_mat), pca_feature_count),
       x = paste0("PC1 (", pctVar[1], "% Varyans)"),
       y = paste0("PC2 (", pctVar[2], "% Varyans)")) +
  theme_bw(base_size = 12)
save_plot("01_miRNA_PCA.png", p_pca)

# 3B. Örnekler Arası Öklid Mesafe Isı Haritası (Sample-to-Sample Distance Heatmap)
sampleDists <- dist(t(vsd_mat))
sampleDistMatrix <- as.matrix(sampleDists)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         main = "Örnekler Arası Benzerlik Mesafe Haritası (Sample Distance)",
         filename = file.path(out_dir, "02_Sample_Distance_Heatmap.png"),
         width = 9, height = 8)

# 3C. MA Plot (Ham vs. Shrunken LFC Karşılaştırması)
save_base_plot("03_MA_Plot_Raw_vs_Shrunken.png", function() {
  par(mfrow = c(1, 2))
  plotMA(res_raw, ylim = c(-6, 6), main = "Ham log2 kat değişimi")
  abline(h = c(-1, 1), col = "dodgerblue", lty = 2)
  plotMA(res_shrunk, ylim = c(-6, 6), main = paste("Shrinkage:", shrink_method))
  abline(h = c(-1, 1), col = "dodgerblue", lty = 2)
}, width = 11, height = 5)

# 3D. Volcano Plot (Shrunken LFC ile)
res_df <- as.data.frame(res_shrunk)
res_df$miRNA <- rownames(res_df)
res_df <- res_df[!is.na(res_df$padj), ] %>%
  mutate(Regulation = case_when(
    padj < 0.05 & log2FoldChange > 1  ~ "Up-regulated",
    padj < 0.05 & log2FoldChange < -1 ~ "Down-regulated",
    TRUE                              ~ "Not Significant"
  ))

key_mirs <- c("mmu-miR-290a-5p", "mmu-miR-295-3p", "mmu-miR-302b-3p", "mmu-let-7a-5p",
              "mmu-miR-124-3p", "mmu-miR-1a-3p", "mmu-miR-133a-3p", "mmu-miR-206-3p", "mmu-miR-196a-5p")

volcano_colors <- c("Down-regulated" = "#2b5c8f", "Not Significant" = "grey75",
                    "Up-regulated" = "#d95f02")
volcano_points <- res_df %>%
  mutate(PlotY = -log10(pmax(padj, .Machine$double.xmin)))
label_lift <- 0.05 * diff(range(volcano_points$PlotY))
volcano_examples <- volcano_points %>%
  filter(miRNA %in% c("mmu-miR-302b-3p", "mmu-miR-206-3p")) %>%
  mutate(
    Label = sub("^mmu-", "", miRNA),
    LabelX = log2FoldChange - 1.6 * sign(log2FoldChange),
    LabelY = PlotY + label_lift
  )

p_volcano <- ggplot(volcano_points, aes(x = log2FoldChange, y = PlotY)) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
  geom_point(aes(color = Regulation), alpha = 0.55, size = 2.1) +
  geom_segment(
    data = volcano_examples,
    aes(x = LabelX, y = LabelY, xend = log2FoldChange, yend = PlotY),
    color = "grey15", linewidth = 0.65
  ) +
  geom_point(data = volcano_examples, aes(fill = Regulation), shape = 21,
             size = 5, stroke = 1.05, color = "black", show.legend = FALSE) +
  geom_label(data = volcano_examples, aes(x = LabelX, y = LabelY, label = Label),
             fill = "white", color = "grey10", fontface = "bold", size = 4) +
  scale_color_manual(
    values = volcano_colors, breaks = c("Down-regulated", "Not Significant", "Up-regulated"),
    labels = c("Azalan", "Her iki eşiği geçmeyen", "Artan")
  ) +
  scale_fill_manual(values = volcano_colors, guide = "none") +
  labs(title = "Somite (E9.5) ve Blastula (E3.5) miRNA ifadesi",
       subtitle = paste0("Artan: ", sum(res_df$Regulation == "Up-regulated"),
                         "   |   Azalan: ", sum(res_df$Regulation == "Down-regulated")),
       x = "log2 kat değişimi (Somite / Blastula)", y = "−log10(düzeltilmiş p)",
       color = NULL) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_plot("04_miRNA_Volcano.png", p_volcano)

# ==============================================================================
# ADIM 4: İLK 30 UP VE İLK 30 DOWN miRNA ISI HARİTASI (HEATMAP)
# ==============================================================================
top30_up   <- res_df %>% filter(padj < 0.05 & log2FoldChange > 1)  %>% arrange(desc(log2FoldChange)) %>% head(30)
top30_down <- res_df %>% filter(padj < 0.05 & log2FoldChange < -1) %>% arrange(log2FoldChange)       %>% head(30)

top60_mirs <- c(top30_up$miRNA, top30_down$miRNA)
mat_top60_scaled <- t(scale(t(vsd_mat[top60_mirs, ])))

annot_col <- data.frame(Stage = meta_df$Stage, Day = meta_df$EmbryonicDay, row.names = rownames(meta_df))
pheatmap(
  mat_top60_scaled,
  annotation_col = annot_col,
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  fontsize_row = 6.5,
  color = colorRampPalette(c("#2b5c8f", "white", "#d95f02"))(100),
  main = "İlk 30 Up ve İlk 30 Down miRNA İfade Profili (Z-Score)",
  filename = file.path(out_dir, "06_Top60_miRNA_Heatmap.png"), width = 10, height = 11
)

# ==============================================================================
# ADIM 5: SANKEY / ALLUVIAL DİYAGRAMI (miRNA -> YÖN -> HEDEF mRNA -> YOLAK)
# ==============================================================================
targets_ref <- read.csv("Mouse_miRNA_mRNA_Targets.csv", stringsAsFactors = FALSE)
sankey_directions <- c(
  "miRNA_DOWN_mRNA_UP" = "miRNA azalıyor\nmRNA artıyor",
  "miRNA_UP_mRNA_DOWN" = "miRNA artıyor\nmRNA azalıyor"
)
sankey_df <- targets_ref %>%
  head(14) %>%
  mutate(
    Freq = 1L,
    Direction = recode(Expected_Pattern, !!!sankey_directions),
    PathwayLabel = vapply(strwrap(Biological_Pathway, width = 22, simplify = FALSE),
                          paste, character(1), collapse = "\n")
  )

p_sankey <- ggplot(
  sankey_df,
  aes(axis1 = miRNA_ID, axis2 = Direction, axis3 = Target_mRNA, axis4 = PathwayLabel, y = Freq)
) +
  geom_alluvium(aes(fill = Expected_Pattern), width = 1/12, alpha = 0.60) +
  geom_stratum(width = 1/8, fill = "#F4F5F6", color = "grey45") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)),
            size = 3, lineheight = 0.9, color = "grey13") +
  scale_x_discrete(
    limits = c("miRNA", "Beklenen ifade yönü", "Hedef mRNA", "Biyolojik yolak"),
    expand = expansion(add = c(0.32, 0.52))
  ) +
  scale_fill_manual(
    values = c("miRNA_DOWN_mRNA_UP" = "#2980b9", "miRNA_UP_mRNA_DOWN" = "#d95f02"),
    breaks = names(sankey_directions), labels = gsub("\n", " · ", sankey_directions)
  ) +
  labs(title = "miRNA hedefleri ve ilişkili biyolojik yolaklar",
       x = NULL, y = NULL, fill = "Beklenen ifade yönü") +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(color = "grey20", face = "bold"),
        panel.grid = element_blank(), legend.position = "bottom",
        plot.margin = margin(16, 30, 14, 22))
save_plot("07_miRNA_Target_Pathway_Alluvial.png", p_sankey, 13, 8)

# ==============================================================================
# ADIM 6: RADAR PLOT (4 GELİŞİM EVRESİNDE miRNA GRUPLARININ GÖRELİ İFADESİ)
# ==============================================================================
scaled_mir <- t(apply(vsd_mat, 1, function(x) (x - min(x)) / (max(x) - min(x) + 1e-9) * 100))

mir_modules <- list(
  "Pluripotensi" = c("mmu-miR-290a-5p", "mmu-miR-291a-3p", "mmu-miR-294-3p", "mmu-miR-295-3p", "mmu-miR-302a-3p"),
  "Gastrulasyon" = c("mmu-miR-17-5p", "mmu-miR-20a-5p", "mmu-miR-200a-3p", "mmu-miR-200b-3p", "mmu-miR-141-3p"),
  "Norulasyon"   = c("mmu-miR-124-3p", "mmu-miR-9-5p", "mmu-miR-125b-5p", "mmu-miR-128-3p", "mmu-miR-137-3p"),
  "Somitogenez"  = c("mmu-miR-1a-3p", "mmu-miR-133a-3p", "mmu-miR-206-3p", "mmu-miR-499-5p"),
  "Hox & let-7"  = c("mmu-let-7a-5p", "mmu-let-7b-5p", "mmu-miR-196a-5p", "mmu-miR-10a-5p")
)

stages_lvl <- levels(meta_df$Stage)
radar_mat <- matrix(0, nrow = length(stages_lvl), ncol = length(mir_modules),
                    dimnames = list(stages_lvl, names(mir_modules)))

for (st in stages_lvl) {
  s_cols <- meta_df$SampleID[meta_df$Stage == st]
  for (m in names(mir_modules)) {
    vg <- intersect(mir_modules[[m]], rownames(scaled_mir))
    radar_mat[st, m] <- mean(scaled_mir[vg, s_cols])
  }
}

radar_df <- as.data.frame(rbind(rep(100, ncol(radar_mat)),
                                rep(0, ncol(radar_mat)), radar_mat))
radar_labels <- c("Pluripotensi\n(miR-290 / 302)", "Gastrulasyon ve EMT\n(miR-17 / 200)",
                  "Nörülasyon ve nörogenez\n(miR-124 / 9)", "Somitogenez ve miyogenez\n(miR-1 / 133 / 206)",
                  "Farklılaşma ve Hox\n(let-7 / miR-196)")
save_base_plot("05_Stage_miRNA_Radar_Plot.png", function() {
  par(mar = c(2, 4, 4, 4))
  fmsb::radarchartcirc(
    radar_df, axistype = 1, seg = 4, centerzero = TRUE,
    pcol = unname(stage_colors), pfcol = adjustcolor(stage_colors, alpha.f = 0.14),
    plwd = 2.5, plty = 1, cglcol = "grey75", cglty = 2, vlcex = 0.9,
    vlabels = radar_labels, caxislabels = c("0", "25", "50", "75", "100"),
    title = "Gelişim evrelerinde seçilmiş miRNA gruplarının göreli ifadesi"
  )
  legend("topright", legend = stage_labels, bty = "n", lty = 1, lwd = 2.5,
         col = stage_colors, cex = 0.84)
}, width = 11, height = 9)

# ==============================================================================
# ADIM 7: HEDEF (TARGET) ANALİZİ — multiMiR (DOĞRULANMIŞ + TAHMİNİ)
# ==============================================================================
if (requireNamespace("multiMiR", quietly = TRUE)) {
  library(multiMiR)
  # Örnek canlı sorgu (derste internet varsa yorum satırını kaldırın):
  # mm_val  <- get_multimir(org = "mmu", mirna = key_mirs[1:5], table = "validated", summary = TRUE)
  # mm_pred <- get_multimir(org = "mmu", mirna = key_mirs[1:5], table = "predicted", predicted.cutoff = 10)
}
cat("Çevrimdışı doğrulanmış hedef çifti sayısı:", nrow(targets_ref), "\n")

# ==============================================================================
# ADIM 8: miRNA–mRNA TERS KORELASYON ANALİZİ (PEARSON & SPEARMAN + FDR)
# ==============================================================================
dds_mrna <- DESeqDataSetFromMatrix(countData = mrna_counts, colData = meta_df, design = ~ Stage)
dds_mrna <- DESeq(dds_mrna)
vsd_mrna <- assay(varianceStabilizingTransformation(dds_mrna, blind = FALSE))

target_correlations <- function(mir_expression, mrna_expression) {
  targets_ref %>%
    rowwise() %>%
    mutate(
      Pearson_r = cor(mir_expression[miRNA_ID, ], mrna_expression[Target_mRNA, ]),
      Pearson_p = cor.test(mir_expression[miRNA_ID, ], mrna_expression[Target_mRNA, ])$p.value,
      Spearman_rho = cor(mir_expression[miRNA_ID, ], mrna_expression[Target_mRNA, ],
                         method = "spearman")
    ) %>%
    ungroup() %>%
    mutate(FDR_padj = p.adjust(Pearson_p, method = "BH")) %>%
    arrange(Pearson_r)
}

cor_table <- target_correlations(vsd_mat, vsd_mrna) %>%
  filter(Pearson_r < -0.60, FDR_padj < 0.05)

print(head(cor_table, 12))
write.csv(cor_table, file.path(out_dir, "miRNA_mRNA_AntiCorrelation_Results.csv"),
          row.names = FALSE)

# ==============================================================================
# ADIM 9: HEDEF GÖRSELLEŞTİRMELERİ VE GO/KEGG
# ==============================================================================
# Örnek figürlerdeki ölçekle karşılaştırma için 09 ve 10 log2(CPM + 1) kullanır.
log_cpm <- function(counts) log2(sweep(counts, 2, colSums(counts), "/") * 1e6 + 1)
mir_logcpm <- log_cpm(mir_counts)
mrna_logcpm <- log_cpm(mrna_counts)
plot_cor <- target_correlations(mir_logcpm, mrna_logcpm)

example_pairs <- data.frame(
  miRNA_ID = c("mmu-miR-290a-5p", "mmu-miR-302b-3p", "mmu-let-7a-5p", "mmu-miR-1a-3p"),
  Target_mRNA = c("Cdkn1a", "Pax3", "Hmga2", "Hdac4")
)
example_stats <- left_join(example_pairs, plot_cor, by = c("miRNA_ID", "Target_mRNA"))
panel_labels <- sprintf("%s – %s\nr = %.2f | p = %.1e", example_stats$miRNA_ID,
                        example_stats$Target_mRNA, example_stats$Pearson_r, example_stats$Pearson_p)
pair_df <- bind_rows(lapply(seq_len(nrow(example_pairs)), function(i) {
  data.frame(
    miRNA = as.numeric(mir_logcpm[example_pairs$miRNA_ID[i], ]),
    mRNA = as.numeric(mrna_logcpm[example_pairs$Target_mRNA[i], ]),
    Stage = meta_df$Stage, Panel = panel_labels[i]
  )
}))
pair_df$Panel <- factor(pair_df$Panel, levels = panel_labels)

p_pairs <- ggplot(pair_df, aes(miRNA, mRNA)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "grey28",
              linetype = "dashed", linewidth = 0.65) +
  geom_point(aes(fill = Stage), shape = 21, size = 3.3, color = "grey20", alpha = 0.92) +
  facet_wrap(~ Panel, scales = "free", ncol = 2) +
  scale_fill_manual(values = stage_colors, labels = stage_labels) +
  labs(title = "miRNA ve hedef mRNA ters korelasyonu",
       x = "miRNA ifadesi [log2(CPM + 1)]", y = "Hedef mRNA ifadesi [log2(CPM + 1)]",
       fill = "Gelişim evresi") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", strip.background = element_rect(fill = "#F3F5F7"))
save_plot("09_miRNA_mRNA_AntiCorrelation.png", p_pairs, 12, 9)

# Cytoscape tablosu 10. figürde çizilen kenarları ve işaretli r değerini içerir.
network_cutoff <- -0.75
edges_net <- plot_cor %>%
  filter(Pearson_r < network_cutoff, FDR_padj < 0.05) %>%
  select(from = miRNA_ID, to = Target_mRNA, weight = Pearson_r,
         FDR_padj, Pattern = Expected_Pattern, Pathway = Biological_Pathway)
write.table(edges_net, file.path(out_dir, "Cytoscape_miRNA_mRNA_Edges.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

network_title <- sprintf("Fare embriyo gelişiminde miRNA–mRNA ağı (r < %.2f)", network_cutoff)
if (nrow(edges_net) > 0) {
  mir_delta <- rowMeans(mir_logcpm[, meta_df$Stage == "Somite", drop = FALSE]) -
    rowMeans(mir_logcpm[, meta_df$Stage == "Blastula", drop = FALSE])
  mrna_delta <- rowMeans(mrna_logcpm[, meta_df$Stage == "Somite", drop = FALSE]) -
    rowMeans(mrna_logcpm[, meta_df$Stage == "Blastula", drop = FALSE])
  vertices <- bind_rows(
    data.frame(name = unique(edges_net$from), Kind = "miRNA"),
    data.frame(name = unique(edges_net$to), Kind = "Hedef mRNA")
  )
  delta <- ifelse(vertices$Kind == "miRNA", mir_delta[vertices$name], mrna_delta[vertices$name])
  vertices$Direction <- paste(vertices$Kind, ifelse(delta > 0, "UP", "DOWN"))

  plot_edges <- edges_net %>%
    mutate(Highlight = from == "mmu-miR-302b-3p" & to == "Pax3")
  highlight_nodes <- c(plot_edges$from[plot_edges$Highlight],
                       plot_edges$to[plot_edges$Highlight])
  vertices$Highlight <- vertices$name %in% highlight_nodes
  g_net <- tidygraph::tbl_graph(nodes = vertices, edges = plot_edges, directed = FALSE)
  set.seed(42)
  # Fruchterman–Reingold pozitif ağırlık ister. Pearson r kenarda işaretli kalır.
  coords <- igraph::layout_with_fr(g_net, weights = abs(igraph::E(g_net)$weight))
  node_colors <- c("miRNA DOWN" = "#2879A8", "miRNA UP" = "#C43D30",
                   "Hedef mRNA UP" = "#E88A25", "Hedef mRNA DOWN" = "#60ADD2")
  node_shapes <- c("miRNA DOWN" = 24, "miRNA UP" = 24,
                   "Hedef mRNA UP" = 21, "Hedef mRNA DOWN" = 21)
  p_network <- ggraph(g_net, layout = "manual", x = coords[, 1], y = coords[, 2]) +
    geom_edge_link(aes(filter = !Highlight), color = "grey69", width = 0.8, alpha = 0.65) +
    geom_edge_link(aes(filter = Highlight), color = "#263548", width = 1.7, alpha = 0.95) +
    geom_node_point(aes(shape = Direction, fill = Direction, size = Highlight),
                    color = "grey15", stroke = 0.65) +
    geom_node_text(
      aes(label = name, fontface = ifelse(Highlight, "bold", "plain")),
      repel = TRUE, size = 3.3, point.size = 6, point.padding = 0.50,
      box.padding = 0.35, min.segment.length = 0, max.overlaps = Inf,
      max.time = 2, seed = 42, segment.color = "grey60"
    ) +
    scale_size_manual(values = c("FALSE" = 5.4, "TRUE" = 7.2), guide = "none") +
    scale_shape_manual(name = "Somite / Blastula", values = node_shapes) +
    scale_fill_manual(name = "Somite / Blastula", values = node_colors) +
    scale_x_continuous(expand = expansion(mult = 0.18)) +
    scale_y_continuous(expand = expansion(mult = 0.18)) +
    labs(title = network_title,
         subtitle = sprintf("%d çift | log2(CPM + 1) | BH FDR < 0.05", nrow(edges_net))) +
    theme_void(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5), plot.margin = margin(16, 20, 12, 20))
} else {
  p_network <- ggplot() +
    labs(title = network_title, subtitle = "Eşikleri geçen hedef çifti bulunamadı.") +
    theme_void()
}
save_plot("10_miRNA_mRNA_Target_Network.png", p_network, 13, 9)

if (requireNamespace("clusterProfiler", quietly = TRUE) && requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
  library(clusterProfiler)
  library(org.Mm.eg.db)
  entrez_targets <- bitr(unique(cor_table$Target_mRNA), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  
  ego_targets <- enrichGO(gene = entrez_targets$ENTREZID, OrgDb = org.Mm.eg.db, ont = "BP",
                          pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
  if (!is.null(ego_targets) && nrow(as.data.frame(ego_targets)) > 0) {
    save_plot("11_GO_Biological_Process.png",
              enrichplot::dotplot(ego_targets, showCategory = 12) +
                ggtitle("Hedef mRNA'ların GO (BP) zenginleştirmesi"))
  }
  
  ekegg_targets <- tryCatch(
    enrichKEGG(gene = entrez_targets$ENTREZID, organism = "mmu",
               pvalueCutoff = 0.05, qvalueCutoff = 0.2),
    error = function(err) {
      message("KEGG sorgusu tamamlanamadı: ", conditionMessage(err))
      NULL
    }
  )
  if (!is.null(ekegg_targets) && nrow(as.data.frame(ekegg_targets)) > 0) {
    save_plot("12_KEGG_Pathway.png",
              enrichplot::dotplot(ekegg_targets, showCategory = 10) +
                ggtitle("Hedef mRNA'ların KEGG yolak zenginleştirmesi"))
  }
}

message("Çıktı klasörü: ", normalizePath(out_dir))
