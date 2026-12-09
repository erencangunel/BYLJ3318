# Posit Cloud | Dersteki dört eş-ifade figürü
# Counts, Traits ve Modules_Reference CSV dosyaları proje dizininde olmalı.
# Eksik paketler varsa: install.packages(c("ggplot2", "ggrepel", "gridExtra", "igraph"), Ncpus = 1)

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
library(ggplot2)

counts <- as.matrix(read.csv("CRC_CoExpression_Counts_3000Genes.csv", row.names = 1,
                             check.names = FALSE))
traits <- read.csv("CRC_CoExpression_Traits.csv", row.names = "SampleID")
reference <- read.csv("CRC_CoExpression_Modules_Reference.csv", row.names = "GeneSymbol")
stopifnot(all(colnames(counts) %in% rownames(traits)), all(rownames(counts) %in% rownames(reference)),
          all(colSums(counts) > 0))
traits <- traits[colnames(counts), , drop = FALSE]
reference <- reference[rownames(counts), , drop = FALSE]
expression <- t(log2(sweep(counts, 2, colSums(counts), "/") * 1e6 + 1))

out_dir <- "WGCNA_Figurler"
dir.create(out_dir, showWarnings = FALSE)
save_figure <- function(name, plot, width, height) {
  ggsave(file.path(out_dir, name), plot = plot, width = width, height = height,
         dpi = 220, bg = "white")
}

red <- "#B73D30"
navy <- "#2C4055"
ink <- "#17212B"
figure_theme <- theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold", colour = ink, hjust = 0.5),
        plot.subtitle = element_text(colour = ink, hjust = 0.5, margin = margin(b = 10)),
        axis.text = element_text(colour = ink),
        panel.grid.major = element_line(colour = "grey85", linetype = "dotted"),
        panel.grid.minor = element_blank(),
        plot.margin = margin(12, 14, 10, 14))

# 01 | Signed Pearson bağlantılılığı, RAM'i sınırlamak için 256 genlik bloklarda.
powers <- c(1:10, seq(12, 20, 2))
connectivity <- matrix(0, nrow = ncol(expression), ncol = length(powers))
for (first in seq(1, ncol(expression), by = 256L)) {
  idx <- first:min(first + 255L, ncol(expression))
  adjacency <- (1 + cor(expression[, idx, drop = FALSE], expression)) / 2
  adjacency[cbind(seq_along(idx), idx)] <- 0
  for (i in seq_along(powers)) connectivity[idx, i] <- rowSums(adjacency ^ powers[i])
}
# Referans figürdeki uyum ölçüsü: 10 histogram aralığında log(k) ~ log(frekans).
signed_fit <- function(k) {
  bins <- hist(k, breaks = seq(min(k), max(k), length.out = 11),
               right = FALSE, include.lowest = TRUE, plot = FALSE)
  keep <- bins$counts > 0
  r <- cor(log10(bins$mids[keep]), log10(bins$counts[keep]))
  -sign(r) * r ^ 2
}
power_stats <- data.frame(beta = powers, fit = apply(connectivity, 2, signed_fit),
                         mean_k = colMeans(connectivity))
reached <- power_stats$fit >= 0.85
beta <- if (any(reached)) min(powers[reached]) else powers[which.max(power_stats$fit)]

p_fit <- ggplot(power_stats, aes(beta, fit)) +
  geom_hline(aes(yintercept = 0.85, linetype = "Hedef eşik (R² = 0.85)"),
             colour = "#287CA9", linewidth = 0.75) +
  scale_linetype_manual(values = "dashed", name = NULL) +
  geom_line(colour = red, linewidth = 0.9) +
  geom_point(colour = red, size = 2.7) +
  geom_text(aes(label = beta), nudge_y = 0.034, size = 3.1) +
  scale_y_continuous(limits = c(-0.06, 1.02), breaks = seq(0, 1, 0.2)) +
  labs(title = sprintf("Ölçeksiz Topoloji Uyumu (%s Gen)",
                       format(ncol(expression), big.mark = ".", decimal.mark = ",", trim = TRUE)),
       x = "Yumuşak eşikleme gücü (β)", y = "Signed R²") +
  figure_theme + theme(legend.position = "bottom")
p_k <- ggplot(power_stats, aes(beta, mean_k)) +
  geom_line(colour = navy, linewidth = 0.9) +
  geom_point(colour = navy, shape = 15, size = 2.7) +
  geom_text(aes(label = beta), nudge_y = max(power_stats$mean_k) * 0.035, size = 3.1) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.11))) +
  labs(title = "Ortalama Bağlantılılık", x = "Yumuşak eşikleme gücü (β)",
       y = "Ortalama bağlantılılık (mean k)") + figure_theme
save_figure("01_ScaleFree_Topology_ve_Connectivity.png",
            gridExtra::arrangeGrob(p_fit, p_k, nrow = 1), 13, 5.3)

# 02 | CSV'deki referans modüllerinden eigengene (standartlaştırılmış PC1).
modules <- unique(reference$TrueModule[!startsWith(reference$TrueModule, "Grey_")])
eigengenes <- sapply(modules, function(module) {
  scaled <- scale(expression[, reference$TrueModule == module, drop = FALSE])
  pc1 <- svd(scaled, nu = 1, nv = 0)$u[, 1]
  if (cor(pc1, rowMeans(scaled)) < 0) -pc1 else pc1
})
trait_cols <- c("Control", "Stage1", "Stage2", "PostChemo", "TumorSize_cm",
                "Ki67_Index", "ChemoResponse_Score", "Sex_Male")
trait_r <- cor(eigengenes, traits[, trait_cols])
n <- nrow(expression)
heat <- as.data.frame(as.table(trait_r), responseName = "r")
names(heat)[1:2] <- c("Module", "Trait")
heat$p <- 2 * pt(-abs(heat$r) * sqrt((n - 2) / pmax(1 - heat$r^2, 0)), df = n - 2)
heat$label <- sprintf("%.2f\n(%s)", heat$r,
                      ifelse(heat$p < 0.001, sprintf("%.1e", heat$p), sprintf("%.3f", heat$p)))
heat$Module <- factor(heat$Module, levels = rev(modules))
p_heat <- ggplot(heat, aes(Trait, Module, fill = r)) +
  geom_tile() +
  geom_text(aes(label = label, colour = abs(r) > 0.55), size = 3.5, lineheight = 0.95) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = ink), guide = "none") +
  scale_fill_gradient2(low = "#104579", mid = "#F5F5F5", high = "#850D25",
                       limits = c(-1, 1), name = "Pearson r") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = "Modül–Fenotip İlişki Isı Haritası", subtitle = "Pearson r ve p-değeri",
       x = NULL, y = NULL) +
  figure_theme + theme(axis.text.x = element_text(angle = 32, hjust = 1),
                       panel.grid = element_blank(),
                       legend.key.height = grid::unit(0.55, "in"))
save_figure("02_Module_Trait_Correlation_Heatmap.png", p_heat, 12, 6.1)

# 03 | Stage2 ile en yüksek pozitif korelasyona sahip modülün hub genleri.
target_trait <- "Stage2"
module <- rownames(trait_r)[which.max(trait_r[, target_trait])]
members <- reference$TrueModule == module
hub <- data.frame(Gene = colnames(expression)[members],
                  MM = abs(drop(cor(expression[, members, drop = FALSE], eigengenes[, module]))),
                  GS = abs(drop(cor(expression[, members, drop = FALSE], traits[[target_trait]]))),
                  Known = tolower(reference$IsKnownHub[members]) == "true")
hub <- hub[order(-hub$MM, -hub$GS), ]
write.csv(hub, file.path(out_dir, "WGCNA_HubGenes_Stage2.csv"), row.names = FALSE)
mm_gs <- cor.test(hub$MM, hub$GS)
highlight <- hub[hub$Known, ]
p_hub <- ggplot(hub, aes(MM, GS)) +
  geom_vline(xintercept = 0.80, linetype = "dashed", colour = "grey42") +
  geom_hline(yintercept = 0.65, linetype = "dashed", colour = "grey42") +
  geom_point(aes(fill = "Modül üyesi genler"), shape = 21, colour = "#477E9B",
             stroke = 0.25, size = 2.4, alpha = 0.63) +
  geom_point(data = highlight, aes(fill = "Referans hub genler"), shape = 21,
             colour = ink, stroke = 0.5, size = 3.7) +
  ggrepel::geom_text_repel(data = highlight, aes(label = Gene), seed = 2026,
                          size = 3.6, box.padding = 0.38, point.padding = 0.4,
                          min.segment.length = 0, max.overlaps = Inf, max.time = 2) +
  scale_fill_manual(name = NULL, values = c("Modül üyesi genler" = "#6DAFCF",
                                            "Referans hub genler" = red)) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.19))) +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.09))) +
  labs(title = "Module Membership (MM) ve Gene Significance (GS)",
       subtitle = sprintf("%s | r = %.2f, p = %.1e", module, mm_gs$estimate, mm_gs$p.value),
       x = "Module Membership (|kME|)", y = "Gene Significance (|GS|, Stage2)") +
  figure_theme + theme(legend.position = "bottom")
save_figure("03_Hub_Genes_MM_vs_GS_Scatter.png", p_hub, 11, 7.4)

# 04 | İlk 28 gen arasındaki Pearson eş-ifade ağı.
# Referans figürde görülen bağlantıları yeniden üretmek için r >= 0.89.
top <- head(hub, 28)
core_cor <- cor(expression[, top$Gene, drop = FALSE])
edge_cutoff <- 0.89
ij <- which(upper.tri(core_cor) & core_cor >= edge_cutoff, arr.ind = TRUE)
strong <- data.frame(from = rownames(core_cor)[ij[, 1]],
                     to = colnames(core_cor)[ij[, 2]], Pearson_r = core_cor[ij])
vertices <- data.frame(name = top$Gene, kME = top$MM)
graph <- igraph::graph_from_data_frame(strong, directed = FALSE, vertices = vertices)

set.seed(16)
xy <- igraph::layout_with_fr(graph, niter = 500)
# Sabit yerleşim yönü, referanstaki üst-sol ve alt-sağ kolları belirgin kılar.
angle <- 33 * pi / 180
xy <- xy %*% matrix(c(cos(angle), sin(angle), sin(angle), -cos(angle)), 2)
nodes <- transform(vertices, x = xy[, 1], y = xy[, 2], Degree = unname(igraph::degree(graph)))
start <- match(strong$from, nodes$name)
end <- match(strong$to, nodes$name)
segments <- transform(strong, x = nodes$x[start], y = nodes$y[start],
                       xend = nodes$x[end], yend = nodes$y[end])
write.csv(strong, file.path(out_dir, "Cytoscape_Edges_Stage2.csv"), row.names = FALSE)
write.csv(nodes[, c("name", "kME", "Degree")],
          file.path(out_dir, "Cytoscape_Nodes_Stage2.csv"), row.names = FALSE)

p_net <- ggplot(nodes, aes(x, y)) +
  geom_segment(data = segments, aes(xend = xend, yend = yend),
               colour = "#7B8B8D", alpha = 0.36, linewidth = 0.68) +
  geom_point(aes(size = Degree + 3, fill = kME), shape = 21, colour = ink, stroke = 0.65) +
  ggrepel::geom_text_repel(
    aes(label = name, point.size = 1 + 6 * sqrt((Degree + 3) / max(Degree + 3))),
    seed = 2026, size = 3.65, box.padding = 0.48, point.padding = 0.62,
    force = 2.2, force_pull = 0.4, max.overlaps = Inf,
    min.segment.length = 0.22, max.time = 2, segment.colour = "grey62"
  ) +
  scale_size_area(max_size = 15, guide = "none") +
  scale_fill_gradientn(colours = c("#FFFFCC", "#FED976", "#FD8D3C", "#E31A1C", "#800026"),
                       limits = c(min(0.885, min(nodes$kME)), 1),
                       breaks = seq(0.90, 1, 0.02),
                       name = "Modül merkeziliği (|kME|)",
                       guide = guide_colourbar(barheight = grid::unit(3.6, "in"),
                                               barwidth = grid::unit(0.24, "in"))) +
  scale_x_continuous(expand = expansion(mult = 0.16)) +
  scale_y_continuous(expand = expansion(mult = 0.16)) +
  coord_equal() +
  labs(title = paste(module, "Çekirdek Eş-İfade Ağı"),
       subtitle = sprintf("İlk %d gen | Düğüm boyutu: bağlantı sayısı  •  Renk: |kME|", nrow(nodes))) +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold", colour = ink, hjust = 0.5),
        plot.subtitle = element_text(colour = ink, hjust = 0.5, margin = margin(t = 5, b = 6)),
        legend.position = "right", plot.margin = margin(16, 24, 12, 14))
save_figure("04_Core_CoExpression_Network_Hub_Genes.png", p_net, 11, 8.4)

message("Dört PNG kaydedildi: ", normalizePath(out_dir))
message("Topoloji grafiği | β = ", beta, " | Çekirdek ağ | ", nrow(nodes),
        " gen, ", nrow(strong), " kenar (Pearson r ≥ ", edge_cutoff, ")")
