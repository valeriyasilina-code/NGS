#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(apeglm)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)
library(fgsea)
library(msigdbr)
library(data.table)

# 1. Загрузка метаданных и таблиц квантификации Salmon
s <- read.csv("samples.csv")
s$condition <- factor(ifelse(s$group == "SCLC", "SCLC", "normal"), levels = c("normal", "SCLC"))
s$study <- factor(s$study, levels = c("GSE57148", "GSE60052"))
rownames(s) <- s$run

files <- file.path("salmon", s$run, "quant.sf")
names(files) <- s$run
stopifnot(all(file.exists(files)))

tx <- read.delim(files[1])$Name
tx2gene <- data.frame(tx = tx, gene = sapply(strsplit(tx, "\\|"), `[`, 6))

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
dds <- DESeqDataSetFromTximport(txi, colData = s, design = ~ study + condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]

# 2. PCA и молекулярная проверка пола
vsd <- vst(dds, blind = TRUE)
p_pca <- plotPCA(vsd, intgroup = c("study", "condition")) +
  geom_text(aes(label = s$sample), size = 3, vjust = -1) +
  theme_bw()
ggsave("pca.png", plot = p_pca, width = 8, height = 6, dpi = 300)

sex_genes <- intersect(c("XIST", "RPS4Y1", "DDX3Y"), rownames(vsd))
print(round(t(assay(vsd)[sex_genes, ]), 2))

# 3. Дифференциальная экспрессия и сравнение моделей (A, B, C, D)
dds <- DESeq(dds)
resD <- results(dds, name = "condition_SCLC_vs_normal", alpha = 0.05)
resB <- results(dds, name = "study_GSE60052_vs_GSE57148", alpha = 0.05)

run_simple <- function(keep) {
  x <- dds[, keep]
  x$condition <- droplevels(x$condition)
  x$study <- droplevels(x$study)
  design(x) <- ~ condition
  results(DESeq(x), name = "condition_SCLC_vs_normal", alpha = 0.05)
}

resA <- run_simple(s$group %in% c("healthy", "SCLC"))
resC <- run_simple(s$study == "GSE60052")

sig <- function(r) rownames(r)[which(r$padj < 0.05 & abs(r$log2FoldChange) > 1)]
A <- sig(resA); B <- sig(resB); C <- sig(resC); D <- sig(resD)

print(c(A_naive = length(A), B_batch = length(B), C_within = length(C), D_corrected = length(D)))

# Апостериорное сжатие оценок log2FC и экспорт результатов
resD_shr <- lfcShrink(dds, coef = "condition_SCLC_vs_normal", type = "apeglm")
write.csv(as.data.frame(resD_shr[order(resD_shr$padj), ]), "DEG_SCLC_vs_normal.csv")

# 4. Визуализация: Volcano plot и Heatmap топ-50 ДЭГ
p_volcano <- EnhancedVolcano(
  resD_shr,
  lab = rownames(resD_shr),
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "SCLC vs Normal Lung (~ study + condition)"
)
ggsave("volcano.png", plot = p_volcano, width = 9, height = 7, dpi = 300)

top50 <- head(rownames(resD_shr)[order(resD_shr$padj)], 50)
mat <- assay(vsd)[top50, ]
mat <- mat - rowMeans(mat)
pheatmap(
  mat,
  annotation_col = s[, c("study", "condition")],
  show_colnames = FALSE,
  filename = "heatmap_top50.png",
  width = 8,
  height = 9
)

# 5. Функциональный анализ GSEA (MSigDB Hallmark)
h_sets <- msigdbr(species = "Homo sapiens", collection = "H")
pathways <- split(h_sets$gene_symbol, h_sets$gs_name)

ranks <- resD$stat
names(ranks) <- rownames(resD)
ranks <- sort(ranks[!is.na(ranks)], decreasing = TRUE)

fg <- fgsea(pathways, ranks, minSize = 15, maxSize = 500)
fwrite(fg[order(fg$padj)], "gsea_hallmark.csv", sep = ",", sep2 = c("", ";", ""))
