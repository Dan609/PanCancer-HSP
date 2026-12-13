#!/usr/bin/env Rscript
# HSP24: РНК→белок→фосфо для 35 образцов CCell_4083
# БИОЛОГИЧЕСКИЙ СМЫСЛ: проверяет, переходит ли транскрипционный скор шаперонов в белок и есть ли фосфо-сайты HSF1
# Библиотеки: install.packages(c("here","data.table")). Вход: data/raw/cgga/CCell_*; панель HSP
# Выход: results/cgga/cgga_rna_protein_concordance.tsv, cgga_hsp_phospho_rows.tsv, cgga_protein_score_samples.tsv
suppressPackageStartupMessages({library(here); library(data.table)})
here::i_am("scripts/HSP24_cgga_proteome_link.R")
raw <- Sys.getenv("CGGA_RAW_DIR", here("data", "raw", "cgga")); out <- Sys.getenv("CGGA_OUT_DIR", here("results", "cgga"))
panel <- fread(here("data", "panels", "panel_HSP.tsv"))
rd <- function(id, pat, id_col = 1L, skip_cols = 1L) {
  f <- list.files(file.path(raw, id), pattern = pat, recursive = TRUE, full.names = TRUE); f <- f[!grepl("\\.zip$", f)]
  if (length(f) != 1L) stop("Ожидался 1 файл в ", id, ": ", length(f)); x <- fread(f)
  m <- as.matrix(x[, -(seq_len(skip_cols)), with = FALSE]); storage.mode(m) <- "double"
  list(id = as.character(x[[id_col]]), m = m) }
rna  <- rd("CCell_RNA_RSEM",   "txt$|tsv$|csv$")
# Протеомика: col1=Protein.Group (UniProt), col2=Genes (символ), col3+=данные
prot <- rd("CCell_proteomics", "txt$|tsv$|csv$", id_col = 2L, skip_cols = 2L)
phos <- rd("CCell_phospho",    "txt$|tsv$|csv$")
sym <- function(x) sub("[|_;: ].*$", "", x)
smp <- Reduce(intersect, list(colnames(rna$m), colnames(prot$m), colnames(phos$m)))
if (length(smp) < 10) stop("Общих образцов <10. РНК: ", paste(head(colnames(rna$m), 3), collapse = ","), "; белок: ", paste(head(colnames(prot$m), 3), collapse = ","))
if (!any(sym(prot$id) %in% panel$symbol)) stop("Идентификаторы белков не являются символами генов — нужен маппинг UniProt→symbol")
agg <- function(o) {
  g <- sym(o$id); keep <- !is.na(g) & nzchar(g)
  m <- o$m[keep, smp, drop = FALSE]; g <- g[keep]
  cnt <- as.vector(table(factor(g, levels = unique(g))))
  rowsum(m, g, reorder = FALSE) / cnt
}
R <- log1p(agg(rna)); P <- agg(prot)
g <- intersect(panel$symbol, intersect(rownames(R), rownames(P)))
conc <- rbindlist(lapply(g, function(s) { ok <- complete.cases(R[s, ], P[s, ]); if (sum(ok) < 10) return(NULL)
  ct <- cor.test(R[s, ok], P[s, ok], method = "spearman", exact = FALSE)
  data.table(symbol = s, family = panel$family[match(s, panel$symbol)], n = sum(ok), rho = unname(ct$estimate), p = ct$p.value) }))
conc[, FDR := p.adjust(p, "BH")]
nr <- function(x) (rank(x, ties.method = "average") - 1) / (length(x) - 1) - .5
rnk <- apply(R, 2, nr); pz <- t(scale(t(P)))
fam <- split(panel$symbol[panel$family != "HSF"], panel$family[panel$family != "HSF"])
fs <- function(M) rowMeans(vapply(fam, function(s) { s <- intersect(s, rownames(M)); colMeans(M[s, , drop = FALSE], na.rm = TRUE) }, numeric(ncol(M))), na.rm = TRUE)
ps <- data.table(sample_id = smp, RNA_HSP = fs(rnk)[smp], PROT_HSP = fs(pz)[smp])
cat("RNA-HSP vs PROT-HSP Spearman:", cor(ps$RNA_HSP, ps$PROT_HSP, method = "spearman", use = "complete.obs"), "\n")
sel <- sym(phos$id) %in% panel$symbol
ph <- data.table(feature = phos$id[sel], symbol = sym(phos$id[sel]), hsf1_related = sym(phos$id[sel]) == "HSF1",
  rho_vs_PROT_HSP = apply(phos$m[sel, smp, drop = FALSE], 1, function(v) suppressWarnings(cor(v, ps$PROT_HSP, method = "spearman", use = "complete.obs"))))
message("Фосфо-строк по панели: ", nrow(ph), "; HSF1: ", sum(ph$hsf1_related))
fwrite(conc, file.path(out, "cgga_rna_protein_concordance.tsv"), sep = "\t"); fwrite(ph, file.path(out, "cgga_hsp_phospho_rows.tsv"), sep = "\t")
fwrite(ps, file.path(out, "cgga_protein_score_samples.tsv"), sep = "\t")