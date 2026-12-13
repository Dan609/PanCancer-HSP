#!/usr/bin/env Rscript
# HSP22: гармонизация CGGA и три ранговых скора (как в B10)
# Библиотеки: BiocManager::install("edgeR"); install.packages(c("here","data.table"))
# Вход: data/raw/cgga/*, data/panels/panel_HSP.tsv, upr.gmt (HSP_REFERENCE_DIR)
# Выход: results/cgga/cgga_score_samples.tsv, cgga_family_scores.tsv, cgga_panel_coverage.tsv
suppressPackageStartupMessages({library(here); library(data.table); library(edgeR)})
here::i_am("scripts/HSP22_cgga_harmonize_scores.R")
raw <- Sys.getenv("CGGA_RAW_DIR", here("data", "raw", "cgga"))
out <- Sys.getenv("CGGA_OUT_DIR", here("results", "cgga")); dir.create(out, recursive = TRUE, showWarnings = FALSE)
ref <- Sys.getenv("HSP_REFERENCE_DIR", here("data", "external", "HSP_reference_snapshots"))
panel <- fread(here("data", "panels", "panel_HSP.tsv"))
upg <- strsplit(readLines(file.path(ref, "upr.gmt"), warn = FALSE), "\t", fixed = TRUE)[[1]]
stopifnot(upg[1] == "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"); upr_sym <- upg[-(1:2)]
norm_rank <- function(x) (rank(x, ties.method = "average") - 1) / (length(x) - 1) - .5

find1 <- function(id, pat) { f <- list.files(file.path(raw, id), pattern = pat, recursive = TRUE, full.names = TRUE)
  f <- f[!grepl("\\.zip$", f)]; if (length(f) != 1L) stop("Ожидался 1 файл ", pat, " в ", id, ", найдено ", length(f)); f }
getcol <- function(d, pat) { j <- grep(pat, names(d), ignore.case = TRUE)
  if (length(j) != 1L) stop("Колонка ", pat, " не найдена однозначно: ", paste(names(d), collapse = " | ")); d[[j]] }
read_expr <- function(f) {
  x <- fread(f); m <- as.matrix(x[, -1L, with = FALSE]); storage.mode(m) <- "double"
  m <- rowsum(m, group = x[[1L]], reorder = FALSE)   # дубли символов суммируются
  if (any(abs(m - round(m)) > 1e-6)) warning("Нецелые счётчики: ", basename(f))
  round(m)
}
read_clin <- function(f) {
  d <- fread(f, na.strings = c("", "NA", "N/A"))
  idh <- getcol(d, "^IDH_mutation")
  data.table(sample_id = getcol(d, "^CGGA_ID$"), prs = getcol(d, "^PRS_type$"), grade = getcol(d, "^Grade$"),
    gender = getcol(d, "^Gender$"), age = as.numeric(getcol(d, "^Age$")), os = as.numeric(getcol(d, "^OS$")),
    censor = as.integer(getcol(d, "^Censor")), codel = getcol(d, "^1p19q"),
    idh = fifelse(grepl("^mut", idh, ignore.case = TRUE), "Mutant", fifelse(grepl("^wild", idh, ignore.case = TRUE), "Wildtype", NA_character_)))
}
ctrl <- read_expr(find1("normal_20_counts", "Read_Counts.*txt$"))

score_batch <- function(batch) {
  cl <- read_clin(find1(paste0(batch, "_clinical"), "clinical.*txt$"))
  cl <- cl[!is.na(grade)][, `:=`(grade4 = grepl("IV$", grade), group = fifelse(grepl("IV$", grade), "GBM", "LGG"))]
  cn <- read_expr(find1(paste0(batch, "_counts"), "Read_Counts.*txt$"))
  common <- intersect(colnames(cn), cl$sample_id); stopifnot(length(common) > 0.8 * nrow(cl))
  cl <- cl[sample_id %in% common]
  genes <- intersect(rownames(cn), rownames(ctrl))
  M <- cbind(cn[genes, cl$sample_id], ctrl[genes, ])      # общий universe для опухоли и контроля
  grp <- factor(c(cl$group, rep("control", ncol(ctrl))))
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: ранги внутри образца устойчивы к размеру библиотеки; сравнение — только внутри партии
  y <- DGEList(M); keep <- filterByExpr(y, group = grp); y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  rr <- apply(cpm(y), 2L, norm_rank)
  fam <- split(panel$symbol[panel$family != "HSF"], panel$family[panel$family != "HSF"])
  idx <- lapply(fam, function(s) na.omit(match(s, rownames(rr))))
  hs <- na.omit(match(panel$symbol[panel$hsf1_target == "reactome_curated"], rownames(rr)))
  ui <- na.omit(match(upr_sym, rownames(rr)))
  stopifnot(all(lengths(idx) >= ceiling(.5 * lengths(fam))), length(hs) >= ceiling(.7 * sum(panel$hsf1_target == "reactome_curated")), length(ui) >= ceiling(.7 * length(upr_sym)))
  ff <- vapply(idx, function(j) colMeans(rr[j, , drop = FALSE]), numeric(ncol(rr)))
  sc <- data.table(cohort = batch, sample_id = colnames(rr), HSP_family_balanced = rowMeans(ff),
                   HSF1_curated = colMeans(rr[hs, , drop = FALSE]), ER_UPR_Hallmark = colMeans(rr[ui, , drop = FALSE]))
  sc <- merge(sc, cl, by = "sample_id", all.x = TRUE)
  sc[is.na(group), group := "control"]
  cov <- data.table(cohort = batch, n_universe = nrow(rr), n_hsf1 = length(hs), n_upr = length(ui),
                    family_coverage = paste(names(idx), lengths(idx), "/", lengths(fam), collapse = "; "))
  message(batch, ": ", sum(sc$group != "control"), " опухолей + ", ncol(ctrl), " контролей; genes=", nrow(rr))
  rr_panel <- rr[intersect(c(panel$symbol, upr_sym), rownames(rr)), , drop = FALSE]
  list(sc = sc, fam = data.table(cohort = batch, sample_id = colnames(rr), ff), cov = cov, rr_panel = rr_panel)
}
res <- lapply(c("mRNAseq_693", "mRNAseq_325"), function(b) tryCatch(score_batch(b), error = function(e) stop(b, ": ", conditionMessage(e))))

calc_common <- function(rr, common_genes) {
  fam_c <- split(panel$symbol[panel$family != "HSF"], panel$family[panel$family != "HSF"])
  stopifnot(all(vapply(fam_c, function(s) length(intersect(s, common_genes)) > 0L, logical(1))))
  ff_c <- vapply(fam_c, function(s) colMeans(rr[intersect(s, common_genes), , drop = FALSE]), numeric(ncol(rr)))
  hs_c <- intersect(panel$symbol[panel$hsf1_target == "reactome_curated"], common_genes)
  ui_c <- intersect(upr_sym, common_genes)
  stopifnot(length(hs_c) >= 5L, length(ui_c) >= 70L)
  data.table(sample_id = colnames(rr), HSP_family_balanced_common = rowMeans(ff_c),
             HSF1_curated_common = colMeans(rr[hs_c, , drop = FALSE]),
             ER_UPR_Hallmark_common = colMeans(rr[ui_c, , drop = FALSE]))
}
common_genes <- Reduce(intersect, lapply(res, function(x) rownames(x$rr_panel)))
message("Пересечение панельных генов двух партий: ", length(common_genes))
sc_all <- rbindlist(lapply(res, function(x) merge(x$sc, calc_common(x$rr_panel, common_genes), by = "sample_id")))

fwrite(sc_all,                              file.path(out, "cgga_score_samples.tsv"), sep = "\t", na = "NA")
fwrite(rbindlist(lapply(res, `[[`, "fam")), file.path(out, "cgga_family_scores.tsv"), sep = "\t")
fwrite(rbindlist(lapply(res, `[[`, "cov")), file.path(out, "cgga_panel_coverage.tsv"), sep = "\t")
