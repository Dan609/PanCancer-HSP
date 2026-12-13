#!/usr/bin/env Rscript
# HSP21: загрузка CGGA. Запуск: CGGA_TIERS=P1,P2 Rscript --vanilla scripts/HSP21_cgga_download.R
# Библиотеки: install.packages(c("here","readr","tibble","dplyr"))
# Вход: интернет. Выход: data/raw/cgga/<id>/, data/raw/cgga/cgga_provenance.tsv (id, url, md5, дата)
suppressPackageStartupMessages({library(here); library(readr); library(tibble); library(dplyr)})
here::i_am("scripts/HSP21_cgga_download.R")
tiers <- strsplit(Sys.getenv("CGGA_TIERS", "P1,P2"), ",")[[1]]
dest  <- Sys.getenv("CGGA_RAW_DIR", here("data", "raw", "cgga"))
base  <- "https://www.cgga.org.cn/download?file="
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
options(timeout = 3600)

mk <- function(id, tier, path, type, time) tibble(id = id, tier = tier, file = basename(path),
  url = sprintf("%s%s&type=%s&time=%s", base, path, type, time))
manifest <- bind_rows(
  mk("mRNAseq_693_counts", "P1", "download/20220620/CGGA.mRNAseq_693.Read_Counts-genes.20220620.txt.zip", "mRNAseq_693_counts", "20220620"),
  mk("mRNAseq_693_clinical", "P1", "download/20200506/CGGA.mRNAseq_693_clinical.20200506.txt.zip", "mRNAseq_693_clinical", "20200506"),
  mk("mRNAseq_325_counts", "P1", "download/20220620/CGGA.mRNAseq_325.Read_Counts-genes.20220620.txt.zip", "mRNAseq_325_counts", "20220620"),
  mk("mRNAseq_325_clinical", "P1", "download/20200506/CGGA.mRNAseq_325_clinical.20200506.txt.zip", "mRNAseq_325_clinical", "20200506"),
  mk("normal_20_counts", "P1", "download/20230104/CGGA.normal_20.Read_Counts-genes.20230104.txt.zip", "normal_20_counts", "20220620"),
  mk("CCell_clinical", "P2", "download/20250915/CGGA_IDH_A_Clinical_Information.zip", "Clinical_Information_counts", "20250915"),
  mk("CCell_RNA_RSEM", "P2", "download/20250915/CGGA_IDH_A_RNAseq_RSEM_20250915.zip", "RNAseq_RSEM_counts", "20250915"),
  mk("CCell_proteomics", "P2", "download/20250915/CGGA_IDH_A_Proteomics_MS_Abundance_20250915.zip", "Proteomics_MS_Abundance_counts", "20250915"),
  mk("CCell_phospho", "P2", "download/20250915/CGGA_IDH_A_Phosphoproteomics_MS_Abundance_20250915.zip", "Phosphoproteomics_MS_Abundance_counts", "20250915"),
  mk("scRNA_STRT_clinical", "P3", "download/20220104/CGGA.scRNAseq_6148_clinical.20220104.txt.zip", "scRNAseq_6148_clinical", "20220104"),
  mk("scRNA_STRT_matrix", "P3", "download/20220104/CGGA.scRNAseq_6148.count.matrix.tsv.zip", "scRNAseq_6148", "20220104")
) |> filter(tier %in% tiers)

prov <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  m <- manifest[i, ]; d <- file.path(dest, m$id); dir.create(d, showWarnings = FALSE)
  zf <- file.path(d, m$file)
  ok <- file.exists(zf) && file.size(zf) > 1000
  if (!ok) ok <- tryCatch({ utils::download.file(m$url, zf, mode = "wb", quiet = TRUE); file.size(zf) > 1000 },
                          error = function(e) { message("FAIL ", m$id, ": ", conditionMessage(e)); FALSE })
  if (ok && grepl("\\.zip$", zf)) utils::unzip(zf, exdir = d)
  prov[[i]] <- mutate(m, ok = ok, md5 = if (ok) unname(tools::md5sum(zf)) else NA_character_, date = as.character(Sys.Date()))
  message(sprintf("[%d/%d] %s: %s", i, nrow(manifest), m$id, if (ok) "OK" else "НЕТ"))
}
prov <- bind_rows(prov)
# Условия использования: цитировать Zhao 2021 (GPB 19:1-12) + статью набора (см. страницу Download CGGA)
write_tsv(prov, file.path(dest, "cgga_provenance.tsv"))
if (any(!prov$ok)) stop("Не скачаны: ", paste(prov$id[!prov$ok], collapse = ", "), " (скачайте вручную со страницы Download CGGA)")