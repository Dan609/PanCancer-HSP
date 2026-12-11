#!/usr/bin/env Rscript
# R >= 4.2; install.packages(c("here", "readr", "jsonlite"))
# Входы: снимки HGNC, UniProt, KEGG, 4 GMT MSigDB, JSON Reactome,
# GENCODE v26 GTF и Toil probe map; локальный индекс GDC с одной ссылкой на STAR-counts ACC.
# Выходы: TSV N x 8, таблица покрытия N x 7, GMT, строка символов и provenance TSV.
set.seed(20261211)
main <- function() {
  pkgs <- c("here", "readr", "jsonlite")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Установите пакеты: ", paste(missing, collapse=", "))
  here::i_am("scripts/B09_build_HSP_panel.R")
  src <- Sys.getenv("HSP_REFERENCE_DIR", here::here("data", "external", "HSP_reference_snapshots"))
  snapshot <- Sys.getenv("HSP_REFERENCE_DATE", "2026-12-11")
  if (!dir.exists(src) || !grepl("^\\d{4}-\\d{2}-\\d{2}$", snapshot)) stop("Задайте HSP_REFERENCE_DIR и HSP_REFERENCE_DATE (YYYY-MM-DD)")
  filenames <- c("hgnc.tsv", "hgnc_groups.tsv", "uniprot.tsv", "kegg.tsv", "hsf.gmt", "hsfreg.gmt", "atten.gmt", "upr.gmt", "reactome_products.json", "gencode26.gtf.gz", "toil_probe.tsv")
  paths <- setNames(file.path(src, filenames), filenames)
  index <- here::here("data", "gdc", "tcga_file_index.tsv")
  out <- Sys.getenv("HSP_PANEL_OUTPUT_DIR", unset=here::here("data", "panels"))
  if (!all(file.exists(c(paths, index)))) stop("Не найдены входы: ", paste(c(paths,index)[!file.exists(c(paths,index))], collapse=", "))
  tab <- function(f, ...) readr::read_tsv(f, col_types=readr::cols(.default=readr::col_character()), progress=FALSE, ...)
  split_words <- function(x) strsplit(x, " ", fixed=TRUE)[[1L]]
  h <- tab(paths[["hgnc.tsv"]]); h <- subset(h, status=="Approved")
  g <- tab(paths[["hgnc_groups.tsv"]]); g <- subset(g, Status=="Approved" & `Locus type`=="gene with protein product")
  group <- function(id) unique(g$`Approved symbol`[g$`Group ID`==id])
  hsph <- c("HSPH1","HSPA4","HSPA4L","HYOU1")
  manual <- split_words("STIP1 CDC37 AHSA1 PTGES3 FKBP4 FKBP5 STUB1 FKBP1A PPIA")
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: отделяем семейство HSP110/GRP170, ATP-зависимые шаперонины и HSF-регуляторы.
  genes <- list(HSPA=setdiff(group("583"),hsph), HSPB=setdiff(group("585"),"IFT25"), HSPC=group("586"), HSPD_HSPE=c("HSPD1","HSPE1"), HSPH=hsph, DNAJ=group("584"), CCT=group("3670"), Co_chaperone=c(group("1139"),manual), HSF=c("HSF1","HSF2","HSF4","HSF5"))
  s <- unlist(genes, use.names=FALSE)
  d <- data.frame(symbol=s, ensembl_id=h$ensembl_gene_id[match(s,h$symbol)], family=rep(names(genes), lengths(genes)), stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(d$symbol), !anyDuplicated(d$ensembl_id), all(grepl("^ENSG[0-9]{11}$",d$ensembl_id)), all(s %in% h$symbol[h$locus_type=="gene with protein product"]))
  annotations <- c(HSPA="HSP70",HSPB="small_HSP",HSPC="HSP90",HSPD_HSPE="mitochondrial_chaperonin",HSPH="HSP110",DNAJ="DNAJ-C",CCT="TRiC_subunit",Co_chaperone="other",HSF="transcription_factor")
  d$subfamily <- unname(annotations[d$family]); d$subfamily[grepl("^DNAJA",s)] <- "DNAJ-A"; d$subfamily[grepl("^DNAJB",s)] <- "DNAJ-B"
  d$subfamily[s %in% c("HSPA12A","HSPA12B","HSPA13","HSPA14")] <- "atypical_HSP70"
  d$subfamily[s=="HSPE1"] <- "mitochondrial_co_chaperonin"
  d$subfamily[s=="HYOU1"] <- "GRP170"
  d$subfamily[s %in% c("CRYAA","CRYAB")] <- "alpha_crystallin"
  d$subfamily[s=="CCT6B"] <- "TRiC_zeta_paralog"
  d$subfamily[grepl("^BAG",s)] <- "BAG"
  d$subfamily[s %in% c("FKBP4","FKBP5","FKBP1A","PPIA")] <- "immunophilin"
  d$subfamily[s %in% c("STIP1","CDC37","AHSA1","PTGES3")] <- "HSP90_cofactor"
  d$subfamily[s=="STUB1"] <- "CHIP_E3"
  ids <- c(HSPA="583",HSPB="585",HSPC="586",HSPD_HSPE="587",HSPH="583",DNAJ="584",CCT="3670",Co_chaperone="1139",HSF="4117")
  d$source <- paste0("HGNC:",snapshot,":",h$hgnc_id[match(s,h$symbol)])
  tag <- function(flag, value) d$source[flag] <<- paste(d$source[flag],value,sep=";")
  for (f in names(ids)) tag(d$family==f & s %in% group(ids[[f]]), paste0("HGNC_group:",ids[[f]]))
  tag(s %in% manual,"curated_co_chaperone_or_immunophilin")
  archive <- c(HEATMAP_master_51="HSPA1A HSPA1B HSPA2 HSPA5 HSPA6 HSPA8 HSPA9 HSP90AA1 HSP90AB1 HSP90B1 TRAP1 HSPD1 HSPE1 HSPB1 HSPB2 HSPB3 CRYAA CRYAB HSPB6 HSPB7 HSPB8 DNAJA1 DNAJA2 DNAJA3 DNAJA4 DNAJB1 DNAJB2 DNAJB4 DNAJB6 DNAJC1 DNAJC3 DNAJC7 DNAJC10 BAG1 BAG2 BAG3 BAG4 BAG5 BAG6 STUB1 FKBP4 CDC37 AHSA1 STIP1 CCT2 CCT3 CCT4 CCT5 CCT6A CCT7 CCT8",
               HEATMAP_modules="HSPA5 HSPD1 DNAJB9 DNAJC3 HSP90AA1 HSP90AB1 HSPA8 HSPA1A HSPA1B HSPH1 HSPB1",
               Gene_lists_60="HSPA1A HSPA1B HSPA2 HSPA5 HSPA6 HSPA8 HSPA9 HSP90AA1 HSP90AB1 TRAP1 DNAJA1 DNAJA2 DNAJA3 DNAJA4 DNAJB1 DNAJB2 DNAJB4 DNAJB6 DNAJC1 DNAJC2 DNAJC3 DNAJC4 DNAJC5 DNAJC6 DNAJC7 DNAJC8 DNAJC9 DNAJC10 DNAJC11 DNAJC12 HSPD1 HSPE1 HSPB1 HSPB2 HSPB3 CRYAA CRYAB HSPB6 HSPB7 HSPB8 BAG1 BAG2 BAG3 BAG4 BAG5 BAG6 STUB1 FKBP1A FKBP4 CCT2 CCT3 CCT4 CCT5 CCT6A CCT7 CCT8 AHSA1 STIP1 CDC37 PPIA",
               I66_DAMPs_Alarmins="HSPA1A HSPA1B HSP90AA1 HSP90AB1")
  archive <- lapply(archive,split_words)
  archive$HEATMAP_annotated_46 <- c(setdiff(archive$HEATMAP_master_51,genes$CCT),"HSPA12A","HSPA12B")
  for (n in names(archive)) tag(s %in% archive[[n]],paste0("project:",n))
  k <- tab(paths[["kegg.tsv"]], col_names=c("pathway","gene")); k$gene <- sub("^hsa:","",k$gene)
  for (n in c("hsa04141","hsa04612")) {
    hit <- k$gene[k$pathway==paste0("path:",n)]; stopifnot(length(hit)>0)
    tag(h$entrez_id[match(s,h$symbol)] %in% hit,paste0("KEGG:",n))
  }
  sets <- list()
  for (file in c("hsf.gmt","atten.gmt","hsfreg.gmt","upr.gmt")) {
    line <- strsplit(readLines(paths[[file]],warn=FALSE),"\t",fixed=TRUE)[[1]]
    stopifnot(length(line)>2, grepl("^(HALLMARK|REACTOME)_",line[1]))
    tag(s %in% line[-(1:2)], paste0("MSigDB:",line[1]))
    sets[[paste0("HSP_OVERLAP_",line[1])]] <- s[s %in% line[-(1:2)]]
  }
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: членство в пути не доказывает регуляцию HSF1; используем продукты конкретной реакции, не весь pathway.
  reaction <- jsonlite::fromJSON(paths[["reactome_products.json"]]); stopifnot(reaction$stId=="R-HSA-5096380")
  targets <- union(sub(" .*", "",reaction$hasMember$displayName),"HSPB1")
  d$hsf1_target <- ifelse(s %in% targets,"reactome_curated","not_assessed")
  tag(s %in% targets,"Reactome:R-HSA-5082356;PMID:15270074(reaction_bibliography)")
  chip <- list(heat_shock=c("HSPA6","DNAJC7"), cancer=c("CCT6A"), shared=c("HSPD1","HSPE1","HSPA4L","HSP90AB1"))
  for (context in names(chip)) {
    hit <- s %in% chip[[context]]
    d$hsf1_target[hit & !(s %in% targets)] <- paste0("chip_",context,"_not_functionally_validated_here")
    tag(hit,paste0("PMID:22863008(ChIP_",context,")"))
  }
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: базальная экспрессия совместима с индукцией; неизвестное не означает конститутивное.
  d$inducible <- "not_assessed"
  inducible <- c(HSPA1A="heat_inducible",HSPA1B="heat_inducible",HSPA6="heat_inducible",DNAJB1="heat_inducible",HSPB1="heat_inducible",HSP90AA1="basal_and_heat_inducible",HSPA8="primarily_constitutive",HSP90AB1="primarily_constitutive",HSPA5="ER_stress_inducible",HSP90B1="ER_stress_inducible",HYOU1="hypoxia_ER_stress_inducible")
  d$inducible[match(names(inducible),s)] <- unname(inducible)
  tag(s %in% names(inducible),"manual_stress_class_context_dependent")
  tag(s %in% c("HSPA1A","HSPA1B","DNAJB1","HSPB1","HSP90AA1"),"Reactome:R-HSA-5082356(heat_response)")
  tag(s=="HSPA6","PMID:22863008(heat_induction)")
  tag(s %in% c("HSPA5","HSP90B1","HYOU1"),"ER_stress_annotation_manual")
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: сохраняем несколько компартментов и не отождествляем UniProt Cytoplasm с доказанным цитозолем.
  u <- tab(paths[["uniprot.tsv"]]); j <- match(s,u[["Gene Names (primary)"]]); loc <- sub("Note=.*$","",u[["Subcellular location [CC]"]][j]); loc <- gsub("\\{[^}]*\\}","",loc)
  rules <- c(cytosol="\\bcytosol\\b",cytoplasm="\\bcytoplasm(ic)?\\b",ER="endoplasmic reticulum",mitochondria="\\bmitochondri",nucleus="\\bnucle(us|ar|ol|oplasm)",membrane="\\bmembrane\\b",Golgi="\\bGolgi",lysosome="\\blysosom",secreted="\\bsecreted\\b",endosome="\\bendosom",cytoskeleton="\\bcytoskeleton\\b",cilium="\\bcili",peroxisome="\\bperoxisom",melanosome="\\bmelanosom")
  d$localization <- vapply(loc,function(z) {
    if (is.na(z) || !nzchar(z)) return("not_assessed")
    a <- names(rules)[vapply(rules,grepl,logical(1),x=z,ignore.case=TRUE,perl=TRUE)]
    if (length(a)) paste(a,collapse="|") else "other_see_UniProt"
  },character(1)); have <- !is.na(j); d$source[have] <- paste0(d$source[have],";UniProt:",u$Entry[j[have]])
  d <- d[order(match(d$family,names(genes)),d$subfamily,d$symbol),c("symbol","ensembl_id","family","subfamily","localization","inducible","hsf1_target","source")]
  strip <- function(x) sub("\\.[0-9]+$","",x)
  ix <- tab(index); ii <- which(ix$cancer_type=="TCGA-ACC" & grepl("augmented_star_gene_counts[.]tsv$",ix$file_path)); if (!length(ii)) stop("В индексе нет STAR-counts TCGA-ACC")
  f <- ix$file_path[ii[1L]]
  if (!file.exists(f)) {
    rel <- sub("^.*?/06_Data/","06_Data/",f,perl=TRUE)
    if (!startsWith(rel,"06_Data/")) stop("Невозможно восстановить относительный путь к STAR-counts")
    star_root <- Sys.getenv("HSP_STAR_ROOT", unset=file.path(dirname(here::here()), "PanCancerRPK"))
    f <- file.path(star_root,rel)
  }
  if (!file.exists(f) || !grepl("GENCODE v36", readLines(f,n=1L))) stop("Ожидался локальный STAR-файл GENCODE v36")
  t <- tab(f,skip=1); ti <- match(d$ensembl_id,strip(t$gene_id))
  gt <- readLines(gzfile(paths[["gencode26.gtf.gz"]]),warn=FALSE); gt <- gt[grepl("\tgene\t",gt,fixed=TRUE) & grepl('gene_id "ENSG',gt,fixed=TRUE)]
  gid <- strip(sub('.*gene_id "([^\"]+)".*','\\1',gt)); stopifnot(length(gid)>50000)
  toil <- tab(paths[["toil_probe.tsv"]]); stopifnot(nrow(toil)>50000)
  cov <- data.frame(symbol=d$symbol,ensembl_id=d$ensembl_id,tcga_star_example_v36=!is.na(ti),tcga_star_symbol_v36=t$gene_name[ti],gtex_v8_reference_v26=d$ensembl_id %in% gid,toil_reference_v23=d$ensembl_id %in% strip(toil$id),toil_symbol_v23=toil$gene[match(d$ensembl_id,strip(toil$id))])
  sets <- c(list(HSP_FULL=d$symbol,HSP_CHAPEROME=d$symbol[d$family!="HSF"],HSP_HSF1_TARGETS_CURATED=d$symbol[d$hsf1_target=="reactome_curated"]), setNames(split(d$symbol,d$family),paste0("HSP_",names(split(d$symbol,d$family)))), sets)
  message("Семейства: ", paste(names(table(d$family)),table(d$family),collapse="; "))
  stopifnot(all(lengths(sets)>0L),all(vapply(sets,function(x) !anyDuplicated(x) && all(x %in% d$symbol),logical(1))))
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  files <- file.path(out,c("panel_HSP.tsv","panel_HSP_coverage.tsv","panel_HSP.gmt","panel_HSP_symbols.txt","panel_HSP_provenance.tsv"))
  if (any(file.exists(files))) stop("Выходы уже существуют. Для проверки воспроизводимости задайте новый HSP_PANEL_OUTPUT_DIR.")
  readr::write_tsv(d,files[1]); readr::write_tsv(cov,files[2]); writeLines(vapply(names(sets),function(n) paste(c(n,"PanCancerRPK_HSP_v0.1",sets[[n]]),collapse="\t"),character(1)),files[3]); writeLines(paste(sprintf('"%s"',d$symbol),collapse=", "),files[4]);
  msig_url <- "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?fileType=gmt&geneSetName="
  urls <- c("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt", "https://www.genenames.org/cgi-bin/genegroup/download-all", "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession,gene_primary,cc_subcellular_location&query=%28organism_id%3A9606%20AND%20reviewed%3Atrue%29", "https://rest.kegg.jp/link/hsa/hsa04141+hsa04612", paste0(msig_url,c("REACTOME_HSF1_ACTIVATION","REACTOME_REGULATION_OF_HSF1_MEDIATED_HEAT_SHOCK_RESPONSE","REACTOME_ATTENUATION_PHASE","HALLMARK_UNFOLDED_PROTEIN_RESPONSE")), "https://reactome.org/ContentService/data/query/R-HSA-5096380", "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz", "https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap", "local:06_Data/tcga_file_index.tsv")
  meta <- data.frame(input=c(filenames,paste0("GDC_ACC:",basename(f))), source=urls, snapshot_date=snapshot, md5=unname(tools::md5sum(c(paths,f))))
  readr::write_tsv(meta,files[5])
  message("Панель: ",nrow(d)," x ",ncol(d),"; GMT: ",length(sets),"; мишени HSF1: ",sum(d$hsf1_target=="reactome_curated"),"; выходы: ",out)
  message("Без аннотации: TCGA=",paste(cov$symbol[!cov$tcga_star_example_v36],collapse=","),"; GTEx v8 GTF=",paste(cov$symbol[!cov$gtex_v8_reference_v26],collapse=","),"; Toil probe map=",paste(cov$symbol[!cov$toil_reference_v23],collapse=","))
  invisible(NULL)
}
tryCatch(main(),error=function(e){message("B09 ERROR: ",conditionMessage(e)); print(sessionInfo()); quit(status=1L)})
print(sessionInfo())
