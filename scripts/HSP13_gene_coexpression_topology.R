# HSP13_gene_coexpression_topology.R
# Вход: checksum-verified GDC STAR counts via B10 manifest, data/panels/panel_HSP.tsv.
# Выход: results/HSP13/*.tsv (топология, рёбра, хабы, сводка), graphml, PDF с heatmap и сетями
# Установка: install.packages(c('igraph','readr','dplyr','tidyr','ggplot2','circlize','here'));
#            BiocManager::install(c('ComplexHeatmap','TCGAbiolinks'))

source('scripts/utils/hsp_paired_input.R')
cfg<-list(projects=hsp_projects(c('TCGA-BRCA','TCGA-KIRC','TCGA-LUAD')),fdr=.05)
suppressPackageStartupMessages({
  library(igraph); library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ComplexHeatmap); library(circlize); library(parallel)
})

par <- list(
  min_pairs = 25,
  thresholds = c(0.3, 0.4, 0.5),     # абсолютные пороги для положительных рёбер (Spearman)
  top_fracs = c(0.05, 0.10, 0.20),   # плотностно-согласованные сети: доля сильнейших положительных рёбер
  primary_def = 'top0.1',
  n_boot = hsp_envint('HSP_N_BOOT',199L), n_perm = hsp_envint('HSP_N_PERM',199L), cores = hsp_envint('HSP_CORES',2L),
  exclude_family_regex = '^HSF',
  cpe_residualize = FALSE,           # чувствительность: убрать ранг чистоты опухоли из рангов
  seed = 42
)
RNGkind("L'Ecuyer-CMRG"); set.seed(par$seed)
par$cpe_residualize <- Sys.getenv('HSP13_CPE','0')=='1'; par$complete <- Sys.getenv('HSP13_COMPLETE','0')=='1'||par$cpe_residualize
mode <- if(par$cpe_residualize)'CPE_adjusted' else if(par$complete)'CPE_complete' else 'all_pairs'
dir_out <- file.path(Sys.getenv('HSP13_OUT','results/HSP13'),mode)
dir.create(file.path(dir_out, 'graphml'), recursive = TRUE, showWarnings = FALSE)

panel <- read_tsv('data/panels/panel_HSP.tsv', show_col_types = FALSE) %>% filter(!grepl(par$exclude_family_regex, family))
qc<-list()
defs <- c(paste0('thr', par$thresholds), paste0('top', par$top_fracs))
metric_names <- c('n_edges', 'density', 'mean_degree', 'transitivity', 'mean_clustering', 'modularity',
                  'n_communities', 'lcc_frac', 'mean_path', 'assort_family', 'within_family_frac',
                  'degree_centralization')


# ---- сеть из корреляционной матрицы ----
build_graph <- function(R, def, fam) {
  ut <- upper.tri(R)
  if (startsWith(def, 'thr')) {
    keep <- ut & R >= as.numeric(sub('thr', '', def))
  } else {
    q <- as.numeric(sub('top', '', def)); vals <- R[ut]; ix<-which(ut); eligible<-which(vals>0)
    chosen<-head(eligible[order(-vals[eligible],ix[eligible])],round(q*length(vals)))
    keep <- ut; keep[]<-FALSE; keep[ix[chosen]]<-TRUE
  }
  idx <- which(keep, arr.ind = TRUE)
  if (nrow(idx) == 0) {
    g <- make_empty_graph(n = nrow(R), directed = FALSE); V(g)$name <- rownames(R)
  } else {
    g <- graph_from_data_frame(
      data.frame(from = rownames(R)[idx[, 1]], to = rownames(R)[idx[, 2]], weight = R[idx]),
      directed = FALSE, vertices = data.frame(name = rownames(R)))
  }
  V(g)$family <- fam[V(g)$name]
  g
}

net_metrics <- function(g) {
  n <- vcount(g); m <- ecount(g)
  comp <- components(g); lc <- which.max(comp$csize)
  gl <- induced_subgraph(g, which(comp$membership == lc))
  fam_idx <- as.integer(factor(V(g)$family))
  cl <- if (m > 0) cluster_walktrap(g, weights = E(g)$weight) else NULL
  e <- if (m > 0) ends(g, E(g), names = FALSE) else NULL
  out <- c(n_edges = m, density = edge_density(g), mean_degree = 2 * m / n,
           transitivity = transitivity(g, type = 'global'),
           mean_clustering = transitivity(g, type = 'average', isolates = 'zero'),
           modularity = if (!is.null(cl)) modularity(cl) else NA_real_,
           n_communities = if (!is.null(cl)) length(cl) else NA_real_,
           lcc_frac = max(comp$csize) / n,
           mean_path = if (vcount(gl) > 1) mean_distance(gl, directed = FALSE, unconnected = FALSE) else NA_real_,
           assort_family = if (m > 0) assortativity_nominal(g, fam_idx, directed = FALSE) else NA_real_,
           within_family_frac = if (m > 0) mean(fam_idx[e[, 1]] == fam_idx[e[, 2]]) else NA_real_,
           degree_centralization = centr_degree(g, loops = FALSE)$centralization)
  out[is.nan(out)] <- NA_real_
  out
}

clipz <- function(r) atanh(pmin(pmax(r, -0.999999), 0.999999))

rep_stats <- function(UT, UA, fam, keep_R = FALSE) {
  RT <- suppressWarnings(cor(t(UT), method = 'spearman')); RA <- suppressWarnings(cor(t(UA), method = 'spearman'))
  RT[is.na(RT)] <- 0; RA[is.na(RA)] <- 0; diag(RT) <- 1; diag(RA) <- 1
  ut <- upper.tri(RT); G <- nrow(RT)
  mk <- function(R) t(vapply(defs, function(d) net_metrics(build_graph(R, d, fam)), numeric(length(metric_names))))
  sT <- (rowSums(RT) - 1) / (G - 1); sA <- (rowSums(RA) - 1) / (G - 1)
  o <- list(D = (clipz(RT) - clipz(RA))[ut], strT = sT, strA = sA, dstr = sT - sA,
            metT = mk(RT), metA = mk(RA))
  if (keep_R) { o$RT <- RT; o$RA <- RA }
  o
}

to_arr <- function(lst, nm) array(unlist(lapply(lst, function(z) as.numeric(z[[nm]]))),
                                  dim = c(length(defs), length(metric_names), length(lst)))

# ---- рисунки ----
plot_heatmaps <- function(RT, RA, fam, title) {
  cols <- setNames(hcl.colors(length(unique(fam)), 'Dark 3'), sort(unique(fam)))
  col_r <- colorRamp2(c(-1, 0, 1), c('#2166AC', 'white', '#B2182B'))
  dz <- clipz(RT) - clipz(RA)
  col_d <- colorRamp2(c(-1, 0, 1), c('#2166AC', 'white', '#B2182B'))
  ha <- HeatmapAnnotation(family = fam, col = list(family = cols), show_annotation_name = FALSE)
  la <- rowAnnotation(family = fam, col = list(family = cols), show_legend = FALSE, show_annotation_name = FALSE)
  h <- function(M, nm, ttl, col, left = NULL) Heatmap(M, name = nm, col = col, cluster_rows = FALSE, cluster_columns = FALSE,
                                                      show_row_names = FALSE, show_column_names = FALSE,
                                                      top_annotation = ha, left_annotation = left, column_title = ttl)
  draw(h(RA, 'rho (adjacent)', 'Adjacent', col_r, la) + h(RT, 'rho (tumor)', 'Tumor', col_r) +
         h(dz, 'delta z', 'Tumor - adjacent', col_d), column_title = title)
}
plot_networks <- function(gT, gA, fam, title) {
  cols <- setNames(hcl.colors(length(unique(fam)), 'Dark 3'), sort(unique(fam)))
  a <- seq(0, 2 * pi, length.out = vcount(gT) + 1)[-1]; lay <- cbind(cos(a), sin(a))
  op <- par(mfrow = c(1, 2), mar = c(1, 1, 2, 1)); on.exit(par(op))
  for (nm in c('Adjacent', 'Tumor')) {
    g <- if (nm == 'Tumor') gT else gA
    hub <- names(head(sort(igraph::degree(g), decreasing = TRUE), 5L))
    igraph::plot.igraph(g, layout = lay, vertex.size = 4, vertex.label = ifelse(V(g)$name %in% hub, V(g)$name, NA),
         vertex.label.cex = 0.6, vertex.color = cols[V(g)$family], vertex.frame.color = NA,
         edge.width = 0.3 + 2 * E(g)$weight, edge.color = adjustcolor('grey30', 0.4),
         main = paste(nm, '|', ecount(g), 'edges'))
  }
  mtext(title, outer = FALSE, side = 1, line = -1)
  legend('bottomleft', legend = names(cols), pch = 21, pt.bg = cols, cex = 0.55, bty = 'n')
}

# ---- основной цикл по когортам ----
topo_l <- list(); edge_l <- list(); hub_l <- list()
for (p in cfg$projects) {
  tryCatch(withCallingHandlers({
    x <- hsp_load_paired(p, cfg, min_pairs = par$min_pairs); if (is.null(x)) next
    rk <- hsp_rank_matrix(x)
    gp <- panel[panel$ensembl_id %in% rownames(rk$u), ]; gp <- gp[order(gp$family, gp$symbol), ]
    UT <- rk$u[gp$ensembl_id, x$pairs$tumor, drop = FALSE]; UA <- rk$u[gp$ensembl_id, x$pairs$adjacent, drop = FALSE]
    rownames(UT) <- rownames(UA) <- gp$symbol
    fam <- setNames(gp$family, gp$symbol)
    cpe<-hsp_cpe(x$pairs$tumor)
    if(par$complete){ok<-is.finite(cpe); UT<-UT[,ok,drop=FALSE];UA<-UA[,ok,drop=FALSE]; cpe<-cpe[ok]}
    rankrows<-function(M){a<-t(apply(M,1,rank));dimnames(a)<-dimnames(M);a}
    adjust<-function(T,A,v){if(par$cpe_residualize)list(T=hsp_residualize(rankrows(T),v),A=hsp_residualize(rankrows(A),v))else list(T=T,A=A)}
    n <- ncol(UT); stopifnot(n>=par$min_pairs); keep<-apply(UT,1,sd)>0 & apply(UA,1,sd)>0
    UT<-UT[keep,,drop=FALSE];UA<-UA[keep,,drop=FALSE];fam<-fam[keep];G<-nrow(UT)
    qc[[p]]<-data.frame(project=p,n_pairs=n,n_panel=G,mode=mode,n_boot=par$n_boot,n_perm=if(par$cpe_residualize)0 else par$n_perm)
    message(p, ': ', n, ' пар, ', G, ' генов')
    
    obs0 <- adjust(UT,UA,cpe); obs <- rep_stats(obs0$T, obs0$A, fam, keep_R = TRUE)
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: бутстрэп по пациентам даёт интервалы; обмен меток опухоль/норма внутри пациента даёт нулевое распределение
    # Generate random indices serially so results do not depend on worker count.
    boot_indices <- replicate(par$n_boot, sample.int(n, replace = TRUE), simplify = FALSE)
    boot <- mclapply(boot_indices, function(i) {
      a <- adjust(UT[,i,drop=FALSE], UA[,i,drop=FALSE], cpe[i]); rep_stats(a$T,a$A,fam)
    }, mc.cores = par$cores, mc.set.seed = FALSE)
    # Exchangeability of paired tissue labels is stronger than equality of correlations alone.
    # Adjusted branch is bootstrap-only: observed-label residuals are not exchangeable.
    perm <- if (par$cpe_residualize) list(obs) else {
      swaps <- replicate(par$n_perm, runif(n) < 0.5, simplify = FALSE)
      mclapply(swaps, function(sw) {
        TT <- UT; AA <- UA; TT[, sw] <- UA[, sw]; AA[, sw] <- UT[, sw]
        rep_stats(TT, AA, fam)
      }, mc.cores = par$cores, mc.set.seed = FALSE)
    }
    stopifnot(all(vapply(c(boot, perm), function(r) is.list(r) && !is.null(r$D), logical(1))))
    
    dm_obs <- obs$metT - obs$metA
    dm_boot <- to_arr(boot, 'metT') - to_arr(boot, 'metA'); dm_perm <- to_arr(perm, 'metT') - to_arr(perm, 'metA')
    ci_lo <- apply(dm_boot, c(1, 2), quantile, probs = 0.025, na.rm = TRUE)
    ci_hi <- apply(dm_boot, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
    p_perm <- (1 + apply(abs(dm_perm) >= array(abs(dm_obs), dim = dim(dm_perm)), c(1, 2), sum, na.rm = TRUE)) / (dim(dm_perm)[3] + 1)
    den<-apply(is.finite(dm_perm),c(1,2),sum);p_perm<-p_perm*(dim(dm_perm)[3]+1)/(den+1)
    p_perm[is.na(dm_obs)|den<.9*par$n_perm|par$cpe_residualize|apply(dm_perm,c(1,2),function(v)length(unique(na.omit(v)))<2)] <- NA
    topo_l[[p]] <- data.frame(project = p, expand.grid(def = defs, metric = metric_names, stringsAsFactors = FALSE),
                              tumor = as.vector(obs$metT), adjacent = as.vector(obs$metA), delta = as.vector(dm_obs),
                              ci_lo = as.vector(ci_lo), ci_hi = as.vector(ci_hi), p_perm = as.vector(p_perm))
    
    ij <- which(upper.tri(obs$RT), arr.ind = TRUE)
    Dperm <- do.call(rbind, lapply(perm, `[[`, 'D'))
    pe <- (1 + colSums(abs(Dperm) >= rep(abs(obs$D), each = nrow(Dperm)))) / (nrow(Dperm) + 1)
    if(par$cpe_residualize)pe[]<-NA_real_
    edge_l[[p]] <- data.frame(project = p, gene1 = rownames(UT)[ij[, 1]], gene2 = rownames(UT)[ij[, 2]],
                              fam1 = fam[ij[, 1]], fam2 = fam[ij[, 2]], rho_tumor = obs$RT[ij], rho_adjacent = obs$RA[ij],
                              delta_z = obs$D, p_perm = pe, fdr = p.adjust(pe, 'BH'))
    
    Sb <- do.call(rbind, lapply(boot, `[[`, 'dstr')); Sp <- do.call(rbind, lapply(perm, `[[`, 'dstr'))
    ph <- (1 + colSums(abs(Sp) >= rep(abs(obs$dstr), each = nrow(Sp)))) / (nrow(Sp) + 1)
    if(par$cpe_residualize)ph[]<-NA_real_
    hub_l[[p]] <- data.frame(project = p, gene = rownames(UT), family = fam, strength_tumor = obs$strT, strength_adjacent = obs$strA,
                             delta = obs$dstr, ci_lo = apply(Sb, 2, quantile, probs = 0.025, na.rm = TRUE),
                             ci_hi = apply(Sb, 2, quantile, probs = 0.975, na.rm = TRUE), p_perm = ph, fdr = p.adjust(ph, 'BH'))
    
    gT <- build_graph(obs$RT, par$primary_def, fam); gA <- build_graph(obs$RA, par$primary_def, fam)
    write_graph(gT, file.path(dir_out, 'graphml', paste0(p, '_tumor_', par$primary_def, '.graphml')), format = 'graphml')
    write_graph(gA, file.path(dir_out, 'graphml', paste0(p, '_adjacent_', par$primary_def, '.graphml')), format = 'graphml')
    pdf(file.path(dir_out, paste0('HSP13_', p, '.pdf')), width = 13, height = 6.5)
    plot_heatmaps(obs$RT, obs$RA, fam, p); plot_networks(gT, gA, fam, p)
    dev.off()
  }, error = function(e) {
    if (Sys.getenv('HSP_DEBUG') == '1') print(sys.calls())
  }), error = function(e) stop(p, ': ', conditionMessage(e),call.=FALSE))
}

# ---- сводка по когортам ----
topo <- bind_rows(topo_l); edges <- bind_rows(edge_l); hubs <- bind_rows(hub_l)
if (nrow(topo) == 0) stop('Нет результатов')
stopifnot(identical(names(qc), cfg$projects))
topo$fdr<-p.adjust(topo$p_perm,'BH');write_tsv(bind_rows(qc),file.path(dir_out,'HSP13_QC.tsv'))
writeLines(c(paste('Seed:', par$seed), paste('Workers:', par$cores), paste('Mode:', mode), paste('Projects:', paste(cfg$projects, collapse=','))), file.path(dir_out,'HSP13_run_parameters.txt'))
write_tsv(topo, file.path(dir_out, 'HSP13_topology_by_cohort.tsv'))
write_tsv(edges, file.path(dir_out, 'HSP13_edges_by_cohort.tsv'))
write_tsv(hubs, file.path(dir_out, 'HSP13_hubs_by_cohort.tsv'))

# равные веса когорт; интервал - бутстрэп по когортам
pooled <- topo %>% group_by(def, metric) %>%
  summarise(k = sum(!is.na(delta)), mean_delta = mean(delta, na.rm = TRUE),
            lo = if(k>=2) quantile(replicate(4999, mean(sample(delta[is.finite(delta)], replace = TRUE))), 0.025) else NA_real_,
            hi = if(k>=2) quantile(replicate(4999, mean(sample(delta[is.finite(delta)], replace = TRUE))), 0.975) else NA_real_, .groups = 'drop')
write_tsv(pooled, file.path(dir_out, 'HSP13_topology_pooled.tsv'))

conv <- edges %>% group_by(gene1, gene2, fam1, fam2) %>%
  summarise(k = n(), n_up = sum(fdr < cfg$fdr & delta_z > 0), n_down = sum(fdr < cfg$fdr & delta_z < 0),
            mean_delta_z = mean(delta_z), .groups = 'drop') %>% arrange(desc(pmax(n_up, n_down)))
write_tsv(conv, file.path(dir_out, 'HSP13_edge_convergence.tsv'))

pt <- topo %>% filter(def == par$primary_def) %>% mutate(cancer = sub('^TCGA-', '', project), sig = p_perm < 0.05)
g <- ggplot(pt, aes(delta, cancer, colour = sig)) + geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi)) + facet_wrap(~ metric, scales = 'free_x') +
  scale_colour_manual(values = c(`TRUE` = '#B2182B', `FALSE` = 'grey50'), name = 'perm p < 0.05') +
  labs(x = 'tumor - adjacent (bootstrap 95% CI)', y = NULL, title = paste('Topology, network:', par$primary_def)) +
  theme_bw(base_size = 9)
ggsave(file.path(dir_out, 'HSP13_topology_forest.pdf'), g, width = 12, height = 9)
ggsave(file.path(dir_out, 'HSP13_topology_forest.png'), g, width = 12, height = 9, dpi = 300)
writeLines(capture.output(sessionInfo()), file.path(dir_out, 'sessionInfo_HSP13.txt'))
message('HSP13 завершён')