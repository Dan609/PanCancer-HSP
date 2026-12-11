# Full exploratory HSP13; see docs/methods/hsp13_14_full_protocol.md.
source('scripts/utils/hsp_paired_input.R')
suppressPackageStartupMessages({library(igraph);library(parallel)})
qc0 <- fread('results/hsp_network/tables/HSP11_QC.tsv')
projects <- hsp_projects(qc0$project)
B <- hsp_envint('HSP_N_BOOT',999L); P <- hsp_envint('HSP_N_PERM',999L)
workers <- hsp_envint('HSP_CORES',4L)
out <- Sys.getenv('HSP13_OUT','results/HSP13_full'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
seeds <- c(13011L,13029L,13047L)
panel <- fread('data/panels/panel_HSP.tsv')[!grepl('^HSF',family)][order(family,symbol)]
rankrows <- function(M) t(apply(M,1L,rank))
Rmat <- function(M) { r <- suppressWarnings(cor(t(M),method='spearman')); r[!is.finite(r)] <- 0; r }
make_graph <- function(r, ij, frac=.1, thr=NULL) {
  v <- r[ij]; k <- which(v>0)
  if (is.null(thr)) k <- head(k[order(-v[k],k)],round(frac*length(v))) else k <- k[v[k]>=thr]
  g <- igraph::make_graph(as.vector(t(ij[k,,drop=FALSE])),n=nrow(r),directed=FALSE)
  E(g)$weight <- v[k]; g
}
q_seed <- function(g) {
  if(!ecount(g)) return(rep(NA_real_,length(seeds)))
  vapply(seeds,function(s){set.seed(s); modularity(cluster_louvain(g,weights=E(g)$weight,resolution=1))},numeric(1))
}
metric <- function(T,A,ij,adj=FALSE,cpe=NULL,detail=FALSE) {
  if(adj) {
    if(sd(cpe)==0) return(NA_real_)
    T <- hsp_residualize(rankrows(T),cpe); A <- hsp_residualize(rankrows(A),cpe)
  }
  rt <- Rmat(T); ra <- Rmat(A)
  gt <- make_graph(rt,ij); ga <- make_graph(ra,ij)
  qt <- q_seed(gt); qa <- q_seed(ga)
  d <- median(qt)-median(qa)
  if(!detail) return(d)
  list(delta=d,qt=qt,qa=qa,rt=rt,ra=ra,gt=gt,ga=ga)
}
secondary <- function(r,ij,fam) {
  defs <- c('top0.05','top0.1','top0.2','thr0.3','thr0.4','thr0.5')
  rbindlist(lapply(defs,function(def){
    g <- if(startsWith(def,'top')) make_graph(r,ij,as.numeric(sub('top','',def))) else make_graph(r,ij,thr=as.numeric(sub('thr','',def)))
    m <- ecount(g); comp <- components(g); ee <- ends(g,E(g),names=FALSE)
    data.table(def=def,edges=m,density=m/nrow(ij),modularity=median(q_seed(g)),lcc_frac=max(comp$csize)/vcount(g),
               transitivity=transitivity(g,type='global'),within_family_frac=if(m)mean(fam[ee[,1]]==fam[ee[,2]]) else NA_real_)
  }))
}
a <- list(); sec <- list(); ed <- list(); st <- list()
for(p in projects) {
  x <- hsp_load_paired(p,list(),min_pairs=25L); stopifnot(!is.null(x),nrow(x$pairs)==qc0[project==p,n])
  rk <- hsp_rank_matrix(x); gp <- panel[ensembl_id %in% rownames(rk$u)]
  TT <- rk$u[gp$ensembl_id,x$pairs$tumor,drop=FALSE]; AA <- rk$u[gp$ensembl_id,x$pairs$adjacent,drop=FALSE]
  c0 <- hsp_cpe(x$pairs$tumor); ok <- is.finite(c0)
  for(mode in c('all_pairs','CPE_complete','CPE_adjusted')) {
    complete <- mode!='all_pairs'; adj <- mode=='CPE_adjusted'
    take <- if(complete) which(ok) else seq_along(c0); n <- length(take); cp <- c0[take]
    if(complete && (n<15 || sd(cp)==0)) {
      a[[length(a)+1L]] <- data.table(project=p,mode=mode,n_pairs=n,status='insufficient_CPE'); next
    }
    T <- TT[,take,drop=FALSE]; A <- AA[,take,drop=FALSE]
    k <- apply(T,1,sd)>0 & apply(A,1,sd)>0
    T <- T[k,,drop=FALSE]; A <- A[k,,drop=FALSE]; genes <- gp$symbol[k]; fam <- gp$family[k]
    ij <- which(upper.tri(matrix(0,nrow(T),nrow(T))),arr.ind=TRUE)
    # Shared bootstrap indices on the exact same CPE pairs before/after adjustment.
    set.seed(13000L+2L*match(p,qc0$project)+complete)
    ib <- replicate(B,sample.int(n,replace=TRUE),simplify=FALSE)
    sw <- if(!adj)replicate(P,runif(n)<.5,simplify=FALSE) else list()
    obs <- metric(T,A,ij,adj,cp,TRUE); stopifnot(is.finite(obs$delta))
    eval <- function(xs,fun){ vals<-mclapply(xs,fun,mc.cores=workers,mc.set.seed=FALSE); stopifnot(all(vapply(vals,is.numeric,logical(1)))); unlist(vals) }
    b <- eval(ib,function(i) metric(T[,i,drop=FALSE],A[,i,drop=FALSE],ij,adj,cp[i])); nb <- sum(is.finite(b))
    pp <- eval(sw,function(j){t<-T;a<-A;t[,j]<-A[,j];a[,j]<-T[,j];metric(t,a,ij)}); np <- sum(is.finite(pp))
    ci <- if(nb==B)quantile(b,c(.025,.975),names=FALSE) else rep(NA_real_,2)
    pv <- if(!adj && np==P)(1+sum(abs(pp)>=abs(obs$delta)-1e-12))/(P+1) else NA_real_
    a[[length(a)+1L]] <- data.table(project=p,mode=mode,n_pairs=n,n_genes=length(genes),status='ok',
      Q_tumor=median(obs$qt),Q_adjacent=median(obs$qa),delta_Q=obs$delta,ci_low=ci[1],ci_high=ci[2],
      Q_tumor_min=min(obs$qt),Q_tumor_max=max(obs$qt),Q_adjacent_min=min(obs$qa),Q_adjacent_max=max(obs$qa),
      seed_delta_min=min(obs$qt-obs$qa),seed_delta_max=max(obs$qt-obs$qa),edges_tumor=ecount(obs$gt),edges_adjacent=ecount(obs$ga),
      density_tumor=ecount(obs$gt)/nrow(ij),density_adjacent=ecount(obs$ga)/nrow(ij),n_boot=nb,n_perm=np,p_label_exchange=pv)
    clip <- function(v) atanh(pmax(-.999999,pmin(v,.999999)))
    ed[[length(ed)+1L]] <- data.table(project=p,mode=mode,gene1=genes[ij[,1]],gene2=genes[ij[,2]],rho_tumor=obs$rt[ij],rho_adjacent=obs$ra[ij],delta_z=clip(obs$rt[ij])-clip(obs$ra[ij]))
    st[[length(st)+1L]] <- data.table(project=p,mode=mode,seed=seeds,Q_tumor=obs$qt,Q_adjacent=obs$qa,delta=obs$qt-obs$qa)
    sec[[length(sec)+1L]] <- rbindlist(list(tumor=secondary(obs$rt,ij,fam),adjacent=secondary(obs$ra,ij,fam)),idcol='tissue')[,`:=`(project=p,mode=mode)]
    message(p,' ',mode,' n=',n,' delta=',round(obs$delta,4),' bootstrap=',nb,' perm=',np)
  }
  rm(x,rk); invisible(gc())
}
main <- rbindlist(a,fill=TRUE)
main[,q_label_exchange_BH:=NA_real_]
main[mode=='all_pairs',q_label_exchange_BH:=p.adjust(p_label_exchange,'BH',n=length(projects))]
stopifnot(identical(main[mode=='all_pairs',project],projects))
fwrite(main,file.path(out,'HSP13_primary_modularity.tsv'),sep='\t',na='NA')
fwrite(rbindlist(sec),file.path(out,'HSP13_secondary_descriptive.tsv'),sep='\t',na='NA')
fwrite(rbindlist(ed),file.path(out,'HSP13_edges_descriptive.tsv'),sep='\t',na='NA')
fwrite(rbindlist(st),file.path(out,'HSP13_louvain_seeds.tsv'),sep='\t',na='NA')
writeLines(c(paste('Bootstrap:',B),paste('Label permutations:',P),paste('Louvain seeds:',paste(seeds,collapse=',')),capture.output(sessionInfo())),file.path(out,'HSP13_run.txt'))
message('HSP13 full complete')
