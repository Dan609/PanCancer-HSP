#!/usr/bin/env Rscript
# Adapter: INPUT_TSV OUTPUT_PDF PLOTTED_TSV. Display only.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==3L, capabilities('cairo'))
self <- sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])
source(file.path(dirname(normalizePath(self)), '..', 'style', 'plot_style.R'))
d <- read.delim(a[1], check.names=FALSE, colClasses='character')
stopifnot(nrow(d)>0L, !anyDuplicated(d[c('cohort','contrast')]))
for (k in c('estimate','lower','upper')) d[[k]] <- as.numeric(d[[k]])
stopifnot(all(is.finite(as.matrix(d[c('estimate','lower','upper')]))),
          all(d$lower<=d$estimate), all(d$estimate<=d$upper))
display <- d
display$row <- factor(seq_len(nrow(d)), levels=rev(seq_len(nrow(d))),
                      labels=rev(paste(d$cohort,d$contrast,sep=' / ')))
p <- ggplot2::ggplot(display,ggplot2::aes(y=row,x=estimate)) +
  ggplot2::geom_vline(xintercept=0,linetype='dashed',colour=palette_hsp[['neutral']]) +
  ggplot2::geom_segment(ggplot2::aes(x=lower,xend=upper,yend=row),linewidth=.30) +
  ggplot2::geom_point(ggplot2::aes(colour=estimate>=0),size=1.6) +
  ggplot2::scale_colour_manual(values=c('FALSE'=palette_hsp[['lower']], 'TRUE'=palette_hsp[['higher']]),guide='none') +
  ggplot2::labs(y=NULL,x='Effect (units from source table)') + theme_hsp()
ggplot2::ggsave(a[2],p,device=grDevices::cairo_pdf,width=3.9,height=max(1.8,.3*nrow(d)+.8))
write.table(d,a[3],sep='\t',quote=FALSE,row.names=FALSE)
