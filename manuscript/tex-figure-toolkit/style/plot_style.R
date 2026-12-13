# Use grDevices::cairo_pdf (if capabilities('cairo')) for embedded text.
palette_hsp <- c(lower='#2563a5', higher='#ad3346', ink='#232b35', neutral='#8390a0', band='#f0f3f7')
theme_hsp <- function(base_size=9.2, base_family='DejaVu Sans') {
  ggplot2::theme_classic(base_size=base_size, base_family=base_family) +
    ggplot2::theme(axis.title=ggplot2::element_text(face='bold', size=10),
      axis.text=ggplot2::element_text(colour=palette_hsp[['ink']], size=8.5),
      axis.line=ggplot2::element_line(linewidth=.22),
      plot.title=ggplot2::element_text(face='bold', size=11),
      legend.key=ggplot2::element_blank(), legend.position='bottom')
}
