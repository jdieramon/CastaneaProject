# Funciones auxiliares para el analisis del genoma de Castanea
# Mismo patron que Carietinum/AsparagusProject: cuentan loci por ventanas
# deslizantes a lo largo de cada cromosoma.
#
# Requieren en el entorno global:
#   - un data.frame/tibble con columnas: chr, start, stop (nombre a tu gusto,
#     ajusta 'dataset' mas abajo si usas otros nombres)
#   - chrsLength: tibble con columnas chr, chrLength (longitud de cada cromosoma)

byChr <- function(croms, dataset) {
  byChr <- data.frame(loci = numeric(), window = numeric(), chr = character()) %>%
    as_tibble()

  for (c in croms) {
    mychr <- c

    # Divide el cromosoma en ventanas deslizantes
    my_ir <- splitChr(mychr)

    # Añade n.loci como columna de metadatos
    mcols(my_ir)$loci <- addNloci(my_ir, dataset, mychr)

    tmp <- mcols(my_ir) %>%
      cbind(window = end(my_ir), chr = rep(mychr, length(end(my_ir)))) %>%
      as_tibble()

    byChr <- byChr %>% add_row(tmp)
  }

  byChr
}


addNloci <- function(ir, dataset, mychr) {
  loci <- c()
  for (w in 1:length(ir)) {
    swindow <- start(ir[w])
    ewindow <- end(ir[w])
    loci[w] <- dataset %>%
      filter(chr == mychr) %>%
      filter(start > swindow, stop <= ewindow) %>%
      nrow()
  }
  loci
}


splitChr <- function(mychr) {
  mychrlength <- chrsLength %>%
    filter(chr == mychr) %>%
    pull(chrLength)

  ir <- IRanges(start = c(1), width = mychrlength)
  irwind <- slidingWindows(x = ir, width = 1000000, step = 500000)
  irwind[[1]]
}
