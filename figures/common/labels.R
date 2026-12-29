ng_text <- function(x) {
  if (!is.character(x)) return(x)
  missing_text <- is.na(x)
  x <- gsub("([35]) Prime UTR", "\\1′UTR", x, fixed=FALSE)
  x <- gsub("([35])['’‘′ʼ] *(?=aQTL|aGene|aVariant|UTR|APA)", "\\1′", x, perl=TRUE)
  x <- gsub("([35])['’‘ʼ](?= |-|$)", "\\1′", x, perl=TRUE)
  x <- gsub("log2", "log₂", x, fixed=TRUE)
  x <- gsub("-log10", "−log₁₀", x, fixed=TRUE)
  x <- gsub("-log₁₀", "−log₁₀", x, fixed=TRUE)
  hit <- gregexpr("(?<![[:alnum:]_.])[+-]?[0-9]+(?:\\.[0-9]+)?[eE][+-]?[0-9]+(?![[:alnum:]_])", x, perl=TRUE)
  pieces <- regmatches(x,hit)
  if (any(lengths(pieces)>0L)) {
    regmatches(x,hit) <- lapply(pieces,function(z) {
      if (!length(z)) return(character())
      a <- sub("^-","−",sub("[eE].*$","",z))
      b <- as.integer(sub("^.*[eE]","",z))
      ifelse(b==0L,a,paste0(a," × 10",chartr("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹",as.character(b))))
    })
  }
  x[missing_text] <- NA_character_
  if (any(grepl("\\bP\\s*=\\s*0(?:\\.0+)?(?![.0-9×]| ×)",x,perl=TRUE)))
    warning("Check zero P label against unrounded results. No threshold inferred.")
  x
}

ng_grob <- function(g) {
  if (inherits(g,"text") && is.character(g$label)) {
    g$label <- ng_text(g$label)
    if (length(g$label)==1L && !is.na(g$label) && grepl("^P ?[=<>] ?[0-9]",g$label) &&
        !grepl("\n",g$label,fixed=TRUE)) {
      tail_text <- substring(g$label,2L)
      g$label <- as.expression(list(bquote(italic(P)*.(tail_text))))
    }
  }
  if (length(g$grobs)) g$grobs <- lapply(g$grobs,ng_grob)
  if (length(g$children)) for (k in seq_along(g$children)) g$children[[k]] <- ng_grob(g$children[[k]])
  g
}

ng_save <- function(filename,plot,...) {
  g <- if (inherits(plot,"patchwork")) patchwork::patchworkGrob(plot) else
       if (inherits(plot,"ggplot")) ggplot2::ggplotGrob(plot) else plot
  ggplot2::ggsave(filename=filename,plot=ng_grob(g),...)
}
