topGOBarplot_ext <- function (TopGORes, terms = 15, pvalTh = 0.01, plotTitle = NULL, 
                           palette = NULL, flip_x = FALSE) 
{
  if (is.null(palette)) {
    palette <- (grDevices::colorRampPalette(c("gold", "forestgreen")))(terms)
  }
  if (is.null(plotTitle)) {
    plotTitle = deparse(substitute(TopGORes))
  }
  # Add full GO term
  GO <- as.list(GO.db::GOTERM)
  
  # add the complete GO term name
  TopGORes['extTerm'] <- stringr::str_wrap(sapply(as.character(TopGORes[['GO.ID']]),
                                                  function(x) X = GO[[x]]@Term))
  
  TopGORes$Statistics <- ifelse(grepl("<", TopGORes$Statistics), 
                                1e-30, TopGORes$Statistics)
  ResOrdered <- TopGORes %>% dplyr::arrange(desc(as.numeric(Statistics))) %>% 
    dplyr::mutate(GO.ID = factor(GO.ID, levels = GO.ID)) %>% 
    dplyr::slice_tail(n = terms)
  MaxVal <- round(max(-log10(as.numeric(ResOrdered$Statistics))), 
                  0) + 1
  if (flip_x == TRUE) {
    GO_BP <- ggplot(data = ResOrdered, aes(x = .data$GO.ID, 
                                           y = log10(as.numeric(.data$Statistics)), fill = .data$GO.ID)) + 
      geom_bar(stat = "identity", aes(alpha = 0.75)) + 
      geom_text(aes(y = 0), label = ResOrdered$extTerm, hjust = 1.01) + 
      scale_y_continuous(breaks = seq(-MaxVal, 0, 2), labels = abs(seq(-MaxVal, 
                                                                       0, 2)), limits = c(-MaxVal, 0), expand = c(0.025, 
                                                                                                                  0.025)) + geom_hline(yintercept = log10(pvalTh), 
                                                                                                                                       col = "darkred", lty = "longdash")
  }
  else {
    GO_BP <- ggplot(data = ResOrdered, aes(x = .data$GO.ID, 
                                           y = -log10(as.numeric(.data$Statistics)), fill = .data$GO.ID)) + 
      geom_bar(stat = "identity", aes(alpha = 0.75)) + 
      geom_text(aes(y = 0), label = ResOrdered$extTerm, hjust = -0.01) + 
      scale_y_continuous(breaks = seq(0, MaxVal, 2), labels = abs(seq(0, 
                                                                      MaxVal, 2)), limits = c(0, MaxVal), expand = c(0.025, 
                                                                                                                     0.025)) + geom_hline(yintercept = -log10(pvalTh), 
                                                                                                                                          col = "darkred", lty = "longdash")
  }
  GO_BP <- GO_BP + coord_flip() + scale_fill_manual(values = palette) + 
    labs(x = "", y = "-log10 PValue", title = plotTitle) + 
    theme_bw() + theme(legend.position = "none", axis.title.x = element_text(face = "bold", 
                                                                             colour = "grey30", size = 12), plot.title = element_text(face = "bold", 
                                                                                                                                      colour = "darkred", size = 12))
  return(GO_BP)
}

topGOBarplotAll_ext <- function (TopGOResAll, TopGOResDown, TopGOResUp, terms = 15, 
                              pvalTh = 0.01, plotTitle = NULL, cols = NULL) 
{
  if (is.null(plotTitle)) {
    plotTitle = "TopGO Analysis"
  }
  if (is.null(cols) | is.null(names(cols))) {
    cols <- c(All = "forestgreen", Down = "blue", Up = "red")
    warning("If you did specify the 'cols' argument please make sure to corectly\n                set names. See `?topGOBarplotAll`")
  }
  else {
    warning("Please make sure you specified names of the cols vector correctly.\n                See `?topGOBarplotAll`")
  }
  pals <- lapply(cols, {
    function(el) (grDevices::colorRampPalette(c("gold", el)))(terms)
  })
  BPs <- list()
  if (!missing(TopGOResAll)) {
    BarAll <- topGOBarplot_ext(TopGOResAll, terms = terms, pvalTh = pvalTh, 
                            plotTitle = paste(plotTitle, " All DEGs"), palette = pals$All)
    BPs[[length(BPs) + 1]] <- BarAll
  }
  if (!missing(TopGOResDown)) {
    BarDown <- topGOBarplot_ext(TopGOResDown, terms = terms, 
                             pvalTh = pvalTh, flip_x = TRUE, plotTitle = paste(plotTitle, 
                                                                               " DownReg DEGs"), palette = pals$Down)
    BPs[[length(BPs) + 1]] <- BarDown
  }
  if (!missing(TopGOResUp)) {
    BarUp <- topGOBarplot_ext(TopGOResUp, terms = terms, pvalTh = pvalTh, 
                           plotTitle = paste(plotTitle, " UpReg DEGs"), palette = pals$Up)
    BPs[[length(BPs) + 1]] <- BarUp
  }
  grid.arrange(grobs = BPs, ncol = length(BPs))
}