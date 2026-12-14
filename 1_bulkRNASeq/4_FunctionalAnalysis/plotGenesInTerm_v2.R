plotGenesInTerm_v2 <- function(TopGOResults, GOdata, SE, nterms=12, ngenes=8,
                               plotTitle=NULL, Interactive=FALSE, fillCol='forestgreen'){
  
  TopGOResults$Statistics <- ifelse(grepl('<', TopGOResults$Statistics), 1e-30,
                                    TopGOResults$Statistics)
  
  ResOrdered <- transform(TopGOResults,
                          GO.ID=reorder(GO.ID,
                                        -as.numeric(Statistics)))[1:nterms,]
  
  GeneOnt <- as.list(GO.db::GOTERM)
  
  finalDF <- data.frame()
  
  for (i in seq(nterms)){
    if (!is.na(ResOrdered$GO.ID[i])) {
      
      GOid <- as.character(ResOrdered$GO.ID[i])
      
      GOextTerm <- stringr::str_wrap(
        sapply(as.character(ResOrdered$GO.ID[i]),
               function(x) GeneOnt[[x]]@Term)
      )
      GOterm <- as.character(paste0(GOextTerm, " (", GOid, ")"))
      
      Genes <- topGO::genesInTerm(GOdata, GOid)
      Scores <- topGO::scoresInTerm(GOdata, GOid)
      
      GOdf <- as.data.frame(cbind(Gene=unlist(Genes), Score=unlist(Scores)),
                            row.names = FALSE) %>%
        filter(Score == 2) %>%
        mutate(
          GOid = case_when(TRUE ~ GOid),
          GOterm = case_when(TRUE ~ GOterm)
        ) %>%
        mutate(across(c(GOterm, Gene), as.factor)) %>%
        mutate(across(c(Score), as.integer))
      
      idx <- match(GOdf$Gene, rownames(SE))
      GOdf$FDR <- rowData(SE)$FDR[idx]
      GOdf$logFC <- rowData(SE)$logFC[idx]
      
      GOdf <- GOdf %>%
        arrange(FDR) %>%
        slice_head(n = ngenes)
      
      finalDF <- as.data.frame(rbind(finalDF, GOdf))
      
    } else {
      next
    }
  }
  
  if (is.null(plotTitle)) {
    plotTitle = "Genes in Term"
  }
  
  sub <- paste("Top", nterms, "GO terms | Top", ngenes, "genes by FDR")
  
  BP <- ggplot(finalDF, aes(y=GOterm, x=.data$Score, fill=.data$FDR, label=.data$Gene, label2=GOid)) +
    geom_col(col = 'white', alpha = 0.6, width = 1) +
    scale_fill_gradient(low = fillCol, high = "grey90") +
    scale_y_discrete(limits = rev(levels(finalDF$GOterm))) +
    labs(x='Genes in Term', y='GO Terms',
         title=plotTitle, subtitle=sub) +
    theme_bw() +
    theme(plot.title=element_text(hjust=0.5),
          plot.subtitle = element_text(size=12, hjust=0.5),
          text = element_text(size = 15),
          axis.text = element_text(size = 14),
          axis.text.x = element_blank(),
          axis.ticks.x =element_blank(),
          axis.ticks.y = element_blank())
  
  if (Interactive == TRUE){
    BP <- plotly::ggplotly(BP) %>%
      plotly::layout(title = list(text = paste0(plotTitle, '<br>', '<sup>', sub)))
    return(BP)
    
  } else {
    BP <- BP + geom_text(size = 3.5, position = position_stack(vjust = 0.5))
    return(BP)
  }
}