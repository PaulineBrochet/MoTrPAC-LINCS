myVolcanoPlot <- function(data, pvalueColumn, xLabel, cutoff, title){
    # We sort data by adjusted p value
    data <- na.omit(data)
    data <- data[order(data[, pvalueColumn]),]
    data$Signifivative <- ifelse(data[, pvalueColumn] <= cutoff, 'Yes', 'No')

    # We log convert the adjusted pvalue
    data$logpval <- -log10(data[, pvalueColumn])
    colnames(data)[2] <- 'logFC'

    # We create the plot
    p <- ggplot(data=data, aes(logFC, logpval, color=Signifivative)) +
        geom_point() +     
        geom_hline(yintercept=1.30, linetype="dashed", color = "black") +
        ylab('-log10(adjusted pvalue)') +
        xlab(xLabel) +
        theme_classic() +
        ggtitle(title) +
        theme(legend.position="none")
    
    return(p)
}


myTissueEnrichment <- function(x){
    gs<-GeneSet(geneIds=x,organism="Homo Sapiens",geneIdType=ENSEMBLIdentifier())
    output<-teEnrichment(inputGenes = gs)

    seEnrichmentOutput<-output[[1]]
    enrichmentOutput<-setNames(data.frame(assay(seEnrichmentOutput),row.names = rowData(seEnrichmentOutput)[,1]), colData(seEnrichmentOutput)[,1])
    enrichmentOutput$Tissue<-row.names(enrichmentOutput)

    p <- ggplot(enrichmentOutput,aes(x=reorder(Tissue,-Log10PValue),y=Log10PValue,label = Tissue.Specific.Genes,fill = Tissue))+
        geom_bar(stat = 'identity')+
        labs(x='', y = '-log10(P-Adjusted)')+
        theme_bw()+
        theme(legend.position="none")+
        theme(plot.title = element_text(hjust = 0.5,size = 20),axis.title = element_text(size=15))+
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),panel.grid.major= element_blank(),panel.grid.minor = element_blank())
    
    return(p)
}

myTissueEnrichmentList <- function(x){
    dataPlot <- data.frame()
    for(i in names(x)){
        gs<-GeneSet(geneIds=x[[i]],organism="Homo Sapiens",geneIdType=ENSEMBLIdentifier())
        output<-teEnrichment(inputGenes = gs)

        seEnrichmentOutput<-output[[1]]
        enrichmentOutput<-setNames(data.frame(assay(seEnrichmentOutput),row.names = rowData(seEnrichmentOutput)[,1]), colData(seEnrichmentOutput)[,1])
        enrichmentOutput$Tissue<-row.names(enrichmentOutput)
        enrichmentOutput <- enrichmentOutput[,c('Log10PValue', 'Tissue.Specific.Genes', 'Tissue')]
        enrichmentOutput$Group = rep(i, nrow(enrichmentOutput))
        dataPlot <- rbind(dataPlot, enrichmentOutput)
    }

    dataPlot <- dataPlot[dataPlot$Log10PValue > 0,]
    p <- ggplot(dataPlot,aes(x=reorder(Tissue,-Log10PValue),y=Log10PValue,label = Tissue.Specific.Genes,fill = Tissue))+
        geom_bar(stat = 'identity')+
        labs(x='', y = '-log10(P-Adjusted)')+
        theme_bw()+
        theme(legend.position="none")+
        theme(plot.title = element_text(hjust = 0.5,size = 20),axis.titless = element_text(size=15))+
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),panel.grid.major= element_blank(),panel.grid.minor = element_blank()) +
        facet_grid(. ~ Group)
    
    return(p)
}
