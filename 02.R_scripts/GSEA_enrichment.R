library(msigdbr)
library(fgsea)


GSEA_deseq_results_specific <- function(
    
)


GSEA_deseq_results <- function(deseqList, listGenes){

    enrichmentAnalysis <- list()

    # Retrieve human H (hallmark) gene set
    msigdbr_df <- msigdbr(species = "Rattus norvegicus", category = "C2")
    # fixing format to work with fgsea
    pathwaysH = split(x = msigdbr_df$entrez_gene, f = msigdbr_df$gs_name)

    # Convert gene name to gene ID
    convTable <- FEATURE_TO_GENE[, c('entrez_gene', 'feature_ID')]
    convTable <- unique(convTable)

    for(i in names(deseqList)){
        if(i != 'Normalization'){
            data <- data.frame(deseqList[[i]], check.names = FALSE)
            data$feature_ID <- rownames(data)
            data <- suppressWarnings(left_join(data, convTable))

            for(y in c('1w', '2w', '4w', '8w')){
                myData <- na.omit(data, cols = paste(y, '.pvalue', sep = ''))
                minPvalue <- min(myData[, paste(y, '.pvalue', sep = '')][myData[, paste(y, '.pvalue', sep = '')] > 0])
                myData[, paste(y, '.pvalue', sep = '')][myData[, paste(y, '.pvalue', sep = '')] == 0] <- minPvalue/1000

                myData$Rank <- -log10(myData[, paste(y, '.pvalue', sep = '')]) * sign(myData[, paste(y, '.log2FoldChange', sep = '')])
                myData$Rank <- -myData$Rank

                myData <- myData[myData$feature_ID %in% listGenes[[y]],]

                features <- myData$Rank
                names(features) <- myData$entrez_gene
                features <- features[is.na(names(features)) == FALSE]

                fgseaRes <- suppressWarnings(fgsea(pathways=pathwaysH, features))

                enrichmentAnalysis[[i]][[y]] <- fgseaRes
            }
        }
    }

    return(enrichmentAnalysis)
}


