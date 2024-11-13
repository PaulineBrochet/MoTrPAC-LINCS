
library(DESeq2)
statistical_test_DESeq <- function(countList, controlPhenotype, metadata){
    features <- c()
    for(i in names(countList)){
        features <- unique(c(features, rownames(countList[[i]])))
    }
    rawData <- data.frame(Features = features)

    for(i in names(countList)){
        data <- countList[[i]]
        data$Features = rownames(data)
        rawData <- left_join(rawData, data)
    }

    # rawData <- na.omit(rawData)
    rownames(rawData) <- rawData$Features
    rawData$Features <- NULL

    phenotypes <- data.frame()

    for(i in names(countList)){
        tmp <- data.frame(Sample = colnames(countList[[i]]), Phenotype = rep(i, ncol(countList[[i]])))
        phenotypes <- rbind(phenotypes, tmp)
    }
    phenotypes <- left_join(phenotypes, metadata)

    phenotypes <- na.omit(phenotypes)
    rawData <- rawData[, colnames(rawData) %in% phenotypes$Sample]

    deseq <- DESeqDataSetFromMatrix( countData = round(rawData), colData = phenotypes, design=~ group + Phenotype + group:Phenotype)
    deseq$Phenotype <- factor( deseq$Phenotype, levels = unique(phenotypes$Phenotype))

    deseq <- DESeq( deseq)
    deseq_sizeF <- estimateSizeFactors( deseq)
    deseq_norm <- counts( deseq_sizeF, normalized=TRUE)

    listToReturn <- list(Normalization = deseq_norm)

    alltests <- names(countList)[names(countList) != controlPhenotype]

    deseq$group <- factor(deseq$group, levels = c("1w", "2w", "4w", "8w"))
    deseq$Phenotype <- factor(deseq$Phenotype, levels = c(controlPhenotype, alltests))

    alltests <- names(countList)[names(countList) != controlPhenotype]

    for(i in alltests){
        for(y in c('1w', '2w', '4w', '8w')){
            conditionPhenotype <- paste('Phenotype_', i, '_vs_', controlPhenotype, sep = '')
            deseq$group <- relevel(deseq$group, ref = y)
            deseq <- nbinomWaldTest(deseq)
            testDEG <- lfcShrink( deseq, coef = conditionPhenotype, type = "apeglm")

            listToReturn[[conditionPhenotype]][[y]] <- testDEG
        } 
    }

    # for(i in alltests){
    #     for(y in c('1w', '2w', '4w', '8w')){
    #         conditionPhenotype <- paste('Phenotype_', i, '_vs_', controlPhenotype, sep = '')
    #         conditionTimepoint <- paste('group', y, '.Phenotype', i, sep = '')
    #         if(y == '1w'){
    #             testDEG <- lfcShrink(deseq, coef = c("Phenotype", i, controlPhenotype), type = "apeglm")
    #         }
    #         else{
    #             testDEG <- lfcShrink( deseq, contrast=list(c(conditionPhenotype, conditionTimepoint)), type = "apeglm")
    #         }

    #         listToReturn[[conditionPhenotype]][[y]] <- testDEG
    #     } 
    # }

    return(listToReturn)
}







statistical_test_limma <- function(countList, tests, metadata){
    features <- c()
    for(i in names(countList)){
        features <- unique(c(features, rownames(countList[[i]])))
    }
    rawData <- data.frame(Features = features)

    phenotype <- data.frame()

    for(i in names(countList)){
        data <- countList[[i]]
        data$Features = rownames(data)

        tmp <- data.frame(Sample = colnames(data)[1:(ncol(data)-1)], Phenotype = rep(i, ncol(data)-1))
        tmp$Group <- character(nrow(tmp))
        for(y in 1:nrow(tmp)){
            tmp$Group[y] <- unique(metadata$group[metadata$bid == tmp$Sample[y]])
        }

        for(y in 1:(ncol(data)-1)){
            colnames(data)[y] <- paste(colnames(data)[y], '_', i, sep = '')
        }

        tmp$Sample <- colnames(data)[1:(ncol(data)-1)]
        rawData <- left_join(rawData, data)
        phenotype <- rbind(phenotype, tmp)
    }

    # rawData <- na.omit(rawData)
    rownames(rawData) <- rawData$Features
    rawData$Features <- NULL

    phenotype$Phenotype <- paste(phenotype$Phenotype, phenotype$Group, sep = '_')

    Phenotype <- phenotype$Phenotype
    design <- model.matrix(~ 0 + Phenotype)

    print(head(design))

    fit <- lmFit(rawData, design)

    listToReturn <- list()
    

    for(i in tests){
        for(y in c('1w', '2w', '4w', '8w')){
            data1 <- paste('Phenotype', strsplit(i, '_')[[1]][1], '_', y, sep = '')
            data2 <- paste('Phenotype', strsplit(i, '_')[[1]][2], '_', y, sep = '')
            contrast <- paste(data1, ' - ', data2, sep = '')
            contrast_matrix <- makeContrasts(contrast, levels = design)
            fit2 <- contrasts.fit(fit, contrast_matrix)
            fit2 <- eBayes(fit2)
            results <- topTable(fit2, adjust="fdr", number=Inf)

            listToReturn[[i]][[y]] <- results
        }
    }
    return(listToReturn)
}