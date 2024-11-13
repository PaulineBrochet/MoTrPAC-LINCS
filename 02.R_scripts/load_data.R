load_norm_data <- function(NORMALIZED_DATA){
    for(i in names(NORMALIZED_DATA)){
        data <- NORMALIZED_DATA[[i]]
        if(i == 'Atac_seq'){
            rownames(data) <- data$viallabel
            colnames(data) <- as.character(data[2,])
            data <- data[3:nrow(data), 2:ncol(data)]
        }
        else if(i == 'RRBS'){
            rownames(data) <- data$viallabel
            colnames(data) <- as.character(data[2,])
            data <- data[4:nrow(data), 2:ncol(data)]
        }
        else if(i == 'Metabolites'){
            rownames(data) <- make.unique(data$feature_ID)
            data <- data[,3:ncol(data)]
        }
        else{
            rownames(data) <- data$feature_ID
            data <- data[,5:ncol(data)]
            data <- data[,!colnames(data) %in% OUTLIERS$viallabel]
            for(y in 1:ncol(data)){
                colnames(data)[y] <- PHENO$bid[rownames(PHENO) == colnames(data)[y]]
            }
        }
        NORMALIZED_DATA[[i]] <- data
    }
    return(NORMALIZED_DATA)
}

load_de_data <- function(DE_DATA){
    for(i in names(DE_DATA)){
        data <- DE_DATA[[i]]
        if(i == 'Atac_seq'){
            rownames(data) <- data$viallabel
            colnames(data) <- as.character(data[2,])
            data <- data[3:nrow(data), 2:ncol(data)]
        }
        else if(i == 'Methylation'){
            rownames(data) <- data$viallabel
            colnames(data) <- as.character(data[2,])
            data <- data[4:nrow(data), 2:ncol(data)]
        }
        else if(i == 'Metabolites'){
            rownames(data) <- make.unique(data$feature_ID)
            data <- data[,3:ncol(data)]
        }
        else{
            rownames(data) <- data$feature_ID
            data <- data[,5:ncol(data)]
            data <- data[,!colnames(data) %in% OUTLIERS$viallabel]
            for(y in 1:ncol(data)){
            colnames(data)[y] <- PHENO$bid[rownames(PHENO) == colnames(data)[y]]
            }
        }
        DE_DATA[[i]] <- data
    }
    return(DE_DATA)
}

