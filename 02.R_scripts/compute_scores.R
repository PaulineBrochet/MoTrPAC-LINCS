compute_rank_score <- function(data) {
  assign_score <- function(p) {
    case_when(
      p <= 1e-5 ~ 1.00, # Very strong significance
      p <= 1e-3 ~ 0.75, # Strong significance
      p <= 0.01 ~ 0.50, # Moderate significance
      p <= 0.05 ~ 0.25, # Low significance
      TRUE ~ 0.00 # No significant
    )
  }

  # Extract Drug ID and Sex from Bulk_Condition
  data <- data %>%
    mutate(
      Drug_ID = sapply(strsplit(LINCS_Condition, "_"), `[`, 1),
      Sex = sapply(strsplit(Bulk_Condition, "_"), `[`, 2)  # Extract sex
    )

  # Compute the minimum p-value per drug-sex combination (ignoring doses)
  min_pvalues <- data %>%
    group_by(Drug_ID, Sex, Bulk_Condition) %>%
    summarise(
      Min_Pvalue_Up = min(Pvalue_Up, na.rm = TRUE),
      Min_Pvalue_Down = min(Pvalue_Down, na.rm = TRUE),
      Min_Pvalue_Opp_Up = min(Pvalue_Opposite_Up_Bulk, na.rm = TRUE),
      Min_Pvalue_Opp_Down = min(Pvalue_Opposite_Down_Bulk, na.rm = TRUE),
      .groups = "drop"
    )

  # Apply categorical scoring based on significance level
  min_pvalues <- min_pvalues %>%
    mutate(
      Similarity_Up = assign_score(Min_Pvalue_Up),
      Similarity_Down = assign_score(Min_Pvalue_Down),
      Opposite_Up = assign_score(Min_Pvalue_Opp_Up),
      Opposite_Down = assign_score(Min_Pvalue_Opp_Down)
    ) %>%
    rowwise() %>%
    mutate(
      # New strict classification logic:
      # 1. Mimetic drugs: Both similarity up & down significant, opposite non-significant
      Is_Mimetic = (Similarity_Up > 0 & Similarity_Down > 0) & (Opposite_Up == 0 & Opposite_Down == 0),
      
      # 2. Antagonistic drugs: Both opposite up & down significant, similarity non-significant
      Is_Antagonistic = (Opposite_Up > 0 & Opposite_Down > 0) & (Similarity_Up == 0 & Similarity_Down == 0),

      # Compute final similarity and opposite scores
      Final_Similar_Score = ifelse(Is_Mimetic, (Similarity_Up + Similarity_Down) / 2, 0),
      Final_Opposite_Score = ifelse(Is_Antagonistic, (Opposite_Up + Opposite_Down) / 2, 0)
    ) %>%
    ungroup()

  min_pvalues <- min_pvalues[, c('Drug_ID', 'Sex', 'Bulk_Condition', 'Final_Similar_Score', 'Final_Opposite_Score', 'Is_Mimetic', 'Is_Antagonistic')]

  # Aggregate per drug per sex across all bulk conditions
  drug_scores <- min_pvalues %>%
    group_by(Drug_ID, Sex) %>%
    summarise(
      Final_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),  # Average for similarity
      Final_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),  # Average for opposition
      Num_Conditions = n(),
      Is_Mimetic = any(Is_Mimetic),
      Is_Antagonistic = any(Is_Antagonistic)
    ) %>%
    arrange(desc(Final_Similar_Score))  # Sort by similarity

  return(list(drug_score_per_time = min_pvalues, drug_score_per_sex = drug_scores))
}


compute_pathway_score_association <- function(data) {
  assign_score <- function(p) {
    case_when(
      p <= 1e-5 ~ 1.00,  # Very strong significance
      p <= 1e-3 ~ 0.75,  # Strong significance
      p <= 0.01 ~ 0.50,  # Moderate significance
      p <= 0.05 ~ 0.25,  # Weak significance
      TRUE ~ 0.00  # No significance
    )
  }

  # Extract Drug ID and Sex from Condition2 (Bulk_Condition)
  colnames(data)[colnames(data) == 'Condition2'] <- 'Bulk_Condition'
  data <- data %>%
    mutate(
      Drug_ID = sapply(strsplit(Condition1, "_"), `[`, 1),
      Sex = sapply(strsplit(Bulk_Condition, "_"), `[`, 2)  # Extract sex
    )

  # Compute the row with the **smallest pathway overlap p-value** per drug-dose condition
  min_pvalues <- data %>%
    group_by(Drug_ID, Sex, Bulk_Condition) %>%
    slice_min(Pathway_Fisher_Pval, with_ties = FALSE) %>%  # Select pathway with lowest p-value
    ungroup()

  # Apply categorical scoring (ONLY Pathway Overlap and Gene Overlap)
  min_pvalues <- min_pvalues %>%
    mutate(
      Pathway_Score = assign_score(Pathway_Fisher_Pval),
      Gene_Overlap_Score = assign_score(Gene_Overlap_Pval),

      # Compute final pathway-based score (weighted)
      Final_Pathway_Score = (0.7 * Pathway_Score) +   # More weight on pathway overlap
                            (0.3 * Gene_Overlap_Score), # Gene overlap still important

      # NEW: Filter based on NES correlation strength
      Is_Strong_Correlation = abs(NES_Correlation_Rho) >= 0.7,

      # Adjust score direction based on NES correlation sign
      Final_Similar_Score = ifelse(Is_Strong_Correlation & NES_Correlation_Rho > 0, Final_Pathway_Score, 0),
      Final_Opposite_Score = ifelse(Is_Strong_Correlation & NES_Correlation_Rho < 0, Final_Pathway_Score, 0)
    )

  # Keep only necessary columns
  min_pvalues <- min_pvalues[, c('Drug_ID', 'Sex', 'Bulk_Condition', 'Final_Similar_Score', 'Final_Opposite_Score')]

  # Aggregate per drug per sex across all bulk conditions
  drug_scores <- min_pvalues %>%
    group_by(Drug_ID, Sex) %>%
    summarise(
      Final_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),  # Average similarity per sex
      Final_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),  # Average opposition per sex
      Num_Conditions = n()
    ) %>%
    arrange(desc(Final_Similar_Score))  # Sort by similarity

  return(list(drug_score_per_time = min_pvalues, drug_score_per_sex = drug_scores))
}


compute_module_association_score <- function(data) {
  # Function to assign categorical score based on p-values
  assign_score <- function(p) {
    case_when(
      p <= 1e-5 ~ 1.00,  # Very strong significance
      p <= 1e-3 ~ 0.75,  # Strong significance
      p <= 0.01 ~ 0.50,  # Moderate significance
      p <= 0.05 ~ 0.25,  # Weak significance
      TRUE ~ 0.00  # No significance
    )
  }

  # Extract Drug ID and Sex from group_cov_lincs
  data <- data %>%
    mutate(
      Drug_ID = sapply(strsplit(module_lincs, "_"), `[`, 2),  # Extract Drug ID from LINCS module
      Sex = sapply(strsplit(group_cov_bulk, "_"), `[`, 2),  # Extract Sex from Bulk Condition

      # Correct bulk extraction: **third and fourth elements** of group_cov_bulk
      Bulk_Condition = paste(sapply(strsplit(group_cov_bulk, "_"), `[`, 2), 
                   sapply(strsplit(group_cov_bulk, "_"), `[`, 3), sep = '_')  
    )

  # Select the row with the **minimum pval_intersection** per Drug ID and Bulk_Condition condition
  min_pvalues <- data %>%
    group_by(Drug_ID, Bulk_Condition) %>%
    slice_min(pval_intersection, with_ties = FALSE) %>%
    ungroup()

  # Apply categorical scoring to p-values
  min_pvalues <- min_pvalues %>%
    mutate(
      Score_Intersection = assign_score(pval_intersection),
      Score_Connectivity = ifelse(is.na(pval_corr_connectivity), NA, assign_score(pval_corr_connectivity)),

      # Compute final module similarity score (equal weight if connectivity exists)
      Final_Module_Score = ifelse(is.na(Score_Connectivity),
                                  Score_Intersection,  # Use intersection score if connectivity is missing
                                  (0.5 * Score_Intersection) + (0.5 * Score_Connectivity))
    )

  # Keep only necessary columns
  module_scores <- min_pvalues[, c('Drug_ID', 'Sex', 'Bulk_Condition', 'Final_Module_Score')]
  module_scores <- module_scores[module_scores$Drug_ID != 'control',]

  # Aggregate per drug per sex across all Bulk_Condition conditions
  drug_scores <- module_scores %>%
    group_by(Drug_ID, Sex) %>%
    summarise(
      Final_Module_Score = mean(Final_Module_Score, na.rm = TRUE),  # Mean across conditions
      Num_Conditions = n()
    ) %>%
    arrange(desc(Final_Module_Score))  # Sort by highest association

  return(list(drug_score_per_time = module_scores, drug_score_per_sex = drug_scores))
}

compute_general_drug_scores <- function(rank_test) {
  total_tissue_cell_lines <- length(rank_test)  # Total number of tissue-cell line pairs

  # Convert the list to a data frame with both tissue and cell line information
  all_results <- bind_rows(lapply(names(rank_test), function(name) {
    parts <- unlist(strsplit(name, "_"))  # Extract cell line and tissue from name
    cell_line <- parts[1]
    tissue <- paste(parts[-1], collapse = "_")  # Preserve full tissue name in case of underscores
    
    df <- rank_test[[name]]$drug_score_per_sex  # Extract drug scores
    df$Cell_Line <- cell_line  # Add cell line column
    df$Tissue <- tissue  # Add tissue column
    return(df)
  }))

  # 1️⃣ Compute **General Drug Scores** (all sexes & tissues combined)
  general_scores <- all_results %>%
    group_by(Drug_ID) %>%
    summarise(
      Mean_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),
      Mean_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),
      Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
      Percent_Coverage = ((Num_Tissue_CellLine_Associations / 2) / total_tissue_cell_lines) * 100  # Adjust for sex-specific cases
    ) %>%
    arrange(desc(Mean_Similar_Score))  # Sort by similarity score

  # 2️⃣ Compute **General Drug Scores Per Sex** (all tissues combined, per sex)
  general_sex_scores <- all_results %>%
    group_by(Drug_ID, Sex) %>%
    summarise(
      Mean_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),
      Mean_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),
      Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
      Percent_Coverage = ((Num_Tissue_CellLine_Associations / 2) / total_tissue_cell_lines) * 100  # Adjust for sex-specific cases
    ) %>%
    arrange(desc(Mean_Similar_Score))  # Sort by similarity score

  # 3️⃣ Compute **Per-Tissue Per-Sex Scores**
  per_tissue_sex_scores <- all_results %>%
    group_by(Drug_ID, Tissue, Sex) %>%
    summarise(
      Mean_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),
      Mean_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),
      Num_CellLine_Associations = n(),  # Count how many cell lines were used for this tissue & sex
      .groups = "drop"
    ) %>%
    arrange(desc(Mean_Similar_Score))  # Sort by similarity score

  return(list(
    general_scores = general_scores,
    general_sex_scores = general_sex_scores,
    per_tissue_sex_scores = per_tissue_sex_scores
  ))
}


compute_general_drug_scores_wgcna <- function(rank_test) {
  total_tissue_cell_lines <- length(rank_test)  # Total number of tissue-cell line pairs

  # Convert the list to a data frame with both tissue and cell line information
  all_results <- bind_rows(lapply(names(rank_test), function(name) {
    parts <- unlist(strsplit(name, "_"))  # Extract cell line and tissue from name
    cell_line <- parts[1]
    tissue <- paste(parts[-1], collapse = "_")  # Preserve full tissue name in case of underscores
    
    df <- rank_test[[name]]$drug_score_per_sex  # Extract drug scores
    df$Cell_Line <- cell_line  # Add cell line column
    df$Tissue <- tissue  # Add tissue column
    return(df)
  }))

  # 1️⃣ Compute **General Drug Scores** (all sexes & tissues combined)
  general_scores <- all_results %>%
    group_by(Drug_ID) %>%
    summarise(
      Mean_Module_Score = mean(Final_Module_Score, na.rm = TRUE),
      Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
      Percent_Coverage = (Num_Tissue_CellLine_Associations / total_tissue_cell_lines) * 100  # Compute percentage
    ) %>%
    arrange(desc(Mean_Module_Score))  # Sort by highest association

  # 2️⃣ Compute **General Drug Scores Per Sex** (all tissues combined, per sex)
  general_sex_scores <- all_results %>%
    group_by(Drug_ID, Sex) %>%
    summarise(
      Mean_Module_Score = mean(Final_Module_Score, na.rm = TRUE),
      Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
      Percent_Coverage = (Num_Tissue_CellLine_Associations / total_tissue_cell_lines) * 100  # Compute percentage
    ) %>%
    arrange(desc(Mean_Module_Score))  # Sort by highest association

  # 3️⃣ Compute **Per-Tissue Per-Sex Scores**
  per_tissue_sex_scores <- all_results %>%
    group_by(Drug_ID, Tissue, Sex) %>%
    summarise(
      Mean_Module_Score = mean(Final_Module_Score, na.rm = TRUE),
      Num_CellLine_Associations = n(),  # Count how many cell lines were used for this tissue & sex
      .groups = "drop"
    ) %>%
    arrange(desc(Mean_Module_Score))  # Sort by highest association

  return(list(
    general_scores = general_scores,
    general_sex_scores = general_sex_scores,
    per_tissue_sex_scores = per_tissue_sex_scores
  ))
}





########### Plots

generate_score_distribution_per_pairwise_association_per_sex_per_time <- function(list_results){
    dataPlot <- data.frame()

    for(i in names(list_results)){
        data <- list_results[[i]]$drug_score_per_time
        data$Timepoint <- sapply(strsplit(data$Bulk_Condition, "_"), `[`, 1)
        tmp_similar <- data[, c('Drug_ID', 'Sex', 'Timepoint', 'Final_Similar_Score')]
        colnames(tmp_similar)[4] <- 'Score'
        tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))
        tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))
        
        tmp_opposite <- data[, c('Drug_ID', 'Sex', 'Timepoint', 'Final_Opposite_Score')]
        colnames(tmp_opposite)[4] <- 'Score'
        tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))
        tmp_opposite$Pairwise <- rep(i, nrow(tmp_opposite))

        
        dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)
    }

    p1 <- ggplot(dataPlot[dataPlot$Test == 'Mimetic',], aes(x = Timepoint, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic() +
        facet_wrap(.~Pairwise) +
        ggtitle('Exercise-mimetic drugs')

    p2 <- ggplot(dataPlot[dataPlot$Test == 'Antagonistic',], aes(x = Timepoint, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic() +
        facet_wrap(.~Pairwise) +
        ggtitle('Exercise-antagonistic drugs')

    return(list(Mimetic = p1, Antagonistic = p2))
}


generate_score_distribution_per_pairwise_association_per_sex <- function(list_results){
    dataPlot <- data.frame()

    for(i in names(list_results)){
    data <- list_results[[i]]$drug_score_per_sex
    tmp_similar <- data[, c('Drug_ID', 'Sex', 'Final_Similar_Score')]
    colnames(tmp_similar)[3] <- 'Score'
    tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))
    tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))
    
    tmp_opposite <- data[, c('Drug_ID', 'Sex', 'Final_Opposite_Score')]
    colnames(tmp_opposite)[3] <- 'Score'
    tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))
    tmp_opposite$Pairwise <- rep(i, nrow(tmp_opposite))

    
    dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)
    }

    p1 <- ggplot(dataPlot[dataPlot$Test == 'Mimetic',], aes(x = Sex, y = Score, fill = Sex)) +
            geom_boxplot() +
            theme_classic() +
            facet_wrap(.~Pairwise) +
            ggtitle('Exercise-mimetic drugs')

    p2 <- ggplot(dataPlot[dataPlot$Test == 'Antagonistic',], aes(x = Sex, y = Score, fill = Sex)) +
            geom_boxplot() +
            theme_classic() +
            facet_wrap(.~Pairwise) +
            ggtitle('Exercise-antagonistic drugs')

    return(list(Mimetic = p1, Antagonistic = p2))
}



generate_score_distribution_per_tissue_per_sex <- function(data){
    dataPlot <- data.frame()

    data <- data$per_tissue_sex_scores
    tmp_similar <- data[, c('Drug_ID', 'Tissue', 'Sex', 'Mean_Similar_Score', 'Num_CellLine_Associations')]
    colnames(tmp_similar)[4] <- 'Score'
    tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))

    tmp_opposite <- data[, c('Drug_ID', 'Tissue', 'Sex', 'Mean_Opposite_Score', 'Num_CellLine_Associations')]
    colnames(tmp_opposite)[4] <- 'Score'
    tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))

    
    dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)

    # Compute max number of cell line associations per tissue
    tissue_max_counts <- dataPlot %>%
    group_by(Tissue) %>%
    summarise(Max_CellLine_Associations = max(Num_CellLine_Associations, na.rm = TRUE), .groups = "drop")

    # Merge this information into the original dataframe
    dataPlot <- dataPlot %>%
    left_join(tissue_max_counts, by = "Tissue") %>%
    mutate(Tissue = paste0(Tissue, " (n = ", Max_CellLine_Associations, ")")) %>%
    select(-Max_CellLine_Associations)  # Remove extra column if not needed

    p <- ggplot(dataPlot, aes(x = Test, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic() +
        facet_wrap(.~Tissue, scale = 'free_x')
    return(p)
}


generate_score_distribution_per_sex <- function(data){
    dataPlot <- data.frame()

    data <- data$general_sex_scores
    tmp_similar <- data[, c('Drug_ID', 'Sex','Mean_Similar_Score', 'Percent_Coverage')]
    colnames(tmp_similar)[3] <- 'Score'
    tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))

    tmp_opposite <- data[, c('Drug_ID', 'Sex', 'Mean_Opposite_Score', 'Percent_Coverage')]
    colnames(tmp_opposite)[3] <- 'Score'
    tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))

    
    dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)

    # Compute max number of cell line associations per tissue
    tissue_max_counts <- dataPlot %>%
    group_by(Sex) %>%
    summarise(Max_CellLine_Associations = max(Percent_Coverage, na.rm = TRUE), .groups = "drop")

    # Merge this information into the original dataframe
    dataPlot <- dataPlot %>%
    left_join(tissue_max_counts, by = "Sex") %>%
    mutate(Tissue = paste0(Sex, " (", round(Percent_Coverage,2), "&)")) %>%
    select(-Max_CellLine_Associations)  # Remove extra column if not needed

    p <- ggplot(dataPlot, aes(x = Test, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic()
    return(p)
}





generate_score_distribution_per_pairwise_association_per_sex_per_time_wgcna <- function(list_results){
    dataPlot <- data.frame()

    for(i in names(list_results)){
        data <- list_results[[i]]$drug_score_per_time
        data$Timepoint <- sapply(strsplit(data$Bulk_Condition, "_"), `[`, 1)
        tmp_similar <- data[, c('Drug_ID', 'Sex', 'Timepoint', 'Final_Module_Score')]
        colnames(tmp_similar)[4] <- 'Score'

        tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))

        dataPlot <- rbind(dataPlot, tmp_similar)
    }

    p1 <- ggplot(dataPlot, aes(x = Timepoint, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic() +
        facet_wrap(.~Pairwise) +
        ggtitle('Exercise-mimetic or antagonistic drugs')

    return(p1)
}


generate_score_distribution_per_pairwise_association_per_sex_wgcna <- function(list_results){
    dataPlot <- data.frame()

    for(i in names(list_results)){
    data <- list_results[[i]]$drug_score_per_sex
    tmp_similar <- data[, c('Drug_ID', 'Sex', 'Final_Module_Score')]
    colnames(tmp_similar)[3] <- 'Score'
    tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))

    dataPlot <- rbind(dataPlot, tmp_similar)
    }

    p1 <- ggplot(dataPlot, aes(x = Sex, y = Score, fill = Sex)) +
            geom_boxplot() +
            theme_classic() +
            facet_wrap(.~Pairwise) +
            ggtitle('Exercise-mimetic or antagonistic drugs')

    return(p1)
}



generate_score_distribution_per_tissue_per_sex_wgcna <- function(data){
    dataPlot <- data.frame()

    data <- data$per_tissue_sex_scores
    tmp_similar <- data[, c('Drug_ID', 'Tissue', 'Sex', 'Mean_Module_Score', 'Num_CellLine_Associations')]
    colnames(tmp_similar)[4] <- 'Score'

    
    dataPlot <- rbind(dataPlot, tmp_similar)

    # Compute max number of cell line associations per tissue
    tissue_max_counts <- dataPlot %>%
    group_by(Tissue) %>%
    summarise(Max_CellLine_Associations = max(Num_CellLine_Associations, na.rm = TRUE), .groups = "drop")

    # Merge this information into the original dataframe
    dataPlot <- dataPlot %>%
    left_join(tissue_max_counts, by = "Tissue") %>%
    mutate(Tissue = paste0(Tissue, " (n = ", Max_CellLine_Associations, ")")) %>%
    select(-Max_CellLine_Associations)  # Remove extra column if not needed

    p <- ggplot(dataPlot, aes(x = Sex, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic() +
        facet_wrap(.~Tissue, scale = 'free_x')
    return(p)
}


generate_score_distribution_per_sex_wgcna <- function(data){
    dataPlot <- data.frame()

    data <- data$general_sex_scores
    tmp_similar <- data[, c('Drug_ID', 'Sex','Mean_Module_Score', 'Percent_Coverage')]
    colnames(tmp_similar)[3] <- 'Score'

    
    dataPlot <- rbind(dataPlot, tmp_similar)

    # Compute max number of cell line associations per tissue
    tissue_max_counts <- dataPlot %>%
    group_by(Sex) %>%
    summarise(Max_CellLine_Associations = max(Percent_Coverage, na.rm = TRUE), .groups = "drop")

    # Merge this information into the original dataframe
    dataPlot <- dataPlot %>%
    left_join(tissue_max_counts, by = "Sex") %>%
    mutate(Tissue = paste0(Sex, " (", round(Percent_Coverage,2), "&)")) %>%
    select(-Max_CellLine_Associations)  # Remove extra column if not needed

    p <- ggplot(dataPlot, aes(x = Sex, y = Score, fill = Sex)) +
        geom_boxplot() +
        theme_classic()
    return(p)
}
