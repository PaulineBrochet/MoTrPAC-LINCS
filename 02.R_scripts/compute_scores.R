library(data.table)
library(dplyr)

# Function to assign a score based on p-value significance
assign_score <- function(p) {
    case_when(
      p <= 1e-5 ~ 1.00,  # Very strong significance
      p <= 1e-3 ~ 0.75,  # Strong significance
      p <= 0.01 ~ 0.50,  # Moderate significance
      p <= 0.05 ~ 0.25,  # Low significance
      TRUE ~ 0.00  # No significance
    )
}

# Normalize Jaccard Index to [0,1]
normalize_jaccard <- function(jaccard) {
    return(ifelse(is.na(jaccard), 0, jaccard)) # If NA, set to 0
}

# Normalize Spearman Correlation Score
compute_spearman_score <- function(cor, pval, type) {
    if (is.na(cor) | is.na(pval)) return(0) # No value → 0 score
    if (pval > 0.05) return(0) # Not significant → 0 score
    if (type == "mimetic" & cor > 0) return(abs(cor)) # Positive correlation for mimetic
    if (type == "antagonistic" & cor < 0) return(abs(cor)) # Negative correlation for antagonistic
    return(0) # If doesn't match criteria, score = 0
}

compute_score_per_pairwise_per_sex <- function(data_final){
  # Step 0. Clean the data, keep only the pathways found in both datasets
  data_final <- data_final[!is.na(data_final$NES_LINCS),]
  data_final <- data_final[!is.na(data_final$NES_MoTrPAC),]
  data_final <- data_final[abs(data_final$NES_LINCS) >= 1.8 & abs(data_final$NES_MoTrPAC) >= 1.8 & data_final$Pathway_Fisher_Pval <= 0.05 & data_final$Jaccard_Index >= 0.2,]
  data_final <- data_final[!is.na(data_final$Spearman_Pval),]

  data_final <- data_final %>%
      mutate(
          Mimetic_Pathway = sign(NES_LINCS) == sign(NES_MoTrPAC),  # Same NES direction → Mimetic
          Antagonistic_Pathway = sign(NES_LINCS) != sign(NES_MoTrPAC),  # Opposite NES → Antagonistic
          Mimetic_Fisher_Pval = ifelse(Mimetic_Pathway, Pathway_Fisher_Pval, NA),
          Antagonistic_Fisher_Pval = ifelse(Antagonistic_Pathway, Pathway_Fisher_Pval, NA)
      )

  # **Step 1: Compute Scores Per Drug-Exercise Pairwise**
  score_overlap_per_drug_pairwise <- data_final %>%
      group_by(Condition1, Condition2) %>%
      reframe(
          Nb_Mimetic_Pathways = sum(Mimetic_Pathway, na.rm = TRUE),
          Nb_Antagonistic_Pathways = sum(Antagonistic_Pathway, na.rm = TRUE),
          Total_Common_Pathways = Nb_Mimetic_Pathways + Nb_Antagonistic_Pathways,
          
          Mean_Mimetic_Fisher_Score = mean(assign_score(Mimetic_Fisher_Pval), na.rm = TRUE),
          Mean_Antagonistic_Fisher_Score = mean(assign_score(Antagonistic_Fisher_Pval), na.rm = TRUE),

          Jaccard_Index_Score = mean(Jaccard_Index, na.rm = TRUE)  # Keep Jaccard Index for later use
      ) %>%
      mutate(
          # **Step 3: Modulate Scores by Pathway Proportion**
          Final_Mimetic_Score = ifelse(Total_Common_Pathways > 0, 
                                      Mean_Mimetic_Fisher_Score * (Nb_Mimetic_Pathways / Total_Common_Pathways), 
                                      0),
          
          Final_Antagonistic_Score = ifelse(Total_Common_Pathways > 0, 
                                            Mean_Antagonistic_Fisher_Score * (Nb_Antagonistic_Pathways / Total_Common_Pathways), 
                                            0)
      ) %>%
      dplyr::select(Condition1, Condition2, Final_Mimetic_Score, Final_Antagonistic_Score)



  # **Step 2: Compute Scores Per Drug-Exercise Pairwise**

  # Identify Mimetic and Antagonistic Pathways
  data_final <- data_final %>%
      mutate(
          Mimetic_Pathway = sign(NES_LINCS) == sign(NES_MoTrPAC),  # Same NES direction → Mimetic
          Antagonistic_Pathway = sign(NES_LINCS) != sign(NES_MoTrPAC),  # Opposite NES → Antagonistic
          Mimetic_Gene_Overlap_Pval = ifelse(Mimetic_Pathway, Gene_Overlap_Pval, NA),
          Antagonistic_Gene_Overlap_Pval = ifelse(Antagonistic_Pathway, Gene_Overlap_Pval, NA)
      )

  # Compute the score
  score_gene_overlap_per_drug_pairwise <- data_final %>%
      group_by(Condition1, Condition2) %>%
      reframe(
          Nb_Mimetic_Pathways = sum(Mimetic_Pathway, na.rm = TRUE),
          Nb_Antagonistic_Pathways = sum(Antagonistic_Pathway, na.rm = TRUE),
          Total_Common_Pathways = Nb_Mimetic_Pathways + Nb_Antagonistic_Pathways,
          
          Mean_Mimetic_Gene_Overlap_Score = mean(assign_score(Mimetic_Gene_Overlap_Pval), na.rm = TRUE),
          Mean_Antagonistic_Gene_Overlap_Score = mean(assign_score(Antagonistic_Gene_Overlap_Pval), na.rm = TRUE),

          Jaccard_Index_Score = mean(Jaccard_Index, na.rm = TRUE)  # Keep Jaccard Index for later use
      ) %>%
      mutate(
          # **Step 3: Modulate Scores by Pathway Proportion**
          Final_Mimetic_Score = ifelse(Total_Common_Pathways > 0, 
                                      Mean_Mimetic_Gene_Overlap_Score * (Nb_Mimetic_Pathways / Total_Common_Pathways), 
                                      0),
          
          Final_Antagonistic_Score = ifelse(Total_Common_Pathways > 0, 
                                            Mean_Antagonistic_Gene_Overlap_Score * (Nb_Antagonistic_Pathways / Total_Common_Pathways), 
                                            0)
      ) %>%
      dplyr::select(Condition1, Condition2, Final_Mimetic_Score, Final_Antagonistic_Score)


  # Step 3: Compute gene ranking score !
  data_final <- data_final %>%
    mutate(
        Mimetic_Pathway = sign(NES_LINCS) == sign(NES_MoTrPAC),  # Same NES direction → Mimetic
        Antagonistic_Pathway = sign(NES_LINCS) != sign(NES_MoTrPAC),  # Opposite NES → Antagonistic
    ) %>%
    # Assign Spearman correlation and p-value for mimetic and antagonistic pathways
    mutate(
        Mimetic_Spearman_Pval = ifelse(Mimetic_Pathway, Spearman_Pval, NA),
        Antagonistic_Spearman_Pval = ifelse(Antagonistic_Pathway, Spearman_Pval, NA),
        Mimetic_Spearman_Cor = ifelse(Mimetic_Pathway, Spearman_Cor, NA),
        Antagonistic_Spearman_Cor = ifelse(Antagonistic_Pathway, Spearman_Cor, NA),

        # Compute the combined Spearman score = (Spearman Pval Score * 0.5) + (Spearman Cor * 0.5)
        Mimetic_Spearman_Score = (assign_score(Mimetic_Spearman_Pval) * 0.5) + (abs(Mimetic_Spearman_Cor) * 0.5),
        Antagonistic_Spearman_Score = (assign_score(Antagonistic_Spearman_Pval) * 0.5) + (abs(Antagonistic_Spearman_Cor) * 0.5)
    )

  score_spearman_per_drug_pairwise <- data_final %>%
      group_by(Condition1, Condition2) %>%
      summarise(
          Nb_Mimetic_Pathways = sum(Mimetic_Pathway, na.rm = TRUE),
          Nb_Antagonistic_Pathways = sum(Antagonistic_Pathway, na.rm = TRUE),
          Total_Common_Pathways = Nb_Mimetic_Pathways + Nb_Antagonistic_Pathways,
          
          Mean_Mimetic_Spearman_Score = mean(Mimetic_Spearman_Score, na.rm = TRUE),
          Mean_Antagonistic_Spearman_Score = mean(Antagonistic_Spearman_Score, na.rm = TRUE),

          Jaccard_Index_Score = mean(Jaccard_Index, na.rm = TRUE),  # Keep Jaccard Index for later use

          .groups = "drop"  # Prevent unwanted grouping issues
      ) %>%
      mutate(
          Final_Mimetic_Score = ifelse(Total_Common_Pathways > 0, 
                                      Mean_Mimetic_Spearman_Score * (Nb_Mimetic_Pathways / Total_Common_Pathways), 
                                      0),
          
          Final_Antagonistic_Score = ifelse(Total_Common_Pathways > 0, 
                                            Mean_Antagonistic_Spearman_Score * (Nb_Antagonistic_Pathways / Total_Common_Pathways), 
                                            0)
      ) %>%
      dplyr::select(Condition1, Condition2, Final_Mimetic_Score, Final_Antagonistic_Score)
    score_spearman_per_drug_pairwise[is.na(score_spearman_per_drug_pairwise)] <- 0

  # Step 4 ! Create the final pairwise score !

  final_score_pairwise <- score_overlap_per_drug_pairwise %>%
      inner_join(score_gene_overlap_per_drug_pairwise, by = c("Condition1", "Condition2")) %>%
      inner_join(score_spearman_per_drug_pairwise, by = c("Condition1", "Condition2")) %>%
      mutate(
          Final_Mimetic_Score = (Final_Mimetic_Score.x * 0.4) +  # Pathway-level
                                (Final_Mimetic_Score.y * 0.5) +  # Gene-level overlap
                                (Final_Mimetic_Score * 0.1),     # Spearman correlation ranking

          Final_Antagonistic_Score = (Final_Antagonistic_Score.x * 0.5) +
                                    (Final_Antagonistic_Score.y * 0.3) +
                                    (Final_Antagonistic_Score * 0.2)
      ) %>%
      dplyr::select(Condition1, Condition2, Final_Mimetic_Score, Final_Antagonistic_Score) %>%
      arrange(desc(Final_Mimetic_Score))  # Sort by most mimetic drugs


  # Step 5: Bring the score to the drug level
  final_score_drug <- final_score_pairwise %>%
      mutate(
          Drug = sapply(strsplit(Condition1, "_"), "[", 1)  # Extract drug name
      ) %>%
      group_by(Drug, Condition2) %>%  # Group by drug and bulk tissue
      filter(Final_Mimetic_Score == max(Final_Mimetic_Score) | 
            Final_Antagonistic_Score == max(Final_Antagonistic_Score)) %>%
      slice(1) %>%  # If multiple conditions have the same max score, take the first one
      ungroup() %>%
      dplyr::select(Drug, Condition2, Final_Mimetic_Score, Final_Antagonistic_Score)  # Keep relevant columns


  # Step 6: Bring the score at the sex level!
  final_score_drug_sex <- final_score_drug %>%
      mutate(
          Sex = sapply(strsplit(Condition2, "_"), "[", 2)  # Extract sex from Bulk_Tissue
      ) %>%
      group_by(Drug, Sex) %>%
      summarise(
          Mean_Mimetic_Score = sum(Final_Mimetic_Score, na.rm = TRUE) / 4,
          Mean_Antagonistic_Score = sum(Final_Antagonistic_Score, na.rm = TRUE) / 4,
          .groups = "drop"  # Avoids summarise() warning
      ) %>%
      dplyr::select(Drug, Sex, Mean_Mimetic_Score, Mean_Antagonistic_Score)  # Keep correct column names

  results <- list(Data = data_final, Score_pairwise = final_score_pairwise, Score_drug = final_score_drug, Score_sex = final_score_drug_sex)
  return(results)
}





# compute_rank_score <- function(data) {
#   assign_score <- function(p) {
#     case_when(
#       p <= 1e-5 ~ 1.00, # Very strong significance
#       p <= 1e-3 ~ 0.75, # Strong significance
#       p <= 0.01 ~ 0.50, # Moderate significance
#       p <= 0.05 ~ 0.25, # Low significance
#       TRUE ~ 0.00 # No significant
#     )
#   }

#   # Extract Drug ID and Sex from Bulk_Condition
#   data <- data %>%
#     mutate(
#       Drug_ID = sapply(strsplit(LINCS_Condition, "_"), `[`, 1),
#       Sex = sapply(strsplit(Bulk_Condition, "_"), `[`, 2)  # Extract sex
#     )

#   # Compute the minimum p-value per drug-sex combination (ignoring doses)
#   min_pvalues <- data %>%
#     group_by(Drug_ID, Sex, Bulk_Condition) %>%
#     summarise(
#       Min_Pvalue_Up = min(Pvalue_Up, na.rm = TRUE),
#       Min_Pvalue_Down = min(Pvalue_Down, na.rm = TRUE),
#       Min_Pvalue_Opp_Up = min(Pvalue_Opposite_Up_Bulk, na.rm = TRUE),
#       Min_Pvalue_Opp_Down = min(Pvalue_Opposite_Down_Bulk, na.rm = TRUE),
#       .groups = "drop"
#     )

#   # Apply categorical scoring based on significance level
#   min_pvalues <- min_pvalues %>%
#     mutate(
#       Similarity_Up = assign_score(Min_Pvalue_Up),
#       Similarity_Down = assign_score(Min_Pvalue_Down),
#       Opposite_Up = assign_score(Min_Pvalue_Opp_Up),
#       Opposite_Down = assign_score(Min_Pvalue_Opp_Down)
#     ) %>%
#     rowwise() %>%
#     mutate(
#       # New strict classification logic:
#       # 1. Mimetic drugs: Both similarity up & down significant, opposite non-significant
#       Is_Mimetic = (Similarity_Up > 0 & Similarity_Down > 0) & (Opposite_Up == 0 & Opposite_Down == 0),
      
#       # 2. Antagonistic drugs: Both opposite up & down significant, similarity non-significant
#       Is_Antagonistic = (Opposite_Up > 0 & Opposite_Down > 0) & (Similarity_Up == 0 & Similarity_Down == 0),

#       # Compute final similarity and opposite scores
#       Final_Similar_Score = ifelse(Is_Mimetic, (Similarity_Up + Similarity_Down) / 2, 0),
#       Final_Opposite_Score = ifelse(Is_Antagonistic, (Opposite_Up + Opposite_Down) / 2, 0)
#     ) %>%
#     ungroup()

#   min_pvalues <- min_pvalues[, c('Drug_ID', 'Sex', 'Bulk_Condition', 'Final_Similar_Score', 'Final_Opposite_Score', 'Is_Mimetic', 'Is_Antagonistic')]

#   # Aggregate per drug per sex across all bulk conditions
#   drug_scores <- min_pvalues %>%
#     group_by(Drug_ID, Sex) %>%
#     summarise(
#       Final_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),  # Average for similarity
#       Final_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),  # Average for opposition
#       Num_Conditions = n(),
#       Is_Mimetic = any(Is_Mimetic),
#       Is_Antagonistic = any(Is_Antagonistic)
#     ) %>%
#     arrange(desc(Final_Similar_Score))  # Sort by similarity

#   return(list(drug_score_per_time = min_pvalues, drug_score_per_sex = drug_scores))
# }


# compute_pathway_score_association <- function(data) {
#   assign_score <- function(p) {
#     case_when(
#       p <= 1e-5 ~ 1.00,  # Very strong significance
#       p <= 1e-3 ~ 0.75,  # Strong significance
#       p <= 0.01 ~ 0.50,  # Moderate significance
#       p <= 0.05 ~ 0.25,  # Weak significance
#       TRUE ~ 0.00  # No significance
#     )
#   }

#   # Extract Drug ID and Sex from Condition2 (Bulk_Condition)
#   colnames(data)[colnames(data) == 'Condition2'] <- 'Bulk_Condition'
#   data <- data %>%
#     mutate(
#       Drug_ID = sapply(strsplit(Condition1, "_"), `[`, 1),
#       Sex = sapply(strsplit(Bulk_Condition, "_"), `[`, 2)  # Extract sex
#     )

#   # Compute the row with the **smallest pathway overlap p-value** per drug-dose condition
#   min_pvalues <- data %>%
#     group_by(Drug_ID, Sex, Bulk_Condition) %>%
#     slice_min(Pathway_Fisher_Pval, with_ties = FALSE) %>%  # dplyr::Select pathway with lowest p-value
#     ungroup()

#   # Apply categorical scoring (ONLY Pathway Overlap and Gene Overlap)
#   min_pvalues <- min_pvalues %>%
#     mutate(
#       Pathway_Score = assign_score(Pathway_Fisher_Pval),
#       Gene_Overlap_Score = assign_score(Gene_Overlap_Pval),

#       # Compute final pathway-based score (weighted)
#       Final_Pathway_Score = (0.7 * Pathway_Score) +   # More weight on pathway overlap
#                             (0.3 * Gene_Overlap_Score), # Gene overlap still important

#       # NEW: Filter based on NES correlation strength
#       Is_Strong_Correlation = abs(NES_Correlation_Rho) >= 0.7,

#       # Adjust score direction based on NES correlation sign
#       Final_Similar_Score = ifelse(Is_Strong_Correlation & NES_Correlation_Rho > 0, Final_Pathway_Score, 0),
#       Final_Opposite_Score = ifelse(Is_Strong_Correlation & NES_Correlation_Rho < 0, Final_Pathway_Score, 0)
#     )

#   # Keep only necessary columns
#   min_pvalues <- min_pvalues[, c('Drug_ID', 'Sex', 'Bulk_Condition', 'Final_Similar_Score', 'Final_Opposite_Score')]

#   # Aggregate per drug per sex across all bulk conditions
#   drug_scores <- min_pvalues %>%
#     group_by(Drug_ID, Sex) %>%
#     summarise(
#       Final_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),  # Average similarity per sex
#       Final_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),  # Average opposition per sex
#       Num_Conditions = n()
#     ) %>%
#     arrange(desc(Final_Similar_Score))  # Sort by similarity

#   return(list(drug_score_per_time = min_pvalues, drug_score_per_sex = drug_scores))
# }


# compute_module_association_score <- function(data) {
#   # Function to assign categorical score based on p-values
#   assign_score <- function(p) {
#     case_when(
#       p <= 1e-5 ~ 1.00,  # Very strong significance
#       p <= 1e-3 ~ 0.75,  # Strong significance
#       p <= 0.01 ~ 0.50,  # Moderate significance
#       p <= 0.05 ~ 0.25,  # Weak significance
#       TRUE ~ 0.00  # No significance
#     )
#   }

#   # Extract Drug ID and Sex from group_cov_lincs
#   data <- data %>%
#     mutate(
#       Drug_ID = sapply(strsplit(module_lincs, "_"), `[`, 2),  # Extract Drug ID from LINCS module
#       Sex = sapply(strsplit(group_cov_bulk, "_"), `[`, 2),  # Extract Sex from Bulk Condition

#       # Correct bulk extraction: **third and fourth elements** of group_cov_bulk
#       Bulk_Condition = paste(sapply(strsplit(group_cov_bulk, "_"), `[`, 2), 
#                    sapply(strsplit(group_cov_bulk, "_"), `[`, 3), sep = '_')  
#     )

#   # dplyr::Select the row with the **minimum pval_intersection** per Drug ID and Bulk_Condition condition
#   min_pvalues <- data %>%
#     group_by(Drug_ID, Bulk_Condition) %>%
#     slice_min(pval_intersection, with_ties = FALSE) %>%
#     ungroup()

#   # Apply categorical scoring to p-values
#   min_pvalues <- min_pvalues %>%
#     mutate(
#       Score_Intersection = assign_score(pval_intersection),
#       Score_Connectivity = ifelse(is.na(pval_corr_connectivity), NA, assign_score(pval_corr_connectivity)),

#       # Compute final module similarity score (equal weight if connectivity exists)
#       Final_Module_Score = ifelse(is.na(Score_Connectivity),
#                                   Score_Intersection,  # Use intersection score if connectivity is missing
#                                   (0.5 * Score_Intersection) + (0.5 * Score_Connectivity))
#     )

#   # Keep only necessary columns
#   module_scores <- min_pvalues[, c('Drug_ID', 'Sex', 'Bulk_Condition', 'Final_Module_Score')]
#   module_scores <- module_scores[module_scores$Drug_ID != 'control',]

#   # Aggregate per drug per sex across all Bulk_Condition conditions
#   drug_scores <- module_scores %>%
#     group_by(Drug_ID, Sex) %>%
#     summarise(
#       Final_Module_Score = mean(Final_Module_Score, na.rm = TRUE),  # Mean across conditions
#       Num_Conditions = n()
#     ) %>%
#     arrange(desc(Final_Module_Score))  # Sort by highest association

#   return(list(drug_score_per_time = module_scores, drug_score_per_sex = drug_scores))
# }

# compute_general_drug_scores <- function(rank_test) {
#   total_tissue_cell_lines <- length(rank_test)  # Total number of tissue-cell line pairs

#   # Convert the list to a data frame with both tissue and cell line information
#   all_results <- bind_rows(lapply(names(rank_test), function(name) {
#     parts <- unlist(strsplit(name, "_"))  # Extract cell line and tissue from name
#     cell_line <- parts[1]
#     tissue <- paste(parts[-1], collapse = "_")  # Preserve full tissue name in case of underscores
    
#     df <- rank_test[[name]]$drug_score_per_sex  # Extract drug scores
#     df$Cell_Line <- cell_line  # Add cell line column
#     df$Tissue <- tissue  # Add tissue column
#     return(df)
#   }))

#   # 1️⃣ Compute **General Drug Scores** (all sexes & tissues combined)
#   general_scores <- all_results %>%
#     group_by(Drug_ID) %>%
#     summarise(
#       Mean_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),
#       Mean_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),
#       Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
#       Percent_Coverage = ((Num_Tissue_CellLine_Associations / 2) / total_tissue_cell_lines) * 100  # Adjust for sex-specific cases
#     ) %>%
#     arrange(desc(Mean_Similar_Score))  # Sort by similarity score

#   # 2️⃣ Compute **General Drug Scores Per Sex** (all tissues combined, per sex)
#   general_sex_scores <- all_results %>%
#     group_by(Drug_ID, Sex) %>%
#     summarise(
#       Mean_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),
#       Mean_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),
#       Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
#       Percent_Coverage = ((Num_Tissue_CellLine_Associations / 2) / total_tissue_cell_lines) * 100  # Adjust for sex-specific cases
#     ) %>%
#     arrange(desc(Mean_Similar_Score))  # Sort by similarity score

#   # 3️⃣ Compute **Per-Tissue Per-Sex Scores**
#   per_tissue_sex_scores <- all_results %>%
#     group_by(Drug_ID, Tissue, Sex) %>%
#     summarise(
#       Mean_Similar_Score = mean(Final_Similar_Score, na.rm = TRUE),
#       Mean_Opposite_Score = mean(Final_Opposite_Score, na.rm = TRUE),
#       Num_CellLine_Associations = n(),  # Count how many cell lines were used for this tissue & sex
#       .groups = "drop"
#     ) %>%
#     arrange(desc(Mean_Similar_Score))  # Sort by similarity score

#   return(list(
#     general_scores = general_scores,
#     general_sex_scores = general_sex_scores,
#     per_tissue_sex_scores = per_tissue_sex_scores
#   ))
# }


# compute_general_drug_scores_wgcna <- function(rank_test) {
#   total_tissue_cell_lines <- length(rank_test)  # Total number of tissue-cell line pairs

#   # Convert the list to a data frame with both tissue and cell line information
#   all_results <- bind_rows(lapply(names(rank_test), function(name) {
#     parts <- unlist(strsplit(name, "_"))  # Extract cell line and tissue from name
#     cell_line <- parts[1]
#     tissue <- paste(parts[-1], collapse = "_")  # Preserve full tissue name in case of underscores
    
#     df <- rank_test[[name]]$drug_score_per_sex  # Extract drug scores
#     df$Cell_Line <- cell_line  # Add cell line column
#     df$Tissue <- tissue  # Add tissue column
#     return(df)
#   }))

#   # 1️⃣ Compute **General Drug Scores** (all sexes & tissues combined)
#   general_scores <- all_results %>%
#     group_by(Drug_ID) %>%
#     summarise(
#       Mean_Module_Score = mean(Final_Module_Score, na.rm = TRUE),
#       Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
#       Percent_Coverage = (Num_Tissue_CellLine_Associations / total_tissue_cell_lines) * 100  # Compute percentage
#     ) %>%
#     arrange(desc(Mean_Module_Score))  # Sort by highest association

#   # 2️⃣ Compute **General Drug Scores Per Sex** (all tissues combined, per sex)
#   general_sex_scores <- all_results %>%
#     group_by(Drug_ID, Sex) %>%
#     summarise(
#       Mean_Module_Score = mean(Final_Module_Score, na.rm = TRUE),
#       Num_Tissue_CellLine_Associations = n(),  # Count tissue-cell line associations
#       Percent_Coverage = (Num_Tissue_CellLine_Associations / total_tissue_cell_lines) * 100  # Compute percentage
#     ) %>%
#     arrange(desc(Mean_Module_Score))  # Sort by highest association

#   # 3️⃣ Compute **Per-Tissue Per-Sex Scores**
#   per_tissue_sex_scores <- all_results %>%
#     group_by(Drug_ID, Tissue, Sex) %>%
#     summarise(
#       Mean_Module_Score = mean(Final_Module_Score, na.rm = TRUE),
#       Num_CellLine_Associations = n(),  # Count how many cell lines were used for this tissue & sex
#       .groups = "drop"
#     ) %>%
#     arrange(desc(Mean_Module_Score))  # Sort by highest association

#   return(list(
#     general_scores = general_scores,
#     general_sex_scores = general_sex_scores,
#     per_tissue_sex_scores = per_tissue_sex_scores
#   ))
# }





# ########### Plots

# generate_score_distribution_per_pairwise_association_per_sex_per_time <- function(list_results){
#     dataPlot <- data.frame()

#     for(i in names(list_results)){
#         data <- list_results[[i]]$drug_score_per_time
#         data$Timepoint <- sapply(strsplit(data$Bulk_Condition, "_"), `[`, 1)
#         tmp_similar <- data[, c('Drug_ID', 'Sex', 'Timepoint', 'Final_Similar_Score')]
#         colnames(tmp_similar)[4] <- 'Score'
#         tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))
#         tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))
        
#         tmp_opposite <- data[, c('Drug_ID', 'Sex', 'Timepoint', 'Final_Opposite_Score')]
#         colnames(tmp_opposite)[4] <- 'Score'
#         tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))
#         tmp_opposite$Pairwise <- rep(i, nrow(tmp_opposite))

        
#         dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)
#     }

#     p1 <- ggplot(dataPlot[dataPlot$Test == 'Mimetic',], aes(x = Timepoint, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic() +
#         facet_wrap(.~Pairwise) +
#         ggtitle('Exercise-mimetic drugs')

#     p2 <- ggplot(dataPlot[dataPlot$Test == 'Antagonistic',], aes(x = Timepoint, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic() +
#         facet_wrap(.~Pairwise) +
#         ggtitle('Exercise-antagonistic drugs')

#     return(list(Mimetic = p1, Antagonistic = p2))
# }


# generate_score_distribution_per_pairwise_association_per_sex <- function(list_results){
#     dataPlot <- data.frame()

#     for(i in names(list_results)){
#     data <- list_results[[i]]$drug_score_per_sex
#     tmp_similar <- data[, c('Drug_ID', 'Sex', 'Final_Similar_Score')]
#     colnames(tmp_similar)[3] <- 'Score'
#     tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))
#     tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))
    
#     tmp_opposite <- data[, c('Drug_ID', 'Sex', 'Final_Opposite_Score')]
#     colnames(tmp_opposite)[3] <- 'Score'
#     tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))
#     tmp_opposite$Pairwise <- rep(i, nrow(tmp_opposite))

    
#     dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)
#     }

#     p1 <- ggplot(dataPlot[dataPlot$Test == 'Mimetic',], aes(x = Sex, y = Score, fill = Sex)) +
#             geom_boxplot() +
#             theme_classic() +
#             facet_wrap(.~Pairwise) +
#             ggtitle('Exercise-mimetic drugs')

#     p2 <- ggplot(dataPlot[dataPlot$Test == 'Antagonistic',], aes(x = Sex, y = Score, fill = Sex)) +
#             geom_boxplot() +
#             theme_classic() +
#             facet_wrap(.~Pairwise) +
#             ggtitle('Exercise-antagonistic drugs')

#     return(list(Mimetic = p1, Antagonistic = p2))
# }



# generate_score_distribution_per_tissue_per_sex <- function(data){
#     dataPlot <- data.frame()

#     data <- data$per_tissue_sex_scores
#     tmp_similar <- data[, c('Drug_ID', 'Tissue', 'Sex', 'Mean_Similar_Score', 'Num_CellLine_Associations')]
#     colnames(tmp_similar)[4] <- 'Score'
#     tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))

#     tmp_opposite <- data[, c('Drug_ID', 'Tissue', 'Sex', 'Mean_Opposite_Score', 'Num_CellLine_Associations')]
#     colnames(tmp_opposite)[4] <- 'Score'
#     tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))

    
#     dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)

#     # Compute max number of cell line associations per tissue
#     tissue_max_counts <- dataPlot %>%
#     group_by(Tissue) %>%
#     summarise(Max_CellLine_Associations = max(Num_CellLine_Associations, na.rm = TRUE), .groups = "drop")

#     # Merge this information into the original dataframe
#     dataPlot <- dataPlot %>%
#     left_join(tissue_max_counts, by = "Tissue") %>%
#     mutate(Tissue = paste0(Tissue, " (n = ", Max_CellLine_Associations, ")")) %>%
#     dplyr::select(-Max_CellLine_Associations)  # Remove extra column if not needed

#     p <- ggplot(dataPlot, aes(x = Test, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic() +
#         facet_wrap(.~Tissue, scale = 'free_x')
#     return(p)
# }


# generate_score_distribution_per_sex <- function(data){
#     dataPlot <- data.frame()

#     data <- data$general_sex_scores
#     tmp_similar <- data[, c('Drug_ID', 'Sex','Mean_Similar_Score', 'Percent_Coverage')]
#     colnames(tmp_similar)[3] <- 'Score'
#     tmp_similar$Test <- rep('Mimetic', nrow(tmp_similar))

#     tmp_opposite <- data[, c('Drug_ID', 'Sex', 'Mean_Opposite_Score', 'Percent_Coverage')]
#     colnames(tmp_opposite)[3] <- 'Score'
#     tmp_opposite$Test <- rep('Antagonistic', nrow(tmp_opposite))

    
#     dataPlot <- rbind(dataPlot, tmp_similar, tmp_opposite)

#     # Compute max number of cell line associations per tissue
#     tissue_max_counts <- dataPlot %>%
#     group_by(Sex) %>%
#     summarise(Max_CellLine_Associations = max(Percent_Coverage, na.rm = TRUE), .groups = "drop")

#     # Merge this information into the original dataframe
#     dataPlot <- dataPlot %>%
#     left_join(tissue_max_counts, by = "Sex") %>%
#     mutate(Tissue = paste0(Sex, " (", round(Percent_Coverage,2), "&)")) %>%
#     dplyr::select(-Max_CellLine_Associations)  # Remove extra column if not needed

#     p <- ggplot(dataPlot, aes(x = Test, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic()
#     return(p)
# }





# generate_score_distribution_per_pairwise_association_per_sex_per_time_wgcna <- function(list_results){
#     dataPlot <- data.frame()

#     for(i in names(list_results)){
#         data <- list_results[[i]]$drug_score_per_time
#         data$Timepoint <- sapply(strsplit(data$Bulk_Condition, "_"), `[`, 1)
#         tmp_similar <- data[, c('Drug_ID', 'Sex', 'Timepoint', 'Final_Module_Score')]
#         colnames(tmp_similar)[4] <- 'Score'

#         tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))

#         dataPlot <- rbind(dataPlot, tmp_similar)
#     }

#     p1 <- ggplot(dataPlot, aes(x = Timepoint, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic() +
#         facet_wrap(.~Pairwise) +
#         ggtitle('Exercise-mimetic or antagonistic drugs')

#     return(p1)
# }


# generate_score_distribution_per_pairwise_association_per_sex_wgcna <- function(list_results){
#     dataPlot <- data.frame()

#     for(i in names(list_results)){
#     data <- list_results[[i]]$drug_score_per_sex
#     tmp_similar <- data[, c('Drug_ID', 'Sex', 'Final_Module_Score')]
#     colnames(tmp_similar)[3] <- 'Score'
#     tmp_similar$Pairwise <- rep(i, nrow(tmp_similar))

#     dataPlot <- rbind(dataPlot, tmp_similar)
#     }

#     p1 <- ggplot(dataPlot, aes(x = Sex, y = Score, fill = Sex)) +
#             geom_boxplot() +
#             theme_classic() +
#             facet_wrap(.~Pairwise) +
#             ggtitle('Exercise-mimetic or antagonistic drugs')

#     return(p1)
# }



# generate_score_distribution_per_tissue_per_sex_wgcna <- function(data){
#     dataPlot <- data.frame()

#     data <- data$per_tissue_sex_scores
#     tmp_similar <- data[, c('Drug_ID', 'Tissue', 'Sex', 'Mean_Module_Score', 'Num_CellLine_Associations')]
#     colnames(tmp_similar)[4] <- 'Score'

    
#     dataPlot <- rbind(dataPlot, tmp_similar)

#     # Compute max number of cell line associations per tissue
#     tissue_max_counts <- dataPlot %>%
#     group_by(Tissue) %>%
#     summarise(Max_CellLine_Associations = max(Num_CellLine_Associations, na.rm = TRUE), .groups = "drop")

#     # Merge this information into the original dataframe
#     dataPlot <- dataPlot %>%
#     left_join(tissue_max_counts, by = "Tissue") %>%
#     mutate(Tissue = paste0(Tissue, " (n = ", Max_CellLine_Associations, ")")) %>%
#     dplyr::select(-Max_CellLine_Associations)  # Remove extra column if not needed

#     p <- ggplot(dataPlot, aes(x = Sex, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic() +
#         facet_wrap(.~Tissue, scale = 'free_x')
#     return(p)
# }


# generate_score_distribution_per_sex_wgcna <- function(data){
#     dataPlot <- data.frame()

#     data <- data$general_sex_scores
#     tmp_similar <- data[, c('Drug_ID', 'Sex','Mean_Module_Score', 'Percent_Coverage')]
#     colnames(tmp_similar)[3] <- 'Score'

    
#     dataPlot <- rbind(dataPlot, tmp_similar)

#     # Compute max number of cell line associations per tissue
#     tissue_max_counts <- dataPlot %>%
#     group_by(Sex) %>%
#     summarise(Max_CellLine_Associations = max(Percent_Coverage, na.rm = TRUE), .groups = "drop")

#     # Merge this information into the original dataframe
#     dataPlot <- dataPlot %>%
#     left_join(tissue_max_counts, by = "Sex") %>%
#     mutate(Tissue = paste0(Sex, " (", round(Percent_Coverage,2), "&)")) %>%
#     dplyr::select(-Max_CellLine_Associations)  # Remove extra column if not needed

#     p <- ggplot(dataPlot, aes(x = Sex, y = Score, fill = Sex)) +
#         geom_boxplot() +
#         theme_classic()
#     return(p)
# }
