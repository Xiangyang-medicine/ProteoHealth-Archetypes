
date_wide <- ICD10_DATE_olink %>%
  mutate(across(-Row, as.numeric)) %>%
  dplyr::select(-261)

date_long <- date_wide %>%
  pivot_longer(-Row, names_to = "event_index", values_to = "onset_date") %>%
  mutate(onset_date = as.Date(onset_date))

diagnosis_long <- ICD10_olink %>%
  pivot_longer(-Row, names_to = "event_index", values_to = "diagnosis")

events_long <- date_long %>%
  left_join(diagnosis_long, by = c("Row", "event_index")) %>%
  filter(!is.na(diagnosis) & diagnosis != "")

first_onset <- events_long %>%
  group_by(Row, diagnosis) %>%
  summarise(onset_date = min(onset_date, na.rm = TRUE), .groups = "drop") %>%
  mutate(Row = as.character(Row))

end_date <- as.Date('2024-11-28')
enrollment_dates <- ICD10_DATE_olink %>% 
  dplyr::select(Row, enrollment_date) %>% 
  mutate(enrollment_date = as.Date(enrollment_date))


diagnosis_groups <- c(
  "^J4[0-7]" = "Chronic lower respiratory diseases",
  "^E1[0-4]" = "Diabetes",
  "^I50" = "Heart failure",
  "^C" = "Cancer",
  "^I2[0-5]" = "Ischaemic heart diseases",
  "^F0[0-3]|^G30" = "Dementia",
  "^I6[0-9]" = "Stroke",
  "^N18" = "Chronic kidney disease",
  "^I10|^I11|^I12|^I13|^I15" = "Hypertension",
  "^M0[0-9]|^M1[0-3]|^M2[0-5]" = "Rheumatic diseases",
  "^N3[0-9]" = "Chronic urinary diseases",
  "^F2[0-9]" = "Psychotic disorders",
  "^F4[0-9]" = "Anxiety/depression"
)


assign_disease_group <- function(diagnosis) {
  group <- "Other"
  for (pattern in names(diagnosis_groups)) {
    if (str_detect(diagnosis, pattern)) {
      group <- diagnosis_groups[[pattern]]
      break  # 找到匹配后立即停止
    }
  }
  return(group)
}
enrollment_dates$Row <- as.character(enrollment_dates$Row)

precomputed_disease <- first_onset %>%

  mutate(Disease_group = map_chr(diagnosis, assign_disease_group)) %>%

  filter(Disease_group != "Other") %>%

  group_by(Row, Disease_group) %>%
  summarise(onset_date = min(onset_date), .groups = "drop") %>%

  left_join(enrollment_dates, by = "Row") %>%

  mutate(
    event = 1L,
    follow_time = as.numeric(onset_date - enrollment_date)
  ) %>%

  right_join(
    expand.grid(
      Row = unique(enrollment_dates$Row),
      Disease_group = unique(diagnosis_groups),
      stringsAsFactors = FALSE
    ),
    by = c("Row", "Disease_group")
  ) %>%

  left_join(enrollment_dates, by = "Row", suffix = c("", ".y")) %>%
  mutate(
    enrollment_date = coalesce(enrollment_date, enrollment_date.y),
    event = ifelse(is.na(event), 0L, event),
    follow_time = ifelse(
      is.na(follow_time),
      as.numeric(end_date - enrollment_date),
      follow_time
    )
  ) %>%
  dplyr::select(Row, Disease_group, event, follow_time, enrollment_date)


all_results <- list()


Row_order <- colnames(ac)

for (i in seq_len(nrow(ac))) {
  gene <- rownames(ac)[i]
  if (i %% 10 == 0) {
    message(Sys.time(), " - Processing gene ", i, " of ", nrow(ac), ": ", gene)
  }
  

  gene_vals <- as.numeric(ac[i, ])
  names(gene_vals) <- Row_order
  

  analysis_df <- precomputed_disease %>%
    mutate(gene_value = gene_vals[Row]) %>%

    left_join(covariant, by = c("Row" = "ID")) %>%
    filter(!is.na(gene_value) & !is.na(smoking) & !is.na(BMI)) 
  
  gene_results <- list()
  for (diag in unique(analysis_df$Disease_group)) {
    df_sub <- analysis_df %>% filter(Disease_group == diag)
    

    if (nrow(df_sub) < 20) next
    
    fit_result <- tryCatch({
      
      fit <- coxph(
        Surv(follow_time, event) ~ gene_value + smoking + BMI + Sex + Alcohol + 
          Age + Townsend + Qualifications + Race, 
        data = df_sub
      )
      s <- summary(fit)
      conf_int <- confint(fit) 
      
      data.frame(
        Disease_group = diag,
        Gene = gene,
        HR = s$coefficients["gene_value", "exp(coef)"],
        CI_lower = conf_int["gene_value", "2.5 %"],  
        CI_upper = conf_int["gene_value", "97.5 %"],
        p_value = s$coefficients["gene_value", "Pr(>|z|)"],
        stringsAsFactors = FALSE
      )
    }, error = function(e) {

      if (i %% 10 == 0) message("Error for ", gene, " - ", diag, ": ", e$message)
      NULL
    })
    
    if (!is.null(fit_result)) {
      gene_results[[length(gene_results) + 1]] <- fit_result
    }
  }
  
  if (length(gene_results) > 0) {
    all_results[[gene]] <- bind_rows(gene_results)
  }
  
 
  if (i %% 10 == 0) {
  
    partial_results <- bind_rows(all_results)
    write.csv(partial_results, 'All_HR_Results_partial.csv', row.names = FALSE)
    

    rm(gene_vals, analysis_df, gene_results, partial_results)
    gc()
  }
}


if (length(all_results) > 0) {
  final_results <- bind_rows(all_results) %>%
    arrange(p_value) %>%
    mutate(
      p_bonferroni = p.adjust(p_value, method = 'bonferroni'),
      p_bh = p.adjust(p_value, method = 'BH')
    )
  
  write.csv(final_results, 'All_HR_Results_validation_gene_train.csv', row.names = FALSE)
  message("Analysis complete! Results saved with ", nrow(final_results), " associations")
} else {
  warning("No valid results generated!")
}

