library(survival)
ICD10_olink_test <- ICD10[ICD10$Row %in% labes$cell_id,]
ICD10_DATE_olink <- ICD10_DATE_olink_test
ICD10_olink <- ICD10_olink_test
ICD10_olink <- ICD10_olink[ICD10_olink$Row %in% labes$cell_id,]
labes$cell_id == ICD10_olink$Row
rownames(labes) <- labes$cell_id
labels <- labes[ICD10_olink$Row,]
dim(labes)
dim(ICD10_olink)
table(colnames(bd_test) %in% ICD10_olink$Row)
rownames(ICD10_DATE_olink) <- ICD10_DATE_olink$Row
ICD10_DATE_olink <-ICD10_DATE_olink[labes$cell_id,]
ICD10_DATE_olink$Row == labes$cell_id
cluster <- sce@meta.data
colnames(cluster)
for (i  in c('cluster')) {
  # Base dataframe with participant IDs, enrollment dates, and cluster assignments
  base_df <- data.frame(
    Row = ICD10_DATE_olink$Row,
    enrollment_date = as.Date(ICD10_DATE_olink$enrollment_date),
    cluster = labes[i],
    stringsAsFactors = FALSE
  )
  
  colnames(base_df) <- c('Row', 'enrollment_date', 'cluster')
  date_wide <- ICD10_DATE_olink %>%
    mutate(across(-Row, as.numeric))
  date_wide <-date_wide[,-261]

  date_long <- date_wide %>%
    pivot_longer(
      cols = -Row,
      names_to = "event_index",
      values_to = "onset_date"
    ) %>%
    mutate(
      onset_date = as.Date(onset_date)
    )
  

  diagnosis_long <- ICD10_olink %>%
    pivot_longer(
      cols = -Row,
      names_to = "event_index",
      values_to = "diagnosis"
    )
  

  events_long <- date_long %>%
    left_join(diagnosis_long, by = c("Row", "event_index")) %>%
    filter(!is.na(diagnosis) & diagnosis != "")
  

  first_onset <- events_long %>%
    group_by(Row, diagnosis) %>%
    summarize(onset_date = min(onset_date, na.rm = TRUE), .groups = "drop")
  

  all_diag <- expand.grid(
    Row = base_df$Row,
    diagnosis = unique(first_onset$diagnosis),
    stringsAsFactors = FALSE
  )
  

  diag_df <- all_diag %>%
    left_join(first_onset, by = c("Row", "diagnosis")) %>%
    left_join(base_df, by = "Row")
  end_date = as.Date('2024-11-28')

  diag_df <- diag_df %>%
    mutate(
      follow_time = as.numeric(
        ifelse(
          is.na(onset_date),
          end_date - enrollment_date,
          onset_date - enrollment_date
        )
      ),
      event = ifelse(is.na(onset_date), 0, 1)
    )
  
  diag_df$ICD10_code <- diag_df$diagnosis
  diag_df <- diag_df %>%
    mutate(
      Disease_group = case_when(

        str_detect(ICD10_code, "^J4[0-7]") ~ "Chronic lower respiratory diseases",

        str_detect(ICD10_code, "^E1[0-4]") ~ "Diabetes",

        str_detect(ICD10_code, "^I50") ~ "Heart failure",
        

        str_detect(ICD10_code, "^C") ~ "Cancer",
        

        str_detect(ICD10_code, "^I2[0-5]") ~ "Ischaemic heart diseases",

        str_detect(ICD10_code, "^F0[0-3]|^G30") ~ "Dementia",
        

        str_detect(ICD10_code, "^I6[0-9]") ~ "Stroke",

        str_detect(ICD10_code, "^N18") ~ "Chronic kidney disease",  
        str_detect(ICD10_code, "^M0[0-9]|^M1[0-3]|^M2[0-5]") ~ "Rheumatic diseases", 
        str_detect(ICD10_code, "^N3[0-9]") ~ "Chronic urinary diseases",  
        str_detect(ICD10_code, "^F2[0-9]") ~ "Psychotic disorders", 
        str_detect(ICD10_code, "^F4[0-9]") ~ "Anxiety/depression", 
        
        # All other conditions
        TRUE ~ "Other"
      )
    )
  
  diag_df <- diag_df[!(diag_df$Disease_group == 'Other'),]
  
  merged_df <- diag_df %>%
    group_by(Row, Disease_group) %>%
    summarise(
      follow_time = min(follow_time, na.rm=TRUE),
      event = ifelse(any(event==1), 1, 0),
      enrollment_date = enrollment_date[1],
      cluster = cluster[1],
      .groups = "drop"
    )
  
  results_list <- list()
  
  for(diag in unique(merged_df$Disease_group)) {
    df_sub <- merged_df %>% filter(Disease_group == diag)
    if (nrow(df_sub) < 20) next
    
    df_sub$Row <- as.character(df_sub$Row)
    df_sub <- df_sub %>% left_join(covariant, by=c("Row"="ID"))
    
    for(cl in unique(df_sub$cluster)) {
      df_sub2 <- df_sub %>% mutate(group_var = ifelse(cluster==cl, 1, 0))
      
      if (sum(df_sub2$event) < 5) next
      if (length(unique(df_sub2$group_var))<2) next
      
      covars <- c("Age","Sex","smoking","Alcohol","BMI","Townsend","Qualifications","Race")
      covars_use <- covars[sapply(covars, function(v) length(unique(df_sub2[[v]])) > 1)]

      if (length(covars_use)==0) next
      
      formula_str <- paste0("Surv(follow_time, event) ~ group_var + ", paste(covars_use, collapse=" + "))
      
      fit <- coxph(as.formula(formula_str), data=df_sub2)
      s <- summary(fit)
      
      results_list[[length(results_list)+1]] <- data.frame(
        Disease_group = diag,
        cluster = cl,
        HR = s$coefficients["group_var","exp(coef)"],
        CI_lower = s$conf.int["group_var","lower .95"],
        CI_upper = s$conf.int["group_var","upper .95"],
        p_value = s$coefficients["group_var","Pr(>|z|)"],
        stringsAsFactors=FALSE
      )
    }
  }
  
  
  # Combine all results into a single data frame and display
  final_results <- bind_rows(results_list)
  final_results$p_bonferroni <- p.adjust(final_results$p_value,'bonferroni')
  final_results$p_bh <- p.adjust(final_results$p_value,'BH')
  write.csv(final_results,paste0('HR_results_',i,'_multicox.csv'))
}

##prognosis analysis
library(survminer)
library(survival)
library(survival)
library(survival)
library(survminer)

res.cox <- coxph(Surv(OS, status) ~ strata(Cluster), data = meta)

contrast_matrix <- matrix(0, nrow = nlevels(meta$Cluster), 
                          ncol = nlevels(meta$Cluster)-1)
diag(contrast_matrix[-1, ]) <- 1 
contrasts(meta$Cluster) <- contrast_matrix
str(meta)

res.cox <- coxph(Surv(OS, status) ~ Cluster, data = meta)

cox_summary <- summary(res.cox)
hr_results <- data.frame(
  Cluster = levels(meta$Cluster),
  HR = round(cox_summary$conf.int[, 1], 2),
  Lower_CI = round(cox_summary$conf.int[, 3], 2),
  Upper_CI = round(cox_summary$conf.int[, 4], 2),
  P_value = ifelse(cox_summary$coefficients[, 5] < 0.001, 
                   "< 0.001", 
                   sprintf("%.3f", cox_summary$coefficients[, 5]))
)


nature_pal <- c("#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF",
                "#F39B7FFF", "#8491B4FF", "#91D1C2FF", "#DC0000FF")

OS <- ggsurvplot(
  survfit(Surv(OS, status) ~ Cluster, data = meta),
  palette = nature_pal, 
  risk.table = TRUE,
  risk.table.col = "strata",  
  risk.table.fontsize = 6,    
  linetype = "strata",        
  pval = FALSE,  
  conf.int = F,
  legend = c(0.2, 0.2),     
  font.x = 16, font.y = 16, font.legend = 14, font.tickslab = 15, font.title = 18, 
  surv.median.line = "none", 
  break.time.by = 2,         
  ggtheme = theme_bw(),       
  legend.title = "",         
  xlab = "Time in years", 
  risk.table.height = 0.25,   
  ylab = "Overall Survival Probability", 
  title = NULL,
  ylim = c(0.6, 1)
)


OS$table <- OS$table + 
  theme(plot.title = element_blank(),
        legend.position = "none")

theme2 <- theme(axis.ticks.x = element_blank(),  
                axis.text.x = element_blank(),
                axis.title.x = element_blank())

plot.up <- OS$plot + theme2
plot.down <- OS$table

pdf('survival_curve.pdf', height = 7, width = 10)
print(plot.up / plot_spacer() / plot.down + plot_layout(heights = c(5, -0.25, 1)))
dev.off()