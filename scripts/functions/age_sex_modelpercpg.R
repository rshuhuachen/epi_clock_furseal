#### lmer version ####
function_model_lmer <- function(df){tryCatch({
  
  probe <- as.character(df[1,"Probe_ID"])
  df <- as.data.frame(df)
  
  # model age
  m_age <- lmerTest::lmer(mval ~ Age + (1|Project), df)
  m_sex <- lmerTest::lmer(mval ~ Sex + (1|Project), df) 
  m_inter <- lmerTest::lmer(mval ~ Age * Sex + (1|Project), df)
  
  # fixed effects
  age_estimate <- coef(summary(m_age))["Age", "Estimate"]
  age_se <- coef(summary(m_age))["Age", "Std. Error"]
  age_df <- coef(summary(m_age))["Age", "df"]
  age_tval <- coef(summary(m_age))["Age", "t value"]
  age_pval <- coef(summary(m_age))["Age", "Pr(>|t|)"]
  
  sex_estimate <- coef(summary(m_sex))["SexMale", "Estimate"]
  sex_se <- coef(summary(m_sex))["SexMale", "Std. Error"]
  sex_df <- coef(summary(m_sex))["SexMale", "df"]
  sex_tval <- coef(summary(m_sex))["SexMale", "t value"]
  sex_pval <- coef(summary(m_sex))["SexMale", "Pr(>|t|)"]
  
  inter_estimate <- coef(summary(m_inter))["Age:SexMale", "Estimate"]
  inter_se <- coef(summary(m_inter))["Age:SexMale", "Std. Error"]
  inter_df <- coef(summary(m_inter))["Age:SexMale", "df"]
  inter_tval <- coef(summary(m_inter))["Age:SexMale", "t value"]
  inter_pval <- coef(summary(m_inter))["Age:SexMale", "Pr(>|t|)"]
  
  age_estimate_inter <- coef(summary(m_inter))["Age", "Estimate"]
  age_se_inter  <- coef(summary(m_inter))["Age", "Std. Error"]
  age_df_inter  <- coef(summary(m_inter))["Age", "df"]
  age_tval_inter <- coef(summary(m_inter))["Age", "t value"]
  age_pval_inter  <- coef(summary(m_inter))["Age", "Pr(>|t|)"]
  
  sex_estimate_inter <- coef(summary(m_inter))["SexMale", "Estimate"]
  sex_se_inter  <- coef(summary(m_inter))["SexMale", "Std. Error"]
  sex_df_inter  <- coef(summary(m_inter))["SexMale", "df"]
  sex_tval_inter <- coef(summary(m_inter))["SexMale", "t value"]
  sex_pval_inter  <- coef(summary(m_inter))["SexMale", "Pr(>|t|)"]
  
  return(data.frame(probe_id=probe, 
                    age_estimate = age_estimate,
                    age_se = age_se,
                    age_df = age_df,
                    age_pval = age_pval,
                    sex_estimate = sex_estimate,
                    sex_se = sex_se,
                    sex_df = sex_df,
                    sex_pval = sex_pval,
                    inter_estimate = inter_estimate,
                    inter_se = inter_se,
                    inter_df = inter_df,
                    inter_pval = inter_pval,
                    age_estimate_inter = age_estimate_inter,
                    age_se_inter = age_se_inter,
                    age_df_inter = age_df_inter,
                    age_pval_inter = age_pval_inter,
                    sex_estimate_inter = sex_estimate_inter,
                    sex_se_inter = sex_se_inter,
                    sex_df_inter = sex_df_inter,
                    sex_pval_inter = sex_pval_inter
                    
                    
                    
  ))
}, error = function(e){cat("ERROR :", conditionMessage(e), "\n");print(probe)})
}


