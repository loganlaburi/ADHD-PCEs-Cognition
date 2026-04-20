
# LIBRARIES

library(dplyr)
library(mice)
library(writexl)
library(emmeans)
library(tidyr)
library(MatchThem)
library(broom)


# OUTCOMES

outcomes <- c(
  "NIH_Flanker_Age_Corr_Stnd", 
  "NIH_Card_Sort_Age_Corr_Stnd", 
  "NIH_Processing_Age_Corr_Stnd",
  "NIH_List_Sort_Age_Corr_Stnd",
  "total_PCEs",
  "PBS_Total",
  "PositiveAffect_PANAS"
)

# CREATE BINARY PUBERTY VARIABLE
create_puberty_binary <- function(d) {
  d %>%
    mutate(
      puberty_binary = case_when(
        puberty_combined == 1 ~ "Pre/Early",
        puberty_combined %in% c(2,3,4,5) ~ "Mid/Late",
        TRUE ~ NA_character_
      ),
      puberty_binary = factor(puberty_binary, levels = c("Pre/Early", "Mid/Late"))
    )
}

fit_across_imputations <- function(outcome, formula_rhs) {
  
  fml <- as.formula(paste0(outcome, " ~ ", formula_rhs))
  m <- imp$m   # ✅ use the MICE object, not matched_imp
  
  fits <- lapply(1:m, function(i) {
    
    d <- MatchThem::complete(matched_imp, action = i)
    
    d_matched <- d %>%
      filter(weights > 0) %>%
      create_puberty_binary()
    
    lm(fml, data = d_matched)
  })
  
  class(fits) <- "mira"
  fits
}

run_model <- function(outcome, formula, model_name) {
  
  fits <- fit_across_imputations(outcome, formula)
  pooled <- pool(fits)
  
  summary(pooled) %>%
    mutate(
      outcome = outcome,
      model = model_name,
      beta = estimate,
      CI_low = estimate - 1.96 * std.error,
      CI_high = estimate + 1.96 * std.error,
      p_value = p.value,
      eta_sq = statistic^2 / (statistic^2 + df)
    )
}

# MODELS

model1 <- bind_rows(lapply(outcomes, function(v){
  run_model(v, "ADHD_binary", "Model 1")
}))

model2 <- bind_rows(lapply(outcomes, function(v){
  run_model(v, "ADHD_type", "Model 2")
}))

model3 <- bind_rows(lapply(outcomes, function(v){
  run_model(v, "ADHD_binary * puberty_binary", "Model 3")
}))
---------------------------------------------------------------------------
  #POSTHOC
run_posthoc <- function(outcome, formula, spec, model_name) {
  
  fits <- fit_across_imputations(outcome, formula)
  
  em_list <- lapply(seq_along(fits), function(i){
    
    mod <- fits[[i]]
    
    # --- SAFE EMMEANS ---
    em <- tryCatch({
      emmeans(mod, specs = spec)
    }, error = function(e) return(NULL))
    
    # --- SAFE CONTRASTS ---
    contrasts <- tryCatch({
      if (!is.null(em)) {
        pairs(em) %>% as.data.frame()
      } else NULL
    }, error = function(e) return(NULL))
    
    # --- DATA FOR MEANS ---
    d <- MatchThem::complete(matched_imp, action = i) %>%
      filter(weights > 0) %>%
      create_puberty_binary()
    
    means <- tryCatch({
      d %>%
        group_by(across(all.vars(spec))) %>%
        summarise(
          mean = mean(as.numeric(.data[[outcome]]), na.rm = TRUE),
          sd   = sd(as.numeric(.data[[outcome]]), na.rm = TRUE),
          .groups = "drop"
        )
    }, error = function(e) NULL)
    
    list(contrasts = contrasts, means = means)
  })

  posthoc <- bind_rows(lapply(em_list, `[[`, "contrasts"), .id = "imp")
  
  if (!is.null(posthoc) && nrow(posthoc) > 0) {
    
    if (!"t.ratio" %in% names(posthoc)) {
      posthoc$t.ratio <- NA
    }
    
    posthoc <- posthoc %>%
      filter(!contrast %in% c("(nothing)", NA)) %>%
      group_by(contrast) %>%
      summarise(
        estimate = mean(estimate, na.rm = TRUE),
        SE = mean(SE, na.rm = TRUE),
        df = mean(df, na.rm = TRUE),
        t = mean(t.ratio, na.rm = TRUE),
        p_value = mean(p.value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        outcome = outcome,
        model = model_name,
        CI_low = estimate - 1.96 * SE,
        CI_high = estimate + 1.96 * SE,
        eta_sq = t^2 / (t^2 + df)
      )
    
  } else {
    
    posthoc <- data.frame(
      outcome = outcome,
      model = model_name,
      contrast = NA,
      estimate = NA,
      SE = NA,
      df = NA,
      t = NA,
      p_value = NA,
      CI_low = NA,
      CI_high = NA,
      eta_sq = NA
    )
  }

  means_out <- bind_rows(lapply(em_list, `[[`, "means"), .id = "imp")
  
  if (!is.null(means_out) && nrow(means_out) > 0) {
    
    means_out <- means_out %>%
      group_by(across(-c(mean, sd))) %>%
      summarise(
        mean = mean(mean, na.rm = TRUE),
        sd   = mean(sd, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        outcome = outcome,
        model = paste0(model_name, " Means")
      )
    
  } else {
    means_out <- data.frame()
  }
  
  return(list(posthoc = posthoc, means = means_out))
}
--------------------------------------------------------------------------
# MODEL 2 POSTHOC
run_posthoc_model2 <- function(outcome) {
  
  m <- imp$m
  
  em_list <- lapply(1:m, function(i){
    
    d <- MatchThem::complete(matched_imp, action = i) %>%
      filter(weights > 0) %>%
      create_puberty_binary() %>%
      mutate(
        ADHD_type = factor(ADHD_type, levels = c(1,2,3,9))  # ✅ FORCE ALL LEVELS
      )
    
    mod <- lm(as.formula(paste0(outcome, " ~ ADHD_type")), data = d)
    
    em <- tryCatch({
      emmeans(mod, specs = "ADHD_type")
    }, error = function(e) return(NULL))
    
    contrasts <- tryCatch({
      if (!is.null(em)) pairs(em) %>% as.data.frame() else NULL
    }, error = function(e) return(NULL))
    
    contrasts
  })
  
  posthoc <- bind_rows(em_list, .id = "imp")
  
  if (!is.null(posthoc) && nrow(posthoc) > 0) {
    
    if (!"t.ratio" %in% names(posthoc)) {
      posthoc$t.ratio <- NA
    }
    
    posthoc <- posthoc %>%
      group_by(contrast) %>%
      summarise(
        estimate = mean(estimate, na.rm = TRUE),
        SE = mean(SE, na.rm = TRUE),
        df = mean(df, na.rm = TRUE),
        t = mean(t.ratio, na.rm = TRUE),
        p_value = mean(p.value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        outcome = outcome,
        model = "Model 2 Posthoc",
        CI_low = estimate - 1.96 * SE,
        CI_high = estimate + 1.96 * SE,
        eta_sq = t^2 / (t^2 + df)
      )
    
  } else {
    
    posthoc <- data.frame(
      outcome = outcome,
      model = "Model 2 Posthoc",
      contrast = NA,
      estimate = NA,
      SE = NA,
      df = NA,
      t = NA,
      p_value = NA,
      CI_low = NA,
      CI_high = NA,
      eta_sq = NA
    )
  }
  
  return(posthoc)
}

# RUN IT
model2_posthoc <- bind_rows(lapply(outcomes, run_posthoc_model2))
-------------------------------------------------------------------------------
# Model 3 Posthoc: ADHD within Puberty 
model3_posthoc_ADHD <- lapply(outcomes, function(v){ 
  run_posthoc( 
    v, 
    "ADHD_binary * puberty_binary", 
    ~ ADHD_binary | puberty_binary, 
    "Model 3 Posthoc ADHD within Puberty" 
    ) })

# Model 3 Posthoc: Puberty within ADHD
model3_posthoc_puberty <- lapply(outcomes, function(v){
  run_posthoc(
    v,
    "ADHD_binary * puberty_binary",
    ~ puberty_binary | ADHD_binary,
    "Model 3 Posthoc Puberty within ADHD"
  )
})
-------------------------------------------------------------------------
write_xlsx(list(
  Model1 = model1,
  Model2 = model2,
  Model2_Posthoc = model2_posthoc,
  Model3 = model3,
  Model3_Posthoc_ADHD = bind_rows(lapply(model3_posthoc_ADHD, `[[`, "posthoc")),
  Model3_Posthoc_Puberty = bind_rows(lapply(model3_posthoc_puberty, `[[`, "posthoc")),
  Model3_Means_ADHD = bind_rows(lapply(model3_posthoc_ADHD, `[[`, "means")),
  Model3_Means_Puberty = bind_rows(lapply(model3_posthoc_puberty, `[[`, "means"))
), "FINAL_Models_CLEAN_MATCHED_MI.xlsx")

-----------------------------------------------------------------
#DESCRIPTIVE STATISTICS
#means and sd of first imputation
d1 <- MatchThem::complete(matched_imp, action = 1) %>%
  filter(weights > 0) %>%
  create_puberty_binary()

get_descriptives <- function(data, outcome) {
  data %>%
    group_by(ADHD_binary) %>%
    summarise(
      mean = mean(as.numeric(.data[[outcome]]), na.rm = TRUE),
      sd   = sd(as.numeric(.data[[outcome]]), na.rm = TRUE),
      n    = sum(!is.na(.data[[outcome]])),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome)
}

desc_table <- bind_rows(lapply(outcomes, function(v){
  get_descriptives(d1, v)
}))

desc_wide <- desc_table %>%
  pivot_wider(
    names_from = ADHD_binary,
    values_from = c(mean, sd, n),
    names_sep = "_"
  )

desc_wide <- desc_wide %>%
  mutate(
    NT = paste0(round(mean_NT, 2), " (", round(sd_NT, 2), ")"),
    ADHD = paste0(round(mean_ADHD, 2), " (", round(sd_ADHD, 2), ")")
  ) %>%
  select(outcome, NT, ADHD)

writexl::write_xlsx(desc_wide, "Descriptives_NT_ADHD.xlsx")

---------------------------------------------------------------------------
#COGNITIVE REGRESSION
  
library(mice)
library(MatchThem)
library(dplyr)
library(writexl)

nih_cog_outcomes <- c(
  "NIH_Flanker_Age_Corr_Stnd", 
  "NIH_Card_Sort_Age_Corr_Stnd", 
  "NIH_Processing_Age_Corr_Stnd", 
  "NIH_List_Sort_Age_Corr_Stnd"
)

predictors <- "ADHD_binary + puberty_binary + SES_level + total_PCEs + PBS_Total + PositiveAffect_PANAS"

mi_lm_summary <- function(mids_obj, formula) {
  
  if (!inherits(formula, "formula")) {
    formula <- stats::as.formula(formula)
  }
  
  imps <- MatchThem::complete(mids_obj, action = "all")
  
  fits <- lapply(imps, function(d) {
    
    # Keep matched only
    d <- d[d$weights > 0, ]
    
    # Variable prep
    d <- create_puberty_binary(d)
    d$total_PCEs <- factor(d$total_PCEs)
    # SES as categorical with reference = 1
    d$SES_level <- factor(as.character(d$SES_level))  # removes ordered behavior
    d$SES_level <- relevel(d$SES_level, ref = "1")
    contrasts(d$SES_level) <- contr.treatment(levels(d$SES_level))
    # Model
    stats::lm(formula, data = d)
  })
  
  # Pool results
  mira_obj <- mice::as.mira(fits)
  pooled   <- mice::pool(mira_obj)
  
  # Coefficients + CI
  coef_table <- summary(pooled, conf.int = TRUE)
  coef_table <- as.data.frame(coef_table)
  
  colnames(coef_table) <- c(
    "term", "estimate", "std_error", "t_value", "df", 
    "p_value", "conf_low", "conf_high"
  )
  
  # Model fit
  adj_r2 <- mean(sapply(fits, function(m) summary(m)$adj.r.squared), na.rm = TRUE)
  
  # F-stat
  fstats <- do.call(rbind, lapply(fits, function(m) {
    fs <- summary(m)$fstatistic
    if (is.null(fs) || length(fs) < 3) {
      return(c(F = NA, df1 = NA, df2 = NA))
    }
    c(F = unname(fs[1]), df1 = unname(fs[2]), df2 = unname(fs[3]))
  }))
  
  valid <- stats::complete.cases(fstats)
  
  if (any(valid)) {
    F_pooled   <- mean(fstats[valid, "F"])
    df1_pooled <- mean(fstats[valid, "df1"])
    df2_pooled <- mean(fstats[valid, "df2"])
    p_pooled   <- stats::pf(F_pooled, df1_pooled, df2_pooled, lower.tail = FALSE)
  } else {
    F_pooled <- df1_pooled <- df2_pooled <- p_pooled <- NA_real_
  }
  
  list(
    coefficients = coef_table,
    adj_r2       = adj_r2,
    F            = F_pooled,
    df1          = df1_pooled,
    df2          = df2_pooled,
    p_value_F    = p_pooled
  )
}

results <- lapply(nih_cog_outcomes, function(outcome) {
  
  formula <- as.formula(paste(outcome, "~", predictors))
  
  res <- mi_lm_summary(matched_imp, formula)
  
  # Coefficient table
  beta_df <- res$coefficients
  beta_df$outcome <- outcome
  
  # Model summary
  model_df <- data.frame(
    outcome  = outcome,
    adj_r2   = res$adj_r2,
    F        = res$F,
    df1      = res$df1,
    df2      = res$df2,
    p_value  = res$p_value_F
  )
  
  list(beta = beta_df, model = model_df)
})

names(results) <- nih_cog_outcomes

beta_all  <- do.call(rbind, lapply(results, function(x) x$beta))
model_all <- do.call(rbind, lapply(results, function(x) x$model))

write_xlsx(
  list(
    "Regression_Results" = beta_all,
    "Model_Summary"      = model_all
  ),
  path = "NIH_Cognition_Regression_Results.xlsx"
)

  -------------------------------------------------------------------
  
    #figures |

library(ggplot2)
library(dplyr)

get_means_model1 <- function(outcome) {
  
  fits <- fit_across_imputations(outcome, "ADHD_binary")
  
  em <- lapply(fits, function(m){
    tryCatch(emmeans(m, ~ ADHD_binary), error = function(e) NULL)
  })
  
  em_df <- bind_rows(lapply(em, as.data.frame), .id = "imp")
  
  em_df %>%
    group_by(ADHD_binary) %>%
    summarise(
      mean = mean(emmean, na.rm = TRUE),
      SE = mean(SE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome)
}

get_means_model3 <- function(outcome) {
  
  fits <- fit_across_imputations(outcome, "ADHD_binary * puberty_binary")
  
  em <- lapply(fits, function(m){
    tryCatch(emmeans(m, ~ ADHD_binary * puberty_binary), error = function(e) NULL)
  })
  
  em_df <- bind_rows(lapply(em, as.data.frame), .id = "imp")
  
  em_df %>%
    group_by(ADHD_binary, puberty_binary) %>%
    summarise(
      mean = mean(emmean, na.rm = TRUE),
      SE = mean(SE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome)
}

plot_outcomes <- c(
  "NIH_Card_Sort_Age_Corr_Stnd",
  "NIH_Flanker_Age_Corr_Stnd",
  "NIH_List_Sort_Age_Corr_Stnd",
  "NIH_Processing_Age_Corr_Stnd"
)

clean_labels <- c(
  NIH_Card_Sort_Age_Corr_Stnd = "Card Sort",
  NIH_Flanker_Age_Corr_Stnd = "Flanker",
  NIH_List_Sort_Age_Corr_Stnd = "List Sort",
  NIH_Processing_Age_Corr_Stnd = "Processing"
)

# MODEL 1 DATA

model1_plot <- bind_rows(lapply(plot_outcomes, get_means_model1)) %>%
  mutate(
    Task = clean_labels[outcome],
    ADHD_binary = factor(ADHD_binary, levels = c("NT", "ADHD"))
  )


# MODEL 3 DATA

model3_plot <- bind_rows(lapply(plot_outcomes, get_means_model3)) %>%
  mutate(
    Task = clean_labels[outcome],
    ADHD_binary = factor(ADHD_binary, levels = c("NT", "ADHD")),
    puberty_binary = factor(puberty_binary, levels = c("Pre/Early", "Mid/Late"))
  )

ggplot(model1_plot, aes(x = Task, y = mean, fill = ADHD_binary)) +
  
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.7),
    width = 0.6,
    color = "black"
  ) +
  
  geom_errorbar(
    aes(ymin = mean - SE, ymax = mean + SE),
    position = position_dodge(width = 0.7),
    width = 0.2
  ) +
  
  coord_cartesian(ylim = c(70, 110)) +
  
  scale_y_continuous(breaks = seq(70, 110, by = 5)) +
  
  scale_fill_manual(values = c("#ff7f0e", "#1f77b4")) +
  
  labs(
    title = "NIH Cognitive Performance by ADHD Group",
    x = "NIH Cognitive Task",
    y = "Age-Corrected Standard Score",
    fill = "Group"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )


library(ggpattern)

ggplot(model3_plot, 
       aes(x = Task, y = mean, fill = ADHD_binary, pattern = puberty_binary)) +
  
  geom_bar_pattern(
    stat = "identity",
    position = position_dodge(width = 0.8),
    width = 0.6,
    color = "black",
    pattern_fill = "black",
    pattern_density = 0.1
  ) +
  
  geom_errorbar(
    aes(ymin = mean - SE, ymax = mean + SE),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  
  # Y-axis scaling
  coord_cartesian(ylim = c(70, 110)) +
  scale_y_continuous(breaks = seq(70, 110, 5)) +
  
  # Legend edits
  scale_fill_manual(
    values = c("#ff7f0e", "#1f77b4"),
    labels = c("Neurotypical", "ADHD")
  ) +
  
  scale_pattern_manual(
    values = c("none", "stripe"),
    labels = c("Pre Puberty", "Puberty")
  ) +
  
  labs(
    title = "NIH Cognitive Performance by ADHD and Puberty",
    x = "NIH Cognitive Task",
    y = "Age-Corrected Standard Score",
    fill = "Group"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )


get_means_model2 <- function(outcome) {
  
  m <- imp$m
  
  em_list <- lapply(1:m, function(i){
    
    d <- MatchThem::complete(matched_imp, action = i) %>%
      filter(weights > 0) %>%
      mutate(
        ADHD_type = factor(ADHD_type,
                           levels = c(1,2,3,9),
                           labels = c("Combined", "Inattentive", "Hyperactive/Impulsive", "Neurotypical"))
      )
    
    mod <- lm(as.formula(paste0(outcome, " ~ ADHD_type")), data = d)
    
    em <- tryCatch({
      as.data.frame(emmeans(mod, ~ ADHD_type))
    }, error = function(e) return(NULL))
    
    em
  })
  
  bind_rows(em_list, .id = "imp") %>%
    group_by(ADHD_type) %>%
    summarise(
      mean = mean(emmean, na.rm = TRUE),
      SE = mean(SE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome)
}

# Filter to cognitive outcomes only
cognitive_outcomes <- c(
  "NIH_Flanker_Age_Corr_Stnd", 
  "NIH_Card_Sort_Age_Corr_Stnd", 
  "NIH_Processing_Age_Corr_Stnd", 
  "NIH_List_Sort_Age_Corr_Stnd"
)

model2_plot <- bind_rows(lapply(outcomes, get_means_model2)) %>%
  filter(outcome %in% cognitive_outcomes) %>%  # <-- filter here
  mutate(
    Task = case_when(
      outcome == "NIH_Flanker_Age_Corr_Stnd" ~ "Flanker",
      outcome == "NIH_Card_Sort_Age_Corr_Stnd" ~ "Card Sort",
      outcome == "NIH_Processing_Age_Corr_Stnd" ~ "Processing Speed",
      outcome == "NIH_List_Sort_Age_Corr_Stnd" ~ "List Sort",
      TRUE ~ outcome
    )
  )

# Then your ggplot code remains the same
ggplot(model2_plot, 
       aes(x = Task, y = mean, fill = ADHD_type)) +
  
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.8),
    width = 0.6,
    color = "black"
  ) +
  
  geom_errorbar(
    aes(ymin = mean - SE, ymax = mean + SE),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  
  coord_cartesian(ylim = c(70, 110)) +
  scale_y_continuous(breaks = seq(70, 110, 5)) +
  
  scale_fill_manual(
    values = c(
      "Combined" = "#1f77b4",
      "Inattentive" = "#9467bd",
      "Hyperactive/Impulsive" = "#2ca02c",
      "Neurotypical" = "#ff7f0e"
    )
  ) +
  
  labs(
    title = "NIH Cognitive Performance by ADHD Subtype",
    x = "NIH Cognitive Task",
    y = "Age-Corrected Standard Score",
    fill = "Subtype"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )
