
# Load libraries
library(tidyverse)
library(dplyr)
library(psych)
library(mice)
library(MatchThem)
library(cobalt)
library(tableone)

options("scipen"=999)


# Read and subset the data
data <- resubmit_dataset_1_16_1_
df_raw <- data[, c(1:2, 4, 7, 37, 44:47, 52:53, 77, 79)]

dat_imp <- df_raw

# Create ADHD_binary
dat_imp <- dat_imp %>%
  filter(ADHD_type...37 %in% c(1, 2, 3, 9))

dat_imp <- dat_imp %>%
  mutate(
    ADHD_binary = case_when(
      ADHD_type...37 %in% c(1, 2, 3) ~ 1,
      ADHD_type...37 == 9 ~ 0,
      TRUE ~ NA_real_
    ),
    ADHD_binary = factor(ADHD_binary, levels = c(0,1), labels = c("NT","ADHD"))
  )

# Factor variables
dat_imp$sex <- factor(dat_imp$sex)  
dat_imp$puberty_combined <- factor(dat_imp$puberty_combined)
dat_imp$SES_level  <- if (!is.ordered(dat_imp$SES_level)) ordered(dat_imp$SES_level) else dat_imp$SES_level
dat_imp$puberty_combined <- if (!is.ordered(dat_imp$puberty_combined)) ordered(dat_imp$puberty_combined) else dat_imp$puberty_combined
dat_imp$age_rounded <- if (!is.ordered(dat_imp$age_rounded)) ordered(dat_imp$age_rounded) else dat_imp$age_rounded


# Define variables for MICE
vars_outcomes <- c(
  "NIH_Card_Sort_Age_Corr_Stnd",
  "NIH_Flanker_Age_Corr_Stnd",
  "NIH_List_Sort_Age_Corr_Stnd",
  "NIH_Processing_Age_Corr_Stnd"
)

vars_covars <- c("Identifiers", "age_rounded", "sex")

vars_pre <- c(
  "SES_level",
  "total_PCEs",
  "PBS_Total",
  "PositiveAffect_PANAS",
  "puberty_combined"
)

vars_all <- c(vars_outcomes, vars_covars, vars_pre)

# Initialize MICE
ini  <- mice(dat_imp, maxit = 0)
meth <- ini$method
pred <- ini$predictorMatrix

# Set imputation methods
# Outcomes (continuous)
meth[vars_outcomes] <- "pmm"

# Ordinal predictors
meth["puberty_combined"] <- if (is.ordered(dat_imp$puberty_combined)) "polr" else "polyreg"

# Continuous predictors
meth["PBS_Total"]           <- "pmm"
meth["PositiveAffect_PANAS"] <- "pmm"
meth["age_rounded"]         <- "pmm"

# Nominal categorical predictors
meth["sex"]       <- "logreg"
meth["ADHD_binary"] <- "logreg"

# ID: no imputation
meth["Identifiers"] <- ""

# Run MICE
imp <- mice(
  dat_imp,
  m = 30,
  method = meth,
  predictorMatrix = pred,
  maxit = 50,
  seed = 20260108,
  printFlag = TRUE
)

# Save the imputed object
saveRDS(imp, file = "mice_227.rds")

# Matching on imputed datasets
match_formula <- ADHD_binary ~ age_rounded + puberty_combined + sex + SES_level

set.seed(20260227)
matched_imp <- matchthem(
  formula = match_formula,
  datasets = imp,        
  method = "nearest",   
  distance = "logit",    
  replace = FALSE
)

# Check covariate balance
bal_tab <- bal.tab(matched_imp)
print(bal_tab)
love.plot(bal_tab)

desc_list <- lapply(1:imp$m, function(i) {   # ✅ FIXED
  
  d <- MatchThem::complete(matched_imp, action = i)
  
  d %>%
    filter(weights > 0) %>%
    group_by(ADHD_binary) %>%
    summarise(across(where(is.numeric),
                     list(mean = ~mean(.x, na.rm = TRUE),
                          sd   = ~sd(.x, na.rm = TRUE))),
              .groups = "drop")
})

desc_stats <- bind_rows(desc_list) %>%
  group_by(ADHD_binary) %>%
  summarise(across(everything(), mean), .groups = "drop")
