# Preschool long-term follow-up: data cleaning, merging and analysis
# Prince Dziva
#
# Input:  data/raw/baseline_2008.csv  (children aged 3-5, 2008)
#         data/raw/followup_2024.csv  (same children as young adults, 2024)
# Output: data/clean/panel.csv and tables/figure in output/
#
# Communities were randomly assigned to the preschool programme (treat = 1).

# install.packages(c("fixest", "ggplot2"))   # only the first time
library(fixest)
library(ggplot2)

setwd("C:/Users/dell/Documents/R_Code")   # my project folder
dir.create("data/clean", recursive = TRUE, showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)


#### 1. Load raw data ####
setwd("C:/Users/dell/Documents/R_Code")

# IDs are read as text so leading zeros ("01") are not lost
baseline <- read.csv("raw/baseline_2008.csv",
                     colClasses = c(child_id_raw = "character", community_id = "character"))
followup <- read.csv("raw/followup_2024.csv",
                     colClasses = c(child_id_raw = "character", community_id = "character"))

dim(baseline)
dim(followup)
head(baseline)
head(followup)


#### 2. Clean baseline ####

# Duplicate submissions (same interview uploaded twice)
sum(duplicated(baseline))
baseline <- baseline[!duplicated(baseline), ]

# Child IDs were typed in different ways in the field, e.g. "010045", "01-0045", " 01_45".
# Keep only the digits, then rebuild as community (2 digits) + child number (4 digits).
head(unique(baseline$child_id_raw), 20)
id <- gsub("[^0-9]", "", baseline$child_id_raw)
baseline$child_id <- paste0(substr(id, 1, 2),
                            sprintf("%04d", as.numeric(substr(id, 3, nchar(id)))))

# Check: one row per child, and the ID starts with the community code
sum(duplicated(baseline$child_id))          # should be 0
stopifnot(sum(duplicated(baseline$child_id)) == 0)
stopifnot(all(substr(baseline$child_id, 1, 2) == baseline$community_id))

# -99 = "don't know" for mother's education
table(baseline$mother_educ)
baseline$mother_educ[baseline$mother_educ == -99] <- NA

# The programme took children aged 36-71 months. Other ages are typing errors.
summary(baseline$age_months)
baseline[baseline$age_months < 36 | baseline$age_months > 71, c("child_id", "age_months")]
baseline$age_months[baseline$age_months < 36 | baseline$age_months > 71] <- NA

# Remove personal information before analysis
baseline <- baseline[, !(names(baseline) %in% c("child_name", "phone", "gps_lat", "gps_lon", "child_id_raw"))]


#### 3. Clean follow-up ####

sum(duplicated(followup))
followup <- followup[!duplicated(followup), ]

# IDs in 2024 were already in the standard format, but clean them the same way
id <- gsub("[^0-9]", "", followup$child_id_raw)
followup$child_id <- paste0(substr(id, 1, 2),
                            sprintf("%04d", as.numeric(substr(id, 3, nchar(id)))))
stopifnot(sum(duplicated(followup$child_id)) == 0)

# -88 = refused to give income
sum(followup$monthly_income_mzn == -88)
followup$monthly_income_mzn[followup$monthly_income_mzn == -88] <- NA

# Quick range checks
summary(followup$years_school)
table(followup$employed)

followup <- followup[, !(names(followup) %in% c("respondent_name", "phone", "child_id_raw", "community_id"))]


#### 4. Merge baseline and follow-up ####

# Every person found in 2024 must exist in the 2008 list
setdiff(followup$child_id, baseline$child_id)      # should be empty
stopifnot(all(followup$child_id %in% baseline$child_id))

names(followup)[names(followup) == "female"] <- "female_2024"

# Keep all baseline children; those not found in 2024 get NA outcomes
panel <- merge(baseline, followup, by = "child_id", all.x = TRUE)
panel$tracked <- ifelse(is.na(panel$years_school), 0, 1)

# Sex should be the same in both rounds
table(panel$female, panel$female_2024, useNA = "ifany")
stopifnot(all(panel$female == panel$female_2024, na.rm = TRUE))
panel$female_2024 <- NULL

nrow(panel)               # 2,000 children
table(panel$tracked)      # found in 2024


#### 5. Create analysis variables ####

# Income has many zeros (people not working), so use asinh instead of log
panel$asinh_income <- asinh(panel$monthly_income_mzn)

# Coded so that higher = delayed childbearing
panel$no_child <- 1 - panel$has_child

# Missing baseline controls: replace with the mean and add a flag,
# so these children are not dropped from the regressions
panel$mother_educ_miss <- ifelse(is.na(panel$mother_educ), 1, 0)
panel$mother_educ[is.na(panel$mother_educ)] <- mean(panel$mother_educ, na.rm = TRUE)
panel$age_miss <- ifelse(is.na(panel$age_months), 1, 0)
panel$age_months[is.na(panel$age_months)] <- mean(panel$age_months, na.rm = TRUE)

write.csv(panel, "data/clean/panel.csv", row.names = FALSE)


#### 6. Attrition: who was found in 2024? ####

mean(panel$tracked[panel$treat == 0])   # control
mean(panel$tracked[panel$treat == 1])   # treatment

att <- feols(tracked ~ treat, data = panel, cluster = ~community_id)
summary(att)
# Treated children were easier to find, so I also run the main results
# with inverse probability weights (section 8)


#### 7. Balance at baseline (children found in 2024) ####

tracked <- subset(panel, tracked == 1)
baseline_vars <- c("female", "age_months", "mother_educ", "asset_index", "haz", "cog_score")

balance <- data.frame()
for (v in baseline_vars) {
  m <- feols(as.formula(paste(v, "~ treat")), data = tracked, cluster = ~community_id)
  balance <- rbind(balance, data.frame(variable = v,
                                       control_mean = mean(tracked[[v]][tracked$treat == 0]),
                                       difference = coef(m)["treat"],
                                       p_value = pvalue(m)["treat"]))
}
balance[, -1] <- round(balance[, -1], 3)
balance
write.csv(balance, "output/balance.csv", row.names = FALSE)


#### 8. Main results: effect of the programme (ITT) ####

# Weights for attrition: 1 / probability of being found, given baseline characteristics
p_found <- glm(tracked ~ treat * (female + age_months + mother_educ + asset_index + haz + cog_score),
               data = panel, family = binomial)
panel$ipw <- 1 / fitted(p_found)
tracked <- subset(panel, tracked == 1)
summary(tracked$ipw)

controls <- "female + age_months + age_miss + mother_educ + mother_educ_miss + asset_index + haz + cog_score"
outcomes <- c("years_school", "completed_secondary", "employed",
              "asinh_income", "no_child", "health_good")

results <- data.frame()
for (y in outcomes) {
  m1 <- feols(as.formula(paste(y, "~ treat")), data = tracked, cluster = ~community_id)
  m2 <- feols(as.formula(paste(y, "~ treat +", controls)), data = tracked, cluster = ~community_id)
  m3 <- feols(as.formula(paste(y, "~ treat +", controls)), data = tracked,
              weights = ~ipw, cluster = ~community_id)
  results <- rbind(results, data.frame(outcome = y,
                                       control_mean = mean(tracked[[y]][tracked$treat == 0], na.rm = TRUE),
                                       effect = coef(m1)["treat"], se = se(m1)["treat"],
                                       effect_controls = coef(m2)["treat"], se_controls = se(m2)["treat"],
                                       p_controls = pvalue(m2)["treat"],
                                       effect_ipw = coef(m3)["treat"], se_ipw = se(m3)["treat"],
                                       n = nobs(m2)))
}

# Six outcomes tested, so adjust the p-values (Benjamini-Hochberg)
results$q_value <- p.adjust(results$p_controls, method = "BH")

results[, -1] <- round(results[, -1], 3)
results
write.csv(results, "output/main_results.csv", row.names = FALSE)


#### 9. Heterogeneity: girls vs boys ####

het <- feols(years_school ~ treat * female, data = tracked, cluster = ~community_id)
summary(het)
# treat = effect for boys; treat:female = extra effect for girls


#### 10. Figure ####

results$low  <- results$effect_controls - 1.96 * results$se_controls
results$high <- results$effect_controls + 1.96 * results$se_controls

ggplot(results, aes(x = effect_controls, y = outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0.2, orientation = "y") +
  geom_point(size = 3, colour = "darkblue") +
  labs(x = "Effect of preschool (95% CI)", y = NULL) +
  theme_minimal()

ggsave("output/effects.png", width = 7, height = 4)
