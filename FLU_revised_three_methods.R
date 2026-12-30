# =============================================================================
# BRFSS 2020: influenza vaccination — three complementary approaches
#   1) LASSO (regularized logistic regression; associations and selection)
#   2) XGBoost (nonlinear prediction)
#   3) Classification trees for ages 18-44 vs 65+ (heterogeneity)
#
# Revised from colleague's FLU(1).R. Seed 123 and plain nfolds=5 retained.
# Statistical comparison: fast paired, survey-design-aware Brier loss difference.
# IMPORTANT: this is NOT a significance test of the AUC difference.
#
# Input: LLCP2020.XPT in the current working directory.
# Optional: LLCP2021.XPT (for the descriptive timing section only).
# Output: flu_outputs/ for tables and figures; flu_ready.rds in the working dir.
#
# Install once if required:
# install.packages(c("haven", "corrplot", "glmnet", "WeightedROC",
#                    "rpart", "rpart.plot", "xgboost", "survey",
#                    "knitr", "kableExtra"))
# =============================================================================

rm(list = ls())
library(haven)
library(corrplot)
library(glmnet)
library(WeightedROC)
library(rpart)
library(rpart.plot)
library(xgboost)
library(survey)
library(knitr)
library(kableExtra)

# Uncomment and adjust if your working directory differs:
# setwd("C:/Users/YourName/Downloads/R Code")
if (!file.exists("LLCP2020.XPT")) {
  stop("LLCP2020.XPT not found in ", getwd(),
       ". Set the working directory to the folder containing the XPT file.")
}
dir.create("flu_outputs", showWarnings = FALSE)

# Safe reusable helper for LaTeX reports and CSV data.
save_table <- function(df, stem, caption, digits = 4) {
  write.csv(df, file.path("flu_outputs", paste0(stem, ".csv")), row.names = FALSE)
  tex <- knitr::kable(df, format = "latex", booktabs = TRUE,
                      digits = digits, row.names = FALSE,
                      caption = caption, escape = TRUE)
  tex <- kableExtra::kable_styling(tex, latex_options = "hold_position")
  writeLines(as.character(tex), file.path("flu_outputs", paste0(stem, ".tex")))
  invisible(df)
}

# ---- Load data ---------------------------------------------------------------

data <- read_xpt("LLCP2020.XPT")

required_vars <- c(
  "FLUSHOT7", # TARGET: Flu shot or nasal spray in past 12 months 1-Y, 2-N, 7-DK, 9-Refused
  "FLSHTMY3", # When did you receive your most recent seasonal flu shot/spray? 777777 - DK, 999999 - Refused (BLANK - not asked or missing: did not get the shot or did not answer question above)
  "IDATE",    # Interview date
  "_LLCPWT",  # Final weight assigned to each respondent: Land-line and cell-phone data (Ranking derived weight)
  "HLTHPLN1", # Have any health care coverage 1-Y, 2-N, 7-DK, 9-Refused
  "_AGE80",   # Age  
  "_SEX",     # Gender 1-M, 2-F
  "_RACE",    # Race 1-White, 2-Black, 3-American Indian or Alaskan native, 4-Asian, 5-Hawaiian or other Pacific Islander, 6-Other, 7-Multiracial, 8-Hispanic, 9-don't know/not sure/refused 
  "MARITAL",  # Marital Status 1-Married, 2-Divorced, 3-Widowed, 4-Separated, 5-Never married, 6-a member of an unmarried couple, 9-refused
  "EDUCA",    # Education level 1- never attended school or only kindergarten, 2-grades 1-8 (elementary), 3- grades 9-11 (some high school), 4-grade 12 or GED (high school graduate), 5-college 1-3 y, 6-college 4 y or more, 9-refused
  "INCOME2",  # Income level 1- less than 10000, 2- 10000-15000, 3- 15000-20000, 4-20000-25000, 5-25000-35000, 6-35000-50000, 7-50000-75000, 8- more than 75000, 77-DK, 99-refused
  "EMPLOY1",  # Employment status 1-employed for wages, 2-self-employed, 3-out of work for 1 y or more, 4- out of work <1y, 5-homemaker, 6-student, 7-retired, 8-unable to work 9-refused
  "RENTHOM1", # Own or Rent Home 1-own, 2-rent, 3-other arrangement, 7-DK, 9-refused
  "CHILDREN", # Number of children 88-none, 99-refused
  "GENHLTH",  # General Health 1-excellent, 2-very good, 3-good, 4-fair, 5-poor, 7-DK, 9-refused
  "_BMI5",    # Computed body mass index, Don’t know/Refused/Missing Notes: WTKG3 = 777 or 999 or HTM4 = 777 or 999 
  "EXERANY2", # Exercise in Past 30 Days 1-Y, 2-N, 7-DK, 9-Refused
  "_SMOKER3", # Computed smoking status 1-current every day, 2-current some days, 3-former, 4-never, 9-DK/refused/missing
  "MENTHLTH", # Number of Days Mental Health Not Good 88-none, 77-DK, 99-Refused
  "PHYSHLTH", # Number of Days Physical Health Not Good 88-none, 77-DK, 99-Refused
  "_STATE",   # State FIPS Code
  "_URBSTAT", # Urban/Rural Status  1- urban counties, 2-rural counties
  "_RFBING5", # Binge drinking 1-N, 2-Y, 9-DK/refused/missing
  "_RFDRHV7", # Heavy drinking 1-N, 2-Y, 9-DK/refused/missing
  "SEATBELT", # Seatbelt use 1-always, 2-nearly always, 3-sometimes, 4-seldom, 5-never, 7-DK, 8-never drives or rides in a car, 9-refused
  "MEDCOST",  # Could not see doctor due to cost in past 12 months 1-Y, 2-N, 7-DK, 9-refused
  "PERSDOC2", # Has a personal doctor 1-yes, only one, 2-more than one, 3-no, 7-DK, 9-refused
  "CHECKUP1", # Last routine checkup 1-within 1 y, 2-1 to 2 y ago, 3-2 to 5 y ago, 4-5 or more y ago, 7-DK, 8-never, 9-refused
  "ADDEPEV3", # Ever told you had a depressive disorder 1-Y, 2-N, 7-DK, 9-refused
  "VETERAN3", # Served in the US Armed Forces 1-Y, 2-N, 7-DK, 9-refused
  "ASTHMA3",  # Ever Told Had Asthma 1-Y, 2-N, 7-DK, 9-Refused
  "CVDCRHD4", # Ever Diagnosed with Angina or Coronary Heart Disease 1-Y, 2-N, 7-DK, 9-Refused
  "CHCCOPD2"  # (Ever told) (you had) chronic obstructive pulmonary disease, C.O.P.D., emphysema or chronic bronchitis? 1-Y, 2-N, 7-DK, 9-Refused
)

data_ml <- data[, required_vars]

data_ml_clean <- lapply(data_ml, as.numeric)
data_ml_clean$IDATE <- as.character(data_ml$IDATE)

# ---- Recode variables --------------------------------------------------------

# Flu shot date
data_ml_clean$FLSHTMY3[data_ml_clean$FLSHTMY3 %in% c(777777, 999999)] <- NA

# Children
data_ml_clean$CHILDREN[data_ml_clean$CHILDREN == 88] <- 0
data_ml_clean$CHILDREN[data_ml_clean$CHILDREN == 99] <- NA

# BMI
data_ml_clean$`_BMI5`[data_ml_clean$`_BMI5` == 9999] <- NA
data_ml_clean$`_BMI5` <- data_ml_clean$`_BMI5` / 100

# Mental health
data_ml_clean$MENTHLTH[data_ml_clean$MENTHLTH %in% c(77, 99)] <- NA
data_ml_clean$MENTHLTH[data_ml_clean$MENTHLTH == 88] <- 0

# Physical health
data_ml_clean$PHYSHLTH[data_ml_clean$PHYSHLTH %in% c(77, 99)] <- NA
data_ml_clean$PHYSHLTH[data_ml_clean$PHYSHLTH == 88] <- 0

# Flu shot (TARGET): 0 = Not vaccinated, 1 = Vaccinated
data_ml_clean$FLUSHOT7 <- ifelse(
  data_ml_clean$FLUSHOT7 == 1, 1,
  ifelse(data_ml_clean$FLUSHOT7 == 2, 0, NA)
)

# Insurance: 0 = Uninsured, 1 = Insured
data_ml_clean$HLTHPLN1 <- ifelse(
  data_ml_clean$HLTHPLN1 == 1, 1,
  ifelse(data_ml_clean$HLTHPLN1 == 2, 0, NA)
)

# Gender: 0 = Male, 1 = Female
data_ml_clean$`_SEX` <- ifelse(
  data_ml_clean$`_SEX` == 1, 0,
  ifelse(data_ml_clean$`_SEX` == 2, 1, NA)
)

# Exercise: 0 = No, 1 = Yes
data_ml_clean$EXERANY2 <- ifelse(
  data_ml_clean$EXERANY2 == 1, 1,
  ifelse(data_ml_clean$EXERANY2 == 2, 0, NA)
)

# Smoking:  1 = current every day, 2 = current some days, 3 = former, 4 = never
data_ml_clean$`_SMOKER3` <- factor(
  data_ml_clean$`_SMOKER3`,
  levels = 1:4,
  labels = c("Current, daily", "Current, some days", "Former", "Never")
)

# Urban/rural: 0 = Rural, 1 = Urban
data_ml_clean$`_URBSTAT` <- ifelse(
  data_ml_clean$`_URBSTAT` == 1, 1,
  ifelse(data_ml_clean$`_URBSTAT` == 2, 0, NA)
)

# Binge drinking: 0 = No, 1 = Yes (raw: 1 = No, 2 = Yes)
data_ml_clean$`_RFBING5` <- ifelse(
  data_ml_clean$`_RFBING5` == 2, 1,
  ifelse(data_ml_clean$`_RFBING5` == 1, 0, NA)
)

# Heavy drinking: 0 = No, 1 = Yes (raw: 1 = No, 2 = Yes)
data_ml_clean$`_RFDRHV7` <- ifelse(
  data_ml_clean$`_RFDRHV7` == 2, 1,
  ifelse(data_ml_clean$`_RFDRHV7` == 1, 0, NA)
)

# Medical cost barrier: 0 = No, 1 = Yes
data_ml_clean$MEDCOST <- ifelse(
  data_ml_clean$MEDCOST == 1, 1,
  ifelse(data_ml_clean$MEDCOST == 2, 0, NA)
)

# Depressive disorder: 0 = No, 1 = Yes
data_ml_clean$ADDEPEV3 <- ifelse(
  data_ml_clean$ADDEPEV3 == 1, 1,
  ifelse(data_ml_clean$ADDEPEV3 == 2, 0, NA)
)

# Veteran: 0 = No, 1 = Yes
data_ml_clean$VETERAN3 <- ifelse(
  data_ml_clean$VETERAN3 == 1, 1,
  ifelse(data_ml_clean$VETERAN3 == 2, 0, NA)
)

# Asthma: 0 = No, 1 = Yes
data_ml_clean$ASTHMA3 <- ifelse(
  data_ml_clean$ASTHMA3 == 1, 1,
  ifelse(data_ml_clean$ASTHMA3 == 2, 0, NA)
)

# Heart disease: 0 = No, 1 = Yes
data_ml_clean$CVDCRHD4 <- ifelse(
  data_ml_clean$CVDCRHD4 == 1, 1,
  ifelse(data_ml_clean$CVDCRHD4 == 2, 0, NA)
)

# COPD: 0 = No, 1 = Yes
data_ml_clean$CHCCOPD2 <- ifelse(
  data_ml_clean$CHCCOPD2 == 1, 1,
  ifelse(data_ml_clean$CHCCOPD2 == 2, 0, NA)
)

# Race
data_ml_clean$`_RACE` <- factor(
  data_ml_clean$`_RACE`,
  levels = 1:8,
  labels = c(
    "White, non-Hispanic",
    "Black, non-Hispanic",
    "American Indian or Alaska Native",
    "Asian, non-Hispanic",
    "Native Hawaiian or Pacific Islander",
    "Other race, non-Hispanic",
    "Multiracial, non-Hispanic",
    "Hispanic"
  )
)

# Marital status
data_ml_clean$MARITAL <- factor(
  data_ml_clean$MARITAL,
  levels = 1:6,
  labels = c(
    "Married",
    "Divorced",
    "Widowed",
    "Separated",
    "Never married",
    "Unmarried couple"
  )
)

# Education
data_ml_clean$EDUCA <- factor(
  data_ml_clean$EDUCA,
  levels = 1:6,
  labels = c(
    "No schooling / Kindergarten",
    "Elementary school",
    "Some high school",
    "High school graduate",
    "Some college",
    "College graduate"
  )
)

# Income (coding missing values as a special category because that might not be random)
data_ml_clean$INCOME2[is.na(data_ml_clean$INCOME2) | data_ml_clean$INCOME2 %in% c(77, 99)] <- 9

data_ml_clean$INCOME2 <- factor(
  data_ml_clean$INCOME2,
  levels = 1:9,
  labels = c(
    "Below $10,000",
    "$10,000-$14,999",
    "$15,000-$19,999",
    "$20,000-$24,999",
    "$25,000-$34,999",
    "$35,000-$49,999",
    "$50,000-$74,999",
    "$75,000 or more",
    "Missing"
  )
)

# Employment
data_ml_clean$EMPLOY1 <- factor(
  data_ml_clean$EMPLOY1,
  levels = 1:8,
  labels = c(
    "Employed for wages",
    "Self-employed",
    "Unemployed 1 year or more",
    "Unemployed less than 1 year",
    "Homemaker",
    "Student",
    "Retired",
    "Unable to work"
  )
)

# Housing
data_ml_clean$RENTHOM1 <- factor(
  data_ml_clean$RENTHOM1,
  levels = 1:3,
  labels = c(
    "Own",
    "Rent",
    "Other arrangement"
  )
)

# General health
data_ml_clean$GENHLTH <- factor(
  data_ml_clean$GENHLTH,
  levels = 1:5,
  labels = c(
    "Excellent",
    "Very good",
    "Good",
    "Fair",
    "Poor"
  )
)

# State
data_ml_clean$`_STATE` <- factor(
  data_ml_clean$`_STATE`,
  levels = c(
    1, 2, 4, 5, 6, 8, 9, 10, 11, 12,
    13, 15, 16, 17, 18, 19, 20, 21, 22,
    23, 24, 25, 26, 27, 28, 29, 30, 31,
    32, 33, 34, 35, 36, 37, 38, 39, 40,
    41, 42, 44, 45, 46, 47, 48, 49, 50,
    51, 53, 54, 55, 56, 66, 72
  ),
  labels = c(
    "Alabama", "Alaska", "Arizona", "Arkansas",
    "California", "Colorado", "Connecticut", "Delaware",
    "District of Columbia", "Florida", "Georgia", "Hawaii",
    "Idaho", "Illinois", "Indiana", "Iowa", "Kansas",
    "Kentucky", "Louisiana", "Maine", "Maryland",
    "Massachusetts", "Michigan", "Minnesota", "Mississippi",
    "Missouri", "Montana", "Nebraska", "Nevada",
    "New Hampshire", "New Jersey", "New Mexico",
    "New York", "North Carolina", "North Dakota", "Ohio",
    "Oklahoma", "Oregon", "Pennsylvania", "Rhode Island",
    "South Carolina", "South Dakota", "Tennessee", "Texas",
    "Utah", "Vermont", "Virginia", "Washington",
    "West Virginia", "Wisconsin", "Wyoming", "Guam",
    "Puerto Rico"
  )
)

data_ml_clean$SEATBELT <- factor(
  data_ml_clean$SEATBELT, levels = c(1:5, 8),
  labels = c("Always", "Nearly always", "Sometimes",
             "Seldom", "Never", "Never in a car")
)

data_ml_clean$PERSDOC2 <- factor(
  data_ml_clean$PERSDOC2, levels = 1:3,
  labels = c("Yes, one", "More than one", "No")
)

data_ml_clean$CHECKUP1 <- factor(
  data_ml_clean$CHECKUP1, levels = c(1:4, 8),
  labels = c("Within 1 year", "1-2 years", "2-5 years",
             "5+ years", "Never")
)

data_ml_clean <- as.data.frame(data_ml_clean)

# ---- Complete cases ----------------------------------------------------------

# Complete-case selection (how many observations dropped by variable? are dropped rows different?)
print(sort(colSums(is.na(data_ml_clean[, setdiff(names(data_ml_clean), "FLSHTMY3")])),
           decreasing = TRUE))

keep <- complete.cases(data_ml_clean[, setdiff(names(data_ml_clean), "FLSHTMY3")])
data_ml_complete <- data_ml_clean[keep, ]

# Sampling design: keep IDs strictly for inference, NOT as predictors.
# Obtain from original XPT before model.matrix (no change to selected rows).
psu <- as.numeric(data$`_PSU`)[keep]
strata <- as.numeric(data$`_STSTR`)[keep]
stopifnot(length(psu) == nrow(data_ml_complete),
          length(strata) == nrow(data_ml_complete),
          !anyNA(psu), !anyNA(strata))

ok   <- !is.na(data_ml_clean$FLUSHOT7)
vars <- c("FLUSHOT7", "X_AGE80", "X_SEX")
round(rbind(all  = colMeans(data_ml_clean[ok, vars], na.rm = TRUE),
            kept = colMeans(data_ml_clean[keep, vars])), 3)

# ---- Weights, timing variables and factors -----------------------------------

w     <- data_ml_complete$X_LLCPWT
w <- w / mean(w)   # re-scaling because we dropped observations
idate <- data_ml_complete$IDATE
shot  <- data_ml_complete$FLSHTMY3
season <- c("Winter", "Winter", "Spring", "Spring", "Spring", "Summer", "Summer", "Summer", "Autumn", "Autumn", "Autumn", "Winter")[data_ml_complete$FLSHTMY3 %/% 10000]
season[data_ml_complete$FLUSHOT7 == 0] <- "Never"

data_ml_complete$X_LLCPWT <- NULL
data_ml_complete$IDATE    <- NULL
data_ml_complete$FLSHTMY3 <- NULL

data_ml_complete <- droplevels(data_ml_complete)

int_month <- (as.numeric(substr(idate, 5, 8)) - 2020) * 12 + as.numeric(substr(idate, 1, 2))

gap <- int_month - ((shot %% 10000 - 2020) * 12 + shot %/% 10000)
shot[which(gap < 0)] <- NA 
season[is.na(shot) & data_ml_complete$FLUSHOT7 == 1] <- NA

age_group <- cut(data_ml_complete$X_AGE80, c(17, 44, 64, 74, 80), labels = c("18-44", "45-64", "65-74", "75+"))

# ---- Model matrix and train/test split ---------------------------------------

x <- model.matrix(FLUSHOT7 ~ ., data_ml_complete)[, -1]
y <- data_ml_complete$FLUSHOT7

set.seed(123)
train <- sample(1:nrow(x), nrow(x) / 2)
# Keep the SAME held-out rows as negative indexing would select, but store POSITIVE IDs.
# Needed for "%in% test", subgroup comparisons and survey-domain tests.
test <- seq_len(nrow(x))[-train]
stopifnot(length(intersect(train, test)) == 0L,
          length(train) + length(test) == nrow(x))
ytest <- y[test]

# ---- Save / load prepared data -----------------------------------------------

saveRDS(list(data = data_ml_complete, x = x, y = y, w = w,
             age_group = age_group, int_month = int_month, shot = shot,
             gap = gap, train = train, test = test, ytest = ytest,
             season = season, psu = psu, strata = strata), "flu_ready.rds")

# ---- Descriptives ------------------------------------------------------------

summary(data_ml_complete)                      # especially look at: BMI, age, MENTHLTH, PHYSHLTH, CHILDREN (82 max???)
summary(w)                                     # extreme weights?
cor(Filter(is.numeric, data_ml_complete))      # correlations: age&flushot (0.25)
cor_mat <- cor(Filter(is.numeric, data_ml_complete))
corrplot(cor_mat, method = "color", addCoef.col = "black", number.cex = 0.5)
png(file.path("flu_outputs", "correlation_matrix.png"), width = 1200, height = 1000, res = 140)
corrplot(cor_mat, method = "color", addCoef.col = "black", number.cex = 0.5)
dev.off()

# Vaccination distribution (in my sample)
barplot(prop.table(table(data_ml_complete$FLUSHOT7)),
        main = "Flu vaccination status",
        ylab = "Share", ylim = c(0, 0.7))

# weighted share 
weighted.mean(data_ml_complete$FLUSHOT7, w)

# weighted bar chart, same look as before
barplot(tapply(w, data_ml_complete$FLUSHOT7, sum) / sum(w),
        main = "Flu vaccination status (weighted)", 
        ylab = "Share", ylim = c(0, 0.7))

# Age by vaccination status
boxplot(X_AGE80 ~ FLUSHOT7, data = data_ml_complete,
        main = "Age by vaccination status",
        xlab = "", ylab = "Age")

# ---- Age heterogeneity -------------------------------------------------------

# Age heterogeneity (?) - idea: younger people make the highest share of all unvaccinated (also highest share of unvaccinated within group): policy should aim them but who to aim inside this group?
prop.table(tapply(w, age_group, sum))
prop.table(tapply((1 - y) * w, age_group, sum)) # the unvaccinated are mostly young people
barplot(rbind(Population = prop.table(tapply(w, age_group, sum)), Unvaccinated = prop.table(tapply((1 - y) * w, age_group, sum))), beside = TRUE, col = c("grey70", "steelblue"), legend.text = TRUE, ylim = c(0, 0.6), main = "Age structure: population vs. unvaccinated", ylab = "Share")
rate <- tapply((1-y) * w, age_group, sum) / tapply(w, age_group, sum) # about 63% of 18–44 year olds did not get the shot, compared with 28% of people aged 75+.
b <- barplot(rate, ylim = c(0, 1), col = "steelblue", main = "Flu unvaccination rate by age (weighted)", ylab = "Share unvaccinated")
text(b, rate, paste0(round(100 * rate), "%"), pos = 3)

# ---- COVID-19 timing ---------------------------------------------------------

#Is COVID-19 an issue?
barplot(table(int_month), col = "grey70", main = "Interviews by month (1 = Jan 2020)", ylab = "Number of interviews") #distribution of interviews by month
sm <- (shot %% 10000 - 2020) * 12 + shot %/% 10000 # but remember that most interviews happened before autumn 2020, so for example interviewees did not ask again in autumn previously questioned respondents whether they got a shot this autumn (they interview each person once) - to observe better picture 2021 data would be necessary (because we indeed see this drop but it could be due to less people being interviewed later)
sm[sm < int_month - 12] <- NA
barplot(tapply(w, sm, sum) / sum(w[!is.na(sm)]), col = "steelblue", names.arg = paste(month.abb[(as.numeric(names(table(sm))) - 1) %% 12 + 1], 2020 + (as.numeric(names(table(sm))) - 1) %/% 12), las = 2, cex.names = 0.7, ylim = c(0, 0.3), main = "Month of most recent flu shot (weighted)", ylab = "Share of vaccinated")


# 1. Load and prepare one survey file
# Months are counted from January 2020 (1 = Jan 2020, 13 = Jan 2021)
# WARNING: this code chunk needs the 2021 data

prepare_file <- function(file, survey) {
  d <- read_xpt(file, col_select = c("FLUSHOT7", "FLSHTMY3", "IDATE", "_LLCPWT"))
  
  # Interview month
  interview_year  <- as.numeric(substr(d$IDATE, 5, 8))
  interview_month <- as.numeric(substr(d$IDATE, 1, 2))
  int_month <- (interview_year - 2020) * 12 + interview_month
  
  # Month of most recent flu shot (format MMYYYY)
  shot_date <- as.numeric(d$FLSHTMY3)
  shot_date[shot_date %in% c(777777, 999999)] <- NA
  shot_month <- (shot_date %% 10000 - 2020) * 12 + shot_date %/% 10000
  
  # Keep only shots within the 12 months before the interview
  shot_month[which(shot_month > int_month | shot_month < int_month - 12)] <- NA
  
  # Vaccinated: 1 = yes, 0 = no
  y <- ifelse(d$FLUSHOT7 == 1, 1, ifelse(d$FLUSHOT7 == 2, 0, NA))
  
  result <- data.frame(y, int_month, shot_month, w = d$`_LLCPWT`, file = survey)
  result[!is.na(result$y) & !is.na(result$int_month), ]
}

if (file.exists("LLCP2021.XPT")) {
  both <- rbind(prepare_file("LLCP2020.XPT", 2020),
                prepare_file("LLCP2021.XPT", 2021))
  
  print(table(both$int_month, both$file))
  
  # 2. Month of most recent flu shot
  
  shot_weights <- tapply(both$w, list(both$file, both$shot_month), sum)
  shot_weights[is.na(shot_weights)] <- 0
  shot_shares <- prop.table(shot_weights, 1)
  
  months <- as.numeric(colnames(shot_shares))
  month_labels <- paste(month.abb[(months - 1) %% 12 + 1],
                        2020 + (months - 1) %/% 12)
  
  barplot(shot_shares, beside = TRUE, col = c("steelblue", "tomato"),
          border = NA, legend.text = TRUE, names.arg = month_labels,
          las = 2, cex.names = 0.6,
          main = "Month of most recent flu shot, by survey file (weighted)",
          ylab = "Share of vaccinated in that file")
  
  # 3. Uptake among February-May interviews
  
  interviews_2020 <- subset(both, int_month %in% 2:5)
  interviews_2021 <- subset(both, int_month %in% 14:17)
  
  uptake <- c("2020" = weighted.mean(interviews_2020$y, interviews_2020$w),
              "2021" = weighted.mean(interviews_2021$y, interviews_2021$w))
  print(uptake)
  
  barplot(uptake, ylim = c(0, 0.6), col = c("steelblue", "tomato"),
          main = "Flu vaccination uptake by year (weighted)",
          ylab = "Share vaccinated")
  
  # No large net change in Feb-May uptake, 2020 vs 2021
  # COVID timing is not huge concern => no sign that COVID raised flu vaccination (needed data from year 2021 to see this)
  
} else {
  message("Skipping optional 2020/2021 comparison: LLCP2021.XPT not found")
}

# ---- Seasonal comparison -----------------------------------------------------

# seasonal comparison?
s <- int_month %in% 3:7
round(prop.table(xtabs(w[s] ~ age_group[s] + season[s]), 1), 3)
tab <- prop.table(xtabs(w[s] ~ season[s] + age_group[s]), 2)[c("Never", "Spring", "Summer", "Autumn", "Winter"), ]
barplot(tab, col = c("grey80", "seagreen", "gold", "tomato", "steelblue"), legend.text = TRUE,border = NA, xlim = c(0, 6), main = "When people got their flu shot, by age (2019/20 season)", ylab = "Share of age group")
barplot(prop.table(tapply(w[s], season[s], sum))[c("Never", "Spring", "Summer", "Autumn", "Winter")], col = c("grey80", "seagreen", "gold", "tomato", "steelblue"), main = "When people got their flu shot (2019/20 season)", ylab = "Share")
# Descriptive only: timing patterns may vary by age; inspect plot before concluding. 



# =============================================================================
# 1) LASSO — original simple five-fold CV, seed 123
# =============================================================================
set.seed(123)
cv <- cv.glmnet(x[train, , drop = FALSE], y[train], family = "binomial",
                weights = w[train], nfolds = 5)
model <- glmnet(x[train, , drop = FALSE], y[train], family = "binomial",
                weights = w[train], lambda = cv$lambda.1se)
p <- as.numeric(predict(model, x[test, , drop = FALSE], type = "response"))

plot(cv)
png(file.path("flu_outputs", "lasso_cross_validation.png"), 1200, 900, res = 140)
plot(cv)
dev.off()

b <- as.matrix(coef(model))
b <- b[b[, 1] != 0, , drop = FALSE]
print(b[order(-abs(b[, 1])), , drop = FALSE])

plot(cv$glmnet.fit, xvar = "lambda")
abline(v = log(cv$lambda.1se), lty = 2)
png(file.path("flu_outputs", "lasso_coefficient_paths.png"), 1200, 900, res = 140)
plot(cv$glmnet.fit, xvar = "lambda")
abline(v = log(cv$lambda.1se), lty = 2)
dev.off()

# Original selection of coefficients for the odds-ratio graph.
pick <- data.frame(
  var = c("HLTHPLN1", "MEDCOST", "PERSDOC2No", "CHECKUP15+ years",
          "CVDCRHD4", "CHCCOPD2", "ASTHMA3", "X_SMOKER3Never",
          "EMPLOY1Retired", "EMPLOY1Student", "EDUCACollege graduate",
          "X_RACEBlack, non-Hispanic", "X_RACEHispanic", "X_AGE80"),
  label = c("Insured (vs. uninsured)", "Cost barrier: yes (vs. no)",
            "Personal doctor: none (vs. one)", "Checkup: 5+ years (vs. within 1 year)",
            "Heart disease (vs. none)", "COPD (vs. none)", "Asthma (vs. none)",
            "Never smoked (vs. daily smoker)", "Retired (vs. employed)",
            "Student (vs. employed)", "College graduate (vs. no school)",
            "Black (vs. White)", "Hispanic (vs. White)", "10 years older"),
  theme = rep(c("Access to health care", "Health status", "Background", "Age"),
              c(4, 4, 5, 1)),
  unit = c(rep(1, 13), 10)
)
stopifnot(all(pick$var %in% rownames(coef(model))))
pick$odds_ratio <- exp(pick$unit * as.numeric(coef(model)[pick$var, 1]))
print(pick[, c("label", "odds_ratio")], row.names = FALSE)
save_table(pick[, c("label", "odds_ratio")], "lasso_odds_ratios",
           "LASSO odds ratios (penalized, associational; no causal interpretation)")

plot_lasso_or <- function() {
  colmap <- c("Access to health care" = "steelblue", "Health status" = "tomato",
              "Background" = "seagreen", "Age" = "grey30")
  graphics::dotchart(pick$odds_ratio, labels = pick$label,
                     groups = factor(pick$theme, unique(pick$theme)), log = "x",
                     pch = 16, color = colmap[pick$theme],
                     gcolor = colmap[unique(pick$theme)],
                     xlab = "Odds ratio (log scale)",
                     main = "LASSO: associations with flu vaccination")
  abline(v = 1, lty = 2)
}
plot_lasso_or()
png(file.path("flu_outputs", "lasso_odds_ratios.png"), 1400, 1000, res = 140)
par(mar = c(5, 13, 4, 2))
plot_lasso_or()
dev.off()

# Robustness: exclude CHECKUP1, which may overlap with access at vaccination.
x_without_checkup <- x[, !grepl("^CHECKUP1", colnames(x)), drop = FALSE]
set.seed(123)
cv_without_checkup <- cv.glmnet(x_without_checkup[train, , drop = FALSE], y[train],
                                family = "binomial", weights = w[train], nfolds = 5)
p_without_checkup <- as.numeric(predict(cv_without_checkup,
    newx = x_without_checkup[test, , drop = FALSE],
    s = "lambda.1se", type = "response"))
cat("LASSO AUC excluding CHECKUP1:",
    WeightedROC::WeightedAUC(WeightedROC::WeightedROC(p_without_checkup, ytest, w[test])), "\n")

# =============================================================================
# 2) XGBoost — use internal validation for early stopping; final test remains held out
# =============================================================================
set.seed(123)
val_pos <- sample(seq_along(train), size = floor(0.20 * length(train)))
inner_val <- train[val_pos]
inner_train <- train[-val_pos]

make_dmatrix <- function(rows) {
  xgboost::xgb.DMatrix(data = x[rows, , drop = FALSE],
                       label = y[rows], weight = w[rows])
}
params_xgb <- list(
  objective = "binary:logistic", eval_metric = "logloss", tree_method = "hist",
  max_depth = 3L, eta = 0.05, min_child_weight = 20,
  subsample = 0.8, colsample_bytree = 0.8, nthread = 4L,
  seed = 123L
)

# Accommodate xgboost releases with watchlist or evals arguments.
xgb_args <- list(params = params_xgb, data = make_dmatrix(inner_train),
                 nrounds = 500L, early_stopping_rounds = 25L, verbose = 0)
validation_arg <- if ("watchlist" %in% names(formals(xgboost::xgb.train))) {
  "watchlist"
} else {
  "evals"
}
xgb_args[[validation_arg]] <- list(validation = make_dmatrix(inner_val))
xgb_tuned <- do.call(xgboost::xgb.train, xgb_args)

best_rounds <- attr(xgb_tuned, "best_iteration", exact = TRUE)
if (is.null(best_rounds) || length(best_rounds) != 1L ||
    !is.finite(suppressWarnings(as.numeric(best_rounds)))) {
  internal_best <- tryCatch(xgboost::xgb.attr(xgb_tuned, "best_iteration"),
                            error = function(e) NULL)
  if (!is.null(internal_best) && length(internal_best) == 1L)
    best_rounds <- as.integer(internal_best) + 1L
}
if (is.null(best_rounds) || length(best_rounds) != 1L ||
    !is.finite(suppressWarnings(as.numeric(best_rounds))) || as.numeric(best_rounds) < 1) {
  eval_log <- attr(xgb_tuned, "evaluation_log", exact = TRUE)
  if (is.null(eval_log)) stop("Cannot determine XGBoost best_iteration")
  score_col <- grep("^validation[_-]logloss$", names(eval_log), value = TRUE)
  if (length(score_col) != 1L) stop("XGBoost validation logloss missing")
  best_rounds <- which.min(eval_log[[score_col]])
}
best_rounds <- as.integer(best_rounds)
stopifnot(length(best_rounds) == 1L, is.finite(best_rounds), best_rounds >= 1L)
cat("XGBoost optimal rounds:", best_rounds, "\n")

xgb_final <- xgboost::xgb.train(
  params = params_xgb, data = make_dmatrix(train),
  nrounds = best_rounds, verbose = 0
)
p_xgb <- as.numeric(predict(xgb_final,
                            xgboost::xgb.DMatrix(data = x[test, , drop = FALSE])))

importance <- xgboost::xgb.importance(model = xgb_final)
print(head(importance, 15))
write.csv(as.data.frame(importance),
          file.path("flu_outputs", "xgboost_importance.csv"), row.names = FALSE)

nice <- c("X_AGE80" = "Age", "PERSDOC2No" = "No personal doctor",
          "EDUCACollege graduate" = "College graduate",
          "HLTHPLN1" = "Health insurance", "CHECKUP15+ years" = "Checkup: 5+ years ago",
          "EMPLOY1Retired" = "Retired", "CHECKUP12-5 years" = "Checkup: 2-5 years ago",
          "CHECKUP11-2 years" = "Checkup: 1-2 years ago", "X_BMI5" = "BMI",
          "INCOME2$75,000 or more" = "Income $75,000+",
          "EMPLOY1Self-employed" = "Self-employed",
          "X_RACEBlack, non-Hispanic" = "Black", "VETERAN3" = "Veteran",
          "EMPLOY1Student" = "Student", "MENTHLTH" = "Bad mental health days")
plot_importance <- function() {
  imp <- head(importance, 15)
  labels <- ifelse(imp$Feature %in% names(nice), nice[imp$Feature], imp$Feature)
  par(mar = c(4, 12, 3, 2))
  barplot(rev(imp$Gain), names.arg = rev(labels), horiz = TRUE, las = 1,
          col = "steelblue", xlab = "Gain", main = "XGBoost: important features",
          cex.names = 0.9)
}
plot_importance()
png(file.path("flu_outputs", "xgboost_importance.png"), 1300, 950, res = 140)
plot_importance()
dev.off()

# =============================================================================
# 3) Classification trees: compare subgroups ages 18-44 vs 65+
# =============================================================================
# No trees are trained for 45-64: intentionally contrast younger and older adults.
# Trees are group-specific exploratory/heterogeneity models, not full-sample
# competitors to LASSO and XGBoost.

d <- data_ml_complete
names(d)[names(d) == "PERSDOC2"] <- "Doctor"
names(d)[names(d) == "EDUCA"] <- "Education"
names(d)[names(d) == "X_RACE"] <- "Race"

new <- c("No" = "No doctor", "Yes, one" = "One doctor",
         "More than one" = "Several doctors",
         "No schooling / Kindergarten" = "No schooling", "Elementary school" = "Elementary",
         "Some high school" = "Some HS", "High school graduate" = "HS graduate",
         "Some college" = "Some college", "College graduate" = "College graduate",
         "Black, non-Hispanic" = "Black", "American Indian or Alaska Native" = "AIAN",
         "Native Hawaiian or Pacific Islander" = "NHPI", "Hispanic" = "Hispanic",
         "White, non-Hispanic" = "White", "Asian, non-Hispanic" = "Asian",
         "Other race, non-Hispanic" = "Other", "Multiracial, non-Hispanic" = "Multiracial")
for (v in c("Doctor", "Education", "Race")) {
  lev <- levels(d[[v]])
  idx <- lev %in% names(new)
  lev[idx] <- unname(new[lev[idx]])
  levels(d[[v]]) <- lev
}

# Explicit factor outcome: makes rpart probabilities columns No and Yes.
d$FLUSHOT7 <- factor(d$FLUSHOT7, levels = c(0, 1), labels = c("No", "Yes"))
d2 <- d
names(d2)[names(d2) == "CHECKUP1"] <- "Checkup"
# The older-adult tree pools checkup categories — DIFFERENT predictor coding.
d2$Checkup <- factor(ifelse(as.character(d2$Checkup) == "Within 1 year",
                          "Within last year", "Over one year or never"),
                     levels = c("Within last year", "Over one year or never"))

idx_young <- train[as.character(age_group[train]) == "18-44"]
idx_old <- train[as.character(age_group[train]) %in% c("65-74", "75+")]
stopifnot(length(idx_young) > 0L, length(idx_old) > 0L)
set.seed(123)
tree_young <- rpart::rpart(FLUSHOT7 ~ ., data = d[idx_young, , drop = FALSE],
                           weights = w[idx_young], method = "class")
set.seed(123)
tree_old <- rpart::rpart(FLUSHOT7 ~ ., data = d2[idx_old, , drop = FALSE],
                         weights = w[idx_old], method = "class")

rpart.plot::rpart.plot(tree_young, type = 5, tweak = 1.1, box.palette = "RdYlGn",
                       shadow.col = "grey85", main = "Ages 18-44: who gets vaccinated?")
png(file.path("flu_outputs", "tree_ages_18_44.png"), 1600, 1000, res = 150)
rpart.plot::rpart.plot(tree_young, type = 5, tweak = 1.1, box.palette = "RdYlGn",
                       shadow.col = "grey85", main = "Ages 18-44: who gets vaccinated?")
dev.off()

rpart.plot::rpart.plot(tree_old, type = 5, tweak = 1.1, box.palette = "RdYlGn",
                       shadow.col = "grey85", main = "Ages 65+: who gets vaccinated?")
png(file.path("flu_outputs", "tree_ages_65_plus.png"), 1600, 1000, res = 150)
rpart.plot::rpart.plot(tree_old, type = 5, tweak = 1.1, box.palette = "RdYlGn",
                       shadow.col = "grey85", main = "Ages 65+: who gets vaccinated?")
dev.off()

# Dynamic leaf summaries: do not hardcode leaf paths or number of leaves.
leaf_table <- function(tree, age_label) {
  frame <- tree$frame
  idx <- which(as.character(frame$var) == "<leaf>")
  node_numbers <- as.integer(rownames(frame)[idx])
  paths <- rpart::path.rpart(tree, nodes = node_numbers, print.it = FALSE)
  descriptions <- vapply(paths, function(z) {
    if (length(z) <= 1L) "All respondents" else paste(z[-1], collapse = " AND ")
  }, character(1))
  # For binary classification: yval2 col 5 = P(class Yes);
  # yval2 col 6 = probability of reaching the node (weighted).
  vacc <- as.numeric(frame$yval2[idx, 5])
  share <- as.numeric(frame$yval2[idx, 6])
  share_unv <- share * (1 - vacc)
  if (sum(share_unv) > 0) share_unv <- share_unv / sum(share_unv)
  out <- data.frame(
    AgeGroup = age_label,
    Node = node_numbers,
    Rule = descriptions,
    Vaccinated_pct = round(100 * vacc, 1),
    Share_of_age_group_pct = round(100 * share, 1),
    Share_of_unvaccinated_pct = round(100 * share_unv, 1),
    stringsAsFactors = FALSE
  )
  out
}
young_leaf_table <- leaf_table(tree_young, "18-44")
old_leaf_table <- leaf_table(tree_old, "65+")
print(young_leaf_table, row.names = FALSE)
print(old_leaf_table, row.names = FALSE)
save_table(young_leaf_table, "tree_leaves_ages_18_44",
           "Classification tree leaves for ages 18--44", digits = 1)
save_table(old_leaf_table, "tree_leaves_ages_65_plus",
           "Classification tree leaves for ages 65 and older", digits = 1)

# =============================================================================
# Consistent weighted holdout evaluation of the three approaches
# =============================================================================
# Positive class is 1: vaccinated (consistent across ALL model metrics).
# For log loss, clip only at numerical epsilon; Brier/AUC use raw probabilities.
weighted_metrics <- function(yy, pp, ww) {
  yy <- as.numeric(yy)
  pp <- as.numeric(pp)
  ww <- as.numeric(ww)
  stopifnot(length(yy) == length(pp), length(yy) == length(ww),
            !anyNA(yy), !anyNA(pp), all(yy %in% c(0, 1)),
            all(is.finite(pp)), all(pp >= 0 & pp <= 1),
            all(is.finite(ww) & ww > 0))
  pred <- as.integer(pp >= 0.5)
  tp <- sum(ww[yy == 1 & pred == 1])
  tn <- sum(ww[yy == 0 & pred == 0])
  fp <- sum(ww[yy == 0 & pred == 1])
  fn <- sum(ww[yy == 1 & pred == 0])
  pp_clip <- pmin(pmax(pp, 1e-12), 1 - 1e-12)
  c(
    N = length(yy),
    AUC = as.numeric(WeightedROC::WeightedAUC(WeightedROC::WeightedROC(pp, yy, ww))),
    Accuracy = (tp + tn) / (tp + tn + fp + fn),
    Sensitivity = tp / (tp + fn),
    Specificity = tn / (tn + fp),
    F1 = if ((2 * tp + fp + fn) > 0) 2 * tp / (2 * tp + fp + fn) else NA_real_,
    Brier = weighted.mean((yy - pp)^2, ww),
    LogLoss = -weighted.mean(yy * log(pp_clip) + (1 - yy) * log1p(-pp_clip), ww)
  )
}

full_results <- rbind(
  data.frame(Model = "LASSO", as.list(weighted_metrics(ytest, p, w[test]))),
  data.frame(Model = "XGBoost", as.list(weighted_metrics(ytest, p_xgb, w[test])))
)
rownames(full_results) <- NULL
print(full_results, digits = 4, row.names = FALSE)
save_table(full_results, "lasso_vs_xgboost_full_test",
           "Full test-set prediction performance (survey weighted)")

# Evaluating LASSO and XGBoost on the SAME young/old subsets as the trees.
# Thus AUC is comparable WITHIN each age group, not across different samples.
test_age <- as.character(age_group[test])
ages <- list("18-44" = which(test_age == "18-44"),
             "65+" = which(test_age %in% c("65-74", "75+")))

age_results <- do.call(rbind, lapply(names(ages), function(label) {
  pos <- ages[[label]]  # positions within the test vector
  actual_rows <- test[pos]  # positions in data_ml_complete
  yy <- ytest[pos]
  ww <- w[actual_rows]
  tree_prob <- if (label == "18-44") {
    as.numeric(predict(tree_young, newdata = d[actual_rows, , drop = FALSE],
                       type = "prob")[, "Yes"])
  } else {
    as.numeric(predict(tree_old, newdata = d2[actual_rows, , drop = FALSE],
                       type = "prob")[, "Yes"])
  }
  preds <- list("LASSO" = p[pos], "XGBoost" = p_xgb[pos],
                "Classification tree" = tree_prob)
  do.call(rbind, lapply(names(preds), function(method) {
    data.frame(AgeGroup = label, Model = method,
               as.list(weighted_metrics(yy, preds[[method]], ww)))
  }))
}))
rownames(age_results) <- NULL
print(age_results, digits = 4, row.names = FALSE)
save_table(age_results, "model_comparison_by_age",
           "Age-specific held-out prediction performance (survey weighted)")

roc_lasso <- WeightedROC::WeightedROC(p, ytest, w[test])
roc_xgb <- WeightedROC::WeightedROC(p_xgb, ytest, w[test])
plot_roc <- function() {
  plot(roc_lasso$FPR, roc_lasso$TPR, type = "l", lwd = 2, col = "#EE6677",
       xlab = "False positive rate (not vaccinated predicted vaccinated)",
       ylab = "True positive rate (vaccinated identified)",
       main = "Weighted ROC: LASSO vs. XGBoost")
  lines(roc_xgb$FPR, roc_xgb$TPR, lwd = 2, col = "#228833")
  abline(0, 1, lty = 2)
  legend("bottomright", legend = c("LASSO", "XGBoost"),
         col = c("#EE6677", "#228833"), lwd = 2, bty = "n")
}
plot_roc()
png(file.path("flu_outputs", "lasso_xgboost_weighted_roc.png"),
    1200, 900, res = 140)
plot_roc()
dev.off()

# =============================================================================
# FAST PAIRED STATISTICAL TEST: XGBoost minus LASSO Brier loss
# =============================================================================
# H0: average squared probability error for XGBoost == LASSO.
# Negative Brier difference means XGBoost is better.
# This is not a test for equality of AUC; it tests another proper score.
# Build design from ALL complete-case rows, then subset to the test DOMAIN.
# This retains PSU/stratum information from the complete-case sample, rather
# than treating the test respondents as a standalone independently drawn survey.
# Still approximate: random respondent holdout, complete-case selection, and
# fixed fitted models. Training-model variability is not included.

brier_data <- data.frame(
  loss_diff = numeric(length(y)),
  on_test = seq_along(y) %in% test,
  wt = w,
  psu = psu,
  strata = strata
)
brier_data$loss_diff[test] <- (ytest - p_xgb)^2 - (ytest - p)^2

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
brier_full_design <- survey::svydesign(
  ids = ~psu, strata = ~strata, weights = ~wt,
  data = brier_data, nest = TRUE
)
brier_test_design <- subset(brier_full_design, on_test)
paired_brier <- survey::svymean(~loss_diff, design = brier_test_design)
delta_brier <- as.numeric(coef(paired_brier))
se_brier <- as.numeric(survey::SE(paired_brier))
df_brier <- survey::degf(brier_test_design)
if (!is.finite(se_brier) || se_brier <= 0 || df_brier <= 0) {
  stop("Cannot compute valid design-adjusted Brier SE; inspect PSU/strata")
}
t_stat <- delta_brier / se_brier
p_value <- 2 * stats::pt(-abs(t_stat), df = df_brier)
ci_brier <- delta_brier + stats::qt(c(0.025, 0.975), df = df_brier) * se_brier

brier_test <- data.frame(
  Comparison = "XGBoost - LASSO",
  Delta_Brier = delta_brier,
  SE = se_brier,
  CI95_low = ci_brier[1],
  CI95_high = ci_brier[2],
  t_statistic = t_stat,
  Degrees_of_freedom = df_brier,
  p_value = p_value
)
print(brier_test, digits = 7, row.names = FALSE)
save_table(brier_test, "paired_brier_test",
           "Paired design-adjusted difference in Brier scores (XGBoost minus LASSO)",
           digits = 6)

# Check number of test-PSUs per stratum: interpret approximate design SE carefully.
psu_per_stratum <- vapply(
  split(psu[test], strata[test]),
  function(z) length(unique(z)), integer(1))
cat("Number of test strata with only one PSU:",
    sum(psu_per_stratum < 2L), "out of", length(psu_per_stratum), "\n")
cat("Weighted Brier difference (XGBoost - LASSO):", delta_brier, "\n")
cat("95% CI:", ci_brier[1], "to", ci_brier[2],
    " | approximate p-value:", p_value, "\n")

# Store predictions for reproducibility, not for inclusion in the LaTeX report.
saveRDS(list(
    train = train, test = test, ytest = ytest, wtest = w[test],
    p_lasso = p, p_xgboost = p_xgb,
    full_results = full_results, age_results = age_results,
    brier_test = brier_test, best_rounds = best_rounds,
    leaf_young = young_leaf_table, leaf_older = old_leaf_table
  ), file.path("flu_outputs", "prediction_outputs.rds"))

cat("\nDONE. LaTeX and CSV tables, figures, and predictions saved in:",
    normalizePath("flu_outputs"), "\n")

# LIMITATIONS FOR REPORT:
# 1. Observational BRFSS: no causal claims.
# 2. Complete-case selection excludes respondents with missing predictors.
# 3. Weighted prediction metrics alone do not yield uncertainty intervals.
# 4. The Brier test is approximate design-based inference conditional on the
#    fitted models. It is NOT a test of AUC and does not repeat model training.
# 5. Trees describe 18-44 and 65+ only; age 45-64 is omitted intentionally.
# 6. AUC for each tree should be compared with LASSO/XGB in the SAME age group.
# 7. Leaf pathways are generated from actual fitted tree; do not hardcode.
