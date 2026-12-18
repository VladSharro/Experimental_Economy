rm(list=ls( ))

library(haven)
library(caret)
library(corrplot)
library(glmnet)
library(WeightedROC)

setwd("~/FAU/MSE2020627/Seminar Experimental")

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
sort(colSums(is.na(data_ml_clean[, setdiff(names(data_ml_clean), "FLSHTMY3")])), decreasing = TRUE)

keep <- complete.cases(data_ml_clean[, setdiff(names(data_ml_clean), "FLSHTMY3")])
data_ml_complete <- data_ml_clean[keep, ]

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
test <- (-train)
ytest <- y[test]

# ---- Save / load prepared data -----------------------------------------------

saveRDS(list(data = data_ml_complete, x = x, y = y, w = w, age_group = age_group, int_month = int_month, shot = shot, gap = gap, train = train, test = test, ytest = ytest, season = season), "flu_ready.rds")
flu <- readRDS("flu_ready.rds")

data_ml_complete <- flu$data
x <- flu$x
y <- flu$y
w <- flu$w
age_group <- flu$age_group
int_month <- flu$int_month
shot <- flu$shot
gap <- flu$gap
train <- flu$train
test <- flu$test
ytest <- flu$ytest
season <- flu$season

# ---- Descriptives ------------------------------------------------------------

summary(data_ml_complete)                      # especially look at: BMI, age, MENTHLTH, PHYSHLTH, CHILDREN (82 max???)
summary(w)                                     # extreme weights?
cor(Filter(is.numeric, data_ml_complete))      # correlations: age&flushot (0.25)
corrplot(cor(Filter(is.numeric, data_ml_complete)), method = "color", addCoef.col = "black", number.cex = 0.5)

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

both <- rbind(prepare_file("LLCP2020.XPT", 2020),
              prepare_file("LLCP2021.XPT", 2021))

table(both$int_month, both$file)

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
uptake

barplot(uptake, ylim = c(0, 0.6), col = c("steelblue", "tomato"),
        main = "Flu vaccination uptake by year (weighted)",
        ylab = "Share vaccinated")

# No large net change in Feb-May uptake, 2020 vs 2021
# COVID timing is not huge concern => no sign that COVID raised flu vaccination (needed data from year 2021 to see this)

# ---- Seasonal comparison -----------------------------------------------------

# seasonal comparison?
s <- int_month %in% 3:7
round(prop.table(xtabs(w[s] ~ age_group[s] + season[s]), 1), 3)
tab <- prop.table(xtabs(w[s] ~ season[s] + age_group[s]), 2)[c("Never", "Spring", "Summer", "Autumn", "Winter"), ]
barplot(tab, col = c("grey80", "seagreen", "gold", "tomato", "steelblue"), legend.text = TRUE,border = NA, xlim = c(0, 6), main = "When people got their flu shot, by age (2019/20 season)", ylab = "Share of age group")
barplot(prop.table(tapply(w[s], season[s], sum))[c("Never", "Spring", "Summer", "Autumn", "Winter")], col = c("grey80", "seagreen", "gold", "tomato", "steelblue"), main = "When people got their flu shot (2019/20 season)", ylab = "Share")
#Timing of shots does not differ across age groups 

# ---- LASSO -------------------------------------------------------------------

set.seed(123)
cv <- cv.glmnet(x[train, ], y[train], family = "binomial", weights = w[train], nfolds = 5) # binomial deviance: score for the predicted probabilities; lower = better
plot(cv) # red dots: average score across 5 folds, grey bars: how much it varied between folds (dotted line left: lambda.min, right: lambda.1se - penalty whose score is still within 1 SE of the best but uses less variables, performs as well as the best and is simpler)
model <- glmnet(x[train, ], y[train], family = "binomial", weights = w[train], lambda = cv$lambda.1se)
p <- predict(model, x[test, ], type = "response")[, 1]

b <- as.matrix(coef(model))
b <- b[b[, 1] != 0, , drop = FALSE] # pick only non-zero ones
b[order(-abs(b[, 1])), , drop = FALSE] # order by absolute size and display 
# INTERPRETATION: coeff = log odds, exp(coeff) = odds ratio e.g. CHECKUP Never: those people are less likely to be vaccinated than people with a checkup within 1 year (odds ratio 0.63)

pred <- as.numeric(p > 0.5) # predicted class: 1 = vaccinated if p > 0.5, else 0
cm  <- confusionMatrix(round(xtabs(w[test] ~ pred + ytest)), positive = "0")
cm
#                              actual: not vacc.   actual: vacc.
# predicted: not vaccinated         53,902            25,540
# predicted: vaccinated             24,724            46,107
# Sensitivity 68.6%: share of the unvaccinated correctly found
# Specificity 64.4%: share of the vaccinated correctly recognised

roc <- WeightedROC(p, ytest, w[test])
plot(roc$FPR, roc$TPR, type = "l", xlab = "Share of unvaccinated wrongly called vaccinated", ylab = "Share of vaccinated correctly found", main = "ROC curve (lasso)")
abline(0, 1, lty = 2)
# ROC curve: share of vaccinated correctly found vs. unvaccinated wrongly labelled, for every cut-off (dashed line = coin flip)
auc <- WeightedAUC(roc)
auc
# AUC: chance that a random vaccinated person gets a higher p than a random unvaccinated one (0.5 = coin flip, 1 = every vaccinated person gets a higher predicted probability than every unvaccinated person)
# RESULTS: AUC=0.73: if you pick one vaccinated and one unvaccinated person at random, the lasso gives the vaccinated person the higher probability in about 73% of cases

plot(cv$glmnet.fit, xvar = "lambda")
abline(v = log(cv$lambda.1se), lty = 2)
# Coefficient paths: each line = one variable shrinking to 0 as the penalty grows; numbers on top = variables still in the model; dashed line = chosen penalty (1se, ~52 variables)

# ---- LASSO: odds ratios of selected variables ----

pick <- data.frame(
  var   = c("HLTHPLN1", "MEDCOST", "PERSDOC2No", "CHECKUP15+ years",
            "CVDCRHD4", "CHCCOPD2", "ASTHMA3", "X_SMOKER3Never",
            "EMPLOY1Retired", "EMPLOY1Student", "EDUCACollege graduate", "X_RACEBlack, non-Hispanic", "X_RACEHispanic",
            "X_AGE80"),
  label = c("Insured (vs. uninsured)", "Cost barrier: yes (vs. no)", "Personal doctor: none (vs. one)", "Checkup: 5+ years (vs. within 1 year)",
            "Heart disease (vs. none)", "COPD (vs. none)", "Asthma (vs. none)", "Never smoked (vs. daily smoker)",
            "Retired (vs. employed)", "Student (vs. employed)", "College graduate (vs. no school)", "Black (vs. White)", "Hispanic (vs. White)",
            "10 years older"),
  theme = rep(c("Access to health care", "Health status", "Background", "Age"), c(4, 4, 5, 1)),
  unit  = c(rep(1, 13), 10))

cols <- c("Access to health care" = "steelblue", "Health status" = "tomato", "Background" = "seagreen", "Age" = "grey30") # color by theme
pick$or <- exp(pick$unit * coef(model)[pick$var, 1]) # Odds ratio = exp(unit * lasso coefficient), because we change age to effect at 10 year interval

dotchart(pick$or, labels = pick$label, groups = factor(pick$theme, unique(pick$theme)), log = "x", pch = 16,
         color = cols[pick$theme], gcolor = cols[unique(pick$theme)], xlab = "Odds ratio (log scale)", main = "Lasso: odds ratios for flu vaccination by characteristic")
abline(v = 1, lty = 2)
# Insured (vs. uninsured): OR 1.49 = 49% higher odds; insurance goes with more shots
# Cost barrier: yes (vs. no): OR 0.95 = 5% lower odds; close to 1, cost itself separates little
# Personal doctor: none (vs. one): OR 0.68 = 32% lower odds; no regular doctor, fewer shots
# Checkup: 5+ years (vs. within 1 year): OR 0.35 = 65% lower odds; strongest effect, no contact with the system
# Heart disease (vs. none): OR 1.22 = 22% higher odds; at-risk group, only slightly more vaccinated
# COPD (vs. none): OR 1.10 = 10% higher odds; very small effect
# Asthma (vs. none): OR 1.12 = 12% higher odds; very small effect
# Never smoked (vs. daily smoker): OR 1.27 = 27% higher odds; healthier behaviour, more shots
# Retired (vs. employed): OR 1.39 = 39% higher odds; older, more contact with doctors
# Student (vs. employed): OR 1.57 = 57% higher odds; highest of all, young but vaccinated more than the employed
# College graduate (vs. no school): OR 1.47 = 47% higher odds; compared with a tiny reference group
# Black (vs. White): OR 0.73 = 27% lower odds; gap remains after controlling for access
# Hispanic (vs. White): OR 0.87 = 13% lower odds; smaller gap
# 10 years older: OR 1.16 = 16% higher odds per decade; small because retired and chronic conditions carry age information

# Odds ratios are associations with other variables held fixed, not causal effects
# The surprise: people with heart disease, COPD or asthma, who need the shot most, are only a little more likely to get it
# Whether people see a doctor matters much more for getting a flu shot than whether they are sick
# Concern: people usually have to visit a doctor to get a flu shot (checkup may partially measure the outcome) --> what if we remove it?

x2 <- x[, !grepl("^CHECKUP1", colnames(x))]   # drop all checkup columns
cv2 <- cv.glmnet(x2[train, ], y[train], family = "binomial", weights = w[train], nfolds = 5)
model2 <- glmnet(x2[train, ], y[train], family = "binomial", weights = w[train], lambda = cv2$lambda.1se)
p2 <- predict(model2, x2[test, ], type = "response")[, 1]
WeightedAUC(WeightedROC(p2, ytest, w[test]))  
# Excluding the checkup variables, which may partly capture the visit at which the shot is given, lowers the test AUC only slightly (0.729 to 0.721)

# ---- Evaluation --------------------------------------------------------------

eval_lasso <- data.frame(
  Model       = "Lasso",
  Accuracy    = unname(cm$overall["Accuracy"]),
  Sensitivity = unname(cm$byClass["Sensitivity"]),       # unvaccinated correctly found
  Specificity = unname(cm$byClass["Specificity"]),       # vaccinated correctly found
  F1          = unname(cm$byClass["F1"]),            # balance of sensitivity and PPV
  AUC         = auc)

kable(eval_lasso, digits = 3, row.names = FALSE,
      caption = "Lasso: test-set performance") |>
  kable_classic_2(full_width = FALSE) |>
  row_spec(0, bold = TRUE) |>
  column_spec(1, border_right = TRUE, include_thead = TRUE)  
