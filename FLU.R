rm(list=ls( ))

library(haven)
library(caret)
library(glmnet)

setwd("~/FAU/MSE2020627/Seminar Experimental")

data <- read_xpt("LLCP2020.XPT")

required_vars <- c(
  "FLUSHOT7", # TARGET: Flu shot or nasal spray in past 12 months 1-Y, 2-N, 7-DK, 9-Refused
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
  "SMOKE100", # Smoked at Least 100 Cigarettes 1-Y, 2-N, 7-DK, 9-Refused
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

# Flu shot (TARGET): 1 = Not vaccinated, 0 = Vaccinated
data_ml_clean$FLUSHOT7 <- ifelse(
  data_ml_clean$FLUSHOT7 == 2, 1,
  ifelse(data_ml_clean$FLUSHOT7 == 1, 0, NA)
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

# Smoking: 0 = No, 1 = Yes
data_ml_clean$SMOKE100 <- ifelse(
  data_ml_clean$SMOKE100 == 1, 1,
  ifelse(data_ml_clean$SMOKE100 == 2, 0, NA)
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

# Income
data_ml_clean$INCOME2 <- factor(
  data_ml_clean$INCOME2,
  levels = 1:8,
  labels = c(
    "Below $10,000",
    "$10,000-$14,999",
    "$15,000-$19,999",
    "$20,000-$24,999",
    "$25,000-$34,999",
    "$35,000-$49,999",
    "$50,000-$74,999",
    "$75,000 or more"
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
  ),
  ordered = TRUE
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

data_ml_complete <- na.omit(data_ml_clean)

write_dta(data_ml_complete, "data_ml_complete2.dta")

data_ml_complete <- read_dta("data_ml_complete2.dta")

data_ml_complete$EDUCA    <- as_factor(data_ml_complete$EDUCA)
data_ml_complete$INCOME2  <- as_factor(data_ml_complete$INCOME2)
data_ml_complete$MARITAL  <- as_factor(data_ml_complete$MARITAL)
data_ml_complete$CHECKUP1 <- as_factor(data_ml_complete$CHECKUP1)
data_ml_complete$EMPLOY1  <- as_factor(data_ml_complete$EMPLOY1)
data_ml_complete$RENTHOM1 <- as_factor(data_ml_complete$RENTHOM1)
data_ml_complete$GENHLTH  <- as_factor(data_ml_complete$GENHLTH)
data_ml_complete$X_RACE   <- as_factor(data_ml_complete$X_RACE)
data_ml_complete$X_STATE  <- as_factor(data_ml_complete$X_STATE)
data_ml_complete$SEATBELT <- as_factor(data_ml_complete$SEATBELT) 
data_ml_complete$PERSDOC2 <- as_factor(data_ml_complete$PERSDOC2)   


# Vaccination distribution
barplot(prop.table(table(data_ml_complete$FLUSHOT7)),
        main = "Flu vaccination status",
        ylab = "Share", ylim = c(0, 0.7))

# Age by vaccination status
boxplot(X_AGE80 ~ FLUSHOT7, data = data_ml_complete,
        main = "Age by vaccination status",
        xlab = "", ylab = "Age")

# Share of not vaccinated by income
y <- data_ml_complete$FLUSHOT7
not_vacc <- as.character(y) %in% c("1", "NotVaccinated")

share <- tapply(not_vacc, data_ml_complete$INCOME2, mean)
print(round(share, 3))

par(mar = c(10, 4, 3, 1))
barplot(share, las = 2, ylim = c(0, 1),
        main = "Share not vaccinated by income",
        ylab = "Share")
par(mar = c(5, 4, 4, 2) + 0.1)
