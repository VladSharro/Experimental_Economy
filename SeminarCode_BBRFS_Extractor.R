#Only once


library(haven)

url <- "https://www.cdc.gov/brfss/annual_data/2020/files/LLCP2020XPT.zip"

download.file(url, "brfss2020.zip", mode = "wb")

unzip("brfss2020.zip", exdir = "brfss2020")


file <- list.files(
  "brfss2020",
  pattern = "\\.xpt$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)

brfss_2020 <- read_xpt(file[1])

dim(brfss_2020)
head(brfss_2020)


#Install once
#install.packages(c(
#"dplyr", "tidyr", "ggplot2",
#  "scales", "skimr", "survey"
#))

library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(skimr)
library(survey)

# Amount
dim(brfss_2020)

# Structure
glimpse(brfss_2020)

# All stat
summary(brfss_2020)

# First 20 str
View(head(brfss_2020, 20))

# Stat on main param
skim(brfss_2020 %>%
       select(GENHLTH, PHYSHLTH, MENTHLTH,
              SEXVAR, `_AGE80`, `_BMI5`))

variable_info <- tibble(
  variable = names(brfss_2020),
  
  description = sapply(brfss_2020, function(x) {
    lab <- attr(x, "label")
    if (is.null(lab)) "" else as.character(lab)
  }),
  
  missing_pct = sapply(
    brfss_2020,
    function(x) mean(is.na(x)) * 100
  )
)

View(variable_info)

#Variables with the most NA

variable_info %>%
  arrange(desc(missing_pct)) %>%
  head(25)

df <- brfss_2020 %>%
  transmute(
    sex = case_when(
      SEXVAR == 1 ~ "Man",
      SEXVAR == 2 ~ "Woman",
      TRUE ~ NA_character_
    ),
    
    # Age (80 is 80+)
    age = as.numeric(`_AGE80`),
    
    # BMI: * 100
    bmi = case_when(
      between(as.numeric(`_BMI5`), 1200, 9998) ~
        as.numeric(`_BMI5`) / 100,
      TRUE ~ NA_real_
    ),
    
    # Самооценка здоровья
    health = case_when(
      GENHLTH == 1 ~ "Best",
      GENHLTH == 2 ~ "Very good",
      GENHLTH == 3 ~ "Good",
      GENHLTH == 4 ~ "Satisfactory",
      GENHLTH == 5 ~ "Bad",
      TRUE ~ NA_character_
    ),
    
    # Days of poor physical health
    physical_days = case_when(
      PHYSHLTH == 88 ~ 0,
      between(PHYSHLTH, 1, 30) ~ as.numeric(PHYSHLTH),
      TRUE ~ NA_real_
    ),
    
    # Days of poor mental health
    mental_days = case_when(
      MENTHLTH == 88 ~ 0,
      between(MENTHLTH, 1, 30) ~ as.numeric(MENTHLTH),
      TRUE ~ NA_real_
    ),
    
    # Диабет
    diabetes = case_when(
      DIABETE4 == 1 ~ "Diabetes",
      DIABETE4 == 2 ~ "Diabetes during pregnancy",
      DIABETE4 == 3 ~ "There is no diabetes",
      DIABETE4 == 4 ~ "Prediabetes",
      TRUE ~ NA_character_
    ),
    
    state = as.character(`_STATE`),
    
    # Variables for weighted analysis
    weight = as.numeric(`_LLCPWT`),
    strata = as.numeric(`_STSTR`),
    psu = as.numeric(`_PSU`)
  ) %>%
  mutate(
    health = factor(
      health,
      levels = c(
        "Best", "Very good", "Good",
        "Satisfactory", "Bad"
      )
    ),
    obese = if_else(
      !is.na(bmi),
      as.numeric(bmi >= 30),
      NA_real_
    )
  )

glimpse(df)


p1 <- variable_info %>%
  slice_max(missing_pct, n = 25) %>%
  ggplot(aes(
    x = reorder(variable, missing_pct),
    y = missing_pct
  )) +
  geom_col(fill = "#E76F51") +
  coord_flip() +
  labs(
    title = "Top 25 variables by NA fraction",
    x = NULL,
    y = "Percentage of passes (%)"
  ) +
  theme_minimal()

p1


p2 <- ggplot(df, aes(x = age)) +
  geom_histogram(
    binwidth = 5,
    fill = "#457B9D",
    color = "white"
  ) +
  labs(
    title = "Age of BRFSS respondents",
    subtitle = "Age 80 means 80 years and older",
    x = "Age",
    y = "Number of respondents"
  ) +
  theme_minimal()

p2


p3 <- ggplot(df, aes(x = bmi)) +
  geom_histogram(
    binwidth = 1,
    fill = "#2A9D8F",
    color = "white"
  ) +
  geom_vline(
    xintercept = c(18.5, 25, 30),
    linetype = "dashed",
    color = "red"
  ) +
  coord_cartesian(xlim = c(15, 50)) +
  labs(
    title = "BMI Distribution",
    subtitle = "Dotted line: borders 18.5, 25 and 30",
    x = "BMI (kg/m2)",
    y = "Number of respondents"
  ) +
  theme_minimal()

p3


p4 <- df %>%
  filter(!is.na(health)) %>%
  count(health) %>%
  mutate(pct = n / sum(n)) %>%
  ggplot(aes(x = health, y = pct, fill = health)) +
  geom_col(show.legend = FALSE) +
  scale_y_continuous(labels = percent) +
  labs(
    title = "How do respondents rate their health",
    x = NULL,
    y = "The proportion of respondents"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(
    angle = 30, hjust = 1
  ))

p4



p5 <- ggplot(
  df %>% filter(!is.na(sex), !is.na(bmi)),
  aes(x = sex, y = bmi, fill = sex)
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.7
  ) +
  coord_cartesian(ylim = c(15, 50)) +
  labs(
    title = "Distribution of BMI by gender",
    x = NULL,
    y = "BMI"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

p5



days_data <- df %>%
  select(physical_days, mental_days) %>%
  pivot_longer(
    everything(),
    names_to = "type",
    values_to = "days"
  ) %>%
  filter(!is.na(days)) %>%
  count(type, days)

p6 <- ggplot(days_data, aes(x = days, y = n)) +
  geom_col(fill = "#7B6DCC") +
  facet_wrap(
    ~type,
    labeller = as_labeller(c(
      physical_days = "Physical health",
      mental_days = "Mental health"
    ))
  ) +
  labs(
    title = "Days of feeling unwell in the last 30 days",
    x = "Number of days",
    y = "Number of responses"
  ) +
  theme_minimal()

p6



p7 <- ggplot(
  df %>% filter(!is.na(age), !is.na(bmi)),
  aes(x = age, y = bmi)
) +
  geom_bin2d(bins = 35) +
  scale_fill_viridis_c(
    trans = "log10",
    name = "Quantity"
  ) +
  coord_cartesian(ylim = c(15, 50)) +
  labs(
    title = "The relationship between age and BMI",
    x = "Age",
    y = "BMI"
  ) +
  theme_minimal()

p7


age_health <- df %>%
  filter(!is.na(age), !is.na(health)) %>%
  mutate(
    age_group = cut(
      age,
      breaks = c(17, 29, 39, 49, 59, 69, 80),
      labels = c(
        "18-29", "30-39", "40-49",
        "50-59", "60-69", "70+"
      )
    )
  ) %>%
  count(age_group, health) %>%
  group_by(age_group) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup()

p8 <- ggplot(
  age_health,
  aes(x = age_group, y = health, fill = pct)
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(labels = percent) +
  labs(
    title = "Self-assessment of health by age group",
    x = "Age group",
    y = NULL,
    fill = "Fraction"
  ) +
  theme_minimal()

p8


p9 <- ggplot(
  df %>% filter(!is.na(sex), !is.na(diabetes)),
  aes(x = sex, fill = diabetes)
) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = percent) +
  labs(
    title = "Answers about diabetes by gender",
    x = NULL,
    y = "The proportion of respondents",
    fill = "Category"
  ) +
  theme_minimal()

p9

p10 <- df %>%
  count(state, sort = TRUE) %>%
  slice_head(n = 15) %>%
  ggplot(aes(
    x = reorder(state, n),
    y = n
  )) +
  geom_col(fill = "#264653") +
  coord_flip() +
  labs(
    title = "Top 15 territories by number of interviews",
    subtitle = "On the Y—axis are the numeric codes of states and territories",
    x = "Territory code",
    y = "Number of interviews"
  ) +
  theme_minimal()

p10


options(survey.lonely.psu = "adjust")

design <- svydesign(
  ids = ~psu,
  strata = ~strata,
  weights = ~weight,
  data = df,
  nest = TRUE
)

obesity_stats <- svyby(
  ~obese,
  ~sex,
  design,
  svymean,
  na.rm = TRUE,
  vartype = "ci"
)

print(obesity_stats)

p11 <- ggplot(
  obesity_stats,
  aes(x = sex, y = obese, fill = sex)
) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_errorbar(
    aes(ymin = ci_l, ymax = ci_u),
    width = 0.15
  ) +
  scale_y_continuous(labels = percent) +
  labs(
    title = "Weighted percentage of obese respondents",
    subtitle = "BMI ≥ 30, 95% confidence interval",
    x = NULL,
    y = "Fraction"
  ) +
  theme_minimal()

p11


plots <- list(
  missing = p1,
  age = p2,
  bmi = p3,
  general_health = p4,
  bmi_by_sex = p5,
  healthy_days = p6,
  age_bmi = p7,
  age_health = p8,
  diabetes = p9,
  states = p10,
  weighted_obesity = p11
)

dir.create("brfss_graphs", showWarnings = FALSE)

for (name in names(plots)) {
  ggsave(
    filename = file.path(
      "brfss_graphs",
      paste0(name, ".png")
    ),
    plot = plots[[name]],
    width = 9,
    height = 6,
    dpi = 160
  )
}
