# Analyses of Toxic effects of symbiotic Waminoa extracts on Artemia
# by Sandra Montaño Salazar
# Figure 1.C and 1.D
# Figure S1

# 1. Load packages
library(ggplot2)
library(dplyr)
library(viridis)
library(wesanderson)
library(tidyverse)
library(stats)
library(rstatix)
library(dplyr)
library(readxl)
library("ggpubr")
library(rstatix)
library(survival)
library(survminer)

# 2. Set the pathway (modify workdir to fit your path structure)
workdir <- '/lisc/home/user/montano/Defensymb/'
setwd(workdir)

# 3. Create figure 1.C figure
# Graph Percentage of Artemia mortality vs. time in hours

# Load the data with exp name
exp <- read_excel("data/ARTEMIA_EXPERIMENTS_FINAL.xlsx", sheet = 'exp')

# 3.1 Calculate the percentage of mortality
mort <- exp %>%
  mutate(Percentage = (N_dead /N_total) * 100)

# 3.2 Calculate the average percentage of mortality
mort_avg <- mort %>%
  group_by(Treatment, time) %>%
  summarize(AveragePercentage = mean(Percentage))

mort_avg_gr <- mort %>%
  group_by(group, time) %>%
  summarize(AveragePercentage = mean(Percentage))

# 3.3 Calculate de standard error per each treatment in each point of time

mort_avg <- mort %>%
  group_by(Treatment, time) %>%
  summarize(
    AveragePercentage = mean(Percentage),
    StandardError = sd(Percentage) / sqrt(n())  # Calculate standard error
  )

mort_avg_gr <- mort %>%
  group_by(group, time) %>%
  summarize(
    AveragePercentage = mean(Percentage),
    StandardError = sd(Percentage) / sqrt(n())  # Calculate standard error
  )

# 3.4 Subset aposymbiotic and symbiotic treatments
apo_symb <- c("APO_A", "APO_B", "APO_C", "APO_D", "CONTROL","SW_A", "SW_B", "SW_C", "SW_D")

# 3.5 Filter the data frame to include only the selected treatments
apo_symb_mort_avg <- mort_avg[mort_avg$Treatment %in% apo_symb, ]

# 3.6 Graph
aposw <- ggplot(apo_symb_mort_avg,
                aes(x = time, y = AveragePercentage, color = Treatment)) +
  geom_point(size = 3, shape = 1) +
  geom_errorbar(aes(ymin = AveragePercentage - StandardError,
                    ymax = AveragePercentage + StandardError),
                width = 0.2) +
  geom_line(aes(group = Treatment), linewidth = 1) +   # linewidth replaces size for lines
  scale_color_manual(
    breaks = c("CONTROL", "APO_D", "APO_C", "APO_B", "APO_A",
               "SW_D", "SW_C", "SW_B", "SW_A"),
    labels = c("FASW only",
               "APO 2.2 ng/ml", "APO 4.5 ng/ml", "APO 9 ng/ml", "APO 18 ng/ml",
               "SYM 2.2 ng/ml", "SYM 4.5 ng/ml", "SYM 9 ng/ml", "SYM 18 ng/ml"),
    values = c("APO_A" = "#08306B", "APO_B" = "#2171B5",
               "APO_C" = "#6BAED6", "APO_D" = "#9ECAE1",
               "CONTROL" = "black",
               "SW_A" = "coral4", "SW_B" = "coral3",
               "SW_C" = "darkorange1", "SW_D" = "orange")
  ) +
  labs(
    x = "Time (hours)",
    y = expression("Percentage of " * italic("Artemia") * " mortality"),
    color = "Extract concentrations"
  ) +
  theme_minimal() +
  theme(
    legend.text  = element_text(size = 13),   # legend labels
    legend.title = element_text(size = 14),   # legend title
    axis.title.x = element_text(size = 16),   # x axis title
    axis.title.y = element_text(size = 16),   # y axis title
    axis.text.x  = element_text(size = 14),   # x axis numbers
    axis.text.y  = element_text(size = 14)    # y axis numbers
  )

aposw#figure 1c

# 4. Permutation test to check differences between aposymbiotic and symbiotic extracts with the raw data

# 4.1 Load raw data organizing in this table

raw_data = read_excel("artemia_experiments/ARTEMIA_EXPERIMENTS_FINAL.xlsx", sheet = 'exp5') |> 
  mutate(prop_dead = N_dead / N_total) |>
  mutate(mean_dead = mean(N_dead), .by = c(Treatment, time))

# 4.2 function for permutation test
perm_test_wells <- function(data,
                            treatment_col = "Treatment",
                            value_col = "prop_dead",
                            treat1 = NULL, # "SYM" treatment
                            treat2 = NULL, # "APO" treatment
                            alternative = c("two.sided", "greater", "less")) {
  
  alternative <- match.arg(alternative)
  
  # Ensure columns exist
  if (!treatment_col %in% names(data)) stop("treatment_col not found in data.")
  if (!value_col %in% names(data)) stop("value_col not found in data.")
  
  # Extract treatment labels if not provided
  trts <- unique(data[[treatment_col]])
  if (is.null(treat1) | is.null(treat2)) {
    if (length(trts) != 2) {
      stop("Data must contain exactly 2 treatments.")
    }
    treat1 <- trts[1]
    treat2 <- trts[2]
  }
  
  # Extract values
  x1 <- data[data[[treatment_col]] == treat1, ][[value_col]]
  x2 <- data[data[[treatment_col]] == treat2, ][[value_col]]
  
  if (length(x1) != 3 | length(x2) != 3) {
    stop("Each treatment must have exactly 3 wells.")
  }
  
  # Observed difference in means
  obs_diff <- mean(x1) - mean(x2)
  
  # Enumerate all exact 3-vs-3 permutations (20 total)
  all_vals <- c(x1, x2)
  combos <- combn(1:6, 3)
  
  # Calc all possible group mean differences
  perm_diffs <- apply(combos, 2, function(idx) {
    g1 <- all_vals[idx]
    g2 <- all_vals[-idx]
    mean(g1) - mean(g2)
  })
  
  # Compute exact p-value
  if (alternative == "two.sided") {
    p_value <- mean(abs(perm_diffs) >= abs(obs_diff))
  } else if (alternative == "greater") {
    p_value <- mean(perm_diffs >= obs_diff)
  } else {
    p_value <- mean(perm_diffs <= obs_diff)
  }
  
  return(tibble(
    treat1 = treat1,
    treat2 = treat2,
    mean_treat1 = mean(x1),
    mean_treat2 = mean(x2),
    diff = obs_diff,
    p_value = p_value,
    alternative = alternative
  ))
}

# 4.3 Test differences at the same concentrations between symbiotic and aposymbiotic extracts at different time points

# At 12 hours, at 18 ng/ml concentration 
d12_A = raw_data |> 
  filter(time == 12, Treatment %in% c("SW_A", "APO_A")) |> 
  select(Treatment, N_dead, prop_dead)

# At 12 hours, at 2.2 ng/ml concentration 
d12_D = raw_data |> 
  filter(time == 12, Treatment %in% c("SW_D", "APO_D")) |> 
  select(Treatment, N_dead, prop_dead)

# At 24 hours, at 18 ng/ml concentration 
d24_A = raw_data |> 
  filter(time == 24, Treatment %in% c("SW_A", "APO_A")) |> 
  select(Treatment, N_dead, prop_dead)

# At 24 hours, at 2.2 ng/ml concentration 
d24_D = raw_data |> 
  filter(time == 24, Treatment %in% c("SW_D", "APO_D")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 18 ng/ml concentration 
d48_A = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_A", "APO_A")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 9 ng/ml concentration 
d48_B = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_B", "APO_B")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 4.5 ng/ml concentration 
d48_C = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_C", "APO_C")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 2.2 ng/ml concentration 
d48_D = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_D", "APO_D")) |> 
  select(Treatment, N_dead, prop_dead)

# Comparing at the same concentration symbiotic extracts vs controls at different time points

# At 12 hours, at 18 ng/ml concentration
d12_control_A = raw_data |> 
  filter(time == 12, Treatment %in% c("SW_A", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 12 hours, at 2.2 ng/ml concentration
d12_control_D = raw_data |> 
  filter(time == 12, Treatment %in% c("SW_D", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 24 hours, at 18 ng/ml concentration
d24_control_A = raw_data |> 
  filter(time == 24, Treatment %in% c("SW_A", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 24 hours, at 2.2 ng/ml concentration
d24_control_D = raw_data |> 
  filter(time == 24, Treatment %in% c("SW_D", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 18 ng/ml concentration
d48_control_A = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_A", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 9 ng/ml concentration
d48_control_B = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_B", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 4.5 ng/ml concentration
d48_control_C = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_C", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# At 48 hours, at 2.2 ng/ml concentration
d48_control_D = raw_data |> 
  filter(time == 48, Treatment %in% c("SW_D", "CONTROL")) |> 
  select(Treatment, N_dead, prop_dead)

# 4.4 Permutation test results with the previous comparisons by well

perm_test_wells(d12_control_A,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_A", # sym
                treat2 = "CONTROL", # apo
                alternative = "greater")

perm_test_wells(d48_C,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_C", # sym
                treat2 = "APO_C", # apo
                alternative = "greater")

perm_test_wells(d12_control_D,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_D", # sym
                treat2 = "CONTROL", # apo
                alternative = "greater")

perm_test_wells(d24_A,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_A", # sym
                treat2 = "APO_A", # apo
                alternative = "greater")

perm_test_wells(d24_control_D,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_D", # sym
                treat2 = "CONTROL", # apo
                alternative = "greater")

perm_test_wells(d48_A,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_A", # sym
                treat2 = "APO_A", # apo
                alternative = "greater")

perm_test_wells(d48_D,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_D", # sym
                treat2 = "APO_D", # apo
                alternative = "greater")

perm_test_wells(d48_control_A,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_A", # sym
                treat2 = "CONTROL", # apo
                alternative = "greater")

perm_test_wells(d48_control_D,
                treatment_col = "Treatment",
                value_col = "prop_dead",
                treat1 = "SW_D", # sym
                treat2 = "CONTROL", # apo
                alternative = "greater")

# 5. Figure 1D boxplots at 12h and 24h with the 18 ng/ml and 2.2 ng/ml extracts, 
# comparing aposymbiotic and symbiotic extracts

# 5.1 Organize the order of the treatments
my_order <- c("CONTROL", "SW_D", "SW_A",
              "APO_D", "APO_A")

treatment_labels <- c(
  "APO_A"  = "18ng/ml",
  "APO_D"  = "2ng/ml",
  "SW_A"   = "18ng/ml",
  "SW_D"   = "2ng/ml",
  "CONTROL" = "FASW only"
)

# 5.2 Filter data at 24h
filtered24 <- mort %>%
  filter(time == 24, Treatment %in% my_order) %>%
  mutate(Treatment = factor(Treatment, levels = my_order))

# 5.3 Filter data at 12h
filtered12 <- mort %>%
  filter(time == 12, Treatment %in% my_order) %>%
  mutate(Treatment = factor(Treatment, levels = my_order))

# 5.4 Labels for the treatments
x_labels <- c(
  "APO_D"  = "APO\n2.2 ng/ml",
  "APO_A"  = "APO\n18 ng/ml",
  "SW_D"   = "SYM\n2.2 ng/ml",
  "SW_A"   = "SYM\n18 ng/ml",
  "APO_CON" = "FASW"
)

# 5.5 Graph for 12h and 24 h comparing APO and SYM extracts
p12 <- ggplot(filtered12,
              aes(x = Treatment, y = Percentage, fill = Treatment)) +
  geom_boxplot() +
  geom_point(position = position_jitterdodge(),
             color = "black", size = 2) +
  scale_x_discrete(labels = x_labels) +
  scale_fill_manual(
    values = c(
      "APO_A" = "#08306B",
      "APO_D" = "#9ECAE1",
      "SW_A"  = "coral4",
      "SW_D"  = "orange",
      "CONTROL" = "gray"
    )
  ) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = "12 h",
    x = NULL,
    y = expression("Percentage of " * italic("Artemia") * " mortality")
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_blank(),   # removes "Extract"
    axis.text.x  = element_blank(),   # removes the treatment labels
    axis.ticks.x = element_blank(),   # removes the tick marks
    legend.position = "none"
  )

p24 <- ggplot(filtered24,
              aes(x = Treatment, y = Percentage, fill = Treatment)) +
  geom_boxplot() +
  geom_point(position = position_jitterdodge(),
             color = "black", size = 2) +
  scale_x_discrete(labels = x_labels) +
  scale_fill_manual(
    values = c(
      "APO_A" = "#08306B",
      "APO_D" = "#9ECAE1",
      "SW_A"  = "coral4",
      "SW_D"  = "orange",
      "CONTROL" = "gray"
    )
  ) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = "24 h",
    x = "Extract",
    y = expression("Percentage of " * italic("Artemia") * " mortality")
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.position = "none"
  )

p12 / p24#figure 1d

# 6. Supplementary figure S1 Artemia survival curves using Kaplan-Meir method

# 6.1 Filter mortality data to leave the highest and lowest concentration extracts
mort <- mort %>%
  filter(Treatment %in% c("APO_A", "APO_D", 
                          "SW_A", "SW_D", 
                          "CONTROL"))
# arrange the data by treatment, replica and time
mort <- mort %>%
  arrange(Treatment, replica, time) %>%
  group_by(Treatment, replica) %>%
  mutate(
    new_dead = N_dead - lag(N_dead, default = 0)
  ) %>%
  ungroup()

# 6.2 Robust expansion to individual-level survival data
surv_data_expanded <- mort %>%
  group_by(Treatment, replica) %>%
  group_modify(~{
    df <- .x
    total_ind <- unique(df$N_total)
    
    # Vector to store death times
    death_times <- c()
    status <- c()
    
    for(i in 1:nrow(df)){
      nd <- df$new_dead[i]
      if(nd > 0){
        death_times <- c(death_times, rep(df$time[i], nd))
        status <- c(status, rep(1, nd))
      }
    }
    
    # Add censored individuals (alive at max time)
    n_dead_total <- sum(df$new_dead)
    n_censored <- total_ind - n_dead_total
    if(n_censored > 0){
      death_times <- c(death_times, rep(max(df$time), n_censored))
      status <- c(status, rep(0, n_censored))
    }
    
    # Create tibble safely
    tibble(
      time = death_times,
      status = status
    )
  }) %>%
  ungroup()

# 6.3 Kaplan-Meir curve
surv_clean <- surv_data_expanded %>%
  mutate(
    group = factor(Treatment,
                   levels = c("CONTROL",
                              "APO_A",
                              "APO_D",
                              "SW_A",
                              "SW_D"))
  )

km_fit <- survfit(Surv(time, status) ~ group, data = surv_clean)

ggsurvplot(
  km_fit,
  data = surv_clean,
  risk.table = FALSE,
  conf.int = FALSE,
  pval = FALSE,
  xlab = "Time (hours)",
  ylab = "Survival probability",
  break.time.by = 6,
  xlim = c(0, 48),
  legend.title = "",
  legend.labs = c(
    "Control",
    "APO 18 ng·ml⁻¹",
    "APO 2.2 ng·ml⁻¹",
    "SYM 18 ng·ml⁻¹",
    "SYM 2.2 ng·ml⁻¹"
  ),
  ggtheme = theme_minimal(base_size = 16),
  palette = c("gray40",
              "#0072b2",
              "#9ECAE1",
              "#d55e00",
              "orange")
)

# 6.4 Statistical test to compare APO vs SYM extracts
pairwise_survdiff(
  Surv(time, status) ~ group,
  data = surv_clean,
  p.adjust.method = "BH"
)

