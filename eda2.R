
library(tidyverse)
library(lubridate)
library(pheatmap)
library(patchwork)

load("temperature estimates.RData")

bp <- read.csv("ASHES_full_data.csv")

school_day0 <- read.csv("school_estimates_exposure.csv")
home_day0 <-  read.csv("home_estimates_exposure.csv")

bp$interview_date <- as.Date(bp$interview_date, format = "%m/%d/%y")
temp_school$date <- as.Date(temp_school$date, format = "%m/%d/%y")
school_day0$date <- as.Date(school_day0$date)
home_day0$date <- as.Date(home_day0$date)

school_day0 <- school_day0 %>% 
  select(-c(X)) %>%
  mutate(avg_cool = NA, ext_cool = NA)

home_day0 <- home_day0 %>% 
  select(-c(X)) %>%
  mutate(avg_cool = NA, ext_cool = NA)

# add day 0 estimates, replace existing day 0 dates with new day 0 data

temp_school <- rows_upsert(temp_school, school_day0, by = c("site_id", "date")) %>%
  arrange(site_id, date)

temp_home <- rows_upsert(temp_home, home_day0, by = c("site_id", "date")) %>%
  arrange(site_id, date)

# preprocessing function

bp_sites <- bp$record_id
bp_dates <- bp$interview_date
names(bp_dates) <- bp_sites

preprocess <- function(df, varname){
  new_df <- df %>%
    filter(site_id %in% bp_sites) %>%
    mutate(bp_date = as.Date(bp_dates[as.character(site_id)])) %>%
    crossing(lag_day = 0:30) %>%
    filter(date == bp_date - lag_day) %>%
    select(site_id, lag_day, all_of(varname)) %>%
    arrange(site_id, lag_day) %>%
    pivot_wider(
      names_from = lag_day,
      values_from = .data[[varname]],
      names_prefix = varname
    )
  
  for (l in c(1, 2, 6, 13, 29)){
    cols_selected <- paste0(varname, seq(0, l))
    cols <- new_df[,cols_selected]
    new_df[[paste0(varname, "_lag0_", l)]] <- rowMeans(cols, na.rm = TRUE)
  }
  
  new_df <- new_df %>% select(-c(paste0(varname, seq(8, 30))))
  return(new_df)
}

# scatterplot function

scatter_plot <- function(df, var_name, bp_var_name){
  
  p <- ggplot(df, aes(x = .data[[var_name]], y = .data[[bp_var_name]])) +
    geom_point() + # aes(color = bp.cat1)
    geom_smooth(method = "lm", se = FALSE) +
    # scale_color_manual(values = c("indianred1", "dodgerblue")) +
    labs(x = var_name, y = bp_var_name) +
    theme_minimal() +
    theme(legend.position = "none")
  
  return(p)
}
  
# ============================================================================
# School
# ============================================================================

mean_ovr_school <- preprocess(temp_school, "mean_ovr")
mean_day_school <- preprocess(temp_school, "mean_day")
mean_night_school <- preprocess(temp_school, "mean_night")
max_ovr_school <- preprocess(temp_school, "max_ovr")
max_day_school <- preprocess(temp_school, "max_day")
max_night_school <- preprocess(temp_school, "max_night")
min_ovr_school <- preprocess(temp_school, "min_ovr")
min_day_school <- preprocess(temp_school, "min_day")
min_night_school <- preprocess(temp_school, "min_night")

# get only day 0 cols for eda

eda_school_df <- left_join(mean_ovr_school, mean_day_school, by="site_id") %>%
  left_join(mean_night_school, by="site_id") %>%
  left_join(max_ovr_school, by="site_id") %>%
  left_join(max_day_school, by="site_id") %>%
  left_join(max_night_school, by="site_id") %>%
  left_join(min_ovr_school, by="site_id") %>%
  left_join(min_day_school, by="site_id") %>%
  left_join(min_night_school, by="site_id")

eda_school_df <- left_join(bp, eda_school_df, by=c("record_id"="site_id"))

# ----------------------------------------------------------------------------
# heatmap

data_matrix <- eda_school_df %>%
  select(ends_with("0"), sbp, dbp) %>%
  select(-c(ndvi.100)) %>%
  na.omit() %>%
  as.matrix()

cor_matrix <- cor(data_matrix)

pheatmap(cor_matrix, cluster_rows = FALSE, cluster_cols = FALSE,
         main = "Correlation Between Day 0 Temperature Variables and Blood Pressure - School")

# cluster variables
pheatmap(cor_matrix, cluster_rows = TRUE, cluster_cols = TRUE,
         main = "Correlation Between Day 0 Temperature Variables and Blood Pressure - School")

# ----------------------------------------------------------------------------
# scatterplots

# school sbp

p1 <- scatter_plot(eda_school_df, "mean_ovr0", "sbp")
p2 <- scatter_plot(eda_school_df, "mean_day0", "sbp")
p3 <- scatter_plot(eda_school_df, "mean_night0", "sbp")
p4 <- scatter_plot(eda_school_df, "max_ovr0", "sbp")
p5 <- scatter_plot(eda_school_df, "max_day0", "sbp")
p6 <- scatter_plot(eda_school_df, "max_night0", "sbp")
p7 <- scatter_plot(eda_school_df, "min_ovr0", "sbp")
p8 <- scatter_plot(eda_school_df, "min_day0", "sbp")
p9 <- scatter_plot(eda_school_df, "min_night0", "sbp")

(p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9) +
  plot_annotation(title = "School SBP vs. Day 0 Temperature Metrics",
                  theme = theme(plot.title = element_text(size = 20, face = "bold", 
                                                          hjust = 0.5))
  )
rm(p1, p2, p3, p4, p5, p6, p7, p8, p9)

# school dbp

p1 <- scatter_plot(eda_school_df, "mean_ovr0", "dbp")
p2 <- scatter_plot(eda_school_df, "mean_day0", "dbp")
p3 <- scatter_plot(eda_school_df, "mean_night0", "dbp")
p4 <- scatter_plot(eda_school_df, "max_ovr0", "dbp")
p5 <- scatter_plot(eda_school_df, "max_day0", "dbp")
p6 <- scatter_plot(eda_school_df, "max_night0", "dbp")
p7 <- scatter_plot(eda_school_df, "min_ovr0", "dbp")
p8 <- scatter_plot(eda_school_df, "min_day0", "dbp")
p9 <- scatter_plot(eda_school_df, "min_night0", "dbp")

(p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9) +
  plot_annotation(title = "School DBP vs. Day 0 Temperature Metrics",
                  theme = theme(plot.title = element_text(size = 20, face = "bold", 
                                                          hjust = 0.5))
  )
rm(p1, p2, p3, p4, p5, p6, p7, p8, p9)

# ============================================================================
# Home
# ============================================================================

mean_ovr_home <- preprocess(temp_home, "mean_ovr")
mean_day_home <- preprocess(temp_home, "mean_day")
mean_night_home <- preprocess(temp_home, "mean_night")
max_ovr_home <- preprocess(temp_home, "max_ovr")
max_day_home <- preprocess(temp_home, "max_day")
max_night_home <- preprocess(temp_home, "max_night")
min_ovr_home <- preprocess(temp_home, "min_ovr")
min_day_home <- preprocess(temp_home, "min_day")
min_night_home <- preprocess(temp_home, "min_night")

# get only day 0 cols for eda

eda_home_df <- left_join(mean_ovr_home, mean_day_home, by="site_id") %>%
  left_join(mean_night_home, by="site_id") %>%
  left_join(max_ovr_home, by="site_id") %>%
  left_join(max_day_home, by="site_id") %>%
  left_join(max_night_home, by="site_id") %>%
  left_join(min_ovr_home, by="site_id") %>%
  left_join(min_day_home, by="site_id") %>%
  left_join(min_night_home, by="site_id")

eda_home_df <- left_join(bp, eda_home_df, by=c("record_id"="site_id"))

# ----------------------------------------------------------------------------
# heatmap

data_matrix <- eda_home_df %>%
  select(ends_with("0"), sbp, dbp) %>%
  select(-c(ndvi.100)) %>%
  na.omit() %>%
  as.matrix()

cor_matrix <- cor(data_matrix)

pheatmap(cor_matrix, cluster_rows = FALSE, cluster_cols = FALSE,
         main = "Correlation Between Day 0 Temperature Variables and Blood Pressure - Home")


# cluster variables
pheatmap(cor_matrix, cluster_rows = TRUE, cluster_cols = TRUE,
         main = "Correlation Between Day 0 Temperature Variables and Blood Pressure - Home")


# ----------------------------------------------------------------------------
# scatterplots

# home sbp

p1 <- scatter_plot(eda_home_df, "mean_ovr0", "sbp")
p2 <- scatter_plot(eda_home_df, "mean_day0", "sbp")
p3 <- scatter_plot(eda_home_df, "mean_night0", "sbp")
p4 <- scatter_plot(eda_home_df, "max_ovr0", "sbp")
p5 <- scatter_plot(eda_home_df, "max_day0", "sbp")
p6 <- scatter_plot(eda_home_df, "max_night0", "sbp")
p7 <- scatter_plot(eda_home_df, "min_ovr0", "sbp")
p8 <- scatter_plot(eda_home_df, "min_day0", "sbp")
p9 <- scatter_plot(eda_home_df, "min_night0", "sbp")

(p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9) +
  plot_annotation(title = "Home SBP vs. Day 0 Temperature Metrics",
                  theme = theme(plot.title = element_text(size = 20, face = "bold", 
                                                          hjust = 0.5))
  )
rm(p1, p2, p3, p4, p5, p6, p7, p8, p9)

# home dbp

p1 <- scatter_plot(eda_home_df, "mean_ovr0", "dbp")
p2 <- scatter_plot(eda_home_df, "mean_day0", "dbp")
p3 <- scatter_plot(eda_home_df, "mean_night0", "dbp")
p4 <- scatter_plot(eda_home_df, "max_ovr0", "dbp")
p5 <- scatter_plot(eda_home_df, "max_day0", "dbp")
p6 <- scatter_plot(eda_home_df, "max_night0", "dbp")
p7 <- scatter_plot(eda_home_df, "min_ovr0", "dbp")
p8 <- scatter_plot(eda_home_df, "min_day0", "dbp")
p9 <- scatter_plot(eda_home_df, "min_night0", "dbp")

(p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9) +
  plot_annotation(title = "Home DBP vs. Day 0 Temperature Metrics",
                  theme = theme(plot.title = element_text(size = 20, face = "bold", 
                                                          hjust = 0.5))
  )
rm(p1, p2, p3, p4, p5, p6, p7, p8, p9)
