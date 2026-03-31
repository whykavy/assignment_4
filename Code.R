library(tidyverse)
library(corrplot)
library(GGally)
library(gridExtra)

theme_set(theme_bw())

data <- read_csv("Air Quality Index Delhi.csv")

# descriptive stats
summary(data)
sapply(data, sd, na.rm = TRUE)

stats_table <- data %>%
  summarise(across(everything(),
                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE),
                        median = ~median(.x, na.rm = TRUE), min = ~min(.x, na.rm = TRUE),
                        max = ~max(.x, na.rm = TRUE)), .names = "{.col}__{.fn}")) %>%
  pivot_longer(everything(), names_to = c("variable", "statistic"), names_sep = "__") %>%
  pivot_wider(names_from = statistic, values_from = value)

print(stats_table)

data_long <- data %>% pivot_longer(everything(), names_to = "variable", values_to = "value")

var_labels <- c(pm25 = "PM2.5 (µg/m³)", T = "Avg Temperature (°C)",
                TM = "Max Temperature (°C)", H = "Relative Humidity (%)")

# fig 1 - histograms
p_hist <- ggplot(data_long, aes(x = value, fill = variable)) +
  geom_histogram(bins = 30, color = "white", alpha = 0.85) +
  facet_wrap(~variable, scales = "free", labeller = labeller(variable = var_labels)) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Fig 1. Distribution of Each Variable",
       subtitle = "Air Quality Index - Delhi", x = "Value", y = "Count") +
  theme(legend.position = "none")

print(p_hist)

# fig 2 - density
p_density <- ggplot(data_long, aes(x = value, fill = variable, color = variable)) +
  geom_density(alpha = 0.4, linewidth = 0.8) +
  facet_wrap(~variable, scales = "free", labeller = labeller(variable = var_labels)) +
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2") +
  labs(title = "Fig 2. Density Plots of Each Variable",
       subtitle = "Air Quality Index - Delhi", x = "Value", y = "Density") +
  theme(legend.position = "none")

print(p_density)

# fig 3 - boxplots (standardised so all vars fit one axis)
p_box <- data_long %>%
  group_by(variable) %>%
  mutate(value_scaled = scale(value)) %>%
  ggplot(aes(x = variable, y = value_scaled, fill = variable)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 1.5, alpha = 0.8) +
  scale_fill_brewer(palette = "Set2") +
  scale_x_discrete(labels = var_labels) +
  labs(title = "Fig 3. Boxplots (Standardised Values)",
       subtitle = "Air Quality Index - Delhi",
       x = "Variable", y = "Standardised Value (z-score)") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1))

print(p_box)

# fig 4 - scatter: each predictor vs pm25
p_scatter_T <- ggplot(data, aes(x = T, y = pm25)) +
  geom_point(alpha = 0.5, color = "#66C2A5") +
  geom_smooth(method = "lm", se = TRUE, color = "#333333", linewidth = 0.8) +
  labs(x = "Avg Temperature (°C)", y = "PM2.5 (µg/m³)")

p_scatter_TM <- ggplot(data, aes(x = TM, y = pm25)) +
  geom_point(alpha = 0.5, color = "#FC8D62") +
  geom_smooth(method = "lm", se = TRUE, color = "#333333", linewidth = 0.8) +
  labs(x = "Max Temperature (°C)", y = "PM2.5 (µg/m³)")

p_scatter_H <- ggplot(data, aes(x = H, y = pm25)) +
  geom_point(alpha = 0.5, color = "#8DA0CB") +
  geom_smooth(method = "lm", se = TRUE, color = "#333333", linewidth = 0.8) +
  labs(x = "Relative Humidity (%)", y = "PM2.5 (µg/m³)")

grid.arrange(p_scatter_T, p_scatter_TM, p_scatter_H, ncol = 3,
             top = grid::textGrob("Fig 4. PM2.5 vs Predictor Variables (with linear fit)",
                                  gp = grid::gpar(fontface = "bold", fontsize = 13)))

# fig 5 - ggpairs
p_pairs <- ggpairs(data,
                   lower = list(continuous = wrap("smooth", alpha = 0.4, color = "#5A9BD5")),
                   diag  = list(continuous = wrap("densityDiag", fill = "#5A9BD5", alpha = 0.5)),
                   upper = list(continuous = wrap("cor", size = 4.5)),
                   columnLabels = c("PM2.5", "Avg Temp", "Max Temp", "Humidity")) +
  labs(title = "Fig 5. Pairwise Relationships - GGally")

print(p_pairs)

# fig 6 - correlation matrix
cor_matrix <- cor(data, use = "complete.obs")

corrplot(cor_matrix, method = "color", type = "upper", addCoef.col = "black",
         tl.col = "black", tl.cex = 0.95, cl.cex = 0.85, number.cex = 0.85,
         col = colorRampPalette(c("#4575B4", "white", "#D73027"))(200),
         title = "Fig 6. Correlation Matrix", mar = c(0, 0, 1.5, 0))

# rename pm25 to y (required by rmse)
data <- data %>% rename(y = pm25)

mod <- lm(y ~ T + TM + H, data = data)
summary(mod)

rmse <- function(train, test) {
  fit <- lm(y ~ ., data = train)
  train.err <- sqrt(mean((fit$resid)^2))
  test.err  <- sqrt(mean((test$y - predict(fit, test))^2))
  c(train.err, test.err)
}

# shuffle before folding - avoids seasonal bias in the Delhi AQI data
cv.err <- function(data, K) {
  set.seed(42)
  data   <- data[sample(nrow(data)), ]
  n      <- nrow(data)
  groups <- cut(1:n, K, label = FALSE)
  errors <- matrix(NA, nrow = K, ncol = 2)
  colnames(errors) <- c("train.err", "test.err")
  for (k in 1:K) {
    train <- data[groups != k, ]
    test  <- data[groups == k, ]
    errors[k, ] <- rmse(train, test)
  }
  return(errors)
}

# run cv for k=5 and k=10, save for rmd
results5  <- cv.err(data, 5)
results10 <- cv.err(data, 10)

for (res in list(list(5, results5), list(10, results10))) {
  cat(sprintf("\n%d-fold CV\n", res[[1]]))
  print(res[[2]])
  cat(sprintf("mean  train: %.4f  test: %.4f\n", mean(res[[2]][, 1]), mean(res[[2]][, 2])))
  cat(sprintf("sd    train: %.4f  test: %.4f\n", sd(res[[2]][, 1]), sd(res[[2]][, 2])))
}

# add noise predictors
set.seed(42)
data <- data %>% mutate(x4 = rnorm(nrow(data)), x5 = rnorm(nrow(data)), x6 = rnorm(nrow(data)))

predictors <- c("T", "TM", "H", "x4", "x5", "x6")
K <- 5

model_results <- tibble(n_predictors = integer(), mean_train = numeric(),
                        sd_train = numeric(), mean_test = numeric(), sd_test = numeric())

for (p in 1:length(predictors)) {
  data_subset <- data %>% select(all_of(c("y", predictors[1:p])))
  errors <- cv.err(data_subset, K)
  model_results <- model_results %>%
    add_row(n_predictors = p, mean_train = mean(errors[, 1]), sd_train = sd(errors[, 1]),
            mean_test = mean(errors[, 2]), sd_test = sd(errors[, 2]))
}

print(model_results)

# fig 7 - train vs test error by model complexity
results_long <- model_results %>%
  pivot_longer(cols = c(mean_train, mean_test), names_to = "error_type", values_to = "mean_error") %>%
  mutate(sd_error   = if_else(error_type == "mean_train", sd_train, sd_test),
         error_type = recode(error_type, "mean_train" = "Training Error", "mean_test" = "CV Test Error"))

p_cv_complexity <- ggplot(results_long, aes(x = n_predictors, y = mean_error,
                                            color = error_type, fill = error_type)) +
  geom_ribbon(aes(ymin = mean_error - sd_error, ymax = mean_error + sd_error),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3.5, shape = 21, fill = "white", stroke = 2) +
  geom_vline(xintercept = 3.5, linetype = "dashed", color = "grey50", linewidth = 0.8) +
  annotate("text", x = 3.6, y = max(results_long$mean_error) * 0.98,
           label = "Noise predictors start", hjust = 0, size = 3.5, color = "grey40") +
  scale_x_continuous(breaks = 1:6, labels = c("T", "T+TM", "+H", "+x4", "+x5", "+x6")) +
  scale_color_manual(values = c("Training Error" = "#2196F3", "CV Test Error" = "#E53935")) +
  scale_fill_manual(values  = c("Training Error" = "#2196F3", "CV Test Error" = "#E53935")) +
  labs(title = "Fig 7. Training vs CV Test Error by Number of Predictors",
       subtitle = "K=5 fold cross-validation | Ribbon = +/-1 SD across folds",
       x = "Predictors Included (cumulative)", y = "RMSE",
       color = "Error Type", fill = "Error Type") +
  theme(legend.position = "top")

print(p_cv_complexity)