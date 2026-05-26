# Projekt MMED 26L
# Analiza eksploracyjna i modelowanie regresyjne danych turbiny gazowej z roku 2015
# Dane wejsciowe: gt_2015.csv

set.seed(123)
options(repos = c(CRAN = "https://cloud.r-project.org"))

# -------------------------------------------------------------------------
# 0. Pakiety i ustawienia
# -------------------------------------------------------------------------

# Celowo uzywam niewielu bibliotek:
# - ggplot2: wykresy,
# - rpart: drzewo regresyjne.
# Pozostale operacje sa wykonane funkcjami bazowymi R.
required_packages <- c("ggplot2", "rpart")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Brakuje pakietu ggplot2. Zainstaluj go poleceniem install.packages('ggplot2').")
}

if (!requireNamespace("rpart", quietly = TRUE)) {
  stop("Brakuje pakietu rpart. Zainstaluj go poleceniem install.packages('rpart').")
}

ggplot2::theme_set(ggplot2::theme_minimal(base_size = 12))

data_path <- "gt_2015.csv"
output_dir <- "wyniki"
figures_dir <- file.path(output_dir, "wykresy")
tables_dir <- file.path(output_dir, "tabele")

dir.create(output_dir, showWarnings = FALSE)
dir.create(figures_dir, showWarnings = FALSE)
dir.create(tables_dir, showWarnings = FALSE)

save_table <- function(x, file_name) {
  utils::write.csv(x, file.path(tables_dir, file_name), row.names = FALSE)
}

save_plot <- function(plot_object, file_name, width = 9, height = 6) {
  ggplot2::ggsave(
    filename = file.path(figures_dir, file_name),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 300
  )
}

rmse <- function(observed, predicted) {
  sqrt(mean((observed - predicted)^2))
}

mae <- function(observed, predicted) {
  mean(abs(observed - predicted))
}

r2_score <- function(observed, predicted) {
  cor(observed, predicted)^2
}

metric_row <- function(model_name, observed, predicted) {
  data.frame(
    model = model_name,
    RMSE = rmse(observed, predicted),
    MAE = mae(observed, predicted),
    R2 = r2_score(observed, predicted),
    mean_error = mean(observed - predicted),
    stringsAsFactors = FALSE
  )
}

# Prosta implementacja regresji k-NN, aby nie uzywac dodatkowych bibliotek.
knn_regression_predict <- function(train_x, train_y, test_x, k) {
  predictions <- numeric(nrow(test_x))

  for (i in seq_len(nrow(test_x))) {
    distances <- rowSums((t(t(train_x) - as.numeric(test_x[i, ])))^2)
    nearest <- order(distances)[seq_len(k)]
    predictions[i] <- mean(train_y[nearest])
  }

  predictions
}

scale_using_train <- function(train_x, test_x) {
  train_means <- colMeans(train_x)
  train_sds <- apply(train_x, 2, stats::sd)
  train_sds[train_sds == 0] <- 1

  list(
    train = scale(train_x, center = train_means, scale = train_sds),
    test = scale(test_x, center = train_means, scale = train_sds)
  )
}

blocked_folds <- function(n, k = 5) {
  cut(seq_len(n), breaks = k, labels = FALSE)
}

# -------------------------------------------------------------------------
# 1. Wczytanie danych
# -------------------------------------------------------------------------

gt_raw <- utils::read.csv(data_path, stringsAsFactors = FALSE, check.names = FALSE)

expected_columns <- c("AT", "AP", "AH", "AFDP", "GTEP", "TIT", "TAT", "TEY", "CDP", "CO", "NOX")
missing_expected_columns <- setdiff(expected_columns, names(gt_raw))

if (length(missing_expected_columns) > 0) {
  stop(
    "Brakuje wymaganych kolumn w pliku danych: ",
    paste(missing_expected_columns, collapse = ", ")
  )
}

gt <- gt_raw
gt$observation_id <- seq_len(nrow(gt))
gt$pseudo_datetime <- as.POSIXct("2015-01-01 00:00:00", tz = "UTC") +
  (gt$observation_id - 1) * 3600

numeric_vars <- expected_columns

data_dictionary <- data.frame(
  variable = c("AT", "AP", "AH", "AFDP", "GTEP", "TIT", "TAT", "TEY", "CDP", "CO", "NOX"),
  description = c(
    "Ambient temperature - temperatura otoczenia",
    "Ambient pressure - cisnienie otoczenia",
    "Ambient humidity - wilgotnosc otoczenia",
    "Air filter difference pressure - roznica cisnien filtra powietrza",
    "Gas turbine exhaust pressure - cisnienie spalin turbiny gazowej",
    "Turbine inlet temperature - temperatura na wlocie turbiny",
    "Turbine after temperature - temperatura za turbina",
    "Turbine energy yield - produkcja energii turbiny",
    "Compressor discharge pressure - cisnienie za sprezarka",
    "Carbon monoxide - tlenek wegla",
    "Nitrogen oxides - tlenki azotu"
  ),
  unit = c("C", "mbar", "%", "mbar", "mbar", "C", "C", "MWH", "mbar", "mg/m3", "mg/m3"),
  role_in_project = c(
    rep("predyktor", 7),
    "zmienna celu w regresji",
    "predyktor",
    "predyktor / zmienna interpretacyjna emisji",
    "predyktor / zmienna interpretacyjna emisji"
  ),
  stringsAsFactors = FALSE
)

save_table(data_dictionary, "slownik_zmiennych.csv")

# -------------------------------------------------------------------------
# 2. Data Understanding - podstawowa charakterystyka
# -------------------------------------------------------------------------

basic_info <- data.frame(
  liczba_obserwacji = nrow(gt),
  liczba_zmiennych_w_pliku = ncol(gt_raw),
  liczba_zmiennych_modelowych = length(numeric_vars),
  liczba_duplikatow = sum(duplicated(gt_raw))
)

save_table(basic_info, "podstawowe_informacje.csv")

missing_values <- data.frame(
  variable = numeric_vars,
  missing_count = sapply(gt[numeric_vars], function(x) sum(is.na(x))),
  stringsAsFactors = FALSE
)
missing_values$missing_percent <- missing_values$missing_count / nrow(gt) * 100
save_table(missing_values, "braki_danych.csv")

variable_statistics <- data.frame(
  variable = numeric_vars,
  min = sapply(gt[numeric_vars], min, na.rm = TRUE),
  q1 = sapply(gt[numeric_vars], stats::quantile, probs = 0.25, na.rm = TRUE),
  median = sapply(gt[numeric_vars], stats::median, na.rm = TRUE),
  mean = sapply(gt[numeric_vars], mean, na.rm = TRUE),
  q3 = sapply(gt[numeric_vars], stats::quantile, probs = 0.75, na.rm = TRUE),
  max = sapply(gt[numeric_vars], max, na.rm = TRUE),
  sd = sapply(gt[numeric_vars], stats::sd, na.rm = TRUE),
  row.names = NULL
)

save_table(variable_statistics, "statystyki_opisowe.csv")

outlier_count_iqr <- function(x) {
  q1 <- stats::quantile(x, 0.25, na.rm = TRUE)
  q3 <- stats::quantile(x, 0.75, na.rm = TRUE)
  iqr_value <- stats::IQR(x, na.rm = TRUE)
  lower <- q1 - 1.5 * iqr_value
  upper <- q3 + 1.5 * iqr_value
  sum(x < lower | x > upper, na.rm = TRUE)
}

outlier_summary <- data.frame(
  variable = numeric_vars,
  outlier_count = sapply(gt[numeric_vars], outlier_count_iqr),
  stringsAsFactors = FALSE
)
outlier_summary$outlier_percent <- outlier_summary$outlier_count / nrow(gt) * 100
save_table(outlier_summary, "obserwacje_odstajace_iqr.csv")

# -------------------------------------------------------------------------
# 3. EDA - wizualizacje
# -------------------------------------------------------------------------

gt_long <- utils::stack(gt[numeric_vars])
names(gt_long) <- c("value", "variable")

distribution_plot <- ggplot2::ggplot(gt_long, ggplot2::aes(x = value)) +
  ggplot2::geom_histogram(bins = 35, fill = "#2C7FB8", color = "white") +
  ggplot2::facet_wrap(~ variable, scales = "free", ncol = 3) +
  ggplot2::labs(
    title = "Rozklady zmiennych numerycznych",
    x = "Wartosc",
    y = "Liczba obserwacji"
  )

save_plot(distribution_plot, "01_rozklady_zmiennych.png", width = 12, height = 10)

boxplot_plot <- ggplot2::ggplot(gt_long, ggplot2::aes(x = variable, y = value)) +
  ggplot2::geom_boxplot(fill = "#7FCDBB", color = "#253494", outlier.alpha = 0.35) +
  ggplot2::facet_wrap(~ variable, scales = "free", ncol = 3) +
  ggplot2::labs(
    title = "Boxploty zmiennych numerycznych",
    x = NULL,
    y = "Wartosc"
  ) +
  ggplot2::theme(axis.text.x = ggplot2::element_blank())

save_plot(boxplot_plot, "02_boxploty_zmiennych.png", width = 12, height = 10)

correlation_matrix <- stats::cor(gt[numeric_vars], use = "pairwise.complete.obs")
correlation_table <- data.frame(variable = rownames(correlation_matrix), correlation_matrix, row.names = NULL)
save_table(correlation_table, "macierz_korelacji.csv")

correlation_plot_data <- as.data.frame(as.table(correlation_matrix))
names(correlation_plot_data) <- c("var_x", "var_y", "correlation")

correlation_plot <- ggplot2::ggplot(
  correlation_plot_data,
  ggplot2::aes(x = var_x, y = var_y, fill = correlation)
) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::geom_text(ggplot2::aes(label = round(correlation, 2)), size = 3) +
  ggplot2::scale_fill_gradient2(low = "#D73027", mid = "white", high = "#1A9850", midpoint = 0) +
  ggplot2::labs(
    title = "Macierz korelacji",
    x = NULL,
    y = NULL,
    fill = "Korelacja"
  ) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

save_plot(correlation_plot, "03_macierz_korelacji.png", width = 8, height = 7)

selected_predictors <- c("AT", "AP", "AH", "AFDP", "GTEP", "TIT", "TAT", "CDP", "CO", "NOX")

scatter_tey_data <- do.call(
  rbind,
  lapply(selected_predictors, function(v) {
    data.frame(
      TEY = gt$TEY,
      variable = v,
      value = gt[[v]],
      stringsAsFactors = FALSE
    )
  })
)

scatter_tey_plot <- ggplot2::ggplot(scatter_tey_data, ggplot2::aes(x = value, y = TEY)) +
  ggplot2::geom_point(alpha = 0.35, color = "#225EA8", size = 0.8) +
  ggplot2::geom_smooth(method = "loess", se = FALSE, color = "#D95F0E", linewidth = 0.8) +
  ggplot2::facet_wrap(~ variable, scales = "free_x", ncol = 3) +
  ggplot2::labs(
    title = "Zaleznosc TEY od pozostalych zmiennych",
    x = "Wartosc predyktora",
    y = "TEY [MWH]"
  )

save_plot(scatter_tey_plot, "04_tey_vs_predyktory.png", width = 12, height = 10)

time_vars <- c("TEY", "AT", "GTEP", "TIT", "TAT", "CDP", "CO", "NOX")
time_plot_data <- do.call(
  rbind,
  lapply(time_vars, function(v) {
    data.frame(
      observation_id = gt$observation_id,
      variable = v,
      value_scaled = as.numeric(scale(gt[[v]])),
      stringsAsFactors = FALSE
    )
  })
)

time_plot <- ggplot2::ggplot(
  time_plot_data,
  ggplot2::aes(x = observation_id, y = value_scaled, color = variable)
) +
  ggplot2::geom_line(linewidth = 0.35, alpha = 0.85) +
  ggplot2::labs(
    title = "Przebieg wybranych zmiennych w kolejnosci chronologicznej",
    subtitle = "Wartosci zostaly zestandaryzowane, aby porownac ksztalt zmian",
    x = "Numer obserwacji",
    y = "Wartosc standaryzowana",
    color = "Zmienna"
  )

save_plot(time_plot, "05_przebieg_chronologiczny.png", width = 12, height = 6)

emission_plot <- ggplot2::ggplot(gt, ggplot2::aes(x = NOX, y = CO, color = TEY)) +
  ggplot2::geom_point(alpha = 0.55, size = 1) +
  ggplot2::scale_color_gradient(low = "#2C7FB8", high = "#D95F0E") +
  ggplot2::labs(
    title = "Relacja emisji CO i NOX z poziomem produkcji energii",
    x = "NOX [mg/m3]",
    y = "CO [mg/m3]",
    color = "TEY [MWH]"
  )

save_plot(emission_plot, "06_emisje_co_nox_tey.png", width = 9, height = 6)

# -------------------------------------------------------------------------
# 4. Data Preparation - podzial chronologiczny
# -------------------------------------------------------------------------

model_data <- gt[numeric_vars]
model_data <- model_data[stats::complete.cases(model_data), ]

train_size <- floor(0.8 * nrow(model_data))
train_data <- model_data[seq_len(train_size), ]
test_data <- model_data[(train_size + 1):nrow(model_data), ]

split_info <- data.frame(
  zbior = c("treningowy", "testowy"),
  liczba_obserwacji = c(nrow(train_data), nrow(test_data)),
  udzial_procent = c(nrow(train_data), nrow(test_data)) / nrow(model_data) * 100,
  stringsAsFactors = FALSE
)

save_table(split_info, "podzial_trening_test.csv")

predictor_names <- setdiff(numeric_vars, "TEY")

# -------------------------------------------------------------------------
# 5. Regresja - przewidywanie TEY
# -------------------------------------------------------------------------

# 5.1 Regresja liniowa
lm_model <- stats::lm(TEY ~ ., data = train_data)
lm_predictions <- stats::predict(lm_model, newdata = test_data)

# 5.2 Drzewo regresyjne
# Parametr cp dobieram prosta walidacja blokowa na zbiorze treningowym.
fold_ids <- blocked_folds(nrow(train_data), k = 5)
cp_grid <- c(0.0001, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02)

tree_cv_results <- data.frame(cp = cp_grid, RMSE = NA_real_)

for (i in seq_along(cp_grid)) {
  cp <- cp_grid[i]
  fold_rmse <- numeric(max(fold_ids))

  for (fold in seq_len(max(fold_ids))) {
    fold_train <- train_data[fold_ids != fold, ]
    fold_valid <- train_data[fold_ids == fold, ]
    model <- rpart::rpart(
      TEY ~ .,
      data = fold_train,
      method = "anova",
      control = rpart::rpart.control(cp = cp, minsplit = 20)
    )
    pred <- stats::predict(model, newdata = fold_valid)
    fold_rmse[fold] <- rmse(fold_valid$TEY, pred)
  }

  tree_cv_results$RMSE[i] <- mean(fold_rmse)
}

best_cp <- tree_cv_results$cp[which.min(tree_cv_results$RMSE)]

tree_model <- rpart::rpart(
  TEY ~ .,
  data = train_data,
  method = "anova",
  control = rpart::rpart.control(cp = best_cp, minsplit = 20)
)
tree_predictions <- stats::predict(tree_model, newdata = test_data)

save_table(tree_cv_results, "regresja_drzewo_walidacja_cp.csv")

# 5.3 k-NN regresja
# k-NN wymaga skalowania, dlatego srednie i odchylenia licze tylko na zbiorze treningowym.
train_x <- as.matrix(train_data[predictor_names])
test_x <- as.matrix(test_data[predictor_names])
train_y <- train_data$TEY

scaled_all <- scale_using_train(train_x, test_x)
train_x_scaled <- scaled_all$train
test_x_scaled <- scaled_all$test

k_grid <- c(3, 5, 7, 9, 11, 15, 21, 31)
knn_cv_results <- data.frame(k = k_grid, RMSE = NA_real_)

for (i in seq_along(k_grid)) {
  k <- k_grid[i]
  fold_rmse <- numeric(max(fold_ids))

  for (fold in seq_len(max(fold_ids))) {
    fold_train <- train_data[fold_ids != fold, ]
    fold_valid <- train_data[fold_ids == fold, ]

    fold_train_x <- as.matrix(fold_train[predictor_names])
    fold_valid_x <- as.matrix(fold_valid[predictor_names])
    fold_scaled <- scale_using_train(fold_train_x, fold_valid_x)

    pred <- knn_regression_predict(
      train_x = fold_scaled$train,
      train_y = fold_train$TEY,
      test_x = fold_scaled$test,
      k = k
    )

    fold_rmse[fold] <- rmse(fold_valid$TEY, pred)
  }

  knn_cv_results$RMSE[i] <- mean(fold_rmse)
}

best_k <- knn_cv_results$k[which.min(knn_cv_results$RMSE)]
knn_predictions <- knn_regression_predict(train_x_scaled, train_y, test_x_scaled, best_k)

save_table(knn_cv_results, "regresja_knn_walidacja_k.csv")

# 5.4 Porownanie modeli na zbiorze testowym
regression_predictions <- rbind(
  data.frame(model = "regresja_liniowa", observed = test_data$TEY, predicted = lm_predictions),
  data.frame(model = "drzewo_regresyjne", observed = test_data$TEY, predicted = tree_predictions),
  data.frame(model = "knn_regresja", observed = test_data$TEY, predicted = knn_predictions)
)

regression_predictions$residual <- regression_predictions$observed - regression_predictions$predicted
regression_predictions$absolute_error <- abs(regression_predictions$residual)
regression_predictions$squared_error <- regression_predictions$residual^2

regression_metrics <- rbind(
  metric_row("regresja_liniowa", test_data$TEY, lm_predictions),
  metric_row("drzewo_regresyjne", test_data$TEY, tree_predictions),
  metric_row("knn_regresja", test_data$TEY, knn_predictions)
)
regression_metrics <- regression_metrics[order(regression_metrics$RMSE), ]

save_table(regression_metrics, "regresja_metryki_test.csv")
save_table(regression_predictions, "regresja_predykcje_test.csv")

best_regression_model_name <- regression_metrics$model[1]

regression_observed_predicted_plot <- ggplot2::ggplot(
  regression_predictions,
  ggplot2::aes(x = observed, y = predicted, color = model)
) +
  ggplot2::geom_point(alpha = 0.45, size = 1) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +
  ggplot2::facet_wrap(~ model) +
  ggplot2::labs(
    title = "Regresja: wartosci rzeczywiste i przewidywane TEY",
    x = "TEY rzeczywiste [MWH]",
    y = "TEY przewidywane [MWH]",
    color = "Model"
  )

save_plot(regression_observed_predicted_plot, "07_regresja_rzeczywiste_vs_predykcja.png", width = 12, height = 5)

regression_residual_plot <- ggplot2::ggplot(
  regression_predictions,
  ggplot2::aes(x = predicted, y = residual, color = model)
) +
  ggplot2::geom_point(alpha = 0.45, size = 1) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  ggplot2::facet_wrap(~ model, scales = "free_x") +
  ggplot2::labs(
    title = "Regresja: wykres reszt",
    x = "TEY przewidywane [MWH]",
    y = "Reszta"
  )

save_plot(regression_residual_plot, "08_regresja_reszty.png", width = 12, height = 5)

# 5.5 Interpretacja zmiennych
lm_coefficients <- data.frame(
  variable = names(stats::coef(lm_model)),
  estimate = as.numeric(stats::coef(lm_model)),
  row.names = NULL
)
save_table(lm_coefficients, "regresja_liniowa_wspolczynniki.csv")

tree_importance <- tree_model$variable.importance
tree_importance_table <- data.frame(
  variable = names(tree_importance),
  importance = as.numeric(tree_importance),
  row.names = NULL
)
tree_importance_table <- tree_importance_table[order(-tree_importance_table$importance), ]
save_table(tree_importance_table, "regresja_drzewo_waznosc_zmiennych.csv")

importance_plot <- ggplot2::ggplot(
  tree_importance_table,
  ggplot2::aes(x = stats::reorder(variable, importance), y = importance)
) +
  ggplot2::geom_col(fill = "#41AB5D") +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Waznosc zmiennych w drzewie regresyjnym",
    x = "Zmienna",
    y = "Waznosc"
  )

save_plot(importance_plot, "09_regresja_drzewo_waznosc_zmiennych.png", width = 8, height = 6)

png(file.path(figures_dir, "10_drzewo_regresyjne.png"), width = 2200, height = 1400, res = 220)
plot(tree_model, uniform = TRUE, margin = 0.08)
text(tree_model, use.n = TRUE, cex = 0.65)
title("Drzewo regresyjne dla TEY")
dev.off()

# 5.6 Diagnostyka regresji liniowej
linear_diagnostics <- data.frame(
  fitted = stats::fitted(lm_model),
  residual = stats::resid(lm_model),
  standardized_residual = stats::rstandard(lm_model)
)

lm_residual_plot <- ggplot2::ggplot(linear_diagnostics, ggplot2::aes(x = fitted, y = residual)) +
  ggplot2::geom_point(alpha = 0.45, size = 1, color = "#225EA8") +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::labs(
    title = "Regresja liniowa: reszty wzgledem wartosci dopasowanych",
    x = "Wartosci dopasowane",
    y = "Reszty"
  )

save_plot(lm_residual_plot, "11_regresja_liniowa_reszty.png", width = 8, height = 5)

png(file.path(figures_dir, "12_regresja_liniowa_qqplot.png"), width = 1800, height = 1400, res = 250)
qqnorm(stats::resid(lm_model), main = "Regresja liniowa: QQ-plot reszt")
qqline(stats::resid(lm_model), col = "red", lwd = 2)
dev.off()

# -------------------------------------------------------------------------
# 6. Zbiorcze podsumowanie wynikow do raportu
# -------------------------------------------------------------------------

summary_lines <- c(
  "PODSUMOWANIE ANALIZY - GT 2015",
  "",
  paste("Liczba obserwacji:", nrow(gt)),
  paste("Liczba zmiennych w pliku:", ncol(gt_raw)),
  paste("Liczba brakow danych:", sum(is.na(gt_raw))),
  paste("Liczba duplikatow:", sum(duplicated(gt_raw))),
  "",
  "Zmienna celu:",
  "TEY - Turbine Energy Yield [MWH]",
  "",
  "Modele regresyjne:",
  "- regresja liniowa",
  "- drzewo regresyjne rpart",
  paste("- k-NN regresja, wybrane k =", best_k),
  "",
  paste("Najlepszy model wedlug RMSE na zbiorze testowym:", best_regression_model_name),
  paste("Najlepsze cp dla drzewa:", best_cp),
  "",
  "Metryki regresji:",
  paste(capture.output(print(regression_metrics)), collapse = "\n"),
  "",
  "Najwazniejsze pliki wynikowe:",
  "- wyniki/tabele/statystyki_opisowe.csv",
  "- wyniki/tabele/regresja_metryki_test.csv",
  "- wyniki/tabele/regresja_predykcje_test.csv",
  "- wyniki/tabele/regresja_liniowa_wspolczynniki.csv",
  "- wyniki/tabele/regresja_drzewo_waznosc_zmiennych.csv",
  "- wyniki/wykresy/"
)

writeLines(summary_lines, file.path(output_dir, "podsumowanie.txt"))

cat("Analiza zakonczona.\n")
cat("Wyniki zapisano w katalogu:", normalizePath(output_dir), "\n")
cat("Najlepszy model regresyjny:", best_regression_model_name, "\n")
cat("Wybrane k dla k-NN:", best_k, "\n")
cat("Wybrane cp dla drzewa:", best_cp, "\n")

