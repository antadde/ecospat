# Native modeling-result fixtures with fixed probabilities; no engines are fitted.
b1.fixture <- function(folder, algorithms = c("RF", "GLM"), pairs = c("6", "2")) {
  ids <- paste0("obs", c(8, 2, 7, 1, 6, 3, 5, 4))
  predictors <- data.frame(a = 1:8, b = 8:1, c = sin(1:8), d = cos(1:8), row.names = ids)
  map <- combn(names(predictors), 2)
  colnames(map) <- as.character(1:6)
  runs <- c("fold_b", "fold_a", "Full")
  keys <- if (length(algorithms) == 1L) pairs else
    unlist(lapply(algorithms, function(a) paste(a, pairs, sep = ".")))
  predictions <- setNames(lapply(keys, function(key)
    matrix(rep(c(.1, .2, .7, .9), 6), 8, 3, dimnames = list(ids, runs))), keys)
  fits <- setNames(lapply(keys, function(key) {
    a <- if (length(algorithms) == 1L) algorithms else sub("\\..*", "", key)
    setNames(lapply(runs, function(run) structure(list(converged = TRUE),
      class = switch(a, GLM = "glm", GAM = "gam", RF = "randomForest", GBM = "gbm"))), runs)
  }), keys)
  list(backend = "native", modeling.id = "partial-ensemble", models = algorithms,
    data = list(response = rep(c(0, 0, 1, 1), 2), predictors = predictors, species = "partial"),
    pairs = map[, pairs, drop = FALSE], which.biva = as.integer(pairs), NbRunEval = 2L,
    calib.lines = cbind(fold_b = rep(c(TRUE, FALSE), each = 4),
      fold_a = rep(c(FALSE, TRUE), each = 4), Full = TRUE),
    mymodels = fits, predictions = predictions, weighting.score = "AUC", wd = folder,
    failures = data.frame(algorithm = character(), pair.id = character(), run = character(),
      stage = character(), reason = character()))
}

b1.failure <- function(m, algorithm, pair, run, stage = "fitting") {
  key <- if (length(m$models) == 1L) pair else paste(algorithm, pair, sep = ".")
  m$failures[nrow(m$failures) + 1L, ] <- list(algorithm, pair, run, stage, "controlled failure")
  if (stage != "prediction") m$mymodels[[key]][run] <- list(NULL)
  m$predictions[[key]][, run] <- NA_real_
  m
}

