# Forecasting methods for the Production Planning application

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

fc_metrics <- function(actual, fitted) {
  keep <- is.finite(actual) & is.finite(fitted)
  if (!any(keep)) {
    return(data.frame(Measure = c("MAD", "MSE", "MAPE (%)"), Value = NA_real_))
  }
  error <- fitted[keep] - actual[keep]
  mape_keep <- actual[keep] != 0
  mape <- if (any(mape_keep)) mean(abs(error[mape_keep] / actual[keep][mape_keep])) * 100 else NA_real_
  data.frame(
    Measure = c("MAD", "MSE", "MAPE (%)"),
    Value = c(mean(abs(error)), mean(error^2), mape),
    check.names = FALSE
  )
}

fc_regression_start <- function(y) {
  k <- min(length(y), max(4L, min(2L * floor(length(y) / 3), 12L)))
  if (k < 3L) k <- length(y)
  start_data <- data.frame(value = y[seq_len(k)], time = seq_len(k))
  fit <- stats::lm(value ~ time, data = start_data)
  slope <- unname(stats::coef(fit)[2])
  intercept <- unname(stats::coef(fit)[1])
  list(level = intercept + slope, trend = slope)
}

fc_initial_state <- function(y, init_method, initial_level, initial_trend) {
  if (identical(init_method, "Manual")) {
    return(list(level = as.numeric(initial_level), trend = as.numeric(initial_trend)))
  }
  fc_regression_start(y)
}

fc_ses <- function(y, alpha, level0, h) {
  n <- length(y)
  fitted <- rep(NA_real_, n)
  level <- level0
  for (i in seq_len(n)) {
    fitted[i] <- level
    level <- alpha * y[i] + (1 - alpha) * level
  }
  list(fitted = fitted, forecast = rep(level, h), parameters = c(alpha = alpha, initial_level = level0))
}

fc_holt <- function(y, alpha, beta, level0, trend0, h) {
  n <- length(y)
  fitted <- rep(NA_real_, n)
  level <- level0
  trend <- trend0
  for (i in seq_len(n)) {
    fitted[i] <- level + trend
    new_level <- alpha * y[i] + (1 - alpha) * (level + trend)
    new_trend <- beta * (new_level - level) + (1 - beta) * trend
    level <- new_level
    trend <- new_trend
  }
  list(fitted = fitted, forecast = level + seq_len(h) * trend,
       parameters = c(alpha = alpha, beta = beta, final_level = level, final_trend = trend))
}

fc_wma_forecast <- function(y, n_periods, h, weight_type = "Linear") {
  n <- length(y)
  fitted <- rep(NA_real_, n)
  weights <- if (weight_type == "Exponential") 2 ^ (seq_len(n_periods) - 1) else seq_len(n_periods)
  weights <- weights / sum(weights)
  for (i in seq.int(n_periods + 1L, n)) {
    fitted[i] <- sum(y[(i - n_periods):(i - 1L)] * weights)
  }
  future <- numeric(h)
  history <- y
  for (j in seq_len(h)) {
    next_value <- sum(tail(history, n_periods) * weights)
    future[j] <- next_value
    history <- c(history, next_value)
  }
  list(fitted = fitted, forecast = future,
       parameters = c(N = n_periods),
       weights = data.frame(Lag = seq_len(n_periods), Weight = rev(weights)))
}

fc_moving_average_search <- function(y, n_max, criterion = "MAD", weight_type = "Linear") {
  common_start <- n_max + 1L
  rows <- lapply(2:n_max, function(n_periods) {
    fit <- fc_wma_forecast(y, n_periods, 1L, weight_type)
    metrics <- fc_metrics(y[common_start:length(y)], fit$fitted[common_start:length(y)])
    values <- stats::setNames(metrics$Value, metrics$Measure)
    data.frame(N = n_periods, MAD = values["MAD"], MSE = values["MSE"], MAPE = values["MAPE (%)"])
  })
  result <- do.call(rbind, rows)
  best_n <- result$N[which.min(result[[criterion]])]
  list(table = result, best_n = best_n, evaluation_start = common_start)
}

fc_seasonal_indices <- function(y, period, type = "Multiplicative") {
  phase <- (seq_along(y) - 1L) %% period + 1L
  overall <- mean(y)
  seasonal_means <- vapply(seq_len(period), function(i) mean(y[phase == i]), numeric(1))
  if (type == "Additive") {
    indices <- seasonal_means - overall
    indices <- indices - mean(indices)
  } else {
    if (any(y <= 0) || overall <= 0) stop("Multiplicative seasonal methods require strictly positive observations.")
    indices <- seasonal_means / overall
    indices <- indices / mean(indices)
  }
  indices
}

fc_seasonal_factors <- function(y, period, next_average) {
  if (length(y) < 2L * period) stop("At least two complete seasons are required.")
  indices <- fc_seasonal_indices(y, period, "Multiplicative")
  phase <- (seq_along(y) - 1L) %% period + 1L
  fitted <- mean(y) * indices[phase]
  h <- period
  future_phase <- (length(y) + seq_len(h) - 1L) %% period + 1L
  future <- next_average * indices[future_phase]
  list(fitted = fitted, forecast = future,
       parameters = c(period = period, expected_average = next_average),
       seasonal = data.frame(Season = seq_len(period), Seasonal_Factor = indices))
}

fc_centered_moving_average <- function(y, period) {
  n <- length(y)
  out <- rep(NA_real_, n)
  if (period %% 2L == 1L) {
    k <- (period - 1L) / 2L
    if (n > 2L * k) {
      for (i in seq.int(k + 1L, n - k)) out[i] <- mean(y[(i - k):(i + k)])
    }
  } else {
    k <- period / 2L
    if (n >= period + 1L) {
      for (i in seq.int(k + 1L, n - k)) {
        first <- mean(y[(i - k):(i + k - 1L)])
        second <- mean(y[(i - k + 1L):(i + k)])
        out[i] <- (first + second) / 2
      }
    }
  }
  out
}

fc_decomposition <- function(y, period, type, h) {
  if (length(y) < 2L * period + 1L) stop("Seasonal decomposition needs at least two seasons plus one observation.")
  if (type == "Multiplicative" && any(y <= 0)) stop("Multiplicative decomposition requires strictly positive observations.")
  cma <- fc_centered_moving_average(y, period)
  valid <- is.finite(cma) & cma != 0
  phase <- (seq_along(y) - 1L) %% period + 1L
  if (type == "Multiplicative") {
    ratios <- y[valid] / cma[valid]
    raw <- vapply(seq_len(period), function(i) mean(ratios[phase[valid] == i], na.rm = TRUE), numeric(1))
    seasonal <- raw / mean(raw)
    deseasonalized <- y / seasonal[phase]
  } else {
    differences <- y[valid] - cma[valid]
    raw <- vapply(seq_len(period), function(i) mean(differences[phase[valid] == i], na.rm = TRUE), numeric(1))
    seasonal <- raw - mean(raw)
    deseasonalized <- y - seasonal[phase]
  }
  trend_data <- data.frame(value = deseasonalized, time = seq_along(y))
  trend_fit <- stats::lm(value ~ time, data = trend_data)
  trend <- as.numeric(stats::fitted(trend_fit))
  fitted <- if (type == "Multiplicative") trend * seasonal[phase] else trend + seasonal[phase]
  future_t <- length(y) + seq_len(h)
  future_phase <- (future_t - 1L) %% period + 1L
  future_trend <- as.numeric(stats::predict(trend_fit, newdata = data.frame(time = future_t)))
  future <- if (type == "Multiplicative") future_trend * seasonal[future_phase] else future_trend + seasonal[future_phase]
  list(fitted = fitted, forecast = as.numeric(future),
       parameters = c(period = period),
       seasonal = data.frame(Season = seq_len(period), Seasonal_Index = seasonal),
       trend = trend)
}

fc_winters_run <- function(y, period, type, alpha, beta, gamma, level0, trend0, h) {
  n <- length(y)
  if (n < 2L * period + 1L) stop("Winters' method needs at least two complete seasons plus one observation.")
  if (type == "Multiplicative" && any(y <= 0)) stop("Multiplicative Winters' method requires strictly positive observations.")
  if (type == "Multiplicative") {
    seasonal <- y[seq_len(period)] / mean(y[seq_len(period)])
  } else {
    seasonal <- y[seq_len(period)] - mean(y[seq_len(period)])
  }
  seasonal_state <- rep(NA_real_, n)
  seasonal_state[seq_len(period)] <- seasonal
  fitted <- rep(NA_real_, n)
  level <- level0
  trend <- trend0
  for (i in seq.int(period + 1L, n)) {
    previous_season <- seasonal_state[i - period]
    if (type == "Multiplicative") {
      fitted[i] <- (level + trend) * previous_season
      new_level <- alpha * (y[i] / previous_season) + (1 - alpha) * (level + trend)
      new_season <- gamma * (y[i] / new_level) + (1 - gamma) * previous_season
    } else {
      fitted[i] <- level + trend + previous_season
      new_level <- alpha * (y[i] - previous_season) + (1 - alpha) * (level + trend)
      new_season <- gamma * (y[i] - new_level) + (1 - gamma) * previous_season
    }
    new_trend <- beta * (new_level - level) + (1 - beta) * trend
    level <- new_level
    trend <- new_trend
    seasonal_state[i] <- new_season
  }
  future <- numeric(h)
  for (j in seq_len(h)) {
    phase_index <- n - period + ((j - 1L) %% period) + 1L
    seasonal_value <- seasonal_state[phase_index]
    if (type == "Multiplicative") future[j] <- (level + j * trend) * seasonal_value
    else future[j] <- level + j * trend + seasonal_value
  }
  list(fitted = fitted, forecast = future,
       parameters = c(alpha = alpha, beta = beta, gamma = gamma, final_level = level, final_trend = trend),
       seasonal = data.frame(Season = seq_len(period), Seasonal_Factor = seasonal_state[(n - period + 1L):n]))
}

fc_aicc <- function(fit, n) {
  k <- length(fit$coef) + 1L
  if (!is.finite(stats::AIC(fit)) || n - k - 1L <= 0L) return(Inf)
  stats::AIC(fit) + (2 * k * (k + 1)) / (n - k - 1)
}

fc_fit_arima <- function(y, p, d, q, h) {
  fit <- stats::arima(y, order = c(p, d, q), include.mean = (d == 0L), method = "ML")
  prediction <- stats::predict(fit, n.ahead = h)
  residuals <- as.numeric(stats::residuals(fit))
  fitted <- y - residuals
  list(fitted = fitted, forecast = as.numeric(prediction$pred),
       parameters = fit$coef, model = fit, aicc = fc_aicc(fit, length(y)),
       residuals = residuals)
}

fc_search_arima <- function(y, method, max_order, max_difference, h) {
  if (method == "AR") {
    orders <- expand.grid(p = 0:max_order, d = 0, q = 0)
    orders <- orders[orders$p >= 1, , drop = FALSE]
  } else if (method == "MA") {
    orders <- expand.grid(p = 0, d = 0, q = 1:max_order)
  } else if (method == "ARMA") {
    orders <- expand.grid(p = 0:max_order, d = 0, q = 0:max_order)
    orders <- orders[orders$p + orders$q >= 1, , drop = FALSE]
  } else {
    orders <- expand.grid(p = 0:max_order, d = 0:max_difference, q = 0:max_order)
  }
  rows <- vector("list", nrow(orders))
  best <- NULL
  best_score <- Inf
  for (i in seq_len(nrow(orders))) {
    order <- orders[i, ]
    candidate <- tryCatch(fc_fit_arima(y, order$p, order$d, order$q, h), error = function(e) NULL)
    score <- if (is.null(candidate)) Inf else candidate$aicc
    rows[[i]] <- data.frame(p = order$p, d = order$d, q = order$q, AICc = score)
    if (score < best_score) {
      best_score <- score
      best <- candidate
      best$order <- c(p = order$p, d = order$d, q = order$q)
    }
  }
  comparison <- do.call(rbind, rows)
  if (is.null(best)) stop("No ARIMA candidate could be estimated. Try a shorter order or a longer series.")
  list(best = best, comparison = comparison)
}

fc_compute <- function(y, method, mode, horizon, period, criterion, n_value, n_max,
                       weight_type, alpha, beta, gamma, init_method,
                       initial_level, initial_trend, season_type, expected_average,
                       p, d, q, max_order, max_difference) {
  n <- length(y)
  if (horizon < 1L) stop("Forecast horizon must be at least 1.")
  if (method == "Weighted Moving Average") {
    if (mode == "Automatic") {
      if (n_max < 2L || n_max >= n) stop("Largest N must be at least 2 and smaller than the number of observations.")
      search <- fc_moving_average_search(y, n_max, criterion, weight_type)
      fit <- fc_wma_forecast(y, search$best_n, horizon, weight_type)
      metrics_fit <- fit$fitted
      metrics_start <- search$evaluation_start
      return(list(method = method, fitted = metrics_fit, forecast = fit$forecast,
                  parameters = c(N = search$best_n), errors = fc_metrics(y[metrics_start:n], metrics_fit[metrics_start:n]),
                  search = search$table, search_criterion = criterion, weights = fit$weights))
    }
    if (n_value < 1L || n_value >= n) stop("N must be at least 1 and smaller than the number of observations.")
    fit <- fc_wma_forecast(y, n_value, horizon, weight_type)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = c(N = n_value), errors = fc_metrics(y, fit$fitted), weights = fit$weights))
  }
  if (method == "Simple Exponential Smoothing") {
    initial <- fc_initial_state(y, init_method, initial_level, 0)
    if (mode == "Automatic") {
      objective <- function(a) sum((fc_ses(y, a, initial$level, 1L)$fitted[-1L] - y[-1L])^2, na.rm = TRUE)
      alpha <- stats::optimize(objective, interval = c(0.001, 0.999))$minimum
    }
    if (alpha <= 0 || alpha >= 1) stop("Alpha must be between 0 and 1.")
    fit <- fc_ses(y, alpha, initial$level, horizon)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = fit$parameters, errors = fc_metrics(y[-1L], fit$fitted[-1L])))
  }
  if (method == "Holt's Method") {
    initial <- fc_initial_state(y, init_method, initial_level, initial_trend)
    if (mode == "Automatic") {
      objective <- function(par) {
        f <- fc_holt(y, par[1], par[2], initial$level, initial$trend, 1L)$fitted
        sum((f[-1L] - y[-1L])^2, na.rm = TRUE)
      }
      opt <- stats::optim(c(0.3, 0.1), objective, method = "L-BFGS-B", lower = c(0.001, 0.001), upper = c(0.999, 0.999))
      alpha <- opt$par[1]
      beta <- opt$par[2]
    }
    if (alpha <= 0 || alpha >= 1 || beta <= 0 || beta >= 1) stop("Alpha and beta must be between 0 and 1.")
    fit <- fc_holt(y, alpha, beta, initial$level, initial$trend, horizon)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = fit$parameters, errors = fc_metrics(y[-1L], fit$fitted[-1L])))
  }
  if (method == "Seasonal Factors (Quick and Dirty)") {
    if (period < 2L || n < 2L * period) stop("Enter a seasonal period of at least 2. At least two complete seasons are required.")
    fit <- fc_seasonal_factors(y, period, expected_average)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = fit$parameters, errors = fc_metrics(y, fit$fitted), seasonal = fit$seasonal))
  }
  if (method == "Seasonal Decomposition with Moving Averages") {
    fit <- fc_decomposition(y, period, season_type, horizon)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = fit$parameters, errors = fc_metrics(y, fit$fitted), seasonal = fit$seasonal))
  }
  if (method == "Winters' Method") {
    initial <- fc_initial_state(y, init_method, initial_level, initial_trend)
    if (mode == "Automatic") {
      objective <- function(par) {
        z <- tryCatch(fc_winters_run(y, period, season_type, par[1], par[2], par[3], initial$level, initial$trend, 1L), error = function(e) NULL)
        if (is.null(z)) return(.Machine$double.xmax / 100)
        sum((z$fitted - y)^2, na.rm = TRUE)
      }
      opt <- stats::optim(c(0.3, 0.1, 0.1), objective, method = "L-BFGS-B",
                          lower = c(0.001, 0.001, 0.001), upper = c(0.999, 0.999, 0.999))
      alpha <- opt$par[1]
      beta <- opt$par[2]
      gamma <- opt$par[3]
    }
    if (any(c(alpha, beta, gamma) <= 0) || any(c(alpha, beta, gamma) >= 1)) stop("Alpha, beta and gamma must be between 0 and 1.")
    fit <- fc_winters_run(y, period, season_type, alpha, beta, gamma, initial$level, initial$trend, horizon)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = fit$parameters, errors = fc_metrics(y, fit$fitted), seasonal = fit$seasonal))
  }
  if (method %in% c("AR", "MA", "ARMA", "ARIMA")) {
    if (n < 10L) stop("Box-Jenkins models require at least 10 observations.")
    if (mode == "Automatic") {
      search <- fc_search_arima(y, method, max_order, max_difference, horizon)
      fit <- search$best
      return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                  parameters = fit$parameters, errors = fc_metrics(y, fit$fitted),
                  model_order = fit$order, aicc = fit$aicc, search = search$comparison,
                  model = fit$model, residuals = fit$residuals))
    }
    if (method == "AR") { d <- 0L; q <- 0L }
    if (method == "MA") { p <- 0L; d <- 0L }
    if (method == "ARMA") d <- 0L
    if (any(c(p, d, q) < 0) || any(c(p, d, q) > 5)) stop("Enter p, d and q values between 0 and 5.")
    if (method == "AR" && p < 1L) stop("For an AR model, p must be at least 1.")
    if (method == "MA" && q < 1L) stop("For an MA model, q must be at least 1.")
    if (method == "ARMA" && p + q < 1L) stop("For an ARMA model, p and q cannot both be 0.")
    fit <- fc_fit_arima(y, p, d, q, horizon)
    return(list(method = method, fitted = fit$fitted, forecast = fit$forecast,
                parameters = fit$parameters, errors = fc_metrics(y, fit$fitted),
                model_order = c(p = p, d = d, q = q), aicc = fit$aicc,
                model = fit$model, residuals = fit$residuals))
  }
  stop("The selected forecasting method is not available.")
}

forecasting_ui <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      fileInput(ns("file"), "Upload an Excel or CSV file", accept = c(".xlsx", ".csv")),
      selectInput(ns("series"), "Select a series", choices = NULL),
      selectInput(ns("method"), "Forecasting method", choices = c(
        "Weighted Moving Average", "Simple Exponential Smoothing",
        "Seasonal Factors (Quick and Dirty)", "Holt's Method",
        "Seasonal Decomposition with Moving Averages", "Winters' Method",
        "AR", "MA", "ARMA", "ARIMA"
      )),
      radioButtons(ns("mode"), "Parameter selection", choices = c("Manual" = "Manual", "Automatic" = "Automatic"), inline = TRUE),
      uiOutput(ns("parameter_ui")),
      numericInput(ns("horizon"), "Forecast horizon", value = 4, min = 1, step = 1)
    ),
    mainPanel(
      h4(textOutput(ns("result_title"))),
      plotOutput(ns("forecast_plot"), height = "350px"),
      h4("Error measures"),
      tableOutput(ns("error_table")),
      h4("Estimated parameters"),
      tableOutput(ns("parameter_table")),
      conditionalPanel(
        condition = "input.method == 'AR' || input.method == 'MA' || input.method == 'ARMA' || input.method == 'ARIMA'",
        ns = ns,
        fluidRow(
          column(6, h4("ACF"), plotOutput(ns("acf_plot"), height = "250px")),
          column(6, h4("PACF"), plotOutput(ns("pacf_plot"), height = "250px"))
        )
      ),
      h4("Forecasts by future period"),
      tableOutput(ns("forecast_table")),
      h4("Seasonal factors"),
      tableOutput(ns("seasonal_table")),
      h4("Automatic model comparison"),
      tableOutput(ns("search_table"))
    )
  )
}

forecasting_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    uploaded_data <- reactive({
      req(input$file)
      extension <- tolower(tools::file_ext(input$file$name))
      if (extension == "csv") {
        utils::read.csv(input$file$datapath, check.names = FALSE, stringsAsFactors = FALSE)
      } else if (extension == "xlsx") {
        if (!requireNamespace("readxl", quietly = TRUE)) stop("The readxl package is required to read Excel files.")
        as.data.frame(readxl::read_excel(input$file$datapath))
      } else {
        stop("Please upload an .xlsx or .csv file.")
      }
    })

    observeEvent(uploaded_data(), {
      dat <- uploaded_data()
      numeric_columns <- names(dat)[vapply(dat, is.numeric, logical(1))]
      updateSelectInput(session, "series", choices = numeric_columns,
                        selected = if (length(numeric_columns)) numeric_columns[1] else character(0))
    })

    series_data <- reactive({
      req(input$series)
      dat <- uploaded_data()
      validate(need(input$series %in% names(dat), "Select a numeric series."))
      values <- as.numeric(dat[[input$series]])
      validate(need(length(values) >= 8L, "The selected series must contain at least 8 observations."))
      validate(need(all(is.finite(values)), "The selected series contains missing or non-finite values. Please clean the data first."))
      values
    })

    output$parameter_ui <- renderUI({
      method <- input$method
      mode <- input$mode
      controls <- list()
      if (method == "Weighted Moving Average") {
        if (mode == "Manual") controls <- c(controls, list(numericInput(session$ns("n_value"), "Number of past periods (N)", 3, min = 1, step = 1)))
        else controls <- c(controls, list(
          numericInput(session$ns("n_max"), "Largest N to try", 8, min = 2, step = 1),
          selectInput(session$ns("criterion"), "Select best model by", c("MAD", "MSE", "MAPE (%)" = "MAPE"))
        ))
        controls <- c(controls, list(selectInput(session$ns("weight_type"), "Weighting scheme", c("Linear" = "Linear", "Exponential" = "Exponential"))))
      } else if (method == "Simple Exponential Smoothing") {
        if (mode == "Manual") controls <- c(controls, list(numericInput(session$ns("alpha"), "Smoothing constant (alpha)", 0.3, min = 0.001, max = 0.999, step = 0.01)))
        controls <- c(controls, list(
          selectInput(session$ns("init_method"), "Initial level", c("Regression estimate" = "Regression", "Enter manually" = "Manual")),
          conditionalPanel(condition = "input.init_method == 'Manual'", ns = session$ns,
                           numericInput(session$ns("initial_level"), "Initial level value", 100, step = 1))
        ))
      } else if (method == "Holt's Method") {
        if (mode == "Manual") controls <- c(controls, list(
          numericInput(session$ns("alpha"), "Level smoothing (alpha)", 0.3, min = 0.001, max = 0.999, step = 0.01),
          numericInput(session$ns("beta"), "Trend smoothing (beta)", 0.1, min = 0.001, max = 0.999, step = 0.01)
        ))
        controls <- c(controls, list(
          selectInput(session$ns("init_method"), "Initial level and trend", c("Regression estimate" = "Regression", "Enter manually" = "Manual")),
          conditionalPanel(condition = "input.init_method == 'Manual'", ns = session$ns,
                           numericInput(session$ns("initial_level"), "Initial level", 100, step = 1),
                           numericInput(session$ns("initial_trend"), "Initial trend", 1, step = 0.1))
        ))
      } else if (method == "Seasonal Factors (Quick and Dirty)") {
        controls <- c(controls, list(
          numericInput(session$ns("period"), "Seasonal period (m)", 4, min = 2, step = 1),
          numericInput(session$ns("expected_average"), "Expected average demand for the next season", 100, step = 1)
        ))
      } else if (method == "Seasonal Decomposition with Moving Averages") {
        controls <- c(controls, list(
          numericInput(session$ns("period"), "Seasonal period (m)", 4, min = 2, step = 1),
          selectInput(session$ns("season_type"), "Decomposition type", c("Multiplicative", "Additive"))
        ))
      } else if (method == "Winters' Method") {
        controls <- c(controls, list(numericInput(session$ns("period"), "Seasonal period (m)", 4, min = 2, step = 1)))
        if (mode == "Manual") controls <- c(controls, list(
          numericInput(session$ns("alpha"), "Level smoothing (alpha)", 0.3, min = 0.001, max = 0.999, step = 0.01),
          numericInput(session$ns("beta"), "Trend smoothing (beta)", 0.1, min = 0.001, max = 0.999, step = 0.01),
          numericInput(session$ns("gamma"), "Seasonal smoothing (gamma)", 0.1, min = 0.001, max = 0.999, step = 0.01)
        ))
        controls <- c(controls, list(
          selectInput(session$ns("season_type"), "Seasonal model", c("Multiplicative", "Additive")),
          selectInput(session$ns("init_method"), "Initial level and trend", c("Regression estimate" = "Regression", "Enter manually" = "Manual")),
          conditionalPanel(condition = "input.init_method == 'Manual'", ns = session$ns,
                           numericInput(session$ns("initial_level"), "Initial level", 100, step = 1),
                           numericInput(session$ns("initial_trend"), "Initial trend", 1, step = 0.1))
        ))
      } else if (method %in% c("AR", "MA", "ARMA", "ARIMA")) {
        if (mode == "Manual") {
          controls <- c(controls, list(
            numericInput(session$ns("p"), "AR order (p)", if (method == "MA") 0 else 1, min = 0, max = 5, step = 1),
            numericInput(session$ns("d"), "Difference order (d)", if (method == "ARIMA") 1 else 0, min = 0, max = 2, step = 1),
            numericInput(session$ns("q"), "MA order (q)", if (method == "AR") 0 else 1, min = 0, max = 5, step = 1)
          ))
        } else {
          controls <- c(controls, list(
            numericInput(session$ns("max_order"), "Maximum p and q to search", 3, min = 1, max = 5, step = 1),
            numericInput(session$ns("max_difference"), "Maximum d to search (ARIMA only)", 2, min = 0, max = 2, step = 1)
          ))
        }
      }
      do.call(tagList, controls)
    })

    computed <- reactive({
      y <- series_data()
      tryCatch({
        fc_compute(
          y = y, method = input$method, mode = input$mode,
          horizon = as.integer(input$horizon %||% 4),
          period = as.integer(input$period %||% 4), criterion = input$criterion %||% "MAD",
          n_value = as.integer(input$n_value %||% 3), n_max = as.integer(input$n_max %||% 8),
          weight_type = input$weight_type %||% "Linear",
          alpha = as.numeric(input$alpha %||% 0.3), beta = as.numeric(input$beta %||% 0.1), gamma = as.numeric(input$gamma %||% 0.1),
          init_method = input$init_method %||% "Regression",
          initial_level = as.numeric(input$initial_level %||% mean(y[seq_len(min(4, length(y)))])),
          initial_trend = as.numeric(input$initial_trend %||% 0),
          season_type = input$season_type %||% "Multiplicative",
          expected_average = as.numeric(input$expected_average %||% mean(y)),
          p = as.integer(input$p %||% 1), d = as.integer(input$d %||% 0), q = as.integer(input$q %||% 1),
          max_order = as.integer(input$max_order %||% 3), max_difference = as.integer(input$max_difference %||% 2)
        )
      }, error = function(e) list(error = conditionMessage(e)))
    })

    output$result_title <- renderText({
      result <- computed()
      if (!is.null(result[["error"]])) return(paste("Unable to calculate forecast:", result[["error"]]))
      paste0(result$method, " — next-period forecast: ", paste(round(result$forecast, 2), collapse = ", "))
    })

    output$forecast_plot <- renderPlot({
      result <- computed()
      validate(need(is.null(result[["error"]]), result[["error"]]))
      y <- series_data()
      n <- length(y)
      fitted <- result$fitted
      future_periods <- n + seq_along(result$forecast)
      all_values <- c(y, fitted[is.finite(fitted)], result$forecast)
      plot(seq_len(n), y, type = "o", pch = 19, xlim = c(1, n + length(result$forecast)),
           ylim = range(all_values, finite = TRUE), xlab = "Period", ylab = "Demand",
           main = paste(result$method, "forecast"))
      valid <- which(is.finite(fitted))
      if (length(valid)) lines(valid, fitted[valid], type = "o", pch = 17, lty = 2, col = "#2F6FB0")
      lines(c(n, future_periods), c(tail(y, 1), result$forecast), type = "o", pch = 17, lty = 2, col = "#B4501E")
      legend("topleft", bty = "n", legend = c("Actual", "Fitted", "Forecast"),
             col = c("grey30", "#2F6FB0", "#B4501E"), pch = c(19, 17, 17), lty = c(1, 2, 2))
    })

    output$error_table <- renderTable({
      result <- computed()
      validate(need(is.null(result[["error"]]), result[["error"]]))
      cbind(fc_metrics(series_data(), result$fitted),
            `Periods evaluated` = if (any(is.finite(result$fitted))) paste(min(which(is.finite(result$fitted))), "–", max(which(is.finite(result$fitted)))) else "Not available")
    }, digits = 3)

    output$parameter_table <- renderTable({
      result <- computed()
      validate(need(is.null(result[["error"]]), result[["error"]]))
      parameters <- result$parameters
      if (length(parameters)) {
        data.frame(Parameter = names(parameters), Estimate = round(as.numeric(parameters), 4), check.names = FALSE)
      } else {
        data.frame(Parameter = "Model", Estimate = result$method)
      }
    })

    output$forecast_table <- renderTable({
      result <- computed()
      validate(need(is.null(result[["error"]]), result[["error"]]))
      data.frame(Period = length(series_data()) + seq_along(result$forecast), Forecast = round(result$forecast, 3))
    })

    output$seasonal_table <- renderTable({
      result <- computed()
      validate(need(is.null(result[["error"]]), result[["error"]]))
      if (is.null(result$seasonal)) return(NULL)
      result$seasonal
    })

    output$search_table <- renderTable({
      result <- computed()
      validate(need(is.null(result[["error"]]), result[["error"]]))
      if (!is.null(result$search)) {
        if (!is.null(result$search_criterion)) {
          result$search[order(result$search[[result$search_criterion]]), , drop = FALSE]
        } else result$search
      } else if (!is.null(result$model_order)) {
        data.frame(Selected_Order = paste0("(", paste(result$model_order, collapse = ", "), ")"),
                   AICc = round(result$aicc, 3))
      } else NULL
    })

    output$acf_plot <- renderPlot({
      y <- series_data()
      stats::acf(y, main = "Autocorrelation Function")
    })

    output$pacf_plot <- renderPlot({
      y <- series_data()
      stats::pacf(y, main = "Partial Autocorrelation Function")
    })
  })
}
