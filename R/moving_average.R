# Forecasting with Moving Averages — MA(N)
# Forecast error is defined as forecast minus actual demand.

moving_average_forecast <- function(d, N) {
  n <- length(d)
  if (N < 1L || N >= n) stop("N must be at least 1 and smaller than the number of observations.")
  forecast <- rep(NA_real_, n + 1L)
  for (t in seq.int(N + 1L, n + 1L)) {
    forecast[t] <- mean(d[(t - N):(t - 1L)])
  }
  forecast
}

moving_average_errors <- function(d, F, start) {
  if (start > length(d)) stop("There are not enough observations to evaluate the selected N.")
  periods <- seq.int(start, length(d))
  actual <- d[periods]
  error <- F[periods] - actual
  mape_keep <- actual != 0
  mape <- if (any(mape_keep)) mean(abs(error[mape_keep] / actual[mape_keep])) * 100 else NA_real_
  c(MAD = mean(abs(error)), MSE = mean(error^2), MAPE = mape)
}

moving_average_search <- function(d, Nmax) {
  if (Nmax < 1L || Nmax >= length(d)) stop("The largest N must be smaller than the number of observations.")
  result <- lapply(seq_len(Nmax), function(N) {
    F <- moving_average_forecast(d, N)
    c(N = N, moving_average_errors(d, F, start = Nmax + 1L))
  })
  as.data.frame(do.call(rbind, result))
}

moving_average_ui <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      fileInput(ns("file"), "Upload an Excel or CSV file", accept = c(".xlsx", ".csv")),
      selectInput(ns("column"), "Demand column", choices = NULL),
      radioButtons(ns("mode"), "How should N be chosen?",
                   choices = c("I will choose N" = "manual", "Find the best N" = "auto")),
      conditionalPanel(
        condition = "input.mode == 'manual'", ns = ns,
        numericInput(ns("N"), "N (number of past periods)", value = 3, min = 1, step = 1)
      ),
      conditionalPanel(
        condition = "input.mode == 'auto'", ns = ns,
        numericInput(ns("Nmax"), "Largest N to try", value = 12, min = 1, step = 1),
        selectInput(ns("criterion"), "Choose the best N by", choices = c("MAD", "MSE", "MAPE"))
      )
    ),
    mainPanel(
      h4(textOutput(ns("title"))),
      plotOutput(ns("forecast_plot"), height = "350px"),
      h4("Error measures"),
      tableOutput(ns("error_table")),
      conditionalPanel(
        condition = "input.mode == 'auto'", ns = ns,
        h4("Comparison of all N values"),
        plotOutput(ns("n_plot"), height = "250px"),
        tableOutput(ns("n_table"))
      ),
      h4("Forecasts by period"),
      tableOutput(ns("period_table"))
    )
  )
}

moving_average_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    data <- reactive({
      req(input$file)
      extension <- tolower(tools::file_ext(input$file$name))
      if (extension == "csv") {
        utils::read.csv(input$file$datapath, check.names = FALSE, stringsAsFactors = FALSE)
      } else if (extension == "xlsx") {
        if (!requireNamespace("readxl", quietly = TRUE)) stop("The readxl package is required for Excel files.")
        as.data.frame(readxl::read_excel(input$file$datapath))
      } else {
        stop("Please upload an .xlsx or .csv file.")
      }
    })

    observeEvent(data(), {
      numeric_cols <- names(data())[vapply(data(), is.numeric, logical(1))]
      updateSelectInput(session, "column", choices = numeric_cols,
                        selected = if (length(numeric_cols)) tail(numeric_cols, 1) else character(0))
    })

    demand <- reactive({
      req(input$column)
      d <- as.numeric(data()[[input$column]])
      validate(need(length(d) >= 3L, "The selected series must contain at least 3 observations."))
      validate(need(all(is.finite(d)), "The selected series contains missing or non-finite values. Please clean the data first."))
      d
    })

    search <- reactive({
      req(input$mode == "auto", input$Nmax)
      d <- demand()
      validate(need(input$Nmax < length(d), "The largest N must be smaller than the number of observations."))
      moving_average_search(d, as.integer(input$Nmax))
    })

    chosen_N <- reactive({
      if (input$mode == "manual") {
        req(input$N)
        validate(need(input$N >= 1 && input$N < length(demand()),
                      "N must be at least 1 and smaller than the number of observations."))
        as.integer(input$N)
      } else {
        tab <- search()
        tab$N[which.min(tab[[input$criterion]])]
      }
    })

    result <- reactive({
      d <- demand()
      N <- chosen_N()
      F <- moving_average_forecast(d, N)
      start <- if (input$mode == "manual") N + 1L else as.integer(input$Nmax) + 1L
      list(d = d, N = N, F = F,
           errors = moving_average_errors(d, F, start),
           start = start)
    })

    output$title <- renderText({
      r <- result()
      paste0("MA(", r$N, ") — next-period forecast: ", round(tail(r$F, 1), 2))
    })

    output$forecast_plot <- renderPlot({
      r <- result()
      n <- length(r$d)
      plot(seq_len(n), r$d, type = "o", pch = 19, col = "grey30",
           xlim = c(1, n + 1), ylim = range(c(r$d, r$F), na.rm = TRUE),
           xlab = "Period", ylab = "Demand",
           main = paste0("Actual demand and MA(", r$N, ") forecast"))
      lines(seq_len(n + 1L), r$F, type = "o", pch = 17, lty = 2, col = "#2F6FB0")
      points(n + 1L, tail(r$F, 1), pch = 17, cex = 2, col = "#B4501E")
      legend("topleft", bty = "n",
             legend = c("Actual demand", "Forecast", "Next-period forecast"),
             col = c("grey30", "#2F6FB0", "#B4501E"),
             pch = c(19, 17, 17), lty = c(1, 2, NA))
    })

    output$error_table <- renderTable({
      r <- result()
      data.frame(
        Measure = c("MAD", "MSE", "MAPE (%)"),
        Value = round(unname(r$errors), 3),
        `Periods evaluated` = paste0(r$start, "–", length(r$d)),
        check.names = FALSE
      )
    })

    output$n_plot <- renderPlot({
      tab <- search()
      criterion <- input$criterion
      best <- tab$N[which.min(tab[[criterion]])]
      barplot(tab[[criterion]], names.arg = tab$N,
              col = ifelse(tab$N == best, "#B4501E", "#9DB4CF"), border = NA,
              xlab = "N", ylab = criterion,
              main = paste0("Best N by ", criterion, " = ", best))
    })

    output$n_table <- renderTable({
      tab <- search()
      tab$MAD <- round(tab$MAD, 3)
      tab$MSE <- round(tab$MSE, 3)
      tab$MAPE <- round(tab$MAPE, 3)
      tab$N <- as.integer(tab$N)
      tab
    })

    output$period_table <- renderTable({
      r <- result()
      n <- length(r$d)
      data.frame(
        Period = seq_len(n + 1L),
        `Demand (D)` = c(r$d, NA),
        `Forecast (F)` = round(r$F, 2),
        `Error (e = F - D)` = round(r$F - c(r$d, NA), 2),
        check.names = FALSE
      )
    }, na = "")
  })
}
