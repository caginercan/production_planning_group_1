library(shiny)

ui <- navbarPage(
  "Production Planning",
  tabPanel("Learning Curve", learning_curve_ui("learning_curve")),
  tabPanel(
    "Forecasting",
    tabsetPanel(
      tabPanel("Moving Average", moving_average_ui("moving_average")),
      tabPanel("Other Methods", forecasting_ui("forecasting"))
    )
  )
)

server <- function(input, output, session) {
  learning_curve_server("learning_curve")
  moving_average_server("moving_average")
  forecasting_server("forecasting")
}

shinyApp(ui, server)
