# ==============================================================================
# ui/95_help.R -- the user manual, inside the app
#
# The manual is one HTML file, www/DANCE_manual.html, served by Shiny from
# www/. It is shown here in a frame, and can be opened in a window of its own
# (to read beside the app, or to print). Display only: nothing here changes a
# result.
# ==============================================================================
ui_tab_help <- tabItem(
  tabName = "help",
  fluidRow(
    box(title = "User manual", status = "primary", solidHeader = TRUE, width = 12,
        collapsible = TRUE, collapsed = FALSE,
        tags$p(
          "How to use DANCE, tab by tab: preparing your data, the workflow, every analysis, ",
          "exporting and reproducing results, and what the app's messages mean. ",
          tags$a(href = "DANCE_manual.html", target = "_blank", rel = "noopener",
                 icon("external-link-alt"), " Open in a new window"),
          " (to read it beside the app, or to print it)."),
        tags$iframe(src = "DANCE_manual.html", title = "DANCE user manual",
                    style = "width:100%; height:calc(100vh - 230px); min-height:520px; border:1px solid #ebe8f6; border-radius:12px; background:#fff;")))
)
