# lubinga_style.R
# ---------------------------
# The look of the "Lubinga talks" slides, for Shiny apps: colours, page layout, charts and tables.
# The master copy is in ~/Projects/shiny-style. Each app has its own copy of this file and of
# www/lubinga (the stylesheet and fonts), because an app is uploaded with only its own folder.
#
# To use it in an app:
#   source("lubinga_style.R")
#   lub_highcharts()                          # once, in global.R, if the app uses highcharter
#   ui <- lub_page(title = "...", subtitle = "...", nav_panel("Home", value = "home", ...), ...)
# ---------------------------

# ── Colours ───────────────────────────────────────────────────────────────────
# Accents are Okabe-Ito. Never let colour carry a difference alone: pair it with a dash,
# a hollow mark, a label or a position.
lub_cols <- list(
  paper = "#FBFAF6", tint = "#F0EEE6", rule = "#CFCBBE", ink = "#1E2A36", soft = "#465360", neutral = "#7D8790",
  navy  = "#14263A", on_navy = "#F4F1E8",
  blue  = "#0072B2", verm = "#D55E00", verm_text = "#A84800", green = "#009E73", orange = "#E69F00",
  sky   = "#56B4E9", yellow = "#F0E442", purple = "#CC79A7"
)

# order of the series in a chart
lub_series <- unname(unlist(lub_cols[c("blue", "verm", "green", "orange", "sky", "purple")]))

lub_serif <- '"EB Garamond", Georgia, serif'
lub_sans  <- '"Source Sans 3", Arial, sans-serif'

# ── Page ──────────────────────────────────────────────────────────────────────

# Bootstrap 5 settings; everything else is in www/lubinga/lubinga.css
lub_theme <- function() {
  bslib::bs_theme(version = 5, bg = lub_cols$paper, fg = lub_cols$ink,
                  primary = lub_cols$blue, secondary = lub_cols$soft,
                  success = lub_cols$green, warning = lub_cols$orange, danger = lub_cols$verm_text,
                  "font-family-base" = lub_sans, "headings-font-family" = lub_serif,
                  "enable-rounded" = FALSE, "enable-shadows" = FALSE, "enable-gradients" = FALSE)
}

## function to make the whole page: navy cover, a bar of section links, the panels and a footer
## INSTRUCTIONS
# 1) title, subtitle, note: the words on the cover (note is the small line at its foot)
# 2) ...: the pages, each a bslib::nav_panel(); the cover is full height on the first and slim on the others
# 3) id: the input that holds the open page (switch pages with bslib::nav_select(id, value))
# 4) head: anything else the page needs, e.g. useShinyjs()
# 5) footer: the line at the foot of every page
# 6) window_title: the name on the browser tab, if it differs from the title
# 7) header = ... (passed on to bslib) shows something under the links on every page, e.g. a lub_banner()
lub_page <- function(title, subtitle = NULL, note = NULL, ..., id = "nav", head = NULL, footer = NULL,
                     window_title = title) {
  # the stylesheet's address changes when the file does, so browsers don't keep an old copy
  css <- "www/lubinga/lubinga.css"
  bslib::page_fluid(
    title = window_title, theme = lub_theme(), lang = "en", class = "lub",
    tags$head(tags$link(rel = "stylesheet",
                        href = paste0("lubinga/lubinga.css?", substr(tools::md5sum(css), 1, 8)))),
    head,
    tags$header(class = "lub-cover",
      div(class = "lub-cover-rule"),
      h1(title),
      if (!is.null(subtitle)) p(class = "lub-cover-sub", subtitle),
      if (!is.null(note))     p(class = "lub-cover-note", note)),
    div(class = "lub-pages", bslib::navset_underline(id = id, ...)),
    if (!is.null(footer)) tags$footer(class = "lub-footer", footer)
  )
}

# a section: its title on the left, its content on the right
lub_section <- function(title, ...) {
  tags$section(class = "lub-section", h2(title), div(class = "lub-section-body", ...))
}

# a section that opens when its title is clicked
lub_section_closed <- function(title, ...) {
  tags$details(class = "lub-section lub-closed", tags$summary(h2(title)), div(class = "lub-section-body", ...))
}

# a result across the full width: its title, a line on what it shows, then the chart or table
lub_block <- function(title, sub = NULL, ...) {
  tags$section(class = "lub-block", if (is.character(title)) h2(title) else title,
               if (is.character(sub)) p(class = "lub-sub", sub) else sub, ...)
}

# the main result in words, in a band under the links; status is a short line on its right
lub_banner <- function(title, detail = NULL, status = NULL, warn = FALSE) {
  div(class = paste("lub-banner", if (warn) "lub-warn"), role = "status", `aria-live` = "polite",
      div(p(class = "lub-banner-title", title), if (!is.null(detail)) p(class = "lub-banner-detail", detail)),
      if (!is.null(status)) div(class = "lub-banner-status", status))
}

# a tinted panel of settings above the results they change
lub_settings <- function(title, ...) div(class = "lub-settings", h3(title), ...)

# a short note, set beside a blue rule; kind = "warn" for a vermillion one
lub_note <- function(..., kind = "info") div(class = paste("lub-note", if (kind == "warn") "lub-warn"), ...)

# big numbers side by side, each under a coloured rule
lub_stats <- function(...) div(class = "lub-stats", ...)

lub_stat <- function(value, label, sub = NULL, colour = c("blue", "verm", "green", "neutral")) {
  div(class = paste0("lub-stat lub-", match.arg(colour)),
      p(class = "lub-num", value), p(class = "lub-stat-label", label),
      if (!is.null(sub)) p(class = "lub-stat-sub", sub))
}

# results that wait for a button: a message until it is pressed, then the results
# (button is the id of the actionButton)
lub_after <- function(button, message, ...) {
  tagList(conditionalPanel(sprintf("!input.%s", button), div(class = "lub-empty", message)),
          conditionalPanel(sprintf("input.%s > 0", button), ...))
}

# ── Tables ────────────────────────────────────────────────────────────────────
# reactable(..., theme = lub_reactable())
lub_reactable <- function() {
  reactable::reactableTheme(
    color = lub_cols$ink, backgroundColor = "transparent", borderColor = lub_cols$rule,
    highlightColor = lub_cols$tint, cellPadding = "9px 10px",
    style = list(fontFamily = lub_sans, fontSize = "1rem"),
    headerStyle = list(fontWeight = 600, color = lub_cols$soft, fontSize = ".94rem",
                       backgroundColor = lub_cols$paper, borderBottom = paste("2px solid", lub_cols$neutral)),
    groupHeaderStyle = list(fontWeight = 600),
    searchInputStyle = list(width = "100%", maxWidth = "440px", padding = "9px 12px", marginBottom = "12px",
                            backgroundColor = "#FFFFFF", border = paste("1px solid", lub_cols$neutral), borderRadius = 0))
}

# ── Charts (plotly) ───────────────────────────────────────────────────────────
# an axis: hairline grid, plain labels; anything else plotly takes can go in ...
lub_axis <- function(title = "", ...) {
  modifyList(list(title = list(text = title, font = list(size = 15, color = lub_cols$soft), standoff = 12),
                  gridcolor = lub_cols$rule, gridwidth = 1, zerolinecolor = lub_cols$neutral, zerolinewidth = 1,
                  linecolor = lub_cols$neutral, tickfont = list(size = 14, color = lub_cols$soft), automargin = TRUE),
             list(...))
}

## function to give a finished plotly chart the slide style
## INSTRUCTIONS
# 1) p: the chart, with its axes already set by lub_axis()
# 2) filename: the name of the image saved from the chart's menu
# 3) legend: TRUE to show one, on a line above the chart
# 4) ...: anything else for plotly::layout()
lub_plotly <- function(p, filename = "chart", legend = FALSE, ...) {
  font <- function(size, color) list(family = lub_sans, size = size, color = color)
  p <- plotly::layout(p, font = font(15, lub_cols$soft), colorway = lub_series,
                      paper_bgcolor = lub_cols$paper, plot_bgcolor = lub_cols$paper,
                      hoverlabel = list(bgcolor = "#FFFFFF", bordercolor = lub_cols$neutral,
                                        font = font(15, lub_cols$ink), align = "left"),
                      legend = list(orientation = "h", x = 0, y = 1.02, xanchor = "left", yanchor = "bottom",
                                    font = font(15, lub_cols$ink)),
                      showlegend = legend, separators = ".,", ...)
  plotly::config(p, displaylogo = FALSE, responsive = TRUE,
                 modeBarButtonsToRemove = c("lasso2d", "select2d", "autoScale2d", "hoverClosestCartesian",
                                            "hoverCompareCartesian", "toggleSpikelines"),
                 toImageButtonOptions = list(format = "png", scale = 2, filename = filename))
}

# ── Charts (highcharter) ──────────────────────────────────────────────────────
# Garamond titles, plain labels, hairline grid, square bars, and a download menu
# (PNG / SVG / CSV) on every chart
lub_highcharts <- function(colors = lub_series) {
  text  <- list(color = lub_cols$soft, fontSize = "14px")
  title <- list(style = list(color = lub_cols$soft, fontSize = "14px", fontWeight = "400"))

  options(highcharter.theme = highcharter::hc_theme(
    colors   = colors,
    chart    = list(backgroundColor = lub_cols$paper, style = list(fontFamily = lub_sans)),
    title    = list(align = "left", style = list(color = lub_cols$ink, fontFamily = lub_serif,
                                                 fontSize = "23px", fontWeight = "600")),
    subtitle = list(align = "left", style = list(color = lub_cols$soft, fontSize = "15px")),
    xAxis    = list(lineColor = lub_cols$neutral, tickColor = lub_cols$neutral, gridLineColor = lub_cols$rule,
                    labels = list(style = text), title = title),
    yAxis    = list(lineColor = lub_cols$neutral, gridLineColor = lub_cols$rule, gridLineWidth = 1,
                    labels = list(style = text), title = title),
    legend   = list(itemStyle = list(color = lub_cols$ink, fontSize = "15px", fontWeight = "400")),
    tooltip  = list(backgroundColor = "#FFFFFF", borderColor = lub_cols$neutral, borderRadius = 0, shadow = FALSE,
                    style = list(color = lub_cols$ink, fontSize = "14px")),
    plotOptions = list(
      series = list(turboThreshold = 0),        # allow > 1,000 points per series
      column = list(borderWidth = 0, borderRadius = 0, groupPadding = 0.12, pointPadding = 0.04),
      bar    = list(borderWidth = 0, borderRadius = 0)),
    credits   = list(enabled = FALSE),
    exporting = list(enabled = TRUE)
  ))

  # highcharter's own defaults switch the download menu and credits off; turn the menu on
  hc_defaults <- getOption("highcharter.chart")
  hc_defaults$exporting <- list(enabled = TRUE)
  options(highcharter.chart = hc_defaults)
  # Highcharts separates thousands with a space by default; use commas ($1,000)
  hc_lang <- getOption("highcharter.lang")
  hc_lang$thousandsSep <- ","
  options(highcharter.lang = hc_lang)
}
