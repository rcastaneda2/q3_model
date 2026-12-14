#' Interactive App for Local Dependence
#'
#' Opens a Shiny app with two pages. \emph{Analyze a test} applies the
#' model-building approach and the pairwise statistics to the example data
#' (\code{\link{ld_example}}) or to your own CSV file. \emph{Simulation} runs
#' \code{\link{run_ld_simulation}} for the conditions you choose.
#'
#' @details
#' The app needs the \pkg{shiny}, \pkg{bslib} and \pkg{mirt} packages. It runs on
#' your computer, and uploaded files stay there.
#'
#' A CSV file needs one row per person, one column per item, a header row with item
#' names, and no other columns. Responses are coded from 0.
#'
#' @return A Shiny app object, which starts the app when printed.
#' @examplesIf interactive()
#' run_ld_app()
#' @export
run_ld_app <- function() {
  for (pkg in c("shiny", "bslib", "mirt")) need_package(pkg)
  shiny::shinyApp(app_ui(), app_server)
}

# Named item groups from text with one "name: item, item" group per line. Items
# can be names or positions.
parse_groups <- function(text, items) {
  lines <- trimws(strsplit(text, "\n", fixed = TRUE)[[1L]])
  lines <- lines[nzchar(lines)]
  if (!length(lines)) stop("Enter at least one group of suspect items.", call. = FALSE)
  has_name <- grepl(":", lines, fixed = TRUE)
  groups <- lapply(sub("^[^:]*:", "", lines), function(x) {
    id <- strsplit(trimws(x), "[,[:space:]]+")[[1L]]
    pos <- match(id, items)
    num <- is.na(pos) & grepl("^[0-9]+$", id)
    pos[num] <- as.integer(id[num])
    unknown <- is.na(pos) | !pos %in% seq_along(items)
    if (any(unknown)) {
      stop("Not an item in this test: ", paste(id[unknown], collapse = ", "),
           call. = FALSE)
    }
    pos
  })
  names(groups) <- ifelse(has_name, trimws(sub(":.*$", "", lines)), "")
  groups
}

# Everything the analysis page shows, computed in one place.
analyze_test <- function(data, group_text) {
  data <- check_responses(data)
  data <- data[rowSums(!is.na(data)) > 0, , drop = FALSE]
  if (ncol(data) < 3L) stop("The test needs at least three items.", call. = FALSE)
  groups <- parse_groups(group_text, colnames(data))
  fit <- fit_irt(data)
  q3 <- yens_q3(data, fit$theta, fit$a, fit$b)
  ld <- chen_thissen_ld(data, fit$a, fit$b)
  ut <- which(upper.tri(q3), arr.ind = TRUE)
  pairs <- data.frame(
    "Item 1" = colnames(q3)[ut[, 1L]], "Item 2" = colnames(q3)[ut[, 2L]],
    Q3 = q3[ut], "LD-X2" = ld$X2[ut], "LD-G2" = ld$G2[ut],
    "Adjusted p (LD-X2)" = p.adjust(ld$X2_p[ut], "holm"), check.names = FALSE
  )
  list(
    n = nrow(data), q3 = q3,
    model = castaneda_q3_model(q3, crossprod(!is.na(data)), groups),
    pairs = pairs[order(-pairs$Q3), ]
  )
}

format_p <- function(p) ifelse(p < 0.001, "< .001", sub("^0", "", sprintf("%.3f", p)))

describe_model <- function(m) {
  est <- m$beta[-1L]
  p <- m$pval[-1L]
  verdict <- ifelse(
    p >= 0.05, "no evidence of local dependence",
    ifelse(est > 0, "evidence of local dependence",
           "Q3 is lower than for other pairs, which is not the usual sign of local dependence")
  )
  sprintf("%s: %s (estimate %.3f, p %s).", names(est), verdict, est,
          ifelse(p < 0.001, "< .001", paste("=", format_p(p))))
}

# Colors: blue-gray-red diverging scale, and text and grid grays.
app_colors <- c(blue = "#257de0", gray = "#efefef", red = "#d8433b",
                ink = "#191919", muted = "#666666", grid = "#e7e7e7")

plot_q3 <- function(q3) {
  J <- ncol(q3)
  z <- q3
  diag(z) <- NA
  lim <- max(0.2, abs(z), na.rm = TRUE)
  pal <- colorRampPalette(app_colors[c("blue", "gray", "red")])(101)
  old <- par(mar = c(1, 5, 5, 1), las = 2, fg = app_colors[["muted"]],
             col.axis = app_colors[["muted"]])
  on.exit(par(old))
  image(seq_len(J), seq_len(J), z[, J:1], zlim = c(-lim, lim), col = pal,
        axes = FALSE, xlab = "", ylab = "", asp = NA)
  abline(h = seq_len(J + 1L) - 0.5, v = seq_len(J + 1L) - 0.5, col = "white", lwd = 2)
  cex <- min(1, 18 / J)
  axis(3, seq_len(J), colnames(q3), tick = FALSE, line = -0.8, cex.axis = cex)
  axis(2, seq_len(J), rev(colnames(q3)), tick = FALSE, line = -0.8, cex.axis = cex)
  if (J <= 16L) {
    at <- which(!is.na(z), arr.ind = TRUE)
    label <- sub("0.", ".", sprintf("%.2f", z[at]), fixed = TRUE)
    label[label == "-.00"] <- ".00"
    text(at[, 1L], J + 1 - at[, 2L], label,
         cex = 0.8, col = app_colors[["ink"]])
  }
}

plot_rates <- function(rates, alpha) {
  k <- nrow(rates)
  y <- rev(seq_len(k))
  old <- par(mar = c(4.5, 11, 2.5, 3), las = 1, col.axis = app_colors[["muted"]],
             col.lab = app_colors[["muted"]])
  on.exit(par(old))
  plot(NA, xlim = c(0, 1), ylim = c(0.5, k + 0.5), axes = FALSE, ylab = "",
       xlab = "Share of simulated tests flagged")
  abline(v = seq(0, 1, 0.25), col = app_colors[["grid"]])
  abline(v = alpha, lty = 2, col = app_colors[["muted"]])
  mtext(sprintf("Significance level (%s)", format(alpha)), side = 3, at = alpha,
        adj = 0.1, line = 0.5, cex = 0.9, col = app_colors[["muted"]])
  segments(rates$lower, y, rates$upper, y, lwd = 2, col = app_colors[["blue"]])
  points(rates$rate, y, pch = 21, cex = 2, bg = app_colors[["blue"]], col = "white")
  text(rates$rate, y, sprintf("%.0f%%", 100 * rates$rate), pos = 3, offset = 0.8,
       col = app_colors[["ink"]], xpd = NA)
  axis(1, seq(0, 1, 0.25), paste0(seq(0, 100, 25), "%"), tick = FALSE)
  axis(2, y, rates$method, tick = FALSE, col.axis = app_colors[["ink"]])
}

app_ui <- function() {
  bslib::page_navbar(
    title = "LocalDependence",
    theme = bslib::bs_theme(version = 5, primary = app_colors[["blue"]]),
    fillable = FALSE,
    bslib::nav_panel(
      "Analyze a test",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          width = 320,
          shiny::radioButtons("source", "Data", c(
            "Example: simulated 15-item test" = "example",
            "My own CSV file" = "upload"
          )),
          shiny::conditionalPanel(
            "input.source == 'upload'",
            shiny::fileInput("file", "CSV file", accept = ".csv"),
            shiny::helpText("One row per person and one column per item, with item",
                            "names in the first row. Code responses from 0.")
          ),
          shiny::textAreaInput("groups", "Suspect items", "shared: I4, I12, I13",
                               rows = 4),
          shiny::helpText("One group per line, as name: item, item. Use item names or",
                          "positions. Choose groups before looking at the results."),
          shiny::actionButton("analyze", "Analyze", class = "btn-primary")
        ),
        shiny::uiOutput("verdict"),
        bslib::card(
          bslib::card_header("Model-building approach"),
          shiny::tableOutput("coefs"),
          shiny::textOutput("q_tests")
        ),
        bslib::card(
          bslib::card_header("Q3 for every pair of items"),
          shiny::plotOutput("heatmap", height = "520px",
                            hover = shiny::hoverOpts("hover", delay = 60)),
          shiny::textOutput("hovered"),
          shiny::helpText("Red pairs are more alike than ability explains; blue",
                          "pairs are less alike.")
        ),
        bslib::card(
          bslib::card_header("Pairs with the highest Q3"),
          shiny::tableOutput("pairs"),
          shiny::helpText("P-values are Holm-adjusted for the number of pairs."),
          shiny::downloadButton("pairs_csv", "Download all pairs")
        )
      )
    ),
    bslib::nav_panel(
      "Simulation",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          width = 320,
          shiny::selectInput("n", "Persons", c(200, 500, 1000, 2000, 4000), 1000),
          shiny::sliderInput("items", "Items", 10, 50, 15, step = 5),
          shiny::sliderInput("n_ld", "Suspect items", 2, 6, 3, step = 1),
          shiny::radioButtons("mechanism", "Source of dependence", c(
            "Second trait, correlated with the first" = "rho",
            "Extra trait shared by the suspect items" = "loading"
          )),
          shiny::conditionalPanel(
            "input.mechanism == 'rho'",
            shiny::sliderInput("rho", "Correlation (1 = no dependence)", 0, 1, 0.5, 0.05)
          ),
          shiny::conditionalPanel(
            "input.mechanism == 'loading'",
            shiny::sliderInput("loading", "Loading (0 = no dependence)", 0, 3, 1, 0.25)
          ),
          shiny::numericInput("reps", "Replications", 50, 10, 1000, 10),
          shiny::numericInput("seed", "Random seed", 1, 1, step = 1),
          shiny::actionButton("simulate", "Run simulation", class = "btn-primary"),
          shiny::helpText("A replication takes about a second, longer for large tests.")
        ),
        shiny::uiOutput("sim_intro"),
        shiny::uiOutput("sim_results")
      )
    ),
    bslib::nav_panel(
      "About",
      shiny::h4("The model-building approach"),
      shiny::p("Local item dependence means that some items are related beyond the",
               "ability the test measures. Instead of testing every pair of items,",
               "this approach tests whether Q3, the correlation between item",
               "residuals, is higher among items you suspect than among the rest."),
      shiny::p("The approach treats Q3 values as independent, which is an",
               "approximation. Error rates can exceed the significance level for",
               "short tests and for groups of three or more items. Use the",
               "Simulation page to check conditions like yours."),
      shiny::p("Reference: Castaneda, R. (2017).",
               shiny::a("A model-building approach to assessing Q3 values for local item dependence",
                        href = "https://escholarship.org/uc/item/8ng907hx"), ".")
    )
  )
}

app_server <- function(input, output, session) {
  # Show the error message to the user instead of a generic one.
  friendly <- function(expr) {
    tryCatch(expr, error = function(e) {
      if (inherits(e, "shiny.silent.error")) stop(e)
      shiny::validate(conditionMessage(e))
    })
  }

  # Analysis page ------------------------------------------------------------
  analysis <- shiny::eventReactive(input$analyze, {
    if (input$source == "example") {
      data <- LocalDependence::ld_example
    } else {
      shiny::validate(shiny::need(input$file, "Choose a CSV file first."))
      data <- friendly(read.csv(input$file$datapath))
    }
    shiny::withProgress(message = "Estimating the IRT model", value = 0.5, {
      friendly(analyze_test(data, input$groups))
    })
  }, ignoreNULL = FALSE)

  output$verdict <- shiny::renderUI({
    shiny::div(class = "alert alert-light border",
               lapply(describe_model(analysis()$model), shiny::p, class = "mb-1"))
  })
  output$coefs <- shiny::renderTable({
    m <- analysis()$model
    data.frame(
      Term = names(m$beta), Estimate = sprintf("%.3f", m$beta),
      SE = sprintf("%.3f", m$se),
      "95% CI" = sprintf("%.3f to %.3f", m$ci.lb, m$ci.ub),
      z = sprintf("%.2f", m$zval), p = format_p(m$pval), check.names = FALSE
    )
  })
  output$q_tests <- shiny::renderText({
    a <- analysis()
    m <- a$model
    sprintf("%s persons, %d item pairs. Moderators: QM(%d) = %.2f, p %s. Residual heterogeneity: QE(%d) = %.2f, p %s.",
            format(a$n, big.mark = ","), m$k, m$QM_df, m$QM, format_p(m$QM_p),
            m$QE_df, m$QE, format_p(m$QE_p))
  })
  output$heatmap <- shiny::renderPlot(plot_q3(analysis()$q3), res = 96)
  output$hovered <- shiny::renderText({
    q3 <- analysis()$q3
    J <- ncol(q3)
    h <- input$hover
    if (is.null(h)) return("Point at a cell to see the pair.")
    i <- round(h$x)
    j <- J + 1 - round(h$y)
    if (i < 1 || j < 1 || i > J || j > J || i == j) {
      return("Point at a cell to see the pair.")
    }
    sprintf("%s and %s: Q3 = %.3f", colnames(q3)[i], colnames(q3)[j], q3[i, j])
  })
  output$pairs <- shiny::renderTable({
    d <- head(analysis()$pairs, 10)
    d[[6L]] <- format_p(d[[6L]])
    d
  }, digits = 2)
  output$pairs_csv <- shiny::downloadHandler(
    "item_pairs.csv",
    function(file) write.csv(analysis()$pairs, file, row.names = FALSE)
  )

  # Simulation page ----------------------------------------------------------
  sim <- shiny::eventReactive(input$simulate, {
    shiny::validate(
      shiny::need(is_count(input$reps, 1) && input$reps <= 1000,
                  "Replications must be a whole number from 1 to 1000."),
      shiny::need(is_count(input$seed, 0) && input$seed < 2^31,
                  "The random seed must be a whole number.")
    )
    rho <- if (input$mechanism == "rho") input$rho else 1
    loading <- if (input$mechanism == "loading") input$loading else 0
    set.seed(input$seed)
    res <- shiny::withProgress(message = "Simulating", value = 0, {
      friendly(run_ld_simulation(
        input$reps, as.numeric(input$n), input$items, seq_len(input$n_ld), rho, loading,
        progress = function(done, total) {
          shiny::setProgress(done / total, detail = sprintf("%d of %d", done, total))
        }
      ))
    })
    res$null <- rho == 1 && loading == 0
    res$label <- sprintf(
      "%s persons, %d items, %d suspect items, %s, %d replications",
      format(as.numeric(input$n), big.mark = ","), input$items, input$n_ld,
      if (res$null) "no dependence" else if (loading > 0)
        paste("loading", loading) else paste("trait correlation", rho),
      input$reps
    )
    res
  })

  output$sim_intro <- shiny::renderUI({
    if (input$simulate > 0) return(NULL)
    shiny::p("Choose the conditions and select Run simulation to see how often each",
             "method reports local dependence. Set the correlation to 1 to see false",
             "positives when there is none.")
  })
  output$sim_results <- shiny::renderUI({
    res <- sim()
    shiny::tagList(
      bslib::card(
        bslib::card_header(if (res$null) "False positives" else "Power"),
        shiny::p(res$label),
        shiny::plotOutput("rates_plot", height = "340px"),
        shiny::helpText(
          if (res$null) "There is no local dependence, so every flag is a false positive."
          else "Local dependence is present, so higher is better.",
          "Lines are 95% confidence intervals."
        )
      ),
      bslib::card(
        bslib::card_header("Results"),
        shiny::tableOutput("rates"),
        shiny::p(sprintf("Mean increase in transformed Q3 for suspect pairs: %.3f.",
                         res$estimate),
                 if (res$failed > 0)
                   sprintf("Replications dropped because estimation failed: %d.", res$failed)),
        shiny::helpText("The model-building approach tests all suspect items together.",
                        "The other methods test the first two suspect items."),
        shiny::downloadButton("sim_csv", "Download p-values")
      )
    )
  })
  output$rates_plot <- shiny::renderPlot(plot_rates(sim()$rates, 0.05), res = 96)
  output$rates <- shiny::renderTable({
    r <- sim()$rates
    data.frame(Method = r$method, Flagged = sprintf("%.1f%%", 100 * r$rate),
               "95% CI" = sprintf("%.1f%% to %.1f%%", 100 * r$lower, 100 * r$upper),
               check.names = FALSE)
  })
  output$sim_csv <- shiny::downloadHandler(
    "simulation_p_values.csv",
    function(file) write.csv(sim()$p_values, file, row.names = FALSE)
  )
}
