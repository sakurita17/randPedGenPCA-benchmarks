# Source this in a local R session, then call view_lineprof("path/to/g500").
# Inclusive sampled times: nested rows overlap and must not be added together.
profile_time_table <- function(folders, functions = NULL) {
  tables <- lapply(folders, function(folder) {
    profile <- readRDS(file.path(folder, "lineprof.rds"))
    timing <- read.csv(file.path(folder, "timing.csv"))
    total <- sum(profile$time)
    selected <- functions
    if (is.null(selected)) {
      selected <- unique(unlist(lapply(profile$ref, function(refs) refs$f),
                                use.names = FALSE))
      selected <- selected[!is.na(selected)]
    }
    seconds <- vapply(selected, function(f) {
      present <- vapply(profile$ref, function(refs) f %in% refs$f, logical(1))
      sum(profile$time[present])
    }, numeric(1))
    result <- data.frame(
      genotyped = timing$n_genotyped[1],
      function_name = selected,
      inclusive_sampled_seconds = round(unname(seconds), 2),
      percent_of_sampled_time = round(100 * unname(seconds) / total, 2),
      total_sampled_seconds = round(total, 2),
      row.names = NULL
    )
    result[order(-result$inclusive_sampled_seconds, result$function_name), , drop = FALSE]
  })
  do.call(rbind, tables)
}

view_lineprof <- function(folder, focus = NULL, readable = TRUE) {
  if (!requireNamespace("lineprof", quietly = TRUE)) stop("Install lineprof first.")
  folder <- normalizePath(folder, mustWork = TRUE)
  profile <- readRDS(file.path(folder, "lineprof.rds"))
  if (!is.null(focus)) {
    stopifnot(is.character(focus), length(focus) == 1L, !is.na(focus))
    total_time <- sum(profile$time)
    keep <- vapply(profile$ref, function(refs) focus %in% refs$f, logical(1))
    if (!any(keep)) stop("Function not found in this profile: ", focus)
    profile <- profile[keep, , drop = FALSE]
    for (i in seq_len(nrow(profile))) {
      refs <- profile$ref[[i]]
      first <- match(focus, refs$f)
      profile$ref[[i]] <- refs[seq.int(first, nrow(refs)), , drop = FALSE]
    }
    message(sprintf(
      "Focused on %s: %.2f of %.2f sampled seconds. Viewer percentages refer to this subset.",
      focus, sum(profile$time), total_time
    ))
  }
  # Keep source references usable if the profile folder was moved or downloaded.
  for (i in seq_len(nrow(profile))) {
    refs <- profile$ref[[i]]
    for (j in which(!is.na(refs$path))) {
      candidate <- file.path(folder, "source", basename(refs$path[j]))
      if (file.exists(candidate)) refs$path[j] <- normalizePath(candidate, mustWork = TRUE)
    }
    profile$ref[[i]] <- refs
  }
  if (readable) {
    show_lineprof_readable(profile)
  } else {
    lineprof::shine(profile)
  }
}

# Use lineprof's own table generation and navigation with larger numeric labels.
# The installed package and saved measurements are left unchanged.
show_lineprof_readable <- function(profile) {
  assets <- normalizePath("validation/lineprof_viewer", mustWork = TRUE)
  shiny::addResourcePath("lineprof-readable", assets)
  stack <- getFromNamespace("new_stack", "lineprof")(profile)
  make_table <- getFromNamespace("json", "lineprof")
  navigate <- getFromNamespace("navigate", "lineprof")
  grid_output <- getFromNamespace("slickgridOutput", "lineprof")
  server <- function(input, output, session) {
    update_table <- function() {
      session$sendCustomMessage("formatTable", make_table(stack$top()))
    }
    session$onFlushed(update_table, once = TRUE)
    shiny::observeEvent(input$navigate, {
      navigate(input$navigate, stack)
      update_table()
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$back, {
      stack$pop()
      update_table()
    }, ignoreInit = TRUE)
  }
  ui <- shiny::bootstrapPage(
    shiny::tags$head(
      shiny::tags$script(src = "lineprof-readable/format-table.js"),
      shiny::tags$link(rel = "stylesheet", href = "lineprof-readable/table.css")
    ),
    shiny::tags$div(style = "padding: 16px;",
      shiny::tags$h2("Line profiling — sampled time in seconds"),
      shiny::tags$p("Click a function to explore its calls. Times include nested calls; do not add parent and child times."),
      shiny::actionButton("back", "Back"),
      shiny::tags$br(), shiny::tags$br(),
      grid_output("profile", width = 1320, height = 700)
    )
  )
  shiny::runApp(list(ui = ui, server = server),
                launch.browser = getOption("viewer", utils::browseURL))
}
