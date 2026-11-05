# Offline HTML report from saved lineprof objects; no PCA is run.
# Inspired by the report structure described in R Journal RJ-2015-036.
export_profile_report <- function(folders, output) {
  esc <- function(x) as.character(htmltools::htmlEscape(as.character(x)))
  fmt <- function(x) sprintf("%.2f", x)
  cell <- function(x) paste0("<td>", x, "</td>")
  row <- function(x) paste0("<tr>", paste(cell(x), collapse = ""), "</tr>")
  table_html <- function(headers, rows) paste0(
    "<div class='scroll'><table><thead><tr>",
    paste0("<th>", esc(headers), "</th>", collapse = ""),
    "</tr></thead><tbody>", paste(rows, collapse = ""), "</tbody></table></div>"
  )
  sections <- character()
  nav <- character()
  for (k in seq_along(folders)) {
    folder <- normalizePath(folders[k], mustWork = TRUE)
    p <- readRDS(file.path(folder, "lineprof.rds"))
    settings <- read.csv(file.path(folder, "timing.csv"))
    total <- sum(p$time)
    stopifnot(total > 0, all(p$time >= 0))
    paths <- lapply(p$ref, function(r) r$f)
    names_f <- unique(unlist(paths, use.names = FALSE))
    names_f <- names_f[!is.na(names_f)]
    inclusive <- vapply(names_f, function(f)
      sum(p$time[vapply(paths, function(r) f %in% r, logical(1))]), numeric(1))
    leaves <- vapply(paths, function(r) tail(r, 1), character(1))
    self <- vapply(names_f, function(f) sum(p$time[leaves == f]), numeric(1))
    stopifnot(abs(sum(self) - total) < 1e-8)
    ord <- order(-inclusive, names_f)
    names_f <- names_f[ord]; inclusive <- inclusive[ord]; self <- self[ord]
    ids <- setNames(paste0("case", k, "-f", seq_along(names_f)), names_f)
    link <- function(f) paste0("<a href='#", ids[[f]], "'>", esc(f), "</a>")
    title <- paste(format(settings$n_genotyped[1], big.mark = ",", trim = TRUE), "genotyped animals")
    nav <- c(nav, paste0("<a href='#case", k, "'>", title, "</a>"))
    summary_rows <- lapply(seq_along(names_f), function(i) {
      pct <- 100 * inclusive[i] / total
      row(c(link(names_f[i]), fmt(inclusive[i]), fmt(self[i]),
            paste0("<div class='barcell'><span class='bar' style='width:", pct,
                   "%'></span><span>", fmt(pct), "%</span></div>")))
    })
    # Caller/callee relationships aggregate each edge at most once per sample path.
    relationships <- function(f, direction) {
      related <- lapply(paths, function(r) {
        pos <- which(r == f) + direction
        unique(r[pos[pos >= 1 & pos <= length(r)]])
      })
      candidates <- unique(unlist(related, use.names = FALSE))
      if (!length(candidates)) return("<p>No relationship recorded at this boundary.</p>")
      seconds <- vapply(candidates, function(g)
        sum(p$time[vapply(related, function(r) g %in% r, logical(1))]), numeric(1))
      ix <- order(-seconds, candidates)
      table_html(c("Function", "Inclusive edge time (s)"), lapply(ix, function(i)
        row(c(link(candidates[i]), fmt(seconds[i])))))
    }
    snapshot <- readLines(file.path(folder, "pedigreeTools_functions.R"), warn = FALSE)
    headings <- which(grepl("^# ", snapshot))
    bodies <- setNames(lapply(seq_along(headings), function(i) {
      end <- if (i < length(headings)) headings[i + 1] - 1L else length(snapshot)
      paste(snapshot[seq.int(headings[i] + 1L, end)], collapse = "\n")
    }), sub("^# ", "", snapshot[headings]))
    source_files <- list.files(file.path(folder, "source"), pattern = "[.]R$", full.names = TRUE)
    source_ids <- setNames(paste0("case", k, "-source", seq_along(source_files)), basename(source_files))
    details <- lapply(seq_along(names_f), function(i) {
      f <- names_f[i]
      source_rows <- list()
      for (j in seq_len(nrow(p))) {
        r <- p$ref[[j]]
        selected <- which(r$f == f & !is.na(r$path) & !is.na(r$line))
        if (length(selected)) for (z in selected) {
          source_rows[[length(source_rows) + 1L]] <- c(basename(r$path[z]), as.character(r$line[z]))
        }
      }
      source_rows <- unique(source_rows)
      locations <- if (length(source_rows)) paste0("<p>Recorded source locations: ",
        paste(vapply(source_rows, function(r) {
          target <- source_ids[r[1]]
          if (is.na(target)) return(esc(paste(r, collapse = ":")))
          paste0("<a href='#", target, "-L", r[2], "'>", esc(paste(r, collapse = ":")), "</a>")
        }, character(1)), collapse = ", "), "</p>") else
        "<p class='note'>No source-line attribution was recorded for this function. Its function time is available; its individual line times are unavailable.</p>"
      body_name <- sub("^pedigreeTools::", "", f)
      body_html <- if (body_name %in% names(bodies)) paste0(
        "<h4>Saved dependency function body (reference only)</h4>",
        "<p>No line-level times are assigned to this snapshot.</p><pre>", esc(bodies[[body_name]]), "</pre>"
      ) else ""
      paste0("<details id='", ids[[f]], "'><summary>", esc(f),
             " — inclusive ", fmt(inclusive[i]), " s; self ", fmt(self[i]), " s</summary>",
             locations, "<div class='relations'><div><h4>Direct callers</h4>", relationships(f, -1),
             "</div><div><h4>Direct callees</h4>", relationships(f, 1), "</div></div>", body_html, "</details>")
    })
    source_html <- lapply(source_files, function(file) {
      code <- readLines(file, warn = FALSE)
      base <- basename(file); id <- source_ids[[base]]
      line_times <- rep(NA_real_, length(code))
      for (j in seq_len(nrow(p))) {
        r <- p$ref[[j]]
        selected <- which(!is.na(r$path) & basename(r$path) == base & !is.na(r$line))
        lines <- unique(r$line[selected])
        lines <- lines[lines >= 1 & lines <= length(code)]
        for (ln in lines) line_times[ln] <- if (is.na(line_times[ln])) p$time[j] else line_times[ln] + p$time[j]
      }
      peak <- max(c(0, line_times), na.rm = TRUE)
      rows <- vapply(seq_along(code), function(ln) {
        value <- line_times[ln]
        alpha <- if (is.na(value) || peak == 0) 0 else 0.4 * value / peak
        paste0("<tr id='", id, "-L", ln, "' style='background:rgba(245,158,11,", alpha, ")'>",
               cell(ln), cell(if (is.na(value)) "—" else fmt(value)),
               "<td><code>", esc(code[ln]), "</code></td></tr>")
      }, character(1))
      paste0("<details id='", id, "'><summary>", esc(base), " — recorded source-line timing</summary>",
             table_html(c("Line", "Inclusive sampled seconds", "Saved source code"), as.list(rows)), "</details>")
    })
    stacks <- lapply(seq_len(nrow(p)), function(i)
      row(c(fmt(p$time[i]), esc(paste(paths[[i]], collapse = " → ")))))
    stacks <- stacks[order(-p$time)]
    session <- paste(readLines(file.path(folder, "session_info.txt"), warn = FALSE), collapse = "\n")
    hashes <- read.csv(file.path(folder, "sources_md5.csv"))
    sections <- c(sections, paste0(
      "<section id='case", k, "'><h2>", title, "</h2>",
      "<p><b>Sampled time: ", fmt(total), " s.</b> Instrumented elapsed time: ",
      fmt(settings$profiled_elapsed_sec[1]), " s (includes profiling and processing overhead).</p>",
      "<p>Pedigree: ", settings$n[1], "; markers: ", settings$markers[1],
      "; centered H: ", settings$centredH[1], "; q: ", settings$q[1], "; l: ", settings$l[1],
      "; components: ", settings$rho[1], "; trace vectors: ", settings$trace_vectors[1],
      "; seed: ", settings$seed[1], "; status: ", esc(settings$status[1]), ".</p>",
      "<h3>All observed functions</h3><input class='search' placeholder='Filter functions…' aria-label='Filter functions'>",
      "<div class='function-table'>", table_html(c("Function (click for details)", "Inclusive (s)", "Self (s)", "% sampled time"), summary_rows), "</div>",
      "<h3>Function details and call relationships</h3>", paste(details, collapse = ""),
      "<h3>Saved source code</h3><p>Highlighted times are inclusive sampled source-line attribution. A dash means no attribution was recorded, not zero cost. Times on different lines can overlap.</p>",
      paste(source_html, collapse = ""),
      "<details><summary>All recorded stack paths</summary><p>These are aggregated sampled paths, not a chronological trace or exact call counts.</p>",
      table_html(c("Sampled seconds", "Call path (outer → inner)"), stacks), "</details>",
      "<details><summary>Reproducibility: settings, source hashes and session</summary><p>Input folder: <code>", esc(folder),
      "</code></p><p>lineprof.rds MD5: <code>", unname(tools::md5sum(file.path(folder, "lineprof.rds"))), "</code></p>",
      table_html(c("Source snapshot", "MD5"), lapply(seq_len(nrow(hashes)), function(i)
        row(c(esc(basename(hashes$file[i])), esc(hashes$md5[i]))))),
      "<pre>", esc(session), "</pre></details></section>"
    ))
  }
  html <- paste0("<!doctype html><html lang='en'><head><meta charset='utf-8'>",
    "<meta name='viewport' content='width=device-width, initial-scale=1'><title>rhpca profiling report</title><style>",
    "body{font:16px/1.5 system-ui,sans-serif;color:#172535;max-width:1400px;margin:30px auto;padding:0 24px;background:#fafbfd}",
    "h1,h2,h3{line-height:1.2}section{margin:36px 0;padding:24px;background:white;border:1px solid #d8e0e8;border-radius:8px}",
    "a{color:#125ba3}nav a{margin-right:24px}.note{background:#fff4d7;padding:12px}table{border-collapse:collapse;width:100%;font-size:14px}",
    "td,th{padding:7px 12px;border-bottom:1px solid #dce3e9;text-align:left;vertical-align:top}th{background:#edf3f8}",
    ".scroll{overflow:auto}details{border:1px solid #dce3e9;padding:12px;margin:10px 0}summary{cursor:pointer;font-weight:600}",
    "pre{overflow:auto;background:#f3f6f9;padding:16px;font-size:13px}code{white-space:pre;font-size:13px}.relations{display:grid;grid-template-columns:1fr 1fr;gap:16px}",
    ".barcell{position:relative;min-width:160px}.barcell .bar{position:absolute;left:0;top:0;bottom:0;background:#c4def3}.barcell span:last-child{position:relative;padding:0 5px}",
    ".search{padding:9px;width:300px;margin-bottom:12px}:target{outline:2px solid #207ab5;scroll-margin-top:16px}",
    "@media(max-width:800px){.relations{display:block}}@media print{.search{display:none}section{break-before:page}.scroll{overflow:visible}}",
    "</style></head><body><h1>rhpca profiling report</h1>",
    "<p>Offline report generated from saved <b>lineprof</b> measurements. No PCA was rerun. This is a custom report inspired by ",
    "<a href='https://journal.r-project.org/articles/RJ-2015-036/'>Rubio &amp; de Villar (2015)</a>, not output from GUIProfiler.</p>",
    "<nav>", paste(nav, collapse = ""), "</nav><div class='note'><b>How to read the report.</b> Inclusive time includes nested calls; self time is attributed to the deepest recorded R frame. ",
    "Do not add inclusive rows. Native work can appear as <code>.Call</code>; inspect its callers to identify the operation. A long wrapper is not evidence that its own code is expensive. ",
    "The sampling interval was 0.02 s. Sampling does not measure exact invocation counts or every executed line. These are baseline profiles, not optimization speedups.</div>",
    paste(sections, collapse = ""),
    "<script>function reveal(){var el=document.getElementById(decodeURIComponent(location.hash.slice(1)));if(!el)return;var p=el;while(p){if(p.tagName==='DETAILS')p.open=true;p=p.parentElement;}el.scrollIntoView();}",
    "window.addEventListener('hashchange',reveal);reveal();document.querySelectorAll('.search').forEach(function(input){input.addEventListener('input',function(){var q=input.value.toLowerCase();input.nextElementSibling.querySelectorAll('tbody tr').forEach(function(r){r.hidden=!r.cells[0].textContent.toLowerCase().includes(q);});});});</script></body></html>"
  )
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  writeLines(enc2utf8(html), output, useBytes = TRUE)
  message("Saved: ", normalizePath(output))
  invisible(output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  folders <- if (length(args)) args else file.path("output/profile_local_20261103", c("g500", "g4000"))
  export_profile_report(folders, "output/profile_local_20261103/profile_report.html")
}
