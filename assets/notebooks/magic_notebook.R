# magic_notebook.R: helpers shared by the R stage notebooks of magic-rnaseq.
#
# A notebook calls magic_open() in its first cell. Everything else here turns bundle files into
# page elements: text blocks, warning boxes, navigation, tables, static figures and the list of
# result files. Figures themselves are drawn by the figure-code files of the analysis modules;
# nothing here computes a result. Every string taken from a manifest or a table is inserted as
# escaped text (htmltools, DT).
suppressPackageStartupMessages({
  library(htmltools)
})

# TRUE while the page is rendered (knitr), FALSE in a live kernel
magic_in_report <- function() isTRUE(getOption("knitr.in.progress"))

magic_fail <- function(...) stop(paste0(...), call. = FALSE)

# ---- parameters, conventions, bundles ------------------------------------------------------

# The page's parameters file, the conventions file and the manifest of every bundle the params
# file names; a manifest must name the module and analysis the params file gives for it
magic_open <- function(params_file, conventions_file = "magic_conventions.yml") {
  p <- yaml::read_yaml(params_file)
  conv <- yaml::read_yaml(conventions_file)
  # while a page is rendered, widget element IDs come from a fixed seed, so the same inputs give
  # the same page; a live kernel keeps htmlwidgets' own IDs, which a re-run cell never repeats
  if (magic_in_report()) htmlwidgets::setWidgetIdSeed(conv$module_constants$seed)
  bundles <- list()
  for (key in names(p$bundles)) {
    dir <- p$bundles[[key]]
    mf <- file.path(dir, "manifest.json")
    if (!file.exists(mf)) magic_fail("bundle ", key, ": no manifest.json in ", dir)
    m <- jsonlite::fromJSON(mf, simplifyVector = FALSE)
    if (!identical(m$module, key)) magic_fail("bundle ", dir, ": the manifest names module ", m$module, ", not ", key)
    if (!identical(m$analysis_id, p$analysis_id)) magic_fail("bundle ", dir, ": analysis ", m$analysis_id, ", not ", p$analysis_id)
    bundles[[key]] <- list(key = key, dir = dir, folder = basename(dir), manifest = m, status = m$status,
                           artifacts = if (is.list(m$artifacts)) m$artifacts else list())
  }
  structure(list(params = p, conv = conv, bundles = bundles, analysis_id = p$analysis_id), class = "magic_nb")
}

print.magic_nb <- function(x, ...) {
  cat("Analysis", x$analysis_id, "- stage", x$params$stage, "\n")
  for (b in x$bundles) cat(sprintf("  %-11s %-8s %3d files  %s\n", b$key, b$status, length(b$artifacts), b$dir))
  invisible(x)
}

# A bundle of the page; NULL when absent (or, with ok_only, when its status is not ok)
magic_bundle <- function(nb, key, ok_only = FALSE) {
  b <- nb$bundles[[key]]
  if (is.null(b) || (ok_only && !identical(b$status, "ok"))) NULL else b
}

magic_artifacts <- function(b, kinds, contrast = NULL, formats = NULL) {
  if (is.null(b)) return(list())
  Filter(function(a) {
    if (!(a$kind %in% kinds)) return(FALSE)
    if (!is.null(formats) && !(a$format %in% formats)) return(FALSE)
    if (!is.null(contrast) && !identical(a$contrast_id, contrast)) return(FALSE)
    TRUE
  }, b$artifacts)
}

# The file of an artifact: a relative path inside the bundle, checked
magic_file <- function(b, a) {
  p <- a$path
  if (!is.character(p) || startsWith(p, "/") || any(strsplit(p, "/", fixed = TRUE)[[1]] == ".."))
    magic_fail("bundle ", b$folder, ": artifact path ", p, " is not a relative path inside the bundle")
  f <- file.path(b$dir, p)
  if (!file.exists(f)) magic_fail("bundle ", b$folder, ": ", p, " does not exist")
  f
}

magic_artifact_file <- function(b, kind, contrast = NULL, format = NULL) {
  a <- magic_artifacts(b, kind, contrast, format)
  if (length(a)) magic_file(b, a[[1]]) else NULL
}

magic_read_tsv <- function(path, nrows = Inf) {
  data.table::fread(path, sep = "\t", quote = "", na.strings = c("NA", ""), data.table = FALSE,
                    check.names = FALSE, nrows = nrows, showProgress = FALSE)
}

# A table artifact of a bundle as a data frame; NULL when the bundle lists none of that kind
magic_artifact_data <- function(b, kind, contrast = NULL) {
  f <- magic_artifact_file(b, kind, contrast, "tsv")
  if (is.null(f)) NULL else magic_read_tsv(f)
}

# A genes x samples table (columns gene_id, gene_name, then one per sample) as a matrix with
# gene IDs as row names, and the gene names (the ID where a name is missing)
magic_read_matrix <- function(path) {
  df <- magic_read_tsv(path)
  m <- as.matrix(df[, setdiff(names(df), c("gene_id", "gene_name")), drop = FALSE])
  rownames(m) <- df$gene_id
  name <- ifelse(is.na(df$gene_name) | df$gene_name == "", df$gene_id, df$gene_name)
  list(values = m, gene_name = stats::setNames(name, df$gene_id))
}

# A value fixed by the run, from the manifest field the conventions file names for it
magic_run_value <- function(nb, name) {
  src <- nb$conv$run_values[[name]]
  if (is.null(src)) magic_fail("conventions: no run value ", name)
  b <- nb$bundles[[src$module]]
  if (is.null(b)) return(NULL)
  path <- strsplit(src$field, ".", fixed = TRUE)[[1]]
  v <- b$manifest
  for (k in path) { if (!is.list(v)) return(NULL); v <- v[[k]] }
  v
}

# The seed a module's figures are drawn with: the one its manifest records (`recorded`), else the
# modules' default from the conventions file, for a bundle that records no seed
magic_seed <- function(conv, recorded) if (is.null(recorded)) conv$module_constants$seed else recorded

# The colour variables of the run (de_plots color_by) that are columns of the sample metadata
magic_color_by <- function(nb, metadata) {
  v <- magic_run_value(nb, "color_by")
  if (is.null(v) || is.null(metadata)) return(character(0))
  v <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  v[v %in% names(metadata) & v != "sample"]
}

# Settings of the figure functions, from the conventions file
magic_direction_colours <- function(conv) {
  d <- conv$colours$direction
  c(up = d$up, down = d$down, "not significant" = d$not_significant)
}
magic_palettes <- function(conv) unlist(conv$colours$group_palettes)

# ---- contrasts -------------------------------------------------------------------------------

# Every contrast of the run: the tested ones in the order DESeq2 reports them, then the skipped
# ones in the order of the contrasts table, each with a one-line description and the counts
magic_contrasts <- function(nb) {
  b <- magic_bundle(nb, "deseq2")
  if (is.null(b)) return(data.frame(contrast_id = character(0), tested = logical(0), label = character(0), note = character(0),
                                    n_tested = numeric(0), n_up = numeric(0), n_down = numeric(0)))
  mets <- if (is.list(b$manifest$metrics$contrasts)) b$manifest$metrics$contrasts else list()
  rf <- magic_artifact_file(b, "contrasts_resolved")
  resolved <- if (is.null(rf)) NULL else magic_read_tsv(rf)
  tested_ids <- vapply(mets, function(m) m$contrast_id, "")
  all_ids <- unique(c(tested_ids, if (!is.null(resolved)) resolved$contrast_id))
  describe <- function(cid) {
    if (is.null(resolved)) return("")
    r <- resolved[resolved$contrast_id == cid, , drop = FALSE]
    if (!nrow(r)) return("")
    g <- function(col) if (col %in% names(r) && !is.na(r[[col]][1])) as.character(r[[col]][1]) else NA_character_
    what <- if (!is.na(g("comparison"))) paste0(g("comparison"), " (model coefficients)") else
      paste0(g("target"), " vs ", g("reference"), " (", g("variable"), ")")
    paste0(what, if (!is.na(g("resolved_formula"))) paste0("; design ", g("resolved_formula")) else "")
  }
  out <- data.frame(contrast_id = all_ids, stringsAsFactors = FALSE)
  out$tested <- out$contrast_id %in% tested_ids
  out$label <- vapply(out$contrast_id, describe, "")
  out$note <- vapply(out$contrast_id, function(cid) {
    if (is.null(resolved) || !("note" %in% names(resolved))) return(NA_character_)
    v <- resolved$note[resolved$contrast_id == cid]
    if (length(v) && !is.na(v[1])) as.character(v[1]) else NA_character_
  }, "")
  for (f in c("n_tested", "n_up", "n_down")) out[[f]] <- vapply(out$contrast_id, function(cid) {
    m <- Filter(function(x) identical(x$contrast_id, cid), mets)
    if (length(m) && !is.null(m[[1]][[f]])) as.numeric(m[[1]][[f]]) else NA_real_
  }, 0)
  rownames(out) <- NULL
  out[order(!out$tested, match(out$contrast_id, all_ids)), , drop = FALSE]
}

# The line that opens the pane of a contrast
magic_contrast_line <- function(contrasts, cid) {
  r <- contrasts[contrasts$contrast_id == cid, ]
  n <- function(x) format(x, scientific = FALSE, trim = TRUE)
  tags$p(class = "magic-contrast-line", `data-magic-contrast` = cid, tags$strong(
    if (r$tested) sprintf("%s: %s up and %s down of %s genes tested.", r$label, n(r$n_up), n(r$n_down), n(r$n_tested)) else r$label))
}

# The pane of a contrast that was not tested: its line and the reason from the contrasts table
magic_untested <- function(nb, contrasts, cid) {
  r <- contrasts[contrasts$contrast_id == cid, ]
  tags$div(class = "magic-untested", magic_contrast_line(contrasts, cid),
           tags$p(magic_fill(nb$conv$text$contrast_not_tested, list(note = if (is.na(r$note)) "" else r$note))))
}

# A navigation over every contrast of the run: `pane(cid)` gives the pane of a tested contrast;
# a contrast that was not tested keeps its entry, muted, with the reason
magic_contrast_tabs <- function(nb, contrasts, pane) {
  if (!nrow(contrasts)) return(NULL)
  panes <- lapply(contrasts$contrast_id, function(cid) if (contrasts$tested[contrasts$contrast_id == cid]) pane(cid) else magic_untested(nb, contrasts, cid))
  names(panes) <- contrasts$contrast_id
  labels <- vapply(seq_len(nrow(contrasts)), function(i) if (contrasts$tested[i]) contrasts$contrast_id[i] else
    magic_fill(nb$conv$text$contrast_not_tested_label, list(contrast = contrasts$contrast_id[i])), "")
  magic_tabs(panes, labels = labels, nav = "contrast", conv = nb$conv, muted = contrasts$contrast_id[!contrasts$tested],
             label = nb$conv$text$navigation_label$contrast)
}

# ---- text blocks -----------------------------------------------------------------------------

MAGIC_PLACEHOLDER_RE <- "\\{[^{}]*\\}"
magic_fill <- function(block, values) {
  vapply(block, function(par) {
    for (k in unique(unlist(regmatches(par, gregexpr(MAGIC_PLACEHOLDER_RE, par))))) {
      name <- substring(k, 2L, nchar(k) - 1L)
      if (!(name %in% names(values))) magic_fail("text uses the unknown placeholder ", k)
      v <- values[[name]]
      v <- if (is.null(v) || length(v) != 1L || is.na(v)) "(not recorded)" else as.character(v)
      par <- gsub(k, v, par, fixed = TRUE)
    }
    par
  }, "", USE.NAMES = FALSE)
}

magic_fmt <- function(x) {
  if (is.numeric(x) && length(x) == 1L && is.finite(x)) return(format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE))
  if (is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)) return(x)
  NULL
}

# The values text blocks may name, from the manifests of the bundles this page reads
magic_text_values <- function(nb) {
  par <- function(k, p) { b <- nb$bundles[[k]]; if (is.null(b) || !is.list(b$manifest$params)) NULL else b$manifest$params[[p]] }
  alpha <- magic_run_value(nb, "alpha"); lfc <- magic_run_value(nb, "lfc_threshold")
  batch_col <- magic_run_value(nb, "batch_col"); input_type <- magic_run_value(nb, "input_type")
  de <- nb$bundles$deseq2
  n_tested <- if (!is.null(de) && length(de$manifest$metrics$contrasts)) de$manifest$metrics$contrasts[[1]]$n_tested else NULL
  dbs <- par("pathway", "dbs")
  base <- list(
    alpha = magic_fmt(alpha), lfc = magic_fmt(lfc), batch_col = magic_fmt(batch_col),
    shrink = magic_fmt(magic_run_value(nb, "shrink")),
    min_count = magic_fmt(magic_run_value(nb, "min_count")), min_samples = magic_fmt(magic_run_value(nb, "min_samples")),
    n_tested = magic_fmt(n_tested), pca_genes = magic_fmt(nb$conv$module_constants$pca_top_genes),
    top_n = magic_fmt(par("de_plots", "top_n")),
    heat_values = if (!is.null(de) && length(magic_artifacts(de, "vst_batch_corrected"))) "batch-corrected VST" else "VST",
    ora_min_degs = magic_fmt(par("pathway", "ora_min_degs")),
    dbs = if (is.character(dbs)) gsub(",", ", ", dbs, fixed = TRUE) else NULL,
    msigdb_release = magic_fmt(par("pathway", "msigdb_release")),
    min_size = magic_fmt(par("pathway", "min_size")), max_size = magic_fmt(par("pathway", "max_size")),
    gsva_method = magic_fmt(par("gsva", "method")),
    gsva_min_size = magic_fmt(par("gsva", "min_size")), gsva_max_size = magic_fmt(par("gsva", "max_size")),
    wgcna_genes = magic_fmt(par("wgcna", "top_var_genes")), wgcna_min_samples = magic_fmt(par("wgcna", "min_samples")),
    string_top_n = magic_fmt(par("string_ppi", "top_n")), string_score = magic_fmt(par("string_ppi", "score")),
    string_version = magic_fmt(par("string_ppi", "string_version")),
    analysis_id = nb$analysis_id)
  cl <- nb$conv$text$clause
  clause <- function(name) magic_fill(cl[[name]], base)
  ora_min <- par("pathway", "ora_min_degs")
  c(base, list(
    lfc_clause = if (is.numeric(lfc) && lfc > 0) clause("lfc") else "",
    quant_sentence = if (identical(input_type, "txi")) clause("quant_txi") else "",
    norm_clause = if (identical(input_type, "txi")) clause("norm_txi") else clause("norm_counts"),
    batch_name = if (!is.null(magic_fmt(batch_col))) clause("batch_named") else clause("batch_unnamed"),
    batch_clause = if (!is.null(magic_fmt(batch_col))) clause("batch_design") else "",
    ora_clause = if (is.numeric(ora_min) && ora_min > 0) clause("ora_min") else ""))
}

# Every placeholder of every block must be known before anything is drawn
magic_check_text <- function(TEXT, values) {
  for (nm in names(TEXT)) magic_fill(TEXT[[nm]], values)
  invisible(TRUE)
}

# One text block of the page, with the hook data-magic-text="<name>"
magic_text <- function(TEXT, name, values) {
  tags$div(class = "magic-text", `data-magic-text` = name, lapply(magic_fill(TEXT[[name]], values), tags$p))
}

# ---- boxes and notes -------------------------------------------------------------------------

magic_callout <- function(code, title, paragraphs, type = "warning") {
  tags$div(class = sprintf("callout callout-style-default callout-%s callout-titled", type), `data-magic-warning` = code,
    tags$div(class = "callout-header d-flex align-content-center",
      tags$div(class = "callout-icon-container", tags$i(class = "callout-icon")),
      tags$div(class = "callout-title-container flex-fill", title)),
    tags$div(class = "callout-body-container callout-body", lapply(paragraphs[nzchar(paragraphs)], tags$p)))
}

# The warning boxes of the DESeq2 manifest, in the order of the conventions file; `codes` limits
# them to the ones a page shows
magic_deseq2_warnings <- function(nb, codes = NULL) {
  b <- magic_bundle(nb, "deseq2")
  if (is.null(b)) return(NULL)
  w <- unlist(Filter(is.character, b$manifest$warnings))
  code_of <- sub(":.*$", "", w)
  detail_of <- ifelse(grepl(":", w, fixed = TRUE), sub("^[^:]*:", "", w), NA_character_)
  defs <- nb$conv$text$deseq2_warnings
  no_contrast_tested <- identical(b$status, "empty") && identical(b$manifest$status_reason, "no_contrasts_testable")
  first_skip <- intersect(c("contrast_skipped_low_replicates", "contrast_skipped_unfittable_design"), code_of)[1]
  boxes <- list()
  for (code in names(defs)) {
    if (!(code %in% code_of) || (!is.null(codes) && !(code %in% codes))) next
    d <- detail_of[code_of == code & !is.na(detail_of)]
    ids <- if (identical(code, "samples_missing_from_matrix")) {
      rf <- magic_artifact_file(b, "samples_removed")
      if (is.null(rf)) character(0) else as.character(magic_read_tsv(rf)$sample)
    } else d
    n <- if (identical(code, "samples_missing_from_matrix") && length(d) && grepl("^[0-9]+$", d[1])) d[1] else length(ids)
    paras <- magic_fill(defs[[code]]$paragraphs, list(n = n, ids = if (length(ids)) paste0(" ", paste(ids, collapse = ", "), ".") else ""))
    if (no_contrast_tested && identical(code, first_skip)) paras <- c(nb$conv$text$no_contrast_tested, paras)
    boxes[[length(boxes) + 1L]] <- magic_callout(code, defs[[code]]$title, paras)
  }
  if (length(boxes)) tagList(boxes) else NULL
}

magic_status_icon <- function(status, conv) {
  glyph <- switch(status, ok = "✓", empty = "⚠", failed = "✗", "–")
  tags$span(tags$span(class = paste0("magic-status-icon magic-status-", status), `aria-hidden` = "true", glyph),
            tags$span(class = "visually-hidden", conv$text$status_word[[status]]))
}

magic_reason <- function(m, conv) {
  r <- m$status_reason
  if (!is.character(r) || !length(r)) return("")
  if (r %in% names(conv$text$status_reason)) conv$text$status_reason[[r]] else r
}

# The note of a module whose bundle did not complete with results (NULL when its status is ok)
magic_status_note <- function(nb, key) {
  b <- nb$bundles[[key]]
  conv <- nb$conv
  status <- if (is.null(b)) "absent" else b$status
  if (identical(status, "ok")) return(NULL)
  reason <- if (is.null(b)) "" else magic_reason(b$manifest, conv)
  txt <- magic_fill(conv$text$section_status, list(module = conv$text$module_label[[key]], status = conv$text$status_word[[status]],
                                                    reason = if (nzchar(reason)) paste0(" (", reason, ")") else ""))
  tags$p(class = "magic-section-note", `data-magic-module` = key, `data-magic-status` = status,
         magic_status_icon(status, conv), " ", tags$em(txt))
}

# The warnings a module recorded in its manifest, folded
magic_module_warnings <- function(nb, key) {
  b <- nb$bundles[[key]]
  w <- if (is.null(b)) character(0) else unlist(Filter(is.character, b$manifest$warnings))
  if (!length(w)) return(NULL)
  tags$details(class = "magic-details", `data-magic-module-warnings` = key,
               tags$summary(sprintf("%s (%d)", nb$conv$text$module_warnings, length(w))),
               tags$ul(class = "magic-warnings", lapply(w, tags$li)))
}

# ---- navigation --------------------------------------------------------------------------------

magic_nav_ids <- new.env()
magic_nav_ids$n <- 0L
# Entries over panes: pills, or the smaller bar of a choice inside a pane with sub = TRUE. The
# page script turns a navigation with more entries than navigation.dropdown_above into a
# dropdown labelled `label`. In a live kernel the panes are shown one under the other, each
# under its entry's text.
magic_tabs <- function(panes, labels = names(panes), nav, conv, muted = character(0), label = NULL, sub = FALSE) {
  keys <- names(panes)
  if (!magic_in_report()) {
    return(tagList(lapply(seq_along(keys), function(i) tags$div(class = "magic-pane", tags$h4(labels[i]), panes[[i]]))))
  }
  magic_nav_ids$n <- magic_nav_ids$n + 1L
  base <- sprintf("magic-nav-%02d", magic_nav_ids$n)
  pane_id <- sprintf("%s-%02d", base, seq_along(keys))
  tags$div(class = paste("magic-tabs", if (sub) "magic-subtabs"), `data-magic-nav` = nav,
           `data-magic-dropdown-above` = conv$navigation$dropdown_above, `data-magic-nav-label` = label,
    tags$ul(class = "nav nav-pills magic-nav", role = "tablist",
      lapply(seq_along(keys), function(i) tags$li(class = "nav-item", role = "presentation",
        tags$a(class = paste("nav-link", if (i == 1L) "active", if (keys[i] %in% muted) "magic-nav-muted"),
               id = paste0(pane_id[i], "-tab"), href = paste0("#", pane_id[i]), `data-bs-toggle` = "tab", role = "tab",
               `aria-controls` = pane_id[i], `aria-selected` = if (i == 1L) "true" else "false",
               `data-magic-key` = keys[i], labels[i])))),
    tags$div(class = "tab-content magic-tab-content",
      lapply(seq_along(keys), function(i) tags$div(class = paste("tab-pane fade", if (i == 1L) "show active"), id = pane_id[i],
                                                   role = "tabpanel", `aria-labelledby` = paste0(pane_id[i], "-tab"), panes[[i]]))))
}

# ---- tables ------------------------------------------------------------------------------------

# How a table fits the page. A column of strings longer than MAGIC_WRAP_ABOVE characters wraps and
# may break after / . _ and , (paths, file names, set names, gene lists); search and sorting use the
# text as it is. It keeps a width of half an em per character of its longest value, up to
# MAGIC_WRAP_MAX_EM (in a table without numbers) or MAGIC_WRAP_MAX_EM_NUMBERS (in a table with
# numbers), so that it wraps to a few lines and not one word per line. A table without numbers
# also lets its other columns and its column names wrap (names break after the same characters),
# so that it fits the page; in a table with numbers every other column stays on one line. A table
# still wider than the page scrolls sideways.
MAGIC_WRAP_ABOVE <- 20L
MAGIC_WRAP_MAX_EM <- 8L
MAGIC_WRAP_MAX_EM_NUMBERS <- 12L
MAGIC_BREAK_AFTER <- "([/._,])"

magic_wrap_render <- function(min_em) {
  DT::JS(sprintf(paste0("function(data, type) { if (type !== 'display' || typeof data !== 'string') return data;",
                        " return '<div style=\"white-space: normal; min-width: %sem\">' + data.replace(/%s/g, '$1<wbr>') + '</div>'; }"),
                 min_em, gsub("/", "\\/", MAGIC_BREAK_AFTER, fixed = TRUE)))
}

# A column name as escaped text with a break opportunity after each of the characters above
magic_breakable <- function(x) {
  HTML(paste(htmlEscape(strsplit(gsub(MAGIC_BREAK_AFTER, "\\1\n", x), "\n", fixed = TRUE)[[1]]), collapse = "<wbr>"))
}

# A searchable table of at most max_rows rows, with a note on how many rows the file holds
magic_table <- function(df, conv, id = NULL, title = NULL, caption = NULL, file = NULL, total = nrow(df),
                        max_rows = conv$tables$max_rows, decorate = NULL) {
  shown <- utils::head(df, max_rows)
  signif_cols <- which(vapply(shown, function(v) is.numeric(v) && any(v != round(v), na.rm = TRUE), TRUE))
  has_numbers <- any(vapply(shown, is.numeric, TRUE))
  longest <- vapply(shown, function(v) if (is.character(v) && any(!is.na(v))) max(nchar(v), na.rm = TRUE) else 0L, 0L)
  max_em <- if (has_numbers) MAGIC_WRAP_MAX_EM_NUMBERS else MAGIC_WRAP_MAX_EM
  wrap_defs <- lapply(unname(which(longest > MAGIC_WRAP_ABOVE)), function(i)
    list(targets = i - 1L, render = magic_wrap_render(min(ceiling(longest[[i]] / 2), max_em))))
  table_class <- paste("compact stripe hover", if (has_numbers) "nowrap")
  header <- tags$table(class = table_class, tags$thead(tags$tr(lapply(names(shown), function(n) tags$th(magic_breakable(n))))))
  dt <- DT::datatable(shown, rownames = FALSE, escape = TRUE, class = table_class, container = header, width = "100%",
                      options = list(pageLength = conv$tables$page_length, scrollX = TRUE, autoWidth = FALSE, columnDefs = wrap_defs))
  if (length(signif_cols)) dt <- DT::formatSignif(dt, columns = signif_cols, digits = conv$tables$signif_digits)
  if (!is.null(decorate)) dt <- decorate(dt, shown)
  count <- function(x) format(x, scientific = FALSE, trim = TRUE)
  note <- if (is.null(file)) magic_fill(conv$text$table_rows, list(n = count(total)))
    else if (total > nrow(shown)) magic_fill(conv$text$table_rows_shown, list(shown = count(nrow(shown)), n = count(total), file = file))
    else magic_fill(conv$text$table_rows_file, list(n = count(total), file = file))
  tags$div(class = "magic-artifact", `data-magic-artifact` = id,
           if (!is.null(title)) tags$p(class = "magic-artifact-title", tags$strong(title)),
           if (!is.null(caption) && nzchar(caption)) tags$p(class = "magic-caption", caption),
           dt, tags$p(class = "magic-caption", note))
}

# A table artifact of a bundle, read whole (the note counts every row) and shown up to max_rows
magic_artifact_table <- function(b, a, conv, max_rows = conv$tables$max_rows, transform = NULL, decorate = NULL) {
  df <- magic_read_tsv(magic_file(b, a))
  if (ncol(df) > conv$tables$max_cols) return(magic_listed(b, list(a), conv))
  total <- nrow(df)
  if (!is.null(transform)) df <- transform(df)
  magic_table(df, conv, id = a$id, title = a$title, caption = a$caption, file = a$path, total = total,
              max_rows = max_rows, decorate = decorate)
}

# Files that are listed rather than embedded (tables too wide to show)
magic_listed <- function(b, arts, conv) {
  tags$div(class = "magic-listed", tags$p(tags$strong(conv$text$files_not_embedded)),
           tags$ul(lapply(arts, function(a) tags$li(tags$strong(a$title), sprintf(" (%s, %s): %s File: ", a$type, a$format, a$caption),
                                                    tags$code(a$path), "."))))
}

# Gene lists of an enrichment table cut to conventions tables.gene_list_items genes, with the count
magic_short_gene_lists <- function(df, conv, columns = c("leading_edge", "genes")) {
  n <- conv$tables$gene_list_items
  for (col in intersect(columns, names(df))) {
    df[[col]] <- vapply(strsplit(ifelse(is.na(df[[col]]), "", as.character(df[[col]])), ",", fixed = TRUE), function(g)
      if (length(g) > n) magic_fill(conv$text$gene_list_cut, list(genes = paste(g[seq_len(n)], collapse = ","), n = length(g)))
      else paste(g, collapse = ","), "")
  }
  df
}

# Every file the bundles `keys` list, optionally limited to some manifest sections, under the
# introduction `intro` (by default the one for one result folder or for several)
magic_files <- function(nb, keys, sections = NULL, intro = NULL) {
  rows <- list()
  for (k in keys) {
    b <- nb$bundles[[k]]
    if (is.null(b)) next
    for (a in b$artifacts) {
      if (!is.null(sections) && !(a$section %in% sections)) next
      rows[[length(rows) + 1L]] <- data.frame(folder = b$folder, path = a$path, title = a$title, kind = a$kind,
                                              contrast = if (is.null(a$contrast_id)) "" else a$contrast_id, format = a$format)
    }
  }
  folders <- vapply(Filter(Negate(is.null), nb$bundles[keys]), function(b) b$folder, "")
  if (!length(rows)) return(tags$p(class = "magic-caption", `data-magic-files` = paste(keys, collapse = " "),
                                   magic_fill(nb$conv$text$files_none, list(folder = paste(folders, collapse = ", ")))))
  df <- do.call(rbind, rows)
  if (is.null(intro)) intro <- if (length(unique(df$folder)) > 1) nb$conv$text$files_intro_several else nb$conv$text$files_intro
  tags$div(class = "magic-files", `data-magic-files` = paste(keys, collapse = " "),
           tags$p(class = "magic-caption", magic_fill(intro, list(folder = paste(unique(df$folder), collapse = ", ")))),
           magic_table(df, nb$conv, max_rows = nrow(df)))
}

# ---- figures -----------------------------------------------------------------------------------

# A static figure drawn now (a ggplot, an object print draws, or a function that draws on the
# current device) as an embedded PNG on white, so it can sit inside a pane or a details element.
# Warnings and messages of the plotting packages are not shown on the page.
magic_png <- function(draw, width, height, alt, conv) {
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f))
  ragg::agg_png(f, width = width, height = height, units = "in", res = conv$figures$dpi, background = "white")
  tryCatch(suppressWarnings(suppressMessages({
    if (is.function(draw)) draw() else print(draw)
  })), finally = grDevices::dev.off())
  tags$div(class = "magic-figure-card", tags$img(src = base64enc::dataURI(file = f, mime = "image/png"), alt = alt))
}

# plotly names the data of a figure with a random key (a temporary file name); the figure's own ID
# in its place keeps the page the same from render to render and changes nothing that is drawn
magic_plotly_key <- function(widget, key) {
  old <- widget$x$cur_data
  if (!inherits(widget, "plotly") || !is.character(old) || is.null(key)) return(widget)
  for (f in intersect(c("visdat", "attrs"), names(widget$x))) names(widget$x[[f]])[names(widget$x[[f]]) == old] <- key
  widget$x$cur_data <- key
  widget
}

# A figure block: an interactive figure with its static version folded under it, or a static one
magic_figure <- function(id = NULL, interactive = NULL, static = NULL, title = NULL, caption = NULL, static_label = NULL) {
  if (!is.null(interactive)) interactive <- magic_plotly_key(interactive, id)
  tags$div(class = "magic-artifact", `data-magic-figure` = id,
           if (!is.null(title)) tags$p(class = "magic-artifact-title", tags$strong(title)),
           if (!is.null(interactive)) tags$div(class = "magic-interactive", `data-magic-interactive-plot` = id, interactive),
           if (is.null(interactive)) static,
           if (!is.null(caption) && nzchar(caption)) tags$p(class = "magic-caption", caption),
           if (!is.null(interactive) && !is.null(static)) tags$details(class = "magic-details magic-static-twin", tags$summary(static_label), static))
}

# A static figure drawn on the page from the bundle's tables, set like the module's own rendering
# of it: the title and caption of the module's PNG artifact (one of `arts`) and the path of its PDF
magic_module_figure <- function(nb, arts, figure, id = NULL) {
  png <- Filter(function(a) identical(a$format, "png"), arts)
  pdf <- Filter(function(a) identical(a$format, "pdf"), arts)
  tags$div(class = "magic-artifact", `data-magic-figure` = if (is.null(id) && length(png)) png[[1]]$id else id,
           if (length(png)) tags$p(class = "magic-artifact-title", tags$strong(png[[1]]$title)), figure,
           if (length(png) && is.character(png[[1]]$caption) && nzchar(png[[1]]$caption)) tags$p(class = "magic-caption", png[[1]]$caption),
           if (length(pdf)) tags$p(class = "magic-caption", magic_fill(nb$conv$text$pdf_version, list(file = pdf[[1]]$path))))
}

magic_footer <- function(nb) {
  tags$p(class = "magic-footer-text", `data-magic-text` = "footer", magic_fill(nb$conv$text$footer, list(analysis_id = nb$analysis_id)))
}

# ---- live kernels ------------------------------------------------------------------------------
# In a live kernel (IRkernel), widget output becomes an isolated frame in JupyterLab. JupyterLab
# sizes the frame from the document body right after writing the document into it, and then
# follows the body's size. A document whose <head> loads scripts by src (as repr writes it) has
# no body yet at that moment, so the frame keeps its default height of 150 px. Writing the
# dependencies after the content, at the end of <body>, gives the frame a body to measure.
# Registered only in a live IRkernel session, never while a page is rendered.
magic_live_html <- function(obj, ...) {
  r <- htmltools::renderTags(obj)
  dep_html <- function(d) {
    js <- vapply(d$script, function(s) {
      f <- file.path(d$src$file, if (is.list(s)) s$src else s)
      sprintf("<script src=\"%s\"></script>", base64enc::dataURI(file = f, mime = "application/javascript"))
    }, "")
    css <- vapply(d$stylesheet, function(s) sprintf("<link href=\"%s\" rel=\"stylesheet\" />",
                                                    base64enc::dataURI(file = file.path(d$src$file, s), mime = "text/css")), "")
    paste(c(css, js), collapse = "\n")
  }
  deps <- vapply(htmltools::resolveDependencies(r$dependencies), dep_html, "")
  sprintf("<!doctype html>\n<html>\n<head>\n<meta charset=\"utf-8\">\n</head>\n<body>\n%s\n%s\n</body>\n</html>", r$html, paste(deps, collapse = "\n"))
}
if (!magic_in_report() && isNamespaceLoaded("IRkernel")) {
  for (cls in c("htmlwidget", "shiny.tag", "shiny.tag.list")) registerS3method("repr_html", cls, magic_live_html, envir = asNamespace("repr"))
}
