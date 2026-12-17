# Step 09g: tables for the journal -----------------------------------------------------------------------------------
# The tables of outputs/tables (steps 09a and 09e) as the journal asks for them: an Excel workbook for the main-text
# tables and one for the supplementary tables, a sheet per table, and the same tables in one Markdown file for
# reading. A sheet holds the table number and its short title (lookups/figure_numbers.csv), the header, the body and,
# under it, the Note and the footnotes. The captions stay in the manuscript.
# What a table shows is set by three lookups, not by code per table:
#   journal_tables.csv    per table: the columns whose values group the rows under spanning rows (one level per
#                         column, in order), and the Note; {{name}} in a Note is filled from outputs/ms_numbers.csv,
#                         {{name:2}} with 2 decimals
#   journal_columns.csv   per table and CSV column: its position (empty: not shown), its header as printed, the
#                         header spanning it and its neighbours ({column}: the columns are repeated for each value of
#                         that column, under its printed name), how its values are named (terms: journal_terms.csv;
#                         predictor, metric: lookups/labels.csv, lookups/vec_metrics.csv; taxon: as they are, with
#                         the notes of lookups/taxon_names.csv as footnotes), how it is printed (text, italic,
#                         integer, decimals, significant, plain: significant digits without trailing zeros, yes_no)
#                         with how many digits, and a footnote on its header
#   journal_terms.csv     per CSV column, the words printed for its codes; a code without words is printed as it is
# Numbers are printed with a fixed number of decimals or of significant digits per column (the digits of a whole
# number are always kept: 1024, not 1020), a leading zero, a true minus sign, and a space between thousands from
# 10 000 on (the style of Canadian Science Publishing; the journal's instructions set none). In the workbooks numbers
# stay numbers: rounded, with a number format. Footnotes are marked with the journal's symbols, in its order.
# Writes: outputs/tables/journal/tables_main_text.xlsx, tables_supplementary.xlsx, tables.md

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("09g_tables_journal")

FOOTNOTE_SYMBOLS <- c("*", "†", "‡", "§", "‖", "¶", "#")     # the journal's order (its "||" as one sign)
MINUS <- "\u2212"
THOUSANDS_MARK <- "\u00a0"     # a no-break space, in the Markdown file; the workbooks have it in the number format
FORMATS <- c("text", "italic", "integer", "decimals", "significant", "plain", "yes_no")
NUMBER_FORMATS <- c("integer", "decimals", "significant", "plain")

journal_tables <- read_csv(file.path(pub_dir, "lookups", "journal_tables.csv"), col_types = cols(.default = "c"))
journal_columns <- read_csv(file.path(pub_dir, "lookups", "journal_columns.csv"),
                            col_types = cols(.default = "c", order = "i", digits = "i"))
journal_terms <- read_csv(file.path(pub_dir, "lookups", "journal_terms.csv"), col_types = cols(.default = "c"))
unknown_formats <- setdiff(journal_columns$format, FORMATS)
if (length(unknown_formats) > 0) stop("lookups/journal_columns.csv: unknown format ", unknown_formats[1])

numbers_file <- path_out("ms_numbers.csv")
ms_numbers <- if (file.exists(numbers_file)) read_csv(numbers_file, col_types = cols(.default = "c")) else NULL

# Community metrics as the figures name them: the family, or "Total density" and "Total richness"
metric_names <- ifelse(community_lookup$family == "Community Total", paste("Total", tolower(community_lookup$type)),
                       community_lookup$family)
names(metric_names) <- community_lookup$metric

# ---- Printing of values -------------------------------------------------------------------------------------------
# The decimals of each value: `digits` decimals, or `digits` significant digits with the digits of a whole number
# always kept
value_decimals <- function(x, print_as, digits) {
  if (print_as == "decimals") return(rep(digits, length(x)))
  if (print_as == "integer") return(rep(0L, length(x)))
  rounded <- signif(x, digits)
  decimals <- digits - 1 - floor(log10(abs(rounded)))
  decimals[!is.finite(decimals) | decimals < 0] <- 0
  decimals <- as.integer(decimals)
  if (print_as == "plain") {
    # without trailing zeros (settings, not measurements): the fewest decimals that print the same number
    for (i in which(decimals > 0)) {
      while (decimals[i] > 0 && round(x[i], decimals[i] - 1) == round(x[i], decimals[i])) {
        decimals[i] <- decimals[i] - 1L
      }
    }
  }
  decimals
}

# Numbers as text: rounded, with a leading zero, a true minus sign and, from 10 000 on, a space between thousands
number_text <- function(x, decimals) {
  rounded <- round(x, decimals)
  printed <- sprintf("%.*f", decimals, abs(rounded))
  large <- !is.na(rounded) & abs(rounded) >= 10000
  whole <- sub("[.].*$", "", printed[large])
  fraction <- sub("^[0-9]*", "", printed[large])
  # a mark before every group of three digits that ends the whole number
  printed[large] <- paste0(gsub("(?<=[0-9])(?=([0-9]{3})+$)", THOUSANDS_MARK, whole, perl = TRUE), fraction)
  negative <- !is.na(rounded) & rounded < 0
  printed[negative] <- paste0(MINUS, printed[negative])
  printed[is.na(rounded)] <- ""
  printed
}

# The Excel number format with `decimals` decimals: a true minus sign or, in a column without negative values that
# reaches 10 000, a space between thousands from 10 000 on
excel_format <- function(decimals, grouped) {
  plain <- if (decimals == 0) "0" else paste0("0.", strrep("0", decimals))
  if (grouped) return(paste0("[>=1000000]#\\ ###\\ ##", plain, ";[>=10000]#\\ ##", plain, ";", plain))
  paste0(plain, ";\"", MINUS, "\"", plain)
}

# Values as printed: the words of journal_terms.csv for the codes of `column`, the short labels of predictors, the
# names of community metrics, or the values as they are
printed_values <- function(values, named_by, column) {
  values <- as.character(values)
  if (is.na(named_by)) return(values)
  if (named_by == "terms") {
    words <- journal_terms[journal_terms$column == column, ]
    i <- match(values, words$value)
    return(ifelse(is.na(i), values, words$printed[i]))
  }
  if (named_by == "predictor") return(short_label(values))
  if (named_by == "metric") return(unname(ifelse(values %in% names(metric_names), metric_names[values], values)))
  values
}

footnote_symbol <- function(k) {
  n_symbols <- length(FOOTNOTE_SYMBOLS)
  strrep(FOOTNOTE_SYMBOLS[(k - 1) %% n_symbols + 1], (k - 1) %/% n_symbols + 1)
}

# The Note with its {{name}} placeholders filled from outputs/ms_numbers.csv: as the text prints the number, or with
# the decimals asked for ({{name:2}}: with 2 decimals)
fill_numbers <- function(note) {
  if (is.na(note)) return("")
  placeholders <- unique(regmatches(note, gregexpr("[{][{][^}]+[}][}]", note))[[1]])
  for (placeholder in placeholders) {
    parts <- strsplit(gsub("[{}]", "", placeholder), ":", fixed = TRUE)[[1]]
    position <- match(parts[1], ms_numbers$name)
    value <- ms_numbers$value[position]
    if (length(value) == 0 || is.na(value)) {
      log_msg("Note: ", placeholder, " is not in outputs/ms_numbers.csv (step 09f), left as it is")
      next
    }
    as_number <- suppressWarnings(as.numeric(value))
    if (length(parts) == 2) {
      value <- number_text(as_number, as.integer(parts[2]))
    } else if (!is.null(ms_numbers$printed) && !is.na(ms_numbers$printed[position])) {
      value <- ms_numbers$printed[position]
    } else if (!is.na(as_number) && as_number == round(as_number)) {
      value <- number_text(as_number, 0L)
    }
    note <- gsub(placeholder, value, note, fixed = TRUE)
  }
  note
}

display_number <- function(number) sub("^Table", "Table ", number)

# ---- One table as printed -----------------------------------------------------------------------------------------
# d: the table file. Returns the header and the headers spanning it, the rows (kind 0: data; 1 and 2: the spanning
# rows of the first and second grouping column, with their label), the text and the rounded number of every cell
# with its decimals, the formats of the columns, the Note and the footnotes.
build_table <- function(d, number, title_text) {
  setup <- journal_tables[journal_tables$table == number, ]
  all_columns <- journal_columns[journal_columns$table == number, ]
  if (nrow(all_columns) == 0) stop(number, ": no columns in lookups/journal_columns.csv")
  missing_columns <- setdiff(all_columns$column, names(d))
  if (length(missing_columns) > 0) {
    stop(number, ": in lookups/journal_columns.csv but not in the table file: ",
         paste(missing_columns, collapse = ", "))
  }
  unlisted <- setdiff(names(d), all_columns$column)
  if (length(unlisted) > 0) {
    log_msg(number, ": not in lookups/journal_columns.csv, so not shown: ", paste(unlisted, collapse = ", "))
  }
  shown <- all_columns[!is.na(all_columns$order), ]
  shown <- shown[order(shown$order), ]
  row_groups <- if (nrow(setup) == 0 || is.na(setup$rows_by)) character(0) else strsplit(setup$rows_by, " ")[[1]]

  # rows grouped by the grouping columns (groups in the order they first appear), the file's order kept within
  sort_keys <- list()
  for (column in row_groups) sort_keys[[column]] <- match(d[[column]], unique(d[[column]]))
  sort_keys[["file order"]] <- seq_len(nrow(d))
  d <- d[do.call(order, unname(sort_keys)), ]

  # columns repeated for each value of a column ({column}): a row per value of the other shown columns
  is_spread <- grepl("^[{].*[}]$", shown$group)
  if (any(is_spread)) {
    spread_by <- sub("^[{](.*)[}]$", "\\1", shown$group[is_spread][1])
    fixed <- shown[!is_spread, ]
    spread <- shown[is_spread, ]
    key_columns <- unique(c(row_groups, fixed$column))
    row_key <- do.call(paste, c(unname(as.list(d[key_columns])), sep = "\r"))
    keys <- unique(row_key)
    wide <- d[match(keys, row_key), key_columns]
    spread_values <- unique(d[[spread_by]])
    spread_names <- printed_values(spread_values, all_columns$value_names[match(spread_by, all_columns$column)],
                                   spread_by)
    spread_columns <- list()
    for (k in seq_along(spread_values)) {
      at <- match(paste(keys, spread_values[k], sep = "\r"), paste(row_key, d[[spread_by]], sep = "\r"))
      for (j in seq_len(nrow(spread))) {
        wide_name <- paste0(spread$column[j], "@", spread_values[k])
        wide[[wide_name]] <- d[[spread$column[j]]][at]
        spread_columns[[wide_name]] <- mutate(spread[j, ], column = wide_name, group = spread_names[k])
      }
    }
    shown <- bind_rows(fixed, bind_rows(spread_columns))
    d <- wide
  }

  n_col <- nrow(shown)
  cell_text <- matrix("", nrow(d), n_col)
  cell_value <- matrix(NA_real_, nrow(d), n_col)
  cell_decimals <- matrix(0L, nrow(d), n_col)
  is_number <- shown$format %in% NUMBER_FORMATS
  grouped <- rep(FALSE, n_col)
  header <- shown$header
  footnotes <- character(0)                 # the footnote of each symbol, in order
  for (j in seq_len(n_col)) {
    values <- d[[shown$column[j]]]
    if (!is.na(shown$footnote[j])) {
      footnotes <- c(footnotes, shown$footnote[j])
      header[j] <- paste0(header[j], footnote_symbol(length(footnotes)))
    }
    if (is_number[j]) {
      decimals <- value_decimals(values, shown$format[j], shown$digits[j])
      cell_value[, j] <- round(values, decimals)
      cell_decimals[, j] <- decimals
      cell_text[, j] <- number_text(values, decimals)
      grouped[j] <- any(abs(values) >= 10000, na.rm = TRUE) && all(values >= 0, na.rm = TRUE)
    } else if (shown$format[j] == "yes_no") {
      cell_text[, j] <- ifelse(is.na(values), "", ifelse(as.logical(values), "yes", "no"))
    } else {
      printed <- printed_values(values, shown$value_names[j], shown$column[j])
      cell_text[, j] <- ifelse(is.na(printed), "", printed)
    }
    # the notes of the taxa (lookups/taxon_names.csv) as footnotes, as sentences, numbered in the order of the rows
    if (shown$value_names[j] %in% "taxon") {
      notes <- taxon_names$note[match(values, taxon_names$name)]
      notes <- ifelse(is.na(notes), NA, paste0(toupper(substr(notes, 1, 1)), substring(notes, 2), "."))
      for (note in unique(notes[!is.na(notes)])) {
        if (!note %in% footnotes) footnotes <- c(footnotes, note)
        at <- which(notes == note)
        cell_text[at, j] <- paste0(cell_text[at, j], footnote_symbol(match(note, footnotes)))
      }
    }
  }

  # a spanning row wherever the value of a grouping column changes (or that of a column before it)
  row_kind <- integer(0)
  row_label <- character(0)
  source_row <- integer(0)
  previous <- rep(NA_character_, length(row_groups))
  for (i in seq_len(nrow(d))) {
    changed <- i == 1
    for (level in seq_along(row_groups)) {
      value <- as.character(d[[row_groups[level]]][i])
      changed <- changed || !identical(value, previous[level])
      if (changed) {
        named_by <- all_columns$value_names[match(row_groups[level], all_columns$column)]
        row_kind <- c(row_kind, level)
        row_label <- c(row_label, printed_values(value, named_by, row_groups[level]))
        source_row <- c(source_row, NA_integer_)
        previous[level] <- value
      }
    }
    row_kind <- c(row_kind, 0L)
    row_label <- c(row_label, "")
    source_row <- c(source_row, i)
  }
  cell_text <- cell_text[source_row, , drop = FALSE]
  cell_text[is.na(cell_text)] <- ""
  cell_text[row_kind > 0, 1] <- row_label[row_kind > 0]

  list(number = number, title = title_text, header = header,
       spanner = ifelse(is.na(shown$group), "", shown$group), italic = shown$format == "italic",
       is_number = is_number, grouped = grouped, kind = row_kind, text = cell_text,
       value = cell_value[source_row, , drop = FALSE], decimals = cell_decimals[source_row, , drop = FALSE],
       note = fill_numbers(setup$note[1]), footnotes = footnotes)
}

# ---- Markdown -----------------------------------------------------------------------------------------------------
# Cell text safe in a Markdown table
markdown_cells <- function(x) gsub("([*|])", "\\\\\\1", x)

markdown_table <- function(tab) {
  header <- ifelse(tab$spanner == "", tab$header, paste0(tab$spanner, ": ", tab$header))
  out <- c(paste0("## ", display_number(tab$number), ". ", tab$title), "",
           paste0("| ", paste(markdown_cells(header), collapse = " | "), " |"),
           paste0("|", paste(ifelse(tab$is_number, "---:", ":---"), collapse = "|"), "|"))
  for (i in seq_along(tab$kind)) {
    cells <- markdown_cells(tab$text[i, ])
    if (tab$kind[i] == 1) cells[1] <- paste0("**", cells[1], "**")
    if (tab$kind[i] == 2) cells[1] <- paste0("*", cells[1], "*")
    if (tab$kind[i] == 0) {
      in_italics <- tab$italic & cells != ""
      cells[in_italics] <- paste0("*", cells[in_italics], "*")
    }
    out <- c(out, paste0("| ", paste(cells, collapse = " | "), " |"))
  }
  out <- c(out, "", paste0("*Note:* ", tab$note))
  for (k in seq_along(tab$footnotes)) {
    out <- c(out, "", paste0(markdown_cells(footnote_symbol(k)), " ", tab$footnotes[k]))
  }
  c(out, "")
}

# ---- Excel --------------------------------------------------------------------------------------------------------
STYLE_TITLE <- openxlsx::createStyle(textDecoration = "bold")
STYLE_SPANNER <- openxlsx::createStyle(halign = "center", border = "bottom")
STYLE_HEADER <- openxlsx::createStyle(wrapText = TRUE, valign = "bottom", border = "TopBottom")
STYLE_GROUP <- list(openxlsx::createStyle(textDecoration = "bold"), openxlsx::createStyle(textDecoration = "italic"))
STYLE_ITALIC <- openxlsx::createStyle(textDecoration = "italic")
STYLE_WRAP <- openxlsx::createStyle(wrapText = TRUE, valign = "top")
STYLE_LAST_ROW <- openxlsx::createStyle(border = "bottom")

write_sheet <- function(wb, tab) {
  sheet <- display_number(tab$number)
  n_col <- length(tab$header)
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, paste0(sheet, ". ", tab$title), startRow = 1, startCol = 1)
  openxlsx::addStyle(wb, sheet, STYLE_TITLE, rows = 1, cols = 1)
  header_row <- 2

  # headers spanning several columns: one merged cell per run of equal headers
  if (any(tab$spanner != "")) {
    spanner_cells <- ifelse(tab$spanner == "", NA, tab$spanner)
    spanner_cells[c(FALSE, tab$spanner[-1] == tab$spanner[-n_col])] <- NA      # only the first cell of a run
    openxlsx::writeData(wb, sheet, as.data.frame(matrix(spanner_cells, nrow = 1)), startRow = header_row,
                        colNames = FALSE)
    run_start <- 1
    for (j in seq_len(n_col)) {
      run_ends <- j == n_col || tab$spanner[j + 1] != tab$spanner[j]
      if (!run_ends) next
      if (tab$spanner[j] != "") {
        if (j > run_start) openxlsx::mergeCells(wb, sheet, cols = run_start:j, rows = header_row)
        openxlsx::addStyle(wb, sheet, STYLE_SPANNER, rows = header_row, cols = run_start:j, stack = TRUE)
      }
      run_start <- j + 1
    }
    header_row <- header_row + 1
  }
  openxlsx::writeData(wb, sheet, as.data.frame(matrix(tab$header, nrow = 1)), startRow = header_row, colNames = FALSE)
  openxlsx::addStyle(wb, sheet, STYLE_HEADER, rows = header_row, cols = seq_len(n_col), stack = TRUE)

  # the body: numbers as numbers, text as text; the labels of the spanning rows over the whole width
  cells <- data.frame(row.names = seq_along(tab$kind))
  for (j in seq_len(n_col)) {
    if (tab$is_number[j]) {
      cells[[paste0("column_", j)]] <- tab$value[, j]
    } else {
      cells[[paste0("column_", j)]] <- ifelse(tab$text[, j] == "", NA, tab$text[, j])
    }
  }
  cells[tab$kind > 0, ] <- NA
  openxlsx::writeData(wb, sheet, cells, startRow = header_row + 1, colNames = FALSE)
  for (i in which(tab$kind > 0)) {
    openxlsx::writeData(wb, sheet, tab$text[i, 1], startRow = header_row + i, startCol = 1)
    if (n_col > 1) openxlsx::mergeCells(wb, sheet, cols = seq_len(n_col), rows = header_row + i)
    openxlsx::addStyle(wb, sheet, STYLE_GROUP[[tab$kind[i]]], rows = header_row + i, cols = 1, stack = TRUE)
  }
  data_rows <- which(tab$kind == 0)
  for (j in which(tab$is_number)) {
    for (decimals in unique(tab$decimals[data_rows, j])) {
      at <- data_rows[tab$decimals[data_rows, j] == decimals]
      number_style <- openxlsx::createStyle(numFmt = excel_format(decimals, tab$grouped[j]))
      openxlsx::addStyle(wb, sheet, number_style, rows = header_row + at, cols = j, stack = TRUE)
    }
  }
  for (j in which(!tab$is_number)) {
    openxlsx::addStyle(wb, sheet, STYLE_WRAP, rows = header_row + data_rows, cols = j, stack = TRUE)
    if (tab$italic[j]) {
      openxlsx::addStyle(wb, sheet, STYLE_ITALIC, rows = header_row + data_rows, cols = j, stack = TRUE)
    }
  }
  last_row <- header_row + length(tab$kind)
  openxlsx::addStyle(wb, sheet, STYLE_LAST_ROW, rows = last_row, cols = seq_len(n_col), stack = TRUE)

  # column widths (in characters) from the longest cell, headers wrapped
  widths <- numeric(n_col)
  for (j in seq_len(n_col)) {
    longest <- max(nchar(c(tab$text[data_rows, j], "")))
    widths[j] <- min(max(longest, min(nchar(tab$header[j]), 14), 6) + 2, 45)
  }
  openxlsx::setColWidths(wb, sheet, cols = seq_len(n_col), widths = widths)

  # the Note and the footnotes, each over the whole width, high enough for its text
  closing <- paste0("Note: ", tab$note)
  for (k in seq_along(tab$footnotes)) closing <- c(closing, paste0(footnote_symbol(k), " ", tab$footnotes[k]))
  for (k in seq_along(closing)) {
    at <- last_row + 1 + k
    openxlsx::writeData(wb, sheet, closing[k], startRow = at, startCol = 1)
    if (n_col > 1) openxlsx::mergeCells(wb, sheet, cols = seq_len(n_col), rows = at)
    openxlsx::addStyle(wb, sheet, STYLE_WRAP, rows = at, cols = 1, stack = TRUE)
    openxlsx::setRowHeights(wb, sheet, rows = at, heights = 15 * ceiling(1.15 * nchar(closing[k]) / sum(widths)))
  }
}

# ---- The tables ---------------------------------------------------------------------------------------------------
# every table of lookups/figure_numbers.csv: the main-text tables, then the supplementary tables, in number order
table_list <- figure_numbers[grepl("^\\^table_", figure_numbers$pattern), ]
table_list$name <- gsub("[$^]", "", table_list$pattern)
table_list <- table_list[order(grepl("^TableS", table_list$number), as.numeric(gsub("[^0-9]", "", table_list$number)),
                               table_list$number), ]
printed_tables <- list()
for (k in seq_len(nrow(table_list))) {
  number <- table_list$number[k]
  csv_file <- table_file(table_list$name[k])
  if (!file.exists(csv_file)) {
    log_msg(number, ": ", basename(csv_file), " not found (the step that writes it has not run), left out")
    next
  }
  d <- read_csv(csv_file, show_col_types = FALSE, guess_max = 1e5)
  printed_tables[[number]] <- build_table(d, number, table_list$item[k])
}

is_supplementary <- grepl("^TableS", names(printed_tables))
for (part in c("main_text", "supplementary")) {
  wb <- openxlsx::createWorkbook()
  for (tab in printed_tables[is_supplementary == (part == "supplementary")]) write_sheet(wb, tab)
  openxlsx::saveWorkbook(wb, path_out("tables", "journal", paste0("tables_", part, ".xlsx")), overwrite = TRUE)
}

md_lines <- c("# Tables for the journal", "",
              "The tables of tables_main_text.xlsx and tables_supplementary.xlsx (step 09g), for reading. Headers that",
              "span several columns are joined to the header of each column (spanning header: header).", "")
for (tab in printed_tables) md_lines <- c(md_lines, markdown_table(tab))
connection <- file(path_out("tables", "journal", "tables.md"), open = "wb")
writeLines(enc2utf8(md_lines), connection, sep = "\n", useBytes = TRUE)
close(connection)
log_msg("---- step 09g finished: ", length(printed_tables), " tables (main text ", sum(!is_supplementary),
        ", supplementary ", sum(is_supplementary), ")")
