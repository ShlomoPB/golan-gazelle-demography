# Record headings only; never publish sample rows or metadata values.
files <- unique(system2("git", c("ls-files", "--cached", "--others", "--exclude-standard"), stdout = TRUE))
files <- sort(files[grepl("[.](csv|xlsx)$", files, ignore.case = TRUE) & file.exists(files)])
rows <- lapply(setdiff(files, "DATA_COLUMNS.csv"), function(f) {
  if (!grepl("[.]xlsx$", f, ignore.case = TRUE) && !length(readLines(f, n = 1L, warn = FALSE))) {
    return(data.frame(file = f, sheet = "", position = NA_integer_, column = ""))
  }
  if (grepl("[.]xlsx$", f, ignore.case = TRUE)) {
    sheets <- readxl::excel_sheets(f)
    return(do.call(rbind, lapply(sheets, function(sh) {
      x <- names(readxl::read_excel(f, sheet = sh, n_max = 0, .name_repair = "minimal"))
      if (length(x)) data.frame(file = f, sheet = sh, position = seq_along(x), column = x)
    })))
  }
  x <- names(read.csv(f, nrows = 0, check.names = FALSE))
  utf <- validUTF8(x)
  Encoding(x[utf]) <- "UTF-8"
  x[!utf] <- iconv(x[!utf], from = "windows-1252", to = "UTF-8", sub = "byte")
  if (length(x)) data.frame(file = f, sheet = "", position = seq_along(x), column = x)
})
ans <- do.call(rbind, rows)
write.csv(ans, "DATA_COLUMNS.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat(length(unique(ans$file)), " files; ", nrow(ans), " columns inventoried\n", sep = "")
