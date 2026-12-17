#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
path <- args[1]
cores <- as.integer(args[2])
if (is.na(cores) || cores < 1L) cores <- 1L
pattern_to_avoid <- as.character(args[3])

MAX_CHARS <- 32767L   # Excel's hard per-cell character limit

# Does any cell exceed Excel's limit and need the row-splitting below? Only text columns can.
needs_split <- function(df) {
  for (j in seq_along(df)) {
    x <- df[[j]]
    if (is.character(x) || is.factor(x)) {
      if (any(nchar(as.character(x)) > MAX_CHARS, na.rm = TRUE)) return(TRUE)
    }
  }
  FALSE
}

split_large_cells <- function(df, max_chars = MAX_CHARS) {
  text_cols <- which(vapply(df, function(x) is.character(x) || is.factor(x), logical(1)))
  long <- Reduce(`|`, lapply(text_cols, function(j) { v <- as.character(df[[j]]); !is.na(v) & nchar(v) > max_chars }), rep(FALSE, nrow(df)))
  rows <- which(long)
  if (length(rows) == 0) return(df)
  split_row <- function(row_data) {
    split_rows <- list(row_data)
    for (j in seq_len(ncol(row_data))) {
      cell_content <- as.character(row_data[[j]])
      if (!is.na(cell_content) && nchar(cell_content) > max_chars) {
        starts <- seq(1L, nchar(cell_content), by = max_chars)
        chunks <- substring(cell_content, starts, pmin(starts + max_chars - 1L, nchar(cell_content)))
        split_rows[[1]][[j]] <- chunks[1]
        for (k in seq_along(chunks)[-1]) {
          if (length(split_rows) < k) {
            split_rows[[k]] <- row_data
            split_rows[[k]][-j] <- NA
          }
          split_rows[[k]][[j]] <- chunks[k]
        }
      }
    }
    do.call(rbind, split_rows)
  }
  pieces <- lapply(rows, function(i) split_row(df[i, , drop = FALSE]))
  n_each <- vapply(pieces, nrow, integer(1))
  kept <- setdiff(seq_len(nrow(df)), rows)
  out <- rbind(df[kept, , drop = FALSE], do.call(rbind, pieces))
  out <- out[order(c(kept, rep(rows, n_each)), c(integer(length(kept)), sequence(n_each))), , drop = FALSE]
  rownames(out) <- NULL
  out
}

suppressMessages(library(parallel,quiet = T,warn.conflicts = F))
print("Writing xlsx files...")


files=grep(pattern_to_avoid,list.files(path=path,pattern = "\\.txt$", full.names = TRUE,recursive=T),val=T,invert=T)

process_file <- function(file){
  data <- data.table::fread(file,sep="\t")
  # Check if the table has more than one column
  if (ncol(data) > 1) {
    data <- as.data.frame(data)
    data[is.na(data) | data == ""] <- "-"
    data_final <- if (needs_split(data)) split_large_cells(data) else data
    writexl::write_xlsx(as.data.frame(data_final), paste0(sub("\\.txt$", "", file), ".xlsx"))
    #unlink(file)
  }
}

mclapply(
    mc.cores = cores,
    mc.preschedule = FALSE,
    X = files,
    FUN = process_file
)
