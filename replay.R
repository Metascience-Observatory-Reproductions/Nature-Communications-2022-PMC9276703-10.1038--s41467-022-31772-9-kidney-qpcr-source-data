# Regenerate the qPCR fold-change columns of Supplementary Dataset 14 (MOESM17) in base R.
#
#   set.seed(123); z <- rnorm(400)
#   x <- mean + sd * as.numeric(scale(z[(offset + 1):(offset + n)]))   # then round to `decimals`
#
# recipe.csv lists offset, mean, sd (or SEM and k, sd = SEM * sqrt(k)) and decimals of every column.
# Prints a per-sheet count and a final "N of N ..." line; exits non-zero on any mismatch.

pub <- read.csv("Nature-Communications-2022-PMC9276703-10.1038--s41467-022-31772-9-kidney-qpcr-source-data.csv",
                encoding = "UTF-8", stringsAsFactors = FALSE, check.names = FALSE)
rec <- read.csv("recipe.csv", encoding = "UTF-8", stringsAsFactors = FALSE, check.names = FALSE)

set.seed(123)
z <- rnorm(400)

n_ok <- 0; n_all <- 0; bad <- character(0)
per_sheet <- list()
for (i in seq_len(nrow(rec))) {
  r <- rec[i, ]
  cells <- pub[pub$sheet == r$sheet & pub$column == r$column, ]
  cells <- cells[order(cells$row), ]
  n <- nrow(cells)
  sd_t <- if (is.na(r$sd)) r$sem * sqrt(r$k) else r$sd
  w <- z[(r$offset + 1):(r$offset + n)]
  x <- r$mean + sd_t * as.numeric(scale(w))
  if (r$mode == "sorted-shift") {
    x <- sort(x)
    y <- x
    y[n] <- x[n] - x[1]     # largest value gets the amount the smallest is raised by
    y[1] <- 0               # smallest (negative) value published as 0
    x <- y
  }
  ok <- abs(as.numeric(cells$published) - x) <= 0.5 * 10^(-r$decimals) + 1e-12
  n_ok <- n_ok + sum(ok); n_all <- n_all + n
  per_sheet[[r$sheet]] <- c(per_sheet[[r$sheet]], ok)
  if (!all(ok)) bad <- c(bad, paste(r$sheet, r$column, paste(cells$cell[!ok], collapse = ",")))
}
for (s in names(per_sheet)) cat(sprintf("%-18s %3d of %3d cells reproduced\n", s, sum(per_sheet[[s]]), length(per_sheet[[s]])))
for (b in bad) cat("MISMATCH", b, "\n")
cat(sprintf("%d of %d cells reproduced at the printed precision (seed 123, R rnorm stream, %d columns in %d sheets)\n",
            n_ok, n_all, nrow(rec), length(per_sheet)))
if (n_ok != n_all) quit(status = 1)
