full_df  <- read.csv("vl_3_f2.csv")
clean_df <- read.csv("vl_3.csv")

period_cols <- setdiff(names(full_df), "ID")

cat("\n=================================================================\n")
cat(sprintf("%s: %s (full, n=%d) vs %s (cleaned, n=%d)\n",
            "Viral load", basename("vl_3_f3.csv"), nrow(full_df),
            basename("vl_3.csv"), nrow(clean_df)))
cat("=================================================================\n")

full_keys  <- key_of(full_df)
clean_keys <- key_of(clean_df)

clean_counts <- table(clean_keys)
remaining <- as.list(clean_counts)

retained <- logical(nrow(full_df))

for (i in seq_len(nrow(full_df))) {
  k <- full_keys[i]
  if (!is.null(remaining[[k]]) && remaining[[k]] > 0) {
    remaining[[k]] <- remaining[[k]] - 1
    retained[i] <- TRUE
  } else {
    retained[i] <- FALSE
  }
}

retained
sum(!retained)
cat(sprintf("Records excluded during cleaning: %d\n", sum(!retained)))

rowSums(!is.na(full_df[, period_cols]))

sapply(seq_len(nrow(full_df)), function(i) {
  vals <- unlist(full_df[i, period_cols])
  vals <- vals[!is.na(vals)]
  length(unique(vals)) == 1 && length(vals) > 1
})


full_vals     <- unlist(full_df[, period_cols]);  full_vals  <- full_vals[!is.na(full_vals)]
clean_vals    <- unlist(clean_df[, period_cols]); clean_vals <- clean_vals[!is.na(clean_vals)]

full_df_cd  <- read.csv("cd_3_f3.csv")
clean_df_cd <- read.csv("cd_3.csv")
period_cols_cd <- setdiff(names(full_df_cd), "ID")
full_vals_cd     <- unlist(full_df_cd[, period_cols_cd]);  full_vals  <- full_vals_cd[!is.na(full_vals_cd)]
clean_vals_cd    <- unlist(clean_df_cd[, period_cols_cd]); clean_vals <- clean_vals_cd[!is.na(clean_vals_cd)]
