# Replay the seed-42 titers of Additional file 4 in base R.
#
# R's own set.seed(42) gives a different stream. The titers follow NumPy's RandomState(42),
# which is the Mersenne Twister started with init_genrand(42). R uses the same Mersenne
# Twister, so loading that state (mt19937_seed42_state.txt: 624 words, then a final 1) into
# .Random.seed makes R produce the same 32-bit words. runif() returns word / 2^32, so the words
# are recovered exactly, and NumPy's 53-bit double is (a * 2^26 + b) / 2^53 with
# a = word1 %/% 32 and b = word2 %/% 64.
#
# Run: Rscript replay.R    (reads elisa_dataset.csv and blocks.csv)

words <- scan("mt19937_seed42_state.txt", quiet = TRUE)[1:624]
signed <- ifelse(words >= 2^31, words - 2^32, words)
RNGkind("Mersenne-Twister")
.Random.seed <- c(10403L, 624L, as.integer(signed))

pool_size <- 1200
w <- runif(2 * pool_size) * 2^32
a <- w[seq(1, 2 * pool_size, by = 2)] %/% 32
b <- w[seq(2, 2 * pool_size, by = 2)] %/% 64
u <- (a * 67108864 + b) / 9007199254740992
pool <- 230 + 1170 * u

round_half_up <- function(x, places) floor(x * 10^places + 0.5 + 1e-9) / 10^places

data <- read.csv("elisa_dataset.csv", check.names = FALSE, stringsAsFactors = FALSE)
blocks <- read.csv("blocks.csv")
ok_titer <- 0; ok_sp <- 0; ok_abs <- 0; n <- 0
for (i in seq_len(nrow(blocks))) {
  for (j in 0:(blocks$n_rows[i] - 1)) {
    row <- data[data$file_row == blocks$first_file_row[i] + j, ]
    titer <- round(pool[blocks$first_pool_position[i] + j + 1])
    sp <- round_half_up(10^((log10(titer) - 3.36) / 1.09), 3)
    absorbance <- round_half_up(0.038 + 0.683 * sp, 3)
    ok_titer <- ok_titer + (row$Antibody_Titer == titer)
    ok_sp <- ok_sp + (abs(row[["S/P ratio"]] - sp) < 1e-9)
    ok_abs <- ok_abs + (abs(row$Abs - absorbance) < 1e-9)
    n <- n + 1
  }
}
cat(sprintf("Antibody_Titer %d of %d, S/P ratio %d of %d, Abs %d of %d reproduced\n",
            ok_titer, n, ok_sp, n, ok_abs, n))
cat(sprintf("%d of %d cells reproduced in R (titer, S/P ratio and Abs of %d rows).\n",
            ok_titer + ok_sp + ok_abs, 3 * n, n))
if (ok_titer + ok_sp + ok_abs != 3 * n) quit(status = 1)
