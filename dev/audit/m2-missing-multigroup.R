## M2 with missing data and with multiple groups of unequal size
## Null-distribution checks by simulation under the fitted (true) model.
## Results (2026-12-12, 150 replicates unless noted):
##   2PL, J = 8, N = 1000, 20% MCAR, df 20: main mean 51.7, 85% rejected at .05; fixed 19.4, 4%
##   (complete data: 19.3, 1%). Graded 20% MCAR (100 reps): M2* 3.0 (df 3), C2 9.2 (df 9).
##   Two groups N = 300/1500, shared items, df 54: main 51.9; fixed 53.5.
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))

set.seed(4)
J <- 8; a <- matrix(rlnorm(J,.2,.3)); d <- matrix(rnorm(J)); N <- 1000
R <- 150; out <- matrix(NA, R, 3)
for(r in 1:R){
    dat <- simdata(a, d, N, '2PL')
    full <- M2(mirt(dat, 1, verbose = FALSE))$M2
    dat[matrix(runif(N*J) < .2, N)] <- NA
    m <- mirt(dat, 1, verbose = FALSE)
    out[r, ] <- c(full, M2(m)$M2, M2(m)$df)
}
cat('df', out[1,3], ' mean M2 complete:', mean(out[,1]), ' 20% MCAR:', mean(out[,2]), '\n')
cat('var complete:', var(out[,1]), ' MCAR:', var(out[,2]), ' (2df =', 2*out[1,3], ')\n')
cat('rejection at .05 complete:', mean(out[,1] > qchisq(.95, out[1,3])), ' MCAR:', mean(out[,2] > qchisq(.95, out[1,3])), '\n')

## graded
set.seed(5)
J <- 6; a <- matrix(rlnorm(J,.2,.3)); d <- matrix(rnorm(J)); d <- cbind(d, d - 1.2); N <- 1000
R <- 100; out <- matrix(NA, R, 5)
for(r in 1:R){
    dat <- simdata(a, d, N, 'graded')
    dat[matrix(runif(N*J) < .2, N)] <- NA
    m <- mirt(dat, 1, verbose = FALSE)
    a1 <- M2(m, type = 'M2*'); a2 <- M2(m, type = 'C2')
    out[r, ] <- c(a1$M2, a1$df, a2$M2, a2$df, NA)
}
cat('graded 20% MCAR  M2*: df', out[1,2], 'mean', mean(out[,1]), 'reject', mean(out[,1] > qchisq(.95, out[1,2])),
    ' C2: df', out[1,4], 'mean', mean(out[,3]), 'reject', mean(out[,3] > qchisq(.95, out[1,4])), '\n')

## multiple groups (M2 only; the row weighting is now built in)
set.seed(3)
J <- 8; a <- matrix(rlnorm(J,.2,.3)); d <- matrix(rnorm(J))
Ns <- c(300, 1500); group <- rep(c('G1','G2'), Ns)
inv <- c(paste0('Item_', 1:J), 'free_means', 'free_var')
R <- 150; out <- matrix(NA, R, 3)
for(r in 1:R){
    dat <- rbind(simdata(a, d, Ns[1], '2PL'), simdata(a, d, Ns[2], '2PL', mu = .5, sigma = matrix(1.3)))
    m <- multipleGroup(dat, 1, group = group, invariance = inv, verbose = FALSE)
    out[r, ] <- c(M2(m)$M2, NA, M2(m)$df)
}
cat('df', out[1,3], ' mean M2:', mean(out[,1]), '\n')
cat('var:', var(out[,1]), ' (2df =', 2*out[1,3], ')\n')
cat('rejection rate at .05:', mean(out[,1] > qchisq(.95, out[1,3])), '\n')
