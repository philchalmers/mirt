# Simulations behind the prior recommendations in the ?itemtypes help page
#
# Run one part at a time from the package root, e.g.,
#   Rscript dev/itemtypes-prior-simulations.R asymptotes 4
# where the arguments are the part (asymptotes, offcentre, mcm, or fivepl) and the number of
# cores. Each part prints the averages quoted on the help page. 'asymptotes' takes about 5
# minutes on 4 cores, and the others 1-2 minutes.

library(mirt)
library(parallel)
args <- commandArgs(trailingOnly = TRUE)
part <- args[1]
cores <- if(length(args) > 1) as.integer(args[2]) else 1L

rmse <- function(x, y) sqrt(mean((x - y)^2))
theta <- seq(-3, 3, .1)
w <- dnorm(theta) / sum(dnorm(theta))
run <- function(n, fun)
    do.call(rbind, mclapply(seq_len(n), fun, mc.cores = cores, mc.preschedule = FALSE))

fit_asymptotes <- function(dat, model, prior, a, b, g, u){
    J <- ncol(dat)
    syntax <- paste0('F = 1-', J, '\n', prior)
    mod <- suppressWarnings(mirt(dat, mirt.model(syntax), model, verbose = FALSE,
                                 technical = list(NCYCLES = 2000)))
    cf <- coef(mod, simplify = TRUE)$items
    curve <- function(j, a, d, g, u) g[j] + (u[j] - g[j]) * plogis(a[j] * theta + d[j])
    err <- sapply(seq_len(J), function(j)
        sum(w * (curve(j, cf[, 'a1'], cf[, 'd'], cf[, 'g'], cf[, 'u']) -
                     curve(j, a, -a * b, g, u))^2))
    data.frame(converged = extract.mirt(mod, 'converged'),
               g = rmse(cf[, 'g'], g), u = rmse(cf[, 'u'], u), a = rmse(cf[, 'a1'], a),
               b = rmse(-cf[, 'd'] / cf[, 'a1'], b), g_at_zero = mean(cf[, 'g'] < .02),
               mean_g = mean(cf[, 'g']), a_bias = mean(cf[, 'a1'] - a), curve = sqrt(mean(err)))
}

if(part == 'asymptotes'){
    # 3PL and 4PL with 20 items; medians are used for the slopes as single estimates can explode
    J <- 20
    cond <- expand.grid(r = 1:20, N = c(500, 1000, 2500), model = c('3PL', '4PL'),
                        stringsAsFactors = FALSE)
    res <- run(nrow(cond), function(i){
        r <- cond$r[i]; N <- cond$N[i]; model <- cond$model[i]
        set.seed(1000 * r + N)
        a <- rlnorm(J, .2, .3); b <- rnorm(J); g <- runif(J, .12, .28)
        u <- if(model == '4PL') runif(J, .88, .99) else rep(1, J)
        dat <- simdata(a, -a * b, N, 'dich', guess = g, upper = u)
        upper <- function(x) if(model == '4PL') x else ''
        priors <- c(none = '',
                    asymptotes = paste0('PRIOR = (1-20, g, norm, -1.4, .5)',
                                        upper(', (1-20, u, norm, 3, .5)')),
                    expbeta = paste0('PRIOR = (1-20, g, expbeta, 5, 17)',
                                     upper(', (1-20, u, expbeta, 17, 2)')),
                    asymptotes_slopes = paste0('PRIOR = (1-20, g, norm, -1.4, .5), ',
                                               '(1-20, a1, lnorm, .2, .5)',
                                               upper(', (1-20, u, norm, 3, .5)')))
        do.call(rbind, lapply(names(priors), function(p)
            cbind(model, N, prior = p, fit_asymptotes(dat, model, priors[[p]], a, b, g, u))))
    })
    print(aggregate(cbind(converged, g, u, b, g_at_zero, curve) ~ prior + N + model, res, mean),
          digits = 2)
    print(aggregate(a ~ prior + N + model, res, median), digits = 2)
}

if(part == 'offcentre'){
    # true asymptotes of .05, but priors centred at .20
    J <- 20
    priors <- c(none = '', narrow = 'PRIOR = (1-20, g, norm, -1.4, .5)',
                wide = 'PRIOR = (1-20, g, norm, -1.4, 1)')
    res <- run(12, function(r){
        set.seed(r)
        a <- rlnorm(J, .2, .3); b <- rnorm(J); g <- rep(.05, J)
        dat <- simdata(a, -a * b, 1000, 'dich', guess = g)
        do.call(rbind, lapply(names(priors), function(p)
            cbind(prior = p, fit_asymptotes(dat, '3PL', priors[[p]], a, b, g, rep(1, J)))))
    })
    print(aggregate(cbind(mean_g, g, b, a_bias) ~ prior, res, mean), digits = 2)
}

# put a prior on the free parameters whose name matches 'pattern'
add_prior <- function(sv, pattern, type, p1, p2){
    pick <- grepl(pattern, sv$parname) & sv$est
    sv$prior.type[pick] <- type
    sv$prior_1[pick] <- p1
    sv$prior_2[pick] <- p2
    sv
}

compare_priors <- function(r, itemtype, J, K, generate, priors, N = 1000, prepare = identity){
    set.seed(r * 100 + N)
    key <- rep(1, J)
    Theta <- matrix(rnorm(N))
    dat0 <- replicate(J, rep_len(1:K, 60))
    colnames(dat0) <- paste0('I', 1:J)
    true <- generate(mirt(dat0, 1, itemtype, key = key, pars = 'values'))
    gen <- mirt(dat0, 1, itemtype, key = key, pars = true, TOL = NaN, verbose = FALSE,
                calcNull = FALSE)
    dat <- simdata(model = gen, Theta = Theta, N = N)
    colnames(dat) <- colnames(dat0)
    sv <- prepare(mirt(dat, 1, itemtype, key = key, pars = 'values'))
    do.call(rbind, lapply(names(priors), function(p){
        time <- system.time(
            mod <- suppressWarnings(mirt(dat, 1, itemtype, key = key, pars = priors[[p]](sv),
                                         verbose = FALSE, calcNull = FALSE,
                                         technical = list(NCYCLES = 500))))[['elapsed']]
        est <- mod2values(mod)
        pick <- est$est & est$item != 'GROUP'
        err <- sapply(1:J, function(j)
            mean(colSums(w * (probtrace(extract.item(mod, j), matrix(theta)) -
                                  probtrace(extract.item(gen, j), matrix(theta)))^2)))
        data.frame(prior = p, converged = extract.mirt(mod, 'converged'),
                   parameters = rmse(est$value[pick], true$value[pick]),
                   median_error = median(abs(est$value[pick] - true$value[pick])),
                   curve = sqrt(mean(err)),
                   r_theta = cor(fscores(mod, verbose = FALSE)[, 1], Theta[, 1]), time)
    }))
}

if(part == 'mcm'){
    # 8 four-option items
    generate <- function(sv){
        draw <- function(pattern, fun){
            pick <- grepl(pattern, sv$parname) & sv$est
            sv$value[pick] <<- fun(sum(pick))
        }
        draw('^a1', function(n) rlnorm(n, -1, .2))
        draw('^ak', function(n) runif(n, .5, 3))
        draw('^d', function(n) rnorm(n, .3, .7))
        draw('^t', function(n) rnorm(n, 0, .4))
        sv
    }
    td <- function(sv) add_prior(add_prior(sv, '^t', 'norm', 0, 1), '^d', 'norm', 0, 2)
    slopes <- function(sv)
        add_prior(add_prior(td(sv), '^ak', 'norm', 2, 1.5), '^a1', 'lnorm', -1.2, .5)
    res <- run(8, function(r)
        compare_priors(r, 'mcm', 8, 4, generate, list(none = identity, t_d = td, all = slopes)))
    print(aggregate(. ~ prior, res, mean), digits = 2)
}

if(part == 'fivepl'){
    # 5PL with the asymptotes fixed to 0 and 1
    fix <- function(sv){
        sv$value[sv$parname == 'g'] <- 0
        sv$value[sv$parname == 'u'] <- 1
        sv$est[sv$parname %in% c('g', 'u')] <- FALSE
        sv
    }
    generate <- function(sv){
        sv <- fix(sv)
        J <- sum(sv$parname == 'a1')
        sv$value[sv$parname == 'a1'] <- rlnorm(J, .3, .2)
        sv$value[sv$parname == 'd'] <- rnorm(J)
        sv$value[sv$parname == 'logS'] <- rnorm(J, 0, .4)
        sv
    }
    res <- run(20, function(r)
        compare_priors(r, '5PL', 10, 2, generate, prepare = fix,
                       list(none = identity, logS = function(sv) add_prior(sv, '^logS', 'norm', 0, .5))))
    print(aggregate(. ~ prior, res, mean), digits = 2)
}
