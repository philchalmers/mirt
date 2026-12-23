# Figures for the ?itemtypes help page, saved in man/figures/
#
# Run from the package root with
#   Rscript dev/itemtypes-figures.R

# figure helpers: curves as columns of P, panels side by side
cols <- c("#257de0", "#f47230", "#00b894", "#6a4ce2")
theta <- seq(-4, 4, length.out = 201)
panel <- function(P, main, labels, x = theta){
    P <- as.matrix(P)
    # room above the curves for the legend
    matplot(x, P, type = "l", lwd = 2, lty = seq_len(ncol(P)), col = cols, ylim = c(0, 1.3),
            axes = FALSE, main = main, xlab = expression(theta), ylab = "Probability",
            cex.main = 1, font.main = 1)
    axis(1)
    axis(2, at = seq(0, 1, .2), las = 1)
    legend("top", legend = as.character(labels), lwd = 2, lty = seq_len(ncol(P)), col = cols,
           bty = "n", ncol = 2, cex = .85)
}
panels <- function(n) par(mfrow = c(1, n), mar = c(4.2, 4.2, 2, .5))
softmax <- function(z) exp(z) / rowSums(exp(z))
save_fig <- function(name)
    png(file.path("man", "figures", paste0("itemtypes-", name, ".png")),
        width = 1300, height = 670, res = 180, pointsize = 11)

save_fig("dichotomous")
panels(2)
panel(cbind(plogis(1.5 * theta), .2 + .8 * plogis(1.5 * theta), .2 + .72 * plogis(1.5 * theta)),
      "Asymptotes (g = .2, u = .92)", c("2PL", "3PL", "4PL"))
panel(cbind(plogis(1.5 * theta), plogis(1.5 * theta)^2, plogis(1.5 * theta)^.5,
            1 - exp(-exp(theta))),
      "Asymmetry", c("2PL", "5PL, S = 2", "5PL, S = 0.5", "CLL, b = 0"))
invisible(dev.off())

save_fig("multiple-choice")
panels(2)
p1 <- .2 + .8 * plogis(1.4 * theta)
q <- softmax(cbind(0, .8 * theta + .3, -.6 * theta - .4))
panel(cbind(p1, (1 - p1) * q), "3PLNRM", c("A (key)", "B", "C", "D"))
Z <- exp(cbind(0, 3 * theta + 1.2, 2 * theta + 1.6, 1.2 * theta + .6, .9 * theta))
pk <- exp(c(0, .9, -.2, .3)); pk <- pk / sum(pk)
panel((Z[, -1] + outer(Z[, 1], pk)) / rowSums(Z), "mcm", c("A (key)", "B", "C", "D"))
invisible(dev.off())

save_fig("polytomous")
panels(3)
d <- c(2, 0, -2); lab <- 0:3
PS <- cbind(1, sapply(d, function(x) plogis(1.5 * theta + x)), 0)
panel(PS[, 1:4] - PS[, 2:5], "graded", lab)
panel(softmax(sapply(0:3, function(k) 1.5 * k * theta + c(0, cumsum(d))[k + 1])), "gpcm", lab)
F <- sapply(d, function(x) plogis(1.5 * theta + x))
panel(cbind(1 - F[, 1], F[, 1] * (1 - F[, 2]), F[, 1] * F[, 2] * (1 - F[, 3]),
            F[, 1] * F[, 2] * F[, 3]), "sequential", lab)
invisible(dev.off())

save_fig("unfolding")
panels(2)
hcm <- function(z, r) cosh(r) / (cosh(r) + cosh(z))
panel(cbind(exp(-.5 * (theta - .5)^2), hcm(1.5 * (theta - .5), 2.5)), "Dichotomous",
      c("ideal", "ghcm"))
ggum <- function(a, b, tau){
    M <- 2 * length(tau) + 1; r <- a * abs(theta - b); s <- a * c(0, cumsum(tau))
    num <- sapply(seq_along(s) - 1, function(k) exp(k * r + s[k + 1]) + exp((M - k) * r + s[k + 1]))
    num / rowSums(num)
}
panel(ggum(1.5, .5, c(2, 1.4, .7)), "ggum", 0:3)
invisible(dev.off())
