###############################################################################
# Data analyses for "Measures and Models of Non-Monotonic Dependence"
# (McNeil, Neslehova and Smith), Sections 1 and 5.
#
# Four simulated datasets (n = 200 each) are analysed with the Legendre basis
# correlation matrices of order N = 6:
#   1. X ~ N(0,1),      Y = X^2 + eps                      (u-shaped, one turning point)
#   2. X ~ N(0,1),      Y = +/- (X^2 + |Z|)                (v-symmetric, two branches)
#   3. circular pattern X = cos(t)(1+e), Y = sin(t)(1+e)
#   4. X ~ U(-1.5,1.5), Y = -((X^2 - 1)^2 + 0.25 eps)      (m-shaped, three turning points)
# For each dataset we (i) estimate the basis correlation matrix, (ii) extract the
# maximizing pair (g_N, h_N) by singular value decomposition, and (iii) fit a copula
# by stochastic inversion, either to the udp-transformed pseudo-sample (Approach 1)
# or with smooth parametric udp functions (Approach 2).
#
# Packages: udp, basiscor, copula, corrplot (developed with basiscor 1.1.5).
# Usage:    run from the directory containing this script:  Rscript data_analyses.R
#           Figures go to ./Figures (change with the environment variable NMD_FIGDIR).
# Output:   figures nonmonpic4, chessboards4, basisexpansions4, estimationdata4 and
#           densityplots4 (pdf), and a printed summary of the numbers quoted in Section 5.
#           The random data depend on the seed and on the order of the random-number
#           calls below; do not reorder them.
###############################################################################

suppressPackageStartupMessages({
  library(udp)
  library(basiscor)
  library(copula)
  library(corrplot)
})

###############################################################################
# 0. Settings
###############################################################################
n        <- 200   # sample size
maxorder <- 6     # order N of the basis correlation matrices
seed     <- 15
figdir   <- Sys.getenv("NMD_FIGDIR", "Figures")
if (!dir.exists(figdir)) dir.create(figdir, recursive = TRUE)
figfile <- function(name) file.path(figdir, paste0(name, ".pdf"))

###############################################################################
# 1. Functions
###############################################################################

# Density of the stochastic-inversion model c*(T_g(u), T_h(v)) with parametric v-transforms
# (Approach 2, datasets 1-3). The v-transforms have fulcrum delta and generator
# Psi(x) = 1 - (1 - x)^kappa, the beta(1, kappa) distribution function; they are the udp
# package's beta v-transforms v3b(delta, 1, kappa).
# theta = (copula parameter, delta_g, kappa_g [, delta_h, kappa_h]).
#   case 1: h = identity;  case 2: h a v-transform;  case 3: 1 - (h v-transform).
copdens <- function(data, model, theta, case){
  cop <- try(switch(model,
                    Clayton = copula::rotCopula(copula::claytonCopula(theta[1])),
                    Gumbel  = copula::gumbelCopula(theta[1]),
                    Gauss   = copula::normalCopula(theta[1]),
                    Frank   = copula::frankCopula(theta[1])), silent = TRUE)
  if (inherits(cop, "try-error")) return(NA)
  if (theta[2] <= 0 || theta[2] >= 1 || theta[3] <= 0) return(NA)
  if (case > 1 && (theta[4] <= 0 || theta[4] >= 1 || theta[5] <= 0)) return(NA)
  data[,1] <- udp::udptrans(udp::v3b(theta[2], 1, theta[3]), data[,1])
  if (case == 2) data[,2] <- udp::udptrans(udp::v3b(theta[4], 1, theta[5]), data[,2])
  if (case == 3) data[,2] <- 1 - udp::udptrans(udp::v3b(theta[4], 1, theta[5]), data[,2])
  dCopula(data, copula = cop)
}

fit_copula <- function(data, model, case){
  negloglik <- function(theta) -sum(log(copdens(data, model, theta, case)))
  startpars <- if (model == "Gauss") c(0.5, 0.5, 1) else c(1.2, 0.5, 1)
  if (case > 1) startpars <- c(startpars, 0.5, 1)
  res <- optim(startpars, fn = negloglik,
               control = list(warn.1d.NelderMead = FALSE, maxit = 2000))
  list(logLik = -res$value, par.ests = res$par, conv = res$convergence)
}

# --- Approach 2, dataset 4: udp function of a Legendre blend ----------------
# g_phi = sin(phi) L_2 + cos(phi) L_4 (unit-norm coefficients, so phi is an angle).
# The udp function of -g is 1 - T_g, so we fit c*(1 - T_phi(u), v) with h = identity.
Tblend <- function(phi, u){
  coefs <- numeric(maxorder)
  coefs[2] <- sin(phi)
  coefs[4] <- cos(phi)
  udp::udptrans(udp::udplegendrebex(coefs), u)
}
# Log-likelihood of the base copula cop for the pseudo-sample (w, v), where w is the udp
# transform of the first coordinate; the copula parameter is maximized by fitCopula().
loglik_w <- function(w, data, cop){
  fit <- try(fitCopula(cop, cbind(w, data[, 2]), method = "ml"), silent = TRUE)
  if (inherits(fit, "try-error")) list(ll = -Inf, theta = NA)
  else list(ll = as.numeric(logLik(fit)), theta = unname(coef(fit)[1]))
}
loglik_blend <- function(phi, data, cop = frankCopula())
  loglik_w(1 - Tblend(phi, data[, 1]), data, cop)

# Maximum over phi of the profile log-likelihood of the blend, for an arbitrary base copula:
# a grid over the full circle (g_{phi + pi} = -g_phi) followed by a local refinement, since
# the profile need not have a single peak for other families.
max_blend <- function(data, cop, ngrid = 73){
  grid <- seq(-pi, pi, length.out = ngrid)
  ll   <- sapply(grid, function(p) loglik_blend(p, data, cop)$ll)
  p0   <- grid[which.max(ll)]
  opt  <- optimize(function(p) loglik_blend(p, data, cop)$ll,
                   c(p0 - 2*pi/(ngrid - 1), p0 + 2*pi/(ngrid - 1)), maximum = TRUE)
  opt$objective
}

# --- Sign convention for the maximizing pair (g_N, h_N) ---------------------
# The pair is determined only up to a joint change of sign, which replaces the udp
# functions T_g, T_h by 1 - T_g, 1 - T_h. In the paper h_N is increasing for datasets 1 and 4
# and g_N is u-shaped for datasets 2 and 3. basisexpand() returns the pairs for datasets
# 3 and 4 with the opposite sign, so these two are flipped (see 'flip' below).
bexvalues <- function(x, alpha, u){
  B <- sapply(seq_along(alpha), function(j) basiscor::basisfunc(u, j, x@type))
  as.vector(B %*% alpha)
}
flipbex <- function(x){
  x@alphag <- -x@alphag
  x@alphah <- -x@alphah
  x@Tg <- udp::udplegendrebex(-x@Tg@coef)
  x@Th <- udp::udplegendrebex(-x@Th@coef)
  x
}

# --- Plotting helpers --------------------------------------------------------
# Overlay of g_N (or T_g) in black and h_N (or T_h) in red in a single panel.
plotbex <- function(x, udp = FALSE, npts = 500, ...){
  u <- seq(0, 1, length.out = npts)
  if (udp){
    gv <- udp::udptrans(x@Tg, u); hv <- udp::udptrans(x@Th, u); ylab <- "T(u)"
  } else {
    gv <- bexvalues(x, x@alphag, u); hv <- bexvalues(x, x@alphah, u); ylab <- "g(u)"
  }
  plot(u, gv, type = "l", ylim = range(gv, hv), xlab = "u", ylab = ylab, ...)
  lines(u, hv, col = "red")
}

# Open a pdf with a 4-column panel layout (nrow rows) in the style of the paper's figures.
openfig <- function(name, width = 9.3, height = 2.4, nrow = 1, margin = -1){
  pdf(figfile(name), width = width, height = height)
  par(pty = "s", mar = c(5.1, 4.1, 4.1, 2.1) + margin, mgp = c(1.4, 0.5, 0))
  layout(matrix(seq_len(4*nrow), ncol = 4, byrow = TRUE))
}

###############################################################################
# 2. Data (the order of the random-number calls matters)
###############################################################################
set.seed(seed)

X <- rnorm(n)
Y <- X^2 + rnorm(n)
data1 <- cbind(X, Y)

X <- rnorm(n)
Y2 <- X^2 + abs(rnorm(n, 0, 1.5))        # (drawn before the signs: keep this order)
Y <- (2*rbinom(n, 1, 0.5) - 1) * Y2
data2 <- cbind(X, Y)

angle <- runif(n)*2*pi
eps   <- rnorm(n, 0, 0.1)
data3 <- cbind(cos(angle)*(1 + eps), sin(angle)*(1 + eps))

# h(Y) = g(X) + eps with h = identity and g(x) = -(x^2 - 1)^2: m-shaped, three turning points
X <- runif(n, -1.5, 1.5)
Y <- -((X^2 - 1)^2 + 0.25*rnorm(n))
data4 <- cbind(X, Y)

datasets <- list(data1, data2, data3, data4)
K <- length(datasets)

# Figure 1: the four scatterplots
pdf(figfile("nonmonpic4"), width = 8, height = 2.2)
par(pty = "s", mar = c(1.2, 1.2, 0.2, 0.2), oma = c(0, 0, 0, 0), mgp = c(0.4, 0, 0))
layout(matrix(1:4, ncol = 4, byrow = TRUE))
for (d in datasets){ plot(d, axes = FALSE); box() }
dev.off()
# trim remaining white space (needs pdfcrop, part of TeX Live)
if (nzchar(Sys.which("pdfcrop")))
  system2("pdfcrop", c("--margins", "2", figfile("nonmonpic4"), figfile("nonmonpic4")),
          stdout = FALSE)

###############################################################################
# 3. Basis correlation matrices and the maximizing pair (g_N, h_N)
###############################################################################
# Rank-based estimator of the paper: sample correlation of g(R_i/(n+1)), h(S_i/(n+1)).
matrices <- lapply(datasets, basiscormatrix, maxorder = maxorder, type = "legendre",
                   method = "T3")

openfig("chessboards4")
for (m in matrices) corrplot(m, method = "color")
dev.off()

expansions <- lapply(datasets, basisexpand, maxorder = maxorder)
flip <- c(FALSE, FALSE, TRUE, TRUE)   # datasets whose sign is reversed to match the paper
expansions <- Map(function(e, f) if (f) flipbex(e) else e, expansions, flip)

openfig("basisexpansions4")
for (e in expansions) plotbex(e)
dev.off()

###############################################################################
# 4. Approach 1: fit a base copula to the udp-transformed pseudo-sample
###############################################################################
Udata  <- lapply(datasets, function(d) apply(d, 2, copula::pobs))
UdataB <- Map(function(e, U) udp::udptrans(e, U), expansions, Udata)

candidates <- list(
  c(Clayton = "rotCopula(claytonCopula())", Gumbel = "gumbelCopula()"),
  c(Clayton = "rotCopula(claytonCopula())", Gumbel = "gumbelCopula()"),
  c(Frank = "frankCopula()", Gauss = "normalCopula()"),
  c(Frank = "frankCopula()", Gauss = "normalCopula()", Gumbel = "gumbelCopula()",
    Clayton = "rotCopula(claytonCopula())"))
fits1 <- Map(function(U, cands) lapply(cands, function(txt) fitCopula(eval(parse(text = txt)), U)),
             UdataB, candidates)
selected1 <- c("Clayton", "Clayton", "Frank", "Frank")   # families used in the paper
copmod <- Map(function(f, s) f[[s]], fits1, selected1)

###############################################################################
# 5. Approach 2: smooth parametric udp functions
###############################################################################
# Datasets 1-3: v-transforms (Clayton/Gumbel/Frank base copula)
v1 <- fit_copula(Udata[[1]], "Clayton", 1)
v2 <- fit_copula(Udata[[2]], "Gumbel", 2)
v3 <- fit_copula(Udata[[3]], "Frank", 3)
alt <- list(Gumbel1 = fit_copula(Udata[[1]], "Gumbel", 1),
            Clayton2 = fit_copula(Udata[[2]], "Clayton", 2),
            Gauss3 = fit_copula(Udata[[3]], "Gauss", 3))

# Dataset 4: Legendre blend. loglik_blend(phi, ...) returns the profile log-likelihood
# max_theta l(phi, theta): for each phi the Frank parameter theta is maximized inside
# fitCopula(). Maximizing the profile over phi in (-pi/2, pi/2) gives the joint MLE; the
# profile has a single peak (flat at the ends, where the blend is essentially L_2), so one
# call to optimize() suffices.
phi4   <- optimize(function(p) loglik_blend(p, Udata[[4]])$ll,
                   c(-pi/2, pi/2), maximum = TRUE, tol = 1e-8)$maximum
blend4 <- loglik_blend(phi4, Udata[[4]])    # log-likelihood and theta at the MLE of phi
theta4 <- blend4$theta

# Dataset 4: comparison with the udp function of a single basis function of order 4 and with
# other base copulas. For the single basis functions both orientations, T and 1 - T, are tried
# (for the blend this is covered by phi running over the full circle).
families <- list(Frank = frankCopula(), Gauss = normalCopula(),
                 "rotated Gumbel" = rotCopula(gumbelCopula()), Gumbel = gumbelCopula(),
                 Clayton = claytonCopula(), "rotated Clayton" = rotCopula(claytonCopula()))
single <- function(T4, data, cop){
  w <- udp::udptrans(T4, data[, 1])
  max(loglik_w(w, data, cop)$ll, loglik_w(1 - w, data, cop)$ll)
}
compare4 <- rbind(
  "Legendre blend"      = sapply(families, function(cop) max_blend(Udata[[4]], cop)),
  "Legendre, order 4"   = sapply(families, function(cop) single(udp::udplegendre(4), Udata[[4]], cop)),
  "cosine, order 4"     = sapply(families, function(cop) single(udp::udpcosine(4),   Udata[[4]], cop)))

###############################################################################
# 6. Summary of the numbers quoted in Section 5
###############################################################################
cat("\nSample Spearman correlation (1,1 entry) and d_1 for N =", maxorder, "\n")
print(round(data.frame(
  dataset = 1:K,
  rho11 = sapply(matrices, function(m) m[1, 1]),
  d1    = sapply(expansions, function(e) e@maxcor)), 3), row.names = FALSE)

cat("\nApproach 1: log-likelihoods of base copulas fitted to the udp-transformed data\n")
for (k in 1:K) cat("  dataset", k, ":", paste(names(fits1[[k]]), sapply(fits1[[k]], function(f) round(as.numeric(logLik(f)), 1)), collapse = ", "), "\n")
cat("  selected-family parameters:", round(sapply(copmod, function(f) coef(f)[1]), 2), "\n")

cat("\nApproach 2: log-likelihoods and parameters\n")
cat("  dataset 1 (rotated Clayton v-transform):", round(v1$logLik, 1), " pars", round(v1$par.ests, 2), "\n")
cat("  dataset 2 (Gumbel v-transforms):        ", round(v2$logLik, 1), " pars", round(v2$par.ests, 2), "\n")
cat("  dataset 3 (Frank v-transforms):         ", round(v3$logLik, 1), " pars", round(v3$par.ests, 2), "\n")
cat("  alternatives (Gumbel for 1, Clayton for 2, Gauss for 3):",
    round(sapply(alt, function(a) a$logLik), 1), "\n")
cat("  dataset 4 (Frank, Legendre blend): phi =", round(phi4, 3), " theta =", round(theta4, 2),
    " loglik =", round(blend4$ll, 1), "\n")

cat("\nDataset 4, Approach 2: log-likelihoods of c*(1 - T(u), v) for the udp function T of a Legendre\n")
cat("blend, of the Legendre function of order 4 and of the cosine function of order 4, by base copula\n")
print(round(compare4, 1))

###############################################################################
# 7. Remaining figures
###############################################################################
# Estimated udp functions: Approach 1 (solid), Approach 2 (dotted); then pseudo-copula data
u <- seq(0, 1, length.out = 200)
openfig("estimationdata4", height = 4.8, nrow = 2, margin = -2)
plotbex(expansions[[1]], udp = TRUE)
lines(u, udp::udptrans(udp::v3b(v1$par.ests[2], 1, v1$par.ests[3]), u), col = "black", lty = 3)
lines(u, u, col = "red", lty = 3)
plotbex(expansions[[2]], udp = TRUE)
lines(u, udp::udptrans(udp::v3b(v2$par.ests[2], 1, v2$par.ests[3]), u), col = "black", lty = 3)
lines(u, udp::udptrans(udp::v3b(v2$par.ests[4], 1, v2$par.ests[5]), u), col = "red", lty = 3)
plotbex(expansions[[3]], udp = TRUE)
lines(u, udp::udptrans(udp::v3b(v3$par.ests[2], 1, v3$par.ests[3]), u), col = "black", lty = 3)
lines(u, 1 - udp::udptrans(udp::v3b(v3$par.ests[4], 1, v3$par.ests[5]), u), col = "red", lty = 3)
plotbex(expansions[[4]], udp = TRUE)
lines(u, 1 - Tblend(phi4, u), col = "black", lty = 3)
lines(u, u, col = "red", lty = 3)
for (U in UdataB) plot(U, xlab = expression(T[g](U)), ylab = expression(T[h](V)))
dev.off()

# Fitted copula densities: Approach 1 (top row), Approach 2 (bottom row).
# The grid stops short of 0 and 1, where dCopula returns 0 on the boundary.
ugrid <- seq(0.01, 0.99, length.out = 40)
openfig("densityplots4", height = 4.8, nrow = 2, margin = -2)
for (k in 1:K){
  Tu <- udp::udptrans(expansions[[k]], cbind(ugrid, ugrid))
  cop <- outer(Tu[,1], Tu[,2], function(x, y) dCopula(cbind(x, y), copmod[[k]]@copula))
  persp(ugrid, ugrid, cop, xlab = "u", ylab = "v", zlab = "c(u,v)")
}
for (k in 1:3){
  model <- c("Clayton", "Gumbel", "Frank")[k]
  pars  <- list(v1, v2, v3)[[k]]$par.ests
  cop <- outer(ugrid, ugrid, function(x, y) copdens(cbind(x, y), model = model, theta = pars, case = k))
  persp(ugrid, ugrid, cop, xlab = "u", ylab = "v", zlab = "c(u,v)")
}
cop <- outer(ugrid, ugrid, function(x, y) dCopula(cbind(1 - Tblend(phi4, x), y), frankCopula(theta4)))
persp(ugrid, ugrid, cop, xlab = "u", ylab = "v", zlab = "c(u,v)")
dev.off()

cat("\nFigures written to", normalizePath(figdir), "\n")
print(sessionInfo())
