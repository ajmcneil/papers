###############################################################################
# Examples and illustrations for "Measures and Models of Non-Monotonic Dependence"
# (McNeil, Neslehova and Smith): Sections 2-4 and the Supplementary Material.
#
# This script produces
#   basis.pdf              Legendre, Fourier and cosine basis functions
#   radially_symmetric.pdf, jointly_symmetric.pdf
#                          Legendre correlation matrices (N = 8) of the t copula (df = 2)
#   TplotsLegendre.pdf, TplotsCosine.pdf
#                          udp functions of the Legendre and cosine basis functions
#   SIpicture.pdf          stochastic inversion with one udp function and randomisers
# in ./Figures, and in ./Figures_Supplement
#   FplotsLegendre.pdf     distribution and density functions of Legendre basis functions
# and prints
#   - a numerical check of the derivatives of the udp functions,
#   - the tables of sharp bounds for Legendre correlations (j, k = 1,...,6),
#   - estimates of rho_11, rho_12 and rho_22 for one simulated sample, with two checks.
#
# Packages: udp, basiscor, copula, corrplot (developed with basiscor 1.1.5).
# Usage:    run from the directory containing this script:  Rscript main_examples.R
#           (output folders can be changed with NMD_FIGDIR and NMD_SUPPFIGDIR)
# The simulated samples depend on the seeds below and on the order of the random-number
# calls; do not reorder them.
###############################################################################

suppressPackageStartupMessages({
  library(udp)
  library(basiscor)
  library(copula)
  library(corrplot)
})

# Figures of the paper go to ./Figures, figures of the Supplementary Material to
# ./Figures_Supplement (override with NMD_FIGDIR and NMD_SUPPFIGDIR)
figdir  <- Sys.getenv("NMD_FIGDIR",     "Figures")
suppdir <- Sys.getenv("NMD_SUPPFIGDIR", "Figures_Supplement")
for (d in c(figdir, suppdir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)
figfile <- function(name, supp = FALSE)
  file.path(if (supp) suppdir else figdir, paste0(name, ".pdf"))

# A row of small square panels in the style used for the paper's figures.
openpanels <- function(name, width, height, nrow, ncol, mar = c(2, 3, 0, 0),
                       mgp = c(1.2, 0.5, 0), supp = FALSE){
  pdf(figfile(name, supp), width = width, height = height)
  par(mfrow = c(nrow, ncol), oma = c(1, 1, 1, 1), mar = mar, mgp = mgp, xpd = NA, pty = "s")
}

jrange <- 2:6   # orders of the basis functions shown in the udp figures

###############################################################################
# 1. Basis functions (Examples 3-5): Legendre, Fourier, cosine
###############################################################################
fourierbasis <- function(u, degree = 2){
  if (degree %% 2 == 0) sqrt(2)*sin(pi*degree*u) else sqrt(2)*cos(pi*(degree + 1)*u)
}

u <- seq(from = 0.0001, to = 0.9999, length.out = 100)
pdf(figfile("basis"), width = 7, height = 4)
par(mfrow = c(3, 5), oma = c(1, 1, 1, 1), mar = c(2, 3, 0, 0), mgp = c(0, 1, 0), xpd = NA)
for (j in 1:5) plot(u, basisfunc(u, j, "legendre"), type = "l", ylab = "")
for (j in 1:5) plot(u, fourierbasis(u, j), type = "l", ylab = "")
for (j in 1:5) plot(u, basisfunc(u, j, "cosine"), type = "l", ylab = "")
dev.off()

###############################################################################
# 2. Legendre correlation matrices of the t copula (df = 2)
###############################################################################
# rho = 0.7: radially symmetric; rho = 0: jointly symmetric (odd rows and columns vanish)
# These are population values for a copula, computed by Gauss-Legendre integration of the
# copula (method = "p", the default for copula objects). The estimator "T3" applies to data.
tcop    <- basiscormatrix(tCopula(0.7,      df = 2), maxorder = 8, method = "p")
sphtcop <- basiscormatrix(tCopula(param = 0, df = 2), maxorder = 8, method = "p")

pdf(figfile("radially_symmetric"));  corrplot(tcop,    method = "color"); dev.off()
pdf(figfile("jointly_symmetric"));   corrplot(sphtcop, method = "color"); dev.off()

###############################################################################
# 3. udp functions of Legendre and cosine basis functions
###############################################################################
# Density of the distribution of Lambda_j(U) by central differences of the cdf
legendre_density <- function(j, npts = 400) {
  Tj <- udplegendre(j)
  lb <- Tj@lbound
  h  <- (1 - lb) * 1e-4
  y  <- seq(lb, 1, length.out = npts)
  y  <- y[y > lb & y < 1]   # drop the exact endpoints, where F is flat
  data.frame(y = y, f = (udpcdf(Tj, y + h) - udpcdf(Tj, y - h)) / (2 * h))
}

# Distribution functions (top) and densities (bottom) of the Legendre basis functions
openpanels("FplotsLegendre", width = 8, height = 4, nrow = 2, ncol = 5, supp = TRUE)
for (j in jrange){
  Tj <- udplegendre(j)
  x  <- seq(from = Tj@lbound, to = 1, length.out = 200)
  plot(x*sqrt(2*j + 1), udpcdf(Tj, x), xlab = "x", ylab = expression(F[j]^{Lambda}*(x)), type = "l")
}
for (j in jrange){
  d <- legendre_density(j)
  plot(d$y*sqrt(2*j + 1), d$f/sqrt(2*j + 1), xlab = "x", ylab = expression(f[j]^{Lambda}*(x)), type = "l")
}
dev.off()

# udp functions T_j of the Legendre and cosine bases
u <- seq(from = 0, to = 1, length.out = 200)
openpanels("TplotsLegendre", width = 8, height = 2, nrow = 1, ncol = 5)
for (j in jrange)
  plot(u, udptrans(udplegendre(j), u), ylab = expression(T[j]^{Lambda}*(u)), type = "l")
dev.off()

openpanels("TplotsCosine", width = 8, height = 2, nrow = 1, ncol = 5)
for (j in jrange)
  plot(u, udptrans(udpcosine(j), u), ylab = expression(T[j]^{Omega}*(u)), type = "l")
dev.off()

# Check of the analytic derivatives against central differences of the udp functions.
# Differences are inaccurate only within h of a turning point, so we report the share of
# grid points at which the two agree to within 0.01 (udptrans is itself accurate only to
# about 1e-4 for some orders, which limits the accuracy of the differences).
h <- 1e-5
ugrid <- seq(0.001, 0.999, length.out = 999)
checkderiv <- function(Tj){
  fd <- (udptrans(Tj, ugrid + h) - udptrans(Tj, ugrid - h)) / (2*h)
  mean(abs(udpderiv(Tj, ugrid) - fd) < 0.01)
}
cat("\nShare of grid points where udpderiv agrees with a central difference (0.01):\n")
chk <- rbind(legendre = sapply(jrange, function(j) checkderiv(udplegendre(j))),
             cosine   = sapply(jrange, function(j) checkderiv(udpcosine(j))))
colnames(chk) <- paste("j =", jrange)
print(round(chk, 3))

###############################################################################
# 4. Sharp bounds for Legendre correlations (j, k = 1,...,6)
###############################################################################
N <- 6
maxvals <- minvals <- matrix(NA, nrow = N, ncol = N)
diag(maxvals) <- 1
for (j in 1:(N - 1)) for (k in (j + 1):N) maxvals[j, k] <- extremalLegendre(j, k)
for (j in 1:N)       for (k in j:N)       minvals[j, k] <- extremalLegendre(j, k, "min")
cat("\nUpper bounds:\n");              print(round(maxvals, 3))
cat("\nLower bounds:\n");              print(round(minvals, 3))
cat("\nUpper minus lower bounds:\n");  print(round(maxvals - minvals, 3))
# LaTeX tables: print(xtable::xtable(maxvals, digits = 3), booktabs = TRUE)

###############################################################################
# 5. Stochastic inversion (Figure SIpicture): normal copula (rho = 0.85) base sample
###############################################################################
n <- 1000
set.seed(13)
datastar <- rCopula(n, normalCopula(0.85))

Tc <- udpcosine(2)
# Panel 1: udpsi() draws its own randomisers when none are supplied. This call must come
# before Z is drawn, so that the random-number stream (and the figure) is unchanged.
pic1 <- cbind(udpsi(Tc, datastar[, 1]), udpsi(Tc, datastar[, 2]))

# Randomisers: Z uniform; Z2 reversed (1 - Z) unless max(U*, V*) > 0.6
Z  <- runif(n)
Z2 <- ifelse(pmax(datastar[, 1], datastar[, 2]) > 0.6, Z, 1 - Z)

pdf(figfile("SIpicture"), width = 6, height = 2)
par(mfrow = c(1, 3), oma = c(1, 1, 1, 1), mar = c(2, 2, 0, 0), mgp = c(0, 1, 0), xpd = NA, pty = "s")
plot(pic1, xlab = "U", ylab = "V")
plot(udpsi(Tc, datastar[, 1], Z), udpsi(Tc, datastar[, 2], Z),  xlab = "U", ylab = "V")
plot(udpsi(Tc, datastar[, 1], Z), udpsi(Tc, datastar[, 2], Z2), xlab = "U", ylab = "V")
dev.off()

###############################################################################
# 6. Estimated basis correlations for one sample (Clayton copula, n = 100)
###############################################################################
# Rank-based estimator of the paper: the sample correlation of g(R_i/(n+1)) and h(S_i/(n+1)),
# which is basiscor(..., method = "T3").
n <- 100
set.seed(13)
data <- rCopula(n, claytonCopula(1))
est <- c(rho_11 = basiscor(data, 1, 1, method = "T3"),
         rho_12 = basiscor(data, 1, 2, method = "T3"),
         rho_22 = basiscor(data, 2, 2, method = "T3"))
cat("\nEstimated Legendre correlations (Clayton copula, n = 100):\n")
print(round(est, 4))
cat("Checks: Spearman's rho (cor, method = 'spearman'):", round(cor(data, method = "spearman")[1, 2], 4), "\n")
cat("        correlation of the squared centred ranks (2R - n - 1)^2, i.e. the arachnitude estimate:",
    round(cor((2*apply(data, 2, rank) - n - 1)^2)[1, 2], 4), "\n")

cat("\nFigures written to", normalizePath(figdir), "and", normalizePath(suppdir), "\n")
print(sessionInfo())
