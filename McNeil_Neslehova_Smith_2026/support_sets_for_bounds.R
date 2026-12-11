###############################################################################
# Support sets of the copulas that attain the sharp bounds on basis correlations
# in "Measures and Models of Non-Monotonic Dependence" (McNeil, Neslehova, Smith).
#
# The copulas attaining the maximal and minimal values of rho_{jk} are concentrated on
#   U_jk = {(u, v): T_j(u) = T_k(v)}      and     L_jk = {(u, v): T_j(u) = 1 - T_k(v)},
# where T_j = F_j o Lambda_j is the udp function of the j-th basis function (Legendre or
# cosine). Both T_j and T_k are piecewise strictly monotone, so each set is a union of
# smooth monotone curves, one for every pair (a, b) of monotone pieces of T_j and T_k:
#     {(T_{j,a}^{-1}(t), T_{k,b}^{-1}(t)) : t in (0, 1)}.
# The preimages T_{j,a}^{-1}(t) are obtained exactly (as roots of polynomials or in closed
# form) from udp::udpinverse(), so the sets are drawn as polylines on a grid of levels t,
# with no simulation and no solving for v on a grid of u. Each curve is then thinned with
# the Ramer-Douglas-Peucker algorithm, which keeps it visually exact (tolerance 2e-4 of the
# panel width) and gives small pdf files.
#
# Output (pdf), in ./Figures: cosmaxplots, cosminplots, maxplots, minplots (4 x 4 matrices of
#   panels, j, k = 1,...,4, with the turning points of the basis functions as dashed red lines).
# In ./Figures_Supplement: P4_max2 (the "prohibition sign" subset of U_44, Supplementary
#   Material) and P4_max_vt (the maximizing support set for rho_44 on the v-transform scale).
#
# Packages: udp (developed with udp 0.1.1).
# Usage:    run from the directory containing this script:  Rscript support_sets_for_bounds.R
#           (output folders can be changed with NMD_FIGDIR and NMD_SUPPFIGDIR)
###############################################################################

suppressPackageStartupMessages(library(udp))

# Figures of the paper go to ./Figures, figures of the Supplementary Material to
# ./Figures_Supplement (override with NMD_FIGDIR and NMD_SUPPFIGDIR)
figdir  <- Sys.getenv("NMD_FIGDIR",     "Figures")
suppdir <- Sys.getenv("NMD_SUPPFIGDIR", "Figures_Supplement")
for (d in c(figdir, suppdir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)
figfile <- function(name, supp = FALSE)
  file.path(if (supp) suppdir else figdir, paste0(name, ".pdf"))

###############################################################################
# 1. Support curves
###############################################################################
makeT <- function(j, type) if (type == "legendre") udplegendre(j) else udpcosine(j)

# Turning points of the basis function (= ends of the monotone pieces of its udp function)
turnpoints <- function(j, type){
  if (j == 1) numeric(0)
  else if (type == "legendre") sort(Re(polyroot(makeT(j, type)@cfsD)))   # roots of Lambda_j'
  else (1:(j - 1))/j
}

# Preimages of the levels t under T_j, one column per monotone piece (NA where the piece does
# not reach the level). udpinverse() returns the roots in increasing order, and the pieces whose
# range contains t are also in increasing order, so the two are matched in order. A level equal
# to T_j at a turning point gives a double root that the root finder resolves poorly: for such
# levels the two adjacent columns are set to the turning point itself and the other columns to
# the average of the neighbouring levels (supportcurves() inserts levels just either side).
preimages <- function(j, t, type){
  Tj  <- makeT(j, type)
  tp  <- turnpoints(j, type)
  brk <- c(0, tp, 1)
  Tb  <- udptrans(Tj, brk)                        # T_j at the ends of the pieces
  lo  <- pmin(Tb[-length(Tb)], Tb[-1])
  hi  <- pmax(Tb[-length(Tb)], Tb[-1])
  M <- udpinverse(Tj, t)
  P <- matrix(NA_real_, length(t), j)
  for (i in seq_along(t)){
    r    <- sort(M[i, !is.na(M[i, ])])
    cand <- which(lo <= t[i] & t[i] <= hi)
    if (length(cand) == length(r)) P[i, cand] <- r
  }
  for (i in seq_along(tp))
    for (r in which(abs(t - Tb[i + 1]) < 1e-9)){
      nb <- c(r - 1, r + 1)
      if (all(nb >= 1 & nb <= length(t))){
        P[r, ] <- colMeans(P[nb, , drop = FALSE])
        P[r, c(i, i + 1)] <- tp[i]
      }
    }
  P
}

# Ramer-Douglas-Peucker thinning of a polyline (rows of m), keeping all points within tol of
# the thinned curve
rdp <- function(m, tol){
  keep <- rep(FALSE, nrow(m)); keep[c(1, nrow(m))] <- TRUE
  stack <- list(c(1, nrow(m)))
  while (length(stack)){
    se <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
    s <- se[1]; e <- se[2]
    if (e - s < 2) next
    idx <- (s + 1):(e - 1)
    d <- m[e, ] - m[s, ]
    len <- sqrt(sum(d^2))
    dist <- if (len == 0) sqrt(rowSums((m[idx, , drop = FALSE] - rep(m[s, ], each = length(idx)))^2))
            else abs(d[1]*(m[idx, 2] - m[s, 2]) - d[2]*(m[idx, 1] - m[s, 1]))/len
    far <- which.max(dist)
    if (dist[far] > tol){
      keep[idx[far]] <- TRUE
      stack <- c(stack, list(c(s, idx[far]), c(idx[far], e)))
    }
  }
  m[keep, , drop = FALSE]
}

# Support set of the copula attaining the maximum (T_j(u) = T_k(v)) or the minimum
# (T_j(u) = 1 - T_k(v)) of rho_jk, as a list of polylines (matrices with columns u, v).
supportcurves <- function(j, k, type = c("legendre", "cosine"), bound = c("max", "min"),
                          npts = 600, tol = 2e-4){
  type <- match.arg(type); bound <- match.arg(bound)
  s    <- seq(0, 1, length.out = npts)
  base <- 1e-8 + (1 - 2e-8) * (1 - cos(pi*s))/2     # levels, denser near 0 and 1
  crit <- c(udptrans(makeT(j, type), turnpoints(j, type)),
            if (bound == "max") udptrans(makeT(k, type), turnpoints(k, type))
            else 1 - udptrans(makeT(k, type), turnpoints(k, type)))
  eps  <- 1e-8
  t    <- sort(unique(c(base, crit - eps, crit, crit + eps)))
  t    <- t[t > 0 & t < 1]
  U <- preimages(j, t, type)
  V <- preimages(k, if (bound == "max") t else 1 - t, type)
  curves <- list()
  for (a in 1:j) for (b in 1:k){
    ok <- !is.na(U[, a]) & !is.na(V[, b])
    if (sum(ok) > 1) curves[[length(curves) + 1]] <- rdp(cbind(u = U[ok, a], v = V[ok, b]), tol)
  }
  curves
}

# One panel: support set, dashed red lines at the turning points of the basis functions
drawsupport <- function(j, k, type, bound, gridlines = TRUE, panel = TRUE, lwd = 1.5, ...){
  plot(0:1, 0:1, type = "n", xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", ...)
  if (gridlines){
    abline(v = turnpoints(j, type), col = "red", lty = 2)
    abline(h = turnpoints(k, type), col = "red", lty = 2)
  }
  for (m in supportcurves(j, k, type, bound)) lines(m, lwd = lwd)
  if (panel){
    axis(side = 1, labels = FALSE, tick = FALSE)
    axis(side = 2, labels = FALSE, tick = FALSE)
    box()
  }
}

###############################################################################
# 2. Matrices of panels (j, k = 1,...,4)
###############################################################################
jmax <- 4
matrixplot <- function(name, type, bound){
  pdf(figfile(name))
  par(mfrow = c(jmax, jmax), oma = c(1, 1, 1, 1), mar = c(1, 1, 0, 0), mgp = c(0, 0, 0), xpd = FALSE)
  for (j in 1:jmax) for (k in 1:jmax)
    drawsupport(j, k, type, bound, axes = FALSE, xlab = "", ylab = "")
  dev.off()
}
matrixplot("cosmaxplots", "cosine",   "max")
matrixplot("cosminplots", "cosine",   "min")
matrixplot("maxplots",    "legendre", "max")
matrixplot("minplots",    "legendre", "min")

###############################################################################
# 3. Focus on the (4,4) case of the Legendre basis
###############################################################################
# rho_44 on the v-transform scale: both coordinates replaced by |2u - 1|, |2v - 1|
pdf(figfile("P4_max_vt", supp = TRUE))
par(pty = "s", mfrow = c(1, 1), mgp = c(2, 1, 0))
plot(0:1, 0:1, type = "n", xlim = c(0, 1), ylim = c(0, 1), xlab = "U", ylab = "V")
for (m in supportcurves(4, 4, "legendre", "max")) lines(abs(2*m[, 1] - 1), abs(2*m[, 2] - 1), lwd = 5)
dev.off()

# Subset of U_44 carrying the "prohibition sign copula" of the Supplementary Material: a
# circle of radius sqrt(3/14) about (1/2, 1/2), the chord of the anti-diagonal through the
# circle, and the two outer pieces of the main diagonal.
r   <- sqrt(3/14)
ang <- seq(0, 2*pi, length.out = 361)
d   <- sqrt(r^2/2)
pdf(figfile("P4_max2", supp = TRUE))
par(pty = "s", mfrow = c(1, 1), mgp = c(2, 1, 0))
plot(0:1, 0:1, type = "n", xlim = c(0, 1), ylim = c(0, 1), xlab = "U", ylab = "V")
lines(0.5 + r*cos(ang), 0.5 + r*sin(ang), lwd = 5)
segments(c(0.5 - d, 0, 0.5 + r), c(0.5 + d, 0, 0.5 + r),
         c(0.5 + d, 0.5 - r, 1),  c(0.5 - d, 0.5 - r, 1), lwd = 5)
abline(v = turnpoints(4, "legendre"), col = "red", lty = 2)
abline(h = turnpoints(4, "legendre"), col = "red", lty = 2)
dev.off()

cat("Figures written to", normalizePath(figdir), "and", normalizePath(suppdir), "\n")
print(sessionInfo())
