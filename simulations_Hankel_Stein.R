#!/usr/bin/env Rscript
# Hankel-Stein study for the fully composite Wishart family. Linux / Slurm.
# Three files, submitted from the same shared directory with
#
#    sbatch job_script.sh
#
# Keep job_script.sh, batchtools.slurm.tmpl and simulations_Hankel_Stein.R
# together, using LF line endings. This file contains the R routines, the
# optional C accelerator and the analysis notes. No downloads or additional
# source files. All output, including build products, stays under results/.
#
# Production uses 20 nodes x 64 local PSOCK workers in a single allocation.
# A brief in-job benchmark estimates the number of outer samples that fits
# in about seven hours. One plan is frozen BEFORE scientific sampling.
# B=999, L=256 and 20 independent grids are common to all primary settings.
# The optional native backend is checked on every worker. Archive storage
# depends on the realized plan. Allow 300 GiB and 250,000 file entries.
#
# First read results/hs_ultimate/report/SUMMARY.pdf and the .txt version.
# The detailed tables, plots, .tex and trial data are under the same report.
# See results/hs_ultimate/notes/ for mathematical and implementation details.
# Pre-run sizing and counts appear in results/hs_ultimate/workload.csv.
#
# Repeat the identical sbatch command to resume a timed-out job. A repeat
# checks the immutable manifest and the saved archives. No retuning or
# resampling of failed statistical trials. The profiles have fixed seeds.
#
# Optional commands, never required by the job script
#   Rscript --vanilla simulations_Hankel_Stein.R local smoke smoke_test 2
#   Rscript --vanilla simulations_Hankel_Stein.R status production hs_ultimate
#   Rscript --vanilla simulations_Hankel_Stein.R report production hs_ultimate
#   Rscript --vanilla simulations_Hankel_Stein.R replay production hs_ultimate 2 17
#
# Source in an R session for hankel_test(X), X an m x m x n numeric array.
# Full matrix test for m=2 or 3, scalar control for m=1. The likelihood
# diagnostics also cover m=5. Sigma is R's scale and Omega its inverse / 2.
# Statistical references and original implementation notes are at the end.


# ============================================================================
# Wishart likelihood, safeguards and simulation
# ============================================================================
# Wishart fits for positive-definite matrices. Each observation is X[,,i].
# Parametrization in the paper: df = 2 * alpha and scale = solve(Omega) / 2.
# These functions use only packages shipped with R.
draw_wishart <- function(n, m, alpha, Sigma = diag(m)) {
  stopifnot(m >= 1L, n >= 1L, alpha > (m - 1)/2, all(dim(Sigma) == c(m, m)))
  stats::rWishart(n, df = 2 * alpha, Sigma = Sigma)
}

# Includes an asymptotic branch to avoid digamma minus log cancellation.
profile_g <- function(a, m) {
  d <- (seq_len(m) - 1) / 2
  if (a < 10000 + m) return(sum(digamma(a - d)) - m * log(a))
  z <- 1 / (a - d)
  sum(log1p(-d / a) - z/2 - z^2/12 + z^4/120 - z^6/252)
}

# Vectorized Cholesky pivots for small m. Input is scaled before calling.
logdet_batch <- function(X) {
  m <- dim(X)[1L]
  if (m > 3L)
    return(vapply(seq_len(dim(X)[3L]), function(i)
      2 * sum(log(diag(chol(X[,,i])))), numeric(1L)))
  u <- X[1,1,]
  if (any(u <= 0)) stop("Nonpositive first Cholesky pivot")
  if (m == 1L) return(log(u))
  v <- X[2,2,] - X[2,1,]^2 / u
  if (any(v <= 0)) stop("Nonpositive second Cholesky pivot")
  if (m == 2L) return(log(u) + log(v))
  w <- X[3,3,] - X[3,1,]^2 / u - (X[3,2,] - X[3,1,]*X[2,1,]/u)^2 / v
  if (any(w <= 0)) stop("Nonpositive third Cholesky pivot")
  log(u) + log(v) + log(w)
}

transform_batch <- function(X, A) {
  m <- nrow(A)
  a <- A %*% matrix(X, m)
  b <- A %*% matrix(aperm(array(a, dim(X)), c(2L,1L,3L)), m)
  z <- array(b, dim(X))
  (z + aperm(z, c(2L,1L,3L))) / 2
}

fit_wishart <- function(X, check = TRUE) {
  dx <- dim(X)
  if (length(dx) != 3L || dx[1] != dx[2] || min(dx) < 1L ||
      !is.numeric(X) || !all(is.finite(X))) stop("Expected finite m by m by n numeric array")
  m <- dx[1L]
  n <- dx[3L]
  s <- max(abs(X))
  if (s <= 0) stop("Zero matrices are not positive definite")
  x <- X / s
  if (check) {
    asym <- max(abs(x - aperm(x, c(2L,1L,3L))))
    if (asym > 1e-11) stop("Nonsymmetric input")
  }
  M <- matrix(rowMeans(matrix(x, m*m, n)), m, m)
  ch <- chol(M)
  D <- mean(logdet_batch(x)) - 2 * sum(log(diag(ch)))
  lower <- m - 0.5 + n^(-2)
  upper <- 100 * n
  g1 <- profile_g(lower, m)
  g2 <- profile_g(upper, m)
  lo <- D <= g1
  hi <- D >= g2
  if (lo) a <- lower else if (hi) a <- upper else {
    a <- uniroot(function(t) profile_g(t, m) - D, c(lower, upper),
                 f.lower = g1 - D, f.upper = g2 - D, tol = 1e-11,
                 check.conv = TRUE)$root
  }
  # Use a symmetric inverse square root, as in the manuscript. The common
  # scalar s cancels in the standardization, including at extreme scales.
  eig <- eigen(M, symmetric = TRUE)
  if (any(eig$values <= 0)) stop("Sample mean is numerically singular")
  A <- tcrossprod(sweep(eig$vectors, 2L, sqrt(a/eig$values), "*"), eig$vectors)
  Y <- transform_batch(x, A)
  ans <- list(alpha = a, Sigma = (s/(2*a))*M, Omega = (a/s)*chol2inv(ch),
              mean = s*M, lower_hit = lo, upper_hit = hi, gap = D,
              root_residual = profile_g(a, m) - D, Y = Y)
  if (!all(is.finite(c(ans$Sigma, ans$Omega, Y)))) stop("Nonfinite fit")
  ans
}

# ============================================================================
# Matrix Bessel series and Stein feature
# ============================================================================
# Full matrix Hankel transform for m = 1, 2, 3. No orthogonal averaging.
# See kernel_formula.md for the series, scaling and truncation argument.
invariants <- function(x) {
  m <- dim(x)[1L]
  if (!m %in% 1:3) stop("Full feature supports dimensions 1, 2 and 3")
  n <- dim(x)[3L]
  A <- matrix(x, m*m, n)
  if (m == 1L) return(list(A = A, tr = A[1,]))
  if (m == 2L) return(list(A = A, tr = A[1,]+A[4,], det = A[1,]*A[4,]-A[2,]^2))
  a <- A[1,]; b <- A[2,]; c1 <- A[3,]; d <- A[5,]; e <- A[6,]; f <- A[9,]
  u <- d*f-e^2; v <- c1*e-b*f; w <- b*e-c1*d
  y <- a*f-c1^2; z <- b*c1-a*e; t <- a*d-b^2
  list(A = A, tr = a+d+f, adj = rbind(u,v,w,v,y,z,w,z,t),
       det = a*u+b*v+c1*w)
}

# Weight W_m(beta, a*I) in precision form. Target mean trace is held fixed.
make_nodes <- function(m, L, beta = (m+1)/2, trace_mean = 1.25) {
  a <- m*beta/trace_mean
  T <- draw_wishart(L, m, beta, diag(m)/(2*a))
  list(T = T, m = m, L = L, beta = beta, a = a, inv = invariants(T))
}
use_nodes <- function(T) {
  list(T = T, m = dim(T)[1L], L = dim(T)[3L], inv = invariants(T))
}

# All products T_i Y_j / alpha, with j changing fastest. We use traces of
# adjugates for e2 rather than subtracting traces of nearly equal size.
pair_invariants <- function(Y, nodes, alpha) {
  x <- invariants(Y / alpha)
  t <- nodes$inv
  m <- nodes$m
  z1 <- as.vector(crossprod(x$A, t$A))
  if (m == 3L) {
    z2 <- as.vector(crossprod(x$adj, t$adj))
    z3 <- as.vector(outer(x$det, t$det))
  } else {
    z2 <- if (m == 2L) as.vector(outer(x$det, t$det)) else 0
    z3 <- 0
  }
  if (min(z1,z2,z3) < -1e-10 || any(!is.finite(z1))) stop("Invalid product invariants")
  list(x = pmax(z1,0), y = pmax(z2,0), z = pmax(z3,0),
       tr = rep(t$tr, each = dim(Y)[3L]), m = m)
}

# z = tr(TY)/alpha. A balanced partition minimizes the generalized
# Pochhammer denominator. The first omitted homogeneous degree supplies
# a uniform Taylor bound for both j and the Stein feature.
degree_choice <- function(z, tr_max, alpha, m, tol, min_degree = 4L, cap = 96L) {
  i <- 0:cap
  logmin <- cumsum(log1p((i %/% m - (i %% m)/2) / alpha))
  k <- i + 1
  b <- log(k + tr_max) + k*log(max(z, 1e-300)) - lgamma(k+1) - logmin
  ix <- which(i >= min_degree & b <= log(tol))[1L]
  if (is.na(ix)) stop("Series would exceed degree cap. Review nodes or the input matrices")
  list(D = i[ix], bound = exp(b[ix]))
}

# The signed coefficient in degree k contains alpha^k / (alpha)_k.
# The h-dependent recurrence sums all e2 terms together. The m=3 layer
# coefficient is updated multiplicatively for each additional e3 power.
series_eval <- function(p, alpha, tol = 2e-10, min_degree = 4L) {
  stopifnot(alpha > p$m - 0.5, tol > 0)
  x <- p$x
  y4 <- 4*p$y - x*x
  opt <- degree_choice(max(x), max(p$tr), alpha, p$m, tol, min_degree)
  D <- opt$D
  k <- 0:D
  ck <- cumprod(c(1, -alpha/(alpha+(0:(D-1L)))))
  j <- eu <- mass <- 0
  max_w <- if (p$m == 3L) D %/% 3L else 0L
  zw <- 1
  for (w in 0:max_w) {
    if (w > 0L) {
      ck <- ck * ((k + 2*alpha - 2 + w-1) /
                    (w * (alpha-1+w-1) * (alpha-0.5+2*w-2) * (alpha-0.5+2*w-1)))
      zw <- zw * p$z
    }
    h <- alpha - 0.5 + 2*w
    start <- 3L*w
    prev <- 0
    cur <- zw
    for (r in 0:(D-start)) {
      if (r == 1L) {
        prev <- cur
        cur <- x*cur
      } else if (r >= 2L && p$m == 1L) {
        cur <- x*cur/r
      } else if (r >= 2L) {
        temp <- ((2*r+2*h-3)*x*cur + y4*prev) / (r*(r+2*h-2))
        prev <- cur
        cur <- temp
      }
      deg <- start+r
      term <- ck[deg+1L]*cur
      j <- j + term
      eu <- eu + deg*term
      mass <- mass + (deg+1)*abs(term)
    }
  }
  psi <- eu + p$tr*j
  # A roundoff warning indicator, not an error bound. Guard the magnitude
  # of the terms separately from the exact-arithmetic truncation estimate.
  indicator <- .Machine$double.eps * (1 + max(p$tr)) * max(mass)
  initial <- indicator
  retried <- 0L
  # On rare large scalar arguments evaluate 0F1 and the radial derivative
  # directly from ordinary Bessel functions. A third order checks recurrence.
  if (p$m==1L && (indicator>1e-6 || any(!is.finite(psi)) || max(abs(j))>1+1e-6)) {
    test <- .Machine$double.eps*(1+max(p$tr))*mass
    ii <- which(!is.finite(test) | test>1e-6 | !is.finite(psi) | abs(j)>1+1e-6)
    zz <- alpha*x[ii]
    if (alpha>170 || any(zz<=0)) stop("Unreliable scalar Bessel arguments")
    arg <- 2*sqrt(zz)
    fac <- exp(lgamma(alpha)+(1-alpha)/2*log(zz))
    j0 <- fac*besselJ(arg,alpha-1)
    j1 <- fac*besselJ(arg,alpha)
    j2 <- fac*besselJ(arg,alpha+1)
    if (any(!is.finite(c(j0,j1,j2))) || any(abs(j0+j2-alpha*j1/sqrt(zz))>1e-10))
      stop("Scalar Bessel three-term identity failed")
    j[ii] <- j0
    eu[ii] <- -sqrt(zz)*j1
    psi[ii] <- eu[ii]+p$tr[ii]*j[ii]
    retried <- length(ii)
    indicator <- max(c(0,test[-ii]))
  }
  if (any(!is.finite(psi)) || max(abs(j)) > 1 + 1e-6 || indicator > 1e-6)
    stop("Unreliable series evaluation (cancellation or nonfinite result)")
  list(j = j, euler = eu, psi = psi, degree = D,
       truncation = opt$bound, roundoff_indicator = indicator,
       retried = retried, initial_roundoff = initial)
}

series_eval_reference <- series_eval

feature <- function(Y, nodes, alpha, tol = 2e-10, min_degree = 4L) {
  stopifnot(dim(Y)[1L] == nodes$m)
  r <- series_eval(pair_invariants(Y, nodes, alpha), alpha, tol, min_degree)
  dim(r$psi) <- dim(r$j) <- dim(r$euler) <- c(dim(Y)[3L], nodes$L)
  r
}
stein_stat <- function(fit, nodes, tol = 2e-10, min_degree = 4L) {
  f <- feature(fit$Y, nodes, fit$alpha, tol, min_degree)
  sq <- dim(fit$Y)[3L] * colMeans(f$psi)^2
  list(stat = mean(sq), squares = sq, degree = f$degree,
       truncation = f$truncation, roundoff_indicator = f$roundoff_indicator,
       retried = f$retried, initial_roundoff = f$initial_roundoff)
}

# ============================================================================
# Native evaluator and precision checks
# ============================================================================
# Source R/kernel.R first. Load the DLL separately in every R process, since
# native symbols cannot be serialized between PSOCK workers.
load_accelerator <- function(so_path) {
  so_path <- normalizePath(so_path, mustWork = TRUE)
  dll <- dyn.load(so_path, local = TRUE, now = TRUE)
  entry <- getNativeSymbolInfo("hs_series_eval", PACKAGE = dll)$address
  evaluate <- function(p, alpha, tol = 2e-10, min_degree = 4L) {
    stopifnot(alpha > p$m - 0.5, tol > 0)
    opt <- degree_choice(max(p$x), max(p$tr), alpha, p$m, tol, min_degree)
    z <- .Call(entry, as.double(p$x), as.double(p$y), as.double(p$z),
               as.double(p$tr), alpha, p$m, opt$D)
    list(j = z[[1L]], euler = z[[2L]], psi = z[[3L]], degree = opt$D,
         truncation = opt$bound, roundoff_indicator = z[[4L]],
         retried=z[[5L]], initial_roundoff=z[[6L]], retry_bits=z[[7L]])
  }
  # Check all three invariants and a partial block before replacing the
  # reference implementation. A failed check leaves the R version callable.
  p <- list(m = 3L, x = c(1, 3, 0.6), y = c(0, 3, 0.11),
            z = c(0, 1, 0.006), tr = c(0.5, 1, 1.3))
  ref <- series_eval_reference(p, 3.25)
  val <- evaluate(p, 3.25)
  native <- evaluate
  if (val$retry_bits<113L) {
    native <- function(p, alpha, tol = 2e-10, min_degree = 4L) {
      if (p$m!=1L) return(evaluate(p,alpha,tol,min_degree))
      tryCatch(evaluate(p,alpha,tol,min_degree),error=function(e) {
        if (!grepl("after extended-precision retry",conditionMessage(e),fixed=TRUE)) stop(e)
        series_eval_reference(p,alpha,tol,min_degree)
      })
    }
  }
  err <- max(abs(c(val$j-ref$j, val$euler-ref$euler, val$psi-ref$psi)))
  if (!is.finite(err) || err > 1e-11)
    stop("Native Bessel recurrence disagrees with the reference")
  options(hs.retry.bits=val$retry_bits)
  assign("series_eval", native, envir = .GlobalEnv)
  TRUE
}

# ============================================================================
# The single-sample test with refitting
# ============================================================================
# Count all ties as exceedances. The conditional Monte Carlo interval
# estimates the ideal fitted-bootstrap tail at this fixed dataset and grid.
add_one <- function(t0, stars) (1 + sum(stars >= t0))/(1 + length(stars))

bootstrap_hs <- function(X, nodes, B, groups = NULL, tol = 2e-10) {
  n <- dim(X)[3L]
  m <- dim(X)[1L]
  if (n < 2L) stop("Use at least two observations for a goodness-of-fit test")
  f <- fit_wishart(X)
  if (is.null(groups)) groups <- list(main = seq_len(nodes$L))
  # All bootstraps use precisely the same nodes as the observed data.
  values <- matrix(NA_real_, B+1L, length(groups), dimnames=list(NULL,names(groups)))
  low <- high <- 0L
  degree <- truncation <- roundoff <- retried <- initial <- 0
  for (b in 0:B) {
    if (b == 0L) fb <- f else {
      # Section 11 uses identity precision, i.e. scale I/2 in rWishart.
      # Refit both parameters and recompute all residuals.
      fb <- fit_wishart(draw_wishart(n, m, f$alpha, diag(m)/2), check=FALSE)
      low <- low + fb$lower_hit
      high <- high + fb$upper_hit
    }
    s <- stein_stat(fb,nodes,tol)
    if (length(groups)==1L) values[b+1L,1L] <- s$stat else
      values[b+1L,] <- vapply(groups, function(g) mean(s$squares[g]), numeric(1))
    degree <- max(degree, s$degree)
    truncation <- max(truncation, s$truncation)
    roundoff <- max(roundoff, s$roundoff_indicator)
    retried <- retried+s$retried
    initial <- max(initial,s$initial_roundoff)
  }
  if (any(!is.finite(values))) stop("Nonfinite bootstrap statistic")
  t0 <- values[1L,1L]
  boot <- values[-1L,1L]
  exceed <- sum(boot >= t0)
  list(p = add_one(t0,boot), stat = t0, values = values, alpha = f$alpha,
       Sigma = f$Sigma, Omega = f$Omega, lower = f$lower_hit, upper = f$upper_hit,
       lo_rate = low/B, hi_rate = high/B, exceed = exceed, ties = sum(boot == t0),
       max_degree = degree, max_bound = truncation, roundoff = roundoff,
       retried_pairs = retried, initial_roundoff = initial)
}

# A reusable test for one sample. X has dimension c(m,m,n). No search over
# weights or seeds is performed. Keep B and the weight fixed before testing.
hankel_test <- function(X, B=999L, L=256L, seed=20261215L,
                        beta=(dim(X)[1L]+1)/2, trace_mean=1.25) {
  m <- dim(X)[1L]
  stopifnot(m %in% 1:3, length(B)==1L, B==as.integer(B), B>=1L, L>=1L,
            L==as.integer(L), beta>(m-1)/2, trace_mean>0)
  set.seed(seed, kind="L'Ecuyer-CMRG", normal.kind="Inversion", sample.kind="Rejection")
  nodes <- make_nodes(m,L,beta,trace_mean)
  z <- bootstrap_hs(X,nodes,B)
  z$tail_mc_ci95 <- unname(binom.test(z$exceed,B)$conf.int)
  z$B <- B
  z$nodes <- nodes$T
  z$weight <- c(beta=beta,a=nodes$a)
  z$seed <- seed
  z
}

# ============================================================================
# Data-generating mechanisms and pseudo-true targets
# ============================================================================
# Data-generating mechanisms for the full Hankel-Stein simulation.
# No seed changes, cluster setup, or file I/O here. Counts below are reference counts before timing adjustment.

design_scale <- function(m, scale = "I") {
  if (scale == "I") return(diag(m))
  if (scale == "corr") return(outer(seq_len(m),seq_len(m),function(i,j) .85^abs(i-j)))
  if (m < 2L || !scale %in% c("diagonal","rotated")) stop("Unknown scale or dimension")
  D <- diag(10^seq(0,-6,length.out=m))
  if (scale == "diagonal") return(D)
  # Deterministic orthogonal conjugation. Keep the eigenvalues fixed.
  v <- seq_len(m)
  Q <- diag(m) - (2/sum(v^2))*tcrossprod(v)
  S <- Q %*% D %*% t(Q)
  (S+t(S))/2
}

study_grid <- function(profile = "production") {
  profile <- match.arg(profile, c("production","pilot","smoke"))
  rows <- list()
  add <- function(family,scenario,m,n,alpha,scale="I",regime=family) {
    rows[[length(rows)+1L]] <<- data.frame(family=family,scenario=scenario,
          m=as.integer(m),n=as.integer(n),alpha=as.numeric(alpha),scale=scale,
          regime=regime,stringsAsFactors=FALSE)
  }
  # Primary size trials, local-to-boundary sequences and extreme scale trials.
  for (m in 2:3) {
    floor_a <- m-0.5
    k0 <- sum(trigamma(floor_a-(seq_len(m)-1)/2))-m/floor_a
    for (n in c(10L,25L,50L,100L,250L)) {
      add("null","null",m,n,floor_a+.05,regime="boundary_fixed")
      add("null","null",m,n,floor_a+1.2/sqrt(n*k0),regime="boundary_moving")
      add("null","null",m,n,m,regime="moderate")
      add("null","null",m,n,m+2,regime="interior")
      add("null","null",m,n,50,regime="large")
    }
    for (n in c(50L,100L)) for (sc in c("corr","diagonal","rotated"))
      add("null","null",m,n,m+2,sc,regime="matrix")
  }
  for (n in c(10L,50L,250L)) for (a in c(.55,2,50))
    add("null","null",1L,n,a,regime="scalar")
  # These four distributions are in the open null family, though some true
  # shapes fall outside the finite-sample fitting interval on purpose.
  for (n in c(10L,50L)) {
    add("null","null",3L,n,2.5+.5/n^2,regime="guard_lower")
    add("null","null",3L,n,95*n,regime="guard_upper")
  }
  for (n in c(25L,50L,100L,250L)) {
    for (sc in c("mixture","mixture_weak","directional","directional_weak",
                 "lognormal","inverse","shape_mix","contamination","trace_fixed"))
      add("alternative",sc,3L,n,5)
    for (sc in c("local_scale","local_weak","local_corr"))
      add("local",sc,3L,n,5)
  }
  for (n in c(25L,100L)) {
    for (sc in c("mixture","mixture_weak","directional","lognormal","inverse","contamination"))
      add("alternative",sc,2L,n,4)
    add("local","local_scale",2L,n,4)
  }
  for (sc in c("directional","mixture_weak")) add("alternative",sc,3L,50L,5,"corr")
  for (n in c(50L,250L)) add("alternative","lognormal",1L,n,2)
  for (n in c(50L,100L)) {
    for (sc in c("ar_dependence","paired_ties","rounded","change_point",
                 "one_outlier","below_range","all_equal"))
      add("stress",sc,3L,n,5)
  }
  # Append only, preserving IDs 1 through 155 and their simulation seeds.
  for (sc in c("copula_weak","bartlett_skew","tail_f16"))
    for (n in c(25L,50L,100L,250L)) add("alternative",sc,3L,n,5)
  z <- do.call(rbind,rows)
  # Reserve fixed IDs for common smoke and cross-method comparisons. A
  # profile changes counts only. Smoke is the prefix of this same design.
  key <- function(m,n,a,s) paste(m,n,sprintf("%.14g",a),s,sep="/")
  ids <- function(sc,m,n,a,s="I") {
    hit <- which(z$scenario==sc & z$m==m & z$n==n & z$alpha==a & z$scale==s)
    stopifnot(length(hit)==1L)
    hit
  }
  front <- c(ids("null",3,10,5),ids("null",3,50,5),
             ids("null",3,10,2.55),ids("null",3,50,2.55),
             ids("null",2,50,4),ids("null",3,50,5,"corr"),ids("null",1,50,2),
             vapply(c("directional","lognormal","local_scale","ar_dependence","mixture"),
                    ids,integer(1L),m=3,n=50,a=5))
  z <- z[c(front,setdiff(seq_len(nrow(z)),front)),,drop=FALSE]
  rownames(z) <- NULL
  z$id <- seq_len(nrow(z))
  base <- which(z$family=="null")
  keys <- key(z$m,z$n,z$alpha,z$scale)
  z$null_id <- base[match(keys,keys[base])]
  stopifnot(!anyDuplicated(keys[base]),!anyNA(z$null_id),
            !anyDuplicated(z[c("scenario","m","n","alpha","scale")]))
  z$reps <- as.integer(c(null=10000,alternative=2000,local=2000,stress=1000)[z$family])
  z$reps[1:4] <- 20000L
  if (profile=="pilot") z$reps <- 40L
  if (profile=="smoke") {
    z <- z[seq_along(front),,drop=FALSE]
    z$reps <- 2L
  }
  z[c("id","family","scenario","m","n","alpha","scale","reps","regime","null_id")]
}

# One complete dataset. Draw in identity coordinates before applying the
# specified fixed scale, so non-null directional structure is intentional.
generate_sample <- function(case) {
  m <- case$m
  n <- case$n
  a <- case$alpha
  sc <- case$scenario
  I <- diag(m)
  if (sc == "ar_dependence") {
    # Stationary Gaussian factors imply exactly Wishart marginals, with
    # lag-one covariance of entries equal to .8^2 times lag-zero covariance.
    df <- as.integer(2*a)
    stopifnot(df==2*a)
    Z <- matrix(rnorm(m*df*n),m*df,n)
    X <- array(0,c(m,m,n))
    for (i in seq_len(n)) {
      if (i>1L) Z[,i] <- 0.8*Z[,i-1L]+0.6*Z[,i]
      X[,,i] <- tcrossprod(matrix(Z[,i],m,df))
    }
  } else if (sc == "paired_ties") {
    X <- draw_wishart(ceiling(n/2),m,a)[,,ceiling(seq_len(n)/2),drop=FALSE]
  } else if (sc == "all_equal") {
    X <- array(2*a*I,c(m,m,n))
  } else if (sc == "below_range") {
    X <- draw_wishart(n,m,2,(a/2)*I)
  } else if (sc == "lognormal") {
    X <- array(0,c(m,m,n))
    if (m==1L) X[1,1,] <- (2*a)*exp(0.5*rnorm(n)) else {
      for (i in seq_len(n)) {
        Z <- matrix(rnorm(m*m),m,m)
        h <- eigen(.25*(Z+t(Z)),symmetric=TRUE)
        X[,,i] <- (2*a)*tcrossprod(sweep(h$vectors,2L,exp(h$values/2),"*"))
      }
    }
  } else if (sc == "inverse") {
    W <- draw_wishart(n,m,a+(m+1)/2)
    X <- array(0,c(m,m,n))
    for (i in seq_len(n)) X[,,i] <- (2*a)^2 * chol2inv(chol(W[,,i]))
  } else if (sc == "shape_mix") {
    X <- array(0,c(m,m,n))
    low <- runif(n)<.5
    for (aj in c(m,2*a)) {
      ii <- which(if (aj==m) low else !low)
      if (length(ii)) X[,,ii] <- draw_wishart(length(ii),m,aj,(a/aj)*I)
    }
  } else {
    X <- draw_wishart(n,m,a)
    if (sc=="copula_weak") {
      # For a spherical Wishart W, R=tr(W) and U=W/R are independent.
      # In 10% of observations use two iid U candidates. Keep the one
      # with larger tr(U^2) when R exceeds its median, smaller otherwise.
      # This changes only their dependence. Both marginals are unchanged.
      # For F the continuous CDF of tr(U^2), the new density ratio is
      # 1 + .10*sign(R-median(R))*(2*F(tr(U^2))-1), so TV = .10/4.
      ii <- which(runif(n)<.10)
      if (length(ii)) {
        tr_index <- seq.int(1L,m*m,by=m+1L)
        old <- matrix(X[,,ii,drop=FALSE],m*m)
        other <- matrix(draw_wishart(length(ii),m,a),m*m)
        R <- colSums(old[tr_index,,drop=FALSE])
        R2 <- colSums(other[tr_index,,drop=FALSE])
        larger <- colSums(other^2)/R2^2 > colSums(old^2)/R^2
        change <- which(larger == (R>qchisq(.5,2*a*m)))
        if (length(change))
          X[,,ii[change]] <- sweep(other[,change,drop=FALSE],2L,R[change]/R2[change],"*")
      }
    } else if (sc=="bartlett_skew") {
      # chol gives the transpose of the lower Bartlett factor. Replace
      # L[2,1] by an independent centered standardized gamma with skewness
      # one. Its mean and variance remain 0 and 1. Positive diagonal
      # entries and the full determinant distribution are unchanged.
      skew <- (rgamma(n,shape=4,rate=1)-4)/2
      for (i in seq_len(n)) {
        C <- chol(X[,,i])
        C[1,2] <- skew[i]
        X[,,i] <- crossprod(C)
      }
    } else if (sc=="tail_f16") {
      # Persistent heavy tails rather than isolated, fixed-size outliers.
      # Each trace is (2*a*m)*(14/16)*F(2*a*m,16) with independent
      # denominator across observations. Positive moments exist below 8.
      X <- sweep(X,3L,14/rchisq(n,16),"*")
    } else if (sc %in% c("mixture","mixture_weak","local_corr","change_point")) {
      rho <- switch(sc,mixture=.68,mixture_weak=.30,local_corr=.45,change_point=.5)
      sgn <- if (sc=="change_point") ifelse(seq_len(n)<=n/2,1,-1) else
        sample(c(-1,1),n,replace=TRUE)
      if (sc=="local_corr") sgn[runif(n)>1/sqrt(n)] <- 0
      for (d in c(-1,1)) {
        hit <- which(sgn==d)
        S <- I
        S[1,2] <- S[2,1] <- d*rho
        if (length(hit))
          X[,,hit] <- transform_batch(X[,,hit,drop=FALSE], t(chol(S)))
      }
    } else if (sc %in% c("directional","directional_weak")) {
      hit <- if (sc=="directional") seq_len(n) else which(runif(n)<.20)
      for (i in hit) {
        ev <- eigen(X[,,i],symmetric=TRUE,only.values=TRUE)$values
        X[,,i] <- diag(ev[sample.int(m)],nrow=m)
      }
    } else if (sc %in% c("contamination","local_scale","local_weak","one_outlier")) {
      if (sc=="one_outlier") {
        hit <- sample.int(n,1L)
        factor <- 6
      } else {
        prob <- switch(sc,contamination=.08,local_scale=2/sqrt(n),local_weak=.5/sqrt(n))
        hit <- which(runif(n)<prob)
        factor <- if (sc=="contamination") 4 else 1.55
      }
      if (length(hit)) X[,,hit] <- factor*X[,,hit,drop=FALSE]
    } else if (sc=="trace_fixed") {
      u <- colSums(matrix(X,m*m,n)[seq.int(1,m*m,by=m+1),,drop=FALSE])
      X <- sweep(X,3L,(2*a*m)/u,"*")
    } else if (sc=="rounded") {
      # Rounding entries of the Cholesky factor retains positive definiteness.
      for (i in seq_len(n)) {
        C <- round(chol(X[,,i])*4)/4
        diag(C) <- pmax(diag(C),.25)
        X[,,i] <- crossprod(C)
      }
    } else if (sc!="null") stop("Unrecognized data-generating model: ",sc)
  }
  if (case$scale!="I") X <- transform_batch(X,t(chol(design_scale(m,case$scale))))
  X
}

# Population references for the expected, unrestricted profile score. For the
# lognormal model the listed moments are exact GOE even moments, see design.md.
# mean_factor multiplies the baseline R scale matrix to give E[X].
design_targets <- function(grid = study_grid()) {
  lognormal_factor <- function(m) {
    if (m==1L) return(exp(1/8))
    moment <- if (m==2L) c(1,3,23,273,4353,86955,2085975,58396905,1868565825,
                        67266342675,2690619247575,118386592164225,5682542674572225) else
      c(1,4,38,530,9590,212310,5550930,167297130,5709453750,
        217622755350,9163151647650,422387987071050,21156696650038950)
    k <- seq_along(moment)-1L
    sum(moment / (8^k * factorial(2*k)))
  }
  refs <- lapply(seq_len(nrow(grid)), function(i) {
    r <- grid[i,]
    sc <- r$scenario
    a <- r$alpha
    m <- r$m
    n <- r$n
    mu <- 2*a
    g <- function(u) profile_g(u,m)
    D <- g(a)
    if (r$family=="stress") {
      D <- mu <- NA_real_
    } else if (sc %in% c("mixture","mixture_weak","local_corr")) {
      rho <- switch(sc,mixture=.68,mixture_weak=.30,local_corr=.45)
      pr <- if (sc=="local_corr") 1/sqrt(n) else 1
      D <- D+pr*log1p(-rho^2)
    } else if (sc %in% c("contamination","local_scale","local_weak")) {
      pr <- switch(sc,contamination=.08,local_scale=2/sqrt(n),local_weak=.5/sqrt(n))
      multiplier <- if (sc=="contamination") 4 else 1.55
      mu <- mu*(1+pr*(multiplier-1))
      D <- D+m*(pr*log(multiplier)-log1p(pr*(multiplier-1)))
    } else if (sc=="shape_mix") {
      D <- (g(m)+g(2*a))/2
    } else if (sc=="inverse") {
      D <- m*log(a)-sum(digamma(a+(m+1)/2-(seq_len(m)-1)/2))
    } else if (sc=="lognormal") {
      factor <- lognormal_factor(m)
      mu <- mu*factor
      D <- -m*log(factor)
    } else if (sc=="trace_fixed") {
      D <- D+m*(log(a*m)-digamma(a*m))
    } else if (sc=="tail_f16") {
      # With V=14/chi-square(16), E[V]=1 and E[log V]=log(7)-psi(8).
      D <- D+m*(log(7)-digamma(8))
    } else if (sc %in% c("copula_weak","bartlett_skew")) {
      # E[X]=2*a*I and E[log|X|] are preserved. For copula_weak use
      # isotropy, tr(X)=R and log|X|=m*log(R)+log|U|. For bartlett_skew
      # use the first two moments of L[2,1] and the unchanged diagonal.
      D <- g(a)
    } else if (!sc %in% c("null","directional","directional_weak")) {
      stop("Missing population target for ",sc)
    }
    exact <- sc %in% c("null","directional","directional_weak","copula_weak","bartlett_skew")
    aq <- if (is.na(D)) NA_real_ else if (exact) a else
      uniroot(function(u) g(u)-D, c((m-1)/2+1e-6,1e6),tol=1e-12,check.conv=TRUE)$root
    basis <- if (is.na(D)) "stress_omitted" else if (sc=="null") "true_parameter" else
      if (sc %in% c("directional","directional_weak")) "exact_spectral_match" else
        if (sc %in% c("copula_weak","bartlett_skew")) "exact_mean_logdet_match" else
        if (sc=="lognormal" && m>1L) "moment_series_then_root" else "analytic_gap_then_root"
    data.frame(id=r$id,population_gap=D,mean_factor=mu,pseudo_alpha=aq,pseudo_interior=aq>m-.5,
               target_basis=basis,stringsAsFactors=FALSE)
  })
  do.call(rbind,refs)
}

# ============================================================================
# Fixed budgets, reproducible streams, tests and comparators
# ============================================================================
# Simulate matched procedures using one fitted model, one set of nodes
# and exactly the same bootstrap samples. The statistic of interest is HS.
hs_seed <- function(s) {
  set.seed(as.integer(s),kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
}
hs_profile <- function(profile) {
  j <- match(profile,c("smoke","pilot","production"))
  stopifnot(!is.na(j))
  list(profile=profile, B=c(19L,99L,999L)[j],L=c(12L,96L,256L)[j],
       ngrids=c(2L,4L,20L)[j], n_est=c(8L,500L,50000L)[j],
       n_cond=c(2L,25L,2000L)[j], n_moment=c(1000L,15000L,300000L)[j],
       n_sens=c(2L,16L,2000L)[j], chunk=c(1L,4L,20L)[j],
       prefix=c(0L,30000000L,60000000L)[j], rev="HS-2.0")
}
main_seed <- function(i,r,cfg) as.integer(100000000+cfg$prefix+100000*i+r)
grid_seed <- function(i,g,cfg) as.integer(200000000+cfg$prefix+100*i+g)
sensitivity_seed <- function(i,r,cfg) as.integer(300000000+cfg$prefix+100000*i+r)
get_grid <- function(case,g,cfg) {
  seed <- grid_seed(case$id,g,cfg)
  hs_seed(seed)
  h <- make_nodes(case$m,cfg$L)
  h$ev <- matrix(vapply(seq_len(cfg$L),function(i)
    eigen(matrix(h$T[,,i],case$m),symmetric=TRUE,only.values=TRUE)$values,
    numeric(case$m)),nrow=case$m)
  h$seed <- seed
  h
}

all_statistics <- function(f, h) {
  n <- dim(f$Y)[3L]
  m <- h$m
  a <- f$alpha
  q <- pair_invariants(f$Y,h,a)
  b <- series_eval(q,a)
  means <- function(z) colMeans(matrix(z,n,h$L))
  sq <- n*means(b$psi)^2
  direct <- n*mean((means(b$j)-exp(-h$inv$tr))^2)
  # E exp{-tr(T Y / a)} = det(I+T/a)^(-a) after standardization.
  laplace <- n*mean((means(exp(-q$x))-exp(-a*colSums(log1p(h$ev/a))))^2)
  # svec in an orthonormal basis of real symmetric matrices.
  # For W(a,I) in precision parametrization, Cov(svec(Y)) = a I.
  I <- diag(m)
  keep <- which(upper.tri(I,diag=TRUE))
  z <- (matrix(f$Y,m*m,n)[keep,,drop=FALSE] - a*I[keep]) *
       sqrt((2-I[keep])/a)
  moment <- n*sum((tcrossprod(z)/n-diag(length(keep)))^2)
  c(HS=mean(sq),direct=direct,laplace=laplace,moment=moment,
    halfL=mean(sq[seq_len(h$L %/% 2L)]),alpha=a,
    low=as.numeric(f$lower_hit),high=as.numeric(f$upper_hit),
    degree=b$degree,bound=b$truncation,roundoff=b$roundoff_indicator,
    node_se=sd(sq)/sqrt(h$L),retried=b$retried,initial=b$initial_roundoff)
}

# The rank uses >= and an add-one correction. Retain every bootstrap statistic.
trial <- function(case,r,cfg,h) {
  force(h)  # An inline grid generator must finish before setting the data seed.
  id <- case$id
  n <- case$n
  m <- case$m
  B <- cfg$B
  grid <- 1L+(r-1L)%%cfg$ngrids
  seed <- main_seed(id,r,cfg)
  hs_seed(seed)
  tic <- proc.time()[3L]
  row <- data.frame(id=id,rep=r,grid=grid,seed=seed,node_seed=h$seed,
       B=B,L=cfg$L,error="",p=NA_real_,stat=NA_real_,exceed=NA_integer_,ties=NA_integer_,
       alpha_hat=NA_real_,lower_hit=NA,upper_hit=NA,boot_lo_rate=NA_real_,boot_hi_rate=NA_real_,
       elapsed=NA_real_,degree=NA_integer_,roundoff=NA_real_,bound=NA_real_,
       p_direct=NA_real_,p_laplace=NA_real_,p_moment=NA_real_,p_halfB=NA_real_,p_halfL=NA_real_,
       node_se=NA_real_,crit95=NA_real_,boot_mean=NA_real_,boot_sd=NA_real_,
       sigma_rel=NA_real_,omega_rel=NA_real_,gap=NA_real_,root_error=NA_real_,
       observed_cond=NA_real_,boot_alpha_mean=NA_real_,boot_alpha_sd=NA_real_,
       retried_pairs=NA_integer_,initial_roundoff=NA_real_,bootstrap_completed=0L, stringsAsFactors=FALSE)
  payload <- NULL
  b <- 0L
  ans <- tryCatch({
    X <- generate_sample(case)
    f <- fit_wishart(X)
    row$alpha_hat <- f$alpha
    row$lower_hit <- f$lower_hit
    row$upper_hit <- f$upper_hit
    row$gap <- f$gap
    row$root_error <- if (f$lower_hit || f$upper_hit) NA_real_ else abs(f$root_residual)
    row$observed_cond <- kappa(f$mean,exact=TRUE)
    if (case$family=="null") {
      S <- design_scale(m,case$scale)
      row$sigma_rel <- diag_rel_frob(f$Sigma,S)
      row$omega_rel <- diag_rel_frob(f$Omega,solve(S)/2)
    }
    v <- all_statistics(f,h)
    row$node_se <- unname(v["node_se"])
    payload <- list(Sigma=f$Sigma,Omega=f$Omega,observed=v,
                    boot=matrix(NA_real_,B,8L,dimnames=list(NULL,names(v)[1:8])))
    row$stat <- unname(v["HS"])
    mx <- v[9:11]
    retried <- unname(v["retried"])
    initial <- unname(v["initial"])
    for (b in seq_len(B)) {
      fb <- fit_wishart(draw_wishart(n,m,f$alpha,diag(m)/2),check=FALSE)
      vb <- all_statistics(fb,h)
      payload$boot[b,] <- vb[1:8]
      mx <- pmax(mx,vb[9:11])
      retried <- retried+unname(vb["retried"])
      initial <- max(initial,vb["initial"])
    }
    tab <- payload$boot
    if (any(!is.finite(c(v,tab,mx))) || min(tab[,1:5])<0) stop("Invalid statistic")
    tail <- colSums(sweep(tab[,1:5,drop=FALSE],2,v[1:5],">="))
    p <- (1+tail)/(B+1)
    row$p <- unname(p[1])
    row$p_direct <- unname(p[2])
    row$p_laplace <- unname(p[3])
    row$p_moment <- unname(p[4])
    row$p_halfL <- unname(p[5])
    row$p_halfB <- add_one(v[1],tab[seq_len((B-1L)%/%2L),1])
    row$exceed <- unname(tail[1])
    row$ties <- sum(tab[,1]==v[1])
    row$boot_lo_rate <- mean(tab[,7])
    row$boot_hi_rate <- mean(tab[,8])
    row$degree <- as.integer(mx[1])
    row$bound <- unname(mx[2])
    row$roundoff <- unname(mx[3])
    row$retried_pairs <- as.integer(retried)
    row$initial_roundoff <- initial
    row$boot_alpha_mean <- mean(tab[,6])
    row$boot_alpha_sd <- sd(tab[,6])
    row$crit95 <- unname(quantile(tab[,1],.95,type=1))
    row$boot_mean <- mean(tab[,1])
    row$boot_sd <- sd(tab[,1])
    row$bootstrap_completed <- B
    row
  },error=function(e) {
    row$error <- paste0(if (b>0) paste0("bootstrap ",b) else "sample", " / ",conditionMessage(e))
    row$bootstrap_completed <- max(0L,b-1L)
    row
  })
  ans$elapsed <- unname(proc.time()[3L]-tic)
  list(data=ans, archive=payload)
}

# Nested quadrature on an independent fixed sample, paired with a rotation.
quad_example <- function(case,cfg) {
  m <- case$m
  sizes <- sort(unique(c(8,16,32,64,96,128,256,512,1024,2048,cfg$L)))
  if (cfg$profile=="smoke") sizes <- sizes[sizes<=96L]
  O <- qr.Q(qr(matrix(rnorm(m*m),m,m)))
  X <- generate_sample(case)
  fit <- fit_wishart(X)
  rot <- fit_wishart(transform_batch(X,O))
  T <- make_nodes(m,max(sizes))
  s <- stein_stat(fit,T)
  fixed <- stein_stat(rot,T)$squares
  paired <- stein_stat(rot,use_nodes(transform_batch(T$T,O)))$squares
  do.call(rbind,lapply(sizes,function(L) {
    j <- seq_len(L)
    data.frame(id=case$id,m=m,n=case$n,alpha=case$alpha,scenario=case$scenario,L=L,
       stat=mean(s$squares[j]),node_mcse=sd(s$squares[j])/sqrt(L),
       abs_gap_to_largest=abs(mean(s$squares[j])-s$stat),
       rotation_fixed_nodes=abs(mean(s$squares[j]-fixed[j])),
       rotation_paired_nodes=abs(mean(s$squares[j]-paired[j])))
  }))
}

# End-to-end identity checks, including the additional comparators.
verify_engine <- function() {
  out <- method_checks()
  check <- function(label,d,tol) {
    err <- max(abs(d))
    out <<- rbind(out,data.frame(check=label,error=err,tolerance=tol,
                                  pass=is.finite(err) && err<=tol))
  }
  cfg <- hs_profile("smoke")
  cases <- study_grid("smoke")
  for (i in c(1L,5L,7L)) {
    cell <- cases[i,]
    h <- get_grid(cell,1L,cfg)
    row <- trial(cell,1L,cfg,h)
    stopifnot(row$data$error=="")
    hs_seed(row$data$seed)
    x <- generate_sample(cell)
    a <- bootstrap_hs(x,h,cfg$B)
    check(paste("Direct bootstrap replay m",cell$m),
          c(a$values[,1]-c(row$archive$observed[1],row$archive$boot[,1]),a$p-row$data$p),1e-10)
    check(paste("All ranks m",cell$m),
          c(row$data$p,row$data$p_direct,row$data$p_laplace,row$data$p_moment,row$data$p_halfL)-
          vapply(1:5,function(j)add_one(row$archive$observed[j],row$archive$boot[,j]),numeric(1)),1e-12)
    f <- fit_wishart(x)
    Z <- f$Y/f$alpha
    lap <- vapply(seq_len(h$L),function(j) {
      T <- matrix(h$T[,,j],cell$m)
      empirical <- mean(vapply(seq_len(cell$n),function(k)exp(-sum(T*Z[,,k])),numeric(1)))
      (empirical-det(diag(cell$m)+T/f$alpha)^(-f$alpha))^2
    },numeric(1))
    check(paste("Laplace benchmark m",cell$m),row$archive$observed[3]-cell$n*mean(lap),1e-10)
  }
  out
}

# ============================================================================
# Paired sensitivity and weight validation
# ============================================================================
# Paired sensitivity experiments, independent of the primary test simulations.
# See notes/sensitivity.md in the run directory.

hs_sens_layout <- function(case, profile) {
  prm <- switch(profile,
    production=list(L=256L, B=c(999L,199L,399L,1999L)),
    pilot=list(L=96L, B=c(99L,19L,49L,199L)),
    smoke=list(L=8L, B=c(9L,4L,6L,19L)),
    stop("Unrecognized sensitivity profile"))
  k <- prm$L
  q <- prm$B
  Ls <- c(k %/% 4L,k %/% 2L,2L*k)
  extra <- c("other_grid","fitted_scale",if (case$family=="null") c("oracle_shape","oracle"))
  weight_names <- c("beta1_mu075","beta1_mu175","beta2_mu075","beta2_mu125","beta2_mu175")
  nm <- c("main",paste0("B",q[-1L]),paste0("L",Ls),extra,weight_names)
  np <- length(nm)-length(weight_names)
  bf <- c(rep(1,np),1,1,2,2,2)
  mu <- c(rep(1.25,np),0.75,1.75,0.75,1.25,1.75)
  beta <- (case$m+1)/2 * bf
  data.frame(change=nm, B=c(q,rep(q[1L],length(nm)-4L)),
             L=c(rep(k,4L),Ls,rep(k,length(nm)-7L)),
             candidate=nm %in% c("main",weight_names), beta_factor=bf,
             mean_trace=mu, beta=beta, a=case$m*beta/mu, stringsAsFactors=FALSE)
}

# Common Bartlett variates. Transforming the same uniforms by two
# chi-square quantiles gives correct marginals at different shape values.
hs_sens_bartlett <- function(m, n, alpha, true_alpha=NULL) {
  Z <- array(0,c(m,m,n))
  U <- matrix(runif(n*m),n,m)
  for (i in seq_len(m)) {
    if (i>1L) Z[i,seq_len(i-1L),] <- rnorm((i-1L)*n)
  }
  sample_at <- function(a) {
    A <- Z
    for (i in seq_len(m)) A[i,i,] <- sqrt(qchisq(U[,i],2*a+1-i))
    X <- array(0,c(m,m,n))
    for (i in seq_len(m)) for (j in seq_len(i)) {
      v <- A[i,1L,]*A[j,1L,]
      if (j>1L) for (l in 2:j) v <- v + A[i,l,]*A[j,l,]
      X[i,j,] <- X[j,i,] <- v
    }
    X
  }
  list(base=sample_at(alpha),
       truth=if (!is.null(true_alpha)) sample_at(true_alpha) else NULL)
}

hs_sens_compute <- function(case, seed, v) {
  set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
  m <- case$m
  n <- case$n
  B <- v$B[1L]
  L <- v$L[1L]
  oracle <- case$family=="null"
  X <- generate_sample(case)
  f <- fit_wishart(X)
  A <- t(chol(f$Sigma))
  if (oracle) A0 <- t(chol(design_scale(m,case$scale)))
  block <- seq_len(L)
  # The second L nodes give an independent grid and the 2L extension.
  T1 <- make_nodes(m,2L*L,beta=v$beta[1L],trace_mean=1.25)$T
  T2 <- make_nodes(m,L,beta=2*v$beta[1L],trace_mean=1.25)$T
  mainT <- T1[,,block,drop=FALSE]
  nodes <- use_nodes(mainT)
  weights <- which(v$candidate & v$change!="main")
  listT <- lapply(weights,function(j) {
    T <- if (v$beta_factor[j]==1) mainT else T2
    T * (v$mean_trace[j]/1.25)
  })
  all_nodes <- use_nodes(array(c(T1,unlist(listT,use.names=FALSE)),c(m,m,(2L+length(weights))*L)))
  extra_nodes <- use_nodes(all_nodes$T[,,-block,drop=FALSE])
  ix <- lapply(seq_len(nrow(v)),function(j) seq_len(v$L[j]))
  ix[[match("other_grid",v$change)]] <- block+L
  for (h in seq_along(weights)) ix[[weights[h]]] <- block+(1L+h)*L
  values <- matrix(NA_real_,nrow=max(v$B)+1L,ncol=nrow(v),dimnames=list(NULL,v$change))
  auxiliary <- v$change %in% c("fitted_scale","oracle_shape","oracle")
  errors <- rep("",nrow(v))
  # Evaluate baseline nodes separately, keeping the same degree-selection
  # rule for observed, reference, expanded B and oracle statistics. Group
  # extra nodes for speed. Isolate any grid that fails a numerical guard.
  separate <- function(fb,j) {
    tryCatch(stein_stat(fb,use_nodes(all_nodes$T[,,ix[[j]],drop=FALSE]))$stat,
      error=function(e) {
        errors[j] <<- conditionMessage(e)
        NA_real_
      })
  }
  aux_fit <- function(Xstar, name) {
    tryCatch(stein_stat(fit_wishart(Xstar,check=FALSE),nodes)$stat,
      error=function(e) {
        errors[match(name,v$change)] <<- conditionMessage(e)
        NA_real_
      })
  }
  lo <- hi <- 0L
  for (b in 0:max(v$B)) {
    if (b==0L) {
      fb <- f
    } else {
      z <- hs_sens_bartlett(m,n,f$alpha,if (oracle && b<=B) case$alpha else NULL)
      # Section 11 uses identity precision, hence conventional scale I/2.
      fb <- fit_wishart(z$base/2,check=FALSE)
      if (b<=B) {
        lo <- lo+fb$lower_hit
        hi <- hi+fb$upper_hit
        # Same base Wishart sample under the estimated conventional scale.
        values[b+1L,"fitted_scale"] <- aux_fit(transform_batch(z$base,A),"fitted_scale")
        if (oracle) {
          values[b+1L,"oracle_shape"] <- aux_fit(z$truth/2,"oracle_shape")
          values[b+1L,"oracle"] <- aux_fit(transform_batch(z$truth,A0),"oracle")
        }
      }
    }
    active <- which(!auxiliary & v$B>=b & !nzchar(errors))
    if (length(active)) {
      squares <- tryCatch(c(stein_stat(fb,nodes)$squares,
                  if (b<=B) stein_stat(fb,extra_nodes)$squares),error=function(e) NULL)
      if (is.null(squares)) {
        values[b+1L,active] <- vapply(active,function(j) separate(fb,j),numeric(1))
      } else {
        values[b+1L,active] <- vapply(ix[active],function(ids) mean(squares[ids]),numeric(1))
      }
    }
    if (b==0L) values[1L,auxiliary] <- values[1L,1L]
  }
  v$alpha_hat <- f$alpha
  v$lower_hit <- f$lower_hit
  v$upper_hit <- f$upper_hit
  v$main_boot_lo <- lo/B
  v$main_boot_hi <- hi/B
  v$stat <- as.numeric(values[1L,])
  for (i in seq_len(nrow(v))) {
    stars <- values[seq_len(v$B[i])+1L,i]
    if (any(!is.finite(c(v$stat[i],stars)))) {
      if (!nzchar(errors[i])) errors[i] <- "Nonfinite statistic in paired study"
    } else {
      v$exceed[i] <- sum(stars >= v$stat[i])
      v$p[i] <- (1+v$exceed[i])/(1+v$B[i])
      v$ties[i] <- sum(stars == v$stat[i])
    }
  }
  v$error <- errors
  v$abs_change <- abs(v$p-v$p[1L])
  v$flip_05 <- (v$p<=.05)!=(v$p[1L]<=.05)
  v
}

sensitivity_one <- function(case,seed,profile) {
  stopifnot(nrow(case)==1L,length(seed)==1L,is.finite(seed))
  v <- data.frame(case[c("id","family","scenario","m","n","alpha","scale")],
      profile=profile,seed=seed,fold=if (seed%%2L==0L) "development" else "validation",
      hs_sens_layout(case,profile),alpha_hat=NA_real_,lower_hit=NA,upper_hit=NA,
      main_boot_lo=NA_real_,main_boot_hi=NA_real_,stat=NA_real_,exceed=NA_integer_,
      p=NA_real_,ties=NA_integer_,error="",abs_change=NA_real_,flip_05=NA,
      row.names=NULL,stringsAsFactors=FALSE)
  tryCatch(hs_sens_compute(case,seed,v),error=function(e) {
    v$error <- conditionMessage(e)
    v
  })
}

# Compact within-case estimates. Changes are always relative to the primary
# p-value of the same dataset and use only matched, successful trials.
hs_sens_line <- function(x, planned=NA_integer_) {
  tags <- c("id","family","scenario","m","n","alpha","scale","change",
            "B","L","beta","a","candidate","beta_factor","mean_trace")
  avg <- function(v) if(length(v)) mean(v) else NA_real_
  se <- function(v) if(length(v)>=2L) sd(v)/sqrt(length(v)) else NA_real_
  ok <- x$valid
  p <- x$p[ok]
  matched <- ok & is.finite(x$p0)
  p0 <- x$p0[matched]
  p1 <- x$p[matched]
  gap <- p1-p0
  delta <- as.numeric(p1<=.05)-as.numeric(p0<=.05)
  nb <- length(p)
  rej <- sum(p<=.05)
  width <- if(nb) binom.test(rej,nb)$conf.int else c(NA_real_,NA_real_)
  grid <- x$B[1L]+1L
  d <- if(x$family[1L]=="null" && nb) {
    counts <- tabulate(round(p*grid),nbins=grid)
    max(abs(cumsum(counts)/nb - seq_len(grid)/grid))
  } else NA_real_
  data.frame(x[1L,tags], planned=planned, attempted=nrow(x),valid=nb,
    failures=nrow(x)-nb,missing=if(is.na(planned)) NA_integer_ else max(0L,planned-nrow(x)),
    paired=length(p1), grid_ref_05=floor(.05*grid)/grid,
    rate_01=avg(p<=.01),rate_05=avg(p<=.05),rate_10=avg(p<=.10),
    rate_05_low=width[1L],rate_05_high=width[2L],mean_p=avg(p),grid_D=d,
    mean_abs_p_change=avg(abs(gap)),p95_abs_change=if(length(gap))
      unname(quantile(abs(gap),.95)) else NA_real_,
    mean_p_change=avg(gap),flip_rate_05=avg(delta!=0),flip_mcse=se(delta!=0),
    gain_rate_05=avg(delta>0),loss_rate_05=avg(delta<0),
    paired_delta_05=avg(delta),paired_mcse=se(delta),row.names=NULL)
}

# Reduce one setting at a time. In production the raw table can have several
# million rows. Match numeric seeds within each setting, avoiding composite
# integer keys (which can overflow) and full copies of the raw table.
hs_sens_case <- function(x,planned) {
  if(anyNA(x$seed) || anyNA(x$change)) stop("Missing sensitivity key")
  groups <- split(seq_len(nrow(x)),x$change,drop=TRUE)
  layout <- hs_sens_layout(x[1L,,drop=FALSE],x$profile[1L])
  j <- match(x$change,layout$change)
  if(anyNA(j) || !isTRUE(all(x$B==layout$B[j] & x$L==layout$L[j] &
                      x$candidate==layout$candidate[j])))
    stop("Sensitivity variants or settings disagree with the specified profile")
  if(any(vapply(groups,function(i) anyDuplicated(x$seed[i])>0L,logical(1L))))
    stop("Duplicated sensitivity key")
  # Reconstruct pairing fields and verify stored add-one ranks.
  x$valid <- !is.na(x$error) & !nzchar(x$error) & is.finite(x$p) &
     is.finite(x$stat) & x$stat>=0 & is.finite(x$exceed) &
     x$exceed>=0 & x$exceed<=x$B & x$exceed==round(x$exceed) &
     abs(x$p*(x$B+1)-1-x$exceed)<1e-7
  x$valid[is.na(x$valid)] <- FALSE
  x$fold <- ifelse(x$seed%%2L==0L,"development","validation")
  main <- x$change=="main" & x$valid
  x$p0 <- x$p[main][match(x$seed,x$seed[main])]
  tab <- do.call(rbind,lapply(groups,function(i)
    hs_sens_line(x[i,,drop=FALSE],planned)))
  w <- which(x$candidate & x$family %in% c("null","alternative","local"))
  folds <- if(length(w)) do.call(rbind,lapply(
      split(w,list(x$change[w],x$fold[w]),drop=TRUE),function(i) {
        fold <- x$fold[i[1L]]
        expected <- if(fold=="development") floor(planned/2) else ceiling(planned/2)
        data.frame(hs_sens_line(x[i,,drop=FALSE],expected),fold=fold)
      })) else NULL
  list(tab=tab,folds=folds)
}

# Predeclared exercise. Average each alternative/local setting with equal
# weight. Use the development half to nominate a single weight. The primary
# study always uses its predeclared weight, independent of this nomination.
sensitivity_tables <- function(raw,plan=NULL) {
  sel <- data.frame(status="NO_DATA",candidate=NA_character_,beta_factor=NA_real_,
                    mean_trace=NA_real_,validation_mean_power=NA_real_,
                    validation_gain=NA_real_,gain_mcse=NA_real_,
                    validation_worst_null_gap=NA_real_,lower_size=NA_real_,
                    upper_size=NA_real_,null_cases=NA_integer_,power_cases=NA_integer_,
                    stringsAsFactors=FALSE)
  # Stable column names for empty or interrupted work.
  if(is.null(raw) || !NROW(raw)) {
    empty <- data.frame(id=integer(),family=character(),scenario=character(),m=integer(),
       n=integer(),alpha=numeric(),scale=character(),change=character(),B=integer(),
       L=integer(),beta=numeric(),a=numeric(),candidate=logical(),beta_factor=numeric(),
       mean_trace=numeric(),planned=integer(),attempted=integer(),valid=integer(),
       failures=integer(),missing=integer(),paired=integer(),grid_ref_05=numeric(),
       rate_01=numeric(),rate_05=numeric(),rate_10=numeric(),rate_05_low=numeric(),
       rate_05_high=numeric(),mean_p=numeric(),grid_D=numeric(),mean_abs_p_change=numeric(),
       p95_abs_change=numeric(),mean_p_change=numeric(),flip_rate_05=numeric(),
       flip_mcse=numeric(),gain_rate_05=numeric(),loss_rate_05=numeric(),
       paired_delta_05=numeric(),paired_mcse=numeric())
    return(list(sensitivity_summary=empty,
       sensitivity_weight_cases=data.frame(empty,fold=character()),
       sensitivity_weights=data.frame(change=character(),beta_factor=numeric(),
         mean_trace=numeric(),dev_mean_power=numeric(),dev_worst_null_gap=numeric(),
         eligible=logical(),selected=logical()), sensitivity_selection=sel))
  }
  profile <- unique(raw$profile)
  if(length(profile)!=1L || anyNA(profile)) stop("Mixed or missing sensitivity profile")
  if(anyNA(raw$id)) stop("Missing sensitivity setting")
  ids <- unique(raw$id)
  stopifnot(is.null(plan) || (!anyDuplicated(plan$id) && all(ids %in% plan$id)))
  blocks <- lapply(split(seq_len(nrow(raw)),raw$id,drop=TRUE),function(i) {
    expected <- if(is.null(plan)) NA_integer_ else plan$reps[match(raw$id[i[1L]],plan$id)]
    hs_sens_case(raw[i,,drop=FALSE],expected)
  })
  tab <- do.call(rbind,lapply(blocks,`[[`,"tab"))
  tab <- tab[order(tab$change,tab$id),]
  rownames(tab) <- NULL
  folds <- do.call(rbind,lapply(blocks,`[[`,"folds"))
  if(!NROW(folds)) {
    ans <- sensitivity_tables(NULL)
    ans$sensitivity_summary <- tab
    ans$sensitivity_selection$status <- "INCOMPLETE"
    return(ans)
  }
  folds <- folds[order(folds$fold,folds$change,folds$id),]
  rownames(folds) <- NULL
  # Only the prespecified development score is used in this ranking.
  by_change <- split(folds,folds$change)
  scores <- do.call(rbind,lapply(by_change,function(z) {
    dev <- z[z$fold=="development",,drop=FALSE]
    nul <- dev$family=="null"
    power <- dev$rate_05[!nul]
    s <- dev$rate_05[nul]
    data.frame(change=z$change[1L],beta_factor=z$beta_factor[1L],
       mean_trace=z$mean_trace[1L],dev_mean_power=if(length(power)) mean(power) else NA_real_,
       dev_worst_null_gap=if(length(s)) max(abs(s-.05)) else NA_real_,
       eligible=FALSE,selected=FALSE)
  }))
  rownames(scores) <- NULL
  sel$null_cases <- length(unique(folds$id[folds$family=="null"]))
  sel$power_cases <- length(unique(folds$id[folds$family!="null"]))
  fitted <- 6L
  finished <- !is.null(plan) && all(plan$id %in% ids) &&
    nrow(scores)==fitted && sel$null_cases>0 && sel$power_cases>0 &&
    nrow(folds)==2L*fitted*(sel$null_cases+sel$power_cases) &&
    all(folds$planned==folds$valid & folds$planned==folds$attempted &
        folds$valid==folds$paired)
  if(!isTRUE(finished)) {
    sel$status <- "INCOMPLETE"
  } else if(any(folds$valid<200L) || profile!="production") {
    sel$status <- "TOO_FEW_TRIALS"
  } else {
    scores$eligible <- scores$dev_worst_null_gap<=.03+1e-12
    possible <- which(scores$eligible)
    if(!length(possible)) {
      sel$status <- "NO_ELIGIBLE_WEIGHT"
    } else {
      winner <- possible[order(-scores$dev_mean_power[possible],
           scores$change[possible]!="main",scores$change[possible])[1L]]
      scores$selected[winner] <- TRUE
      sel$candidate <- scores$change[winner]
      sel$beta_factor <- scores$beta_factor[winner]
      sel$mean_trace <- scores$mean_trace[winner]
      validation <- folds[folds$change==sel$candidate & folds$fold=="validation",,drop=FALSE]
      q <- validation[validation$family=="null",]
      h <- validation[validation$family!="null",]
      sel$validation_mean_power <- mean(h$rate_05)
      sel$validation_gain <- mean(h$paired_delta_05)
      sel$gain_mcse <- sqrt(sum(h$paired_mcse^2))/nrow(h)
      sel$validation_worst_null_gap <- max(abs(q$rate_05-.05))
      ci <- vapply(seq_len(nrow(q)),function(i)
        binom.test(round(q$valid[i]*q$rate_05[i]),q$valid[i],
                   conf.level=1-.05/nrow(q))$conf.int,numeric(2L))
      sel$lower_size <- min(ci[1L,])
      sel$upper_size <- max(ci[2L,])
      sel$status <- if (sel$lower_size>=.02 && sel$upper_size<=.08) "SIZE_WITHIN_MARGIN" else
        if(any(ci[1L,]>.08 | ci[2L,]<.02)) "SIZE_OUTSIDE_MARGIN" else "SIZE_INCONCLUSIVE"
    }
  }
  list(sensitivity_summary=tab,sensitivity_weight_cases=folds,
       sensitivity_weights=scores,sensitivity_selection=sel)
}

# ============================================================================
# Estimation and numerical conditioning
# ============================================================================
# Sampling and conditioning checks for the safeguarded joint MLE.
# The caller controls the RNG. No implicit package installation or file I/O.
# Sigma is the conventional scale, Omega = solve(Sigma) / 2.
#
# On failure the affected replication is counted and its first error retained.
# Every empirical denominator is the number of successful replications.

diag_rel_frob <- function(x, reference) {
  norm(x - reference, "F") / norm(reference, "F")
}

diag_rrmse <- function(x) if (length(x)) 100 * sqrt(mean(x^2)) else NA_real_

# Delta method applied to the Monte Carlo mean of the squared errors.
diag_rrmse_mcse <- function(x) {
  if (length(x) < 2L || !any(x != 0)) return(NA_real_)
  50 * sd(x^2) / sqrt(length(x) * mean(x^2))
}

diag_mean <- function(x) if (length(x)) mean(x) else NA_real_
diag_max  <- function(x) if (length(x)) max(x) else NA_real_
diag_q95  <- function(x) {
  if (length(x)) unname(quantile(x, 0.95, names = FALSE)) else NA_real_
}

estimation_task <- function(m, n, alpha, R) {
  stopifnot(m >= 1, n >= 2, alpha > m - 0.5, R >= 1)
  I <- diag(m)
  off <- (seq_len(m) - 1) / 2
  g <- function(a) sum(digamma(a - off)) - m * log(a)
  kap <- function(a) sum(trigamma(a - off)) - m / a
  # Theory for I scale. The matrix norm error below is relative Frobenius.
  # The standardized shape influence and the Wishart sample mean are
  # orthogonal. The precision and scale errors have the same linearized norm.
  rel_var_a <- 1 / (alpha^2 * kap(alpha))
  rel_var_mat <- (m + 1) / (2 * alpha) + rel_var_a
  # D = mean(log|X|) - log|mean(X)|. Orthogonally symmetric normalized
  # Wishart proportions are independent of the sum, giving the variance below.
  expected_D <- g(alpha) - g(n * alpha)
  var_D <- sum(trigamma(alpha - off)) / n - sum(trigamma(n * alpha - off))
  z <- qnorm(0.975)
  labels <- c("da", "ds", "do", "bs", "bo", "lo", "hi", "ca", "cs", "co",
              "D", "score", "ystd", "mean_error", "inverse")
  work <- matrix(NA_real_, R, length(labels), dimnames = list(NULL, labels))
  msg <- ""
  for (r in seq_len(R)) {
    result <- tryCatch({
      x <- draw_wishart(n, m, alpha, I)
      f <- fit_wishart(x)
      a <- f$alpha
      s <- f$Sigma
      o <- f$Omega
      # Plug-in log-Wald coverage for the scalar shape and first diagonal
      # entries. The reference approximation assumes inactive safeguards.
      se_a <- 1 / (a * sqrt(n * kap(a)))
      se_d <- sqrt(se_a^2 + 1 / (n * a))
      # Score per observation after profiling. At a binding constraint
      # only a violation of the one-sided optimality condition counts.
      score <- f$gap - g(a)
      viol <- if (f$lower_hit) max(score, 0) else if (f$upper_hit) {
        max(-score, 0)
      } else abs(score)
      ybar <- matrix(rowMeans(matrix(f$Y, m * m, n)), m, m)
      xbar <- matrix(rowMeans(matrix(x, m * m, n)), m, m)
      row <- c(a / alpha - 1,
               diag_rel_frob(s, I), diag_rel_frob(o, I / 2),
               sum(diag(s)) / m - 1, 2 * sum(diag(o)) / m - 1,
               f$lower_hit, f$upper_hit,
               abs(log(a / alpha)) <= z * se_a,
               abs(log(s[1, 1])) <= z * se_d,
               abs(log(2 * o[1, 1])) <= z * se_d,
               f$gap, viol, diag_rel_frob(ybar, a * I),
               diag_rel_frob(xbar, 2 * alpha * I),
               diag_rel_frob(2 * o %*% s, I))
      if (length(row) != length(labels) || !all(is.finite(row)))
        stop("Missing or nonfinite MLE diagnostic")
      row
    }, error = function(e) e)
    if (inherits(result, "error")) {
      if (!nzchar(msg)) msg <- conditionMessage(result)
    } else work[r, ] <- result
  }
  w <- work[is.finite(work[, 1L]), , drop = FALSE]
  k <- nrow(w)
  da <- w[, "da"]
  ds <- w[, "ds"]
  dO <- w[, "do"]
  # Errors and Monte Carlo standard errors with suffix _pct are in percent.
  data.frame(
    m = m, n = n, alpha = alpha, reps = R, successes = k, failures = R - k,
    alpha_bias_pct = 100 * diag_mean(da),
    alpha_bias_mcse_pct = if (k > 1L) 100 * sd(da) / sqrt(k) else NA_real_,
    alpha_rmse_pct = diag_rrmse(da),
    sigma_rmse_pct = diag_rrmse(ds),
    omega_rmse_pct = diag_rrmse(dO),
    sigma_trace_bias_pct = 100 * diag_mean(w[, "bs"]),
    omega_trace_bias_pct = 100 * diag_mean(w[, "bo"]),
    alpha_rmse_mcse_pct = diag_rrmse_mcse(da),
    sigma_rmse_mcse_pct = diag_rrmse_mcse(ds),
    omega_rmse_mcse_pct = diag_rrmse_mcse(dO),
    alpha_abs_error_p95_pct = 100 * diag_q95(abs(da)),
    sigma_error_p95_pct = 100 * diag_q95(ds),
    omega_error_p95_pct = 100 * diag_q95(dO),
    lower_hit_pct = 100 * diag_mean(w[, "lo"]),
    upper_hit_pct = 100 * diag_mean(w[, "hi"]),
    alpha_cover95_pct = 100 * diag_mean(w[, "ca"]),
    sigma11_cover95_pct = 100 * diag_mean(w[, "cs"]),
    omega11_cover95_pct = 100 * diag_mean(w[, "co"]),
    interior_alpha_rse_pct = 100 * sqrt(rel_var_a / n),
    interior_sigma_rrmse_pct = 100 * sqrt(rel_var_mat / n),
    interior_omega_rrmse_pct = 100 * sqrt(rel_var_mat / n),
    xbar_rmse_pct = diag_rrmse(w[, "mean_error"]),
    exact_xbar_rrmse_pct = 100 * sqrt((m + 1) / (2 * n * alpha)),
    gap_mean = diag_mean(w[, "D"]), exact_gap_mean = expected_D,
    gap_sd = if (k > 1L) sd(w[, "D"]) else NA_real_,
    exact_gap_sd = sqrt(var_D),
    gap_mean_z = if (k > 0L && var_D > 0)
      (mean(w[, "D"]) - expected_D) / sqrt(var_D / k) else NA_real_,
    profile_kkt_max = diag_max(w[, "score"]),
    standardized_mean_rel_max = diag_max(w[, "ystd"]),
    inverse_rel_max = diag_max(w[, "inverse"]),
    first_error = msg, stringsAsFactors = FALSE
  )
}

# Congruence experiments separate numerical discrepancies from sampling error.
# The same data are used across all scales within a replication. The reference
# transforms are analytic, including the inverse of the known A. Pullback
# comparisons can expose lost precision in the smallest eigendirections.
conditioning_checks <- function(m = 3L, n = 50L, shapes = c(5, 50), R = 40L) {
  stopifnot(m >= 2L, n >= 2L, all(shapes > m - 0.5), R > 0L)
  cases <- data.frame(case = c("rotation", "cond_1e4", "cond_1e8", "cond_1e12",
                               "tiny_scale", "huge_scale"),
                      cond = c(1, 1e4, 1e8, 1e12, 1, 1),
                      scale = c(1, 1, 1, 1, 1e-120, 1e120),
                      stringsAsFactors = FALSE)
  # Residuals related by a common orthogonal conjugation have the same
  # Gram matrix. This checks standardization before any quadrature.
  residual_gram <- function(f) {
    U <- matrix(f$Y / f$alpha, m * m, n) - as.vector(diag(m))
    crossprod(U)
  }
  labels <- c("alpha", "sigma", "omega", "sigma_pullback", "omega_pullback",
              "gap_abs", "cutoff_changed", "gram", "standardization")
  results <- vector("list", length(shapes) * nrow(cases))
  out <- 0L
  for (alpha in shapes) {
    work <- array(NA_real_, c(R, length(labels), nrow(cases)))
    messages <- rep("", nrow(cases))
    for (r in seq_len(R)) {
      baseline <- tryCatch({
        x <- draw_wishart(n, m, alpha, diag(m))
        fit_wishart(x)
      }, error = function(e) e)
      if (inherits(baseline, "error")) {
        messages[!nzchar(messages)] <- conditionMessage(baseline)
        next
      }
      base_gram <- residual_gram(baseline)
      Q <- qr.Q(qr(matrix(rnorm(m * m), m, m)))
      for (j in seq_len(nrow(cases))) {
        trial <- tryCatch({
          d <- sqrt(cases$scale[j]) *
            exp(seq(0, -0.5 * log(cases$cond[j]), length.out = m))
          A <- Q %*% diag(d)
          Ai <- diag(1 / d) %*% t(Q)
          y <- x
          for (i in seq_len(n)) {
            B <- A %*% x[, , i] %*% t(A)
            y[, , i] <- (B + t(B)) / 2
          }
          f <- fit_wishart(y)
          ybar <- matrix(rowMeans(matrix(f$Y, m * m, n)), m, m)
          v <- c(abs(f$alpha / baseline$alpha - 1),
                 diag_rel_frob(f$Sigma, A %*% baseline$Sigma %*% t(A)),
                 diag_rel_frob(f$Omega, t(Ai) %*% baseline$Omega %*% Ai),
                 diag_rel_frob(Ai %*% f$Sigma %*% t(Ai), baseline$Sigma),
                 diag_rel_frob(t(A) %*% f$Omega %*% A, baseline$Omega),
                 abs(f$gap - baseline$gap),
                 f$lower_hit != baseline$lower_hit || f$upper_hit != baseline$upper_hit,
                 diag_rel_frob(residual_gram(f), base_gram),
                 diag_rel_frob(ybar, f$alpha * diag(m)))
          if (length(v) != length(labels) || !all(is.finite(v)))
            stop("Missing or nonfinite paired discrepancy")
          v
        }, error = function(e) e)
        if (inherits(trial, "error")) {
          if (!nzchar(messages[j])) messages[j] <- conditionMessage(trial)
        } else work[r, , j] <- trial
      }
    }
    for (j in seq_len(nrow(cases))) {
      u <- matrix(work[, , j], nrow = R, dimnames = list(NULL, labels))
      u <- u[is.finite(u[, 1L]), , drop = FALSE]
      k <- nrow(u)
      out <- out + 1L
      results[[out]] <- data.frame(
        m = m, n = n, alpha = alpha, case = cases$case[j],
        condition_number = cases$cond[j], largest_scale_eigenvalue = cases$scale[j],
        reps = R, successes = k, failures = R - k,
        alpha_rel_max = diag_max(u[, "alpha"]),
        sigma_rel_max = diag_max(u[, "sigma"]),
        omega_rel_max = diag_max(u[, "omega"]),
        sigma_pullback_rel_max = diag_max(u[, "sigma_pullback"]),
        omega_pullback_rel_max = diag_max(u[, "omega_pullback"]),
        alpha_rel_p95 = diag_q95(u[, "alpha"]),
        sigma_rel_p95 = diag_q95(u[, "sigma"]),
        omega_rel_p95 = diag_q95(u[, "omega"]),
        gap_abs_max = diag_max(u[, "gap_abs"]),
        changed_cutoff_pct = 100 * diag_mean(u[, "cutoff_changed"]),
        residual_gram_rel_max = diag_max(u[, "gram"]),
        standardized_mean_rel_max = diag_max(u[, "standardization"]),
        first_error = messages[j], stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, results)
}

# ============================================================================
# Analytic moment checks
# ============================================================================
# Moment checks for Sections 3, 5 and 6. Simulate *unfitted* standard
# Wishart observations. The projections below use population parameters.
# A Monte Carlo z score is a discrepancy in standard errors. Rows share
# observations and are correlated. They are not independent tests.
theory_checks <- function(R = 6000L) {
  stopifnot(length(R) == 1L, R >= 2, R == as.integer(R))
  # Independent reference calculation in a monomial basis. The production
  # feature instead uses elementary symmetric functions and a 1-D recurrence.
  # H = 0F1(a;Z), F = d/dq 1F1(q;a;Z) at q=0, z_i = eigenvalues of Z.
  # In the eigenvalue equations for Bessel and Kummer functions, write
  # L_i U = z_i U_ii + a U_i + sum_{j!=i} z_j(U_i-U_j)/(2(z_i-z_j)).
  # Then L_i H = H and L_i F = 1 + z_i F_i. Pick the last nonzero part
  # p = lambda_i of a partition of degree k. Compare coefficients of
  # z^(lambda-e_i), expanding z_j/(z_i-z_j) in powers of z_i/z_j for
  # j<i. Terms for j>i, where lambda_j=0, contribute zero. All same-degree
  # transfers go to lexicographically earlier (more concentrated) partitions.
  # Monomial coefficients refer to ONE permutation of lambda.
  reference <- function(a, S, T, D = 24L) {
    ev <- function(A) c(eigen(A, symmetric = TRUE, only.values = TRUE)$values,
                        rep(0, 3L - nrow(A)))
    U <- chol(S)
    W <- chol(T)
    Z <- rbind(ev(S), ev(T), ev(U %*% T %*% t(U)),
               ev(U %*% S %*% t(U)), ev(W %*% T %*% t(W)))
    perm <- rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
    out <- matrix(0, D, nrow(Z))
    # Two rows per multi-index, for H and F respectively.
    coef <- array(0, c(2L, rep(D+1L, 3L)))
    coef[1L,1L,1L,1L] <- 1
    for (k in seq_len(D)) {
      for (u in k:ceiling(k/3)) {
        for (v in min(k-u, u):ceiling((k-u)/2)) {
          lambda <- c(u, v, k-u-v)
          i <- sum(lambda > 0)
          p <- lambda[i]
          idx <- lambda + 1L
          idx[i] <- idx[i] - 1L
          rhs <- coef[,idx[1],idx[2],idx[3]]
          rhs[2] <- if (k == 1L) 1 else (p-1) * rhs[2]
          for (j in seq_len(i-1L)) {
            for (r in seq_len(p)) {
              t1 <- lambda
              t1[i] <- p-r
              t1[j] <- t1[j]+r
              idx <- sort.int(t1, decreasing = TRUE) + 1L
              rhs <- rhs - 0.5 * (lambda[j]-p+2*r) * coef[,idx[1],idx[2],idx[3]]
            }
          }
          val <- rhs / (p * (a+p-1-(i-1)/2))
          coef[,u+1L,v+1L,k-u-v+1L] <- val
          powers <- unique(matrix(lambda[perm], ncol = 3L))
          mon <- numeric(nrow(Z))
          for (j in seq_len(nrow(powers))) {
            mon <- mon + Z[,1]^powers[j,1] * Z[,2]^powers[j,2] * Z[,3]^powers[j,3]
          }
          out[k,] <- out[k,] + mon * val[c(2L,2L,1L,1L,1L)]
        }
      }
    }
    # Kummer's transform sends the derivative at q=a, argument -T,
    # to -exp(-tr T) F(T). Each Stein derivative cancels the exponential
    # derivative, multiplying the homogeneous terms by k. Weber's product
    # integral uses H(ST) and hence two such derivatives for the covariance.
    k <- seq_len(D)
    if (max(colSums(abs((k^2*out)[(D-4L):D,,drop=FALSE]))) > 1e-12)
      stop("Reference series tail check failed")
    e <- exp(-c(sum(diag(S)), sum(diag(T))))
    weights <- c(prod(e), e^2)
    list(e = e, c_shape = -e * colSums(k*out[,1:2]),
         product = prod(e) * (1 + sum(out[,3])),
         raw = weights * colSums(k^2 * out[,3:5]))
  }
  # S and T are two noncommuting positive definite arguments.
  run <- function(m, a, S, T) {
    ref <- reference(a, S, T)
    X <- draw_wishart(R, m, a, diag(m)/2)
    V <- feature(X, use_nodes(array(c(S,T), c(m,m,2L))), a)
    s <- V$psi[,1]
    tval <- V$psi[,2]
    j <- V$j
    off <- (seq_len(m)-1)/2
    psip <- sum(trigamma(a-off))
    kap <- psip - m/a
    sa <- logdet_batch(X) - sum(digamma(a-off))
    H <- matrix(X, m*m, R)
    # Matrix score in Frobenius coordinates, using a unit off-diagonal
    # direction (E12+E21)/sqrt(2) for the off-diagonal scalar checks.
    so <- as.vector(a * diag(m)) - H
    sd1 <- so[1,]
    so12 <- sqrt(2) * so[2,]
    sperp <- sa + colSums(so[seq.int(1L, m*m, by = m+1L),,drop=FALSE])/a
    la <- sperp / kap
    ld1 <- (sd1 + la)/a
    lo12 <- so12/a
    e <- ref$e
    trST <- c(sum(diag(S)), sum(diag(T)))
    b <- ref$c_shape + e * trST/a
    xiS <- s - (e[1]/a)*as.vector(crossprod(as.vector(S),so)) - b[1]*la
    xiT <- tval - (e[2]/a)*as.vector(crossprod(as.vector(T),so)) - b[2]*la
    proj <- ref$raw - c(prod(e), e^2)*c(sum(S*T),sum(S*S),sum(T*T))/a -
      c(prod(b), b^2)/kap
    check <- function(label, x, target = 0) {
      mu <- mean(x)
      se <- sd(x)/sqrt(R)
      if (!all(is.finite(c(mu,se,target))) || se <= 0)
        stop("Nonfinite or degenerate diagnostic: ", label)
      data.frame(m = m, alpha = a, check = label, reps = R,
                 estimate = mu, target = target, mcse = se, z = (mu-target)/se,
                 stringsAsFactors = FALSE)
    }
    rbind(
      check("Shape score mean", sa),
      check("Matrix score diagonal mean", sd1),
      check("Matrix score off-diagonal mean", so12),
      check("Shape information", sa^2, psip),
      check("Matrix information diagonal", sd1^2, a),
      check("Matrix information off-diagonal", so12^2, a),
      check("Shape / diagonal cross-information", sa*sd1, -1),
      check("Shape / off-diagonal cross-information", sa*so12),
      check("Profile information", sperp^2, kap),
      check("Shape influence mean", la),
      check("Shape influence variance", la^2, 1/kap),
      check("Shape influence x shape score", la*sa, 1),
      check("Shape influence x diagonal score", la*sd1),
      check("Precision influence x shape score", ld1*sa),
      check("Precision influence x diagonal score", ld1*sd1, 1),
      check("Precision influence x off-diagonal score", lo12*so12, 1),
      check("Hankel transform S", j[,1], e[1]),
      check("Hankel transform T", j[,2], e[2]),
      check("Weber product S,T", j[,1]*j[,2], ref$product),
      check("Stein mean S", s),
      check("Stein mean T", tval),
      check("Feature S x shape score", s*sa, ref$c_shape[1]),
      check("Feature T x shape score", tval*sa, ref$c_shape[2]),
      check("Feature S x efficient shape score", s*sperp, b[1]),
      check("Feature S x diagonal score", s*sd1, e[1]*S[1,1]),
      check("Feature S x off-diagonal score", s*so12, sqrt(2)*e[1]*S[1,2]),
      check("Raw covariance S,T", s*tval, ref$raw[1]),
      check("Raw variance S", s^2, ref$raw[2]),
      check("Raw variance T", tval^2, ref$raw[3]),
      check("Projected mean S", xiS),
      check("Projected S x shape score", xiS*sa),
      check("Projected S x diagonal score", xiS*sd1),
      check("Projected S x off-diagonal score", xiS*so12),
      check("Projected covariance S,T", xiS*xiT, proj[1]),
      check("Projected variance S", xiS^2, proj[2]),
      check("Projected variance T", xiT^2, proj[3])
    )
  }
  S <- matrix(c(0.68, 0.13, -0.07, 0.13, 0.32, 0.06, -0.07, 0.06, 0.23),3L)
  T <- matrix(c(0.44, -0.09, 0.04, -0.09, 0.61, 0.10, 0.04, 0.10, 0.29),3L)
  rbind(run(2L, 2.75, S[1:2,1:2], T[1:2,1:2]), run(3L, 4.25, S,T))
}

# ============================================================================
# Gaussian and fixed-distance approximations
# ============================================================================
# Independent finite-node limits for Sections 6, 8 and 9. No bootstrap here.
# Requires core.R and kernel.R. The enclosing task sets the RNG stream.
limit_study <- function(m, quick = FALSE) {
  stopifnot(m %in% c(2L, 3L))
  a <- 5
  I <- diag(m)
  L <- if (quick) 6L else 16L
  R <- if (quick) 5L else 2000L
  G <- if (quick) 2000L else 200000L
  sizes <- if (quick) c(16L,32L) else c(30L,100L,500L)
  rho <- 1.55
  amplitude <- 2
  # In this separate experiment the trace is stratified by gamma quantiles.
  # A fixed node set yields an ordinary Euclidean metric after dividing by sqrt(L).
  nd <- make_nodes(m,L)
  rad <- qgamma((seq_len(L)-0.5)/L,shape=m*nd$beta,rate=nd$a)
  nodes <- use_nodes(sweep(nd$T,3L,rad/nd$inv$tr,"*"))
  tr <- nodes$inv$tr
  kap <- function(a) sum(trigamma(a-(seq_len(m)-1L)/2))-m/a

  # Monomial recurrence as in theory.R, evaluated simultaneously on the nodes
  # and on all products. H=0F1(a;Z), F=partial_q 1F1(q;a;Z) at q=0.
  reference <- function(D=30L) {
    ev <- function(A) c(eigen(A,symmetric=TRUE,only.values=TRUE)$values,rep(0,3L-m))
    Z <- matrix(0,L+L*L,3L)
    for (i in seq_len(L)) {
      Z[i,] <- ev(nodes$T[,,i])
      U <- chol(nodes$T[,,i])
      for (j in seq_len(L))
        Z[L+(i-1)*L+j,] <- ev(U %*% nodes$T[,,j] %*% t(U))
    }
    perm <- rbind(c(1,2,3),c(1,3,2),c(2,1,3),c(2,3,1),c(3,1,2),c(3,2,1))
    out <- matrix(0,D,nrow(Z))
    choose <- c(rep(2L,L),rep(1L,L*L))
    coef <- array(0,c(2L,rep(D+1L,3L)))
    coef[1,1,1,1] <- 1
    for (k in seq_len(D)) for (u in k:ceiling(k/m)) {
      for (v in min(u,k-u):ceiling((k-u)/2)) {
        lambda <- c(u,v,k-u-v)
        i <- sum(lambda>0)
        if (i>m) next
        p <- lambda[i]
        idx <- lambda+1L
        idx[i] <- idx[i]-1L
        rhs <- coef[,idx[1],idx[2],idx[3]]
        rhs[2] <- if (k==1L) 1 else (p-1)*rhs[2]
        for (j in seq_len(i-1L)) for (r in seq_len(p)) {
          q <- lambda
          q[i] <- p-r
          q[j] <- q[j]+r
          idx <- sort.int(q,decreasing=TRUE)+1L
          rhs <- rhs-0.5*(lambda[j]-p+2*r)*coef[,idx[1],idx[2],idx[3]]
        }
        val <- rhs/(p*(a+p-1-(i-1)/2))
        coef[,u+1L,v+1L,k-u-v+1L] <- val
        powers <- unique(matrix(lambda[perm],ncol=3L))
        mon <- numeric(nrow(Z))
        for (j in seq_len(nrow(powers)))
          mon <- mon+Z[,1]^powers[j,1]*Z[,2]^powers[j,2]*Z[,3]^powers[j,3]
        out[k,] <- out[k,]+mon*val[choose]
      }
    }
    k <- seq_len(D)
    tail_size <- max(colSums(abs((k^2*out)[(D-4L):D,,drop=FALSE])))
    if (!is.finite(tail_size) || tail_size>1e-11) stop("Unstable finite-grid covariance reference")
    # Remove the degree-one term analytically, i.e. project out the matrix
    # score. The efficient shape term is the remaining rank-one subtraction.
    e <- exp(-tr)
    out[1,] <- 0
    b <- -e*colSums(k*out[,seq_len(L),drop=FALSE])
    base <- outer(e,e)*matrix(colSums(k^2*out[,-seq_len(L),drop=FALSE]),L)
    K <- (base-tcrossprod(b)/kap(a))/L
    # E_R s_Omega=a(1-rho)I, E_R s_a=m log(rho) for R=W_m(a,I/rho).
    shift <- amplitude*((1-rho)*tr*(exp(-rho*tr)-e)-
                 b*m*(log(rho)+1-rho)/kap(a))/sqrt(L)
    list(K=(K+t(K))/2,b=b,shift=shift,tail_size=tail_size)
  }

  ref <- reference()
  sp <- eigen(ref$K,symmetric=TRUE)
  if (min(sp$values)< -1e-9*max(sp$values) || max(sp$values)<=0)
    stop("Projected covariance not positive semidefinite")
  lambda <- pmax(sp$values,0)
  mu <- as.vector(crossprod(sp$vectors,ref$shift))
  qsim <- function(shift) {
    z <- numeric(G)
    for (k in seq_len(L)) z <- z+(sqrt(lambda[k])*rnorm(G)+shift[k])^2
    z
  }
  null_sim <- sort(qsim(numeric(L)))
  shift_sim <- sort(qsim(mu))
  cut <- null_sim[ceiling(.95*G)]
  # 97.5% binomial order-statistic interval for the true null quantile.
  rank_bounds <- qbinom(c(.0125,.9875),G,.95)+c(0,1)
  qbounds <- null_sim[pmax(1,pmin(rank_bounds,G))]
  # Shift simulation is independent of calibration. Two one-sided 98.75%
  # bounds at the bracket endpoints give >=95% joint coverage by union bound.
  power <- mean(shift_sim>cut)
  power_low <- binom.test(sum(shift_sim>qbounds[2]),G,conf.level=.975)$conf.int[1]
  power_high <- binom.test(sum(shift_sim>qbounds[1]),G,conf.level=.975)$conf.int[2]

  # Asymmetric, diagonal, finite-support law with exact pseudo-true (a,I).
  d0 <- uniroot(function(z) (log1p(2*z)+2*log1p(-z))/3-profile_g(a,m)/m,
                c(0,1-1e-12),tol=1e-14)$root
  signs <- as.matrix(expand.grid(rep(list(c(-1,2)),m)))
  support <- a*(1+d0*signs)
  prob <- (1/3)^rowSums(signs==2)*(2/3)^rowSums(signs==-1)
  atoms <- nrow(support)
  diagX <- function(x) {
    z <- matrix(0,m*m,nrow(x))
    z[seq.int(1L,m*m,by=m+1L),] <- t(x)
    array(z,c(m,m,nrow(x)))
  }
  X0 <- diagX(support)
  stopifnot(max(abs(crossprod(prob,support)-a))<1e-10,
            abs(sum(prob*rowSums(log(support)))-m*log(a)-profile_g(a,m))<1e-10)
  fixed <- function(p,alpha,om,step=1e-4) {
    phi <- function(a1,logom) {
      Y <- diagX(sweep(support,2,exp(logom),"*"))
      feature(Y,nodes,a1,tol=1e-12)$psi
    }
    logom <- log(om)
    V <- phi(alpha,logom)
    delta <- as.vector(crossprod(p,V))
    d <- mean(delta^2)
    # Log-precision coordinates avoid differencing near the SPD boundary.
    g <- function(h)
      sum(p*(phi(alpha+h[1],logom+h[-1]) %*% delta))/L
    J <- vapply(seq_len(m+1L), function(i) {
      h <- numeric(m+1L)
      h[i] <- step
      (g(h)-g(-h))/(2*step)
    },numeric(1))
    centered <- sweep(support,2,om/alpha,"*")-1
    logs <- rowSums(log(support))
    ell <- (logs-sum(p*logs)-rowSums(centered))/kap(alpha)
    IF <- cbind(ell,ell/alpha-centered)
    infl <- 2*as.vector(V%*%delta/L-d+IF%*%J)
    c(d=d,sigma=sqrt(sum(p*infl^2)),center=sum(p*infl))
  }
  pop <- fixed(prob,a,rep(1,m))
  pop2 <- fixed(prob,a,rep(1,m),step=5e-5)
  step_rel <- abs(pop2[2]/pop[2]-1)
  if (pop[1]<=0 || pop[2]<=0 || step_rel>1e-5 || abs(pop[3])>1e-8)
    stop("Fixed-distance reference is degenerate or unstable")

  summary_rows <- cov_rows <- spectral_rows <- moment_rows <- list()
  summary_row <- function(n,scenario,hits,metric,target,lo,hi,lower,upper,
                          degenerate=0L,sd_ratio=NA_real_,bias_z=NA_real_,
                          cov_error=NA_real_,mean_error=NA_real_) {
    test <- binom.test(sum(hits),length(hits))
    est <- mean(hits)
    data.frame(m=m,n=n,L=L,alpha=a,scenario=scenario,reps=length(hits),
      estimate=est,ci_low=test$conf.int[1],ci_high=test$conf.int[2],
      target=target,target_low=lo,target_high=hi,mcse=sqrt(est*(1-est)/length(hits)),
      lower_rate=mean(lower),upper_rate=mean(upper),metric=metric,
      degenerate=degenerate,sd_ratio=sd_ratio,standardized_bias=bias_z,
      covariance_relative_F=cov_error,mean_error_over_null_rms=mean_error)
  }

  # Repeat on independent datasets. Numerical failures propagate to the caller.
  for (n in sizes) {
    for (sc in c("null","tangent","local")) {
      W <- matrix(0,R,L)
      lower <- upper <- logical(R)
      for (r in seq_len(R)) {
        a1 <- if (sc=="tangent") a+2/sqrt(n) else a
        X <- draw_wishart(n,m,a1,I/2)
        if (sc=="local") {
          j <- which(runif(n)<amplitude/sqrt(n))
          if (length(j)) X[,,j] <- rho*X[,,j,drop=FALSE]
        }
        f <- fit_wishart(X)
        lower[r] <- f$lower_hit
        upper[r] <- f$upper_hit
        W[r,] <- sqrt(n/L)*colMeans(feature(f$Y,nodes,f$alpha)$psi)
      }
      S <- rowSums(W^2)
      Khat <- cov(W)
      eig <- eigen(Khat,symmetric=TRUE,only.values=TRUE)$values
      target_mu <- if (sc=="local") ref$shift else numeric(L)
      theta <- if (sc=="local") power else .05
      ci <- if (sc=="local") c(power_low,power_high) else
        rev(1-qbeta(c(.0125,.9875),ceiling(.95*G),G+1L-ceiling(.95*G)))
      key <- paste(n,sc)
      summary_rows[[key]] <- summary_row(n,sc,S>cut,"asymptotic_critical_rejection",
        theta,ci[1L],ci[2L],lower,upper,
        cov_error=norm(Khat-ref$K,"F")/norm(ref$K,"F"),
        mean_error=sqrt(sum((colMeans(W)-target_mu)^2)/sum(lambda)))
      ij <- which(upper.tri(Khat,diag=TRUE),arr.ind=TRUE)
      cov_rows[[key]] <- data.frame(m=m,n=n,scenario=sc,i=ij[,1],j=ij[,2],
        empirical=Khat[ij],limit=ref$K[ij])
      spectral_rows[[key]] <- data.frame(m=m,n=n,scenario=sc,rank=seq_len(L),
        empirical=eig,limit=lambda,shift_coordinate=if (sc=="local") mu else numeric(L))
      loc <- if (sc=="local") mu else numeric(L)
      # Noncentral normal-square cumulants, independent of Gaussian simulation.
      cum <- vapply(1:4,function(k) 2^(k-1)*factorial(k-1)*
                    sum(lambda^k+k*lambda^(k-1)*loc^2),numeric(1))
      u <- S-mean(S)
      sample_cum <- c(mean(S),var(S),mean(u^3),mean(u^4)-3*mean(u^2)^2)
      probs <- c(.5,.9,.95,.99)
      bench <- if (sc=="local") shift_sim else null_sim
      moment_rows[[key]] <- data.frame(m=m,n=n,scenario=sc,
        metric=c(paste0("cumulant_",1:4),paste0("q",100*probs)),
        empirical=c(sample_cum,quantile(S,probs,type=1,names=FALSE)),
        limit=c(cum,quantile(bench,probs,type=1,names=FALSE)))
    }
    lower <- upper <- logical(R)
    D <- sig <- numeric(R)
    for (r in seq_len(R)) {
      ids <- sample.int(atoms,n,replace=TRUE,prob=prob)
      w <- tabulate(ids,nbins=atoms)/n
      f <- fit_wishart(X0[,,ids,drop=FALSE])
      lower[r] <- f$lower_hit
      upper[r] <- f$upper_hit
      z <- fixed(w,f$alpha,diag(f$Omega))
      D[r] <- z[1]
      sig[r] <- z[2]
    }
    good <- is.finite(sig) & sig>0
    dev <- sqrt(n)*(D-pop[1])
    hits <- good & abs(dev)<=qnorm(.975)*sig
    key <- paste(n,"fixed")
    summary_rows[[key]] <- summary_row(n,"fixed",hits,"distance_CI_coverage",
         .95,.95,.95,lower,upper,degenerate=sum(!good),
         sd_ratio=sd(dev)/pop[2],bias_z=mean(dev)/pop[2])
    moment_rows[[key]] <- data.frame(m=m,n=n,scenario="fixed",
      metric=c("distance","sigma_hat","scaled_sd","oracle_coverage","mean_studentized",
               "sd_studentized","q025_studentized","q975_studentized"),
      empirical=c(mean(D),mean(sig),sd(dev),mean(abs(dev)<=qnorm(.975)*pop[2]),
                  if (any(good)) {
                    z <- dev[good]/sig[good]
                    c(mean(z),sd(z),quantile(z,c(.025,.975),names=FALSE))
                  } else rep(NA_real_,4L)),
      limit=c(pop[1],pop[2],pop[2],.95,0,1,qnorm(c(.025,.975))))
  }
  list(limit_summary=do.call(rbind,summary_rows),
       limit_spectrum=do.call(rbind,spectral_rows),
       limit_covariance=do.call(rbind,cov_rows),
       limit_nodes=data.frame(m=m,node=rep(seq_len(L),each=m*m),
             row=rep(seq_len(m),L*m),column=rep(rep(seq_len(m),each=m),L),
             entry=as.vector(nodes$T),beta=nd$beta,weight_a=nd$a,
             projected_b=rep(ref$b,each=m*m),local_mean=rep(ref$shift,each=m*m)),
       limit_moments=do.call(rbind,moment_rows),
       limit_reference=data.frame(m=m,L=L,alpha=a,R=R,G=G,cutoff=cut,cutoff_low=qbounds[1],
          cutoff_high=qbounds[2],local_mixture_factor=rho,local_amplitude=amplitude,
          local_power=power,local_low=power_low,local_high=power_high,
          local_shift_norm=sqrt(sum(mu^2)),fixed_s=d0,fixed_d=pop[1],fixed_sigma=pop[2],
          sigma_step_relative_change=step_rel,series_last_five=ref$tail_size,quick=quick))
}

# ============================================================================
# Known-shape and orbital benchmarks
# ============================================================================
# Diagnostic comparison at m=2. All methods share datasets, nodes and
# an independent bank generated at the true null. See notes/orbital.md.
orbital_study <- function(quick=FALSE) {
  n <- 40L
  a <- 4
  L <- if (quick) 8L else 64L
  bank_R <- if (quick) 99L else 4999L
  R <- if (quick) 8L else 1500L
  scenario_names <- c("null","mixture","directional","contamination")
  methods <- c("HR_known","SH_known","SH_fitted","SO_fitted")
  levels <- c(.01,.05,.10)
  tol <- 2e-10
  # U = T/a with T ~ W_2(a,I) in precision form. These same nodes are
  # deliberately used even by the fitted-order methods in this contrast.
  nd <- make_nodes(2L,L,beta=a,trace_mean=2)
  tr <- nd$inv$tr
  mid_T <- tr/2
  spread <- function(x) sqrt((x[1,1,]-x[2,2,])^2+4*x[1,2,]^2)
  rad_T <- spread(nd$T)/2
  target <- exp(-tr)
  average <- function(x) colMeans(matrix(x,n,L))

  evaluate <- function(X, check) {
    f <- fit_wishart(X)
    # H_j = Mbar^(-1/2) X_j Mbar^(-1/2). Thus Y(a')=a'H_j for either
    # order a'. The elementary invariants of U Y(a') / a' are identical.
    H <- f$Y / f$alpha
    p <- pair_invariants(H,nd,1)
    known <- series_eval(p,a,tol)
    fitted <- series_eval(p,f$alpha,tol)
    # Under a uniform conjugation, tr(U O H O') = u + v cos(theta).
    # Its determinant is fixed. The Gauss-Chebyshev rule integrates
    # polynomials of degree <= 2q-1 in cos(theta) exactly.
    u <- as.vector(outer(H[1,1,]+H[2,2,],mid_T))
    v <- as.vector(outer(spread(H),rad_T))
    D <- max(vapply(c(a,f$alpha), function(b)
      degree_choice(max(u+v),max(tr),b,2L,tol)$D,numeric(1)))
    q <- max(16L,ceiling((D+1)/2))
    orbital <- function(q) {
      t <- cos(pi*((seq_len(q)-0.5)/q))
      z <- list(x=pmax(as.vector(outer(v,t) + u),0), y=rep(p$y,q), z=0,
                tr=rep(p$tr,q), m=2L)
      j <- series_eval(z,a,tol,min_degree=D)
      s <- series_eval(z,f$alpha,tol,min_degree=D)
      stopifnot(j$degree < 2*q, s$degree < 2*q)
      list(j=rowMeans(matrix(j$j,n*L,q)), psi=rowMeans(matrix(s$psi,n*L,q)),
           indicator=max(j$roundoff_indicator,s$roundoff_indicator))
    }
    orb <- orbital(q)
    doubling <- NA_real_
    if (check) {
      fine <- orbital(2L*q)
      doubling <- max(abs(c(orb$j-fine$j,orb$psi-fine$psi)))
    }
    c(HR_known=n*mean((average(orb$j)-target)^2),
      SH_known=n*mean(average(known$psi)^2),
      SH_fitted=n*mean(average(fitted$psi)^2),
      SO_fitted=n*mean(average(orb$psi)^2),
      alpha_hat=f$alpha,lower_hit=as.integer(f$lower_hit),upper_hit=as.integer(f$upper_hit),
      angles=q,degree=D,doubling=doubling,
      roundoff=max(orb$indicator,known$roundoff_indicator,fitted$roundoff_indicator))
  }
  collect <- function(scenario, count) {
    cc <- list(n=n,m=2L,alpha=a,scale="I",scenario=scenario)
    fields <- c(methods,"alpha_hat","lower_hit","upper_hit","angles","degree",
                "doubling","roundoff")
    output <- matrix(NA_real_,count,length(fields),dimnames=list(NULL,fields))
    errors <- rep("",count)
    for (i in seq_len(count)) {
      check <- i <= if (quick) 1L else 8L
      obs <- tryCatch(evaluate(generate_sample(cc),check),error=identity)
      if (inherits(obs,"error")) errors[i] <- conditionMessage(obs) else {
        output[i,] <- obs
        if (!all(is.finite(obs[methods])) || any(obs[methods]<0))
          errors[i] <- "Invalid comparison statistic"
        if (check && (!is.finite(obs["doubling"]) || obs["doubling"]>5e-9))
          errors[i] <- "Angular quadrature check failed"
      }
    }
    data.frame(scenario=scenario,rep=seq_len(count),output,error=errors,
               stringsAsFactors=FALSE,row.names=NULL)
  }
  bank <- collect("null",bank_R)
  trials <- do.call(rbind,lapply(scenario_names,collect,count=R))
  valid_ref <- bank$error==""
  B <- sum(valid_ref)
  if (B < max(19L,0.9*bank_R))
    stop("Too few valid orbital calibration draws. ",bank$error[which(!valid_ref)[1L]])
  valid <- trials$error==""
  # All observed values that tie the cutoff count as exceedances.
  sorted <- lapply(bank[valid_ref,methods],sort)
  for (method in methods) {
    v <- rep(NA_real_,nrow(trials))
    v[valid] <- (B+1-findInterval(trials[[method]][valid], sorted[[method]],
                                 left.open=TRUE))/(B+1)
    trials[[paste0("p_",method)]] <- v
  }
  summaries <- paired <- list()
  for (sc in scenario_names) for (level in levels) {
    x <- trials[valid & trials$scenario==sc,,drop=FALSE]
    N <- nrow(x)
    failed <- R-N
    k <- floor((B+1)*level+1e-10)
    # Conditional null rejection probabilities fluctuate over banks. For a
    # continuous null their marginal distribution follows an order statistic.
    band <- if (k) qbeta(c(.025,.975),k,B+1-k) else c(0,0)
    decisions <- lapply(methods,function(method)
      round((B+1)*x[[paste0("p_",method)]]) <= k)
    names(decisions) <- methods
    for (method in methods) {
      rej <- sum(decisions[[method]])
      crit <- if (k) sorted[[method]][B+1-k] else Inf
      stopifnot(all(decisions[[method]] == (x[[method]]>crit)))
      rate <- if (N) rej/N else NA_real_
      ci <- if (N) binom.test(rej,N)$conf.int else c(NA_real_,NA_real_)
      summaries[[length(summaries)+1L]] <- data.frame(
        scenario=sc,method=method,m=2L,n=n,alpha=a,L=L,
        bank_R=B,bank_failed=bank_R-B,R=N,failed=failed,nominal=level,
        rejections=rej,rate=rate,mcse=if (N) sqrt(rate*(1-rate)/N) else NA_real_,
        ci_low=ci[1],ci_high=ci[2],rate_min=rej/R,rate_max=(rej+failed)/R,
        mean_p=if (N) mean(x[[paste0("p_",method)]]) else NA_real_,
        critical=crit,reference_size_low=band[1],reference_size_high=band[2],
        calibration="oracle_bank",stringsAsFactors=FALSE)
    }
    for (pair in combn(methods,2,simplify=FALSE)) {
      dx <- as.numeric(decisions[[pair[1]]])-as.numeric(decisions[[pair[2]]])
      paired[[length(paired)+1L]] <- data.frame(
        scenario=sc,method_1=pair[1],method_2=pair[2],nominal=level,
        R=N,failed=failed,rate_diff=if (N) mean(dx) else NA_real_,
        mcse=if (N>1) sd(dx)/sqrt(N) else NA_real_,gain=sum(dx>0),
        loss=sum(dx<0),calibration="oracle_bank",stringsAsFactors=FALSE)
    }
  }
  chk <- function(d,src) {
    f <- d[d$rep <= (if (quick) 1L else 8L),
           c("scenario","rep","angles","degree","doubling","roundoff","error")]
    data.frame(source=src,f,tolerance=5e-9,pass=f$error=="" &
                 is.finite(f$doubling) & f$doubling<=5e-9)
  }
  list(summary=do.call(rbind,summaries),paired=do.call(rbind,paired),
       reference=bank,trials=trials,
       quadrature=rbind(chk(bank,"bank"),chk(trials,"trial")),
       nodes=data.frame(node=seq_len(L),beta=nd$beta,precision=nd$a,
                        u11=nd$T[1,1,],u12=nd$T[1,2,],u22=nd$T[2,2,]))
}

# ============================================================================
# Independent kernel identities
# ============================================================================
# Small deterministic checks. No simulation, packages or changes to RNG state.
kernel_checks <- function() {
  rows <- list()
  record <- function(name, differences, tol) {
    err <- if (length(differences) && all(is.finite(differences))) {
      max(abs(differences))
    } else Inf
    rows[[length(rows)+1L]] <<- data.frame(
      check = name, error = err, tolerance = tol, pass = err <= tol,
      stringsAsFactors = FALSE)
  }

  # Independent direct monomials using eigenvalues of chol(T) Y chol(T)'.
  # This bypasses the scaled invariants, coefficient updates and fast recurrence.
  direct <- function(Y, T, a, D = 26L, positive = FALSE) {
    R <- chol(T)
    z <- eigen(R %*% Y %*% t(R), symmetric = TRUE, only.values = TRUE)$values
    e1 <- sum(z)
    e2 <- sum(combn(z, 2L, prod))
    e3 <- if (length(z) == 3L) prod(z) else 0
    ix <- expand.grid(u = 0:D, v = 0:(D %/% 2L),
                      w = if (length(z) == 3L) 0:(D %/% 3L) else 0L)
    k <- with(ix, u + 2*v + 3*w)
    ix <- ix[k <= D, ]
    k <- k[k <= D]
    rising <- function(x, n) exp(lgamma(x + n) - lgamma(x))
    terms <- with(ix, e1^u * e2^v * e3^w * rising(k+2*a-2, w) /
                    (factorial(u)*factorial(v)*factorial(w) *
                     rising(a, k)*rising(a-0.5, v+2*w)*rising(a-1, w)))
    if (!positive) terms <- (-1)^k * terms
    c(j = sum(terms), euler = sum(k*terms),
      psi = sum((k+sum(diag(T)))*terms), second = sum(k^2*terms))
  }

  # Scalar Bessel relation. Rank-one nodes exercise the continuous extension
  # to the boundary of the cone in addition to the ordinary gamma case.
  for (m in 1:3) {
    a <- m - 0.25
    v <- seq_len(m)/m
    T <- tcrossprod(v)
    Y <- diag(m)*a + 0.1*tcrossprod(rev(v))
    z <- drop(crossprod(v, Y %*% v))
    exact <- gamma(a)*z^((1-a)/2)*besselJ(2*sqrt(z), a-1)
    eu <- -gamma(a)*z^(1-a/2)*besselJ(2*sqrt(z), a)
    f <- feature(array(Y,c(m,m,1)), use_nodes(array(T,c(m,m,1))), a, tol = 1e-13)
    record(paste("Rank-one Bessel identity, m =", m),
           c(f$j-exact, f$euler-eu, f$psi-eu-sum(v^2)*exact), 1e-10)
  }

  for (m in 2:3) {
    # First pair has repeated eigenvalues. Last pair is noncommuting.
    T <- Y <- array(0, c(m,m,2L))
    T[,,1] <- diag(m)*0.5
    T[,,2] <- diag(seq(0.4,0.1,length.out=m)) + 0.12*tcrossprod(seq_len(m)/m)
    Y[,,1] <- diag(m)*1.5
    Y[,,2] <- diag(seq(1.5,3.2,length.out=m)) + 0.4*tcrossprod((-1)^seq_len(m))
    nodes <- use_nodes(T)
    a <- m - 0.5 + 1e-7
    f <- feature(Y, nodes, a, tol = 1e-13)
    ref <- vapply(1:4, function(i)
      direct(Y[,,1L+(i-1L)%%2L], T[,,1L+(i-1L)%/%2L], a), numeric(4L))
    record(paste("Direct monomials near shape cutoff, m =", m),
           c(f$j-ref[1,], f$euler-ref[2,], f$psi-ref[3,]), 2e-10)

    # Same data at a fixed degree with deliberately relaxed tolerance.
    # The first omitted degree bounds the pointwise truncation error.
    short <- feature(Y, nodes, a, tol = 1e-4)
    actual <- max(abs(c(short$j-ref[1,], short$psi-ref[3,])))
    record(paste("Taylor remainder bound, m =", m), actual,
           short$truncation + 2e-13)

    # Symmetric five-point radial differentiation of the transform itself.
    h <- 1e-3
    J <- function(s) feature(Y, use_nodes(T*s), a, tol = 1e-14)$j
    deriv <- (J(1-2*h)-8*J(1-h)+8*J(1+h)-J(1+2*h))/(12*h)
    record(paste("Euler derivative by finite differences, m =", m),
           f$euler-deriv, 1e-9)
  }

  # Gauss-Laguerre rule for a unit-rate gamma probability measure. Nodes
  # and weights come from the Jacobi matrix of the orthonormal polynomials.
  laguerre <- function(shape, q) {
    i <- seq_len(q-1L)
    M <- diag(shape + 2*(0:(q-1L)))
    M[cbind(i,i+1L)] <- sqrt(i*(shape+i-1))
    eig <- eigen(M+t(M)-diag(diag(M)), symmetric = TRUE)
    list(x = eig$values, w = eig$vectors[1,]^2)
  }
  # Bartlett factor L for X = LL', X ~ W_m(a,I) in precision form.
  # Diagonal squares have shapes a-(i-1)/2. Subdiagonal squares have
  # shape 1/2, with independent fair signs. For diagonal nodes in m=3,
  # simultaneous sign conjugations let us fix signs L21,L31 to positive.
  quadrature <- function(a, m, q) {
    d <- m*(m+1L)/2L
    grid <- as.matrix(expand.grid(c(rep(list(seq_len(q)),d), list(c(-1,1)))))
    N <- nrow(grid)
    L <- array(0,c(m,m,N))
    pos <- rbind(cbind(seq_len(m),seq_len(m)), which(lower.tri(diag(m)),arr.ind=TRUE))
    weights <- rep(0.5,N)
    for (i in seq_len(d)) {
      rule <- laguerre(if (i <= m) a-(i-1)/2 else 0.5, q)
      L[pos[i,1],pos[i,2],] <- sqrt(rule$x[grid[,i]])
      weights <- weights*rule$w[grid[,i]]
    }
    L[m,m-1L,] <- L[m,m-1L,]*grid[,d+1L]
    X <- array(0,c(m,m,N))
    for (i in seq_len(m)) for (j in seq_len(m)) for (k in seq_len(min(i,j)))
      X[i,j,] <- X[i,j,] + L[i,k,]*L[j,k,]
    list(Y = X, w = weights)
  }
  for (m in 2:3) {
    a <- m+0.25
    grid <- quadrature(a, m, if (m == 2L) 8L else 5L)
    T <- array(0,c(m,m,2L))
    if (m == 2L) {
      T[,,1] <- matrix(c(0.12,0.045,0.045,0.17),2)
      T[,,2] <- matrix(c(0.20,0.015,0.015,0.08),2)
    } else {
      T[,,1] <- diag(c(0.12,0.16,0.18))
      T[,,2] <- diag(c(0.21,0.09,0.075))
    }
    f <- feature(grid$Y, use_nodes(T), a, tol = 1e-13)
    g <- exp(-vapply(1:2, function(i) sum(diag(T[,,i])), numeric(1L)))
    record(paste("Quadrature under the standard Wishart, m =", m),
           c(crossprod(grid$w, f$j)-g, crossprod(grid$w, f$psi)), 2e-10)
    # All matrix score coordinates for m=2. For m=3 the sign reduction
    # preserves diagonal coordinates but cannot recover off-diagonal means.
    M <- matrix(grid$Y,m*m)
    G <- (a*as.vector(diag(m))-M) %*% (grid$w*f$psi)
    keep <- if (m == 2L) seq_len(m*m) else which(as.vector(diag(m)) == 1)
    diff <- G-matrix(T,m*m)*rep(g,each=m*m)
    record(paste("Matrix score covariance under quadrature, m =", m),
           diff[keep,,drop=FALSE], 2e-10)

    # In the Weber product formula each Stein derivative cancels the
    # exponential and multiplies the homogeneous degree k by k.
    rhs <- prod(g)*direct(T[,,1], T[,,2], a, positive=TRUE)
    record(paste("Weber product and raw Stein covariance, m =", m),
           c(sum(grid$w*f$j[,1]*f$j[,2])-rhs["j"],
             sum(grid$w*f$psi[,1]*f$psi[,2])-rhs["second"]), 2e-10)
  }
  do.call(rbind, rows)
}

# ============================================================================
# Deterministic and seeded preflight checks
# ============================================================================
# Algebraic and numerical assertions. Failures here stop simulation.
method_checks <- function() {
  out <- kernel_checks()
  check <- function(label, x, tolerance=1e-9) {
    err <- max(abs(x))
    out <<- rbind(out, data.frame(check=label, error=err, tolerance=tolerance,
                                   pass=is.finite(err) && err<=tolerance))
  }
  must_fail <- function(expr) !inherits(try(force(expr),silent=TRUE),"try-error")
  root <- function(M,p) {
    e <- eigen(M,symmetric=TRUE)
    tcrossprod(sweep(e$vectors,2L,e$values^p,"*"),e$vectors)
  }
  for (m in 2:3) {
    n <- 30L
    X <- draw_wishart(n,m,5)
    X[, , 1] <- X[, , 2]  # partial ties still have a finite root
    f <- fit_wishart(X)
    tr <- function(s) paste(s, "m =", m)
    check(tr("Mean of standardized observations"), rowMeans(f$Y,dims=2)-f$alpha*diag(m))
    check(tr("Scale and precision"),2*f$Sigma%*%f$Omega-diag(m))
    check(tr("Interior shape equation"),f$root_residual)
    # Independent determinant computation and optimization of log likelihood.
    ll <- vapply(seq_len(n), function(j)
      as.numeric(determinant(X[,,j],logarithm=TRUE)$modulus), numeric(1))
    D <- mean(ll) - as.numeric(determinant(f$mean,logarithm=TRUE)$modulus)
    check(tr("Profile statistic via LU"),D-f$gap)
    score <- function(a) a*D + m*a*(log(a)-1) - sum(lgamma(a-(seq_len(m)-1)/2))
    ref <- optimize(score,c(m-0.5+n^(-2),100*n),maximum=TRUE,tol=1e-10)$maximum
    check(tr("Direct likelihood maximization"),ref/f$alpha-1,2e-6)
    z <- make_nodes(m,24L)
    stat <- stein_stat(f,z)$stat
    V <- feature(f$Y,z,f$alpha)$psi
    check(tr("Fitted V-statistic identity"),sum(tcrossprod(V))/(n*z$L)-stat,1e-11)
    check(tr("Permutation of observations"),stein_stat(fit_wishart(X[,,n:1]),z)$stat-stat)
    check(tr("Tighter series tolerance"),stein_stat(f,z,1e-14,32L)$stat-stat)
    A <- diag(seq(0.5,2,length.out=m))+0.15
    g <- fit_wishart(transform_batch(X,A))
    O <- root(g$mean,-0.5)%*%A%*%root(f$mean,0.5)
    check(tr("Whitening rotations"),O%*%t(O)-diag(m))
    check(tr("Co-rotated finite-node statistic"),
          stein_stat(g,use_nodes(transform_batch(z$T,O)))$stat-stat)
    check(tr("Congruence of precision"),
          g$Omega-t(solve(A))%*%f$Omega%*%solve(A))
    same <- array(diag(m),c(m,m,10L))
    check(tr("All identical observations hit upper bound"),
          !fit_wishart(same)$upper_hit,0)
    same[,,1] <- 1e-18*diag(m)
    check(tr("Extreme spread hits lower bound"),!fit_wishart(same)$lower_hit,0)
    bad <- X
    bad[1,2,1] <- bad[1,2,1]+1
    check(tr("Nonsymmetric observation refused"),must_fail(fit_wishart(bad)),0)
    bad[,,1] <- diag(m)
    bad[1,1,1] <- -1
    check(tr("Indefinite observation refused"),must_fail(fit_wishart(bad)),0)
    bad[1,1,1] <- NA_real_
    check(tr("Missing observation refused"),must_fail(fit_wishart(bad)),0)
  }
  check("Conservative tie handling in p-value", add_one(3,c(3,1,5))-0.75,0)
  check("Smallest bootstrap p-value",add_one(1,rep(0,99))-.01,1e-14)
  check("Largest bootstrap p-value",add_one(0,rep(1,99))-1,0)
  a <- hankel_test(X, B=9L,L=8L, seed=367L)
  b <- hankel_test(X, B=9L,L=8L, seed=367L)
  check("Seeded bootstrap replicates agree",a$values-b$values,1e-14)
  check("Bootstrap draws vary",sd(a$values[-1L,1])<=0,0)
  check("Rank from bootstrap vector",mean(a$values[,1]>=a$stat)-a$p,1e-14)
  out
}

estimation_grid <- function() {
  g <- expand.grid(m=3L,n=c(10L,50L,200L),alpha=c(2.55,5,50))
  rbind(g, data.frame(m=c(2,2,2,5,5,3), n=c(25,25,80,50,50,10),
                      alpha=c(1.55,4,4,4.55,7,950)))
}

# ============================================================================
# Slurm planning, estimates of runtime, PSOCK workers and restart
# ============================================================================
file_md5 <- function(f) unname(as.character(tools::md5sum(f)))
atomic_save <- function(x,path,compress=FALSE) {
  tmp <- tempfile(".stage-",tmpdir=dirname(path))
  on.exit(unlink(tmp),add=TRUE)
  saveRDS(x,tmp,compress=compress,version=3)
  if (!file.rename(tmp,path)) stop("Could not publish ",path)
}
hs_csv <- function(x,path) {
  tmp <- tempfile(".csv-",tmpdir=dirname(path))
  on.exit(unlink(tmp),add=TRUE)
  write.csv(x,tmp,row.names=FALSE,na="")
  if (!file.rename(tmp,path)) stop("Could not publish ",path)
}
hs_dll <- function(out) file.path(out,"build",paste0("hs_series",.Platform$dynlib.ext))
hs_compile <- function(out) {
  if (Sys.getenv("HS_NATIVE","auto")=="off") return(FALSE)
  old <- setwd(file.path(out,"build"))
  on.exit(setwd(old),add=TRUE)
  writeLines(hs_c_source,"hs_series.c",useBytes=TRUE)
  unlink(c("hs_series.o",basename(hs_dll(out))))
  status <- tryCatch(system2(file.path(R.home("bin"),"R"),
                      c("CMD","SHLIB","hs_series.c"),stdout="compile.log",stderr="compile.log"),
                     error=function(e) 1L)
  if (status!=0L || !file.exists(basename(hs_dll(out)))) {
    if (Sys.getenv("HS_NATIVE")=="required") stop("Native compilation failed. See build/compile.log")
    warning("Native compilation failed. Using the slower R recurrence. See build/compile.log.")
    return(FALSE)
  }
  TRUE
}
hs_open <- function(out,profile,check_dll=TRUE) {
  p <- readRDS(file.path(out,"plan.rds"))
  if (!identical(p$profile,profile) || !identical(p$sources,hs_fingerprint()) ||
      !identical(p$version,R.version.string) || !identical(p$platform,R.version$platform))
    stop("Changed simulation sources, profile or R environment. Restore the originals or choose a new run name.")
  if (p$native && check_dll && !identical(p$dll_md5,file_md5(hs_dll(out))))
    stop("Missing or changed compiled code in build/. Restore or use a new run name.")
  p
}
# Project identity, input validation and local worker setup -------------------
hs_files <- c("simulations_Hankel_Stein.R","batchtools.slurm.tmpl","job_script.sh")
hs_fingerprint <- function() {
  if (any(!file.exists(hs_files))) stop("Run from the directory containing all three study files.")
  md <- tools::md5sum(hs_files)
  stopifnot(!anyNA(md))
  md
}
hs_worker_code <- function() {
  lines <- readLines(hs_files[1L],warn=FALSE,encoding="UTF-8")
  idx <- which(lines=="# END OF WORKER DEFINITIONS")
  stopifnot(length(idx)==1L)
  lines[seq_len(idx-1L)]
}
hs_start_cluster <- function(n,out,rank,p,phase) {
  cl <- parallel::makePSOCKcluster(n,methods=TRUE,homogeneous=TRUE,
          outfile=file.path(out,"log",sprintf("%s-rank-%02d.log",phase,rank)))
  ok <- FALSE
  on.exit(if(!ok) parallel::stopCluster(cl))
  code <- hs_worker_code()
  so <- if(p$native) normalizePath(hs_dll(out)) else NULL
  ready <- parallel::clusterCall(cl,hs_worker_init,getwd(),code,so)
  stopifnot(length(ready)==n,length(unique(unlist(ready)))==n)
  ok <- TRUE
  cl
}
hs_sens_design <- function(d,profile) {
  d[d$id %in% (if(profile=="smoke") c(1,2,8,12) else
          c(1:6,8:10,12,53,94,95,97,99,139)),,drop=FALSE]
}
hs_job_id <- function() Sys.getenv("SLURM_JOB_ID","local")
hs_prepare <- function(out,profile,nodes,workers) {
  stopifnot(nodes>=1L,workers>=1L,workers<=100L)
  if(profile=="production" && (nodes!=20L || workers!=64L))
    stop("The production allocation must be 20 nodes x 64 CPUs.")
  if(file.exists(file.path(out,"plan.rds"))) {
    p <- hs_open(out,profile)
    stopifnot(nodes==p$nodes,workers==p$workers)
    message("Verified existing plan. Completed, verified batches will be reused.")
    return(invisible(p))
  }
  if (length(list.files(file.path(out,"parts"),recursive=TRUE,pattern="[.]rds$")))
    stop("Saved batches but no matching plan. Restore the original plan before resuming.")
  for(k in c("build","log","parts","boot","benchmark","notes"))
    dir.create(file.path(out,k),recursive=TRUE,showWarnings=FALSE)
  for(j in seq_len(nodes)-1L) for(k in c("parts","boot"))
    dir.create(file.path(out,k,sprintf("%02d",j)),showWarnings=FALSE)
  start <- suppressWarnings(as.numeric(Sys.getenv("HS_JOB_START_EPOCH",Sys.getenv("SLURM_JOB_START_TIME",""))))
  if (!is.finite(start) || start<=0) start <- as.numeric(Sys.time())
  p <- list(profile=profile,run=basename(out),cfg=hs_profile(profile),nodes=nodes,
            workers=workers,sources=hs_fingerprint(),version=R.version.string,
            platform=R.version$platform,job=hs_job_id(),start=start,
            native=hs_compile(out))
  checks <- function(backend) {
    hs_seed(816773L)
    ck <- verify_engine()
    if (!all(ck$pass)) {print(ck[!ck$pass,]);stop("Preflight failed")}
    data.frame(backend,ck)
  }
  p$checks <- checks("R")
  if(p$native) {
    p$dll_md5 <- file_md5(hs_dll(out))
    load_accelerator(hs_dll(out))
    p$checks <- rbind(p$checks,checks("C"))
    p$retry_bits <- getOption("hs.retry.bits")
  }
  p$created <- format(Sys.time(),tz="UTC",usetz=TRUE)
  p$session <- basename(tempfile("calibration-"))
  hs_csv(p$checks,file.path(out,"checks.csv"))
  writeLines(c(capture.output(sessionInfo()),"",capture.output(print(p$sources))),
             file.path(out,"environment.txt"))
  hs_notes(out)
  atomic_save(p,file.path(out,"setup.rds"),TRUE)
  message("Preflight passed. Running separate, timed samples on the allocated hardware.")
  invisible(p)
}
hs_setup <- function(out,profile) {
  p <- readRDS(file.path(out,"setup.rds"))
  stopifnot(identical(p$version,R.version.string),identical(p$platform,R.version$platform),
            identical(p$job,hs_job_id()),identical(p$sources,hs_fingerprint()),p$profile==profile)
  if(p$native) stopifnot(identical(file_md5(hs_dll(out)),p$dll_md5))
  p
}

# Only fixed trial counts are used in this timing exercise. No p-values,
# estimates, decisions or other statistical outcomes inform the final design.
hs_time_worker <- function(slot,d,sd,cfg) {
  profile <- cfg$profile
  fast <- profile!="production"
  full_B <- cfg$B
  # Disjoint seeds. Main trials use 160-177 million and sensitivity trials
  # 360-377 million. Timings use streams above 800 million.
  cfg$prefix <- 740000000L
  cfg$B <- if (fast) 9L else 199L
  cfg$L <- if (fast) 12L else cfg$L
  cfg$ngrids <- 20L
  tiny <- hs_profile("smoke"); tiny$prefix <- 900000000L
  warm <- trial(d[1L,],slot,tiny,get_grid(d[1L,],1L,tiny))
  if(nzchar(warm$data$error)) stop("Benchmark warm-up failed / ",warm$data$error)
  # Warm up the paired code before measuring a representative subset.
  invisible(sensitivity_one(sd[1L,],1250000000L+slot,"smoke"))
  one <- function(kind,id,wall,ratio,complete) data.frame(
     slot=slot,kind=kind,id=id,seconds=wall,scale_factor=ratio,
     seconds_per_trial=wall*ratio,complete=complete)
  main <- lapply(seq_len(if(fast) 1L else 3L),function(k) {
    i <- (slot-1L+59L*(k-1L))%%nrow(d)+1L
    cell <- d[i,]
    r <- 3L*(slot-1L)+k
    t0 <- proc.time()[[3L]]
    z <- trial(cell,r,cfg,get_grid(cell,1L+(r-1L)%%cfg$ngrids,cfg))
    one("main",cell$id,proc.time()[[3L]]-t0,(full_B+1)/(cfg$B+1),!nzchar(z$data$error))
  })
  cell <- sd[1L+(slot-1L)%%nrow(sd),]
  seed <- 1300000000L+slot
  v <- hs_sens_layout(cell,if (fast) "smoke" else "production")
  # Shorten each bootstrap stream tenfold. Keep all quadrature sizes, all
  # weights, the Bartlett coupling and any extra null fits in the timing.
  if (!fast) v$B <- as.integer((v$B+1L)/10L)-1L
  v <- data.frame(cell[c("id","family","scenario","m","n","alpha","scale")],
       profile=profile,seed=seed,fold="development",v,alpha_hat=NA_real_,
       lower_hit=NA,upper_hit=NA,main_boot_lo=NA_real_,main_boot_hi=NA_real_,
       stat=NA_real_,exceed=NA_integer_,p=NA_real_,ties=NA_integer_,error="",
       abs_change=NA_real_,flip_05=NA,row.names=NULL)
  t0 <- proc.time()[[3L]]
  z <- tryCatch(hs_sens_compute(cell,seed,v),error=function(e) NULL)
  aux <- one("sensitivity",cell$id,proc.time()[[3L]]-t0,if(fast)1 else 10,
              !is.null(z) && !any(nzchar(z$error)))
  do.call(rbind,c(main,list(aux)))
}
hs_bench_path <- function(out,rank)
  file.path(out,"benchmark",sprintf("rank-%02d.rds",rank))
hs_benchmark <- function(out,profile,rank,workers) {
  p <- hs_setup(out,profile)
  stopifnot(rank>=0L,rank<p$nodes,workers==p$workers)
  d <- study_grid(profile)
  sd <- hs_sens_design(d,profile)
  cl <- hs_start_cluster(workers,out,rank,p,"timing")
  on.exit(parallel::stopCluster(cl),add=TRUE)
  measured <- parallel::parLapply(cl,rank*workers+seq_len(workers),"hs_time_worker",
                                 d=d,sd=sd,cfg=p$cfg,chunk.size=1L)
  a <- do.call(rbind,measured)
  a$rank <- rank
  a$host <- Sys.info()[["nodename"]]
  a$session <- p$session
  atomic_save(a,hs_bench_path(out,rank))
  message(sprintf("Rank %d / measured %d of %d paths",rank,sum(a$complete),nrow(a)))
  invisible(a)
}

# Infer per-setting compute time from medians across nodes. Each rank runs
# the 3 x 64 main probes plus 64 paired probes. Reweight the plan by the
# observed relative speed of each node, bounded to limit timing noise.
hs_clock_model <- function(obs,d,s,p) {
  count <- p$nodes*p$workers
  stopifnot(nrow(obs)==4L*count,all(obs$slot %in% seq_len(count)),
    all(obs$rank==(obs$slot-1L)%/%p$workers),
    all(tabulate(obs$slot[obs$kind=="main"],nbins=count)==3L),
    all(tabulate(obs$slot[obs$kind=="sensitivity"],nbins=count)==1L),
    !anyDuplicated(obs[c("slot","kind","id")]))
  keys <- paste(c(rep("main",nrow(d)),rep("sensitivity",nrow(s))),c(d$id,s$id))
  hit <- match(paste(obs$kind,obs$id),keys)
  keep <- obs$complete & is.finite(obs$seconds_per_trial) & obs$seconds_per_trial>0
  if(anyNA(hit) || mean(keep)<.95 || any(tabulate(hit[keep],length(keys))<3L))
    stop("Insufficient successful timing probes. Check the benchmark logs and hardware.")
  t <- obs$seconds_per_trial[keep]
  bycell <- factor(hit[keep],levels=seq_along(keys))
  rank <- obs$rank[keep]+1L
  speed <- rep(1,p$nodes)
  for (i in 1:3) {
    base <- as.numeric(tapply(t/speed[rank],bycell,median))
    speed <- as.numeric(tapply(t/base[bycell],factor(rank,levels=seq_len(p$nodes)),median))
    if (any(!is.finite(speed))) stop("A node supplied no usable timings")
    speed <- pmin(1.5,pmax(.75,speed/median(speed)))
  }
  base <- as.numeric(tapply(t/speed[rank],bycell,median))
  list(main=head(base,nrow(d)),sens=tail(base,nrow(s)),relative=speed)
}
hs_build_plan <- function(p,obs) {
  cfg <- p$cfg
  profile <- p$profile
  prod <- profile=="production"
  d <- study_grid(profile)
  d$n_grids <- cfg$ngrids
  s <- hs_sens_design(d,profile)
  e <- estimation_grid()
  elapsed <- max(0,as.numeric(Sys.time())-p$start)
  if (prod) {
    clock <- hs_clock_model(obs,d,s,p)
    # Reserve time for worker startup, shared storage and report generation.
    # The draw counts are frozen here. We do not stop on observed test results.
    reserve <- 25*60
    available <- max(60,7*3600-elapsed-reserve)
    capacity <- p$workers*sum(1/clock$relative)
    basecost <- sum(clock$main*d$reps)+sum(clock$sens*cfg$n_sens)
    suggested <- available*capacity/(1.04*basecost)
    # Keep each case balanced across twenty grids. The upper cap protects
    # the per-case seed layout and limits disk use on very fast hardware.
    mult <- min(4.5,max(.5,round(suggested*50)/50))
    d$reps <- as.integer(round(d$reps*mult/cfg$ngrids))*cfg$ngrids
    cfg$n_sens <- as.integer(2*round(cfg$n_sens*mult/2))
    seconds <- clock$main
    stime <- clock$sens
    slowdown <- clock$relative
    # Compact, restartable batches. Limit the time lost to any single timeout.
    chunk <- pmin(80L,pmax(2L,as.integer(floor(600/seconds))))
    schunk <- pmin(16L,pmax(1L,as.integer(floor(600/stime))))
  } else {
    mult <- suggested <- 1
    reserve <- 0
    seconds <- (0.36+c(.05,.33,.90)[d$m]*d$n/50)*cfg$L/96*(cfg$B+1)/400
    stime <- seconds[match(s$id,d$id)]*7
    slowdown <- rep(1,p$nodes)
    chunk <- rep(cfg$chunk,nrow(d));schunk <- rep(1L,nrow(s))
  }
  s$reps <- cfg$n_sens
  add <- function(kind,id,first,last,work) data.frame(kind,id,first,last,work,stringsAsFactors=FALSE)
  blocks <- function(g,kind,chunk,cost) {
    cnt <- as.integer(ceiling(g$reps/chunk))
    k <- rep(seq_len(nrow(g)),cnt)
    first <- 1L+(sequence(cnt)-1L)*chunk[k]
    last <- pmin(first+chunk[k]-1L,g$reps[k])
    add(kind,g$id[k],first,last,(last-first+1)*cost[k])
  }
  jobs <- rbind(blocks(d,"main",chunk,seconds),blocks(s,"sensitivity",schunk,stime),
        add("estimation",seq_len(nrow(e)),1L,cfg$n_est,cfg$n_est*ifelse(e$m>3,.0016,.00045)),
        add("conditioning",1L,1L,cfg$n_cond,cfg$n_cond*.006),
        add("moments",1L,1L,cfg$n_moment,cfg$n_moment*.000015),
        add("quadrature",c(2L,4L,5L,8L,12L),1L,1L,if(prod) 1 else .08),
        add("limits",2:3,1L,1L,if(prod)c(80,200) else c(1,1)),
        add("orbital",1L,1L,1L,if(prod)200 else 1))
  jobs$task <- seq_len(nrow(jobs))
  slots <- p$nodes*p$workers
  load <- numeric(slots)
  owner <- integer(nrow(jobs))
  relative <- rep(slowdown,each=p$workers)
  for(i in order(-jobs$work,jobs$task)) {
    j <- which.min(load)
    owner[i] <- j
    load[j] <- load[j]+jobs$work[i]*relative[j]
  }
  jobs$slot <- owner
  jobs$rank <- (owner-1L)%/%p$workers
  jobs$worker <- 1L+(owner-1L)%%p$workers
  stopifnot(all(d$reps%%cfg$ngrids==0),max(d$reps)<100000L,cfg$n_sens<100000L,
       !anyDuplicated(jobs$task),all(jobs$first<=jobs$last),
       sum(with(subset(jobs,kind=="main"),last-first+1))==sum(d$reps),
       sum(with(subset(jobs,kind=="sensitivity"),last-first+1))==sum(s$reps))
  if(prod) stopifnot(all(tabulate(owner,slots)>0L))
  p$cfg <- cfg
  p$design <- d
  p$sens <- s
  p$est <- e
  p$targets <- design_targets(d)
  p$jobs <- jobs
  p$workload <- data.frame(profile,workers=slots,target_hours=if(prod) 7 else NA_real_,
       elapsed_before_planning_s=elapsed,report_and_startup_allowance_s=reserve,
       suggested_multiplier=suggested,applied_multiplier=mult,
       at_bound=prod && (mult==.5 || mult==4.5),main_trials=sum(d$reps),
       primary_bootstrap_draws=as.double(sum(d$reps))*cfg$B,
       sensitivity_trials=sum(s$reps),B=cfg$B,L=cfg$L,grids=cfg$ngrids,
       predicted_hours=if(prod)(elapsed+reserve+max(load)*1.04)/3600 else NA_real_,
       uncompressed_boot_GiB=sum(d$reps)*as.double(cfg$B)*64/2^30,
       batches=nrow(jobs),estimated_files=nrow(jobs)+sum(jobs$kind=="main")+300L)
  p$unit_cost <- data.frame(kind=rep(c("main","sensitivity"),c(nrow(d),nrow(s))),
              id=c(d$id,s$id),seconds=c(seconds,stime),batch_size=c(chunk,schunk))
  p$allocation <- data.frame(slot=seq_len(slots),rank=(seq_len(slots)-1L)%/%p$workers,
                    relative_time=relative,estimated_seconds=load)
  p
}
hs_plan <- function(out,profile) {
  if (file.exists(file.path(out,"plan.rds"))) return(invisible(hs_open(out,profile)))
  p <- hs_setup(out,profile)
  timing <- do.call(rbind,lapply(seq_len(p$nodes)-1L,function(i) {
    z <- readRDS(hs_bench_path(out,i))
    stopifnot(all(z$rank==i),all(z$session==p$session))
    z
  }))
  hs_csv(timing,file.path(out,"benchmark.csv"))
  if (profile=="production" && length(unique(timing$host))!=p$nodes)
    stop("Benchmark needs one distinct host for each Slurm rank")
  p <- hs_build_plan(p,timing)
  tmp <- tempfile(tmpdir=out)
  saveRDS(p,tmp);p$key <- file_md5(tmp);unlink(tmp)
  for(k in c("design","sens","est","targets","jobs","workload","unit_cost","allocation"))
    hs_csv(p[[k]],file.path(out,paste0(k,".csv")))
  atomic_save(p,file.path(out,"plan.rds"),TRUE)
  print(p$workload)
  if(p$workload$at_bound) warning("Replication limit reached. Runtime may differ from the target.")
  invisible(p)
}
# Output archives are never broadcast to the master process. The much smaller
# table record becomes visible only after its corresponding archive is complete.
hs_path <- function(out,z,kind="parts")
  file.path(out,kind,sprintf("%02d",z$rank),sprintf("%07d.rds",z$task))
hs_part <- function(out,z,key,verify=TRUE) {
  path <- hs_path(out,z)
  if (!file.exists(path)) return("missing")
  tryCatch({
    x <- readRDS(path)
    if (!identical(x$key,key) || !identical(x$task,z$task) || !is.list(x$tables) ||
        !length(x$tables)) stop("Unexpected batch or schema")
    if (z$kind=="main") {
      d <- x$tables$trials
      stopifnot(all(d$id==z$id),identical(as.integer(d$rep),seq.int(z$first,z$last)))
      path <- hs_path(out,z,"boot")
      if (!identical(file.size(path),x$bytes) || (verify && !identical(file_md5(path),x$digest)))
        stop("Bootstrap archive damaged or missing")
    }
    if (z$kind=="sensitivity") {
      d <- x$tables$sensitivity_raw
      stopifnot(all(d$id==z$id),!anyDuplicated(d[c("seed","change")]),
                identical(unique(as.integer(d$rep)),seq.int(z$first,z$last)))
    }
    x
  },error=function(e) paste("invalid",conditionMessage(e)))
}
hs_execute <- function(z,cfg,design,est) {
  kind <- z$kind
  cell <- design[match(z$id,design$id),]
  reps <- seq.int(z$first,z$last)
  quick <- cfg$profile!="production"
  hs_seed(500000000+cfg$prefix+z$task)
  boot <- NULL
  tables <- switch(kind,
    main={
      gg <- 1L+(reps-1L)%%cfg$ngrids
      h <- lapply(unique(gg),function(k)get_grid(cell,k,cfg))
      outcomes <- lapply(seq_along(reps),function(i)
                  trial(cell,reps[i],cfg,h[[match(gg[i],unique(gg))]]))
      boot <- lapply(outcomes,"[[","archive")
      list(trials=do.call(rbind,lapply(outcomes,"[[","data")))
    },
    sensitivity=list(sensitivity_raw=do.call(rbind,lapply(reps,function(i)
         data.frame(rep=i,sensitivity_one(cell,sensitivity_seed(z$id,i,cfg),cfg$profile))))),
    estimation={
      e <- est[z$id,]
      list(estimation=estimation_task(e$m,e$n,e$alpha,cfg$n_est))
    },
    conditioning=list(conditioning=conditioning_checks(R=cfg$n_cond)),
    moments=list(moments=theory_checks(cfg$n_moment)),
    quadrature=list(quadrature=quad_example(cell,cfg)),
    limits=limit_study(z$id,quick=quick),
    orbital={
      a <- orbital_study(quick=quick)
      names(a) <- paste0("orbital_",names(a))
      a
    },stop("Unknown simulation"))
  list(tables=tables,boot=boot)
}
hs_one_task <- function(out,z,cfg,design,est,key) {
  old <- hs_part(out,z,key)
  if (is.list(old)) return("reused")
  start <- proc.time()[3L]
  warnings <- character()
  a <- withCallingHandlers(hs_execute(z,cfg,design,est),warning=function(w) {
    warnings <<- unique(c(warnings,conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  rec <- list(key=key,task=z$task,tables=a$tables,warnings=warnings,
              host=Sys.info()[["nodename"]],pid=Sys.getpid(),job=Sys.getenv("SLURM_JOB_ID","local"),
              seconds=unname(proc.time()[3L]-start),bytes=0)
  if (!is.null(a$boot)) {
    path <- hs_path(out,z,"boot")
    atomic_save(a$boot,path,compress=TRUE)
    rec$bytes <- file.size(path)
    rec$digest <- file_md5(path)
    stopifnot(rec$bytes>0,!is.na(rec$digest))
  }
  atomic_save(rec,hs_path(out,z))
  if (old=="missing") "new" else "repaired"
}
hs_worker_init <- function(root,src,dll) {
  setwd(root)
  eval(parse(text=src,keep.source=FALSE),envir=.GlobalEnv)
  if (!is.null(dll)) load_accelerator(dll)
  invisible(Sys.getpid())
}
hs_worker <- function(jobs,out,cfg,design,est,key,deadline) {
  state <- rep("deferred",nrow(jobs))
  errors <- character()
  for (i in seq_len(nrow(jobs))) {
    if (as.numeric(Sys.time())>=deadline) break
    z <- jobs[i,]
    state[i] <- tryCatch(hs_one_task(out,z,cfg,design,est,key),
              error=function(e) {
                errors <<- c(errors,sprintf("Task %d / %s",z$task,conditionMessage(e)))
                "error"
              })
  }
  list(counts=table(factor(state,levels=c("new","reused","repaired","error","deferred"))),errors=errors)
}
hs_node <- function(out,profile,rank,workers) {
  p <- hs_open(out,profile)
  stopifnot(rank>=0L,rank<p$nodes,workers==p$workers)
  deadline <- as.numeric(Sys.getenv("HS_STOP_EPOCH","Inf"))
  stopifnot(!is.na(deadline))
  jobs <- p$jobs[p$jobs$rank==rank,]
  if (!nrow(jobs)) return(TRUE)
  jobs <- jobs[order(-jobs$work,jobs$task),]
  pieces <- split(jobs,jobs$worker)
  n <- length(pieces)
  start <- proc.time()[3L]
  cl <- hs_start_cluster(n,out,rank,p,"study")
  on.exit(parallel::stopCluster(cl),add=TRUE)
  ans <- parallel::parLapply(cl,pieces,"hs_worker",out=out,cfg=p$cfg,design=p$design,
                             est=p$est,key=p$key,deadline=deadline,chunk.size=1L)
  counts <- Reduce("+",lapply(ans,"[[","counts"))
  errors <- unlist(lapply(ans,"[[","errors"))
  print(counts)
  if (length(errors)) writeLines(errors,stderr())
  history <- data.frame(rank,job=Sys.getenv("SLURM_JOB_ID","local"),
                        host=Sys.info()[["nodename"]],workers=n,seconds=unname(proc.time()[3L]-start),
                        t(as.matrix(as.numeric(counts))))
  names(history)[6:10] <- names(counts)
  hs_csv(history,tempfile(sprintf("history-%02d-",rank),file.path(out,"log"),".csv"))
  sum(counts[c("deferred","error")])==0
}

# END OF WORKER DEFINITIONS

# ============================================================================
# Inference, grid variation, paired and size-adjusted power
# ============================================================================
# Aggregate independent outer samples. Reused integration nodes are a source
# of clustering. B resamples of a fitted law never count as B more datasets.
# See notes/statistics.md for estimands, intervals and multiplicity families.
main_tables <- local({
  lev <- c(1L,5L,10L)
  margins <- c(.005,.010,.015)
  methods <- c("direct","laplace","moment","halfB","halfL")
  avg <- function(x) if (length(x)) mean(x) else NA_real_
  mx <- function(x) if (length(x)) max(x) else NA_real_
  q95 <- function(x) if (length(x)) unname(quantile(x,.95,names=FALSE)) else NA_real_
  prop <- function(k,n) ifelse(n>0,k/n,NA_real_)
  # Conditional binomial interval within one grid or one bootstrap experiment.
  exact <- function(k,n) {
    n <- rep_len(n,length(k))
    v <- n>0
    lo <- hi <- rep(NA_real_,length(k))
    i <- v & k>0
    lo[v] <- 0
    lo[i] <- qbeta(.025,k[i],n[i]-k[i]+1)
    i <- v & k<n
    hi[v] <- 1
    hi[i] <- qbeta(.975,k[i]+1,n[i]-k[i])
    list(lo=lo,hi=hi)
  }
  # KL divergence between Bernoulli distributions. Differences of log1p
  # keep the second term accurate near zero. Scalar arguments.
  kl <- function(x,y) {
    if (x==y) return(0)
    if (y==0 || y==1) return(Inf)
    if (x==0) return(-log1p(-y))
    if (x==1) return(-log(y))
    max(0,x*(log(x)-log(y)) + (1-x)*(log1p(-x)-log1p(-y)))
  }
  # Invert the conditional Chernoff inequality for a mean of independent,
  # potentially non-identical Bernoulli trials. Bisection endpoints point
  # outwards. alpha_tail applies separately to each endpoint.
  chernoff <- function(k,n,alpha_tail=.025) {
    if (n==0L) return(c(NA_real_,NA_real_))
    x <- k/n
    cost <- -log(alpha_tail)/n
    if (k==0) return(c(0,-expm1(-cost)))
    if (k==n) return(c(exp(-cost),1))
    side <- function(end) {
      inside <- x
      outside <- end
      for (iter in seq_len(42L)) {
        z <- (outside+inside)/2
        if (kl(x,z)>cost) outside <- z else inside <- z
      }
      outside
    }
    c(side(0),side(1))
  }
  # The t component measures variability across independent equal-sized
  # grids. The conservative conditional component prevents zero-width
  # intervals when all grids show zero successes (or identical counts).
  envelope <- function(bounds,gmeans,complete) {
    if (!complete || length(gmeans)<2L || anyNA(gmeans))
      return(list(mcse=NA_real_,lo=NA_real_,hi=NA_real_))
    mcse <- sd(gmeans)/sqrt(length(gmeans))
    h <- qt(.975,length(gmeans)-1L)*mcse
    mu <- mean(gmeans)
    list(mcse=mcse,lo=max(-1,min(bounds[1],mu-h)),hi=min(1,max(bounds[2],mu+h)))
  }
  verdict <- function(isnull,complete,v,g,nominal,ref,margin,lo,hi) {
    if (!v) return("no_data")
    if (!complete) return("incomplete")
    if (!isnull) return("descriptive")
    if (g<4L || ref<=0 || abs(ref-nominal)>1e-12 ||
        !is.finite(lo) || !is.finite(hi)) return("inconclusive")
    if (lo>=nominal-margin && hi<=nominal+margin) return("equivalent")
    if (lo>nominal+margin) return("high")
    if (hi<nominal-margin) return("low")
    "inconclusive"
  }
  # Clip very small bounds upwards, so CSV output never reports zero
  # merely because exp() underflowed.
  bound_p <- function(log_tail) pmin(1,pmax(.Machine$double.xmin,2*exp(log_tail)))
  holm <- function(p,n) {
    v <- is.finite(p)
    ans <- rep(NA_real_,length(p))
    if (any(v)) ans[v] <- p.adjust(p[v],method="holm",n=n)
    ans
  }
  valid_rank <- function(p,M)
    is.finite(p) & p>0 & p<=1 & round(p*M)>=1 & abs(p*M-round(p*M))<=1e-7
  validate <- function(d,design,B,L) {
    fields <- c("id","rep","grid","error","p","stat","exceed","ties","alpha_hat",
                "lower_hit","upper_hit","boot_lo_rate","boot_hi_rate","elapsed",
                "degree","roundoff",paste0("p_",methods))
    required <- c("id","rep","grid","error")
    if (nrow(d) && !all(required %in% names(d))) stop("Missing trial identifier or error column")
    for (f in setdiff(fields,names(d))) d[[f]] <- rep(NA_real_,nrow(d))
    fail <- as.character(d$error)
    fail[is.na(fail)] <- "Missing trial status"
    flag <- function(good,msg) {
      at <- which(!nzchar(fail) & (is.na(good) | !good))
      if (length(at)) fail[at] <<- msg
    }
    cid <- match(d$id,design$id)
    if (anyNA(cid) || any(!is.finite(d$rep)) ||
        any(d$rep!=floor(d$rep) | d$rep<1 | d$rep>design$reps[cid]))
      stop("Unplanned dataset id or replication")
    # Never interpret duplicates as additional evidence, even on resume.
    if (anyDuplicated(d[c("id","rep")])) stop("Duplicate id and rep in trial table")
    if (anyNA(d$grid) || any(d$grid!=(d$rep-1L)%%design$n_grids[cid]+1L))
      stop("Unexpected grid index in trial table")
    if ("seed" %in% names(d) && anyDuplicated(d$seed[!is.na(d$seed)]))
      stop("Duplicate dataset seed in trial table")
    if ("node_seed" %in% names(d)) {
      # Each node set must be shared exactly within one design-grid pair.
      node <- unique(d[!is.na(d$node_seed),c("id","grid","node_seed"),drop=FALSE])
      if (anyDuplicated(node[c("id","grid")]) || anyDuplicated(node$node_seed))
        stop("Inconsistent or reused node seeds across cases or grids")
    }
    if ("bootstrap_completed" %in% names(d))
      flag(d$bootstrap_completed==B,"Incomplete bootstrap draws")
    if ("B" %in% names(d)) flag(d$B==B,"B does not match design")
    if ("L" %in% names(d)) flag(d$L==L,"L does not match design")
    flag(valid_rank(d$p,B+1),"Off-grid main rank")
    flag(d$exceed==round(d$p*(B+1))-1,"Exceedances do not give the observed p-value")
    flag(is.finite(d$ties) & d$ties>=0 & d$ties<=d$exceed & d$ties==floor(d$ties),
         "Invalid number of bootstrap ties")
    flag(is.finite(d$stat) & d$stat>=0,"Invalid statistic")
    flag(is.finite(d$alpha_hat) & d$alpha_hat>0,"Invalid fitted alpha")
    flag(d$lower_hit %in% 0:1 & d$upper_hit %in% 0:1 & !(d$lower_hit & d$upper_hit),
         "Invalid fitted clipping indicators")
    flag(d$boot_lo_rate>=0 & d$boot_hi_rate>=0 & d$boot_lo_rate+d$boot_hi_rate<=1+1e-10,
         "Invalid bootstrap clipping proportions")
    flag(is.finite(d$elapsed) & d$elapsed>=0 & is.finite(d$roundoff) & d$roundoff>=0 &
           is.finite(d$degree) & d$degree>=0,"Invalid timing or numerical diagnostics")
    for (other in methods) {
      M <- if (other=="halfB") (B+1)/2 else B+1
      flag(valid_rank(d[[paste0("p_",other)]],M),paste("Off-grid",other,"rank"))
    }
    d$error <- fail
    d
  }
  analyze <- function(z,d,B,L,boot_ci) {
    null <- z$family=="null"
    M <- B+1L
    G <- z$n_grids
    N <- z$reps
    x <- d[!nzchar(d$error),,drop=FALSE]
    n <- nrow(x)
    ok <- n==N
    ng <- tabulate(x$grid,nbins=G)
    attempted <- tabulate(d$grid,nbins=G)
    planned <- N%/%G + as.integer(seq_len(G)<=N%%G)
    if (ok && any(ng!=planned)) stop("Unexpected grid counts")
    # Strike a distinction between an interrupted study and an invalid row.
    base <- data.frame(z,B=B,L=L,attempted=nrow(d),valid=n,failed=nrow(d)-n,
                       missing=N-nrow(d),grids=sum(ng>0),complete=ok)
    r <- round(M*x$p)
    k5 <- floor(5*M/100)
    a <- r<=k5
    if (null) {
      # Integer ranks avoid binning errors where a threshold lies on the grid.
      hist <- matrix(tabulate((x$grid-1L)*M+r,nbins=G*M),M,G)
      ec <- rbind(rep(0,G),matrix(apply(hist,2L,cumsum),M,G))
      by_grid <- sweep(ec,2L,ifelse(ng>0,ng,NA_real_),"/")
      expected <- (0:M)/M
      gdiff <- by_grid-expected
      Dg <- apply(abs(gdiff),2L,max)
      diff <- rowSums(ec)/if (n) n else NA_real_
      diff <- diff-expected
      D <- if (n) max(abs(diff)) else NA_real_
      worst <- if (n) which.max(abs(diff)) else NA_integer_
      # Only the strict conditional hypothesis of uniform ranks is used
      # for this DKW test. The empirical curve is never compared to U(0,1).
      dkw <- if (ok) bound_p(-2*n*D^2) else NA_real_
      dots <- by_grid[,ng>0,drop=FALSE]
      spread <- if (ok && G>1L) sqrt(rowSums((by_grid-rowMeans(by_grid))^2)/(G*(G-1))) else NA_real_
      cdf <- data.frame(id=z$id,valid=n,rank=0:M,cutoff=expected,
                        empirical=diff+expected,gap=diff,grid_mcse=spread,
                        smallest=if (n) apply(dots,1L,min) else NA_real_,
                        largest=if (n) apply(dots,1L,max) else NA_real_,
                        dkw_halfwidth=if (ok) sqrt(log(40)/(2*n)) else NA_real_)
    } else {
      D <- dkw <- NA_real_
      worst <- NA_integer_
      Dg <- rep(NA_real_,G)
      cdf <- NULL
    }
    split_gp <- lapply(1:3,function(i) {
      threshold <- lev[i]/100
      ref <- floor(M*lev[i]/100)/M
      margin <- margins[i]
      k <- tabulate(x$grid[r<=floor(M*lev[i]/100)],nbins=G)
      overall <- sum(k)
      phat <- prop(k,ng)
      est <- prop(overall,n)
      cp <- exact(k,ng)
      cb <- chernoff(overall,n)
      pair <- envelope(cb,phat,ok)
      lo <- max(0,pair$lo)
      hi <- pair$hi
      outcome <- verdict(null,ok,n,G,threshold,ref,margin,lo,hi)
      # Conservative two-sided bound valid for heterogeneous conditional rates.
      pval <- if (null && ok && ref>0) bound_p(-n*kl(est,ref)) else NA_real_
      detail <- data.frame(id=z$id,grid=seq_len(G),nominal=threshold,reference=ref,
                           planned=planned,attempted=attempted,valid=ng,failed=attempted-ng,
                           missing=planned-attempted,rejections=k,rate=phat,
                           cp_low=cp$lo,cp_high=cp$hi,grid_D=Dg)
      total <- data.frame(base,nominal=threshold,reference=ref,rejections=overall,rate=est,
                          ci_low=lo,ci_high=hi,grid_mcse=pair$mcse,
                          conditional_low=if(ok) cb[1] else NA_real_,
                          conditional_high=if(ok) cb[2] else NA_real_,
                          conditional_mcse=if(ok && min(ng)>1)
                            sqrt(sum(ng^2*phat*(1-phat)/(ng-1)))/n else NA_real_,
                          rate_min=overall/N,rate_max=(overall+N-n)/N,
                          margin=margin,status=outcome,level_p_bound=pval)
      list(grid=detail,total=total)
    })
    rates <- do.call(rbind,lapply(split_gp,"[[","total"))
    grids <- do.call(rbind,lapply(split_gp,"[[","grid"))
    primary <- rates[2,,drop=FALSE]
    ix <- x$exceed+1L
    summary <- data.frame(primary,mean_p=avg(x$p),uniform_mean=(M+1)/(2*M),
                          grid_D=D,grid_bound=dkw,
                          worst_cutoff=if (null && n) (worst-1)/M else NA_real_,
                          worst_gap=if (null && n) diff[worst] else NA_real_,
                          lower_rate=avg(x$lower_hit),upper_rate=avg(x$upper_hit),
                          boot_lo_rate=avg(x$boot_lo_rate),boot_hi_rate=avg(x$boot_hi_rate),
                          mean_alpha_hat=avg(x$alpha_hat),
                          rel_bias_alpha=if (null) avg(x$alpha_hat/z$alpha-1) else NA_real_,
                          elapsed_mean=avg(x$elapsed),elapsed_p95=q95(x$elapsed),
                          elapsed_sum=sum(x$elapsed),mean_degree=avg(x$degree),
                          max_degree=mx(x$degree),max_roundoff=mx(x$roundoff),
                          tie_rate=avg(x$ties>0),tie_fraction=avg(x$ties/B),
                          tail_spans_05=avg(boot_ci$lo[ix]<=.05 & boot_ci$hi[ix]>=.05),
                          mean_tail_width=avg(boot_ci$hi[ix]-boot_ci$lo[ix]))
    cut <- do.call(rbind,lapply(c("interior","lower","upper"),function(group) {
      use <- switch(group,interior=!(x$lower_hit | x$upper_hit),lower=x$lower_hit>0,upper=x$upper_hit>0)
      data.frame(id=z$id,group=group,valid=sum(use),rate=avg(a[use]),mean_p=avg(x$p[use]),
                 mean_alpha_hat=avg(x$alpha_hat[use]),boot_lo_rate=avg(x$boot_lo_rate[use]),
                 boot_hi_rate=avg(x$boot_hi_rate[use]))
    }))
    # Pairing preserves information from using the same dataset and resamples.
    # Bound the two directions of discordance separately at alpha/4 per tail.
    pairs <- do.call(rbind,lapply(methods,function(method) {
      other <- x[[paste0("p_",method)]]
      m2 <- if (method=="halfB") M/2 else M
      do.call(rbind,lapply(1:3,function(i) {
        k1 <- floor(M*lev[i]/100)
        k2 <- floor(m2*lev[i]/100)
        a <- r<=k1
        b <- round(other*m2)<=k2
        main_only <- tabulate(x$grid[a & !b],nbins=G)
        other_only <- tabulate(x$grid[!a & b],nbins=G)
        plus <- chernoff(sum(main_only),n,.0125)
        minus <- chernoff(sum(other_only),n,.0125)
        delta <- envelope(plus-rev(minus),prop(main_only-other_only,ng),ok)
        b_ci <- envelope(chernoff(sum(b),n),prop(tabulate(x$grid[b],nbins=G),ng),ok)
        other_lo <- max(0,b_ci$lo)
        other_hi <- b_ci$hi
        other_status <- verdict(null,ok,n,G,lev[i]/100,k2/m2,margins[i],other_lo,other_hi)
        # If the shorter prefix cannot attain .05, compare using its cutoff too.
        matched <- round(M*k2/m2)
        data.frame(id=z$id,method=method,valid=n,planned=N,complete=ok,
                   B_other=m2-1L,L_other=if(method=="halfL") L%/%2L else if(method=="moment") NA_integer_ else L,
                   nominal=lev[i]/100,reference_main=k1/M,reference_other=k2/m2,
                   rate_main=avg(a),rate_other=avg(b),difference=avg(as.numeric(a)-as.numeric(b)),
                   grid_mcse=delta$mcse,ci_low=delta$lo,ci_high=delta$hi,
                   other_low=other_lo,other_high=other_hi,other_status=other_status,
                   main_only=sum(main_only),other_only=sum(other_only),
                   flip_rate=avg(a!=b),matched_flip_rate=if (k2>0) avg((r<=matched)!=b) else NA_real_,
                   mean_abs_change=avg(abs(x$p-other)),p95_abs_change=q95(abs(x$p-other)))
      }))
    }))
    list(main_summary=summary,levels=rates,paired_levels=pairs,grid_rates=grids,cdf_grid=cdf,cutoffs=cut)
  }

  function(trials,design,B,L) {
    if (!is.data.frame(design) || !nrow(design) || anyDuplicated(design$id) ||
        anyNA(design$id) || any(design$reps<1 | design$n_grids<1 |
          design$reps%%design$n_grids!=0)) stop("Expected a nonempty, balanced case plan")
    if (B<3L || B%%2L!=1L || L<2L) stop("Need odd B >= 3 and L >= 2")
    if (!("null_id" %in% names(design))) design$null_id <- NA_integer_
    design$null_id[design$family=="null"] <- design$id[design$family=="null"]
    design <- design[intersect(c("id","family","scenario","m","n","alpha","scale","regime","reps","n_grids","null_id"),names(design))]
    if (is.null(trials) || !NROW(trials)) trials <- data.frame()
    trials <- validate(trials,design,B,L)
    groups <- split(seq_len(nrow(trials)),factor(trials$id,levels=design$id))
    boot_ci <- exact(0:B,B)
    tabs <- lapply(seq_len(nrow(design)),function(j) {
      analyze(design[j,,drop=FALSE],trials[groups[[j]],,drop=FALSE],B,L,boot_ci)
    })
    bound <- function(key) {
      d <- do.call(rbind,lapply(tabs,"[[",key))
      if (is.null(d)) return(data.frame(id=integer(),valid=integer(),rank=integer(),
        cutoff=numeric(),empirical=numeric(),gap=numeric(),grid_mcse=numeric(),
        smallest=numeric(),largest=numeric(),dkw_halfwidth=numeric()))
      rownames(d) <- NULL
      d
    }
    out <- setNames(lapply(names(tabs[[1L]]),bound),names(tabs[[1L]]))
    s <- out$main_summary
    a <- out$levels
    n_null <- sum(s$family=="null")
    a$level_p_holm <- holm(a$level_p_bound,3L*n_null)
    s$level_p_holm <- a$level_p_holm[a$nominal==.05]
    s$grid_p_holm <- holm(s$grid_bound,n_null)
    nid <- match(s$null_id,s$id)
    s$matched_null_rate <- s$rate[nid]
    s$matched_null_status <- s$status[nid]
    out$main_summary <- s
    out$levels <- a
    g <- out$grid_rates
    # A grid CDF depends on no particular nominal level. Compute its Holm
    # screen once per (id, grid), then repeat it beside all three rates.
    gi <- which(g$nominal==.05)
    gp <- ifelse(g$valid[gi]==g$planned[gi],
                  bound_p(-2*g$valid[gi]*g$grid_D[gi]^2),NA_real_)
    gid <- match(paste(g$id,g$grid),paste(g$id[gi],g$grid[gi]))
    g$grid_bound <- gp[gid]
    g$grid_p_holm <- holm(gp,sum(s$n_grids[s$family=="null"]))[gid]
    out$grid_rates <- g
    p <- out$paired_levels
    i <- match(p$id,s$id)
    p <- data.frame(s[i,c("family","scenario","m","n","alpha","scale","null_id")],p)
    j <- match(paste(p$null_id,p$method,p$nominal),paste(p$id,p$method,p$nominal))
    p$null_rate_main <- p$rate_main[j]
    p$null_rate_other <- p$rate_other[j]
    p$null_status_main <- a$status[match(paste(p$null_id,p$nominal),paste(a$id,a$nominal))]
    p$null_status_other <- p$other_status[j]
    p$both_sizes_equivalent <- !is.na(j) & p$null_status_main=="equivalent" &
      p$null_status_other=="equivalent"
    rownames(p) <- NULL
    out$paired_levels <- p
    out$paired <- p[p$nominal==.05,,drop=FALSE]
    rownames(out$paired) <- NULL
    out$failures <- trials[nzchar(trials$error),intersect(c("id","rep","grid","seed","error"),names(trials)),drop=FALSE]
    out
  }
})

# Exploratory matched-size comparison. Pass the same validation errors as
# main_tables() in trials$error. The only resampling here deletes one whole
# integration grid at a time. No bootstrap arrays or new samples are needed.
adjusted_power <- function(trials, design, B) {
  methods <- c(HS = "p", direct = "p_direct", laplace = "p_laplace", moment = "p_moment")
  fields <- c("id","family","scenario","m","n","alpha","scale","null_id","reps","n_grids")
  stopifnot(is.data.frame(design), all(fields %in% names(design)),
            !anyNA(design$id), !anyDuplicated(design$id),
            all(design$reps > 0 & design$n_grids > 0 & design$reps %% design$n_grids == 0),
            length(B) == 1L, is.finite(B), B >= 1, B == floor(B))
  M <- B + 1L
  alt <- which(design$family %in% c("alternative", "local"))
  idx <- rep(alt, each = length(methods))
  out <- design[idx,fields,drop = FALSE]
  rownames(out) <- NULL
  out$method <- rep(names(methods), length(alt))
  out$B <- rep(B,length(idx))
  out$nominal <- rep(.05,length(idx))
  out$status <- rep("missing_reference",length(idx))
  out$valid <- out$null_valid <- integer(length(idx))
  out$null_reps <- out$null_grids <- rep(NA_integer_,length(idx))
  outputs <- c("nominal_rate","null_nominal_rate","cutoff","boundary_probability",
               "null_below","null_at_cutoff","adjusted_power","adjusted_minus_nominal",
               "null_heldout_rate","cutoff_delete_min","cutoff_delete_max",
               "se_null","se_alternative","jackknife_se","ci_low","ci_high",
               "hs_minus_method","diff_jackknife_se","diff_low","diff_high")
  for (key in outputs) out[[key]] <- rep(NA_real_,length(idx))
  if (!length(alt)) return(out)

  if (!NROW(trials)) trials <- data.frame(id=integer(), rep=integer(), grid=integer())
  if (!all(c("id","rep","grid") %in% names(trials)))
    stop("Expected id, rep and grid in the outer trials")
  j <- match(trials$id,design$id)
  if (anyNA(j) || anyDuplicated(trials[c("id","rep")]) ||
      !isTRUE(all(trials$rep >= 1 & trials$rep <= design$reps[j] &
                  trials$rep == floor(trials$rep) &
                  trials$grid == 1L + (trials$rep - 1L) %% design$n_grids[j])))
    stop("Outer trial IDs or integration grids do not match the study plan")
  # A dataset must never train the calibration and also enter the power sample.
  if ("seed" %in% names(trials) && anyDuplicated(trials$seed[!is.na(trials$seed)]))
    stop("Repeated dataset seeds invalidate independent calibration")
  if ("node_seed" %in% names(trials)) {
    h <- unique(trials[!is.na(trials$node_seed),c("id","grid","node_seed"),drop=FALSE])
    if (anyDuplicated(h[c("id","grid")]) || anyDuplicated(h$node_seed))
      stop("Repeated or inconsistent integration grids")
  }
  # Filter whole paired rows, including any diagnostic failures supplied by
  # the main reducer. A missing method invalidates the four-method panel.
  good <- rep(TRUE,nrow(trials))
  if ("error" %in% names(trials)) good <- !is.na(trials$error) & !nzchar(as.character(trials$error))
  for (key in intersect(c("B","bootstrap_completed"),names(trials)))
    good <- good & trials[[key]] == B
  for (key in methods) {
    if (!key %in% names(trials)) {
      good[] <- FALSE
      break
    }
    r <- M * trials[[key]]
    good <- good & is.finite(r) & round(r) >= 1 & round(r) <= M & abs(r - round(r)) <= 1e-7
  }
  valid <- which(good)
  groups <- split(valid,factor(j[valid],levels=seq_len(nrow(design))))
  sizes <- lengths(groups)
  histograms <- function(i) {
    at <- groups[[i]]
    G <- design$n_grids[i]
    offset <- (trials$grid[at]-1L)*M
    lapply(methods,function(key) {
      bin <- offset + round(M * trials[[key]][at])
      matrix(tabulate(bin,nbins=G*M),M,G)
    })
  }
  # Integer rank comparisons enforce the leftmost empirical quantile when
  # 5% coincides with a CDF step. Reject only a fraction of the cutoff atom.
  threshold <- function(freq) {
    N <- sum(freq)
    cum <- cumsum(freq)
    k <- which(20*cum >= N)[1L]
    below <- cum[k]-freq[k]
    c(k = k, prob = (N-20*below)/(20*freq[k]), below = below, at = freq[k])
  }
  score <- function(freq,cut) {
    k <- cut[["k"]]
    (sum(freq[seq_len(k-1L)]) + cut[["prob"]]*freq[k])/sum(freq)
  }
  nominal <- function(freq) sum(freq[seq_len(floor(M/20))])/sum(freq)
  calibrate <- function(h) {
    f <- rowSums(h)
    cut <- threshold(f)
    deleted <- lapply(seq_len(ncol(h)),function(g) threshold(f-h[,g]))
    heldout <- vapply(seq_along(deleted),function(g) score(h[,g],deleted[[g]]),numeric(1L))
    k <- vapply(deleted,"[[",numeric(1L),"k")
    list(cut = cut, deleted = deleted, values = c(
      null_nominal_rate = nominal(f), cutoff = cut[["k"]]/M,
      boundary_probability = cut[["prob"]], null_below = cut[["below"]],
      null_at_cutoff = cut[["at"]], null_heldout_rate = mean(heldout),
      cutoff_delete_min = min(k)/M, cutoff_delete_max = max(k)/M))
  }
  evaluate <- function(h,ref) {
    f <- rowSums(h)
    list(rate = nominal(f), power = score(f,ref$cut),
         # Jackknife the independent samples separately. Removing one null
         # grid changes the threshold. Removing one alternative grid does not.
         null = vapply(ref$deleted,function(cut) score(f,cut),numeric(1L)),
         alt = vapply(seq_len(ncol(h)),function(g) score(f-h[,g],ref$cut),numeric(1L)))
  }
  jkvar <- function(x) (length(x)-1)/length(x)*sum((x-mean(x))^2)
  uncertainty <- function(power,null,alt,lower,technical) {
    v0 <- jkvar(null)
    v1 <- jkvar(alt)
    se <- sqrt(v0+v1)
    low <- high <- NA_real_
    # Zero estimated variation gives no useful interval. The t multiplier
    # uses the smaller grid count to avoid relying on extra degrees of freedom.
    if (!technical && se > 1e-14) {
      width <- qt(.975,min(length(null),length(alt))-1)*se
      low <- max(lower,power-width)
      high <- min(1,power+width)
    }
    c(sqrt(v0),sqrt(v1),se,low,high)
  }

  refs <- vector("list",nrow(design))
  for (s in seq_along(alt)) {
    i <- alt[s]
    z <- design[i,]
    rows <- (s-1L)*length(methods) + seq_along(methods)
    out$valid[rows] <- sizes[i]
    k <- match(z$null_id,design$id)
    if (is.na(k)) next
    base <- design[k,]
    if (!isTRUE(base$family == "null" && base$m == z$m && base$n == z$n &&
                base$scale == z$scale && base$alpha == z$alpha)) {
      out$status[rows] <- "mismatched_reference"
      next
    }
    out$null_reps[rows] <- base$reps
    out$null_grids[rows] <- base$n_grids
    out$null_valid[rows] <- sizes[k]
    bad0 <- sizes[k] != base$reps
    bad1 <- sizes[i] != z$reps
    if (bad0 || bad1) {
      out$status[rows] <- if (bad0 && bad1) "incomplete_both" else
                          if (bad0) "incomplete_null" else "incomplete_alternative"
      next
    }
    if (min(base$n_grids,z$n_grids) < 2L) {
      out$status[rows] <- "insufficient_grids"
      next
    }
    technical <- min(base$n_grids,z$n_grids) < 5L || base$reps < 400L
    out$status[rows] <- if (technical) "technical_only" else "exploratory"
    if (is.null(refs[[k]])) refs[[k]] <- lapply(histograms(k),calibrate)
    ref <- refs[[k]]
    est <- Map(evaluate,histograms(i),ref)
    hs <- est[[1L]]
    for (r in seq_along(methods)) {
      a <- rows[r]
      w <- ref[[r]]$values
      out[a,names(w)] <- as.list(w)
      e <- est[[r]]
      out$nominal_rate[a] <- e$rate
      out$adjusted_power[a] <- e$power
      out$adjusted_minus_nominal[a] <- e$power - e$rate
      err <- uncertainty(e$power,e$null,e$alt,0,technical)
      out[a,c("se_null","se_alternative","jackknife_se","ci_low","ci_high")] <- as.list(err)
      if (r > 1L) {
        delta <- hs$power - e$power
        out$hs_minus_method[a] <- delta
        err <- uncertainty(delta,hs$null-e$null,hs$alt-e$alt,-1,technical)
        out[a,c("diff_jackknife_se","diff_low","diff_high")] <- as.list(err[3:5])
      }
    }
  }
  out
}

# ============================================================================
# Stability and estimation trends
# ============================================================================
# Estimator diagnostics on the main experiment. Source core.R and design.R.
# A successful fit is still informative if subsequent quadrature or bootstrap
# work failed. The boot columns use only the fully completed bootstrap rows.
fit_tables <- local({
  avg <- function(x) if (length(x)) mean(x) else NA_real_
  mx <- function(x) if (length(x)) max(x) else NA_real_
  stdev <- function(x) if (length(x)>1L) sd(x) else NA_real_
  rms <- function(x) if (length(x)) sqrt(mean(x^2)) else NA_real_
  rms_se <- function(x) {
    if (length(x)<2L || !any(x!=0)) return(NA_real_)
    sd(x^2)/(2*sqrt(length(x))*rms(x))
  }
  qs <- function(x,p) {
    if (!length(x)) return(rep(NA_real_,length(p)))
    quantile(x,p,names=FALSE,type=7)
  }
  whole <- function(x) is.finite(x) & x>0 & x==floor(x)
  check_plan <- function(design, targets) {
    need <- c("id","family","scenario","m","n","alpha","scale","regime","reps")
    if (!is.data.frame(design) || !nrow(design) || !all(need %in% names(design)) ||
        anyNA(design[need]) || !all(whole(design$id)) || anyDuplicated(design$id) ||
        !all(whole(design$reps)) || !all(whole(design$n) & design$n>=2L) ||
        !all(design$m %in% 1:3) || !all(is.finite(design$alpha) & design$alpha>design$m-.5) ||
        !all(design$family %in% c("null","alternative","local","stress")) ||
        any((design$family=="null") != (design$scenario=="null")))
      stop("Invalid estimator study design")
    ref <- design_targets(design)
    if (!is.data.frame(targets) || !all(names(ref) %in% names(targets)) ||
        anyDuplicated(targets$id) || !setequal(targets$id,design$id))
      stop("Expected exactly one population target per case ID")
    targets <- targets[match(design$id,targets$id),names(ref),drop=FALSE]
    for (k in names(ref)) {
      same <- if (is.numeric(ref[[k]])) {
        x <- ref[[k]]
        y <- targets[[k]]
        all((is.na(x) & is.na(y)) |
            (is.finite(x) & is.finite(y) & abs(x-y)<=1e-11*pmax(abs(x),1)))
      } else identical(as.character(ref[[k]]),as.character(targets[[k]]))
      if (!isTRUE(same)) stop("Population targets disagree with the design in ",k)
    }
    data.frame(design[need],ref[setdiff(names(ref),"id")],stringsAsFactors=FALSE)
  }

  fit_row <- function(z,d) {
    n <- z$n
    m <- z$m
    null <- z$family=="null"
    lo <- m-.5+n^(-2)
    hi <- 100*n
    a <- d$alpha_hat
    l <- d$lower_hit
    u <- d$upper_hit
    # Check the clipping signs against the profile gap. Re-evaluate the
    # interior score by dimension, independently of the stored residual.
    inside <- (l==0 & u==0)
    safe_a <- ifelse(is.finite(a) & a>=lo & a<=hi,a,lo)
    g <- -m*log(safe_a)
    for (j in seq_len(m)) g <- g+digamma(safe_a-(j-1)/2)
    residual <- abs(g-d$gap)
    fit_ok <- is.finite(a) & a>=lo & a<=hi & is.finite(d$gap) &
      l %in% 0:1 & u %in% 0:1 & !(l & u) &
      (l==(d$gap<=profile_g(lo,m))) & (u==(d$gap>=profile_g(hi,m))) &
      (!l | a==lo) & (!u | a==hi) &
      ((inside & is.finite(d$root_error) & d$root_error>=0 &
          abs(d$root_error-residual)<=1e-11) | (!inside & is.na(d$root_error))) &
      is.finite(d$observed_cond) & d$observed_cond>=1-1e-10
    if (null) fit_ok <- fit_ok & is.finite(d$sigma_rel) & d$sigma_rel>=0 &
      is.finite(d$omega_rel) & d$omega_rel>=0
    fit_ok[is.na(fit_ok)] <- FALSE
    trial_error <- is.na(d$error) | nzchar(as.character(d$error))
    x <- d[fit_ok,,drop=FALSE]
    k <- nrow(x)
    interior <- !(x$lower_hit | x$upper_hit)
    a <- x$alpha_hat
    target <- z$pseudo_alpha
    err <- if (is.finite(target)) a-target else numeric()
    rel <- if (is.finite(target)) 100*err/target else numeric()
    sigma <- if (null) 100*x$sigma_rel else numeric()
    omega <- if (null) 100*x$omega_rel else numeric()
    aq <- qs(a,c(.025,.05,.5,.95,.975,.99))
    # Residual of the constrained optimum is zero at a correctly activated
    # bound, even when the unconstrained score itself is far from zero.
    kkt <- ifelse(interior,x$root_error,0)
    B <- x$B
    admissible <- function(v) is.finite(v) & v>=0 & v<=1 & abs(v*B-round(v*B))<1e-7
    boot_ok <- !trial_error[fit_ok] & whole(B) & x$bootstrap_completed==B &
      is.finite(x$boot_alpha_mean) & x$boot_alpha_mean>=lo-1e-9 & x$boot_alpha_mean<=hi+1e-9 &
      is.finite(x$boot_alpha_sd) & x$boot_alpha_sd>=0 &
      admissible(x$boot_lo_rate) & admissible(x$boot_hi_rate) &
      x$boot_lo_rate+x$boot_hi_rate<=1+1e-12
    b <- x[which(boot_ok),,drop=FALSE]
    expected_gap <- if (null) profile_g(z$alpha,m)-profile_g(n*z$alpha,m) else NA_real_
    shifts <- (seq_len(m)-1)/2
    sd_gap <- if (null) sqrt(sum(trigamma(z$alpha-shifts))/n -
                              sum(trigamma(n*z$alpha-shifts))) else NA_real_
    data.frame(z,attempted=nrow(d),valid=k,failed=nrow(d)-k,missing=z$reps-nrow(d),
      complete=k==z$reps,trial_errors=sum(trial_error),
      fits_with_trial_error=sum(fit_ok & trial_error),boot_valid=nrow(b),
      boot_complete=nrow(b)==z$reps,lower_bound=lo,upper_bound=hi,
      lower_hits=sum(x$lower_hit),upper_hits=sum(x$upper_hit),
      lower_hit_pct=100*avg(x$lower_hit),upper_hit_pct=100*avg(x$upper_hit),
      clipped_pct=100*avg(!interior),interior_fits=sum(interior),
      root_error_p95=qs(x$root_error[interior],.95),root_error_max=mx(x$root_error[interior]),
      profile_kkt_max=mx(kkt),gap_mean=avg(x$gap),gap_sd=stdev(x$gap),
      exact_null_gap_mean=expected_gap,exact_null_gap_sd=sd_gap,
      null_gap_mean_z=if (null && k==z$reps) sqrt(k)*(avg(x$gap)-expected_gap)/sd_gap else NA_real_,
      cond_median=qs(x$observed_cond,.5),
      cond_p99=qs(x$observed_cond,.99),cond_max=mx(x$observed_cond),
      alpha_mean=avg(a),alpha_sd=stdev(a),alpha_p025=aq[1],alpha_p05=aq[2],
      alpha_median=aq[3],alpha_p95=aq[4],alpha_p975=aq[5],alpha_p99=aq[6],
      alpha_bias=avg(err),alpha_rmse=rms(err),alpha_bias_pct=avg(rel),
      alpha_bias_mcse_pct=if (k>1L) stdev(rel)/sqrt(k) else NA_real_,
      alpha_rmse_pct=rms(rel),alpha_rmse_mcse_pct=rms_se(rel),
      alpha_abs_error_p95_pct=qs(abs(rel),.95),alpha_abs_error_p99_pct=qs(abs(rel),.99),
      sigma_rmse_pct=rms(sigma),sigma_rmse_mcse_pct=rms_se(sigma),
      sigma_error_median_pct=qs(sigma,.5),sigma_error_p95_pct=qs(sigma,.95),
      sigma_error_p99_pct=qs(sigma,.99),omega_rmse_pct=rms(omega),
      omega_rmse_mcse_pct=rms_se(omega),omega_error_median_pct=qs(omega,.5),
      omega_error_p95_pct=qs(omega,.95),omega_error_p99_pct=qs(omega,.99),
      alpha_scaled_rmse_pct=sqrt(n)*rms(rel),sigma_scaled_rmse_pct=sqrt(n)*rms(sigma),
      omega_scaled_rmse_pct=sqrt(n)*rms(omega),
      boot_lower_hit_pct=100*avg(b$boot_lo_rate),boot_upper_hit_pct=100*avg(b$boot_hi_rate),
      boot_alpha_shift_pct=100*avg(b$boot_alpha_mean/b$alpha_hat-1),
      boot_alpha_sd_mean=avg(b$boot_alpha_sd))
  }

  trend_rows <- function(s) {
    # Require exact agreement on the fixed shape and scale. Grouping by
    # regime alone would pool distinct true shapes in the scalar checks.
    v <- s[s$family=="null" & !s$regime %in% c("boundary_moving","guard_lower","guard_upper"),]
    keys <- c("m","regime","scale","alpha")
    groups <- unique(v[keys])
    result <- list()
    for (i in seq_len(nrow(groups))) {
      use <- rep(TRUE,nrow(v))
      for (key in keys) use <- use & v[[key]]==groups[[key]][i]
      g <- v[use,]
      g <- g[order(g$n),]
      J <- nrow(g)
      if (J<2L) next
      if (anyDuplicated(g$n)) stop("Duplicate n in a fixed null sequence")
      a <- log(g$n)-mean(log(g$n))
      weights <- a/sum(a^2)
      for (p in c("alpha","sigma","omega")) {
        rm <- g[[paste0(p,"_rmse_pct")]]
        se <- g[[paste0(p,"_rmse_mcse_pct")]]
        scaled <- sqrt(g$n)*rm
        good <- all(g$complete)
        status <- if (!good) "incomplete" else if (any(!is.finite(rm) | rm<=0)) "undefined" else
          if (J==2L) "two_sizes" else "descriptive"
        usable <- status %in% c("two_sizes","descriptive")
        ratio <- slope <- ratio_se <- slope_se <- NA_real_
        if (usable) {
          ratio <- scaled[J]/scaled[1]
          slope <- sum(weights*log(rm))
          # Delta method for independent fixed design cells.
          ratio_se <- ratio*sqrt(sum((se[c(1L,J)]/rm[c(1L,J)])^2))
          slope_se <- sqrt(sum((weights*se/rm)^2))
        }
        result[[length(result)+1L]] <- data.frame(groups[i,,drop=FALSE],
          parameter=p,n_sizes=J,n_completed=sum(g$complete),complete=good,status=status,
          id_first=g$id[1],id_last=g$id[J],n_min=g$n[1],n_max=g$n[J],
          rmse_first_pct=rm[1],rmse_last_pct=rm[J],scaled_first_pct=scaled[1],scaled_last_pct=scaled[J],
          scaled_ratio=ratio,scaled_ratio_mcse=ratio_se,log_slope=slope,log_slope_mcse=slope_se,
          decreasing_steps=if (usable) sum(diff(rm)<0) else NA_integer_,
          clipped_first_pct=g$clipped_pct[1],clipped_last_pct=g$clipped_pct[J])
      }
    }
    if (length(result)) return(do.call(rbind,result))
    data.frame(m=integer(),regime=character(),scale=character(),alpha=numeric(),
      parameter=character(),n_sizes=integer(),n_completed=integer(),complete=logical(),status=character(),
      id_first=integer(),id_last=integer(),n_min=integer(),n_max=integer(),
      rmse_first_pct=numeric(),rmse_last_pct=numeric(),scaled_first_pct=numeric(),scaled_last_pct=numeric(),
      scaled_ratio=numeric(),scaled_ratio_mcse=numeric(),log_slope=numeric(),log_slope_mcse=numeric(),
      decreasing_steps=integer(),clipped_first_pct=numeric(),clipped_last_pct=numeric())
  }
  function(trials,design,targets) {
    plan <- check_plan(design,targets)
    if (is.null(trials) || !NROW(trials)) trials <- data.frame()
    if (!is.data.frame(trials) || (nrow(trials)>0 && !all(c("id","rep","error") %in% names(trials))))
      stop("Expected a trial table with id, rep and error")
    fields <- c("id","rep","error","alpha_hat","lower_hit","upper_hit","sigma_rel","omega_rel",
                "gap","root_error","observed_cond","B","bootstrap_completed","boot_lo_rate",
                "boot_hi_rate","boot_alpha_mean","boot_alpha_sd")
    for (f in setdiff(fields,names(trials))) trials[[f]] <- rep(NA_real_,nrow(trials))
    j <- match(trials$id,plan$id)
    if (anyNA(j) || !all(whole(trials$rep) & trials$rep<=plan$reps[j]) ||
        anyDuplicated(trials[c("id","rep")])) stop("Duplicate or unplanned estimator replication")
    if ("seed" %in% names(trials) && anyDuplicated(trials$seed[!is.na(trials$seed)]))
      stop("Duplicate dataset seed")
    rows <- split(seq_len(nrow(trials)),factor(j,levels=seq_len(nrow(plan))))
    s <- do.call(rbind,lapply(seq_len(nrow(plan)),function(i)
      fit_row(plan[i,,drop=FALSE],trials[rows[[i]],fields,drop=FALSE])))
    t <- trend_rows(s)
    rownames(s) <- rownames(t) <- NULL
    list(fit_summary=s,fit_trends=t)
  }
})

# ============================================================================
# Estimation and conditioning plots
# ============================================================================
# Visual companion to the MLE sampling and conditioning CSV files.
# All estimates and intervals use successful fits as their denominator.
write_diagnostic_plots <- function(est, cond, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(file.path(out,"estimates.pdf"), width=11, height=7.5,
                 title="Wishart estimation diagnostics", useDingbats=FALSE)
  on.exit(grDevices::dev.off(), add=TRUE)
  par(mar=rep(0,4), xaxs="i", yaxs="i", family="Helvetica")
  ink <- "#182F48"; muted <- "#4E6474"; teal <- "#00766C"; orange <- "#BC4B18"
  line <- "#D8E1E8"; pale <- "#F2F6FA"
  label <- function(x,y,s,size=.82,col=ink,bold=FALSE,adj=0)
    text(x,y,s,adj=c(adj,.5),cex=size,col=col,font=if (bold) 2 else 1)
  header <- function(page,title,sub) {
    plot.new()
    plot.window(c(0,100), c(0,100))
    label(4,96,"WISHART    /    HANKEL-STEIN TEST",.76,teal,TRUE)
    label(96,96,sprintf("ESTIMATION DIAGNOSTICS     %02d",page),.76,muted,TRUE,1)
    label(4,89.8,title,1.61,ink,TRUE)
    label(4,84.6,sub,.88,muted)
    segments(4,81.4,96,81.4,col=line)
  }
  foot <- function(a,b,last) {
    segments(4,11.1,96,11.1,col=line)
    for (i in 1:3) label(4,11.6-i*3.35,c(a,b,last)[i],.78,muted)
  }
  pct <- function(x) ifelse(is.finite(x),sprintf("%.1f",x),"--")
  shade <- function(y,dy) {
    even <- seq_along(y) %% 2 == 1
    rect(4,y[even]-dy*.5,96,y[even]+dy*.5,border=NA,col=pale)
  }
  if (NROW(est)) {
    e <- est[order(est$m,est$alpha,est$n),,drop=FALSE]
    dy <- min(5,55/nrow(e))
    y <- 68.8 - (seq_len(nrow(e))-.5)*dy
    size <- min(.82,dy/4.15)
    design <- function() {
      shade(y,dy)
      label(4.5,77,sprintf("Sampling   /   %d failures",sum(e$failures)),.85,ink,TRUE)
      label(c(6,11,16.5,23),72.4,c("m","n","alpha","Valid"),.8,muted,TRUE,.5)
      label(6,y,e$m,size,ink,TRUE,.5)
      label(11,y,e$n,size,ink,FALSE,.5)
      label(16.5,y,sprintf("%g",e$alpha),size,ink,FALSE,.5)
      label(23,y,e$successes,size,ink,FALSE,.5)
      segments(26.5,69,26.5,min(y)-dy/2,col=line)
    }

    header(1,"How accurately are the parameters estimated?",
      "The simulation uses identity scale Sigma and precision Omega = I/2. Each row gives the dimension, sample size, true shape and valid fits.")
    design()
    label(28.4,77,"Relative bias (%)",.86,ink,TRUE)
    label(50.5,77,"Relative root mean squared error (%)",.86,ink,TRUE)
    bias <- cbind(e$alpha_bias_pct,e$sigma_trace_bias_pct,e$omega_trace_bias_pct)
    err <- cbind(e$alpha_rmse_pct,e$sigma_rmse_pct,e$omega_rmse_pct)
    ref <- cbind(e$interior_alpha_rse_pct,e$interior_sigma_rrmse_pct,e$interior_omega_rrmse_pct)
    cap <- max(10,10*ceiling(max(c(0,err,ref),na.rm=TRUE)/10))
    for (j in 1:3) {
      name <- c("alpha","Sigma","Omega")[j]
      h <- 33.1+(j-1)*7.15
      label(h,72.4,name,.8,muted,TRUE,1)
      b <- bias[,j]
      label(h,y,ifelse(is.finite(b),sprintf("%+.2f",b),"--"),size,
            ifelse(is.na(b),muted,ifelse(b < 0,teal,orange)),FALSE,1)
      x <- 50.5 + (j-1)*15.45
      pos <- function(v) x+9.7*v/cap
      label(x,72.4,name,.8,muted,TRUE)
      rect(x,y-.76,pos(cap),y+.76,border=NA,col=line)
      rect(x,y-.76,pos(err[,j]),y+.76,border=NA,col=teal)
      segments(pos(ref[,j]),y-1.02,pos(ref[,j]),y+1.02,col=orange,lwd=1.75)
      label(x+14.2,y,pct(err[,j]),size,ink,FALSE,1)
    }
    foot(sprintf("Teal bars share a scale from 0 to %g%%. Orange ticks give first-order predictions for an interior parameter.",cap),
         "Matrix bias uses the trace relative to its true value. Matrix errors use the Frobenius norm of the error divided by the norm of the true matrix.",
         "Frequent clipping can reduce the observed error. The next page shows how often the shape estimate reaches each limit.")

    header(2,"Shape limits and confidence interval coverage",
      "Coverage is the fraction of fitted 95% log-Wald intervals containing the true parameter. For each matrix, the target is its first diagonal entry.")
    design()
    label(28.4,77,"Shape at limit (%)",.86,ink,TRUE)
    clips <- cbind(e$lower_hit_pct,e$upper_hit_pct)
    for (j in 1:2) {
      x <- 28.4+(j-1)*10.5
      label(x,72.4,c("Lower","Upper")[j],.8,muted,TRUE)
      rect(x,y-1.23,x+9.6,y+1.23,border=NA,col=ifelse(clips[,j]>0,"#FFE9D9",NA))
      label(x+8.6,y,pct(clips[,j]),size,ifelse(clips[,j]>0,orange,ink),FALSE,1)
    }
    cv <- cbind(e$alpha_cover95_pct,e$sigma11_cover95_pct,e$omega11_cover95_pct)
    intervals <- matrix(NA_real_,length(cv),2)
    for (i in which(is.finite(cv))) {
      R <- rep(e$successes,3)[i]
      intervals[i,] <- 100*binom.test(round(R*cv[i]/100), R)$conf.int
    }
    left <- 10*floor(min(c(80,intervals[,1]),na.rm=TRUE)/10)
    label(50.5,77,sprintf("Coverage (%%)    /    plots span %g to 100%%",left),.86,ink,TRUE)
    for (j in 1:3) {
      x <- 50.5+(j-1)*15.45
      label(x,72.4,c("alpha","Sigma[1,1]","Omega[1,1]")[j],.80,muted,TRUE)
      pos <- function(v) x+9.7*(v-left)/(100-left)
      ci <- intervals[seq_along(y)+(j-1)*length(y),,drop=FALSE]
      segments(pos(95),69,pos(95),min(y)-dy/2,col=orange,lty=2,lwd=1.4)
      segments(pos(ci[,1]),y,pos(ci[,2]),y,col=teal,lwd=1.9)
      points(pos(cv[,j]),y,col=teal,pch=16,cex=.7)
      label(x+14.5,y,pct(cv[,j]),size,ink,FALSE,1)
    }
    foot("The dashed line marks 95% coverage. Teal bars are pointwise 95% exact binomial intervals for coverage across independent samples.",
         "Orange cells indicate at least one clipped fit. The shape limits are m - 0.5 + 1/n^2 and 100n. Both percentages use all successful fits.",
         "The log-Wald approximation assumes inactive limits. Coverage near either limit can differ substantially from 95%.")
  }
  if (NROW(cond)) {
    d <- cond
    header(3,"Numerical sensitivity to matrix transformations",
      "Each fit is repeated after a change of coordinates. The table gives maximum relative discrepancies across valid pairs.")
    dy <- min(6,55/nrow(d))
    y <- 68.8-(seq_len(nrow(d))-.5)*dy
    size <- min(.81,dy/4.1)
    shade(y,dy)
    label(4.5,77,sprintf("Design    /    m = %s    n = %s",paste(unique(d$m),collapse=","),paste(unique(d$n),collapse=",")),.84,ink,TRUE)
    label(c(7,16,26,33),72.4,c("alpha","Change","Valid","Failed"),.8,muted,TRUE,.5)
    values <- cbind(d$alpha_rel_max,d$sigma_rel_max,d$omega_rel_max,
                    d$sigma_pullback_rel_max,d$omega_pullback_rel_max,d$residual_gram_rel_max)
    change <- ifelse(d$case=="rotation","Rotation",
              ifelse(d$condition_number==1,sprintf("Scale %.0e",d$largest_scale_eigenvalue),
                     sprintf("Cond. %.0e",d$condition_number)))
    label(7,y,sprintf("%g",d$alpha),size,ink,TRUE,.5)
    label(16,y,change,size,ink,FALSE,.5)
    label(26,y,d$successes,size,ink,FALSE,.5)
    label(33,y,d$failures,size,ifelse(d$failures>0,orange,ink),FALSE,.5)
    label(37.5,77,"Transformed fit",.84,ink,TRUE)
    label(66.9,77,"Mapped back",.84,ink,TRUE)
    label(86.5,77,"Residuals",.84,ink,TRUE)
    for (j in 1:6) {
      x <- 37.4+(j-1)*9.8
      v <- values[,j]
      label(x+4.65,72.4,c("alpha","Sigma","Omega","Sigma","Omega","Gram")[j],.8,muted,TRUE,.5)
      color <- c("#E5F5F0","#DBEAF1","#FFF0D0","#FFD2B5")[1L+(v>=1e-12)+(v>=1e-8)+(v>=1e-4)]
      rect(x,y-.46*dy,x+9.3,y+.46*dy,border=NA,col=color)
      label(x+4.65,y,ifelse(is.finite(v),sprintf("%.2e",v),"--"),size,ink,FALSE,.5)
    }
    foot("Colors change at 1e-12, 1e-8 and 1e-4. Entries are ratios. Cond. gives the scale condition number. Scale gives a common eigenvalue.",
         "The transformed fit is compared with the transformed original estimate. Mapping the fit back can reveal loss of accuracy in small eigendirections.",
         "Gram compares the inner products of residuals Y/alpha - I using the fitted shape. All matrix discrepancies use relative Frobenius norms.")
  }
  if (!NROW(est) && !NROW(cond)) header(1,"No estimation diagnostics available","No completed estimation or conditioning cases were supplied.")
  invisible(NULL)
}

# ============================================================================
# Calibration, power and comparison plots
# ============================================================================
# Display main_tables() directly. No re-estimation or sampling in this file.
write_main_figures <- function(tabs, out) {
  s <- tabs$main_summary
  stopifnot(is.data.frame(s), nrow(s)>0L)
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  file <- file.path(out,"study.pdf")
  grDevices::pdf(file, width=11, height=7.5, useDingbats=FALSE,
                 title="Hankel-Stein test | Monte Carlo study")
  on.exit(grDevices::dev.off(), add=TRUE)
  par(mar=rep(0,4), xaxs="i", yaxs="i", family="Helvetica")
  ink <- "#182F48"
  muted <- "#4E6474"
  teal <- "#00766C"
  blue <- "#335C9B"
  orange <- "#B74614"
  line <- "#D8E1E8"
  pale <- "#F2F6FA"
  band <- "#D4EBE6"
  page <- 0L
  B <- s$B[1]
  L <- s$L[1]
  incomplete <- any(!s$complete)
  mode <- if (max(s$reps)<=2L) "SMOKE TEST ONLY" else if (max(s$reps)<=40L)
    "PILOT ONLY" else "MAIN STUDY"
  headnote <- sprintf("%s%s    /    B = %d     L = %d", mode,
                      if (incomplete) "    /    INCOMPLETE" else "", B, L)

  label <- function(x,y,txt,size=.79,col=ink,bold=FALSE,adj=0)
    text(x,y,txt,cex=size,col=col,font=if (bold) 2L else 1L,adj=c(adj,.5))
  heading <- function(title,sub) {
    page <<- page+1L
    plot.new()
    plot.window(c(0,100), c(0,100))
    label(4,96,"WISHART    /    HANKEL-STEIN TEST",.76,teal,TRUE)
    label(96,96,sprintf("%s     %02d",headnote,page),.76,
          if (incomplete) orange else muted,TRUE,1)
    label(4,89.8,title,1.61,ink,TRUE)
    label(4,84.6,sub,.88,muted)
    segments(4,81.4,96,81.4,col=line)
  }
  footer <- function(a,b,c) {
    segments(4,11.1,96,11.1,col=line)
    label(4,c(8.3,4.95,1.6),c(a,b,c),.765,muted)
  }
  pct <- function(x,digits=1L,signed=FALSE) {
    x <- round(100*x,digits)
    x[which(x==0)] <- 0
    fmt <- if (signed) "%+.*f" else "%.*f"
    ifelse(is.finite(x), sprintf(fmt,digits,x), "--")
  }
  pages <- function(x) {
    n <- nrow(x)
    if (!n) return(list())
    k <- ceiling(n/16)
    split(x,ceiling(seq_len(n)*k/n))
  }
  frame <- function(z,calibration=FALSE) {
    dy <- min(4.4,56/nrow(z))
    y <- 69.25-(seq_len(nrow(z))-.5)*dy
    shaded <- y[seq_along(y)%%2==1]
    rect(4,shaded-dy/2,96,shaded+dy/2,col=pale,border=NA)
    x <- c(6,9.3,13)
    label(x,72,c("ID","m","n"),.76,muted,TRUE,.5)
    label(x[1],y,z$id,.74,muted,FALSE,.5)
    label(x[2],y,z$m,.77,ink,FALSE,.5)
    label(x[3],y,z$n,.77,ink,TRUE,.5)
    if (calibration) {
      label(21.5,72,"alpha",.76,muted,TRUE,1)
      label(21.5,y,sprintf("%.5g",z$alpha),.77,ink,FALSE,1)
      label(23,72,"Scale",.76,muted,TRUE)
      label(23,y,z$scale,.77)
    } else {
      label(16,72,"Scenario",.76,muted,TRUE)
      name <- ifelse(z$family=="null",paste("null",sprintf("%.5g",z$alpha)),
                     gsub("_"," ",z$scenario,fixed=TRUE))
      label(16,y,name,.76)
      label(30.4,72,"Scale",.76,muted,TRUE)
      label(30.4,y,z$scale,.75)
    }
    y
  }
  # Every interval stays on the page. All panels for a given estimand
  # share one scale over pages. Hollow dots denote incomplete settings.
  forest <- function(y,x,w,est,lo,hi,ok,col,cap,target=0,margin=0,
                     symmetric=FALSE,shape=21L) {
    start <- if (symmetric) -cap else 0
    pos <- function(v) x+w*(v-start)/(cap-start)
    bottom <- min(y)-(69.25-max(y))
    if (margin>0) rect(pos(target-margin),bottom,pos(target+margin),69.25,
                       col=band,border=NA)
    segments(c(x,x+w),bottom,c(x,x+w),69.25,col=line)
    if (target>0 || symmetric)
      segments(pos(target),bottom,pos(target),69.25,col=muted,lty=3L)
    tick <- if (symmetric) c(start,0,cap) else c(start,cap)
    label(pos(tick),72,paste0(pct(tick,0),if (symmetric) "" else "%"),
          .70,muted,FALSE,.5)
    col <- rep_len(col,length(y))
    segments(pos(lo),y,pos(hi),y,lwd=1.45,col=col)
    points(pos(est),y,pch=ifelse(ok,shape,21L),bg=ifelse(ok,col,"white"),
           cex=.84,lwd=1.05,col=col)
  }
  levels <- function(z,alpha) {
    a <- tabs$levels[tabs$levels$nominal==alpha, ,drop=FALSE]
    a[match(z$id,a$id), ,drop=FALSE]
  }
  paired <- function(z,method) {
    a <- tabs$paired[tabs$paired$method==method, ,drop=FALSE]
    a[match(z$id,a$id), ,drop=FALSE]
  }
  null <- s[s$family=="null", ,drop=FALSE]
  alt <- s[s$family %in% c("alternative","local"), ,drop=FALSE]
  alt <- alt[order(alt$family,alt$m,alt$scenario,alt$scale,alt$n), ,drop=FALSE]
  stress <- s[s$family=="stress", ,drop=FALSE]
  stress <- stress[order(stress$scenario,stress$n), ,drop=FALSE]

  # Rank diagnostics. Keep the first two null IDs as fixed anchors. Explicit
  # selection matters because the largest gaps are order statistics.
  d <- null[is.finite(null$grid_D), ,drop=FALSE]
  if (nrow(d)) {
    d <- d[order(d$id), ,drop=FALSE]
    take <- head(unique(c(head(seq_len(nrow(d)),2),order(-d$grid_D))),6)
    d <- d[take, ,drop=FALSE]
    heading("Where do the null p-values depart from uniform ranks?",
            "Vertical distance in percentage points equals the observed share at or below each attainable cutoff minus the cutoff.")
    for (i in seq_len(nrow(d))) {
      z <- d[i,]
      a <- tabs$cdf_grid[tabs$cdf_grid$id==z$id, ,drop=FALSE]
      x <- 8.7 + ((i-1L)%%2L)*47.5
      y <- 65.65 - ((i-1L)%/%2L)*21.75
      width <- 39
      height <- 5.75
      h <- a$dkw_halfwidth[1]
      cap <- ceiling(100*max(.01,z$grid_D,h,na.rm=TRUE)) / 100
      px <- function(u) x+width*u
      py <- function(v) y+height*v/cap
      flag <- isTRUE(z$grid_p_holm<=.05)
      col <- if (flag) orange else teal
      who <- sprintf("ID %d    m = %d    n = %d    alpha = %.5g    %s",
                     z$id,z$m,z$n,z$alpha,z$scale)
      label(x-4.5,y+11.5,who,.775,ink,TRUE)
      label(x+width,y+11.5,sprintf("%d valid%s",z$valid,
            if (z$complete) "" else " / partial"),.73,muted,FALSE,1)
      label(x-4.5,y+8.2,sprintf("Max gap   %s pp at p = %g",
            pct(z$worst_gap,2,TRUE),z$worst_cutoff),.745,col,TRUE)
      label(x+width,y+8.2,paste("Holm bound",if (!is.finite(z$grid_p_holm))
            "--" else if (z$grid_p_holm<.001) "< 0.001" else
            sprintf("%.3f",z$grid_p_holm)),.735,col,FALSE,1)
      rect(x,py(-cap),x+width,py(cap),border=NA,col=pale)
      if (is.finite(h)) rect(x,py(-h),x+width,py(h),border=NA,col=band)
      label(x-.75,py(c(-cap,0,cap)),pct(c(-cap,0,cap),0),.69,muted,FALSE,1)
      ticks <- seq(0,1,.25)
      segments(px(ticks),py(-cap),px(ticks),py(cap),col=line)
      segments(x,y,x+width,y,col=muted,lty=2)
      label(px(ticks),py(-cap)-1.85,c("0",".25",".50",".75","1"),.69,muted,FALSE,.5)
      lines(px(a$cutoff),py(a$gap),col=col,lwd=1.45)
      points(px(z$worst_cutoff),py(z$worst_gap),pch=if (z$complete) 16L else 1L,col=col,cex=.85)
    }
    footer("Panels use different vertical scales. The first two available null IDs are followed by up to four other cases with the largest absolute gaps.",
           "Shading shows the 95% DKW band under independent uniform ranks conditional on the integration grids. Lines join attainable cutoffs.",
           "Orange marks a Holm-adjusted bound at or below 0.05 across planned null cases. An unflagged result cannot establish uniformity.")
  }

  # Calibration at all three levels. The nominal 1% cutoff is unavailable
  # when B=19. The lack of a rejection is mechanical in this case.
  if (nrow(null)) {
    null <- null[order(null$m,null$n,null$alpha,null$scale), ,drop=FALSE]
    alphas <- c(.01,.05,.10)
    caps <- vapply(alphas,function(a) {
      z <- levels(null,a)
      peak <- max(c(2*a,z$ci_high,z$rate),na.rm=TRUE)
      limits <- c(.02,.03,.04,.05,.08,.10,.12,.15,.20,.25,.30,.40,.50,.60,.80,1)
      min(limits[limits>=peak])
    },numeric(1))
    for (z in pages(null)) {
      heading("Null rejection rates",
              "The shaded regions show the prespecified tolerances around nominal size. Dotted lines mark the nominal levels.")
      y <- frame(z,TRUE)
      label(4.5,77,"Wishart model",.875,ink,TRUE)
      label(35,72,"Valid",.76,muted,TRUE,1)
      label(35,y,z$valid,.765,muted,FALSE,1)
      for (j in seq_along(alphas)) {
        a <- levels(z,alphas[j])
        x <- 37.6+(j-1)*20.2
        ok <- a$reference[1]==alphas[j]
        label(x,77,if (ok) sprintf("%g%%    +/-  %g pp",100*alphas[j],
              100*a$margin[1]) else sprintf("%g%%   /   unattainable",100*alphas[j]),.85,ink,TRUE)
        if (!ok) {
          label(x,72,sprintf("Minimum p = %g",1/(B+1)),.76,muted)
          label(x+6,y,"--",.76,muted,FALSE,.5)
          next
        }
        col <- c(equivalent=teal,high=orange,low=blue)[a$status]
        col[is.na(col)] <- muted
        shape <- ifelse(a$status=="high",24L,ifelse(a$status=="low",25L,21L))
        forest(y,x,12.1,a$rate,a$ci_low,a$ci_high,a$complete,col,caps[j],
               target=alphas[j],margin=a$margin[1],shape=shape)
        label(x+18,y,pct(a$rate,2),.76,col,TRUE,1)
      }
      footer("Numbers are percentages of valid datasets rejected. Lines give 95% Monte Carlo envelopes. Tolerances use percentage points (pp).",
             "Teal indicates an interval inside the tolerance. An orange or blue triangle indicates a rate clearly above or below the tolerance.",
             "Gray marks an unresolved case. Hollow dots omit incomplete intervals. A dash means no valid estimate. See the levels table for exact limits.")
    }
  }

  # The stress cases represent broken assumptions and are never pooled
  # with power experiments or counted in calibration tests.
  for (type in c("power","stress")) {
    ispower <- type=="power"
    for (z in pages(if (ispower) alt else stress)) {
      heading(if (ispower) "Power against fixed and local alternatives" else
                "Sensitivity to violations of the assumptions",
              if (ispower) "Each row gives rejection percentages at three nominal levels. The graph shows power at 5% and its 95% Monte Carlo envelope." else
                "Stress cases can violate independence, model or support assumptions. Their rejection rates measure sensitivity to those changes.")
      y <- frame(z)
      label(4.5,77,"Data generation",.875,ink,TRUE)
      label(c(42,48,54),72,c("Valid","1%","10%"),.76,muted,TRUE,1)
      label(42,y,z$valid,.76,muted,FALSE,1)
      label(48,y,pct(levels(z,.01)$rate),.76,muted,FALSE,1)
      label(54,y,pct(levels(z,.10)$rate),.76,muted,FALSE,1)
      label(56.8,77,"Rejection rate at 5%",.875,ink,TRUE)
      forest(y,56.8,20,z$rate,z$ci_low,z$ci_high,z$complete,teal,1,.05)
      label(66.8,72,"50%",.70,muted,FALSE,.5)
      label(82.8,y,pct(z$rate),.80,teal,TRUE,1)
      label(90.5,77,"Matched null",.85,ink,TRUE,.5)
      label(90.5,72,"Size at 5% (%)",.75,muted,TRUE,.5)
      eq <- z$matched_null_status %in% "equivalent"
      label(90.5,y,paste0(pct(z$matched_null_rate,2),ifelse(eq," *","")),
            .78,ifelse(eq,teal,muted),TRUE,.5)
      footer("The matched null shares m, n, baseline alpha and scale. An asterisk means its 95% envelope lies inside 4% to 6% with enough grids.",
             if (ispower) "Large rejection rates can reflect inflated size. Compare the matched null before attributing a difference to power." else
               "The matched null describes the baseline model. Each stress case must be assessed separately. Failed trials are excluded from rates.",
             if (B<99) "The 1% cutoff is unattainable with this bootstrap size. These runs check the workflow only." else
               "The dotted line marks 5%. Hollow dots are partial rates from valid datasets only. A dash means no valid estimate.")
    }
  }
  if (nrow(alt)) {
    methods <- c("direct","laplace","moment")
    rows <- tabs$paired[tabs$paired$id %in% alt$id & tabs$paired$method %in% methods, ,drop=FALSE]
    cap <- min(1,ceiling(10*max(.1,abs(c(rows$ci_high,rows$ci_low,rows$difference)),na.rm=TRUE))/10)
    for (z in pages(alt)) {
      heading("Paired differences in rejection rates at 5%",
              "Each point is the Hankel-Stein rate minus the comparator rate in percentage points. Positive values mean Hankel-Stein rejects more often.")
      y <- frame(z)
      label(4.5,77,"Data generation",.875,ink,TRUE)
      for (j in seq_along(methods)) {
        a <- paired(z,methods[j])
        x <- 37.8+(j-1)*20
        label(x,77,c("Direct Hankel","Laplace","Covariance")[j],.865,ink,TRUE)
        col <- ifelse(a$both_sizes_equivalent %in% TRUE,teal,muted)
        forest(y,x,11.6,a$difference,a$ci_low,a$ci_high,a$complete,col,cap,symmetric=TRUE)
        label(x+18.2,y,pct(a$difference,1,TRUE),.76,col,TRUE,1)
      }
      footer("Each comparison uses the same datasets and bootstrap samples. The intervals are pointwise 95% Monte Carlo envelopes.",
             "Teal means both procedures meet the 5% size tolerance at the matched null. Gray differences may reflect unequal size.",
             "These exploratory contrasts have no multiplicity adjustment. Hollow dots show incomplete comparisons. A dash means no valid pair.")
    }
  }

  # A concise diagnostic of decision reversals using prefixes. Selecting
  # the largest rates is descriptive and does not estimate typical risk.
  z <- s[s$family!="stress" & s$valid>0, ,drop=FALSE]
  if (nrow(z)) {
    a <- paired(z,"halfB")
    b <- paired(z,"halfL")
    ii <- head(order(-pmax(a$flip_rate,b$flip_rate),z$id),16L)
    z <- z[ii, ,drop=FALSE]
    a <- a[ii, ,drop=FALSE]
    b <- b[ii, ,drop=FALSE]
    cap <- min(1,ceiling(10*max(.1,a$flip_rate,b$flip_rate,na.rm=TRUE))/10)
    heading("How often does a smaller budget change the decision?",
            "Up to 16 cases with the highest observed disagreement at 5% under either reduction. Stress cases are excluded.")
    y <- frame(z)
    label(4.5,77,"Data generation",.875,ink,TRUE)
    label(42,72,"Valid",.76,muted,TRUE,1)
    label(42,y,z$valid,.75,muted,FALSE,1)
    for (j in 1:2) {
      v <- if (j==1) a$flip_rate else b$flip_rate
      x <- 45+(j-1)*19
      label(x,77,if (j==1) sprintf("B = %d vs %d",B,a$B_other[1]) else
              sprintf("L = %d vs %d",L,b$L_other[1]),.84,ink,TRUE)
      col <- if (j==1) blue else teal
      forest(y,x,11,v,rep(0,nrow(z)),v,z$complete,col,cap)
      label(x+16.8,y,pct(v,2),.76,col,TRUE,1)
    }
    label(89.7,77,"Tail uncertainty",.82,ink,TRUE,.5)
    label(89.7,72,"Spans 5% (%)",.75,muted,TRUE,.5)
    label(89.7,y,pct(z$tail_spans_05,2),.76,ink,FALSE,.5)
    footer("Segments show the percentage of decisions reversed using fewer resamples (B) or integration nodes (L). The smaller run uses a prefix.",
           "The last column gives the percentage of full runs whose exact 95% bootstrap exceedance interval includes 5%.",
           if (a$reference_other[1]!=.05)
             sprintf("With fewer resamples, the attainable cutoff is %g%%. The B comparison also reflects this change in resolution.",100*a$reference_other[1]) else
             "The two runs share random draws. Independent reruns can disagree more often. Hollow dots indicate incomplete cases.")
  }
  invisible(file)
}

# ============================================================================
# LaTeX tables
# ============================================================================
# A LaTeX fragment for inclusion in the body of a manuscript. The rows are
# preselected from the study design, independently of any observed results.
write_latex_tables <- function(tabs, out, profile) {
  profile <- match.arg(profile, c("smoke", "pilot", "production"))
  banner <- switch(profile, smoke = "SMOKE TEST. Technical output only. ",
                   pilot = "PILOT. Preliminary output only. ", production = "")
  fragment <- c("% Include with \\input{analysis_tables.tex} after \\begin{document}.",
                "% No LaTeX packages required.")
  # Only known labels or formatted numbers enter the fragment. Never pass a
  # raw error message, file path or arbitrary scenario string to LaTeX.
  fmt <- function(v, digits = 1L) {
    s <- sprintf("%.*f", digits, v)
    s[!is.finite(v)] <- "--"
    sub("^-0([.]0+)?$", "0\\1", s)
  }
  pct <- function(x) fmt(100*x)
  interval <- function(x) ifelse(is.finite(x$ci_low) & is.finite(x$ci_high),
    paste0("$[", pct(x$ci_low), ",", pct(x$ci_high), "]$"), "--")
  counts <- function(k, n) paste0(fmt(k, 0L), "/", fmt(n, 0L))
  select <- function(x, fields) {
    if (is.data.frame(x) && all(fields %in% names(x))) x else data.frame()
  }
  add <- function(title, header, align, rows, note, complete) {
    warning <- if (!isTRUE(complete) || isTRUE(attr(tabs, "incomplete")))
      "INCOMPLETE. Rates and errors use valid draws only. " else ""
    caption <- paste0("\\caption{", banner, warning, title, "}")
    if (is.null(rows) || !nrow(rows)) {
      body <- "\\textit{No rows available for this panel.}"
    } else {
      stopifnot(ncol(rows) == length(header), nchar(align) == length(header))
      lines <- apply(rbind(header, unname(rows)), 1L, paste, collapse = " & ")
      lines <- paste0(lines, " \\\\")
      body <- c(paste0("\\begin{tabular}{@{}", align, "@{}}"), "\\hline",
                lines[1L], "\\hline", lines[-1L], "\\hline", "\\end{tabular}",
                "\\par\\smallskip", paste0("\\parbox{.98\\linewidth}{\\footnotesize ", note, "}"))
    }
    fragment <<- c(fragment, "", "\\begin{table}[htbp]", "\\centering\\small",
                   "\\setlength{\\tabcolsep}{3pt}", caption, body, "\\end{table}")
  }
  band <- paste0("Pointwise 95\\% intervals combine conditional bounds with ",
                 "approximate uncertainty across integration grids.")
  main <- select(tabs$main_summary, c("id", "scenario", "m", "n", "alpha", "scale",
             "complete", "rate", "ci_low", "ci_high", "valid", "reps", "status"))
  a <- main[which(main$id %in% 1:7 & main$scenario == "null"), , drop = FALSE]
  rows <- NULL
  if (nrow(a)) {
    a <- a[order(a$id), ]
    labels <- c(equivalent = "inside", low = "low", high = "high",
                inconclusive = "unclear", incomplete = "partial", no_data = "--")
    rows <- cbind(a$m, a$n, fmt(a$alpha, 2L), ifelse(a$scale == "I", "$I$", "corr."),
                  counts(a$valid, a$reps), pct(a$rate), interval(a),
                  labels[as.character(a$status)])
  }
  add("Hankel--Stein null rejection at the 5\\% level.",
      c("$m$", "$n$", "$\\alpha$", "$\\Sigma$", "Valid/plan", "Size (\\%)", "95\\% interval", "Band"),
      "rrrcrrrl", rows, paste(band,
        "Inside, low and high refer to the full interval relative to the 4--6\\% size band.",
        "Unclear includes insufficient precision. Correlated scale has entries $0.85^{|i-j|}$."),
      nrow(a) == 7L && all(a$complete))

  focus <- c(mixture = "Mixture", directional = "Directional",
             lognormal = "Lognormal", local_scale = "Local scale")
  ns <- if (profile == "smoke") 50L else c(25L, 50L, 100L, 250L)
  focus_rows <- function(x) which(x$scenario %in% names(focus) & x$m == 3L &
                                  x$alpha == 5 & x$scale == "I" & x$n %in% ns)
  b <- main[focus_rows(main), , drop = FALSE]
  rows <- NULL
  if (nrow(b) && all(c("matched_null_rate", "matched_null_status") %in% names(b))) {
    b <- b[order(match(b$scenario, names(focus)), b$n), ]
    rows <- cbind(focus[as.character(b$scenario)], b$n, counts(b$valid, b$reps),
                  pct(b$rate), interval(b), pct(b$matched_null_rate))
  }
  add("Hankel--Stein power at the 5\\% level for selected alternatives.",
      c("Alternative", "$n$", "Valid/plan", "Power (\\%)", "95\\% interval", "Size (\\%)"),
      "lrrrrr", rows, paste("The matched null uses $m=3$, $\\alpha=5$ and $\\Sigma=I$ at the same $n$.",
        "Power is unadjusted for size. The local alternative changes with $n$.", band),
      !is.null(rows) && nrow(b) == length(focus)*length(ns) && all(b$complete) &&
      all(!is.na(b$matched_null_status) & !b$matched_null_status %in% c("incomplete", "no_data")))

  e <- select(tabs$estimation, c("m", "n", "alpha", "successes", "reps", "alpha_bias_pct",
            "alpha_rmse_pct", "sigma_rmse_pct", "omega_rmse_pct", "lower_hit_pct", "upper_hit_pct"))
  rows <- NULL
  if (nrow(e)) {
    e <- e[order(e$m, e$alpha, e$n), ]
    rows <- cbind(e$m, e$n, fmt(e$alpha, 2L), counts(e$successes, e$reps),
                  fmt(e$alpha_bias_pct), fmt(e$alpha_rmse_pct), fmt(e$sigma_rmse_pct),
                  fmt(e$omega_rmse_pct), fmt(e$lower_hit_pct + e$upper_hit_pct))
  }
  add("Wishart parameter estimation under identity scale.",
      c("$m$", "$n$", "$\\alpha$", "Valid/plan", "Bias", "$R_{\\alpha}$", "$R_{\\Sigma}$", "$R_{\\Omega}$", "Bound"),
      "rrrrrrrrr", rows, paste("Bias is the relative bias of the shape estimate.",
        "The next three columns give relative root mean squared errors for shape, scale and",
        "precision $\\Omega=\\Sigma^{-1}/2$, using the Frobenius norm for matrices.",
        "Bound is the frequency of either shape constraint binding. All five measures are percentages."),
      nrow(e) == 15L && all(e$successes == e$reps & e$reps > 0L))

  methods <- c(direct = "Hankel", laplace = "Laplace", moment = "Moment")
  p <- select(tabs$paired, c("scenario", "m", "n", "alpha", "scale", "method", "complete",
             "rate_main", "rate_other", "difference", "ci_low", "ci_high", "flip_rate",
             "both_sizes_equivalent", "null_status_main", "null_status_other"))
  p <- p[intersect(focus_rows(p), which(p$n == 50L & p$method %in% names(methods))), , drop = FALSE]
  rows <- NULL
  if (nrow(p)) {
    p <- p[order(match(p$scenario, names(focus)), match(p$method, names(methods))), ]
    rows <- cbind(focus[as.character(p$scenario)], methods[as.character(p$method)],
                  pct(p$rate_main), pct(p$rate_other), pct(p$difference), interval(p),
                  pct(p$flip_rate), ifelse(p$both_sizes_equivalent %in% TRUE, "yes", "--"))
  }
  add("Paired rejection comparisons at the 5\\% level.",
      c("Alternative", "Method", "HS", "Other", "$\\Delta$", "95\\% interval", "Flip", "Size"),
      "llrrrrrc", rows, paste("At $m=3$, $n=50$, $\\alpha=5$ and $\\Sigma=I$,",
        "each method uses the same samples and bootstrap draws.",
        "HS denotes Hankel--Stein. Hankel is the direct transform.",
        "Rates and decision disagreements (Flip) are percentages.",
        "$\\Delta$ is HS minus the comparator in percentage points, with a pointwise 95\\% interval.",
        "Yes means both matched null intervals are within 4--6\\%. Otherwise interpret differences cautiously."),
      nrow(p) == length(focus)*length(methods) && all(p$complete) &&
      all(c(p$null_status_main, p$null_status_other) %in% c("equivalent", "low", "high", "inconclusive")))

  path <- file.path(out, "analysis_tables.tex")
  writeLines(fragment, path)
  invisible(path)
}

# ============================================================================
# Two-page coauthor report
# ============================================================================
# The PDF and text share every substantive sentence and every numerical cell.
hs_summary <- function(t,p,out) {
  cfg <- p$cfg
  x <- t$main_summary
  s <- t$null_guide
  u <- t$power_guide
  f <- t$fit_summary
  e <- t$estimation
  a <- t$audit
  raw <- t$sensitivity_summary
  miss <- sum(a$state!="ok")
  invalid <- sum(x$failed)
  live <- p$profile=="production"
  fmt <- function(x,d=1L) ifelse(is.finite(x),sprintf("%.*f",d,x),"--")
  pct <- function(x,d=1L) ifelse(is.finite(x),paste0(fmt(100*x,d),"%"),"--")
  sci <- function(x) ifelse(is.finite(x),sprintf("%.2g",x),"--")
  num <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
  mx <- function(v) if(any(is.finite(v))) max(v[is.finite(v)]) else NA_real_
  med <- function(v) if(any(is.finite(v))) median(v[is.finite(v)]) else NA_real_
  interval <- function(d) ifelse(is.finite(d$ci_low),paste0("[",fmt(d$ci_low*100,2),
        ", ",fmt(d$ci_high*100,2),"]"),"--")
  brief <- function(d) sprintf("m=%d, n=%d, alpha=%s, scale %s",d$m,d$n,
                                 format(signif(d$alpha,4),trim=TRUE),d$scale)
  count <- function(y) sum(y,na.rm=TRUE)
  words <- function(...) paste(Filter(nzchar,c(...)),collapse=" ")
  ok <- s$status=="equivalent"
  bad <- s$status %in% c("low","high")
  flagged <- count(s$rank_flag)
  ready <- s$regime %in% c("interior","moderate","matrix","large")
  edge <- grepl("^boundary|^guard",s$regime)
  orbital_fail <- sum(nzchar(t$orbital_trials$error))+sum(nzchar(t$orbital_reference$error))
  extra <- sum(raw$failures)+sum(e$failures)+sum(t$conditioning$failures)+orbital_fail
  primary <- s[s$id==2,]
  headline <- if (miss) "Incomplete study" else if (!live) "Technical run only" else
       if (any(bad & ready)) "Size distortion in regular cases" else
       if (any(bad)) "Size distortion in selected cases" else
       if (any(!ok)) "Size remains unresolved in some cases" else
       "All tested 5% intervals lie within the margin"
  advice <- if (miss) sprintf("Withhold conclusions. %d of %s batches are missing or damaged. Resume the same run and regenerate the report.",miss,num(nrow(a))) else if (!live)
      "Use this run to check execution and output. Its replication counts cannot support a judgment about calibration, power or stability."
    else if (any(bad))
      "Avoid a blanket recommendation. Inspect the affected settings in null_guide.csv before choosing a sample size and shape range."
    else if (any(!ok)) "Restrict any size claim to settings whose entire uncertainty interval meets the stated margin. Other settings remain unresolved."
    else "The pointwise 5% checks support use at the sampled settings. The conclusion is limited to the chosen weight, integration rule and bootstrap count."
  if(live && !miss && any(bad & ready)) advice <- words(advice,sprintf("Review regular IDs %s.",paste(head(s$id[bad & ready],5),collapse=", ")))
  if (flagged && live && !miss) advice <- words(advice,"The rank data rule out a general claim of uniform p-values.")
  qualify <- if (invalid || extra) sprintf("Review %s invalid primary trials and %s failed auxiliary evaluations. Rates use valid trials. See audit.csv and the failure tables.",num(invalid),num(extra)) else ""
  general <- sprintf("%s of %s valid primary trials across %d settings. Each uses B=%d bootstrap refits and L=%d nodes. %d independent grids per setting.",
                  num(sum(x$valid)),num(sum(x$reps)),nrow(x),cfg$B,cfg$L,cfg$ngrids)
  size <- sprintf("At 5%%, %d/%d null settings met the 4-6%% margin. The remaining counts were %d liberal, %d conservative and %d unresolved. By group, %d/%d regular matrix, %d/%d boundary or safeguard and %d/%d scalar settings met the margin.",
      sum(ok),nrow(s),count(s$status=="high"),count(s$status=="low"),sum(!ok & !bad),
      sum(ok & ready),sum(ready),sum(ok & edge),sum(edge),sum(ok & s$m==1),sum(s$m==1))
  size2 <- sprintf("All three margins held in %d/%d settings. The 1%% and 10%% bands are 0.5-1.5%% and 8.5-11.5%%. Intervals are pointwise and include variation across grids.",
                   sum(s$all_three_within),nrow(s))
  if (!live) {
    size <- "With this few samples, a correct 5% test can easily miss the 4-6% interval criterion. Production uses hardware timings to set the number of datasets per null setting."
    size2 <- "Use the pilot rates to identify questions for the production run. The table shows pointwise uncertainty, including variation across integration grids."
  }
  if (any(bad) && live) {
    z <- s[bad,]
    w <- z[which.max(abs(z$rate-.05)),]
    size2 <- words(size2,sprintf("Largest clear miss at 5%% was %s for ID %d (%s).",pct(w$rate,2),w$id,brief(w)))
  }
  ranked <- s[is.finite(s$grid_p_holm),]
  rank <- if(nrow(ranked)) {
    w <- ranked[which.max(ranked$grid_D),]
    sprintf("The full discrete p-value screen flagged %d/%d complete null settings after Holm adjustment. Largest absolute CDF gap was %.2f percentage points at p=%s for ID %d (%s).",
      flagged,nrow(ranked),100*w$grid_D,fmt(w$worst_cutoff,4),w$id,brief(w))
  } else "No complete p-value grid was available."
  medp <- t$cdf_grid
  medp <- medp[medp$id==1 & medp$cutoff==.5,,drop=FALSE]
  if (NROW(medp) && is.finite(medp$empirical)) rank <- words(rank,
       sprintf("At m=3, n=10 and alpha=5, %s of valid p-values were at most 0.5.",pct(medp$empirical)))
  anchor <- s[match(intersect(c(1:5,6),s$id),s$id),]
  at <- f[match(anchor$id,f$id),]
  tab <- data.frame(ID=anchor$id,m=anchor$m,n=anchor$n,alpha=fmt(anchor$alpha,2),
      Scale=anchor$scale,Size=pct(anchor$rate,2),"95% interval"=interval(anchor),
      "Shape RMSE"=pct(at$alpha_rmse_pct/100),"Scale RMSE"=pct(at$sigma_rmse_pct/100),
      "Clipped"=pct(at$clipped_pct/100),check.names=FALSE)
  a1 <- f[f$id==1,]; a2 <- f[f$id==2,]
  tr <- t$fit_trends
  tr <- tr[tr$status=="descriptive" & tr$m>1,]
  estimate <- sprintf("At m=3 and alpha=5, increasing n from 10 to 50 changed relative shape bias from %s to %s and precision RMSE from %s to %s.",
             pct(a1$alpha_bias_pct/100),pct(a2$alpha_bias_pct/100),
             pct(a1$omega_rmse_pct/100),pct(a2$omega_rmse_pct/100))
  if(nrow(tr)) estimate <- words(estimate,sprintf("RMSE was lower at the largest n in %d/%d complete matrix parameter sequences with three or more sizes.",
                 count(tr$rmse_last_pct<tr$rmse_first_pct),nrow(tr)))
  if (live && nrow(tr)) {
    b <- tr[tr$parameter=="alpha",]
    c1 <- tr[tr$parameter=="sigma",]
    estimate <- words(estimate,sprintf("Median log-log slopes were %s for shape and %s for scale, versus -0.5 for root-n behavior.",fmt(med(b$log_slope),2),fmt(med(c1$log_slope),2)))
  }
  if(any(is.finite(s$lower_rate))) {
    w <- s[which.max(s$lower_rate),]
    estimate <- words(estimate,sprintf("Lower clipping peaked at %s (ID %d).",pct(w$lower_rate),w$id))
  }
  cov <- if (NROW(e)) {
    v <- e[e$m==3 & e$n==50 & e$alpha==5,]
    if(nrow(v)) sprintf("Independent 95%% log-Wald coverage at m=3, n=50 and alpha=5 was %s for shape, %s for scale[1,1] and %s for precision[1,1].",
      pct(v$alpha_cover95_pct/100),pct(v$sigma11_cover95_pct/100),pct(v$omega11_cover95_pct/100)) else ""
  } else ""
  power <- function(family,label) {
    all <- u[u$family==family,]
    q <- all[all$qualified,]
    if (!nrow(q)) return(sprintf("No complete %s setting had a matched null within the 5%% margin.",label))
    w <- q[which.min(q$rate),]; h <- q[which.max(q$rate),]
    sprintf("Among %d/%d %s settings with a matched size check, power ranged from %s (%s, m=%d, n=%d) to %s (%s, m=%d, n=%d).",
        nrow(q),nrow(all),label,pct(w$rate),w$scenario,w$m,w$n,pct(h$rate),h$scenario,h$m,h$n)
  }
  pow <- if(!live) "The production report compares power only where the corresponding null size check supports the comparison. This technical run has too few null replicates." else words(power("alternative","fixed"),power("local","local"))
  pair <- t$paired
  compare <- vapply(c("direct","laplace","moment"),function(k) {
    q <- pair[pair$family=="alternative" & pair$complete & pair$both_sizes_equivalent & pair$method==k,]
    sprintf("%s %d/%d/%d",k,count(q$ci_low>0),count(q$ci_high<0),
                       count(q$ci_low<=0 & q$ci_high>=0))
  },character(1))
  comp <- if (!any(pair$family=="alternative" & pair$complete & pair$both_sizes_equivalent,na.rm=TRUE))
    "Comparable size has not been established for any paired fixed-alternative contrast. Avoid ranking methods on raw rejection rates." else sprintf("For fixed alternatives where both methods met the size margin, counts favoring Hankel-Stein / favoring comparator / unresolved were %s. These are exploratory pointwise contrasts.",paste(compare,collapse=", "))
  if (!live) comp <- "The study also estimates power at a common empirically calibrated size and compares the full statistic with direct Hankel, Laplace and moment tests."
  adj <- t$adjusted_power
  if (live && NROW(adj)) {
    adj <- adj[adj$status=="exploratory" & adj$method=="HS" & adj$family=="alternative",]
    if(nrow(adj)) comp <- words(comp,sprintf("After empirical size adjustment, median absolute change in Hankel-Stein power was %s percentage points.",fmt(100*med(abs(adj$adjusted_minus_nominal)))))
  }
  flip <- function(label) {
    z <- raw[raw$change==label & raw$paired==raw$planned,]
    pct(med(z$flip_rate_05))
  }
  alt_B <- switch(p$profile,production=1999L,pilot=199L,smoke=19L)
  alt_L <- switch(p$profile,production=512L,pilot=192L,smoke=16L)
  change <- sprintf("Median 5%% decision changes across fully paired sensitivity settings were %s at B=%d, %s at L=%d, %s with a new grid and %s using the fitted scale. For ID 2 the bootstrap tail interval straddled 5%% in %s of valid trials.",
       flip(paste0("B",alt_B)),alt_B,flip(paste0("L",alt_L)),alt_L,
       flip("other_grid"),flip("fitted_scale"),pct(primary$tail_spans_05))
  if (live) {
    oo <- raw[raw$change=="oracle" & raw$paired==raw$planned,]
    if(nrow(oo)) change <- words(change,sprintf("Across %d null settings, median full-CDF gaps were %s with the fitted bootstrap and %s with the true parameters.",nrow(oo),pct(med(raw$grid_D[raw$change=="main" & raw$id %in% oo$id])),pct(med(oo$grid_D))))
  }
  tune <- t$sensitivity_selection
  tuning <- if (is.na(tune$candidate)) "No alternative weight was nominated for held-out assessment." else
       sprintf("Weight %s achieved a held-out average power difference of %s percentage points. Its size assessment was %s.",
           tune$candidate,fmt(100*tune$validation_gain),tolower(gsub("_"," ",tune$status)))
  tuning <- words(tuning,"The primary weight stays fixed. Weight selection is exploratory.")
  cor <- t$conditioning
  num1 <- sprintf("All %d preflight checks passed on each enabled backend. The largest constrained score error was %s. The series cancellation indicator peaked at %s (guard 1e-6).",
       nrow(p$checks)/length(unique(p$checks$backend)),sci(mx(f$profile_kkt_max)),sci(mx(x$max_roundoff)))
  if (NROW(t$numerics)) num1 <- words(num1,sprintf("The numerical guard triggered a second calculation in %s completed primary trials.",num(sum(t$numerics$trials_retried))))
  if (NROW(cor)) num1 <- words(num1,sprintf("At condition number 10^12, the largest relative precision discrepancy was %s. There were %s failures in all conditioning checks.",
         sci(mx(cor$omega_rel_max[cor$condition_number==1e12])),num(sum(cor$failures))))
  if (NROW(t$quadrature)) num1 <- words(num1,sprintf("Co-rotation changed the statistic by at most %s.",sci(mx(t$quadrature$rotation_paired_nodes))))
  moments <- if (NROW(t$moments)) sprintf("The score, transform and covariance checks flagged %d/%d discrepancies by Holm-adjusted normal approximation.",
           count(t$moments$p_holm_normal_approx<=.05),nrow(t$moments)) else "Moment checks are unavailable."
  lim <- t$limit_summary
  limtxt <- if (NROW(lim)) {
    q <- lim[lim$n==max(lim$n),]
    words(sprintf("On separate fixed grids at n=%d, the following diagnostics use asymptotic critical values.",max(lim$n)),
       vapply(sort(unique(q$m)),function(j){
          y <- q[q$m==j,]
          val <- function(k) pct(y$estimate[y$scenario==k])
          sprintf("For m=%d, size was %s, local power %s (Gaussian target %s) and 95%% distance coverage %s.",
                   j,val("null"),val("local"),pct(y$target[y$scenario=="local"]),val("fixed"))
       },character(1)))
  } else "Finite-grid limits are unavailable."
  if (!live && NROW(lim)) limtxt <- "The technical run checks that projected covariance matrices, Gaussian critical values, local power targets and distance intervals can be computed. Production compares them with 2,000 samples per case at n=30, 100 and 500."
  o <- t$orbital_summary
  orbit <- if(NROW(o)) {
    z <- o[o$nominal==.05 & o$scenario=="directional",]
    value <- function(k) pct(z$rate[z$method==k])
    sprintf("In the separate m=2 oracle-bank benchmark, directional rejection was %s for the full fitted Stein statistic and %s after orthogonal averaging. The known-shape Hankel comparator gave %s. Oracle calibration uses the true null. %d evaluations failed, and %d angular checks were flagged.",
         value("SH_fitted"),value("SO_fitted"),value("HR_known"),orbital_fail,count(!t$orbital_quadrature$pass))
  } else "The oracle benchmark is unavailable."
  if (!live && NROW(o)) orbit <- "The separate two-dimensional comparison uses a null reference sample generated with the true parameters. It contrasts the full statistic with orthogonally averaged and known-shape procedures. The technical sample is too small to rank them."
  stress <- u[u$family=="stress" & u$scenario=="ar_dependence" & is.finite(u$rate),]
  stxt <- if (nrow(stress)) sprintf("With dependent Wishart observations, rejection reached %s. Stress results lie outside the independent null calibration.",pct(max(stress$rate))) else "Stress results are separate from i.i.d. calibration."
  misc <- sprintf("Verified %s/%s batches. Recorded %s worker-hours on %d compute host%s. %d batches issued warnings. Check null_guide.csv, power_guide.csv and fit_summary.csv for setting-specific results. All claims concern the finite-node implementation.",
      num(sum(a$state=="ok")),num(nrow(a)),fmt(sum(a$seconds,na.rm=TRUE)/3600,2),
      length(unique(a$host[nzchar(a$host)])),if(length(unique(a$host[nzchar(a$host)]))==1L) "" else "s",count(nzchar(a$warnings)))
  pages <- list(
     list(title=headline,subtitle=general,sections=list(
        list("Recommendation",words(advice,qualify)),
        list("False positives and p-values",words(size,size2),rank),
        list("Selected settings",tab,"Size and its interval are percentages. Shape and Scale RMSE are relative errors. Clipped is the share of fits at either bound."),
        list("Estimation stability",words(estimate,cov)),
        list("Power at the 5% level",pow,comp))),
     list(title="Robustness and limits",subtitle="Interpret these diagnostics alongside the calibration results on page 1.",sections=list(
        list("How often does a decision change?",change,tuning),
        list("Numerical accuracy",num1,moments),
        list("Gaussian approximation and distance intervals",limtxt),
        list("What does the full transform add?",orbit),
        list("Scope and reproducibility",stxt,misc))))
  status <- paste(c(toupper(p$profile),if(miss) "INCOMPLETE" else if(!live) "EXECUTION CHECK" else
                            if(invalid || extra) "REVIEW FAILURES" else "COMPLETED"),collapse="   /   ")
  hs_render(pages,status,p$run,out,miss || !live || invalid>0 || extra>0 || any(bad))
}

hs_render <- function(pages,status,run,out,review) {
  lines <- c("HANKEL-STEIN   /   WISHART GOODNESS OF FIT",status,paste("Run",run))
  for (p in pages) {
    lines <- c(lines,"",toupper(p$title),strwrap(p$subtitle,96))
    for (group in p$sections) {
      lines <- c(lines,"",group[[1]])
      for (v in group[-1]) lines <- c(lines,if(is.data.frame(v))
           capture.output(print(v,row.names=FALSE,right=TRUE,max=1000L)) else strwrap(v,96))
    }
  }
  writeLines(lines,file.path(out,"SUMMARY.txt"))
  grDevices::pdf(file.path(out,"SUMMARY.pdf"),width=8.5,height=11,pointsize=10,
                 title="Hankel-Stein test / Coauthor report",useDingbats=FALSE)
  on.exit(grDevices::dev.off())
  ink <- "#173047"; accent <- "#00766C"; grey <- "#40596B"; pale <- "#EFF5F6"
  warn <- if(review) "#A53F15" else accent
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="Helvetica")
  label <- function(x,y,z,pt=10,col=ink,bold=FALSE,adj=0)
    text(x,y,z,cex=pt/10,font=if(bold)2 else 1,col=col,adj=c(adj,.5))
  wrap <- function(z,pt) {
    if(!nzchar(z)) return(character())
    w <- strsplit(z," ",fixed=TRUE)[[1]]
    v <- character()
    cur <- w[1]
    for (word in w[-1L]) {
      x <- paste(cur,word)
      if (strwidth(x,cex=pt/10)>535) {v <- c(v,cur); cur <- word} else cur <- x
    }
    c(v,cur)
  }
  for (i in seq_along(pages)) {
    p <- pages[[i]]
    plot.new(); plot.window(c(0,612),c(0,792))
    rect(0,784,612,792,col=accent,border=NA)
    label(38,758,"HANKEL-STEIN    /    WISHART GOODNESS OF FIT",9,accent,TRUE)
    label(574,758,status,9,warn,TRUE,1)
    title_size <- min(21,530/strwidth(p$title,font=2)*10)
    label(38,728,p$title,title_size,ink,TRUE)
    body <- function(pt,draw=FALSE,space=0) {
      y <- 704
      sub <- wrap(p$subtitle,10)
      if(draw) label(38,y-13*(seq_along(sub)-1L),sub,10,grey)
      y <- y-length(sub)*13-3
      for (g in p$sections) {
        y <- y-space
        if(draw) {
          segments(38,y,574,y,col="#C6DADD")
          label(38,y-15,g[[1]],12.5,accent,TRUE)
        }
        y <- y-31
        for(z in g[-1]) {
          if(is.data.frame(z)) {
            at <- c(50,76,104,145,188,233,311,391,462,541)
            if(draw) label(at,y,names(z),9,grey,TRUE,.5)
            y <- y-15
            for(j in seq_len(nrow(z))) {
              if(draw) {
                if(j%%2L==1L) rect(38,y-7.5,574,y+7.5,border=NA,col=pale)
                label(at,y,as.character(unlist(z[j,])),9.4,ink,FALSE,.5)
              }
              y <- y-15
            }
            y <- y-1
          } else {
            sz <- if(g[[1]]=="Selected settings") pt-.8 else pt
            v <- wrap(z,sz)
            if(length(v) && draw) label(38,y-(seq_along(v)-1)*sz*1.27,v,sz,
                                     if(sz<pt) grey else ink)
            if(length(v)) y <- y-length(v)*sz*1.27-4
          }
        }
        y <- y-2
      }
      y
    }
    for(pt in seq(10.7,7.3,by=-.1)) if (body(pt)>=37) break
    extra <- min(22,max(0,(body(pt)-37)/length(p$sections)))
    if(body(pt,TRUE,extra)<32) stop("Summary layout overflow")
    segments(38,33,574,33,col="#C6DADD")
    label(38,19,paste("RUN   /",run),8,grey)
    label(574,19,sprintf("COAUTHOR REPORT     %02d / %02d",i,length(pages)),8,grey,TRUE,1)
  }
}

# ============================================================================
# Verification, aggregation and reproducible replay
# ============================================================================
# A report is built from verified batches. Large vectors stay in per-batch
# archives. Read aggregate RDS files directly for further analysis.
hs_bind <- function(parts) {
  if (!length(parts)) return(NULL)
  nm <- names(parts[[1]])
  if(!all(vapply(parts,function(x) is.data.frame(x) && identical(names(x),nm),logical(1L))))
    stop("Mismatched columns in a result table")
  as.data.frame(setNames(lapply(nm,function(k)
            unlist(lapply(parts,"[[",k),recursive=FALSE,use.names=FALSE)),nm),
            check.names=FALSE,stringsAsFactors=FALSE)
}
hs_collect <- function(out,p) {
  j <- p$jobs
  n <- nrow(j)
  audit <- j
  state <- host <- job <- warns <- character(n)
  seconds <- bytes <- rep(NA_real_,n)
  blocks <- split(seq_len(n),ceiling(seq_len(n)/500))
  joined <- vector("list",length(blocks))
  bind <- function(xx) {
    keys <- unique(unlist(lapply(xx,names),use.names=FALSE))
    setNames(lapply(keys,function(k)hs_bind(Filter(Negate(is.null),lapply(xx,"[[",k)))),keys)
  }
  for (k in seq_along(blocks)) {
    ii <- blocks[[k]]
    batch <- vector("list",length(ii))
    for (u in seq_along(ii)) {
      i <- ii[u]
      x <- hs_part(out,j[i,],p$key)
      if (is.character(x)) {state[i] <- x; next}
      state[i] <- "ok"
      seconds[i] <- x$seconds
      bytes[i] <- x$bytes
      host[i] <- x$host
      job[i] <- x$job
      warns[i] <- paste(x$warnings,collapse=" | ")
      batch[[u]] <- x$tables
    }
    joined[[k]] <- bind(batch)
    if (k%%10L==0L) message(sprintf("Verified %d of %d task records",max(ii),n))
  }
  result <- bind(joined)
  result$audit <- data.frame(audit,state,host,job,seconds,bytes,warnings=warns)
  result
}
hs_summary_tables <- function(tabs,p) {
  x <- tabs$main_summary
  # Case counts by regime. Never pool null and alternative trials.
  nulls <- tabs$levels[tabs$levels$family=="null",]
  at <- split(nulls,list(nulls$nominal,nulls$regime),drop=TRUE)
  reg <- hs_bind(lapply(at,function(y) {
    q <- y[y$complete,,drop=FALSE]
    data.frame(regime=y$regime[1],nominal=y$nominal[1],margin=y$margin[1],
         settings=nrow(y),complete=nrow(q),within=sum(q$status=="equivalent"),
         below=sum(q$status=="low"),above=sum(q$status=="high"),
         inconclusive=sum(q$status=="inconclusive"),incomplete=nrow(y)-nrow(q),
         minimum=if(nrow(q)) min(q$rate) else NA_real_,
         maximum=if(nrow(q)) max(q$rate) else NA_real_)
  }))
  guide <- x[x$family=="null",c("id","m","n","alpha","scale","regime","valid","reps",
         "rate","ci_low","ci_high","rate_min","rate_max","status","grid_D","grid_p_holm","worst_cutoff","worst_gap",
         "lower_rate","upper_rate","tail_spans_05")]
  guide$status_01 <- nulls$status[nulls$nominal==.01][match(guide$id,nulls$id[nulls$nominal==.01])]
  guide$status_10 <- nulls$status[nulls$nominal==.10][match(guide$id,nulls$id[nulls$nominal==.10])]
  guide$rank_flag <- guide$grid_p_holm<=.05
  guide$size_action <- ifelse(guide$status=="equivalent","within 5% margin",
            ifelse(guide$status=="low","conservative",ifelse(guide$status=="high","liberal","unresolved")))
  guide$all_three_within <- guide$status=="equivalent" & guide$status_01=="equivalent" &
                            guide$status_10=="equivalent"
  guide <- merge(guide,tabs$fit_summary[c("id","alpha_bias_pct","alpha_rmse_pct","sigma_rmse_pct",
                                       "omega_rmse_pct")],by="id",sort=FALSE)
  pw <- x[x$family!="null",c("id","family","scenario","m","n","alpha","scale",
            "null_id","valid","reps","rate","ci_low","ci_high","rate_min","rate_max",
            "matched_null_rate","matched_null_status","complete")]
  pw$qualified <- pw$complete & pw$family!="stress" & pw$matched_null_status=="equivalent"
  pw$target_shape <- p$targets$pseudo_alpha[match(pw$id,p$targets$id)]
  # Full dataset and trial times, excluding queued time and R startup.
  a <- tabs$audit
  timing <- hs_bind(lapply(split(a,a$kind),function(z){
    v <- z$seconds[z$state=="ok"]
    data.frame(kind=z$kind[1],tasks=nrow(z),verified=length(v),
       worker_hours=sum(v)/3600,median_seconds_per_batch=median(v),
       p95_seconds_per_batch=if(length(v)) quantile(v,.95,names=FALSE) else NA_real_,
       max_seconds_per_batch=if(length(v))max(v) else NA_real_,
       archive_GiB=sum(z$bytes,na.rm=TRUE)/2^30)
  }))
  list(null_guide=guide,by_regime=reg,power_guide=pw,timing=timing)
}
hs_report <- function(out,profile) {
  p <- hs_open(out,profile,FALSE)
  z <- hs_collect(out,p)
  dest <- tempfile("building-",out)
  dir.create(dest)
  for (f in c("tables","data")) dir.create(file.path(dest,f))
  cfg <- p$cfg
  a <- z$trials
  b <- z$sensitivity_raw
  z$trials <- z$sensitivity_raw <- NULL
  if (NROW(a)) {
    stopifnot(all(a$seed==main_seed(a$id,a$rep,cfg)),all(a$node_seed==grid_seed(a$id,a$grid,cfg)))
    atomic_save(a,file.path(dest,"data","trials.rds"))
  }
  if (NROW(b)) {
    stopifnot(all(b$seed==sensitivity_seed(b$id,b$rep,cfg)))
    atomic_save(b,file.path(dest,"data","sensitivity.rds"))
  }
  tabs <- c(z,main_tables(a,p$design,cfg$B,cfg$L),fit_tables(a,p$design,p$targets),
            sensitivity_tables(b,p$sens),list(checks=p$checks,design=p$design,targets=p$targets,workload=p$workload,
                           allocation=p$allocation,unit_cost=p$unit_cost))
  tabs <- c(tabs,hs_summary_tables(tabs,p))
  if (NROW(tabs$failures)) {
    failures <- tabs$failures
    idx <- match(failures$id*1e5+failures$rep,a$id*1e5+a$rep)
    stopifnot(!anyNA(idx))
    a$error[idx] <- failures$error
  }
  tabs$adjusted_power <- adjusted_power(a,p$design,cfg$B)
  if (NROW(a)) {
    tabs$numerics <- hs_bind(lapply(split(a,a$id),function(y) {
      good <- !nzchar(y$error)
      max_good <- function(v) if (any(good)) max(v[good]) else NA_real_
      data.frame(id=y$id[1],attempted=nrow(y),completed=sum(good),
        trials_retried=sum(y$retried_pairs[good]>0),retried_pairs=sum(y$retried_pairs[good]),
        max_initial_indicator=max_good(y$initial_roundoff),max_final_indicator=max_good(y$roundoff),
        max_degree=max_good(y$degree),max_truncation_bound=max_good(y$bound))
    }))
  }
  if (NROW(b)) tabs$sensitivity_failures <- b[nzchar(b$error),]
  if (NROW(tabs$moments)) tabs$moments$p_holm_normal_approx <-
          p.adjust(2*pnorm(-abs(tabs$moments$z)),method="holm")
  stopifnot(!anyDuplicated(names(tabs)),all(vapply(tabs,is.data.frame,logical(1))))
  for (s in names(tabs)) hs_csv(tabs[[s]],file.path(dest,"tables",paste0(s,".csv")))
  atomic_save(tabs,file.path(dest,"data","tables.rds"))
  hs_summary(tabs,p,dest)
  if (any(tabs$main_summary$valid>0L)) write_main_figures(tabs,dest)
  if (NROW(tabs$estimation)==nrow(p$est) && NROW(tabs$conditioning)==12L)
    write_diagnostic_plots(tabs$estimation,tabs$conditioning,dest)
  attr(tabs,"incomplete") <- any(tabs$audit$state!="ok") || any(tabs$main_summary$failed>0)
  write_latex_tables(tabs,dest,profile)
  writeLines(c(paste("Created",format(Sys.time(),tz="UTC",usetz=TRUE)),
          paste("Run key",p$key),paste("Method",cfg$rev),
          paste("Initial job",p$job),paste("Reporting job",hs_job_id()),
          paste("Elapsed seconds since first preparation including interruptions",round(as.numeric(Sys.time())-p$start)),
          paste("Backend",if (p$native) "native" else "R"),
          if (p$native) paste("Extended precision significand bits",p$retry_bits),
          capture.output(sessionInfo()),capture.output(print(tools::md5sum(
                   hs_files)))),
             file.path(dest,"provenance.txt"))
  report <- file.path(out,"report")
  if (dir.exists(report)) {
    prev <- tempfile("previous-report-",out)
    if (!file.rename(report,prev)) stop("Could not preserve prior report")
    message("Previous report preserved under ",basename(prev))
  }
  if (!file.rename(dest,report)) stop("Could not publish report. Files remain in ",dest)
  message("Read ",file.path(report,"SUMMARY.pdf"))
  writeLines(readLines(file.path(report,"SUMMARY.txt"),warn=FALSE))
  # A completed simulation can reveal poor calibration or numerical failures.
  # Such scientific findings are flagged separately from missing compute work.
  all(tabs$audit$state=="ok")
}

# Recover the raw input, node array, fitted matrices and full reference
# bootstrap. Check a fresh calculation on the original backend.
hs_replay <- function(out,profile,id,r) {
  p <- hs_open(out,profile)
  j <- p$jobs
  z <- j[j$kind=="main" & j$id==id & j$first<=r & j$last>=r,]
  if(nrow(z)!=1L) stop("No such planned trial")
  block <- hs_part(out,z,p$key)
  if(is.character(block)) stop(block)
  idx <- 1L+r-z$first
  row <- block$tables$trials[idx,]
  original <- readRDS(hs_path(out,z,"boot"))[[idx]]
  if(p$native) load_accelerator(hs_dll(out))
  case <- p$design[p$design$id==id,]
  h <- get_grid(case,row$grid,p$cfg)
  hs_seed(row$seed)
  X <- tryCatch(generate_sample(case),error=function(e)conditionMessage(e))
  again <- trial(case,r,p$cfg,h)
  same <- isTRUE(all.equal(original,again$archive,tolerance=1e-10)) &&
     identical(row$error,again$data$error) && identical(row$p,again$data$p)
  file <- file.path(out,sprintf("replay_%03d_%05d.rds",id,r))
  atomic_save(list(matches=same,case=case,trial=row,X=X,T=h$T,archive=original,
                   rerun=again),file)
  message("Saved ",file)
  if(!same) stop("Replay disagrees with saved results. Inspect the RDS file.")
  message("Replay matches archived result. Original trial error = ",if(nzchar(row$error)) row$error else "none")
  invisible(same)
}

# ============================================================================
# Embedded accelerator. Built once inside the results directory.
# ============================================================================
hs_c_source <- r"---(
/*
 * Full Wishart matrix Bessel feature for m <= 3. See notes/kernel_formula.md.
 * Inputs x, y, z are the elementary invariants of T Y / alpha.
 * The shared polynomial degree and truncation bound are chosen by R.
 * This file uses only the R API and C99. Keep strict floating-point semantics
 * so the compiler preserves each compensation term in the summation.
 */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>

#if defined(__FAST_MATH__)
# error "hs_series requires strict floating-point arithmetic. Disable fast-math."
#endif

enum { HS_DEG = 96, HS_WIDTH = 64, HS_LAYERS = HS_DEG/3 + 1 };
#define HS_LIMIT 1e-6

/* Basic binary128 arithmetic is supplied by the compiler runtime. No
 * quadmath functions or extra linker flags are needed. Otherwise use
 * long double and let the guard reject insufficient precision. */
#if defined(__SIZEOF_FLOAT128__) && defined(__FLT128_MANT_DIG__) && \
    __FLT128_MANT_DIG__ == 113 && !defined(HS_LONG_DOUBLE_ONLY)
typedef __float128 hs_real;
#define HS_BITS 113
#else
typedef long double hs_real;
#define HS_BITS LDBL_MANT_DIG
#endif
typedef struct {
    double mult_x[HS_DEG + 1], mult_y[HS_DEG + 1], coef[HS_DEG + 1];
} hs_layer;

/* Precompute all the factors which are independent of the observation and
 * quadrature node. The inner recurrence then needs no scalar divisions. */
static void hs_setup(hs_layer *layers, double alpha, int d, int m, int last) {
    long double c[HS_DEG + 1];
    const long double a = alpha;
    c[0] = 1;
    for (int k = 1; k <= d; ++k) c[k] = c[k-1] * (-a/(a+k-1));
    for (int w = 0; w <= last; ++w) {
        const long double h = a - 0.5L + 2*w;
        for (int r = 0; r + 3*w <= d; ++r) {
            const int k = r + 3*w;
            if (w) c[k] *= (k+2*a+w-3) / (w*(a+w-2)*(h-2)*(h-1));
            layers[w].coef[r] = (double)c[k];
            if (r == 1 || m == 1) {
                layers[w].mult_x[r] = r ? 1.0/r : 0.0;
                layers[w].mult_y[r] = 0.0;
            } else if (r >= 2) {
                const long double inv = 1.0L/(r*(r+2*h-2));
                layers[w].mult_x[r] = (double)((2*r+2*h-3)*inv);
                layers[w].mult_y[r] = (double)inv;
            }
        }
    }
}

/* Kahan accumulation of the two alternating series. */
static inline void hs_add(double *sum, double *res, const double v) {
    const double y = v - *res;
    const double t = *sum + y;
    *res = (t - *sum) - y;
    *sum = t;
}

/* Independent retry for a single flagged pair, conditional on the supplied
 * double inputs. Sum the nonnegative monomials in kernel_formula.md by
 * total degree k = u + 2v + 3w, avoiding the fast recurrence altogether.
 * Input invariants are scaled, hence alpha^k / (alpha)_k in coeff[k]. */
static double hs_retry(double x, double y, double z, double tr, double max_tr,
                       double alpha, int m, int d, double *J, double *E, double *P) {
    const hs_real a = alpha, b = a-0.5L;
    hs_real xp[HS_DEG+1], coeff[HS_DEG+1], terms[HS_DEG+1] = {0};
    xp[0] = coeff[0] = 1;
    for (int k = 1; k <= d; ++k) {
        xp[k] = xp[k-1]*x/k;
        coeff[k] = coeff[k-1]*a/(a+k-1);
    }
    const int last = (m == 3 && z > 0) ? d/3 : 0;
    for (int w = 0; w <= last; ++w) {
        if (w) {
            const hs_real denom = w*(a+w-2)*(b+2*w-2)*(b+2*w-1);
            for (int k = 3*w; k <= d; ++k)
                coeff[k] *= (k+2*a+w-3)*z/denom;
        }
        hs_real yp = 1;
        const int vmax = (m >= 2 && y > 0) ? (d-3*w)/2 : 0;
        for (int v = 0; v <= vmax; ++v) {
            if (v) yp = yp*y/(v*(b+2*w+v-1));
            const int shift = 3*w+2*v;
            for (int k = shift; k <= d; ++k)
                terms[k] += coeff[k]*xp[k-shift]*yp;
        }
    }
    hs_real j = 0, e = 0, mass = 0, cj = 0, ce = 0;
    for (int k = d; k >= 0; --k) {
        const hs_real t = (k % 2) ? -terms[k] : terms[k];
        const hs_real dj = t-cj, de = k*t-ce;
        const hs_real next_j = j+dj, next_e = e+de;
        cj = (next_j-j)-dj;
        ce = (next_e-e)-de;
        j = next_j;
        e = next_e;
        mass += (k+1)*terms[k];
    }
    *J = (double)j;
    *E = (double)e;
    *P = (double)(e+tr*j);
    /* Conservative roundoff screen, not a proof of accuracy. Include
     * coefficient operations, within-degree sums, and output rounding.
     * The guard becomes stricter if binary128 is unavailable. */
    const int work = 16*(d+1)+(last+1)*(1+(y > 0 ? d/2 : 0));
    const double eps = ldexp(1.0, 1-HS_BITS);
    const double bound = (double)(work*(hs_real)eps*(1+max_tr)*mass)
                       + DBL_EPSILON*(1+fabs(*J)+fabs(*E)+fabs(*P));
    if (!R_FINITE(*J) || !R_FINITE(*E) || !R_FINITE(*P) || fabs(*J)>1+HS_LIMIT ||
        !R_FINITE(bound) || bound > HS_LIMIT)
        Rf_error("Unreliable series evaluation after extended-precision retry");
    return bound;
}

static SEXP hs_series_eval(SEXP sx, SEXP sy, SEXP sz, SEXP st,
                           SEXP sa, SEXP sm, SEXP sd) {
    if (TYPEOF(sx) != REALSXP || TYPEOF(sy) != REALSXP ||
        TYPEOF(sz) != REALSXP || TYPEOF(st) != REALSXP)
        Rf_error("The native series routine needs double vectors");
    const int m = Rf_asInteger(sm);
    const int d = Rf_asInteger(sd);
    const double alpha = Rf_asReal(sa);
    const R_xlen_t n = XLENGTH(sx);
    if (m < 1 || m > 3 || d < 0 || d > HS_DEG ||
        !R_FINITE(alpha) || alpha <= m - 0.5)
        Rf_error("Invalid dimension, truncation degree or order");
    if (!n || XLENGTH(st) != n || (m >= 2 && XLENGTH(sy) != n) ||
        (m == 3 && XLENGTH(sz) != n))
        Rf_error("Inconsistent lengths for the matrix invariants");

    SEXP ans = PROTECT(Rf_allocVector(VECSXP,7));
    SEXP sj = PROTECT(Rf_allocVector(REALSXP,n));
    SEXP se = PROTECT(Rf_allocVector(REALSXP,n));
    SEXP sp = PROTECT(Rf_allocVector(REALSXP,n));
    const double *X = REAL(sx), *Y = REAL(sy), *Z = REAL(sz), *T = REAL(st);
    double *J = REAL(sj), *E = REAL(se), *P = REAL(sp);
    double initial = 0, indicator = 0, max_trace = 0;
    R_xlen_t retries = 0;
    /* Apply the original global trace factor even for one flagged pair. */
    for (R_xlen_t i = 0; i < n; ++i)
        if (T[i] > max_trace) max_trace = T[i];
    const double scale = DBL_EPSILON * (1+max_trace);
    const int last = m == 3 ? d/3 : 0;
    hs_layer layer[HS_LAYERS];
    hs_setup(layer,alpha,d,m,last);

    /* A block contains corresponding values from distinct (Y,T) pairs.
     * Work arrays stay in cache and the inner loop can use SIMD. */
    for (R_xlen_t row = 0; row < n; row += HS_WIDTH) {
        if (row % 32768 == 0) R_CheckUserInterrupt();
        const int size = n-row < HS_WIDTH ? (int)(n-row) : HS_WIDTH;
        double x[HS_WIDTH], y4[HS_WIDTH], zw[HS_WIDTH], prev[HS_WIDTH], cur[HS_WIDTH];
        double j[HS_WIDTH], e[HS_WIDTH], cj[HS_WIDTH], ce[HS_WIDTH], mass[HS_WIDTH];
        for (int i = 0; i < size; ++i) {
            const R_xlen_t k = row+i;
            x[i] = X[k];
            const double y = m >= 2 ? Y[k] : 0;
            if (!R_FINITE(x[i]) || x[i] < 0 || !R_FINITE(y) || y < 0 ||
                !R_FINITE(T[k]) || T[k] < 0 ||
                (m == 3 && (!R_FINITE(Z[k]) || Z[k] < 0)))
                Rf_error("Invalid matrix invariants in the native series routine");
            y4[i] = 4*y - x[i]*x[i];
            zw[i] = 1;
            j[i] = e[i] = cj[i] = ce[i] = mass[i] = 0;
        }
        /* Pad only scratch storage, never the R inputs. Fixed loop width lets
         * the compiler vectorize the recurrence even with a short last block. */
        for (int i = size; i < HS_WIDTH; ++i) {
            x[i] = y4[i] = zw[i] = j[i] = e[i] = cj[i] = ce[i] = mass[i] = 0;
            prev[i] = cur[i] = 0;
        }
        for (int w = 0; w <= last; ++w) {
            const int start = 3*w;
            for (int i = 0; i < size; ++i) {
                if (w) zw[i] *= Z[row+i];
                prev[i] = 0;
                cur[i] = zw[i];
                const double term = layer[w].coef[0] * cur[i];
                hs_add(j+i,cj+i,term);
                hs_add(e+i,ce+i,start*term);
                mass[i] += (start+1)*fabs(term);
            }
            for (int r = 1; r+start <= d; ++r) {
                const double a = layer[w].mult_x[r];
                const double b = layer[w].mult_y[r];
                const double coeff = layer[w].coef[r];
                const int k = start+r;
                for (int i = 0; i < HS_WIDTH; ++i) {
                    const double next = (a*x[i])*cur[i] + (b*y4[i])*prev[i];
                    prev[i] = cur[i];
                    cur[i] = next;
                    const double term = coeff*next;
                    hs_add(j+i,cj+i,term);
                    hs_add(e+i,ce+i,k*term);
                    mass[i] += (k+1)*fabs(term);
                }
            }
        }
        for (int i = 0; i < size; ++i) {
            J[row+i] = j[i];
            E[row+i] = e[i];
            P[row+i] = e[i]+T[row+i]*j[i];
            const R_xlen_t k = row+i;
            double err = scale*mass[i];
            if (!R_FINITE(err)) initial = R_PosInf;
            else if (err > initial) initial = err;
            if (!R_FINITE(P[k]) || !R_FINITE(err) || fabs(j[i]) > 1+HS_LIMIT ||
                err > HS_LIMIT) {
                err = hs_retry(X[k], m >= 2 ? Y[k] : 0, m == 3 ? Z[k] : 0,
                               T[k], max_trace, alpha, m, d, J+k, E+k, P+k);
                ++retries;
            }
            if (err > indicator) indicator = err;
        }
    }
    SET_VECTOR_ELT(ans, 0, sj);
    SET_VECTOR_ELT(ans, 1, se);
    SET_VECTOR_ELT(ans, 2, sp);
    SET_VECTOR_ELT(ans, 3, Rf_ScalarReal(indicator));
    SET_VECTOR_ELT(ans, 4, Rf_ScalarReal((double)retries));
    SET_VECTOR_ELT(ans, 5, Rf_ScalarReal(initial));
    SET_VECTOR_ELT(ans, 6, Rf_ScalarInteger(HS_BITS));
    UNPROTECT(4);
    return ans;
}

static const R_CallMethodDef hs_calls[] = {
    {"hs_series_eval", (DL_FUNC) &hs_series_eval, 7},
    {NULL, NULL, 0}
};

void attribute_visible R_init_hs_series(DllInfo *dll) {
    R_registerRoutines(dll,NULL,hs_calls,NULL,NULL);
    R_useDynamicSymbols(dll,FALSE);
    R_forceSymbols(dll,TRUE);
}
)---"

# ============================================================================
# Analysis notes saved alongside every run
# ============================================================================
hs_notes <- function(out) {
  writeLines(r"---(
# Interpreting the results

Start with the two-page `SUMMARY.pdf`. Use the following analyses to decide which claims to include in a paper. Every table is available as a CSV and through the named list `tables.rds`.

```r
dir <- file.path("results", "hs_ultimate", "report")
t <- readRDS(file.path(dir, "data", "tables.rds"))
with(t$audit, table(kind, state))
subset(t$audit, state != "ok" | nzchar(warnings))
t$failures
t$sensitivity_failures
```

## Is the procedure level-correct?

Consider both tails and the entire rank distribution. The paper proposes a fitted parametric bootstrap. A uniform rank distribution is a useful calibration benchmark, and finite-sample deviations are possible. The upper-tail p-value is reported as (1 + exceedances)/(B + 1). All B bootstrap statistics use the same nodes as their corresponding observation. Numerical ties count against rejection.

```r
g <- t$null_guide
g[order(g$regime, g$m, g$n, g$alpha), ]
subset(g, status != "equivalent" | rank_flag)
subset(t$levels, id %in% 1:4,
       select = c(id, nominal, reference, rate, ci_low, ci_high, status, level_p_holm))
subset(t$cdf_grid, id %in% 1:4 & cutoff == 0.5)
subset(t$grid_rates, id == 2 & nominal == 0.05)
subset(t$cutoffs, id %in% 1:4)
```

The rule in `null_guide` distinguishes size from rank calibration. The observed fraction with p at most 0.5 can be wrong even when the fraction below 0.05 is accurate. Check the worst cutoff, signed gap and Holm-adjusted bound. The columns `rate_min` and `rate_max` put every missing or invalid sample in the nonrejection or rejection group respectively. They measure possible completion outcomes, independently of Monte Carlo uncertainty. A row with zero valid trials has no empirical rate.

The boundary groups are intentional. Shape values near the admissibility threshold can produce frequent lower clipping. The two groups named `guard_lower` and `guard_upper` focus specifically on the finite fitting interval. Distinguish them from regular interior convergence in any recommendation. The margin decisions are pointwise. See [inference](statistics.md).

## Should we trust the estimates?

Use `fit_summary` to separate errors in the original fit from failures later in the test. Use `estimation` to confirm the sampling behavior independently. Matrix errors use the relative Frobenius norm. Values in columns ending in `_pct` are percentages. Probability columns such as `rate` and `lower_rate` are fractions.

```r
subset(t$fit_summary, id %in% 1:6,
       select = c(id, alpha_bias_pct, alpha_rmse_pct, sigma_rmse_pct,
                  omega_rmse_pct, clipped_pct, profile_kkt_max))
subset(t$fit_trends, m == 3 & alpha == 5 & scale == "I")
subset(t$estimation, m == 3 & alpha == 5)
subset(t$conditioning, condition_number >= 1e8)
```

An accurately solved likelihood equation can give a noisy estimate at small n. A decreasing RMSE, a log-log slope near -0.5 and stable scaled errors support the usual interior rate empirically. Check clipping and intervals first. The independent study uses scale I, covers the first diagonal entry of each matrix separately and reports log-Wald intervals. It does not assess simultaneous confidence sets for the whole matrix.

## Is power useful?

First assess whether the raw 5% procedure has an acceptable matched size. Restrict strong comparative claims to settings where both tests have adequate size. The adjusted analysis answers a different question by giving each method an independently estimated 5% critical rule. Its use of true null information makes it exploratory. See [size-adjusted power](adjusted.md).

```r
subset(t$power_guide, qualified & m == 3 & n == 50)
subset(t$paired, family == "alternative" & both_sizes_equivalent & complete &
       (ci_low > 0 | ci_high < 0))
subset(t$adjusted_power, scenario == "directional" & m == 3 & n == 50)
subset(t$main_summary, family == "stress")
```

The direct comparator replaces the Stein feature with the full fitted Hankel discrepancy. The Laplace comparator uses the same matrix arguments with an exponential kernel and its analytic fitted target. The moment comparator compares the second moment of the orthonormal symmetric coordinates of the centered standardized residuals, divided by shape, with the identity. All three use the same bootstrap datasets and estimate both parameters. The orbital experiment uses another calibration and a different weight. High rejection under serial dependence warns against applying an independent-sample procedure to time series without justification.

## How much simulation is enough?

```r
subset(t$sensitivity_summary, id == 2,
       select = c(change, B, L, valid, rate_05, grid_D,
                  flip_rate_05, flip_mcse, mean_abs_p_change))
t$sensitivity_selection
subset(t$paired, id == 2 & method %in% c("halfB", "halfL"))
subset(t$limit_summary, m == 3)
t$timing
```

A stable average rejection rate can hide frequent reversals for individual datasets. Check the flip rate and its Monte Carlo error alongside p-value changes and the fraction of bootstrap tail intervals spanning 5%. A new grid targets integration randomness. The fitted-scale arm checks the identity-precision shortcut. The oracle arms check estimation error in the generating parameters. The weight selection uses a separate development and validation split. No selected weight replaces the primary procedure.

The independent theory calculations concern fixed nodes. They cover projected covariance, eigenvalues and cumulants, local power, a nuisance direction and the distance CLT. Fixed L=256 in the primary study does not satisfy the sufficient asymptotic condition L/n tending to infinity for ignoring integration error on the distance CLT scale. A rotation of both sample and nodes is a numerical identity check. Rotating only the sample can change a finite-grid statistic.

## Reproduce any particular finding

```r
x <- readRDS(file.path(dir, "data", "trials.rds"))
subset(x, id == 2 & rep == 17)
s <- readRDS(file.path(dir, "data", "sensitivity.rds"))
subset(s, id == 2 & rep == 17)
```

These two replication indices belong to independent experiments. To recover one primary trial, run the replay command at the top of the R file on the original R installation and read the resulting file. For a valid trial the following calculation must reproduce the rank.

```r
r <- readRDS("results/hs_ultimate/replay_002_00017.rds")
stopifnot(r$matches, !nzchar(r$trial$error))
a <- r$archive
(1 + sum(a$boot[, "HS"] >= a$observed["HS"])) / (1 + nrow(a$boot))
a$Sigma
a$Omega
```

For bulk access, match the ID and replication against `jobs.csv` with kind `main`. The archive is `boot/RR/TTTTTTT.rds` under the run directory, where RR is the zero-padded rank and TTTTTTT the seven-digit task number. Select element `rep - first + 1`. It contains the original fitted scale and precision, the observed statistics and the bootstrap statistics, fitted shapes and clipping flags. Per-bootstrap matrices and all original samples are regenerated from seeds instead of being materialized in the aggregate tables. Errors can leave an empty or partially filled archive. The run manifest, code and R installation are required for exact replay.
)---",file.path(out,"notes","analysis.md"),useBytes=TRUE)
  writeLines(r"---(
# What the simulation covers

The main experiment uses four disjoint families of datasets. A trial means one fresh dataset, together with all bootstrap refits for that dataset. The table gives reference counts before the common hardware-dependent multiplier. Read design.csv in the parent directory for the actual counts frozen before simulation.

| Family | Settings | Base trials per setting | Total |
|---|---:|---:|---:|
| Null calibration | 75 | 10,000, increased to 20,000 for IDs 1–4 | 790,000 |
| Fixed alternatives | 64 | 2,000 | 128,000 |
| Local alternatives | 14 | 2,000 | 28,000 |
| Stress experiments | 14 | 1,000 | 14,000 |
| Total | 167 | | 960,000 |

The pilot takes 40 trials per setting (6,680 total). The smoke test runs two trials in each of the first 12 settings. Use these smaller profiles to check execution and estimate the computational burden. Their statistical precision is limited. Under ideal independent simulation at size 5%, the estimated standard error in percentage points is about 0.15 for 20,000 trials, 0.22 for 10,000 and 3.45 for 40.

The case ID is stable across profiles. The field `family` distinguishes the four families. Null rows occur throughout the grid. The field `null_id` links each setting to the null case with the same dimension, sample size, baseline shape and scale. That match is by nominal design. Its shape can differ from the population likelihood fit under the alternative.

## Null calibration

Write $a$ for the manuscript's shape $\alpha$ and $S$ for the conventional scale used by R. The generator draws a Wishart matrix with $2a$ degrees of freedom and scale $S$, hence $\Omega=S^{-1}/2$ and $E[X]=2aS$. The first four cases have $m=3$, $S=I$, with $(n,a)=(10,5),(50,5),(10,2.55),(50,2.55)$.

For $m=2,3$ the main null grid sets $n$ equal to 10, 25, 50, 100 or 250. Put $a_*=m-1/2$ and $\kappa_b=\psi'_m(b)-m/b$.

| Regime | Shape or change from the identity-scale grid |
|---|---|
| `boundary_fixed` | $a_*+0.05$ at every sample size |
| `boundary_moving` | $a_*+1.2/\sqrt{n\kappa_{a_*}}$, within a fixed number of asymptotic standard errors of the lower limit |
| `moderate` | $a=m$ |
| `interior` | $a=m+2$ |
| `large` | $a=50$ |
| `matrix` | $a=m+2$, $n=50,100$, with each of the three other scales below |
| `scalar` | $m=1$, $n=10,50,250$, $a=0.55,2,50$ for gamma checks |
| `guard_lower` | $m=3$, $n=10,50$, $a=a_*+0.5/n^2$ |
| `guard_upper` | $m=3$, $n=10,50$, $a=95n$ |

The final two rows deliberately probe the fitting interval $[a_*+1/n^2,100n]$. The lower case is in the open Wishart null but below the finite-sample cutoff. The upper case is near the cap. Report these guard regimes separately from ordinary interior cases. Moving-parameter sequences explore behavior beyond fixed-interior asymptotics.

The scale code `I` means the identity matrix. The code `corr` gives entries $0.85^{|i-j|}$. The `diagonal` scale has logarithmically spaced eigenvalues from 1 down to $10^{-6}$. The `rotated` scale conjugates this diagonal matrix by $Q=I-2vv^\top/(v^\top v)$ for $v=(1,\ldots,m)^\top$. These last two have condition number $10^6$ and identical eigenvalues. Exact-integral congruence invariance does not imply exact equality of statistics for a finite set of fixed nodes. Interpret differences together with the numerical and integration checks.

## Fixed and shrinking alternatives

Generation starts in identity coordinates. Let $W$ have conventional R parameters $(2a,I)$. After any change described here, apply $X\mapsto AXA^\top$ with $A$ the lower Cholesky factor of the case scale $S$. All observation-level choices below are independent across matrices. In matrix settings $a=m+2$, and in the scalar lognormal settings $a=2$.

| Scenario | Generator in identity coordinates |
|---|---|
| `mixture`, `mixture_weak` | Choose one of two Wishart scales with equal probability, changing the correlation of coordinates 1 and 2 to $+\rho$ or $-\rho$. Use $\rho=0.68$ or $0.30$, respectively. |
| `directional`, `directional_weak` | With probability 1 or 0.20, respectively, replace $W$ by the diagonal matrix of its eigenvalues in uniformly random order. The standardized population spectrum stays unchanged while the eigenvectors concentrate on the coordinate axes. |
| `lognormal` | $2a\exp(H)$ with the matrix exponential and $H=(Z+Z^\top)/4$, where the entries of $Z$ are independent standard normals. |
| `inverse` | $(2a)^2V^{-1}$ for $V$ Wishart with R parameters $(2a+m+1,I)$. The mean is $2aI$. |
| `shape_mix` | Choose $b=m$ or $2a$ with equal probability, then draw a Wishart matrix with R parameters $(2b,(a/b)I)$. Both components have mean $2aI$. |
| `contamination` | Multiply $W$ by 4 with probability 0.08. |
| `trace_fixed` | Replace $W$ by $(2am/\operatorname{tr}W)W$. This distribution is supported on the constant-trace slice. |
| `local_scale`, `local_weak` | Multiply $W$ by 1.55 with probability $2/\sqrt n$ or $0.5/\sqrt n$, respectively. |
| `local_corr` | With probability $1/\sqrt n$ replace the observation by a draw from the symmetric correlation mixture with $\rho=0.45$. |

The local models have one-observation density ratio $1+c(r-1)/\sqrt n$, where $r$ is the perturbed component density divided by the baseline density. For a perturbed Wishart scale $M$ in identity coordinates, square integrability follows from $2M^{-1}-I\succ0$. The largest eigenvalue is at most 1.55 in these local scenarios. A mixture inherits the bound by convexity. Such experiments probe power under shrinking departures. Comparing different sample sizes over this grid alone cannot establish a limiting power curve.

The following additional alternatives have mean 10I and four sample sizes each.
1. IDs 156-159, copula_weak, introduce weak dependence between the trace and the normalized matrix while preserving their marginal distributions. The single-observation total variation distance from the spherical null is 0.025.
2. IDs 160-163, bartlett_skew, replace one standard normal Bartlett entry by a standardized gamma variate. Both its first two moments and the determinant distribution are retained.
3. IDs 164-167, tail_f16, independently multiply each observation by 14 divided by a chi-squared variate with 16 degrees of freedom. The trace has a scaled F distribution.

In dimension three, all twelve fixed and three local mechanisms run at $n=25,50,100,250$. The directional and weak correlation cases also run with the correlated scale at $n=50$. In dimension two, the two correlation mixtures, directional, lognormal, inverse, contamination and local scale cases run at $n=25,100$. The scalar lognormal cases run at $n=50,250$.

## Population likelihood targets

The helper `design_targets(study_grid())` records the population gap $D=E\log|X|-\log|E X|$, the factor $c$ such that $E X=cS$, and the solution $a_Q$ of $g_m(a_Q)=D$ for $g_m(b)=\psi_m(b)-m\log b$. In conventional scale coordinates the population fitted scale is $cS/(2a_Q)$. The gap and shape are invariant under invertible congruences. For the 78 fixed and local alternatives, the solution belongs to the admissible interval in each case. These references allow a check of the fitted shape against its population target under misspecification.

Take $D=g_m(a)$ and $c=2a$ unless a row below changes them.

| Mechanism | Gap and mean adjustment |
|---|---|
| Correlation mixture | Add $p\log(1-\rho^2)$ to $D$, with $p=1$ for a fixed mixture and $1/\sqrt n$ for the local case. |
| Scalar multiplication by $f$ with probability $p$ | Add $m\{p\log f-\log[1+p(f-1)]\}$ to $D$ and multiply $c$ by $1+p(f-1)$. |
| Directional alignment | The trace and determinant are preserved and the random permutation keeps the mean isotropic. |
| Shape mixture | $D=\{g_m(m)+g_m(2a)\}/2$. |
| Inverse | $D=m\log a-\psi_m(a+(m+1)/2)$ from the inverse-Wishart mean and log determinant. |
| Fixed trace | Add $m[\log(am)-\psi(am)]$ to $D$ since $\operatorname{tr}W/2$ has gamma shape $am$ and rate one. |
| Lognormal | Put $F_m=E\operatorname{tr}(\exp H)/m$. Then $c=2aF_m$ by orthogonal invariance and $D=-m\log F_m$ since $E\operatorname{tr}H=0$. |

The `target_basis` codes `true_parameter` and `exact_spectral_match` use the baseline shape directly. `analytic_gap_then_root` evaluates the analytical gap and solves numerically. `moment_series_then_root` also evaluates a finite series for the matrix lognormal mean. `stress_omitted` leaves stress targets blank. The field `pseudo_interior` tests the open population shape interval, independently of finite-sample fitting caps.

### Lognormal mean calculation

$F_1=\exp(1/8)$. For $m=2,3$, let $B=\sqrt8 H$. The diagonal entries of $B$ have variance 2 and its upper off-diagonals have variance 1. Those entries are independent. For the first coordinate vector $e$, put $M_k=E\|B^ke\|^2=E\operatorname{tr}(B^{2k})/m$. Symmetry removes odd moments. The code uses $\sum_{k=0}^{12}M_k/[8^k(2k)!]$.

The integer moments in `design.R` can be reproduced by starting from the vector $e$ and multiplying by $B$ repeatedly in the product Hermite polynomial basis. In a coordinate $x$ of variance $v$, multiplication sends the monic polynomial $H_j$ to $H_{j+1}+jvH_{j-1}$. Sum the squared coefficients after like terms are collected, weighting each basis element by its squared norm $\prod_i j_i!v_i^{j_i}$. This gives the next $M_k$. For example $M_0=1$, $M_1=m+1$, and $M_2$ equals 23 and 38 in dimensions two and three.

Since $\|H\|_F^2$ has distribution $\chi^2_{m(m+1)/2}/4$, the exact-arithmetic remainder is bounded by
$$
\sum_{k=13}^\infty \frac{(3)_k}{2^k(2k)!}<2.1\times10^{-19}.
$$
This bound follows by replacing each normalized trace moment by the corresponding Frobenius moment and using dimension three. It excludes floating-point rounding.

## Stress experiments

All use $m=3$, $a=5$ as the reference and $n=50,100$. Interpret the rejection frequency as a stress result. It should not enter nominal size or ordinary power summaries.

| Scenario | Intervention |
|---|---|
| `ar_dependence` | Gaussian factors $Z_i$ are stationary entrywise AR(1) with coefficient 0.8 and unit variance. The matrix $Z_iZ_i^\top$ has the correct Wishart marginal but successive observations are dependent. |
| `paired_ties` | Draw $n/2$ independent Wisharts and repeat each twice. |
| `rounded` | Round the upper Cholesky factor to multiples of 0.25, floor its diagonal at 0.25, then form the cross-product. The result remains positive definite. |
| `change_point` | Use first-pair correlation $+0.5$ in the first half and $-0.5$ in the second. The statistic is permutation invariant and cannot localize a change. |
| `one_outlier` | Multiply exactly one uniformly selected matrix by six. |
| `below_range` | Draw Wisharts of shape 2 and conventional scale $2.5I$. The mean agrees with the reference, but the shape lies outside the tested family. |
| `all_equal` | Repeat $2aI$ throughout the sample, forcing the upper fitting bound. The observations are deterministic. Only bootstrap and node randomness can vary the reported p-value. |

Any reported numerical failure matters for interpretation. Check counts before comparing rejection frequencies, especially for heavy tails and extreme conditions.
)---",file.path(out,"notes","design.md"),useBytes=TRUE)
  writeLines(r"---(
# How stable are the estimates?

The two tables use the original fits from the main experiment, so every setting has the same identifier as in the calibration and power tables. They complement the independent estimator study. Each original dataset contributes at most once to any estimator summary. The sampling estimates are computed before the quadrature nodes enter the calculation.

## Reading `fit_summary`

First check `complete` and `boot_complete`. Then compare errors, their upper percentiles and the clipping frequencies. A small error in solving the likelihood equation does not guarantee a precise estimate across datasets. A large sampling error alongside a small equation residual can reflect the sample size, the shape or the finite fitting interval.

| Columns | Meaning |
|---|---|
| `reps`, `attempted`, `missing` | Planned datasets, received trial rows and unreceived rows. |
| `valid`, `failed`, `complete` | Number with valid original fit diagnostics, received rows lacking those diagnostics, and whether all planned fits are available. |
| `trial_errors`, `fits_with_trial_error` | Count with a trial error or missing status, and the subset with valid original fits retained despite a later failure. The p-value tables apply their own full-trial checks. |
| `boot_valid`, `boot_complete` | Number of valid original fits with all bootstrap draws completed, valid bootstrap summaries and a clean trial status, and whether every planned row met those conditions. |
| `alpha`, `pseudo_alpha`, `target_basis` | Nominal generator shape, target of the population likelihood equation and source of the target. See [the design](design.md) for the derivations. |
| `alpha_mean`, `alpha_sd`, `alpha_p025` through `alpha_p99` | Empirical mean, standard deviation and selected quantiles of the estimate. The 2.5% and 97.5% points describe repeated fits. They are not limits of a confidence interval for the true parameter. |
| `alpha_bias`, `alpha_rmse` | Mean signed error and root mean squared error (RMSE) in the original shape units. The reference is the true shape under the null and the population likelihood target for fixed or local alternatives. Stress rows omit target-based errors. |
| `alpha_bias_pct`, `alpha_rmse_pct`, `alpha_abs_error_p95_pct`, `alpha_abs_error_p99_pct` | Bias, RMSE and upper quantiles of the absolute error after dividing by the reference shape and multiplying by 100. |
| `sigma_rmse_pct`, `omega_rmse_pct` and corresponding error quantiles | Null settings only. The per-fit error is 100 times the Frobenius norm of the matrix difference divided by the Frobenius norm of the true matrix. Sigma is the conventional R scale and Omega is half its inverse. The tables use norms and cannot recover signed matrix bias from these scalars. |
| `lower_hit_pct`, `upper_hit_pct`, `clipped_pct` | Percentage of valid original fits at each finite-sample limit or either limit. These fits remain in all error summaries. |
| `root_error_p95`, `root_error_max`, `profile_kkt_max` | Interior absolute score residual quantile and maximum, then maximum violation of the constrained first-order conditions. At a bound the sign is checked and a correctly constrained fit has zero violation. All-clipped cells have blank interior residuals. |
| `cond_median`, `cond_p99`, `cond_max` | Condition number of the sample mean in the spectral norm. An ill-conditioned mean can amplify numerical errors when inverting or standardizing. |
| `boot_lower_hit_pct`, `boot_upper_hit_pct`, `boot_alpha_shift_pct`, `boot_alpha_sd_mean` | Averages of the within-dataset bootstrap clipping percentages, relative shift of the bootstrap mean from the original estimate in percent, and bootstrap standard deviation in shape units. The relative shift is a fitted-law diagnostic. It can differ from the true sampling bias. |

All quantiles use R type 7 interpolation. Fields ending in `_mcse_pct` give Monte Carlo standard errors in percentage points. For per-fit errors $e_i$ in percent and $K$ valid fits, the bias standard error is $s(e)/\sqrt K$. The delta-method RMSE standard error is $s(e^2)/(2\sqrt K\,\mathrm{RMSE})$. An unavailable denominator gives a blank. Incomplete settings describe only available fits, so failures related to the data can introduce selection bias.

### Cross-check against the null log determinant moments

The sample gap is $D_n=n^{-1}\sum_i\log|X_i|-\log|\bar X|$. Its population counterpart in `population_gap` uses the population mean matrix. The finite-sample mean in `exact_null_gap_mean` is instead

$$
E D_n=g_m(a)-g_m(na),\qquad g_m(a)=\psi_m(a)-m\log a.
$$

The sum of independent Wisharts has shape $na$. Independence of the normalized Wishart proportions and the sum gives $\mathrm{Var}(D_n)=\psi'_m(a)/n-\psi'_m(na)$, whose square root is `exact_null_gap_sd`. For complete null settings, `null_gap_mean_z` divides the observed mean discrepancy by the exact Monte Carlo standard error. Review the pattern over all settings before interpreting an isolated large value. This diagnostic has no multiple-testing adjustment.

## Reading `fit_trends`

Each row holds one parameter in a null sequence at exactly the same dimension, shape, scale and regime. Only sample size changes. The full design gives 17 matched sequences for each of the three parameters. The moving boundary, both moving fitting-limit probes and all non-null cases are excluded. Cases close to a fixed boundary stay separate from interior sequences.

* Compare `rmse_first_pct` to `rmse_last_pct`, then inspect `decreasing_steps` out of `n_sizes - 1`. Use the two endpoint IDs and the per-setting table to check the intermediate sample sizes.
* If RMSE is proportional to $1/\sqrt n$, then `scaled_ratio` is 1. It is the last $\sqrt n\,\mathrm{RMSE}$ divided by the first. Values above 1 indicate a slower net decrease over the sampled range, and values below 1 indicate a faster one.
* The unweighted least-squares slope of log RMSE on log sample size, `log_slope`, has reference value $-0.5$ under the same proportionality. `scaled_ratio_mcse` and `log_slope_mcse` propagate estimated RMSE uncertainty by the delta method across independent settings. They describe simulation noise only.
* Check `clipped_first_pct` and `clipped_last_pct` alongside the trends. Binding safeguards and small samples can shift finite-sample slopes. Two-size comparisons receive the status `two_sizes`. Longer complete sequences receive `descriptive`. These summaries cannot establish an asymptotic rate.
* Incomplete sequences retain available endpoint information and suppress ratios and slopes. Zero or undefined RMSE also suppresses these statistics. Sample sizes with no valid fits remain visible.

## Input checks

Use `fit_tables(trials, design, design_targets(design))` on the original in-memory or RDS rows for the selected profile. The function checks trial identifiers, replication bounds, duplicate dataset seeds when present and the case-to-target match. Unplanned or duplicated trials and mismatched references stop aggregation. Each fit must have finite data, consistent guard flags and bounds, and a valid condition number. A null fit also needs both matrix errors. The interior residual is independently recomputed from the shape and observed gap and compared to the recorded value with absolute tolerance $10^{-11}$. Failed checks reduce the valid count. Bootstrap clipping fractions must correspond to integer hit counts. Prefer the original serialized results over rounded CSV copies when rerunning these checks.
)---",file.path(out,"notes","fit_tables.md"),useBytes=TRUE)
  writeLines(r"---(
# Interpreting calibration, power and uncertainty

## What the experiment estimates

Each outer dataset contributes one fitted-bootstrap p-value for each method. A dataset with 999 resamples still counts as **one** independent outer draw. The estimate includes the random error of the resampling algorithm at the specified B and quadrature resolution L. It describes the implemented finite-node test. No universal guarantee follows for the exact integral, a different tuning choice, a different shape range or every possible alternative.

The production design assigns each case twenty independently generated integration grids, cyclically and in equal proportions. Each grid is held fixed for all observations, fits and bootstrap draws of a given dataset. Datasets that reuse a grid can be treated as independent conditional on that grid. When generalizing to fresh grids, the grid itself is a sampling unit. The two sources of variation are reported separately.

Read `main_summary` first for the nominal 5% experiment. `levels` adds the 1% and 10% cutoffs. Every probability, error margin, interval and clipping rate in these tables is a fraction. Multiply by 100 to express it as a percentage. The `family` column distinguishes null size, fixed-alternative power, a local sequence and stress experiments. Stress experiments include departures from sampling assumptions. A high rejection fraction under dependent Wishart marginals, for example, is a warning about using this procedure outside its i.i.d. setting.

## Decision rules for size

The following practical margins are design choices. They are declared before looking at the results.

| Nominal level | Acceptable interval | Half-width in percentage points |
|---|---|---|
| 1% | 0.5% to 1.5% | 0.5 |
| 5% | 4% to 6% | 1.0 |
| 10% | 8.5% to 11.5% | 1.5 |

The `status` field compares the full pointwise interval `ci_low` to `ci_high` with the corresponding acceptable interval.

| Status | Interpretation |
|---|---|
| `equivalent` | The entire pointwise interval lies inside the acceptable range at this level. |
| `low` | The entire interval lies below the range. The observed procedure is conservative. |
| `high` | The entire interval lies above the range. The observed procedure is liberal. |
| `inconclusive` | The interval crosses a margin, fewer than four grids are available, or the requested level cannot be attained on the rank grid. |
| `descriptive` | A complete experiment outside the null family. Interpret by scenario. |
| `incomplete` | Some planned data are missing or invalid. Rates among valid trials are descriptive only. |
| `no_data` | Zero valid trials. |

The equivalence label concerns **one level and one case**. Its intervals are pointwise. No joint equivalence claim across many settings is warranted. Small deviations may be detectable yet practically negligible. Conversely, a nonsignificant screen can accompany an inconclusive interval.

### How uncertainty is calculated

Let the observed success count be k among N complete outer trials at a fixed rejection cutoff. Let x = k/N and let q be the average conditional rejection probability over the assigned grids. Without assuming identical probabilities, a conservative 95% interval for q contains the values satisfying

$$
 N D(x\Vert q) \leq \log(40),\qquad
 D(x\Vert q)=x\log(x/q)+(1-x)\log((1-x)/(1-q)).
$$

For independent Bernoulli variables with possibly different means, the exponential moment of their sum is bounded by that of a binomial with the same total mean by concavity of the logarithm. Applying the Chernoff inequality to each tail and allocating 2.5% to each proves the conditional bound. The calculation uses bisection, with exact formulas at the endpoints. The resulting `conditional_low` and `conditional_high` remain informative even when every trial agrees. `conditional_mcse` uses the within-grid empirical variances of the binary decisions, weighted by squared grid shares. It needs at least two trials per grid.

Write G for the number of independent grids. `grid_mcse` is the sample standard deviation of the G rejection proportions divided by √G. This includes both grid variation and within-grid Monte Carlo variability. It is not added again to the conditional error. A Student t interval with G − 1 degrees of freedom estimates uncertainty when drawing fresh grids. Its coverage for the grid-averaged target is approximate, especially with a small G, skewed rejection rates or rare events. `ci_low` and `ci_high` span both this t interval and the conditional interval and are clipped to [0,1]. Thus a narrow estimate from one source alone cannot trigger an equivalence declaration. See `grid_rates` for each conditional rate and its pointwise Clopper–Pearson interval. Sparse pilot and smoke runs exist to exercise the code and assess feasibility.

No confidence interval is issued for incomplete pooled results. `rate_min` and `rate_max` count all failed and missing samples first as nonrejections and then as rejections, using the full planned denominator. These bound the realized fraction of decisions in the planned study. They do not account for Monte Carlo uncertainty. `valid`, `failed`, `missing`, `attempted` and `reps` separate the denominators. `failures` lists invalid sampled rows. The reducer rejects duplicate dataset identifiers, inconsistent integration-grid assignments and reused seeds. A malformed rank, failed competing procedure or invalid cutoff flag invalidates the complete paired observation, so that trial counts stay aligned across methods.

## The null rank distribution

The add-one rule counts ties as exceedances. With M = B + 1, a null reference of uniformly distributed ranks puts mass 1/M at each value from 1/M to 1. Its mean is (M + 1)/(2M). At level u, the attainable rate is floor(Mu)/M. Integer arithmetic is used for rejection decisions. Fitting both parameters can change this finite-sample distribution. The reference is a diagnostic benchmark.

- `level_p_bound` is a conservative two-sided bound for the specified conditional average rate, obtained from twice the exponential of −N D(x ∥ q) at the rank reference q, capped at one. `level_p_holm` adjusts across all three levels and all planned null cases. A level below the smallest attainable rank cannot be directly assessed.
- `grid_D` is the largest absolute difference between the empirical CDF and rank reference over the complete discrete support. `worst_cutoff` and `worst_gap` locate the first largest discrepancy and report its signed magnitude. Positive values indicate excess rejection. `cdf_grid` contains every cutoff, the pooled gap, the range across node sets and the grid-based Monte Carlo standard error.
- The Dvoretzky–Kiefer–Wolfowitz screen uses min(1, 2 exp(−2N D²)). For the pooled screen the hypothesis is **uniform ranks conditional on every assigned grid**. Under that hypothesis the independent observations share one discrete distribution. If grid-specific distortions cancel in the average, the pooled screen may miss them. Inspect `grid_rates` for the per-grid CDF screens. Each per-grid CDF statistic repeats beside the three level rows and is counted once in the adjustment. `grid_p_holm` adjusts across null cases for the pooled screen and separately across all planned null case-grid combinations for the single-grid screens. These are distinct testing families.
- Holm adjustments retain the planned family size even for missing results. Extremely small upper bounds are rounded upward at R's smallest positive normalized double. A blank entry signifies an unavailable diagnostic.
- `lower_rate`, `upper_rate` and the two `boot_*_rate` fields summarize endpoint activation in observed and resampled fits. `cutoffs` splits decisions by the observed constraint. These subgroups are selected from the sample and need not be calibrated individually. Associations with a constraint are descriptive.
- `tie_rate` is the proportion of datasets with at least one bootstrap tie. `tie_fraction` is the average within-dataset proportion of ties. `tail_spans_05` measures how often the conditional 95% exact binomial interval for the ideal bootstrap exceedance probability includes 5%. This interval quantifies uncertainty from finite B for one dataset and its particular grid. Its endpoints refer to the unknown exceedance probability rather than the add-one estimator.

## Comparing methods and computational budgets

`paired` compares each method with Hankel–Stein at 5%. `paired_levels` covers all three levels. The alternative procedures use the same fitted model, datasets and bootstrap draws. The direct Hankel benchmark uses the full fitted-order transform. It differs from an orbitally averaged, known-shape test. The Laplace and second-moment procedures provide additional benchmarks. The half-B prefix and half-L nested grid compare computational budgets.

A positive `difference` means that Hankel–Stein rejects more often than the comparison procedure. Under a null model this can signal a size problem. For power comparisons inspect both matched null rates and their statuses before interpreting any difference. `both_sizes_equivalent` requires both matched null intervals to meet the pointwise margins. The matched null is the baseline in the design, which need not equal the pseudo-true parameter of a non-Wishart alternative. These are raw power comparisons with no post-hoc calibration or selection of weights.

For paired differences the two directions of disagreement are counted in `main_only` and `other_only`. Their difference divided by the valid count equals the rate difference. Each discordance probability receives a conservative conditional interval with 1.25% in each tail. Subtracting opposite endpoints yields a joint-bound interval for their difference by the union bound. The reported `ci_low` and `ci_high` span that interval and the approximate t interval for the independent grid-wise differences. The `other_low` and `other_high` columns bound the other method's own rejection rate. Intervals for comparisons are exploratory and pointwise.

`flip_rate` counts disagreement at the requested nominal level. At B = 99, for example, the half-B prefix has B = 49, so its reference at 5% is 4%. `matched_flip_rate` instead compares decisions at the largest common attainable cutoff up to the nominal level, leaving this field blank when no positive cutoff exists. `mean_abs_change` and `p95_abs_change` also capture differences away from the rejection threshold.
)---",file.path(out,"notes","statistics.md"),useBytes=TRUE)
  writeLines(r"---(
# Paired perturbations of the fitted test

This secondary experiment asks how often the decision would change on **the same dataset** if we altered one part of the test. Each outer draw has a separate seed. It supplies the data, fresh integration nodes and bootstrap variates. Within that draw, every variant uses the same observations. Each variant reuses its own nodes throughout the bootstrap. Across draws the results average over fresh quadrature grids, in contrast to the primary study's repeated use of a bank of grids.

## Design

The reference row in this experiment is called `main`. Following Section 11, it generates bootstrap samples at fitted shape and identity precision, equivalent to conventional scale $I/2$. In production, it uses $B=999$ bootstrap draws, $L=256$ integration nodes, $\beta=(m+1)/2$ and $a=m\beta/1.25$. Every row uses the add-one upper rank with ties counted as exceedances. Reported test decisions use $p\le 0.05$.

| Change | What varies | What stays paired |
|---|---|---|
| `B199`, `B399`, `B1999` | Number of bootstrap draws | Prefixes of the same stream, fixed observations and fixed nodes |
| `L64`, `L128`, `L512` | Number of integration nodes | Prefixes of the same grid, identical fitted samples |
| `other_grid` | The second 256 nodes in the 512-node grid | Same number of nodes, data and bootstrap samples |
| `fitted_scale` | Generate bootstrap samples at fitted shape and fitted scale | Same Bartlett matrices as the identity-precision bootstrap |
| `oracle_shape` | Generate at true shape and identity precision under the null | Common normal variates and common quantiles for the diagonal chi-square variables |
| `oracle` | Generate at true shape and true scale under the null | Same coupling as for `oracle_shape` |
| Weight candidates | $\beta$ and mean trace $m\beta/a$ | Same original and resampled data, scaled grids within each value of $\beta$ |

The pilot uses bootstrap counts 19, 49, 99 and 199 with 99 as the reference. The smoke check uses 4, 6, 9 and 19 draws and 2, 4, 8 and 16 nodes, with reference values 9 and 8. Several nominal rejection levels cannot be attained in the smoke check. It tests execution only.

For the coupling, let $Z$ be lower triangular with independent standard normal entries below its diagonal. Set $Z_{ii}=\sqrt{F^{-1}_{\chi^2_{2\alpha+1-i}}(U_i)}$ for independent uniform variates $U_i$. With $CC^\top=\Sigma$, each $CZZ^\top C^\top$ has the desired Wishart distribution in the conventional scale notation. Reusing $U_i$ and the normal variates across generating parameters can reduce variability in comparisons. The sample fit and every bootstrap fit estimate both parameters, even when a generating parameter is known in simulation.

Under a null with a continuous statistic and exact simulation, the `oracle` ranks are uniform on the attainable grid by exchangeability conditional on the chosen nodes. The `oracle_shape` arm changes only the generating shape relative to `main`. Under an identity-scale null, `oracle_shape` and `oracle` differ only by a scalar that cancels on standardization. The fitted scale can change paired statistics because a finite set of nodes need not be rotation invariant. A change in individual decisions need not imply a change in marginal rejection rates.

## Reading the output

- `sensitivity_summary` groups by design setting and change. Rates, differences and interval endpoints are fractions. The pointwise 95% Clopper–Pearson interval for the 5% rejection frequency uses valid outer trials. `grid_ref_05` is the attainable reference level. For a null case, `grid_D` is the largest absolute discrepancy between the empirical p-value distribution and discrete uniform ranks.
- `flip_rate_05` is the fraction of matched decisions that differ. `gain_rate_05` counts changes from nonrejection to rejection and `loss_rate_05` counts the opposite changes. Their difference is `paired_delta_05`. An increase is extra power against an alternative but extra rejection under a null. `paired_mcse` uses the standard deviation of the signed decision differences divided by the square root of the number of pairs. `flip_mcse` applies the same calculation to the disagreement indicator.
- `mean_abs_p_change` and `p95_abs_change` describe the magnitude of paired p-value changes. `mean_p_change` retains the sign. Check `attempted`, `valid`, `missing`, `failures` and `paired` before interpreting these summaries. Numerically unreliable cases are recorded without replacing the data. A whole missing case has no summary row. Compare the output with the planned settings.
- The paired experiment estimates the effect of the finite choices studied. Extending a grid to 512 points or a bootstrap to 1,999 draws does not supply an exact continuous-integral or infinite-bootstrap reference.

## Exploratory weight selection

The fixed primary procedure is unaffected by this exercise. For each dimension, consider all six combinations of $\beta=c(m+1)/2$, $c\in\{1,2\}$, and mean trace $\mu\in\{0.75,1.25,1.75\}$. Then $a=m\beta/\mu$. The primary weight appears as `main`. The other names indicate the multiplier and mean trace, so `beta2_mu075` means $c=2$ and $\mu=0.75$. Each multiplier uses its own independent grid rescaled across trace values.

1. Even replicate seeds are development trials and odd seeds are validation trials. The allocation is fixed in advance. The tables `sensitivity_weight_cases` and `sensitivity_weights` show the fold results and development scores.
2. Eligibility requires each development null rejection frequency to lie within three percentage points of 5%. Rank eligible weights by average development power, giving equal weight to each alternative and local setting. Stress settings are excluded. Ties favor the primary weight, then alphabetical order. The three-point tolerance is an exploratory screening choice.
3. Evaluate **one** nominated candidate on the held-out trials. The validation score is the average power over the same settings. `validation_gain` subtracts the primary weight's power on the paired validation samples. Its Monte Carlo error combines the paired variances for independent settings. The development choice does not use the held-out power.
4. The `sensitivity_selection` table combines Bonferroni-adjusted Clopper–Pearson intervals for validation size over all evaluated null cases. The confidence level for each interval is $1-0.05/K$ for $K$ null settings. `lower_size` is the smallest lower endpoint, and `upper_size` is the largest upper endpoint. `SIZE_WITHIN_MARGIN` requires every interval to lie inside [2%, 8%]. `SIZE_OUTSIDE_MARGIN` means at least one interval is disjoint from this range. Other outcomes give `SIZE_INCONCLUSIVE`.
5. `NO_DATA`, `INCOMPLETE`, `TOO_FEW_TRIALS` or `NO_ELIGIBLE_WEIGHT` withhold nomination. Selection requires a complete plan of paired candidate rows, at least 200 trials per fold and setting, and production mode. These checks concern feasibility of the weight exercise. They do not establish that the selected weight is optimal for other alternatives, other dimensions or a particular research dataset.

No part of this split authorizes choosing the most favorable p-value on a new dataset. A sample-dependent choice would require its own calibration.
)---",file.path(out,"notes","sensitivity.md"),useBytes=TRUE)
  writeLines(r"---(
# Exploratory power at a matched 5% size

Read this comparison alongside the unadjusted power and null size in `main_summary` and `paired`. The question is whether observed power differences persist after **each method** uses a rejection rule calibrated on an independent null sample. The simulation knows which null parameter values to use. This exercise cannot supply a critical value for an arbitrary real dataset.

Each fixed or local alternative contributes four rows, one each for Hankel–Stein (`HS`), direct Hankel, Laplace and the second-moment test. The `null_id` points to the Wishart reference with matching dimension, sample size, baseline shape and scale. That reference need not represent the closest Wishart fit to the alternative. Stress experiments are excluded. All probabilities, rates, errors and differences are fractions.

## How to read one row

1. Compare `null_nominal_rate` with 0.05 to see how often the original procedure rejects under its matched null. Compare `nominal_rate` with `adjusted_power` to see how much the adjustment changes alternative rejection. A positive `adjusted_minus_nominal` means power rises after calibration.
2. Inspect `cutoff` and `boundary_probability`. For example, a cutoff of 0.04 and boundary probability of 0.6 give weight 1 below 0.04, weight 0.6 at 0.04 and weight 0 above it. The average weight among alternative samples estimates the expected power of that randomized rule. No extra coin flips enter the calculation.
3. Check `null_heldout_rate`, the average null rejection weight when each integration grid in turn is held out of calibration and used for validation. The training folds overlap. This is a diagnostic for transfer to fresh grids. The full training sample always gives exactly 5% by construction.
4. On each comparison row, `hs_minus_method` is the adjusted Hankel–Stein power minus the other adjusted power. Positive values favor Hankel–Stein. Inspect the paired uncertainty in `diff_low` and `diff_high`. The HS row leaves its self-comparison blank.

## Calibration and uncertainty

With M = B + 1, the code bins the observed p-values at integer ranks 1 through M. Among N matched null datasets, choose the smallest observed rank whose cumulative count reaches N/20. Let b equal the number strictly below it and a equal the number at it. The cutoff is that rank divided by M. The weight at equality is (N/20 − b)/a. The columns `null_below` and `null_at_cutoff` contain b and a. Only the matched null determines the weights. All alternative draws remain available for evaluation. Several alternatives may share the same null calibration and consequently have correlated estimates.

The two independent samples have separate delete-one-grid jackknives. Each null deletion recomputes the quantile and boundary weight on the remaining grids and rescores the entire alternative sample. Each alternative deletion keeps the full null calibration and rescores the remaining alternative grids. For G grids and delete-one estimates u, the variance contribution is (G − 1)/G times the sum of squared deviations from their mean. The square roots are `se_null` and `se_alternative`. The square root of the summed variances is `jackknife_se`. The paired calculation deletes the same grid across methods within each sample and uses the resulting differences to obtain `diff_jackknife_se`.

The approximate pointwise 95% intervals use a Student t multiplier with one less than the smaller grid count in degrees of freedom. Power intervals (`ci_low`, `ci_high`) stay in [0,1] and difference intervals in [−1,1]. They are exploratory, with no multiplicity correction. Small numbers of grids, rare outcomes and discrete cutoff changes can impair jackknife accuracy. Compare `cutoff_delete_min` and `cutoff_delete_max` to see how much the cutoff moved across null deletions. A zero or numerically negligible standard error leaves the interval blank. Identical observed decisions cannot establish zero population uncertainty.

## Missing data and technical runs

- `exploratory` means both samples were complete and passed the grid and reference count screens. It carries no guarantee of calibration.
- `technical_only` applies with fewer than five grids in either sample or fewer than 400 null draws, which give fewer than 20 expected rejections at 5%. Smoke and pilot runs fall here. Intervals are suppressed.
- `incomplete_null`, `incomplete_alternative` and `incomplete_both` withhold comparisons after any missing or invalid paired row. Compare `valid` with `reps` and `null_valid` with `null_reps`.
- `missing_reference`, `mismatched_reference` and `insufficient_grids` withhold results when no matched independent null exists or either sample has fewer than two grids.

The reducer uses the outer trial rows with the same validation errors as the main analysis. It retains the paired structure throughout, without reading the per-dataset bootstrap arrays.
)---",file.path(out,"notes","adjusted.md"),useBytes=TRUE)
  writeLines(r"---(
# Independent checks of the limiting distributions

These auxiliary runs answer three questions from Sections 6, 8 and 9. How quickly does the fitted quadratic statistic approach its null limit? How accurately does the Gaussian shift predict local power? Do plug-in confidence intervals for a positive discrepancy cover their target?

## Scope and design

All comparisons are conditional on a fixed set of transform nodes. The estimand here is the **finite-grid discrepancy**. Integrating over the whole cone entails a separate approximation error. The cutoff comes from the theoretical covariance at the known base point. The main bootstrap experiments recalibrate on every dataset. Consequently the two experiments can give different rejection rates.

For each dimension 2 and 3, the base Wishart shape is 5 and the precision is the identity. This is scale I/2 in the conventional parameterization. Each production setting uses 2,000 fresh samples at each of n = 30, 100 and 500. Quick mode exercises the code at much smaller counts. Its output does not support inference.

The diagnostic uses L = 16 equal-weight nodes. Each node starts as an independent Wishart matrix of shape β = (m + 1)/2 and precision aI with a = mβ/1.25. Its normalized direction is retained. The trace is replaced by a midpoint quantile of the Gamma(mβ, rate a) distribution, one per stratum. This deterministic radial stratification avoids random extreme traces in the reference calculation. The grid and weight parameters appear in `limit_nodes`. The finite-dimensional process vector is scaled by 1/√L, so its squared Euclidean norm equals the quadrature statistic exactly.

## Section 6 and Section 8

The analytical covariance uses the Weber product integral, the matrix-score subtraction and the profiled shape subtraction. A separate monomial recurrence through degree 30 computes the reference, independent of the production kernel's elementary symmetric recurrence. The recurrence follows the matrix Bessel and Kummer equations described in `R/theory.R`. The degree-one terms cancel algebraically. The last five degrees are checked as a numerical diagnostic, without claiming a certified remainder. A materially negative eigenvalue or a failed reference check raises an error.

The eigensystem is that of the **projected** kernel matrix divided by L. With eigenvalues λ and mean coordinates μ, the quadratic limit is the sum of (√λ Z + μ)² over independent standard normal coordinates. Its order-k cumulant is

$$
2^{k-1}(k-1)!\sum_j\left(\lambda_j^k+k\lambda_j^{k-1}\mu_j^2\right).
$$

The third and fourth sample cumulants use plug-in central moments. Their finite-sample bias and high variance warrant caution. The null critical value is the empirical 95th percentile of 200,000 Gaussian draws. A separate 200,000 draws approximate the shifted power. The same cutoff is used for all sample sizes.

- **Null** generates observations at the base point. The target rejection probability is 0.05.
- **Tangent** uses shape 5 + 2/√n at the same precision. This path remains within the family. The efficient projection predicts no first-order shift. Any finite-n change also reflects the use of the base-point cutoff.
- **Local** replaces each observation by ρ times a base draw with probability 2/√n, where ρ = 1.55. For base density p and scaled density q, the direction is h = 2(q/p − 1). Its square is integrable under p because ρ is below 2. The model is the same shrinking scale mixture as multiplying selected observations in place.

Let t be the trace of node T, let b(T) be the profiled shape covariance from Section 6, and let κ be the profile information at shape 5. For one scaled observation the expected shape score equals m log ρ and the expected precision score equals α(1 − ρ)I. Thus the local shift on the scaled grid is

$$
\frac{2}{\sqrt L}\left[(1-\rho)t(e^{-\rho t}-e^{-t})-
 b(T)\frac{m(\log\rho+1-\rho)}{\kappa}\right].
$$

The local-power comparison includes simulation uncertainty both in the cutoff and in the shifted Gaussian reference. A 97.5% order-statistic interval brackets the true cutoff. Two one-sided 98.75% binomial limits at the endpoints use independent shifted draws relative to the calibration sample. The union bound gives at least 95% coverage for the Gaussian power reference. For the null and tangent paths the reference band instead uses the beta distribution of the achieved null tail probability at the simulated cutoff. Neither band includes possible approximation errors in the analytic inputs.

## Section 9

The fixed alternative is diagonal and positive definite. Its diagonal entries are independent copies of α(1 + sD), where D equals −1 with probability 2/3 and 2 with probability 1/3. The positive root s in (0,1) solves

$$
\{2\log(1-s)+\log(1+2s)\}/3=\psi_m(\alpha)/m-\log\alpha.
$$

The mean is αI and the mean log determinant is ψₘ(α). Hence the pseudo-true shape equals 5 and the precision equals I. This non-Wishart law is supported on just 2ᵐ matrices. Summation over the support gives the population grid distance without an additional Monte Carlo centering approximation.

Each dataset is refitted by the full estimator. For the variance estimate the sample weights are relative frequencies on the same finite support. The calculation uses profiled shape and log diagonal precision influences. The omitted off-diagonal precision influences vanish on diagonal data. For support rows x, component means M and mean log determinant A, the influence coordinates are

$$
\ell_\alpha=\{\log|x|-A-\sum_j(x_j/M_j-1)\}/\kappa_\alpha,\qquad
\ell_{\log\Omega_j}=\ell_\alpha/\alpha-(x_j/M_j-1).
$$

The algorithm differentiates the feature mean by centered differences in shape and log precision, holding the outer discrepancy fixed. The step is 10⁻⁴. Halving it checks the population standard deviation. The distance influence has the **plus** estimation correction in Section 9. The reported confidence interval uses the plug-in standard deviation divided by √n and the standard normal 97.5th percentile. A zero or invalid variance counts as failure of interval coverage. Studentized summaries require a positive finite standard deviation. Active shape limits may impair the approximation and their frequency is retained.

## Tables

- `limit_summary` gives observed probabilities and pointwise 95% Clopper–Pearson intervals. For fixed alternatives it reports 95% interval coverage, the empirical standard deviation on the √n scale relative to the theoretical standard deviation, and the bias on the same standardized scale. Other rows use the theoretical 5% critical value. The covariance error is the Frobenius norm of the discrepancy divided by the norm of the projected covariance. Mean error is divided by the limiting root mean square of centered fluctuations.
- `limit_reference` supplies the cutoff, shifted power, fixed-law parameters, distance, standard deviation and numerical diagnostics.
- `limit_spectrum` and `limit_covariance` compare empirical and projected limits. Empirical eigenvalues are ordered by size. The shift coordinates use the theoretical eigenbasis.
- `limit_moments` compares finite-sample and reference cumulants, quantiles and fixed-distance studentization. Oracle coverage uses the population standard deviation and helps separate variance-estimation effects from finite-sample bias.
- `limit_nodes` records all coordinates and their reference shifts.

Look for changes with n and for discrepancies large relative to simulation uncertainty. Samples share the Gaussian reference and the grid. Finite-n discrepancies, especially under slowly shrinking alternatives, do not by themselves refute convergence. These experiments probe specific paths and a single grid per dimension.
)---",file.path(out,"notes","limits.md"),useBytes=TRUE)
  writeLines(r"---(
# Comparison with the known-shape Wishart Hankel test

This separate experiment assesses what changes when the statistic uses a Stein derivative, retains eigenvector information, or estimates the shape. It uses an independently generated reference sample from a specified Wishart distribution for every method. The results describe the statistics under oracle calibration at one true shape and scale. Use the main fitted-bootstrap study for practical size and power.

## Shared design

The production experiment takes 40 observations per dataset in dimension two. The baseline shape is 4 and the conventional scale is the identity. A single set of 64 integration nodes is shared by every method and dataset. Each of the four scenarios uses 1,500 fresh datasets. The calibration sample comprises another 4,999 independent null datasets. Quick mode uses eight nodes, eight datasets per scenario and 99 reference datasets to check execution.

| Method | Shape in the statistic | Feature |
|---|---|---|
| HR_known | Given | Orthogonally averaged Hankel discrepancy of Hadjicosta and Richards, Section 3, approximated with common integration nodes |
| SH_known | Given | Full Hankel–Stein feature |
| SH_fitted | Estimated | Full Hankel–Stein feature |
| SO_fitted | Estimated | Orthogonally averaged Hankel–Stein feature |

All four procedures estimate the matrix parameter from the sample mean. Each statistic integrates the squared empirical mean multiplied by the sample size. The two fitted-order methods use the usual safeguarded likelihood estimate. Their tuning weight in this experiment was fixed using the baseline shape for comparability.

With $M$ denoting the sample mean, set $H_i=M^{-1/2}X_i M^{-1/2}$. The [known-shape test](https://doi.org/10.1007/s10463-019-00737-z) evaluates an orbital transform of $H_i$ at $T$ drawn from the precision-form $W_2(\alpha,I)$ weight. For implementation, $U=T/\alpha$ has distribution $W_2(\alpha,\alpha I)$. The orbital kernel evaluated at $(U,\alpha H_i)$ has the same matrix product. Its target is $\exp(-\operatorname{tr}U)$. For all Stein statistics the nodes are $U$, the residuals are $a H_i$ for the chosen order $a$, and the target is zero.

The scenarios are the matched null, a symmetric Wishart mixture with first-pair correlation $\pm0.68$, eigenvalues from the null randomly assigned to diagonal positions, and contamination by multiplying each observation independently by four with probability 0.08. The diagonal scenario preserves the population standardized spectrum, so it specifically tests the importance of retaining orientation. Fitted standardization can still affect finite-sample behavior.

## Numerical and statistical details

In two dimensions, write $d(A)$ for the distance between the eigenvalues. Under Haar conjugation by $O$,

$$
\operatorname{tr}(U O H_i O^\top)
= \tfrac12\operatorname{tr}(U)\operatorname{tr}(H_i)
+ \tfrac12 d(U)d(H_i)\cos\theta
$$

in distribution for a uniform angle $\theta$. The determinant stays fixed. The integrand truncated at homogeneous degree $D$ is a polynomial of degree at most $D$ in $\cos\theta$. A Gauss–Chebyshev rule of order $q=\max(16,\lceil(D+1)/2\rceil)$ therefore integrates that polynomial exactly in exact arithmetic. The degree is selected using the largest possible trace across rotations. The code repeats the angular calculation at $2q$ for the first eight samples from the reference and each trial setting, or the first one in quick mode. This tests angular integration separately from finite-node error in the Wishart weight.

The output list includes `summary`, `paired`, `reference`, `trials`, `quadrature` and `nodes`. For each trial, the p-value counts the independent null statistics at least as large as the observed statistic, adds one, and divides by the valid bank size plus one. For continuous null statistics the calibration is exact on the attainable grid when averaged over independent reference banks. All trials here share one bank. The binomial intervals for rejection rates and Monte Carlo standard errors for paired differences condition on that bank and the chosen grid.

If the bank contains $B$ valid samples and $k=\lfloor\gamma(B+1)\rfloor>0$, the critical value is the $k$th largest reference statistic and rejection requires strict exceedance. Under a continuous null with no failed draws, variation in the true conditional null rejection probability over banks has distribution $\mathrm{Beta}(k,B+1-k)$. The `reference_size_low` and `reference_size_high` columns give its 2.5% and 97.5% quantiles. These are reference values for calibration uncertainty. They do not cover uncertainty in power.

For each ordered contrast reported, `rate_diff` is the rejection fraction for method 1 minus that for method 2. The columns `gain` and `loss` count the discordant decisions. Failed samples are excluded jointly across methods and recorded in the raw tables. The columns `rate_min` and `rate_max` bound rejection rates if all failed trial datasets were accepted or rejected. A failed reference sample can also distort the threshold.
)---",file.path(out,"notes","orbital.md"),useBytes=TRUE)
  writeLines(r"---(
# Evaluating the full Hankel–Stein feature in dimensions two and three

This note derives a recurrence for the matrix Bessel series in Section 11 of the manuscript. It uses the Bessel equation in Section 3 and the matrix-ball representation in Section 6. The computation retains the relative orientations of the two matrices.

Let $Y$ denote one standardized observation, $T$ an integration node, and $Z=T^{1/2}YT^{1/2}$. Write $\tau=\operatorname{tr}T$ and denote the elementary symmetric polynomials of the eigenvalues of $Z$ by

$$
 e_1=\operatorname{tr}(TY),\qquad
 e_2=\tfrac12\bigl(e_1^2-\operatorname{tr}((TY)^2)\bigr),\qquad
 e_3=\det(T)\det(Y)\quad(m=3).
$$

For $m=2$, use $e_2=\det(T)\det(Y)$ and set $e_3=0$. The formulas below use $b=\alpha-1/2$, $c=\alpha-1$, and the rising factorial $(a)_j=a(a+1)\cdots(a+j-1)$, with $(a)_0=1$. The test assumes $\alpha>m-1/2$.

## Homogeneous expansion

For $k\geq 0$, put

$$
 A_k(Z)=\sum_{u+2v+3w=k}
 \frac{(k+2\alpha-2)_w\,e_1^u e_2^v e_3^w}
 {(\alpha)_k(b)_{v+2w}(c)_w\,u!\,v!\,w!}.
$$

The indices are nonnegative integers. In dimension two keep only $w=0$. Each $A_k$ is nonnegative on the positive semidefinite cone. Since $Z$ scales linearly under $T\mapsto sT$, the radial derivative multiplies its degree-$k$ term by $k$. Consequently

$$
 j_\alpha(T,Y)={}_0F_1(\alpha;-Z)=\sum_{k\geq0}(-1)^k A_k(Z),
 \qquad
 \Psi_\alpha(Y,T)=\sum_{k\geq0}(-1)^k(k+\tau)A_k(Z).
$$

Useful checks are $A_0=1$, $A_1=e_1/\alpha$, and $A_2=(e_1^2/2+e_2/b)/(\alpha)_2$. When $Z$ has rank one, $A_k=e_1^k/\{k!(\alpha)_k\}$, the scalar Bessel series.

## Derivation

Write $f(z_1,\ldots,z_m)={}_0F_1(\alpha;-\operatorname{diag}(z_i))$ and let $f_i,f_{ii}$ be its partial derivatives. Take diagonal $T,Y$ with $t_i y_i=z_i>0$ and initially assume distinct $z_i$. In the manuscript's symmetric-gradient convention, the Bessel equation gives

$$
 z_i f_{ii}+\alpha f_i+
 \frac12\sum_{j\ne i}z_j\frac{f_i-f_j}{z_i-z_j}=-f.
 \tag{1}
$$

Indeed, an off-diagonal perturbation $y_{ij}=y_{ji}=s$ produces second derivative $2t_it_j(f_i-f_j)/(z_i-z_j)$ at zero, as follows from the eigenvalues of the affected two-by-two block. Each of the two symmetric derivatives contributes a factor $1/2$. Collecting the coefficients of $t_i$ in the trace equation gives (1), since the $t_i$ can vary independently with the $z_i$ held fixed.

Pass to $F(e_1,e_2,e_3)=f(z_1,z_2,z_3)$ degree by degree in the symmetric Taylor series. Now $F_r,F_{rs}$ denote derivatives in the elementary symmetric variables. Set $z=z_i$, $p=e_1-z$, $q=e_2-zp$. Then $f_i=F_1+pF_2+qF_3$, with $p,q$ independent of $z_i$. The divided-difference sum in (1), including its factor $1/2$, equals $-pF_2/2-qF_3$. Using $zq=e_3$ and $zp^2=e_2p-e_1q+e_3$, the coefficients of $1,p,q$ in (1) give

$$
\begin{aligned}
 e_1F_{11}+2e_2F_{12}+2e_3F_{13}+e_3F_{22}+\alpha F_1&=-F,\\
 -F_{11}+e_2F_{22}+2e_3F_{23}+bF_2&=0,\\
 -2F_{12}-e_1F_{22}+e_3F_{33}+cF_3&=0.
\end{aligned}
$$

These three coefficients are determined uniquely because $1,p,q$ are polynomials in $z$ of successive degrees zero, one and two, evaluated at three distinct points. In dimension two the first two equations apply with every term involving $e_3$ removed. The polynomial identities extend to repeated eigenvalues by continuity.

Let $d_{uvw}$ be the coefficient of $e_1^u e_2^v e_3^w$ in $F$. The first equation on $e_2=e_3=0$ and $F(0)=1$ give $d_{k00}=(-1)^k/\{k!(\alpha)_k\}$. The second gives

$$
 d_{uvw}=\frac{(u+2v)!}{u!\,v!\,(b+2w)_v}\, d_{u+2v,0,w}.
$$

For $w\geq1$, take the coefficient of $e_1^u e_3^{w-1}$ in the last equation. This yields

$$
 w(c+w-1)d_{u,0,w}=2(u+1)d_{u+1,1,w-1}+2d_{u-1,2,w-1},
$$

where negative indices contribute zero. Substitution of the second equation's coefficient formula, with $k=u+3w$, gives

$$
 d_{u,0,w}=\frac{(u+3)!}{u!}
 \frac{k+2\alpha+w-3}{w(c+w-1)(b+2w-2)(b+2w-1)}
 d_{u+3,0,w-1}.
$$

Iteration at fixed $k$ gives exactly the stated signed coefficients of $A_k$.

## Fast recurrence

For fixed $w$, let $h=b+2w$. Define $B_r$ by the ordinary scalar generating series

$$
 \sum_{r\geq0} B_r t^r
 =\exp(e_1t)\,{}_0F_1(h;e_2t^2).
$$

The scalar differential equation for ${}_0F_1$ gives $B_0=1$, $B_1=e_1$ and, for $r\geq2$,

$$
 B_r=\frac{(2r+2h-3)e_1 B_{r-1}
                  +(4e_2-e_1^2) B_{r-2}}{r(r+2h-2)}.
$$

Indeed $G(t)={}_0F_1(h;e_2t^2)$ satisfies $tG''+(2h-1)G'-4e_2tG=0$. Substitute $G(t)=\exp(-e_1t)\sum_r B_r t^r$ and equate coefficients. For $k=r+3w$, the contribution to $A_k$ from this $w$ is

$$
 B_r\,e_3^w\,
 \frac{(k+2\alpha-2)_w}{(\alpha)_k(b)_{2w}(c)_w\,w!}.
$$

Truncation at degree $D$ requires $O(D)$ arithmetic per observation and node in dimension two and $O(D^2)$ in dimension three. A direct sum of the original monomials gives an independent check on the recurrence.

## Absolute truncation error

For $Z=V^{\mathsf T}V$, the matrix-ball formula gives $j_\alpha=\mathbb E[\cos(2s)]$, with $s=\operatorname{tr}(V^{\mathsf T}B)$ and $B$ distributed as in Section 6. The radial derivative equals $-\mathbb E[s\sin(2s)]$. Expansion after radial scaling gives $A_k=\mathbb E[(2s)^{2k}]/(2k)!$. Denote the partial sums through $k=D$ by the subscript $D$. Taylor's theorem for cosine through order $2D+1$ and sine through order $2D$ gives

$$
 |j_\alpha-j_{\alpha,D}|\le A_{D+1},\qquad
 |\Psi_\alpha-\Psi_{\alpha,D}|\le(D+1+\tau) A_{D+1}.
$$

One may bound $A_k$ before evaluating the recurrence. With $k=mq+r$, $0\le r<m$, take $\lambda_i=q+\mathbf 1\{i\le r\}$. Then

$$
 A_k\le
 \frac{e_1^k}{k!\prod_{i=1}^m(\alpha-(i-1)/2)_{\lambda_i}}.
$$

In fact, the zonal polynomials in the manuscript's normalization are nonnegative on the cone and sum to $e_1^k$ at degree $k$. The balanced partition $\lambda$ minimizes the generalized Pochhammer denominator. If the largest and smallest parts differ by at least two, moving one unit from the last largest part to the first smallest part decreases that denominator while preserving a partition.

These are exact-arithmetic bounds for each observation and node. They do not account for cancellation, floating-point roundoff, quadrature error, or uncertainty due to finitely many bootstrap draws.
)---",file.path(out,"notes","kernel_formula.md"),useBytes=TRUE)
  writeLines(r"---(
# Running and interpreting this study

Submit from the shared directory containing the R file, the .tmpl file and job_script.sh with the command **sbatch job_script.sh**. The allocation contains 20 node-level supervisors, each using 64 single-threaded R workers. All results are under results/hs_ultimate. The cluster script supplies R 4.3.1 from StdEnv/2023. Batchtools can use the template separately. Inside this job, srun invokes the template directly, without submitting other jobs. The R code compiles the embedded C accelerator once and checks it against the reference implementation. A compiler failure switches to the slower R code. Check environment.txt, build/compile.log and report/provenance.txt.

## Hardware calibration

The target is about seven elapsed hours from allocation, excluding queue time. Each of the 1,280 slots warms up, then times three independent 199-resample primary trials at L=256 and a paired sensitivity trial with one tenth of the bootstrap stream. These probes have separate random seeds. None of their p-values, estimates or decisions enter the study. Incomplete timing paths cannot supply a valid cost. At least 95% of probes must complete with usable times, with at least three per setting. A failure stops planning, with a diagnostic in the job log.

The planner scales the observed times to full streams, estimates setting costs and relative node times by repeated medians, and sets aside 25 minutes for startup and reporting. It includes 4% extra time for other overhead. A common multiplier is applied to the reference counts, rounded in increments of 0.02 and bounded between 0.5 and 4.5. Counts are balanced over 20 independent quadrature grids per setting. The paired exercise starts from 2,000 trials per setting and uses the same multiplier. This rule preserves the planned relative precision across settings. Once generated, the plan is immutable. Heavy tasks are assigned first to the least loaded slots, using measured node speeds. The example count at multiplier 2 is 1,920,000 primary datasets, with 1,918,080,000 bootstrap refits, plus 64,000 paired datasets.

Read workload.csv for the chosen multiplier, elapsed time estimate and uncompressed bootstrap payload. The measured speed and the storage performance can change during a run. The 12-hour Slurm request is a safety limit. Dispatch winds down 45 minutes before the allocation expires. Queue delays, disk quotas, slower storage, long-running batches and node failure can prevent completion. The two-page report distinguishes missing computations from invalid statistical trials. On timeout, resubmit the same script in the same directory. Completed batches are verified and reused. The R command at the top of the source can also rebuild the report in a compute session.

## Files and units

The 20 node logs for each phase are written under the submission directory. The results directory contains benchmark.csv, workload.csv, unit_cost.csv, allocation.csv, jobs.csv and the frozen plan.rds. Compression is lossless. Each primary bootstrap archive preserves the statistics on all draws. Archive size varies. Plan for 300 GiB of shared storage and about 250,000 free file entries. Keep results outside any Git commit.

Start with report/SUMMARY.pdf or report/SUMMARY.txt. Read study.pdf and estimates.pdf for the plots. The tables directory contains CSV summaries. The data directory contains RDS tables, primary trials and paired perturbations. Four LaTeX tables are in analysis_tables.tex. Every completed report replaces the current report directory and preserves any earlier snapshot with a different name. Validate the report timestamp and the number of batches before drawing conclusions.

The three predeclared size margins are 0.5-1.5%, 4-6% and 8.5-11.5%. The scientific conclusions are limited to the finite-grid procedure in the simulated settings. Size qualification is pointwise. See analysis.md and the mathematical notes for the assumptions and interpretation.
)---",file.path(out,"notes","runtime.md"),useBytes=TRUE)
}

# ============================================================================
# Driver
# ============================================================================
# Command interface ---------------------------------------------------------
hs_cli <- function(args=commandArgs(trailingOnly=TRUE)) {
  options(warn=1,stringsAsFactors=FALSE)
  Sys.setenv(OPENBLAS_NUM_THREADS=1,OMP_NUM_THREADS=1,MKL_NUM_THREADS=1,
             VECLIB_MAXIMUM_THREADS=1,BLIS_NUM_THREADS=1,OMP_THREAD_LIMIT=1)
  if(length(args)<3L) stop("From the shared study directory use sbatch job_script.sh")
  action <- args[1]; profile <- args[2]; run <- args[3]
  num <- function(i) {
    stopifnot(length(args)>=i,grepl("^[0-9]+$",args[i]))
    as.integer(args[i])
  }
  stopifnot(profile %in% c("smoke","pilot","production"),
      grepl("^[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}$",run))
  out <- file.path(getwd(),"results",run)
  if(action=="prepare") {
    hs_prepare(out,profile,num(4),num(5))
  } else if(action=="benchmark") {
    hs_benchmark(out,profile,num(4),num(5))
  } else if(action=="plan") {
    hs_plan(out,profile)
  } else if(action=="node") {
    if(!hs_node(out,profile,num(4),num(5))) quit(status=75)
  } else if(action=="report") {
    if(!hs_report(out,profile)) quit(status=75)
  } else if(action=="status") {
    if(!file.exists(file.path(out,"plan.rds"))) {
      cat("Plan not frozen yet. Timed nodes:",length(list.files(file.path(out,"benchmark"),
         pattern="^rank-[0-9]+[.]rds$")),"\n")
    } else {
      p <- hs_open(out,profile,FALSE)
      print(p$workload)
      j <- p$jobs
      j$found <- file.exists(hs_path(out,j))
      print(with(j,table(kind,found)))
      message("Only file presence checked. Report verifies the contents.")
    }
  } else if(action=="local") {
    if(profile=="production") stop("Use sbatch job_script.sh on the cluster for production.")
    w <- if(length(args)>=4L) num(4) else 2L
    hs_prepare(out,profile,1L,w)
    if(!file.exists(file.path(out,"plan.rds"))) {
      hs_benchmark(out,profile,0L,w)
      hs_plan(out,profile)
    }
    a <- hs_node(out,profile,0L,w)
    b <- hs_report(out,profile)
    if(!a || !b) quit(status=75)
  } else if(action=="replay") {
    hs_replay(out,profile,num(4),num(5))
  } else stop("Unknown command")
  invisible(NULL)
}
if (sys.nframe()==0L) hs_cli()
