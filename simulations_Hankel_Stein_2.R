#!/usr/bin/env Rscript
# Hankel-Stein | Second Narval study | independent, paired validation
# Submit with sbatch job_script_2.sh in a shared directory containing this file,
# batchtools.slurm_2.tmpl and job_script_2.sh. No downloads or contributed R packages.
# First run sources and bootstrap estimates (no runtime dependency):
# https://github.com/FredericOuimetMcGill/HankelSteinTest/tree/b0e1abad31e6bbb1761a57e482d5480d6f2214f9
#
# 1. Verify the reference R engine and the embedded native recurrence.
# 2. Time separate benchmark samples, train all three transforms fairly.
# 3. Freeze choices, re-time actual validation weights, lock replication counts.
# 4. Simulate independent validation, including calibration and oracle diagnostics.
# 5. Pack and verify compact batches across all nodes. A second distributed pass
#    evaluates the paired analyses. The host only merges summaries and renders.
#
# The large bootstrap matrices are temporary. Trial seeds, ranks, numerical
# diagnostics and refits remain in per-setting files. Replay uses the saved plan.
# All scientific outputs are rooted at results/hs_second. Re-submit identical
# scripts to resume. Do not mix source versions or simultaneous writers.
# Local end-to-end check (Linux with R and a C compiler):
#   Rscript --vanilla simulations_Hankel_Stein_2.R local smoke 2
#   Rscript --vanilla simulations_Hankel_Stein_2.R status smoke
#   Rscript --vanilla simulations_Hankel_Stein_2.R replay smoke 5 1
# For production choose the job script, never run the study on a login node.
# The original functions through verify_engine() are also a regression oracle.
# hs_profile() and study_grid() there refer to the original numerical checks.
# The new design and workload are defined by hs2_design() and hs2_plan().


# ========================= LIB =========================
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
# See the recurrence and numerical checks below.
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
degree_choice <- function(z, tr_max, alpha, m, tol, min_degree = 4L, cap = 144L) {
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
# Load the DLL separately in every R process, since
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
# ============================================================================
# Embedded accelerator. Built once inside the results directory.
# ============================================================================
hs_c_source <- r"---(
/*
 * Full Wishart matrix Bessel feature for m <= 3. 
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

enum { HS_DEG = 144, HS_WIDTH = 64, HS_LAYERS = HS_DEG/3 + 1 };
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


# ========================= BASELINE =========================
# --- Frozen study 1 contrasts, independent of all study 2 simulations ---
# https://github.com/FredericOuimetMcGill/HankelSteinTest/tree/b0e1abad31e6bbb1761a57e482d5480d6f2214f9/results_2026-12-16/tables
# SHA256 adjusted_power.csv 924dac44299dbe46c04852aa8a935dc05bfd3c55d3a6c20c285c457d9788bbd2
# SHA256 paired.csv 4ddac00ba7c0b7576399176d0dec05202f1819d89fccb037d460baaac602c9df
# SHA256 design.csv 1136e8f8c7791c90b324f4c385fd813e46cac5a3f22eef9eed92cbb7301c59cf
# Original fixed and local settings only. Columns 1:8 = study ID, scenario, m, n,
# alpha, scale, family, adjusted HS power. Each subsequent six-column block =
# both_sizes_equivalent, difference, hs_minus_method, diff_low, diff_high,
# adjusted_power (direct, Laplace, moment in that order). Gaps are proportions.
# Eligibility is the study 1 nominal 5% interval screen. Missing adjusted
# endpoints at the empirical ceiling must remain NA. No pooling across runs.
hs2_baseline <- function() {
  source_rows <- "8 directional 3 50 5 I alternative 0.99733547008547 1 0.00544444444444444 0.00590491452991448 -0.000733900249414833 0.0125437293092438 0.991430555555556 1 0.00244444444444444 0.00272435897435896 -0.000145274973570886 0.00559399292228882 0.994611111111111 1 -0.00277777777777778 -0.00266452991452992 -0.0076624456896151 0.00233338586055525 1
9 lognormal 3 50 5 I alternative 0.478983974358974 1 -0.100777777777778 -0.096599358974359 -0.104977226441792 -0.0882214915069257 0.575583333333333 1 -0.117 -0.113238247863248 -0.121856248865934 -0.104620246860562 0.592222222222222 1 -0.230888888888889 -0.227234846502704 -0.24006803430209 -0.214401658703318 0.706218820861678
10 local_scale 3 50 5 I local 0.628862179487179 1 -0.052 -0.0491517094017094 -0.0552311424070592 -0.0430722763963596 0.678013888888889 1 -0.0468888888888889 -0.0435267094017094 -0.0497140713777458 -0.0373393474256731 0.672388888888889 1 0.183444444444444 0.187031113727542 0.174754703939739 0.199307523515345 0.441831065759637
12 mixture 3 50 5 I alternative 0.993002136752137 1 0.00177777777777778 0.0026549145299144 0.000598542104898643 0.00471128695493015 0.990347222222222 1 0.00822222222222222 0.00883547008547003 0.00491702736185497 0.0127539128090851 0.984166666666667 1 -0.00711111111111111 -0.00699786324786333 -0.0111466860068362 -0.00284904048889042 1
81 mixture 3 25 5 I alternative 0.720997635933806 1 0.0307777777777778 0.033946524822695 0.0242548325925039 0.0436382170528861 0.687051111111111 1 0.065 0.0726501182033097 0.0595784426589054 0.085721793747714 0.648347517730496 1 -0.279111111111111 -0.279002364066194 -0.309716850036005 -0.248287878096383 1
82 mixture_weak 3 25 5 I alternative 0.0444728132387707 1 -0.00755555555555556 -0.00638718676122932 -0.0105014222364874 -0.00227295128597122 0.05086 1 -0.00822222222222222 -0.0068936170212766 -0.0105968505266312 -0.00319038351592203 0.0513664302600473 1 -0.175111111111111 -0.173505910165485 -0.182367272983421 -0.164644547347548 0.217978723404255
83 directional 3 25 5 I alternative 0.66203073286052 1 0.0794444444444444 0.0836662884160756 0.0711966521254485 0.0961359247067027 0.578364444444444 1 0.0825555555555555 0.0939078014184397 0.0755817275780822 0.112233875258797 0.56812293144208 1 -0.338111111111111 -0.33796926713948 -0.38665146301601 -0.28928707126295 1
84 directional_weak 3 25 5 I alternative 0.0598132387706856 1 -0.00188888888888889 -0.000893427895981083 -0.00397076420856236 0.0021839084166002 0.0607066666666667 1 -0.00344444444444444 -0.00181087470449173 -0.00498623731010728 0.00136448790112382 0.0616241134751773 1 -0.0483333333333333 -0.047338061465721 -0.0547601646447503 -0.0399159582866918 0.107151300236407
85 lognormal 3 25 5 I alternative 0.30793853427896 1 -0.0725555555555556 -0.0712459101654846 -0.0768203396193759 -0.0656714807115934 0.379184444444444 1 -0.0845555555555556 -0.0818085106382979 -0.0882143626579548 -0.075402658618641 0.389747044917258 1 -0.195 -0.193236406619385 -0.205295951673183 -0.181176861565588 0.501174940898345
86 inverse 3 25 5 I alternative 0.489860520094563 1 -0.115555555555556 -0.114452813238771 -0.12307280728465 -0.105832819192891 0.604313333333333 1 -0.122222222222222 -0.118737588652482 -0.126883106117185 -0.11059207118778 0.608598108747045 1 -0.304 -0.302751773049645 -0.315937637084507 -0.289565909014784 0.792612293144208
87 shape_mix 3 25 5 I alternative 0.0794822695035461 1 -0.00366666666666667 -0.002488841607565 -0.0058760123539172 0.000898329138787195 0.0819711111111111 1 -0.0148888888888889 -0.0127541371158392 -0.016429572193122 -0.00907870203855647 0.0922364066193853 1 -0.0503333333333333 -0.0495413711583925 -0.0585844053198761 -0.0404983369969088 0.129023640661939
88 contamination 3 25 5 I alternative 0.83368085106383 1 -0.0295555555555556 -0.0293013711583924 -0.0335277358929104 -0.0250750064238743 0.862982222222222 1 -0.0293333333333333 -0.0289834515366429 -0.0331011647826711 -0.0248657382906148 0.862664302600473 1 -0.0363333333333333 -0.0362505910165485 -0.0406627365508273 -0.0318384454822697 0.869931442080378
89 trace_fixed 3 25 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0.932888888888889 0.934397163120567 0.926202186224522 0.942592140016613 0.0656028368794326
90 local_scale 3 25 5 I local 0.475385342789598 1 -0.0346666666666667 -0.0332946572104019 -0.0383941215350684 -0.0281951928857354 0.50868 1 -0.0287777777777778 -0.0256973995271867 -0.03159728595695 -0.0197975130974235 0.501082742316785 1 0.209888888888889 0.211791962174941 0.198928020891323 0.224655903458559 0.263593380614657
91 local_weak 3 25 5 I local 0.183602836879433 1 -0.0372222222222222 -0.0358549408983452 -0.0407630781364258 -0.0309468036602645 0.219457777777778 1 -0.0355555555555556 -0.033338061465721 -0.0390129071760148 -0.0276632157554272 0.216940898345154 1 -0.00711111111111111 -0.0060354609929078 -0.0158074118960252 0.00373648991020958 0.18963829787234
92 local_corr 3 25 5 I local 0.0407990543735225 1 -0.00377777777777778 -0.00321650118203309 -0.00564480941088378 -0.000788192953182404 0.0440155555555556 1 -0.00466666666666667 -0.00367848699763594 -0.00599016710356931 -0.00136680689170257 0.0444775413711584 1 -0.0517777777777778 -0.0505224586288416 -0.0578360666760625 -0.0432088505816207 0.0913215130023641
93 mixture_weak 3 50 5 I alternative 0.073017094017094 1 -0.00633333333333333 -0.00445512820512819 -0.00829703641673776 -0.000613219993518633 0.0774722222222222 1 -0.00366666666666667 -0.00167735042735041 -0.00527598235342598 0.00192128149872515 0.0746944444444444 1 -0.423888888888889 -0.42086272457701 -0.436535993387592 -0.405189455766428 0.493879818594104
94 directional_weak 3 50 5 I alternative 0.0720694444444444 1 0.00155555555555556 0.00347222222222222 1.73958178024303e-05 0.00692704862664202 0.0685972222222222 1 0.002 0.00356944444444444 0.000960567338319348 0.00617832155056954 0.0685 1 -0.138222222222222 -0.135615362811791 -0.148085336154391 -0.123145389469192 0.207684807256236
95 inverse 3 50 5 I alternative 0.727461538461538 1 -0.106555555555556 -0.104816239316239 -0.11310406076233 -0.0965284178701488 0.832277777777778 1 -0.115 -0.112844017094017 -0.121255503546632 -0.104432530641403 0.840305555555556 1 -0.219777777777778 -0.218435286935287 -0.23036670229613 -0.206503871574444 0.945896825396826
96 shape_mix 3 50 5 I alternative 0.0991346153846154 1 -0.00322222222222222 -0.00079594017094016 -0.00583550014755439 0.00424361980567407 0.0999305555555556 1 -0.0204444444444444 -0.0174487179487179 -0.022546707484923 -0.0123507284125129 0.116583333333333 1 -0.0633333333333333 -0.060778083028083 -0.0691067074178167 -0.0524494586383493 0.159912698412698
97 contamination 3 50 5 I alternative 0.95633547008547 1 -0.0188888888888889 -0.0187756410256411 -0.0212777894173472 -0.016273492633935 0.975111111111111 1 -0.0186666666666667 -0.0184700854700856 -0.0208620441616823 -0.0160781267784889 0.974805555555556 1 -0.0232222222222222 -0.0231089743589744 -0.0252672288955948 -0.0209507198223541 0.979444444444444
98 trace_fixed 3 50 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0.256222222222222 0.261460317460317 0.245634526664682 0.277286108255953 0.738539682539683
99 local_weak 3 50 5 I local 0.185180555555556 1 -0.0443333333333333 -0.0424166666666667 -0.0478489159822458 -0.0369844173510875 0.227597222222222 1 -0.0418888888888889 -0.0398194444444445 -0.0455842108165287 -0.0340546780723603 0.225 1 -0.0184444444444444 -0.0169600340136054 -0.0241624982091513 -0.00975756981805961 0.202140589569161
100 local_corr 3 50 5 I local 0.0473461538461539 1 -0.00188888888888889 -0.000445512820512819 -0.00337360001223131 0.00248257437120568 0.0477916666666667 1 -0.00288888888888889 -0.000959401709401703 -0.00403006732191624 0.00211126390311283 0.0483055555555556 1 -0.0585555555555556 -0.0572524856096285 -0.0652404757610094 -0.0492644954582475 0.104598639455782
101 mixture 3 100 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
102 mixture_weak 3 100 5 I alternative 0.1116038647343 1 -0.00244444444444444 -0.00265618254702435 -0.00763968484344363 0.00232731974939494 0.114260047281324 1 0.000666666666666667 0.00304830917874396 -0.00238841953849825 0.00848503789598618 0.108555555555556 1 -0.752111111111111 -0.751701044826424 -0.764565187516728 -0.73883690213612 0.863304909560723
103 directional 3 100 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
104 directional_weak 3 100 5 I alternative 0.086975845410628 1 0.00444444444444444 0.00437064446500153 0.000583797669557833 0.00815749126044523 0.0826052009456265 1 0.00411111111111111 0.00475362318840579 0.00070143478465395 0.00880581159215763 0.0822222222222222 1 -0.370444444444444 -0.369509942703067 -0.383300458738001 -0.355719426668133 0.456485788113695
105 lognormal 3 100 5 I alternative 0.729888888888889 1 -0.0941111111111111 -0.0962813238770686 -0.104536926828901 -0.0880257209252358 0.826170212765957 1 -0.114 -0.115666666666667 -0.12378357186503 -0.107549761468303 0.845555555555556 1 -0.160444444444444 -0.164188630490956 -0.176416944507897 -0.151960316474016 0.894077519379845
106 inverse 3 100 5 I alternative 0.93336231884058 1 -0.0426666666666667 -0.0425667591736048 -0.0476340173203424 -0.0374995010268671 0.975929078014184 1 -0.0456666666666667 -0.0457487922705314 -0.0504799962721979 -0.041017588268865 0.979111111111111 1 -0.0631111111111111 -0.063635097180092 -0.0687353322735918 -0.0585348620865921 0.996997416020672
107 shape_mix 3 100 5 I alternative 0.129864734299517 1 -0.001 -0.00212344536951381 -0.00599394429259102 0.0017470535535634 0.131988179669031 1 -0.03 -0.0285797101449275 -0.0346801967071899 -0.0224792235826651 0.158444444444444 1 -0.0426666666666667 -0.0436003819795528 -0.0569718505240968 -0.0302289134350089 0.17346511627907
108 contamination 3 100 5 I alternative 0.997888888888889 1 -0.00155555555555556 -0.00155555555555553 -0.00257345669724303 -0.000537654413868031 0.999444444444444 1 -0.00155555555555556 -0.00155555555555553 -0.00257345669724303 -0.000537654413868031 0.999444444444444 1 -0.00188888888888889 -0.00188888888888883 -0.00297051165703495 -0.000807266120742705 0.999777777777778
109 trace_fixed 3 100 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
110 local_scale 3 100 5 I local 0.723937198067633 1 -0.0651111111111111 -0.064838215643951 -0.0703020779497815 -0.0593743533381204 0.788775413711584 1 -0.0585555555555556 -0.0576183574879227 -0.0624590774077205 -0.0527776375681248 0.781555555555556 1 0.121111111111111 0.121128412537917 0.109072772888126 0.133184052187708 0.602808785529716
111 local_weak 3 100 5 I local 0.169289855072464 1 -0.0541111111111111 -0.0533389865351012 -0.0592163708879132 -0.0474616021822893 0.222628841607565 1 -0.0498888888888889 -0.0487101449275362 -0.0542728882781565 -0.0431474015769159 0.218 1 -0.0391111111111111 -0.0398910234805078 -0.0519104053771781 -0.0278716415838375 0.209180878552972
112 local_corr 3 100 5 I local 0.0506280193236715 1 -0.00122222222222222 -0.00142635419878713 -0.00489583133502487 0.00204312293745061 0.0520543735224586 1 -0.00166666666666667 -0.000927536231884053 -0.00391250277657484 0.00205743031280674 0.0515555555555556 1 -0.0491111111111111 -0.0496717222783957 -0.0583204072059381 -0.0410230373508532 0.100299741602067
113 mixture 3 250 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
114 mixture_weak 3 250 5 I alternative 0.398813333333333 1 -0.0181111111111111 -0.0164141798941799 -0.0276062752956252 -0.00522208449273464 0.415227513227513 1 0.0124444444444444 0.012011746031746 -0.000619144812725406 0.0246426368762175 0.386801587301587 1 -0.599 -0.600742222222222 -0.633148609581784 -0.56833583486266 0.999555555555556
115 directional 3 250 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
116 directional_weak 3 250 5 I alternative 0.177435555555556 1 0.0238888888888889 0.0251498412698413 0.0160149400762662 0.0342847424634163 0.152285714285714 1 0.0264444444444444 0.025895873015873 0.0174777527124727 0.0343139933192733 0.151539682539683 1 -0.735777777777778 -0.73446188034188 -0.752981445339233 -0.715942315344528 0.911897435897436
117 lognormal 3 250 5 I alternative 0.979795555555556 1 -0.0135555555555556 -0.0135166137566137 -0.0159942368617903 -0.0110389906514371 0.993312169312169 1 -0.0152222222222222 -0.015291746031746 -0.0180957470422912 -0.0124877450212008 0.995087301587302 1 -0.0183333333333333 -0.0183753846153846 -0.0225450546196987 -0.0142057146110704 0.99817094017094
118 inverse 3 250 5 I alternative 0.999777777777778 1 -0.000222222222222222 -0.000222222222222235 -0.000542337321855894 9.7892877411424e-05 1 1 -0.000222222222222222 -0.000222222222222235 -0.000542337321855894 9.7892877411424e-05 1 1 -0.000222222222222222 -0.000222222222222235 -0.000542337321855894 9.7892877411424e-05 1
119 shape_mix 3 250 5 I alternative 0.224902222222222 1 0.00588888888888889 0.00688899470899468 -0.000549276257193312 0.0143272656751827 0.218013227513228 1 -0.0577777777777778 -0.057788253968254 -0.0661171932023479 -0.0494593147341601 0.282690476190476 1 -0.00733333333333333 -0.00350803418803419 -0.0202633226839693 0.013247254307901 0.228410256410256
120 contamination 3 250 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
121 trace_fixed 3 250 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
122 local_scale 3 250 5 I local 0.819706666666667 1 -0.0621111111111111 -0.0617880423280424 -0.0678431358097975 -0.0557329488462873 0.881494708994709 1 -0.0551111111111111 -0.0552060317460318 -0.0611004228668459 -0.0493116406252177 0.874912698412698 1 0.0753333333333333 0.0778348717948717 0.0663811728768741 0.0892885707128693 0.741871794871795
123 local_weak 3 250 5 I local 0.167937777777778 1 -0.0567777777777778 -0.0560966137566137 -0.0635783315661796 -0.0486148959470479 0.224034391534392 1 -0.0545555555555556 -0.054871746031746 -0.0620201066085264 -0.0477233854549656 0.222809523809524 1 -0.0275555555555556 -0.0242673504273504 -0.0353954833958686 -0.0131392174588322 0.192205128205128
124 local_corr 3 250 5 I local 0.0537377777777778 1 -0.00344444444444444 -0.00342095238095239 -0.00596721891111865 -0.000874685850786122 0.0571587301587302 1 -0.00311111111111111 -0.00338920634920635 -0.0057089065922985 -0.0010695061061142 0.0571269841269841 1 -0.0567777777777778 -0.0542707692307692 -0.0635350282117405 -0.0450065102497979 0.108008547008547
125 mixture 2 25 4 I alternative 0.789715555555556 0 0.0308888888888889 0.0380753439153438 0.0306429234756551 0.0455077643550326 0.751640211640212 0 0.218 0.237872418300654 0.223072072269619 0.252672764331688 0.551843137254902 0 -0.238 -0.207868571428572 -0.227433495090546 -0.188303647766597 0.997584126984127
126 mixture_weak 2 25 4 I alternative 0.0550355555555556 0 -0.0124444444444444 -0.0090931922398589 -0.0120943165116205 -0.00609206796809729 0.0641287477954145 0 -0.0104444444444444 -0.00306901960784314 -0.00612663353269081 -1.14056829954743e-05 0.0581045751633987 0 -0.147 -0.132177142857143 -0.144629236626365 -0.119725049087921 0.187212698412698
127 directional 2 25 4 I alternative 0.479306666666667 0 0.0647777777777778 0.078892204585538 0.0663572334703629 0.091427175700713 0.400414462081129 0 0.0815555555555556 0.11564 0.100767417929299 0.130512582070701 0.363666666666667 0 -0.561888888888889 -0.519140952380952 -0.550765870350955 -0.48751603441095 0.998447619047619
128 lognormal 2 25 4 I alternative 0.104573333333333 0 -0.085 -0.0835765784832452 -0.0876506249691719 -0.0795025319973184 0.188149911816578 0 -0.0856666666666667 -0.0771717647058824 -0.0812766795742834 -0.0730668498374813 0.181745098039216 0 -0.197888888888889 -0.181994920634921 -0.190991724687969 -0.172998116581872 0.286568253968254
129 inverse 2 25 4 I alternative 0.216 0 -0.179888888888889 -0.176160493827161 -0.185272969474725 -0.167048018179596 0.392160493827161 0 -0.177222222222222 -0.165045751633987 -0.174205480619625 -0.155886022648349 0.381045751633987 0 -0.386777777777778 -0.364238095238095 -0.382316930372807 -0.346159260103384 0.580238095238095
130 contamination 2 25 4 I alternative 0.560751111111111 0 -0.189555555555556 -0.178485220458554 -0.188383623792183 -0.168586817124925 0.739236331569665 0 -0.188222222222222 -0.174399215686274 -0.184595224090733 -0.164203207281816 0.735150326797386 0 -0.256888888888889 -0.239175873015873 -0.250829216050665 -0.227522529981081 0.799926984126984
131 local_scale 2 25 4 I local 0.137697777777778 0 -0.0396666666666667 -0.0347819400352734 -0.040184618863407 -0.0293792612071397 0.172479717813051 0 -0.0431111111111111 -0.0309950326797385 -0.0361950319487997 -0.0257950334106774 0.168692810457516 0 -0.0263333333333333 -0.00753714285714285 -0.0205650862586169 0.00549080054433114 0.145234920634921
132 mixture 2 100 4 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
133 mixture_weak 2 100 4 I alternative 0.168604444444444 1 -0.00644444444444444 -0.00117333333333333 -0.00750506965106773 0.00515840298440107 0.169777777777778 1 0.0168888888888889 0.0222733786848072 0.0162734267596691 0.0282733306099454 0.146331065759637 1 -0.611666666666667 -0.600906666666667 -0.6161623860915 -0.585650947241834 0.769511111111111
134 directional 2 100 4 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1
135 lognormal 2 100 4 I alternative 0.261822222222222 1 -0.196333333333333 -0.192844444444444 -0.201044626918602 -0.184644261970287 0.454666666666667 1 -0.19 -0.186046258503401 -0.194065517836863 -0.17802699916994 0.447868480725624 1 -0.349 -0.340666666666667 -0.3567787698099 -0.324554563523433 0.602488888888889
136 inverse 2 100 4 I alternative 0.638426666666667 1 -0.233888888888889 -0.226573333333333 -0.240831753082409 -0.212314913584258 0.865 1 -0.227777777777778 -0.220083537414966 -0.234313747481842 -0.20585332734809 0.858510204081633 1 -0.334666666666667 -0.325462222222222 -0.345330767171333 -0.305593677273112 0.963888888888889
137 contamination 2 100 4 I alternative 0.958715555555556 1 -0.034 -0.0328399999999999 -0.0362641498374554 -0.0294158501625444 0.991555555555556 1 -0.0338888888888889 -0.0327288888888888 -0.0360975815748213 -0.0293601962029563 0.991444444444444 1 -0.0395555555555556 -0.0383955555555554 -0.0432448780526153 -0.0335462330584955 0.997111111111111
138 local_scale 2 100 4 I local 0.208048888888889 1 -0.0975555555555556 -0.0952844444444444 -0.104692337625155 -0.0858765512637335 0.303333333333333 1 -0.0923333333333333 -0.0893524716553288 -0.0989075691343046 -0.079797374176353 0.297401360544218 1 -0.0982222222222222 -0.0895511111111111 -0.104121222903929 -0.0749809993182928 0.2976
139 directional 3 50 5 corr alternative 0.998955082742317 1 0.00522222222222222 0.00552831506554907 -0.000119940208215289 0.0111765703393134 0.993426767676768 1 0.00288888888888889 0.00401168651590178 -4.09195607441173e-05 0.00806429259254768 0.994943396226415 1 -0.000666666666666667 -0.00104491725768319 -0.00261565216036038 0.000525817644994008 1
140 mixture_weak 3 50 5 corr alternative 0.0681323877068558 1 -0.00444444444444444 -0.00257720825274017 -0.00613255038809686 0.00097813388261651 0.070709595959596 1 -0.00244444444444444 0.000824211606226852 -0.00214315481644522 0.00379157802889892 0.0673081761006289 1 -0.414888888888889 -0.412099935525467 -0.428995276992205 -0.395204594058729 0.480232323232323
141 lognormal 1 50 2 I alternative 0.252733333333333 0 0.001 0.00771313131313131 -0.00198153428698133 0.0174077969132439 0.245020202020202 0 -0.00333333333333333 0.0239873015873016 0.0135620951354892 0.0344125080391139 0.228746031746032 0 -0.0897777777777778 -0.0359232323232324 -0.0494023897556254 -0.0224440748908394 0.288656565656566
142 lognormal 1 250 2 I alternative 0.835383442265795 1 -0.00766666666666667 -0.0076344788811582 -0.0119105561128878 -0.00335840164942864 0.843017921146953 1 -0.0103333333333333 -0.00617211328976031 -0.0104667771793499 -0.00187744940017069 0.841555555555556 1 -0.00188888888888889 0.00722004357298478 0.00172730101962145 0.0127127861263481 0.82816339869281
156 copula_weak 3 25 5 I alternative 0.0544822695035461 1 -0.001 -0.000602174940898342 -0.0035714012049192 0.00236705132312251 0.0550844444444444 1 -0.00288888888888889 -0.000810874704491725 -0.00360036924421565 0.0019786198352322 0.0552931442080378 1 -0.00366666666666667 -0.00280614657210403 -0.00870562126991595 0.0030933281257079 0.0572884160756501
157 copula_weak 3 50 5 I alternative 0.0457884615384615 1 -0.00111111111111111 0.000635683760683764 -0.00288952695265395 0.00416089447402148 0.0451527777777778 1 -0.00133333333333333 0.000149572649572653 -0.00238963252701479 0.0026887778261601 0.0456388888888889 1 -0.0153333333333333 -0.0141435112506541 -0.0195773419786097 -0.00870968052269855 0.0599319727891156
158 copula_weak 3 100 5 I alternative 0.0503719806763285 1 -0.000444444444444444 -0.00141525336622469 -0.00472691276110891 0.00189640602865952 0.0517872340425532 1 -0.00133333333333333 -0.000961352657004838 -0.00381523682355157 0.0018925315095419 0.0513333333333333 1 -0.0117777777777778 -0.0128321536905966 -0.0193554216901497 -0.00630888569104343 0.0632041343669251
159 copula_weak 3 250 5 I alternative 0.0461777777777778 1 -0.00155555555555556 -0.000983597883597878 -0.00398871438141104 0.00202151861421528 0.0471613756613757 1 -0.00144444444444444 -0.00143333333333333 -0.00412973065055303 0.00126306398388638 0.0476111111111111 1 -0.0137777777777778 -0.012582905982906 -0.0197504453928749 -0.00541536657293702 0.0587606837606838
160 bartlett_skew 3 25 5 I alternative 0.066692671394799 1 -0.00655555555555556 -0.00568955082742317 -0.00849734865441345 -0.0028817530004329 0.0723822222222222 1 -0.00666666666666667 -0.00489598108747046 -0.00769964487440743 -0.00209231730053348 0.0715886524822695 1 -0.0355555555555556 -0.0346382978723404 -0.0434836528691029 -0.0257929428755779 0.101330969267139
161 bartlett_skew 3 50 5 I alternative 0.0739038461538462 1 -0.00955555555555555 -0.00779059829059829 -0.0118395263713291 -0.00374167020986747 0.0816944444444444 1 -0.00811111111111111 -0.00623504273504273 -0.00987753153080717 -0.0025925539392783 0.0801388888888889 1 -0.0588888888888889 -0.057036063143206 -0.0661578351164624 -0.0479142911699496 0.130939909297052
162 bartlett_skew 3 100 5 I alternative 0.0885942028985507 1 -0.0142222222222222 -0.0148478774796999 -0.0197410250811794 -0.00995472987822034 0.103442080378251 1 -0.0117777777777778 -0.0108502415458937 -0.0147221301573244 -0.00697835293446304 0.0994444444444444 1 -0.106777777777778 -0.106932928884395 -0.115767430511616 -0.0980984272571741 0.195527131782946
163 bartlett_skew 3 250 5 I alternative 0.156475555555556 1 -0.0264444444444444 -0.0256699470899471 -0.0329777215492622 -0.0183621726306319 0.182145502645503 1 -0.0197777777777778 -0.0199768253968254 -0.0266017601252127 -0.0133518906684382 0.176452380952381 1 -0.267555555555556 -0.264729572649573 -0.280769977317789 -0.248689167981357 0.421205128205128
164 tail_f16 3 25 5 I alternative 0.937905437352246 1 -0.00611111111111111 -0.00573456264775407 -0.00912151071682898 -0.00234761457867916 0.94364 1 -0.00488888888888889 -0.00437115839243496 -0.00791496685851484 -0.000827349926355078 0.942276595744681 1 0.163444444444444 0.164832151300236 0.1552646743553 0.174399628245173 0.77307328605201
165 tail_f16 3 50 5 I alternative 0.997501068376068 1 -0.000333333333333333 -0.000207264957264974 -0.000727422860926413 0.000312892946396465 0.997708333333333 1 0 5.6623931623867e-05 -0.000600694016720998 0.000713941879968732 0.997444444444444 1 0.0332222222222222 0.0334659209837781 0.0295631156494336 0.0373687263181226 0.96403514739229
166 tail_f16 3 100 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0.000333333333333333 0.000333333333333297 -0.000175617237510388 0.000842283904176981 0.999666666666667
167 tail_f16 3 250 5 I alternative 1 1 0 0 NA NA 1 1 0 0 NA NA 1 1 0 0 NA NA 1"
  a <- read.table(text=source_rows, header=FALSE, stringsAsFactors=FALSE,
                  comment.char="", quote="", na.strings="NA",
                  colClasses=c("integer","character","integer","integer",
                               "numeric","character","character",rep("numeric",19L)))
  names(a)[1:8] <- c("orig_id","scenario","m","n","alpha","scale","family","hs_power")
  ans <- do.call(rbind,lapply(seq_len(3L),function(j) {
    k <- 8L+(j-1L)*6L
    data.frame(a[1:6], method=c("direct","laplace","moment")[j],
               eligible=as.logical(a[[k+1L]]), raw_gap=a[[k+2L]], adj_gap=a[[k+3L]],
               adj_lo=a[[k+4L]], adj_hi=a[[k+5L]], hs_power=a$hs_power,
               other_power=a[[k+6L]], family=a$family, stringsAsFactors=FALSE)
  }))
  ans <- ans[order(ans$orig_id,ans$method),]
  rownames(ans) <- NULL
  stopifnot(nrow(ans)==234L,!anyDuplicated(ans[c("orig_id","method")]),
            max(abs(ans$adj_gap-ans$hs_power+ans$other_power)) < 1e-12,
            sum(ans$family=="alternative" & ans$eligible)==171L,
            sum(ans$family=="local" & ans$eligible)==39L)
  ans
}


# ========================= DESIGN =========================
# Run 2. A new key for every (phase, scenario, m, n, alpha, scale) cell.
# Same labels in training and test mean fresh samples from the same model.
# orig_id links the exact legacy design only for assessment, never training.
hs2_design <- function(profile="production") {
  profile <- match.arg(profile,c("smoke","pilot","production"))
  old <- study_grid("production")
  key <- function(z) paste(z$scenario,z$m,z$n,sprintf("%.15g",z$alpha),z$scale,sep="/")
  rows <- list()
  add <- function(phase,scenario,m,n,a=m+2,scale="I",family="alternative",
                  regime=family,purpose=if (phase=="test") "new" else "training",
                  rho=NA_real_) {
    if (scenario=="null") {
      family <- "null"
      if (phase=="test") purpose <- "calibration"
      if (regime=="null") regime <- if (scale!="I") "matrix" else if (a==m) "moderate" else "interior"
    }
    # Mechanism is the grouping used for balanced summaries. Varying a
    # strength, sample size, shape or scale does not introduce a new group.
    mech <- switch(scenario,
      mixture="mixture",mixture_weak="mixture",
      directional="directional",directional_weak="directional",
      local_weak="local_scale",local_scale="local_scale",
      bartlett_m4_weak="bartlett_m4",bartlett_m4_strong="bartlett_m4",
      bartlett_m6_weak="bartlett_m6",bartlett_m6_strong="bartlett_m6",
      scenario)
    rows[[length(rows)+1L]] <<- data.frame(phase=phase,family=family,
      scenario=scenario,m=as.integer(m),n=as.integer(n),alpha=as.numeric(a),
      scale=scale,regime=regime,mechanism=mech,rho=rho,purpose=purpose,
      stringsAsFactors=FALSE)
  }
  matched <- function(phase,m,n,a=m+2,scale="I",orders=c(4L,6L),
                      strengths=c("weak","strong")) {
    for (k in orders) for (level in strengths)
      add(phase,paste0("bartlett_m",k,"_",level),m,n,a,scale,
          purpose=if(phase=="test") "matched" else "training",
          rho=if(level=="weak") .8 else .98)
  }
  if (profile=="smoke") {
    for (m in 2:3) {
      add("train","null",m,10)
      add("train",if (m==2) "mixture_weak" else "trace_fixed",m,10)
    }
    for (m in 2:3) {
      add("test","null",m,10)
      add("test",if (m==2) "inverse" else "directional",m,10)
      matched("test",m,10,orders=if(m==2) 4L else 6L,strengths="strong")
    }
  } else {
    for (m in 2:3) {
      add("train","null",m,25)
      for (s in c("mixture_weak","trace_fixed","inverse","directional","lognormal"))
        add("train",s,m,25)
      matched("train",m,25,orders=4L,strengths="strong")
      if (profile=="production") {
        add("train","null",m,50,m)
        for (s in c("contamination","directional_weak","tail_f16","bartlett_skew","copula_weak"))
          add("train",s,m,50,m)
        matched("train",m,50,m,orders=6L,strengths="strong")
      }
    }
    # Repeat all matrix size failures from run 1 (including the high-
    # shape safeguard cells) plus the nulls that anchor power comparisons.
    keep <- old$m>=2 & old$family=="null" & (
      old$regime %in% c("boundary_fixed","interior","guard_lower","guard_upper") |
      (old$regime=="moderate" & old$n<=100) |
      (old$regime %in% c("large","boundary_moving") & old$n %in% c(10,50)) |
      (old$regime=="matrix" & old$n==50 & old$scale %in% c("corr","rotated")))
    if (profile=="pilot") keep <- old$id %in% c(1,3,13,16,21,49)
    for (i in which(keep)) {
      z <- old[i,]
      add("test","null",z$m,z$n,z$alpha,z$scale,regime=z$regime)
    }
    legacy <- old$m>=2 & old$family %in% c("alternative","local")
    if (profile=="pilot")
      legacy <- legacy & old$n==25 & old$scenario %in% c("mixture_weak","directional","inverse","local_scale")
    for (i in which(legacy)) {
      z <- old[i,]
      add("test",z$scenario,z$m,z$n,z$alpha,z$scale,z$family,z$regime,purpose="legacy")
    }
    for (m in 2:3) {
      if (profile=="pilot") {
        matched("test",m,25)
      } else {
        for (n in c(25,50,100,250)) matched("test",m,n)
        matched("test",m,50,m,strengths="strong")
        matched("test",m,50,m-.45,strengths="strong")
        matched("test",m,50,m+2,"corr",strengths="strong")
        # Additional low-shape comparisons across both dimensions.
        for (s in c("mixture_weak","directional","lognormal","inverse","trace_fixed","tail_f16"))
          add("test",s,m,50,m)
      }
    }
    if (profile=="production") {
      for (s in c("bartlett_skew","copula_weak")) add("test",s,2,100)
      # Outside the independent null, kept separate from size and power.
      for (n in c(50,100))
        add("test","ar_dependence",3,n,family="stress",purpose="dependence")
    }
  }
  d <- do.call(rbind,rows)
  d$id <- seq_len(nrow(d))
  d$orig_id <- old$id[match(key(d),key(old))]
  d$orig_id[d$phase=="train"] <- NA_integer_
  ref <- paste(d$phase,d$m,d$n,sprintf("%.15g",d$alpha),d$scale,sep="/")
  ii <- which(d$family=="null")
  d$null_id <- ii[match(ref,ref[ii])]
  stopifnot(!anyNA(d$null_id), !anyDuplicated(ref[ii]),
            !anyDuplicated(paste(d$phase,key(d))), all(d$m %in% 2:3),
            all(d$alpha>d$m-.5),all(!is.na(d$orig_id[d$purpose=="legacy"])),
            all(d$family[d$null_id]=="null"),all(d$phase==d$phase[d$null_id]))
  d[,c("id","family","scenario","m","n","alpha","scale","regime","null_id",
       "mechanism","rho","phase","orig_id","purpose")]
}

# Gaussian quadrature measures with their first departure from N(0,1)
# at moment 6 (difference -6) or 8 (difference -24), respectively.
hs2_rule <- function(k) {
  if (k==4L) return(list(x=c(-sqrt(3),0,sqrt(3)),p=c(1,4,1)/6))
  stopifnot(k==6L)
  u <- sqrt(6)
  v <- sqrt(3+c(-u,u))
  w <- (3+c(u,-u))/12
  list(x=c(-v,v),p=c(w,w))
}
hs2_bartlett <- function(m,n,alpha,k,rho,keep=FALSE) {
  stopifnot(m %in% 2:3, is.finite(rho),rho>=0,rho<1)
  h <- hs2_rule(k)
  z <- sqrt(1-rho^2)*rnorm(n) + rho*sample(h$x,n,replace=TRUE,prob=h$p)
  # Form X=A A' before scale transformation. Only A[2,1] is changed.
  b <- sqrt(rchisq(n,2*alpha))
  c2 <- sqrt(rchisq(n,2*alpha-1))
  X <- array(0,c(m,m,n))
  X[1,1,] <- b^2
  X[2,1,] <- X[1,2,] <- b*z
  X[2,2,] <- z^2+c2^2
  if (m==3L) {
    g <- rnorm(n); f <- rnorm(n); c3 <- sqrt(rchisq(n,2*alpha-2))
    X[3,1,] <- X[1,3,] <- b*g
    X[3,2,] <- X[2,3,] <- z*g+c2*f
    X[3,3,] <- g^2+f^2+c3^2
  }
  if (!keep) return(X)
  list(X=X,z=z,logdet=2*(log(b)+log(c2)+if(m==3L) log(c3) else 0))
}
hs2_sample <- function(z) {
  if (!startsWith(z$scenario,"bartlett_m")) return(generate_sample(z))
  k <- if (startsWith(z$scenario,"bartlett_m4_")) 4L else
       if (startsWith(z$scenario,"bartlett_m6_")) 6L else stop("Unknown Bartlett order")
  X <- hs2_bartlett(z$m,z$n,z$alpha,k,z$rho)
  if (z$scale!="I") X <- transform_batch(X,t(chol(design_scale(z$m,z$scale))))
  X
}

# Diagnostics never advance the production random stream.
hs2_dseed <- function(seed,expr) {
  have <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if (have) saved <- get(".Random.seed",envir=.GlobalEnv)
  kind <- RNGkind()
  on.exit({
    do.call(RNGkind,as.list(kind))
    if (have) assign(".Random.seed",saved,envir=.GlobalEnv)
    else if (exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv)
  })
  set.seed(as.integer(seed),kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
  force(expr)
}
hs2_gencheck <- function() {
  hs2_dseed(20000001L,{
    out <- list()
    check <- function(test,x,tol=1e-10) {
      err <- max(abs(x))
      if (!is.finite(err) || err>tol) stop("Generator check failed: ",test)
      out[[length(out)+1L]] <<- data.frame(test=test,error=err,tolerance=tol,stringsAsFactors=FALSE)
    }
    nmom <- function(j) if(j%%2) 0 else if (j==0) 1 else prod(seq(1,j-1,2))
    for (k in c(4L,6L)) {
      h <- hs2_rule(k)
      for (rho in c(.8,.98)) {
        mom <- function(j) sum(vapply(0:j,function(i)
          choose(j,i)*rho^i*(sqrt(1-rho^2))^(j-i)*sum(h$p*h$x^i)*nmom(j-i),numeric(1)))
        check(paste("normal moments",k,rho),vapply(0:(k+1L),function(j) mom(j)-nmom(j),numeric(1)))
        check(paste("first shifted moment",k,rho),mom(k+2L)-nmom(k+2L)+factorial(k/2+1)*rho^(k+2))
      }
      for (m in 2:3) {
        u <- hs2_bartlett(m,32L,m-.45,k,.98,TRUE)
        check(paste("Bartlett determinant",k,m),logdet_batch(u$X)-u$logdet,1e-8)
        check(paste("Bartlett factor",k,m),u$X[1,2,]/sqrt(u$X[1,1,])-u$z)
        S <- design_scale(m,"corr")
        v <- transform_batch(u$X,t(chol(S)))
        check(paste("scaled determinant",k,m),logdet_batch(v)-u$logdet-
              as.numeric(determinant(S,logarithm=TRUE)$modulus),1e-7)
      }
    }
    do.call(rbind,out)
  })
}

# Population covariance discrepancy after whitening by the population mean.
# Put Z=sqrt(a*) svec(X/mu-I) in the spherical coordinates of the generators.
# Here a* is the limiting constrained shape and mu I is their mean before
# congruence. Whitening after any fixed congruence only rotates these
# coordinates. Thus the Frobenius discrepancy is unchanged. All analytical
# identities below refer to this population quantity, never sample estimates.
hs2_delta <- function(z) {
  sc <- z$scenario
  a <- z$alpha; m <- z$m; n <- z$n
  u <- z$alpha_for_delta; d <- m*(m+1)/2
  ret <- function(v,b="analytic",se=0,N=0L,seed=NA_integer_)
    data.frame(delta_M=v,delta_M_basis=b,delta_M_mcse=se,
               delta_M_n=as.integer(N),delta_M_seed=as.integer(seed),stringsAsFactors=FALSE)
  # For a rotationally invariant model the trace eigenvalue of Cov(Z) is
  # s+m*t and the other d-1 eigenvalues are s.
  gap <- function(s,t=0) sqrt((d-1)*(s-1)^2+(s+m*t-1)^2)
  if (z$family=="stress") return(ret(NA_real_,"stress_omitted",NA_real_))
  if (sc=="null" || startsWith(sc,"bartlett_m"))
    return(ret(0,"exact_zero"))
  if (sc %in% c("directional","directional_weak")) {
    # On the diagonal traceless subspace the covariance eigenvalue becomes
    # 1+m/2, on the off-diagonal subspace it becomes zero. Trace unchanged.
    p <- if(sc=="directional") 1 else .20
    return(ret(p*sqrt((m-1)*(m/2)^2+m*(m-1)/2)))
  }
  if (sc %in% c("mixture","mixture_weak","local_corr")) {
    # The sign-symmetric mixture adds an outer product of conditional means
    # and the averaged map H -> S H S with S[1,2]=S[2,1]=+/-rho.
    q <- switch(sc,mixture=.68,mixture_weak=.30,local_corr=.45)^2 *
      (if(sc=="local_corr") 1/sqrt(n) else 1)
    b <- u/a
    return(ret(sqrt(sum((c(b*(1-q),b*(1+q),b*(1+q)+2*u*q,rep(b,d-3))-1)^2))))
  }
  if (sc %in% c("contamination","local_scale","local_weak","tail_f16")) {
    if (sc=="tail_f16") cv2 <- 1/6 else {
      p <- switch(sc,contamination=.08,local_scale=2/sqrt(n),local_weak=.5/sqrt(n))
      h <- if (sc=="contamination") 3 else .55
      cv2 <- p*(1-p)*h^2/(1+p*h)^2
    }
    return(ret(gap(u*(1+cv2)/a,u*cv2)))
  }
  if (sc=="shape_mix") return(ret(gap(u*(1/m+1/(2*a))/2)))
  if (sc=="trace_fixed") return(ret(sqrt(1+(d-1)*(u*m/(a*m+1)-1)^2)))
  if (sc=="inverse") {
    f <- u/((2*a+1)*(2*a-2))
    return(ret(gap(4*a*f,2*f)))
  }
  if (sc=="bartlett_skew") {
    # Replacing A21 by (Gamma(4)-4)/2 adds 1.5 to Var(X22) and
    # E[A11] to Cov(X22,X12). Account for sqrt(2) in svec(X12).
    b <- sqrt(2)*exp(lgamma(a+.5)-lgamma(a))
    return(ret(sqrt(1.5^2+4*b^2)/(4*a)))
  }
  if (sc=="copula_weak") {
    # Write X=R U, R=tr(X), W=tr(U^2). The trace variance stays fixed.
    # Among altered observations, the traceless variance gains
    # E[R^2 sign(R-med R)] E|W-W'| / (2(d-1)). Estimate only E|W-W'|.
    seed <- 20000100L + 10000L*m + as.integer(round(100*a))
    N <- 32768L
    gini <- hs2_dseed(seed,{
      U2 <- function() {
        y <- matrix(draw_wishart(N,m,a),m*m,N)
        colSums(y^2)/colSums(y[seq.int(1L,m*m,by=m+1L),,drop=FALSE])^2
      }
      abs(U2()-U2())
    })
    df <- 2*a*m
    shift <- df*(df+2)*(1-2*pchisq(qchisq(.5,df),df+4))
    fac <- .10 * u * shift / (2*(2*a)^2*sqrt(d-1))
    return(ret(fac*mean(gini),"analytic_with_MC_gini",fac*sd(gini)/sqrt(N),N,seed))
  }
  if (sc=="lognormal") {
    # The standardized distribution is independent of a. Project to the
    # trace and traceless eigenspaces using orthogonal invariance.
    seed <- 20000040L + m; N <- 16384L
    z$n <- N; z$scale <- "I"
    x <- hs2_dseed(seed,matrix(generate_sample(z),m*m,N)/z$mean_factor)
    tr <- colSums(x[seq.int(1L,m*m,by=m+1L),,drop=FALSE])
    s <- u*(colSums(x^2)-tr^2/m)/(d-1)
    t <- u*(tr-m)^2/m
    gap2 <- function(s,t) sqrt((d-1)*(s-1)^2+(t-1)^2)
    block <- function(y) colMeans(matrix(y,ncol=32L))
    return(ret(gap2(mean(s),mean(t)),"independent_MC",
               sd(gap2(block(s),block(t)))/sqrt(32),N,seed))
  }
  stop("No population covariance target for ",sc)
}

hs2_targets <- function(d) {
  x <- d
  mm <- startsWith(d$scenario,"bartlett_m")
  # Matching E[X] and E[log det X] preserves the population likelihood.
  x$scenario[mm] <- "null"
  target <- design_targets(x)
  stopifnot(identical(target$id,d$id))
  target$target_basis[mm] <- ifelse(startsWith(d$scenario[mm],"bartlett_m4"),
                                   "exact_matrix_moments_2","exact_matrix_moments_3")
  res <- cbind(d,target[setdiff(names(target),"id")])
  res$alpha_for_delta <- pmax(d$m-.5,res$pseudo_alpha)
  # Identical normalized laws including the same independent diagnostic
  # seed need only one MC computation irrespective of n or congruence.
  key <- paste(d$scenario,d$m,d$alpha,d$n,d$rho,sep="/")
  ix <- d$scenario %in% c("lognormal","copula_weak")
  key[ix] <- paste(d$scenario[ix],d$m[ix],ifelse(d$scenario[ix]=="lognormal",0,d$alpha[ix]),sep="/")
  first <- which(!duplicated(key))
  diag <- do.call(rbind,lapply(first,function(i) hs2_delta(res[i,])))
  final <- cbind(res,diag[match(key,key[first]),,drop=FALSE])
  attr(final,"row.names") <- attr(d,"row.names")
  val <- final$delta_M[final$family!="stress"]
  stopifnot(all(is.finite(val)),all(val>=0),all(final$delta_M[mm]==0))
  final
}


# ========================= STUDYEXTRAS =========================
# Independent checks. The simulation budget for these checks is fixed in
# advance and is separate from the training and test datasets. All scales
# in estimation are I. Log-Wald coverage is exploratory near fitted bounds.
hs2_extras <- function(profile="production") {
  profile <- match.arg(profile,c("smoke","pilot","production"))
  smoke <- profile=="smoke"
  full <- profile=="production"
  seed <- function(j) 24000000L + as.integer(j)
  # The first two cells examine run 1 IDs 16 and 2. ID 16 had conservative
  # size despite negligible lower-bound clipping. Include constrained and
  # large shapes and one higher-dimensional fit (no m=5 transform test).
  g <- data.frame(
    m=c(2L,3L,3L,3L,2L,2L,2L,2L,2L,3L,3L,3L,3L,3L,3L,3L,3L,5L),
    n=c(10L,50L,10L,10L,25L,50L,100L,10L,50L,50L,250L,250L,10L,50L,250L,10L,50L,50L),
    alpha=c(4,5,5,2.55,4,4,4,1.55,1.55,2.55,2.55,5,50,50,50,950,2.5002,7))
  if (smoke) g <- g[1:2,]
  if (profile=="pilot") g <- g[c(1:5,8,10,12),]
  # Fixed precision allocation. Safeguard / dimension-five cases are
  # supplementary estimator checks, excluded from the primary size study.
  nr <- if (full) c(5000L,5000L,3000L,3000L,rep(1200L,nrow(g)-4L)) else
    rep(if(smoke) 3L else 120L,nrow(g))
  est <- do.call(rbind,lapply(seq_len(nrow(g)),function(i) {
    hs_seed(seed(i))
    w <- estimation_task(g$m[i],g$n[i],g$alpha[i],nr[i])
    w$seed <- seed(i)
    w
  }))
  # Binomial Wilson limits for coverage (pointwise, conditional on successful
  # fits). The denominator, failures and first error are reported explicitly.
  for (target in c("alpha","sigma11","omega11")) {
    key <- paste0(target,"_cover95")
    q <- est[[paste0(key,"_pct")]] / 100
    den <- pmax(1L,est$successes)
    z <- qnorm(.975)
    center <- (q + z*z/(2*den))/(1+z*z/den)
    radius <- z*sqrt(q*(1-q)/den + (z/(2*den))^2)/(1+z*z/den)
    est[[paste0(key,"_lo_pct")]] <- 100*pmax(0,center-radius)
    est[[paste0(key,"_hi_pct")]] <- 100*pmin(1,center+radius)
  }
  est$complete <- est$failures==0
  est$technical_only <- !full
  hs_seed(seed(101L))
  cond <- conditioning_checks(R=if (full) 400L else if (smoke) 1L else 20L)
  cond$seed <- seed(101L)
  cond$complete <- cond$failures==0
  cond$technical_only <- !full
  hs_seed(seed(102L))
  mom <- theory_checks(R=if (full) 200000L else if (smoke) 512L else 15000L)
  mom$seed <- seed(102L)
  mom$technical_only <- !full
  # This Holm family contains the 72 dependent unfitted model checks only.
  # Tiny smoke samples exercise the code path, not a normal approximation.
  mom$p_holm_normal_approx <- if (smoke) NA_real_ else
    p.adjust(2*pnorm(-abs(mom$z)),method="holm")
  mom$flag_05 <- mom$p_holm_normal_approx < .05
  stopifnot(nrow(mom)==72L, nrow(cond)==12L, nrow(est)==nrow(g),
            all(is.finite(mom$z)),all(est$successes + est$failures==nr),
            all(cond$successes+cond$failures==cond$reps))
  list(conditioning=cond, moments=mom, estimation=est)
}


# ========================= STATS =========================
# Every weight gets the same observations and bootstrap samples. Grids within
# one beta use common draws with exact radial rescaling. Training streams and
# test streams are distinct. Neither a rejection nor a pilot result changes L.
hs2_methods <- c("HS","direct","laplace","moment","HS_tuned","direct_tuned",
                 "laplace_tuned","direct_common","laplace_common",
                 "HS_adapt","direct_adapt","laplace_adapt",
                 "HS_075","direct_075","laplace_075")
hs2_trans <- c("HS","direct","laplace")
hs2_candidates <- function(m,profile) {
  a <- expand.grid(mu=c(.15,.30,.50,.75,1,1.5,2,3,5),beta=c((m+1)/2,m,2*m,4*m))
  a <- rbind(data.frame(mu=1.25,beta=(m+1)/2),a)
  a$weight_id <- seq_len(nrow(a))
  a$m <- m
  a$c <- m*a$beta/a$mu
  if(profile=="smoke") a <- a[c(1,5,13),]
  a
}
hs2_nodes <- function(m,L,beta,mu,seed) {
  hs_seed(seed)
  h <- make_nodes(m,L,beta,mu)
  h$ev <- matrix(vapply(seq_len(L),function(i)
     eigen(h$T[,,i],symmetric=TRUE,only.values=TRUE)$values,numeric(m)),m,L)
  h
}
hs2_weights <- function(m,profile,selection=NULL) {
  a <- hs2_candidates(m,profile)
  if (is.null(selection)) return(a)
  # Every adaptive test uses the same union of original, first-run challenger
  # and three frozen winners. Finite integration grids are identical across tests.
  w <- selection[selection$m==m,]
  stopifnot(setequal(w$method,hs2_trans),nrow(w)==3L,all(w$weight_id %in% a$weight_id))
  a[a$weight_id %in% c(1L,5L,w$weight_id),,drop=FALSE]
}
hs2_block <- function(T,ev,idx,L) {
  h <- use_nodes(T)
  h$ev <- ev
  list(h=h,index=idx,L=L)
}
hs2_grid <- function(m,L,seed,profile,selection=NULL) {
  w <- hs2_weights(m,profile,selection)
  j <- match(w$beta,c((m+1)/2,m,2*m,4*m))
  # Independent beta streams; no coupling between training and testing.
  h <- lapply(unique(j),function(i)hs2_nodes(m,L,w$beta[match(i,j)],1,seed+i))
  a <- match(j,unique(j))
  group <- split(seq_len(nrow(w)),ifelse(w$mu<=1.5,1L,ifelse(w$mu<=3,2L,3L)))
  blocks <- lapply(group,function(ix) {
    T <- array(unlist(lapply(ix,function(k)h[[a[k]]]$T*w$mu[k]),use.names=FALSE),
               c(m,m,L*length(ix)))
    ev <- matrix(unlist(lapply(ix,function(k)h[[a[k]]]$ev*w$mu[k]),use.names=FALSE),m)
    hs2_block(T,ev,ix,L)
  })
  win <- if (is.null(selection)) NULL else {
    b <- selection[selection$m==m,]
    match(b$weight_id[match(hs2_trans,b$method)],w$weight_id)
  }
  list(w=w,blocks=blocks,win=win,seed=seed)
}
hs2_oneblock <- function(f,block) {
  a <- f$alpha
  h <- block$h
  n <- dim(f$Y)[3L]
  q <- pair_invariants(f$Y,h,a)
  b <- series_eval(q,a,tol=if(a>100) 2e-14 else 2e-10)
  mn <- function(u) colMeans(matrix(u,n,h$L))
  mean_sq <- function(v) n*colMeans(matrix(v*v,block$L))
  S <- cbind(HS=mean_sq(mn(b$psi)),
             direct=mean_sq(mn(b$j)-exp(-h$inv$tr)),
             laplace=mean_sq(mn(exp(-q$x))-exp(-a*colSums(log1p(h$ev/a)))))
  if (any(!is.finite(S))) stop("Nonfinite transform statistic")
  list(S=S,degree=b$degree,bound=b$truncation,retried=b$retried,
       roundoff=b$roundoff_indicator)
}
hs2_moment <- function(f) {
  a <- f$alpha
  m <- dim(f$Y)[1L]; n <- dim(f$Y)[3L]
  I <- diag(m)
  k <- which(upper.tri(I,diag=TRUE))
  V <- (matrix(f$Y,m*m,n)[k,,drop=FALSE]-a*I[k])*sqrt((2-I[k])/a)
  n*sum((tcrossprod(V)/n-diag(length(k)))^2)
}
# Symmetric Westfall-Young style minP ranking. All B+1 samples are treated
# identically within a grid, including the observation and every refitted draw.
# No assumption of exact exchangeability for a fitted parametric bootstrap.
hs2_minp <- function(y) {
  u <- apply(y,2L,function(x)rank(-x,ties.method="max"))
  low <- do.call(pmin,as.data.frame(u))
  mean(low<=low[1L])
}
hs2_trial <- function(z,seed,grid,archive=FALSE) {
  force(grid)
  hs_seed(seed)
  f <- fit_wishart(hs2_sample(z))
  m <- z$m; n <- z$n; B <- z$B
  J <- nrow(grid$w)
  train <- is.null(grid$win)
  H <- array(NA_real_,c(B+1L,J,3L))
  V <- numeric(B+1L)
  degree <- bound <- retries <- roundoff <- clipped <- 0
  bad <- rep(FALSE,J)
  retry_msg <- ""
  for (b in seq_len(B+1L)) {
    fb <- if(b==1L) f else fit_wishart(draw_wishart(n,m,f$alpha,diag(m)/2),FALSE)
    if (b>1L) clipped <- clipped+(fb$lower_hit||fb$upper_hit)
    V[b] <- hs2_moment(fb)
    for (block in grid$blocks) {
      ii <- block$index
      val <- if(train) tryCatch(hs2_oneblock(fb,block),error=identity) else hs2_oneblock(fb,block)
      if (inherits(val,"error")) {
        # A failed candidate is ineligible for all methods. Do not censor
        # validation data. Separate the grid only to identify that candidate.
        if(!grepl("series|degree cap|cancellation",conditionMessage(val),ignore.case=TRUE)) stop(val)
        for(k in seq_along(ii)) {
          if(bad[ii[k]]) next
          at <- (k-1L)*block$L+seq_len(block$L)
          h <- block$h
          sub <- hs2_block(h$T[,,at,drop=FALSE],h$ev[,at,drop=FALSE],ii[k],block$L)
          v <- tryCatch(hs2_oneblock(fb,sub),error=identity)
          if (inherits(v,"error")) {
            bad[ii[k]] <- TRUE
            if(!nzchar(retry_msg)) retry_msg <- conditionMessage(v)
          } else H[b,ii[k],] <- v$S
        }
        next
      }
      H[b,ii,] <- val$S
      degree <- max(degree,val$degree); bound <- max(bound,val$bound)
      retries <- retries+val$retried; roundoff <- max(roundoff,val$roundoff)
    }
  }
  if(any(!is.finite(V)) || any(V<0)) stop("Invalid moment statistic")
  if(any(bad)) H[,bad,] <- NA_real_
  if(!train && any(!is.finite(H))) stop("Incomplete validation panel")
  P <- matrix(colMeans(sweep(matrix(H,B+1L),2,as.vector(H[1L,,]),">=")),J,3L)
  if(train) {
    names(P) <- NULL
    y <- setNames(as.vector(P),as.vector(outer(grid$w$weight_id,hs2_trans,
          function(i,s)paste0(s,"_w",i))))
    return(c(y,degree=degree,roundoff=roundoff,retries=retries,bad_weights=sum(bad)))
  }
  single <- P[cbind(grid$win,1:3)]
  common <- P[grid$win[1L],2:3]
  adaptive <- vapply(1:3,function(j)hs2_minp(H[,,j]),numeric(1))
  p <- setNames(c(P[1L,],mean(V>=V[1L]),single,common,adaptive,
                  P[match(5L,grid$w$weight_id),]),hs2_methods)
  S <- design_scale(m,z$scale)
  stat <- c(p,alpha_hat=f$alpha,lower=as.numeric(f$lower_hit),upper=as.numeric(f$upper_hit),
            sigma_rel=diag_rel_frob(f$Sigma,S),omega_rel=diag_rel_frob(f$Omega,solve(S)/2),
            boot_clip=clipped/B,degree=degree,bound=bound,retries=retries,roundoff=roundoff,
            ties=sum(H[-1,1,1]==H[1,1,1]),stat_HS=H[1,1,1],stat_direct=H[1,1,2],
            stat_laplace=H[1,1,3],stat_moment=V[1])
  if(!archive) return(stat)
  list(data=stat,weights=grid$w,observed_fit=f[c("alpha","Sigma","Omega")],
       transforms=H,moment=V,seed=seed,gridseed=grid$seed)
}
# Cross-check the complete multi-weight implementation, not just kernel values.
hs2_check_panel <- function() {
  rows <- list()
  add <- function(test,error,tolerance) {
    x <- max(abs(error))
    if(!is.finite(x) || x>tolerance) stop(test," failed, max error ",x)
    rows[[length(rows)+1L]] <<- data.frame(check=test,error=x,tolerance=tolerance,pass=TRUE)
  }
  d <- hs2_design("smoke")
  for (m in 2:3) {
    z <- d[d$phase=="test" & d$family=="null" & d$m==m,]
    z$B <- 19L
    s <- data.frame(m=m,method=hs2_trans,weight_id=c(5L,13L,1L))
    g <- hs2_grid(m,12L,9876000L+m*20L,"smoke",s)
    v <- hs2_trial(z,825484L,g,TRUE)
    hs_seed(825484L)
    f <- fit_wishart(hs2_sample(z))
    a <- f$alpha
    ref <- array(0,c(20L,3L,4L))
    one <- function(k) {
      b <- g$blocks[[1]]
      jj <- (k-1L)*12L+1:12
      h <- use_nodes(b$h$T[,,jj,drop=FALSE])
      h$ev <- b$h$ev[,jj,drop=FALSE]
      h
    }
    gs <- lapply(1:3,one)
    for(r in 1:20) {
      if(r>1L) f <- fit_wishart(draw_wishart(z$n,m,a,diag(m)/2),FALSE)
      for(k in 1:3) ref[r,k,] <- all_statistics(f,gs[[k]])[1:4]
    }
    add(paste("Multi-weight and legacy statistics m",m),
        c(ref[,,1:3]-v$transforms,ref[,1,4]-v$moment),1e-9)
    for(j in 1:3) {
      add(paste("Original rank m",m,j),v$data[j]-mean(ref[,1,j]>=ref[1,1,j]),1e-14)
      add(paste("Mean trace 0.75 rank m",m,j),v$data[12+j]-mean(ref[,2,j]>=ref[1,2,j]),1e-14)
      u <- v$transforms[,,j]
      allr <- vapply(1:20,function(b) min(colSums(sweep(u,2,u[b,],">="))),numeric(1))
      add(paste("Joint minP ranks m",m,j),v$data[9+j]-mean(allr<=allr[1L]),1e-14)
    }
  }
  do.call(rbind,rows)
}


# ========================= DIAGNOSTICS =========================
# Paired HS sensitivity experiments on independently generated datasets.
# Each trial has its own node grid and sample seed. The ordered prefixes give
# nested B, L and K, so no comparison uses a different observed sample.
# Only the reference weight is used. This module never trains a test.
hs2_diag_layout <- function(profile) {
  i <- match(profile,c("smoke","pilot","production"))
  stopifnot(!is.na(i))
  B <- c(19L,199L,999L)[i]
  L <- c(12L,64L,256L)[i]
  K <- c(19L,39L,199L)[i]
  b <- c(5L,10L)*(B+1L)-1L
  l <- c(2L,4L,8L)*L
  change <- c("main",paste0("B",b),paste0("L",l),"fresh_grid","fitted_scale",
              "bias_corrected","oracle_shape","oracle","known_shape","known_scale",
              "known_both","single_pilot","double_pilot")
  data.frame(change=change,B=c(B,b,rep.int(B,11L),K,K),L=c(rep.int(L,3L),l,rep.int(L,10L)),
             inner_B=ifelse(change=="double_pilot",K,0L),
             null_only=change %in% c("oracle_shape","oracle","known_shape","known_scale",
                                      "known_both"),
             pilot=change %in% c("single_pilot","double_pilot"),
             compare_to=ifelse(change=="double_pilot","single_pilot","main"),
             stringsAsFactors=FALSE)
}

# Correct the profile *score* for finite n (not an exactly unbiased shape estimate).
# D = mean(log|X|)-log|Xbar|.  Xbar ~ W_m(n*a,n*Omega) in precision form,
# hence E[D] = g(a)-g(n*a). With scale fixed, Y=Omega^(1/2) X Omega^(1/2)
# has E[log|Y|] = sum_i digamma(a-(i-1)/2). Keep the same endpoint guards.
hs2_diag_shape <- function(value,m,n,fixed_scale=FALSE) {
  g <- if(fixed_scale) function(a) sum(digamma(a-(seq_len(m)-1)/2)) else
      function(a) profile_g(a,m)-profile_g(n*a,m)
  lo <- m-0.5+n^(-2)
  hi <- 100*n
  left <- g(lo)-value
  right <- g(hi)-value
  if(!is.finite(left+right) || left>=right) stop("Invalid auxiliary score bracket")
  if(left>=0) return(lo)
  if(right<=0) return(hi)
  uniroot(function(a) g(a)-value,c(lo,hi),f.lower=left,f.upper=right,
          check.conv=TRUE,tol=1e-11)$root
}

# Bartlett samples in identity-precision coordinates. Common uniforms for
# chi-square diagonals and shared normal entries couple all generators.
hs2_diag_draw <- function(m,n,shapes) {
  u <- matrix(runif(n*m),n,m)
  z <- array(0,c(m,m,n))
  for(i in 2:m) z[i,seq_len(i-1L),] <- rnorm((i-1L)*n)
  lapply(shapes,function(a) {
    A <- z
    for(i in seq_len(m)) A[i,i,] <- sqrt(qchisq(u[,i],2*a+1-i))
    y <- array(0,c(m,m,n))
    for(i in seq_len(m)) for(j in seq_len(i)) {
      v <- A[i,1L,]*A[j,1L,]
      if(j>1L) for(k in 2:j) v <- v+A[i,k,]*A[j,k,]
      y[i,j,] <- y[j,i,] <- v/2
    }
    y
  })
}

# A small exploratory, refitted double bootstrap compares K outer p-values
# with the observed K-resample p-value. Every nested p uses the same rank
# grid, and ties on both levels are conservative. Only the event p_i<=p0
# is needed. Stop as soon as the remaining draws cannot change that event.
# This short circuit changes neither the indicator nor its probability.
hs2_nested <- function(n,m,h,outer_a,outer_stat,count0) {
  K <- length(outer_a)
  stopifnot(K==length(outer_stat),count0>=0L,count0<=K)
  if(count0==K) return(1)
  hits <- 0L
  for(i in seq_len(K)) {
    inner <- 0L
    for(j in seq_len(K)) {
      f <- fit_wishart(draw_wishart(n,m,outer_a[i],diag(m)/2),check=FALSE)
      inner <- inner+(stein_stat(f,h)$stat >= outer_stat[i])
      if(inner>count0 || inner+K-j<=count0) break
    }
    hits <- hits+(inner<=count0)
  }
  (1+hits)/(1+K)
}

hs2_diag <- function(z,rep,seed,gridseed,profile) {
  lay <- hs2_diag_layout(profile)
  m <- as.integer(z$m)
  n <- as.integer(z$n)
  stopifnot(m %in% 2:3, n>1L, length(seed)==1L, length(gridseed)==1L,
            seed!=gridseed, length(rep)==1L, rep>0L)
  null <- z$family=="null"
  pilot <- (rep-1L)%%8L==0L
  B <- lay$B[1L]
  L <- lay$L[1L]
  K <- lay$B[15L]
  big <- hs2_nodes(m,8L*L,(m+1)/2,1.25,gridseed)
  h <- use_nodes(big$T[,,seq_len(L),drop=FALSE])
  extra <- use_nodes(big$T[,,-seq_len(L),drop=FALSE])
  # Reuse the same transform evaluations to check how B and L affect
  # the *differences* against each rival. Each row below averages one
  # block of L nodes. Computing later blocks separately preserves the
  # original statistic on the first L points to floating-point accuracy.
  h$ev <- big$ev[,seq_len(L),drop=FALSE]
  extra$ev <- big$ev[,-seq_len(L),drop=FALSE]
  first <- list(h=h,L=L); rest <- list(h=extra,L=L)
  panel <- function(f) c(hs2_oneblock(f,first)$S,hs2_moment(f))
  hs_seed(seed)
  X <- hs2_sample(z)
  f <- fit_wishart(X)
  C <- t(chol(2*f$Sigma))
  # Only alpha and Y feed the statistic. R_i = Y_i/a remains the same
  # when estimating an unknown scale with a different supplied order.
  rescale <- function(f,a) list(alpha=a,Y=(a/f$alpha)*f$Y)
  correct <- function(f) rescale(f,hs2_diag_shape(f$gap,m,n))
  fix_scale <- function(y) list(alpha=hs2_diag_shape(mean(logdet_batch(y)),m,n,TRUE),Y=y)
  stat <- function(f) stein_stat(f,h)$stat
  fc <- correct(f)
  shapes <- c(base=f$alpha,bc=fc$alpha)
  if(null) {
    a0 <- z$alpha
    eig <- eigen(2*design_scale(m,z$scale),symmetric=TRUE)
    C0 <- tcrossprod(sweep(eig$vectors,2L,sqrt(eig$values),"*"),eig$vectors)
    y0 <- transform_batch(X,solve(C0))
    fs <- fix_scale(y0)
    shapes <- c(shapes,truth=a0,fs=fs$alpha)
  }
  # Columns: main, 2L,4L,8L, fresh L, fitted scale, corrected score,
  # oracle shape and full oracle refits, shape/scale/both fixed in test.
  values <- matrix(NA_real_,nrow=B+1L,ncol=12L)
  base <- matrix(NA_real_,max(lay$B)+1L,4L)
  rivals <- array(NA_real_,c(B+1L,5L,3L))
  outer_a <- numeric(K)
  for(b in 0:B) {
    if(!b) {
      fb <- f
    } else {
      w <- hs2_diag_draw(m,n,shapes)
      fb <- fit_wishart(w$base,check=FALSE)
      if(b<=K) outer_a[b] <- fb$alpha
    }
    # Keep exactly the main degree selection on the first L nodes.
    i <- b+1L
    base[i,] <- panel(fb)
    block <- rbind(base[i,1:3],hs2_oneblock(fb,rest)$S)
    pooled <- rbind((block[1,]+block[2,])/2,colMeans(block[1:4,]),colMeans(block),block[2,])
    values[i,1:5] <- c(base[i,1],pooled[,1])
    rivals[i,1:4,] <- cbind(pooled[,2:3],base[i,4])
    values[i,6L] <- if(!b) base[i,1] else stat(fit_wishart(transform_batch(w$base,C),FALSE))
    values[i,7L] <- stat(if(!b) fc else correct(fit_wishart(w$bc,FALSE)))
    if(null) {
      # "oracle" and "oracle_shape" change the generating parameters
      # only. In contrast, the three known-* columns change the statistic
      # itself, identically on the observation and its reference samples.
      ft <- if(!b) f else fit_wishart(w$truth,FALSE)
      values[i,8L] <- if(!b) base[i,1] else stat(ft)
      truth <- if(!b) base[i,] else panel(fit_wishart(transform_batch(w$truth,C0),FALSE))
      values[i,9L] <- truth[1]
      rivals[i,5L,] <- truth[2:4]
      values[i,10L] <- stat(rescale(ft,a0))
      values[i,11L] <- stat(if(!b) fs else fix_scale(w$fs))
      values[i,12L] <- stat(list(alpha=a0,Y=if(!b) y0 else w$truth))
    }
  }
  # Subsequent draws have the identical marginal law and only extend B.
  for(b in (B+1L):max(lay$B)) {
    base[b+1L,] <- panel(fit_wishart(draw_wishart(n,m,f$alpha,diag(m)/2),FALSE))
  }
  if(any(!is.finite(base)) || any(!is.finite(values[,seq_len(if(null) 12L else 7L)])))
    stop("Nonfinite paired diagnostic statistic")
  pv <- numeric(nrow(lay))
  pv[c(1L,4:14)] <- (1+colSums(sweep(values[-1L,,drop=FALSE],2L,values[1L,],">=")))/(1+B)
  counts <- cumsum(base[-1L,1L]>=base[1L,1L])
  ext <- unlist(lapply(2:4,function(j) {
    all <- cumsum(base[-1L,j]>=base[1L,j])
    p <- c((1+all[lay$B[1:3]])/(1+lay$B[1:3]),
           colMeans(sweep(rivals[,,j-1],2,rivals[1,,j-1],">=")))
    if(any(!is.finite(p[1:7])) || is.finite(p[8])!=null) stop("Invalid diagnostic comparator")
    setNames(p,paste0(c("direct","laplace","moment")[j-1],"_",lay$change[c(1:7,11)]))
  }))
  pv[2:3] <- (1+counts[lay$B[2:3]])/(1+lay$B[2:3])
  if(pilot) {
    pv[15L] <- (1+counts[K])/(1+K)
    pv[16L] <- hs2_nested(n,m,h,outer_a,base[1L+seq_len(K),1],counts[K])
  } else pv[15:16] <- NA_real_
  expected <- !(lay$null_only & !null | lay$pilot & !pilot)
  if(any(!is.finite(pv[expected])) || any(!is.na(pv[!expected])) ||
     any(pv[expected]<=0 | pv[expected]>1) ||
     pv[1L]!=(1+counts[B])/(B+1L)) stop("Invalid paired diagnostic ranks")
  c(diag_B=B,diag_L=L,diag_seed=seed,diag_gridseed=gridseed,
    diag_alpha=f$alpha,diag_alpha_corrected=fc$alpha,
    setNames(pv,paste0("p_",lay$change)),ext,
    setNames(if(null) c(sum(values[-1L,9]==values[1L,9]),
              colSums(sweep(rivals[-1L,5,],2,rivals[1L,5,],"=="))) else rep(NA_real_,4L),
             paste0("oracle_ties_",c("HS","direct","laplace","moment"))))
}

# Independent dataset and integration grid per trial. Exact binomial intervals
# include grid variation unconditionally. For signed paired differences, bound
# the two discordant probabilities separately (Bonferroni), then subtract.
# The same K-resample single bootstrap is the control for the nested variant.
hs2_diag_summary <- function(z,x) {
  profile <- c("smoke","pilot","production")[match(x$diag_B[1L],c(19L,199L,999L))]
  lay <- hs2_diag_layout(profile)
  stopifnot(nrow(x)>0L,!anyDuplicated(x$rep),!anyDuplicated(x$diag_seed),
            !anyDuplicated(x$diag_gridseed),all(x$diag_L==lay$L[1L]),
            all(x$diag_B==lay$B[1L]))
  ci <- function(y,alpha=.05) {
    s <- sum(y)
    n <- length(y)
    c(if(s==0) 0 else qbeta(alpha/2,s,n+1-s),
      if(s==n) 1 else qbeta(1-alpha/2,s+1,n-s))
  }
  null <- z$family=="null"
  tab <- lapply(seq_len(nrow(lay)),function(k) {
    j <- lay[k,]
    ok <- !(j$null_only & !null | j$pilot & (x$rep-1L)%%8L!=0L)
    col <- x[[paste0("p_",j$change)]]
    if(length(col)!=nrow(x) || any(!is.na(col[!ok])) || any(!is.finite(col[ok])))
      stop("Invalid paired diagnostic rows")
    if(!any(ok)) return(NULL)
    p <- col[ok]
    ref <- x[[paste0("p_",j$compare_to)]][ok]
    n <- length(p)
    M <- 1+j$B
    if(any(!is.finite(ref)) || any(p<=0 | p>1 | abs(p*M-round(p*M))>1e-7))
      stop("Unexpected diagnostic rank or missing paired control")
    hit <- p<=.05
    d <- as.integer(hit)-as.integer(ref<=.05)
    rate_ci <- ci(hit)
    flip_ci <- ci(d!=0)
    delta_ci <- if(j$change=="main") c(0,0) else
      ci(d>0,.025)-rev(ci(d<0,.025))
    gap <- if(null) max(abs(cumsum(tabulate(round(p*M),nbins=M))/n-seq_len(M)/M)) else NA_real_
    data.frame(id=z$id,change=j$change,compare_to=j$compare_to,B=j$B,L=j$L,
               inner_B=j$inner_B,valid=n,rate=mean(hit),rate_lo=rate_ci[1L],
               rate_hi=rate_ci[2L],rate_01=mean(p<=.01),rate_10=mean(p<=.10),
               ref_rate=mean(ref<=.05),flip=mean(d!=0),flip_lo=flip_ci[1L],
               flip_hi=flip_ci[2L],paired_delta=mean(d),paired_mcse=sd(d)/sqrt(n),
               delta_lo=delta_ci[1L],delta_hi=delta_ci[2L],
               cdf_gap=gap,mean_p=mean(p),mean_abs_p_change=mean(abs(p-ref)),
               mean_shape=mean(x$diag_alpha[ok]),
               mean_corrected_shape=mean(x$diag_alpha_corrected[ok]),
               stringsAsFactors=FALSE)
  })
  list(diagnostic=do.call(rbind,tab))
}

# Descriptive, paired changes in raw rejection gaps. These are independent
# of the training and primary validation samples. The oracle rows refit all
# procedures on the same true-scale samples. Their rank null is exact in
# the absence of ties. Compare with fitted-generator diagnostics separately.
hs2_sensitivity_pairs <- function(z,x,profile) {
  lay <- hs2_diag_layout(profile)
  j <- c(1:7,if(z$family=="null") 11L)
  hs2_join(lapply(c("direct","laplace","moment"),function(meth) {
    gap0 <- as.numeric(x$p_main<=.05)-as.numeric(x[[paste0(meth,"_main")]]<=.05)
    hs2_join(lapply(j,function(i) {
      key <- lay$change[i]
      M <- 1+lay$B[i]
      p <- x[[paste0("p_",key)]]
      q <- x[[paste0(meth,"_",key)]]
      stopifnot(length(q)==nrow(x),all(is.finite(q)),all(q>0 & q<=1),all(abs(q*M-round(q*M))<1e-7))
      gap <- as.numeric(p<=.05)-as.numeric(q<=.05)
      err <- function(x) sd(x)/sqrt(length(x))
      D <- function(u) if(z$family=="null")
        max(abs(cumsum(tabulate(round(u*M),nbins=M))/nrow(x)-seq_len(M)/M)) else NA_real_
      data.frame(id=z$id,comparator=meth,change=key,B=lay$B[i],L=lay$L[i],
        trials=nrow(x),hs_rate=mean(p<=.05),other_rate=mean(q<=.05),
        gap=mean(gap),gap_mcse=err(gap),change_in_gap=mean(gap-gap0),
        change_mcse=err(gap-gap0),hs_D=D(p),other_D=D(q),
        hs_any_tie=if(key=="oracle")mean(x$oracle_ties_HS>0) else NA_real_,
        other_any_tie=if(key=="oracle")mean(x[[paste0("oracle_ties_",meth)]]>0) else NA_real_)
    }))
  }))
}


# ========================= INFERENCE =========================
# ----- Case-level inference on independent, held-out Monte Carlo samples -----
# All estimates and intervals are on the proportion scale. Positive paired
# gaps favour the first method. Distinct datasets within a grid share nodes.
# Monte Carlo errors below are conditional on the frozen training choices.
hs2_infer <- local({
  methods <- c("HS","direct","laplace","moment","HS_tuned","direct_tuned",
               "laplace_tuned","direct_common","laplace_common",
               "HS_adapt","direct_adapt","laplace_adapt",
               "HS_075","direct_075","laplace_075")
  lhs <- match(rep(c("HS","HS_tuned","HS_adapt","HS_075"),c(3,6,5,4)), methods)
  rhs <- match(c("direct","laplace","moment",
                 "direct_tuned","laplace_tuned","moment","direct_common","laplace_common","HS",
                 "direct_adapt","laplace_adapt","moment","HS","HS_tuned",
                 "direct_075","laplace_075","moment","HS"),methods)
  mname <- methods[lhs]
  cname <- methods[rhs]
  pclip <- function(p) pmax(.Machine$double.xmin, pmin(1,p))
  # Invert a one-sided Chernoff bound for the average expectation of
  # independent [0,1] observations, allowing unequal conditional means.
  # Conditional on the grids, the same bound covers fractional decisions.
  kl_ci <- function(x,n,tail=.025) {
    a <- pmin(1,pmax(0,x))
    lim <- -log(tail)/n
    side <- function(end) {
      left <- a
      right <- rep(end,length(a))
      for (it in seq_len(40L)) {
        p <- (left+right)*.5
        # 0*log(0) and identical endpoints have contribution zero.
        v <- ifelse(a>0,a*(log(a)-log(p)),0) +
             ifelse(a<1,(1-a)*(log1p(-a)-log1p(-p)),0)
        outside <- v>lim
        right[outside] <- p[outside]
        left[!outside] <- p[!outside]
      }
      right
    }
    list(lo=side(0),hi=side(1))
  }
  # Unite two directional bounds with Bonferroni over the four tails.
  pair_ci <- function(A) {
    d <- A[,lhs,drop=FALSE]-A[,rhs,drop=FALSE]
    sides <- kl_ci(c(colMeans(pmax(d,0)),colMeans(pmax(-d,0))),nrow(A),.0125)
    i <- seq_along(lhs)
    j <- i+length(i)
    list(lo=sides$lo[i]-sides$hi[j],hi=sides$hi[i]-sides$lo[j])
  }
  check <- function(x,M,id) {
    n <- nrow(x)
    if (!is.data.frame(x) || n<1L || !all(c("rep","grid",methods) %in% names(x)) ||
        anyNA(x$rep) || !all(sort(x$rep)==seq_len(n)) ||
        any(!is.finite(x$grid)) || any(x$grid<1 | x$grid>n | x$grid!=floor(x$grid)) ||
        length(unique(tabulate(x$grid)))!=1L) stop("Invalid grid or replicate in inference for ",id)
    r <- as.matrix(x[methods])*M
    if (!is.numeric(r) || any(!is.finite(r)) || any(abs(r-round(r))>1e-7) ||
        any(r<1-1e-7 | r>M+1e-7)) stop("Invalid Monte Carlo rank for ",id)
    round(r)
  }
  # One column per independent grid. Null and test histograms use independently
  # simulated grids, even when the numbers of grids happen to be the same.
  histmat <- function(r,g,M,G) matrix(tabulate(r+M*(g-1L),nbins=G*M),M,G)
  jkvar <- function(a) {
    k <- nrow(a)
    if(k<2L) return(rep(0,ncol(a)))
    (1-1/k)*colSums(sweep(a,2L,colMeans(a),"-")^2)
  }
  diffcols <- function(a) a[,lhs,drop=FALSE]-a[,rhs,drop=FALSE]
  function(z,x,ref,profile) {
    id <- z$id
    M <- z$B+1L
    n <- nrow(x)
    G <- z$G
    if (!isTRUE(n==z$reps && G==max(x$grid) && M>=2 && M==floor(M)))
      stop("Design mismatch in inference for ",id)
    ranks <- check(x,M,id)
    null <- z$family=="null"
    lev <- c(.01,.05,.10)
    tol <- c(.005,.010,.015)
    crit <- if (G>1) qt(.975,G-1L) else 0
    gm <- function(A) rowsum(A,x$grid,reorder=FALSE)*(G/n)
    grid_se <- function(A) {
      if (nrow(A)<2) return(rep(NA_real_,ncol(A)))
      sqrt(jkvar(A))/(nrow(A)-1)
    }
    # Envelope the grid-t interval (between-grid uncertainty) with a
    # conservative conditional interval. The grid-t component is approximate.
    rates <- do.call(rbind,lapply(seq_along(lev),function(i) {
      u <- lev[i]
      k <- floor(c(1,5,10)[i]*M/100)
      a <- (ranks<=k)*1
      rate <- colMeans(a)
      g <- gm(a)
      se <- grid_se(g)
      b <- kl_ci(rate,n)
      lo <- pmax(0,pmin(b$lo,rate-crit*se,na.rm=TRUE))
      hi <- pmin(1,pmax(b$hi,rate+crit*se,na.rm=TRUE))
      status <- rep(if (null) "unresolved" else NA_character_,length(methods))
      if (null && G>=5L && profile!="smoke" && abs(k/M-u)<1e-12) {
        status[lo>=u-tol[i] & hi<=u+tol[i]] <- "equiv"
        status[lo>u+tol[i]] <- "liberal"
        status[hi<u-tol[i]] <- "conservative"
      }
      data.frame(id=id,method=methods,nominal=u,reference=k/M,margin=tol[i],
                 trials=n,rejections=colSums(a),rate=rate,lo=lo,hi=hi,
                 grid_mcse=se,grid_min=apply(g,2,min),grid_max=apply(g,2,max),
                 status=status,row.names=NULL)
    }))
    out <- list(rates=rates)
    if (null) {
      # The sharp hypothesis asserts discrete uniformity conditional on EVERY
      # grid. Only under that hypothesis do all independent datasets conditional
      # on the grids have a common rank CDF, which permits the pooled DKW bound.
      # For a weaker marginal claim use Hoeffding over G independent grid CDFs,
      # unioned over M-1 ranks. It is often uninformative. Ties in adaptive
      # ranks can cause conservative departures without inflating type I error.
      u <- seq_len(M)/M
      out$rank <- do.call(rbind,lapply(seq_along(methods),function(i) {
        h <- histmat(ranks[,i],x$grid,M,G)
        cdf <- matrix(apply(h,2L,cumsum),M,G)*(G/n)
        gap <- rowMeans(cdf)-u
        j <- which.max(abs(gap))
        D <- abs(gap[j])
        data.frame(id=id,method=methods[i],trials=n,mean_p=mean(ranks[,i])/M,
                   F_half=mean(ranks[,i]<=floor(M/2)),D=D,worst_rank=j,
                   worst_cutoff=j/M,worst_gap=gap[j],grid_mcse=sd(cdf[j,])/sqrt(G),
                   max_grid_D=max(abs(cdf-u)),
                   p_bound=pclip(2*exp(-2*n*D^2)),
                   p_marginal=pclip(2*(M-1)*exp(-2*G*D^2)))
      }))
      return(out)
    }
    if (z$family=="stress") return(out)
    if (!z$family %in% c("alternative","local")) stop("Unknown inferential family")
    nr <- nrow(ref)
    R <- max(ref$grid)
    ref_ranks <- check(ref,M,z$null_id)
    if ("seed" %in% names(x) && "seed" %in% names(ref) && any(x$seed %in% ref$seed))
      stop("Test and null datasets reuse seeds")
    if ("node_seed" %in% names(x) && "node_seed" %in% names(ref) &&
        any(x$node_seed %in% ref$node_seed)) stop("Test and null grids reuse seeds")
    raw <- 1*(ranks<=floor(M/20))
    rate <- colMeans(raw)
    gap <- rate[lhs]-rate[rhs]
    raw_bounds <- pair_ci(raw)
    raw_se <- grid_se(diffcols(gm(raw)))
    raw_lo <- pmax(-1,pmin(raw_bounds$lo,gap-crit*raw_se,na.rm=TRUE))
    raw_hi <- pmin(1,pmax(raw_bounds$hi,gap+crit*raw_se,na.rm=TRUE))

    # Randomize at the empirical 5% cutoff in expectation. No coin flips
    # are needed. For each null jackknife replicate recompute the ENTIRE
    # calibration for both paired methods after deleting the same grid.
    cut <- prob <- heldout <- numeric(length(methods))
    scores <- matrix(0,n,length(methods))
    null_deletes <- matrix(0,R,length(methods))
    for (i in seq_along(methods)) {
      h <- histmat(ref_ranks[,i],ref$grid,M,R)
      # First column full null sample, then one deletion per null grid.
      f <- rowSums(h)
      H <- cbind(f,if(R>1L) f-h else f)
      N <- colSums(H)
      cs <- matrix(apply(H,2L,cumsum),M,R+1L)
      k <- max.col(t(sweep(20*cs,2L,N,">=")*1),ties.method="first")
      ij <- cbind(k,seq_along(k))
      count <- H[ij]
      lower <- cs[ij]-count
      p <- (N-20*lower)/(20*count)
      if (any(!is.finite(p) | p<0 | p>1)) stop("Invalid cutoff randomization")
      cut[i] <- k[1L]/M
      prob[i] <- p[1L]
      v <- ranks[,i]
      scores[,i] <- (v<k[1L]) + p[1L]*(v==k[1L])
      altfreq <- tabulate(v,nbins=M)
      b <- k[-1L]
      frac <- p[-1L]
      null_deletes[,i] <- (c(0,cumsum(altfreq))[b]+frac*altfreq[b])/n
      # Evaluate the recalibrated rule on the omitted null grid.
      heldout[i] <- if(R>1L) sum((cs[b,1L]-f[b])-lower[-1L]+
                              frac*h[cbind(b,seq_len(R))])/nr else NA_real_
    }
    power <- colMeans(scores)
    g <- gm(scores)
    alt_deletes <- if(G>1L) sweep(-g,2L,G*power,"+")/(G-1L) else g
    df <- min(G,R)-1L
    usable <- df>=4L && nr>=400L && profile!="smoke"
    t95 <- if(usable) qt(.975,df) else 1
    # Independent, paired delete-grid components for thresholds and powers.
    # Use a conservative conditional KL precision floor and one-rank floors.
    # This remains a Monte Carlo approximation for estimated cutoffs. At
    # saturation or zero jackknife variation do not report certainty.
    precision <- function(estimate,nulls,alts,conditional,lower) {
      v0 <- jkvar(nulls)
      v1 <- jkvar(alts)
      jk <- sqrt(v0+v1)
      floor <- pmax(estimate-conditional$lo,conditional$hi-estimate)/t95
      se <- sqrt(pmax(v0,1/nr^2)+pmax(v1,floor^2,1/n^2))
      ok <- usable & is.finite(se) & jk>1e-14
      list(se=ifelse(ok,se,NA_real_),jk=jk,ok=ok,
           lo=ifelse(ok,pmax(lower,estimate-t95*se),lower),
           hi=ifelse(ok,pmin(1,estimate+t95*se),1))
    }
    unc <- precision(power,null_deletes,alt_deletes,kl_ci(power,n),0)
    out$adjusted <- data.frame(id=id,method=methods,cutoff=cut,
       boundary_probability=prob,heldout=heldout,null_rate=colMeans(ref_ranks<=floor(M/20)),
       nominal_rate=rate,adjusted_power=power,lo=unc$lo,hi=unc$hi,se=unc$se,
       jackknife_se=unc$jk,informative=unc$ok,row.names=NULL)
    delta <- power[lhs]-power[rhs]
    prec <- precision(delta,diffcols(null_deletes),diffcols(alt_deletes),pair_ci(scores),-1)
    # Approximate probabilities for a two-sided zero-gap test and one-sided
    # practical superiority tests. Utility is two percentage points.
    ptest <- function(dir) {
      p <- rep(1,length(lhs))
      ok <- prec$ok
      if(any(ok)) {
        stat <- if(dir==0) abs(delta[ok]) else dir*delta[ok]-.02
        p[ok] <- pclip((1+(dir==0))*pt(-stat/prec$se[ok],df))
      }
      p
    }
    out$paired <- data.frame(id=id,method=mname,comparator=cname,
         raw_gap=gap,raw_lo=raw_lo,raw_hi=raw_hi,raw_se=raw_se,
         adj_gap=delta,adj_lo=prec$lo,adj_hi=prec$hi,adj_se=prec$se,
         adj_p=ptest(0),adj_lowmargin_p=ptest(-1),adj_highmargin_p=ptest(1),
         hs_power=power[lhs],other_power=power[rhs],jackknife_se=prec$jk,
         informative=prec$ok,row.names=NULL)
    out
  }
})


# ========================= PLOT =========================
# Printable report. Each number, caption and table has the same source for
# PDF, Markdown and plain text. The missing-data path publishes no verdict.
hs2_publish <- function(tabs, out, profile, complete, note=character()) {
  ascii <- function(x) {
    x <- iconv(as.character(x),to="ASCII//TRANSLIT",sub="?")
    x[is.na(x)] <- "--"
    trimws(gsub("[[:space:]]+"," ",x))
  }
  ok <- isTRUE(complete)
  science <- ok && identical(profile,"production")
  status <- if (!ok) "INCOMPLETE" else if (science) "COMPLETE" else "TECHNICAL CHECK ONLY"
  notes <- ascii(unlist(note,use.names=FALSE))
  notes <- notes[nzchar(notes)]
  ink <- "#163047"; gray <- "#455F72"; teal <- "#00685E"; clay <- "#9B3921"
  pale <- "#E9F4F0"; tint <- "#F9EFEA"; line <- "#C9D7DD"
  title <- "Hankel-Stein | Wishart goodness of fit | Study 2"
  grDevices::pdf(file.path(out,"SUMMARY.pdf"),width=8.5,height=11,
    paper="special",onefile=TRUE,family="Helvetica",title=title,useDingbats=FALSE)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device),add=TRUE)
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="Helvetica",ps=12)
  left <- 45; right <- 567; W <- right-left
  pg <- 0L
  y <- 0
  bodytext <- paste(toupper(profile),status,sep="  /  ")
  md <- c(paste("#",title),"",paste0("**",bodytext,"**"),"")
  txt <- c(title,bodytext,"")
  put <- function(a,b=a) {md <<- c(md,a); txt <<- c(txt,b)}
  wide <- function(s,fs,font=1) strwidth(s,units="inches",cex=fs/12,font=font)*72
  label <- function(x,y,s,fs=10,col=ink,font=1,adj=0,avail=W) {
    s <- ascii(s)[1]
    if (!length(s)||!nzchar(s)) return(invisible())
    w <- wide(s,fs,font)
    if (w>avail) fs <- fs*avail/w
    text(x,y,s,col=col,font=font,cex=fs/12,adj=c(adj,0.5))
  }
  nextpage <- function(name,topic) {
    pg <<- pg+1L
    plot.new(); plot.window(xlim=c(0,612),ylim=c(792,0))
    label(left,29,"WISHART GOODNESS OF FIT    /    STUDY 2",9,teal,2)
    label(right,29,toupper(topic),9,gray,2,1,255)
    segments(left,43,right,43,col=teal,lwd=1.7)
    label(left,68,name,22,ink,2)
    segments(left,748,right,748,col=line,lwd=0.9)
    label(left,765,bodytext,9,if(science) teal else clay,2)
    label(right,765,paste0("Hankel-Stein   /   ",sprintf("%02d",pg)),9,gray,2,1)
    y <<- 93
    put(c("",paste("##",name),""),c("",toupper(name),strrep("-",nchar(name)),""))
  }
  heading <- function(s) {
    label(left,y+10,s,13,teal,2)
    y <<- y+24
    put(c(paste("###",s),""),c(s,""))
  }
  paragraph <- function(s,box=FALSE,subtle=FALSE,fs=10.8,alert=FALSE) {
    s <- ascii(paste(s,collapse=" "))
    if (!nzchar(s)) return(invisible())
    pad <- if(box) 10 else 0
    words <- strsplit(s," ",fixed=TRUE)[[1L]]
    ln <- character(); part <- ""
    for(w in words) {
      trial <- if(nzchar(part)) paste(part,w) else w
      if(nzchar(part) && wide(trial,fs)>W-2*pad-2) {ln <- c(ln,part); part <- w}
      else part <- trial
    }
    ln <- c(ln,part)
    dy <- fs*1.33
    if(box) {
      rect(left,y,right,y+2*pad+length(ln)*dy,col=if(alert)tint else pale,border=NA)
      rect(left,y,left+2.8,y+2*pad+length(ln)*dy,col=if(alert)clay else teal,border=NA)
    }
    for(i in seq_along(ln))
      label(left+pad,y+pad+(i-.5)*dy,ln[i],fs,if(subtle)gray else ink,avail=W-2*pad)
    y <<- y+2*pad+length(ln)*dy+10
    put(c(paste0(if(box)"> " else "",s),""),c(strwrap(s,width=99),""))
  }
  small <- function(s) paragraph(s,subtle=TRUE,fs=9.7)
  tableout <- function(cols,rows,widths,dy=19,fs=9.8,lalign=1L,signed=integer()) {
    if (!length(rows)) {small("No matching records in this profile."); return(invisible())}
    mat <- rbind(cols,do.call(rbind,rows))
    mat[] <- ascii(mat)
    stopifnot(length(widths)==ncol(mat))
    xs <- left+c(0,cumsum(W*widths/sum(widths)))
    for (i in seq_len(nrow(mat))) {
      if (i==1 || (i%%2L)==0L)
        rect(left,y,right,y+dy,col=if(i==1) ink else "#F1F5F6",border=NA)
      for (j in seq_len(ncol(mat))) {
        s <- mat[i,j]; color <- if(i==1) "white" else ink
        if(i>1 && j %in% signed) {
          if (startsWith(s,"+")) color <- teal
          if (grepl("^-[0-9]",s)) color <- clay
        }
        align <- as.integer(!j %in% lalign)
        label(if(align) xs[j+1L]-5 else xs[j]+5,y+dy/2,s,
              if(i==1) fs*.96 else fs,color,if(i==1) 2 else 1,align,diff(xs)[j]-10)
      }
      y <<- y+dy
    }
    segments(left,y,right,y,col=line); y <<- y+9
    mdrows <- apply(mat,1,function(x) paste0("| ",paste(x,collapse=" | ")," |"))
    txtmat <- sapply(seq_len(ncol(mat)),function(j)format(mat[,j],justify=if(j %in% lalign)"left" else "right"))
    put(c(mdrows[1],paste0("|",strrep(" --- |",ncol(mat))),mdrows[-1],""),
        c(apply(txtmat,1,paste,collapse="  "),""))
  }
  saveout <- function(){
    if(length(notes)) {
      put(c("### Run record","",paste("-",notes),""),c("Run record",notes,""))
    }
    writeLines(md,file.path(out,"SUMMARY.md"),useBytes=TRUE)
    writeLines(txt,file.path(out,"SUMMARY.txt"),useBytes=TRUE)
    invisible(NULL)
  }
  if(!ok) {
    nextpage("Incomplete study","Run status")
    paragraph("Do not use this run for scientific conclusions. A complete, verified set of results was unavailable. The report withholds all performance comparisons.",TRUE,alert=TRUE)
    heading("Run record")
    if(length(notes)) for(z in head(notes,9L)) {
      if(y>525) break
      paragraph(substr(z,1,245),fs=10)
    }
    heading("Recovery")
    paragraph("Read tables/audit.csv if available, then inspect the Slurm error logs. Keep the same plan and checkpoints. Resolve the first reported failure and resubmit job_script_2.sh for this run. Use report-only mode only if sampling has finished.")
    small("See SUMMARY.txt for the complete run record. A successful process exit alone does not certify the scientific analysis.")
    return(saveout())
  }
  rows <- function(x,...) {
    if(!is.data.frame(x) || !nrow(x)) return(data.frame())
    mask <- rep(TRUE,nrow(x))
    for(k in list(...)) mask <- mask & (k %in% TRUE)
    x[which(mask),,drop=FALSE]
  }
  num <- function(x,digits=1,signed=FALSE) {
    if(!length(x) || !is.finite(x[1L])) return("--")
    z <- round(x[1L],digits)
    if(z==0) z <- 0
    paste0(if (signed && z>0) "+" else "",sprintf("%.*f",digits,z))
  }
  gap <- function(v,k=2) num(100*v,k,TRUE)
  pct <- function(v,k=1) {z <- num(100*v,k); if(z=="--") z else paste0(z,"%")}
  avg <- function(v) if(any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_
  med <- function(v) if(any(is.finite(v))) median(v[is.finite(v)]) else NA_real_
  count <- function(v) format(v,scientific=FALSE,trim=TRUE,big.mark=",")
  ratio <- function(x,n) if(length(n)&&n>0) paste0(x,"/",n) else "--"
  interval <- function(l,h,k=1) {
    if(!length(l)||!length(h)||!is.finite(l[1L])||!is.finite(h[1L])) return("--")
    paste0("[",num(100*l,k),", ",num(100*h,k),"]")
  }
  nameset <- c(HS="HS",direct="Direct Hankel",laplace="Laplace",moment="Moments",
    HS_tuned="Tuned HS",direct_tuned="Tuned Hankel",laplace_tuned="Tuned Laplace",
    direct_common="Hankel at HS weight",laplace_common="Laplace at HS weight",
    HS_adapt="Adaptive HS",direct_adapt="Adaptive Hankel",laplace_adapt="Adaptive Laplace")
  name <- function(id) if(id %in% names(nameset)) unname(nameset[id]) else as.character(id)
  families <- c(HS="Reference",HS_tuned="Tuned",HS_adapt="Adaptive")
  hsm <- names(families)
  meth <- list(HS=c("direct","laplace","moment"),
               HS_tuned=c("direct_tuned","laplace_tuned","moment"),
               HS_adapt=c("direct_adapt","laplace_adapt","moment"))
  pl <- tabs$paired; ra <- tabs$rates; rk <- tabs$rank; d <- tabs$design
  if(is.null(pl)) pl <- data.frame()
  if(!is.null(d$phase)) d <- rows(d,d$phase=="test")
  if(!"mechanism" %in% names(pl)) pl$mechanism <- pl$scenario
  if(!"useful" %in% names(pl)) pl$useful <- rep("unresolved",nrow(pl))
  if(NROW(rk)>0) rk$holm <- p.adjust(rk$p_bound,method="holm")
  r5 <- rows(ra,ra$family=="null",abs(ra$nominal-.05)<1e-9)
  band <- function(zz) ratio(sum(zz$status=="equiv",na.rm=TRUE),nrow(zz))
  strata <- function(v) ifelse(grepl("boundary|guard",v),"edge","regular")
  hs <- rows(r5,r5$method=="HS")
  reg <- rows(hs,strata(hs$regime)=="regular")
  edge <- rows(hs,strata(hs$regime)=="edge")
  fixed <- rows(pl,pl$family=="alternative")
  localp <- rows(pl,pl$family=="local")
  eligible <- function(x) rows(x,x$both_ok,is.finite(x$adj_gap))
  vs <- function(x,a,b) rows(x,x$method==a,x$comparator==b)
  bal <- function(v) if(nrow(v)) avg(vapply(split(v$adj_gap,v$mechanism),avg,numeric(1))) else NA_real_
  useful <- function(v) {
    if (!nrow(v) || !science) return("--")
    paste(sum(v$useful=="HS",na.rm=TRUE),sum(v$useful=="other",na.rm=TRUE),sep=" / ")
  }
  caseid <- function(v) paste0("#",v$id,"  ",gsub("_"," ",v$scenario),"  (",v$m,", ",v$n,")")
  section_r <- function(g) rows(fixed,fixed$method==g,fixed$comparator %in% meth[[g]])
  production <- function(s) if(science) s else "Technical exercise only. Trial counts and tuning settings are for checking the workflow. No scientific interpretation is supported."
  # 1. Decision and scope.
  main <- eligible(vs(fixed,"HS","direct"))
  common <- eligible(vs(fixed,"HS_tuned","direct_common"))
  verdict <- function(w) {
    if (!nrow(w)) return("No fixed setting qualified for a size-screened comparison with direct Hankel.")
    nw <- sum(w$useful=="HS",na.rm=TRUE); nl <- sum(w$useful=="other",na.rm=TRUE)
    if (nw && nl) return("The benefit of the Stein operator varies by alternative. Both directions show practically important differences at the common reference weight.")
    if (nw) return("The Stein operator produced a meaningful gain in some settings at the reference weight. Limit claims to the alternatives and null settings supported by the comparisons.")
    if (nl) return("At the reference weight, some alternatives favor direct Hankel by a meaningful margin. No qualifying setting shows a gain of that magnitude for the Stein operator.")
    "No clear advantage beyond the prespecified margin was established in either direction at the reference weight. This leaves the practical ranking open."
  }
  nextpage("Does the Stein operator improve detection?","Decision")
  action <- if(!nrow(reg)) "No regular setting was assessed." else
    if(any(reg$status %in% c("liberal","conservative")))
      "Restrict 5% use to validated settings. Some regular nulls fell outside the size band." else
    if(all(reg$status %in% "equiv")) "Reference HS met the 5% size criterion throughout the regular settings tested." else
      "Restrict 5% use to validated settings. Calibration is unresolved for some regular nulls."
  paragraph(production(paste(action,verdict(main))),TRUE,alert=!science)
  heading("Scope of the evidence")
  paragraph(sprintf("The held-out study used %s simulated datasets in %d null, %d fixed, %d local and %d stress settings. Each main trial used %s bootstrap refits and %s integration points per weight. HS denotes Hankel-Stein. Direct Hankel uses the same kernel without the Stein derivative.",
     count(sum(d$reps)),sum(d$family=="null"),sum(d$family=="alternative"),sum(d$family=="local"),sum(d$family=="stress"),
     paste(unique(d$B),collapse="/"),paste(unique(d$L),collapse="/")))
  heading("Reference HS versus each competitor at 5%")
  tab <- lapply(meth$HS,function(b) {
    v <- vs(fixed,"HS",b); w <- eligible(v)
    c(name(b),ratio(nrow(w),nrow(v)),pct(avg(w$hs_power)),pct(avg(w$other_power)),gap(avg(w$adj_gap)),gap(med(w$adj_gap)),useful(w))
  })
  tableout(c("Competitor","Eligible","HS power","Rival","Mean gap","Median","HS / rival"),tab,c(101,62,72,62,78,67,80),22,signed=5:6)
  small("A setting qualifies when both 95% null intervals lie inside 4-6%. Powers use a separate empirical size correction. Gaps are HS minus competitor in percentage points (pp). The last column counts meaningful leads in each direction after multiplicity correction.")
  heading("Calibration of the reference test")
  paragraph(sprintf("At 5%%, %s regular matrix settings and %s boundary or safeguard settings met the size criterion. A full-distribution rank check flagged %s null settings for reference HS after Holm adjustment. A good rejection rate at one cutoff need not imply uniform p-values.",band(reg),band(edge),
     ratio(sum(rk$method=="HS" & rk$holm<.05,na.rm=TRUE),sum(rk$method=="HS",na.rm=TRUE))))
  heading("Does HS beat all three competitors in the same setting?")
  jt <- tabs$joint
  if(NROW(jt)) {
    joint <- function(k) {
      a <- rows(jt,jt$family=="alternative",jt$method==k,jt$all_ok)
      if(!nrow(a)) return("no eligible settings")
      sprintf("%d of %d",sum(a$first_leads==3L),nrow(a))
    }
    paragraph(sprintf("Among fixed alternatives where all four tests passed the size check, HS had a meaningful lead over every rival in the following counts. Reference HS had %s, separately tuned HS had %s and adaptive HS had %s. The eligible sets can differ. See joint.csv for the individual settings.",joint("HS"),joint("HS_tuned"),joint("HS_adapt")))
  } else {
  paragraph(sprintf("With the original integration weight, HS versus direct Hankel has a mean adjusted gap of %s pp among %d eligible fixed settings. Using the frozen HS weight for both gives %s pp among %d. These subsets can differ. Separate tuning instead compares the best training choices available to each method.",
    gap(avg(main$adj_gap)),nrow(main),gap(avg(common$adj_gap)),nrow(common)))
  }
  small("A meaningful lead requires evidence beyond 2 pp using approximate paired grid jackknife tests. Holm correction covers both directions and the full panel of fixed and local contrasts. Absence of a lead is inconclusive. See pages 2-3 for calibration and power, 4-5 for alternatives, 6 for weights and 7 for robustness.")
  # Graphic duplicates the page 2 counts. Omit when there is no extra space.
  if(y<621 && nrow(hs)) {
    label(left,y+10,"5% size checks across all null settings",13,teal,2)
    pal <- c(equiv=teal,liberal=clay,conservative="#526F90",unresolved="#D8E0E4")
    for(j in seq_along(hsm)) {
      z <- rows(r5,r5$method==hsm[j])
      bars <- table(factor(z$status,levels=names(pal)))
      if(!sum(bars))next
      y0 <- y+33+20*(j-1)
      label(left,y0,paste(families[j],"HS"),10,ink,2,avail=88)
      xx <- left+90+c(0,cumsum(bars))*(W-90)/sum(bars)
      for(i in which(bars>0)) {
        rect(xx[i],y0-7,xx[i+1],y0+7,col=pal[i],border=NA)
        if(xx[i+1]-xx[i]>20)label(mean(xx[i+(0:1)]),y0,bars[i],9,if(i==4L) ink else "white",2,.5)
      }
    }
    for(i in 1:4) {
      x <- left+90+(i-1)*105
      rect(x,y+92,x+8,y+100,col=pal[i],border=NA)
      label(x+13,y+96,c("Within band","High","Low","Unresolved")[i],9,gray)
    }
  }
  # 2. Calibration.
  nextpage("Where does size hold?","Null calibration")
  paragraph("Within means the entire pointwise interval lies in the target band. High or low means it lies entirely outside. Crossing an edge leaves the result open. The 1%, 5% and 10% bands are 0.5-1.5%, 4-6% and 8.5-11.5%, respectively.")
  nu <- rows(d,d$family=="null")
  limits <- function(v) {
    if(!any(is.finite(v))) return("--")
    paste(count(unique(range(v,finite=TRUE))),collapse=" to ")
  }
  if(nrow(nu)) small(sprintf("Each null setting used %s datasets across %s integration grids. The 95%% intervals cover both a conservative conditional bound and an approximate between-grid t interval.",limits(nu$reps),limits(nu$G)))
  whichm <- c("HS","direct","laplace","moment","HS_tuned","direct_tuned","laplace_tuned","HS_adapt","direct_adapt","laplace_adapt")
  tab <- lapply(whichm,function(m) {
    v <- rows(r5,r5$method==m); u <- rows(rk,rk$method==m)
    tt <- function(q) band(rows(ra,ra$method==m,ra$family=="null",abs(ra$nominal-q)<1e-9))
    c(name(m),tt(.01),band(v),tt(.1),vapply(c("liberal","conservative","unresolved"),function(a) sum(v$status==a,na.rm=TRUE),numeric(1)),
      pct(med(u$D)),ratio(sum(u$holm<.05,na.rm=TRUE),nrow(u)))
  })
  tableout(c("Method","In 1%","In 5%","In 10%","High","Low","Open","Med. D","Flags"),tab,c(103,51,51,54,46,41,45,65,55),18)
  small("High, low and open refer to 5%. D is the maximum CDF gap from uniform bootstrap ranks. Flags use the conditional bound with Holm correction across null settings and methods. Grids are shared within blocks. Marginal grid bounds appear in rank.csv.")
  heading("Reference HS at the most informative null settings")
  ids <- unique(c(which(hs$orig_id %in% 16),order(abs(hs$rate-.05),decreasing=TRUE)))
  tab <- lapply(head(ids,6L),function(i) {
    v <- hs[i,]
    c(v$id,v$m,v$n,num(v$alpha,3),v$scale,pct(v$rate,2),interval(v$lo,v$hi,2),v$status)
  })
  tableout(c("ID","m","n","Shape","Scale","Rate","95% interval (%)","Status"),tab,c(40,31,41,68,70,65,114,93),18,lalign=c(1,5,8))
  small("The first run rejected in 3.52% of null samples at m=2, n=10, shape 4 and identity scale (old ID 16). Its repeat appears first when available, then the largest absolute departures from 5%. IDs in these tables refer to the new design.")
  stress <- rows(ra,ra$family=="stress",ra$method=="HS",abs(ra$nominal-.05)<1e-9)
  if(nrow(stress)) paragraph(paste0("Dependent observations. Reference HS rejection reached ",pct(max(stress$rate,na.rm=TRUE))," in the serial-dependence challenge. These observations lie outside the independent null. The reported size checks apply only to independent samples."),TRUE,alert=TRUE)
  # 3. Paired inference.
  nextpage("Power at comparable size","Paired contrasts")
  paragraph("Each pair uses the same datasets. Raw gaps use p <= 0.05. Adjusted gaps use separate cutoffs at 5% on independent null data with fractional rejection at the boundary. The design null can differ from the best Wishart fit to an alternative.")
  make_contrast <- function(a,b,src=fixed) {
    v <- vs(src,a,b); w <- eligible(v)
    c(families[a],name(b),ratio(nrow(w),nrow(v)),gap(avg(w$raw_gap)),gap(avg(w$adj_gap)),gap(bal(w)),useful(w))
  }
  tab <- list()
  for(a in hsm) for(b in meth[[a]]) tab[[length(tab)+1L]] <- make_contrast(a,b)
  heads <- c("HS rule","Comparator","In scope","Raw","Adjusted","Balanced","HS / rival")
  widths <- c(70,117,66,56,72,74,70)
  tableout(heads,tab,widths,20,lalign=c(1,2),signed=4:6)
  small("In scope = size-eligible fixed settings / all fixed settings. Raw and adjusted columns average gaps in pp over the same eligible settings. Balanced gives equal weight to each represented mechanism. These descriptive averages carry no joint confidence guarantee.")
  heading("Isolate the operator and measure the effect of tuning")
  extra <- list(c("HS_tuned","direct_common"),c("HS_tuned","laplace_common"),c("HS_tuned","HS"),
    c("HS_adapt","HS"),c("HS_adapt","HS_tuned"))
  tableout(heads,lapply(extra,function(a)make_contrast(a[1],a[2])),widths,19,lalign=c(1,2),signed=4:6)
  small("At HS weight means the same learned nodes and weighting rule are used on both sides. HS / rival counts leads larger than 2 pp supported after Holm correction. A power ceiling can leave a contrast unresolved.")
  heading("Local alternatives")
  tab <- lapply(meth$HS,function(b) make_contrast("HS",b,localp))
  tableout(heads,tab,widths,19,lalign=c(1,2),signed=4:6)
  small("Local alternatives change with n. Counts combine different mechanisms. The full paired table includes settings excluded from these comparisons, flags for both size checks and uncertainty from fitting the null cutoffs.")
  # 4. Matrix of mechanisms.
  nextpage("Which departures matter?","Alternatives")
  paragraph("These are mean adjusted power gaps in pp for reference HS within each mechanism. All three comparisons use the same settings, requiring every method to meet the size criterion. Dashes indicate no qualifying setting. The mechanisms have different difficulty and representation.")
  fref <- section_r("HS")
  four <- table(eligible(fref)$id)
  both <- rows(fref,fref$id %in% as.numeric(names(four)[four==3L]))
  mechs <- sort(unique(as.character(fref$mechanism)))
  mechanism_name <- function(i) {
    map <- c(mixture="Correlation mixtures",directional="Orientation",lognormal="Lognormal",inverse="Inverse Wishart",shape_mix="Shape mixtures",contamination="Contamination",trace_fixed="Fixed trace",copula_weak="Weak copula",bartlett_skew="Skewed Bartlett",tail_f16="Heavy tails",bartlett_m4="Bartlett M4",bartlett_m6="Bartlett M6")
    if (i %in% names(map)) unname(map[i]) else gsub("_"," ",i)
  }
  tab <- lapply(head(mechs,14),function(i){
    a <- rows(both,both$mechanism==i)
    c(mechanism_name(i),ratio(length(unique(a$id)),length(unique(fref$id[fref$mechanism==i]))),
      pct(avg(a$hs_power)),vapply(meth$HS,function(b) gap(avg(a$adj_gap[a$comparator==b])),character(1)))
  })
  tableout(c("Mechanism","All pass","HS power","vs Hankel","vs Laplace","vs moments"),tab,c(137,64,75,78,79,89),18.5,signed=4:6)
  small("M4 and M6 replace one independent off-diagonal entry in the Bartlett factor. They preserve its first four or six normal moments and the determinant law. Population matrix covariance is unchanged. Finite-sample variability of the estimated covariance can still differ.")
  heading("Do the transforms separate matched alternatives?")
  tab <- list()
  for(a in hsm) for(k in c("bartlett_m4","bartlett_m6")) {
    v <- rows(section_r(a),section_r(a)$mechanism==k)
    okid <- table(eligible(v)$id)
    w <- rows(v,v$id %in% as.numeric(names(okid)[okid==3L]))
    tab[[length(tab)+1L]] <- c(families[a],if(k=="bartlett_m4")"M4" else "M6",ratio(length(unique(w$id)),length(unique(v$id))),
      pct(avg(w$hs_power)),vapply(meth[[a]],function(b) pct(avg(w$other_power[w$comparator==b])),character(1)))
  }
  tableout(c("HS rule","Match","All pass","HS","Hankel","Laplace","Moments"),tab,c(89,65,74,69,74,72,79),18,lalign=c(1,2))
  small("Bottom table entries are adjusted powers. Each row requires all four procedures in that row to pass. Compare rows only after checking their eligible settings. Power near 5% for all methods suggests the departure is hard at the sample sizes examined.")
  heading("What each competitor detects")
  paragraph("Direct Hankel compares the empirical matrix Bessel transform with exp(-tr T). Laplace compares the empirical Laplace transform with det(I + T/a)^(-a). Here T is an integration point and a is the fitted shape. The moment test measures the squared Frobenius distance of a standardized covariance matrix from the identity.",fs=10.2)
  # 5. Concrete examples.
  nextpage("How large are the differences?","Effect sizes")
  paragraph("The table selects the largest and smallest adjusted gaps against each rival for reference HS among eligible fixed settings. These are extremes selected after seeing the data. Pointwise intervals do not account for that selection. IDs identify the full parameters in design.csv.")
  extremes <- list()
  for(b in meth$HS) {
    v <- eligible(vs(fixed,"HS",b))
    for(i in unique(c(which.max(v$adj_gap),which.min(v$adj_gap)))) {
      a <- v[i,]
      extremes[[length(extremes)+1L]] <- c(name(b),caseid(a),pct(a$hs_power),pct(a$other_power),gap(a$adj_gap),interval(a$adj_lo,a$adj_hi,2))
    }
  }
  tableout(c("Comparator","Setting (m, n)","HS","Rival","Gap","95% interval (pp)"),extremes,c(82,164,51,52,56,117),22,9.6,c(1,2),5)
  heading("Replication of the original study")
  old <- tabs$baseline
  get_repeat <- function(b) {
    z <- vs(fixed,"HS",b)
    if(!is.data.frame(old)||!nrow(old))return(data.frame())
    a <- rows(old,old$method==b,old$family=="alternative")
    z$first_gap <- a$adj_gap[match(z$orig_id,a$orig_id)]
    z$first_ok <- a$eligible[match(z$orig_id,a$orig_id)]
    rows(z,is.finite(z$first_gap),is.finite(z$adj_gap))
  }
  tab <- lapply(meth$HS,function(b){
    z <- get_repeat(b); a <- rows(z,z$first_ok,z$both_ok)
    c(name(b),ratio(nrow(a),nrow(z)),gap(avg(a$first_gap)),gap(avg(a$adj_gap)),gap(avg(a$adj_gap-a$first_gap)),
      num(100*med(abs(a$adj_gap-a$first_gap)),2))
  })
  tableout(c("Competitor","Repeats","Run 1","Run 2","Change","Median abs. change"),tab,c(108,80,75,75,77,107),20,signed=3:5)
  small("Repeats = eligible in both runs / exact fixed settings repeated. Gaps use the same cells in each run. Change is the mean difference in gaps, and the last column shows the median absolute difference. No samples were pooled across runs.")
  heading("Contrasts that motivated the second run")
  prior <- list(c(83,"direct"),c(136,"direct"),c(102,"moment"),c(89,"moment"))
  tab <- list()
  for(z in prior) {
    x <- get_repeat(z[2]); v <- rows(x,x$orig_id==as.integer(z[1]))
    if(nrow(v)) tab[[length(tab)+1L]] <- c(z[1],caseid(v[1,]),name(z[2]),gap(v$first_gap),gap(v$adj_gap),
       if(isTRUE(v$both_ok[1])) "Yes" else "No")
  }
  tableout(c("Old ID","Current setting (m, n)","Competitor","Run 1","Run 2","In scope"),tab,c(51,161,98,69,70,73),19,9.7,c(1,2,3),4:5)
  small("The four anchors were chosen from run 1. Their adjusted gaps are shown regardless of eligibility. In scope refers to the size screen in run 2. See paired.csv for their nominal gaps.")
  heading("How much does the size screen affect the comparison?")
  allgaps <- vapply(meth$HS,function(b) gap(avg(vs(fixed,"HS",b)$adj_gap)),character(1))
  paragraph(sprintf("Including all fixed settings gives mean adjusted gaps of %s pp against direct Hankel, %s pp against Laplace and %s pp against moments. Compare with page 1. This exploratory calculation includes settings where the nominal test may be miscalibrated.",
     allgaps[1],allgaps[2],allgaps[3]),fs=10.2)
  # 6. Tuning.
  nextpage("What does the integration weight add?","Tuning")
  paragraph("Tuned procedures freeze a separate weight for each dimension and transform before testing fresh datasets. Adaptive procedures pool the original weight, a prior candidate and the three training winners. Each transform recalibrates its minimum p-value by joint bootstrap ranks.")
  heading("Frozen choices from the training phase")
  sel <- tabs$selection
  tab <- lapply(seq_len(min(6L,NROW(sel))),function(i){
    x <- sel[i,]; c(x$m,name(as.character(x$method)),as.character(x$weight_id),num(x$beta,3),num(x$mu,3))
  })
  tableout(c("m","Transform","Weight ID","Shape","Mean trace"),tab,c(50,147,115,90,120),20,lalign=c(1,2,3))
  small("The original integration law has shape (m+1)/2 and mean trace 1.25. Comparing different tuned weights measures the practical procedures. A common weight better isolates the effect of the derivative.")
  heading("Strongest and weakest comparisons at the HS weight")
  tab <- list()
  for(b in c("direct_common","laplace_common")) {
    v <- eligible(vs(fixed,"HS_tuned",b))
    for(i in unique(c(which.max(v$adj_gap),which.min(v$adj_gap)))) {
      a <- v[i,]
      tab[[length(tab)+1L]] <- c(if(b=="direct_common")"Direct Hankel" else "Laplace",caseid(a),pct(a$hs_power),pct(a$other_power),
         gap(a$adj_gap),interval(a$adj_lo,a$adj_hi,2))
    }
  }
  tableout(c("Comparator","Setting (m, n)","HS","Rival","Gap","95% interval (pp)"),tab,c(82,164,51,52,56,117),20,9.6,c(1,2),5)
  small("These selected extremes reuse the same eligibility rule as page 5. Gaps are in percentage points. For formal evidence see the multiplicity-adjusted flags for each individual comparison.")
  v075 <- eligible(vs(fixed,"HS_075","HS"))
  if(nrow(v075)) small(sprintf("Mean trace 0.75 changed HS power by %s pp on average across %d eligible fixed settings. See HS_075 in paired.csv.",gap(avg(v075$adj_gap)),nrow(v075)))
  heading("How often did the adaptive rule help?")
  tab <- lapply(c("HS","HS_tuned","direct_adapt","laplace_adapt","moment"),function(b){
    w <- eligible(vs(fixed,"HS_adapt",b))
    c(name(b),nrow(w),gap(med(w$adj_gap)),gap(avg(w$adj_gap)),useful(w))
  })
  tableout(c("Against","Eligible","Median gap","Mean gap","Adaptive HS / rival"),tab,c(120,65,95,87,155),18,signed=3:4)
  small("Results condition on one training split. Adaptive rank ties can make the test conservative. Check its null rejection rates on page 2.")
  # 7. Diagnostic sensitivity and reproducibility.
  nextpage("Do the decisions depend on implementation?","Robustness")
  heading("Estimation under the null")
  fit <- tabs$fit
  tab <- list()
  if(NROW(fit)) for(cl in c("regular","edge")) {
    z <- rows(fit,strata(fit$regime)==cl)
    if(nrow(z))tab[[length(tab)+1L]] <- c(if(cl=="regular")"Regular" else "Boundary / safeguards",nrow(z),
      num(med(z$alpha_bias_pct)),num(med(z$alpha_rmse_pct)),num(med(z$sigma_rmse_pct)),
      num(med(z$omega_rmse_pct)),pct(med(z$clip)))
  }
  tableout(c("Regime","Cases","Bias","Shape","Scale","Precision","Clipped"),tab,c(135,49,54,63,62,83,76),19)
  small("Medians across settings. Bias is signed relative shape bias in percent. Shape, scale and precision are relative root mean squared errors in percent. Precision equals half the inverse scale. Clipped is the fraction of shape estimates at m - 0.5 + 1/n^2 or 100n.")
  heading("Paired sensitivity checks for reference HS")
  dx <- tabs$diagnostic
  tab <- list()
  if(NROW(dx)) for(ch in unique(as.character(dx$change))) {
    z <- rows(dx,dx$change==ch)
    a <- rows(z,z$family=="null")
    lab <- c(main="Reference",fresh_grid="Fresh grid",fitted_scale="Resample fitted scale",bias_corrected="Shape correction",
      oracle_shape="True shape generator",oracle="True null generator",known_shape="Known shape",known_scale="Known scale",
      known_both="Both parameters known",single_pilot="Single bootstrap subset",double_pilot="Double bootstrap subset")
    tab[[length(tab)+1L]] <- c(if(ch %in% names(lab)) lab[ch] else ch,nrow(z),count(sum(z$valid)),
       pct(med(a$rate),2),pct(med(a$cdf_gap),2),if(ch=="main")"--" else pct(med(z$flip),2))
  }
  tableout(c("Change","Cases","Trials","Null size","Null D","Flip rate"),head(tab,16L),c(154,58,87,80,69,74),16.4,9.3)
  small("B changes bootstrap count, L the number of integration points. Null size and D are medians of the 5% rejection rate and maximum rank CDF gap across null cases. Flip rate is the median fraction of decisions changed versus reference HS across all cases. The double bootstrap uses the matched single-bootstrap subset. See sensitivity_pairs.csv for changes in all three gaps.")
  paragraph("True generators still refit both parameters. Known-parameter tests use extra information in the statistic itself. These are exploratory controls. Additional resampling addresses Monte Carlo noise but cannot remove systematic distortion in a fitted reference law.",fs=10.2)
  small("For reproducibility inspect the saved plan and audit.csv. Under tables/ consult rates.csv, rank.csv, paired.csv, adjusted.csv, fit.csv and diagnostic.csv. Table probabilities and gaps are proportions unless marked as percentages. A dash indicates an unavailable or inapplicable entry.")
  saveout()
}


# ========================= SAMPLING =========================
# State files use a checksum over a canonical R serialization (version 2
# expands ALTREP vectors). The temporary digest file lives on node-local TMP.
# Storage per trial is independent of the number of bootstrap refits.
hs2_files <- c("simulations_Hankel_Stein_2.R","job_script_2.sh","batchtools.slurm_2.tmpl")
hs2_hash <- function(x) {
  f <- tempfile("hs2-digest-")
  on.exit(unlink(f))
  saveRDS(x,f,compress=FALSE,version=2)
  h <- file_md5(f)
  if(is.na(h)) stop("Could not checksum record")
  h
}
hs2_save <- function(x,path) {
  stopifnot(is.list(x),is.null(x[["checksum"]]))
  x$checksum <- hs2_hash(x)
  atomic_save(x,path)
}
hs2_read <- function(path,keep=FALSE) {
  if(!file.exists(path)) stop("Missing ",path)
  x <- readRDS(path)
  sig <- x[["checksum"]]; x$checksum <- NULL
  if(!is.character(sig) || !identical(hs2_hash(x),sig)) stop("Invalid checksum: ",path)
  if (keep) x$checksum <- sig
  x
}
hs2_join <- function(rows) {
  rows <- Filter(Negate(is.null),rows)
  if(!length(rows)) return(NULL)
  r <- do.call(rbind,unname(rows))
  rownames(r) <- NULL
  r
}
hs2_path <- function(out,key) file.path(out,paste0(key,".rds"))
hs2_num <- function(name,default) {
  y <- as.numeric(Sys.getenv(name,as.character(default)))
  if(!is.finite(y) || y<=0) stop("Invalid ",name)
  y
}
hs2_config <- function(profile,train) {
  switch(profile,
    smoke=list(B=19L,L=12L,G=2L),
    pilot=if(train) list(B=99L,L=16L,G=5L) else list(B=199L,L=64L,G=8L),
    production=if(train) list(B=199L,L=48L,G=16L) else list(B=999L,L=256L,G=24L),
    stop("Unknown simulation profile"))
}
hs2_sources <- function() {
  h <- tools::md5sum(hs2_files)
  if(anyNA(h)) stop("Keep all three original run-2 files together")
  h
}
hs2_activate <- function(out,setup) {
  if(!setup$native) return(invisible(FALSE))
  if(!identical(file_md5(hs_dll(out)),setup$dll_md5)) stop("Native library does not match the saved plan")
  load_accelerator(hs_dll(out))
}
hs2_prepare <- function(out,profile,nodes,workers,only) {
  if(!only && profile=="production" && (nodes!=20L || workers!=64L))
    stop("Production requires 20 x 64 for Monte Carlo")
  for (k in c("","log","build","benchmark","test","train","diag","data","reduced","errors"))
    dir.create(file.path(out,k),recursive=TRUE,showWarnings=FALSE)
  fn <- hs2_path(out,"setup")
  if(file.exists(fn)) {
    s <- hs2_read(fn)
    if(!identical(s$sources,hs2_sources()) || s$profile!=profile || s$revision!=3L ||
       (!only && (s$nodes!=nodes || s$workers!=workers || s$version!=R.version.string)))
      stop("The scripts, profile, R version or sampling allocation changed. Choose a fresh HS_RUN or restore the original files.")
    if(!only) hs2_activate(out,s)
    message("Verified saved setup. Reusing the frozen run.")
  } else {
    if(only || file.exists(hs2_path(out,"plan")) ||
       length(unlist(lapply(c("test","train","diag"),function(k)list.files(file.path(out,k),recursive=TRUE)))))
      stop("Existing work lacks its setup. Use the original setup or a fresh run directory.")
    s <- list(profile=profile,nodes=nodes,workers=workers,revision=3L,version=R.version.string,
              sources=hs2_sources(),platform=R.version$platform,created=as.character(Sys.time()),
              job=Sys.getenv("SLURM_JOB_ID","local"),native=hs_compile(out))
    if(profile=="production" && !s$native) stop("Native checks required in production")
    checks <- function(backend) {
      hs_seed(816773L)
      ck <- rbind(verify_engine(),hs2_check_panel())
      if(any(!ck$pass)) {print(ck[!ck$pass,]); stop("Failed preflight")}
      data.frame(backend,ck)
    }
    s$checks <- checks("R")
    if(s$native) {
      s$dll_md5 <- file_md5(hs_dll(out))
      hs2_activate(out,s)
      s$checks <- rbind(s$checks,checks("C"))
      s$bits <- getOption("hs.retry.bits")
    }
    s$generator_checks <- hs2_gencheck()
    s$design <- hs2_targets(hs2_design(profile))
    stopifnot(nrow(s$design)<300L,all(s$design$id==seq_len(nrow(s$design))))
    s$extras <- hs2_extras(profile)
    if(!all(s$extras$conditioning$complete) || !all(s$extras$estimation$complete))
      stop("Independent estimation or conditioning failure during setup")
    s$key <- hs2_hash(s[c("sources","version","platform","profile","design","native","dll_md5","revision")])
    hs_csv(s$checks,file.path(out,"preflight.csv"))
    hs_csv(s$design,file.path(out,"cases.csv"))
    writeLines(c(capture.output(sessionInfo()),capture.output(print(s$sources))),file.path(out,"environment.txt"))
    hs2_save(s,fn)
    message("Preflight passed: ",nrow(s$checks)," backend checks, ",nrow(s$generator_checks)," generator checks")
  }
  # New attempt identifier invalidates stale reductions even on a report-only job.
  attempt <- paste(Sys.getenv("SLURM_JOB_ID","local"),format(Sys.time(),"%Y%m%d-%H%M%OS6"),Sys.getpid(),sep="-")
  hs2_save(list(key=s$key,attempt=attempt,nodes=nodes,workers=workers,only=only),hs2_path(out,"attempt"))
  writeLines(paste("STARTED",attempt),file.path(out,"STATUS"))
}
hs2_check <- function(out,profile) {
  s <- hs2_read(hs2_path(out,"setup"))
  if(!identical(s$sources,hs2_sources()) || s$profile!=profile) stop("Changed source or run profile")
  s
}
hs2_load <- function(out,key,s) {
  v <- hs2_read(hs2_path(out,key))
  if(!identical(v$parent,s$key)) stop("Incompatible ",key)
  v
}
hs2_state <- function(out,s) {
  a <- hs2_load(out,"plan",s)
  b <- hs2_load(out,"selection",a)
  p <- hs2_load(out,"validation",b)
  list(a=a,b=b,p=p)
}
hs2_worker_init <- function(root,code,context,so) {
  setwd(root)
  eval(parse(text=code,keep.source=FALSE),envir=.GlobalEnv)
  if(!is.null(so)) load_accelerator(so)
  assign(".hs2_ctx",context,envir=.GlobalEnv)
  Sys.getpid()
}
hs2_pool <- function(tasks,ctx,rank,workers) {
  if(!length(tasks)) return(list())
  n <- min(length(tasks),workers)
  s <- ctx$setup
  # PSOCK processes are local to this node, under its srun CPU affinity.
  # Ship code once, not for every batch. The coordinator is normally asleep.
  code <- readLines(hs2_files[1],warn=FALSE)
  cut <- which(code=="# END WORKER CODE")
  stopifnot(length(cut)==1L)
  code <- code[seq_len(cut-1L)]
  so <- NULL
  if (s$native && ctx$phase %in% c("benchmark","validatebench","train","test")) {
    so <- normalizePath(hs_dll(ctx$out),mustWork=TRUE)
    if(file_md5(so)!=s$dll_md5) stop("Accelerator hash mismatch")
  }
  # Independent ports even for same-second launches on a shared test host.
  for (trial in 0:4) {
    port <- 15000L+((37L*(Sys.getpid()%%350)+rank+381L*trial)%%14000L)
    cl <- tryCatch(parallel::makePSOCKcluster(n,homogeneous=TRUE,methods=TRUE,port=port,
       outfile=file.path(ctx$out,"log",sprintf("workers-%s-%02d.log",ctx$phase,rank))),
       error=function(e) {
         if(trial==4L || !grepl("server socket|port .*cannot be opened",conditionMessage(e))) stop(e)
         NULL
       })
    if(!is.null(cl)) break
  }
  on.exit(parallel::stopCluster(cl))
  ok <- parallel::clusterCall(cl,hs2_worker_init,getwd(),code,ctx,so)
  stopifnot(length(unique(unlist(ok)))==n)
  start <- seq.int(1L,length(tasks),by=max(500L,n*32L))
  res <- vector("list",length(start))
  for(i in seq_along(start)) {
    last <- if(i==length(start)) length(tasks) else start[i+1]-1L
    y <- parallel::parLapplyLB(cl,tasks[start[i]:last],hs2_dispatch,chunk.size=1L)
    res[[i]] <- y
    message(format(Sys.time())," ",ctx$phase," rank ",rank,": ",last," / ",length(tasks))
    if(any(vapply(y,function(x)is.character(x) && x=="deadline",logical(1)))) break
  }
  do.call(c,res)
}

# Separate timing RNG domains. The profile and choices used here are exactly
# those about to be run. Neither test outcomes nor interim CIs drive planning.
hs2_timing <- function(slot,cx) {
  train <- cx$phase=="benchmark"; d <- cx$d; cfg <- cx$cfg
  profile <- cx$setup$profile
  count <- if(profile=="production") 3L else 1L
  reps <- if(profile=="production") if(train) 29L else 79L else 3L
  out <- lapply(seq_len(count),function(k) {
    slotkey <- (slot-1)*count+k
    z <- d[(slotkey-1)%%nrow(d)+1L,]
    seed <- 1700000000+1e7*(!train)+slotkey*10
    z$B <- reps
    g <- hs2_grid(z$m,cfg$L,seed,profile,cx$selection)
    t <- proc.time()[[3]]
    u <- hs2_trial(z,seed+8,g)
    elapsed <- max(.001,proc.time()[[3]]-t)
    data.frame(slot=slot,id=z$id,m=z$m,n=z$n,seconds=elapsed,
        full=elapsed*(cfg$B+1L)/(reps+1L),short_B=reps,
        unavailable=sum(is.na(u)))
  })
  hs2_join(out)
}
hs2_bench <- function(out,s,rank,train) {
  phase <- if(train) "benchmark" else "validatebench"
  if(file.exists(hs2_path(out,if(train)"plan" else "validation"))) return(invisible(NULL))
  parent <- if(train) s else hs2_load(out,"selection",hs2_load(out,"plan",s))
  f <- file.path(out,"benchmark",sprintf("%s-%02d.rds",phase,rank))
  if(file.exists(f) && tryCatch(identical(hs2_read(f)$parent,parent$key),error=function(e)FALSE))
    return(invisible(NULL))
  d <- s$design[s$design$phase==if(train)"train" else "test",]
  cx <- list(out=out,phase=phase,setup=s,selection=if(train) NULL else parent$winners,
             d=d,cfg=hs2_config(s$profile,train))
  slots <- rank*s$workers+seq_len(s$workers)
  times <- hs2_join(hs2_pool(as.list(slots),cx,rank,s$workers))
  hs2_save(list(parent=parent$key,times=times,rank=rank,host=Sys.info()[["nodename"]]),f)
}
hs2_cost <- function(d,times) {
  # Per-cell medians relative to the common dimension/sample-size cost curve.
  ans <- numeric(nrow(d))
  for(m in 2:3) {
    i <- which(d$m==m); y <- times[times$m==m,,drop=FALSE]
    if(!nrow(y)) y <- times
    unit <- median(y$full/(y$n+14))
    ans[i] <- vapply(i,function(j) {
      v <- y$full[y$id==d$id[j]]
      u <- unit*(d$n[j]+14)
      if(!length(v)) return(u)
      max(.7*u,.85*median(v)+.15*u)
    },numeric(1))
  }
  stopifnot(all(is.finite(ans) & ans>0))
  ans
}
hs2_diag_ids <- function(d,profile) {
  if(profile=="smoke") return(d$id[d$family=="null"])
  # B, L, parametric oracle, mean score correction and double bootstrap.
  d$id[d$orig_id %in% c(1,2,3,4,5,16,21,83,89,136) |
       (d$purpose=="matched" & d$m==3 & d$n==50 & d$alpha==5 & d$scale=="I" &
        d$scenario=="bartlett_m4_strong")]
}
hs2_jobs <- function(d,cost,diag_n,diag_cost,nn,workers,profile,train,slow) {
  rows <- lapply(seq_len(nrow(d)),function(i) {
    tasks <- function(kind,N,unit) {
      if(!N) return(NULL)
      size <- switch(profile,smoke=2L,pilot=6L,production=as.integer(max(1,min(256,floor(390/unit)))))
      first <- seq.int(1L,N,by=size)
      last <- pmin(N,first+size-1L)
      data.frame(kind=kind,id=d$id[i],first=first,last=last,seconds=(last-first+1)*unit)
    }
    rbind(tasks(if(train)"train" else "test",d$reps[i],cost[i]),
          tasks("diag",diag_n[i],diag_cost[i]))
  })
  j <- hs2_join(rows)
  j <- j[order(-j$seconds,j$id,j$first),,drop=FALSE]
  j$task <- seq_len(nrow(j))
  # Longest jobs first. Balance by measured node capacity, then dynamic
  # local assignment to PSOCK workers. Keep the same task keys on restart.
  load <- rep(0,nn); ranks <- integer(nrow(j)); sec <- j$seconds
  for(i in seq_along(sec)) {
    r <- which.min(load)
    ranks[i] <- r-1L
    load[r] <- load[r]+sec[i]*slow[r]
  }
  j$rank <- ranks
  rownames(j) <- NULL
  j
}
hs2_plan <- function(out,s,train) {
  phase <- if(train)"benchmark" else "validatebench"
  key <- if(train)"plan" else "validation"
  parent <- if(train)s else hs2_load(out,"selection",hs2_load(out,"plan",s))
  if(file.exists(hs2_path(out,key))) {
    p <- hs2_load(out,key,parent)
    message("Keeping existing ",key," and random streams.")
    return(invisible(NULL))
  }
  nn <- s$nodes; W <- nn*s$workers
  times <- hs2_join(lapply(seq_len(nn)-1L,function(r) {
    a <- hs2_read(file.path(out,"benchmark",sprintf("%s-%02d.rds",phase,r)))
    stopifnot(identical(a$parent,parent$key),a$rank==r)
    data.frame(a$times,rank=r)
  }))
  stopifnot(all(sort(unique(times$slot))==seq_len(W)))
  profile <- s$profile
  cfg <- hs2_config(profile,train)
  d <- s$design[s$design$phase==if(train)"train" else "test",]
  d$B <- cfg$B; d$G <- cfg$G; d$L <- cfg$L
  cost <- hs2_cost(d,times)
  rel <- times$full/cost[match(times$id,d$id)]
  slow <- as.numeric(tapply(rel,times$rank,median))
  slow <- pmin(1.35,pmax(.8,slow/median(slow)))
  if(profile!="production") slow[] <- 1
  # Budgeted to the slower of wall clock remaining and nominal phase budget.
  # A safety margin covers stragglers, startup, checkpointing and shutdown.
  now <- as.numeric(Sys.time())
  left <- hs2_num("HS_MC_END_EPOCH",now+43200)-now
  diag_n <- integer(nrow(d))
  at <- !train & d$id %in% hs2_diag_ids(d,profile)
  # Conservative measured run-1 reference times by m and n, plus margin.
  # Use validation timing as a host-speed correction as well.
  diag_cost <- pmax(1,ifelse(d$m==3,1+.071*d$n,1+.031*d$n))*38
  if(!train) {
    panel <- vapply(d$m,function(m)nrow(hs2_weights(m,profile,parent$winners)),integer(1))
    diag_cost <- pmax(diag_cost,38*cost/pmax(1.4,.68*panel))
  }
  if(profile=="production") {
    if(left<1200) stop("Too little time to freeze production. Resubmit to resume.")
    budget <- (left-600)*sum(s$workers/slow)*if(train) .075 else .855
    if(!train) {
      diag_n[at] <- as.integer(min(3200,max(16,8*floor(.06*budget/sum(diag_cost[at])/8))))
      budget <- budget-sum(diag_n*diag_cost)
    }
    base <- if(train) ifelse(d$family=="null",6000,1800) else
      ifelse(d$family=="null",ifelse(d$orig_id %in% c(16,21,1,2,3,4),44000,28000),
      ifelse(d$family=="stress",1600,ifelse(d$family=="local",4500,6000)))
    factor <- min(if(train) 2.5 else 3,budget/sum(cost*base))
    d$reps <- as.integer(pmax(cfg$G,cfg$G*floor(base*factor/cfg$G)))
    if(any(d$family!="stress" & d$reps < (if(train)128 else 480))) stop("Insufficient compute budget for interpretable validation. Check timing files.")
  } else {
    d$reps <- if(profile=="smoke") rep(4L,nrow(d)) else
         if(train)ifelse(d$family=="null",100L,30L) else ifelse(d$family=="null",400L,64L)
    diag_n[at] <- if(profile=="smoke") 2L else 9L
  }
  d$diag_reps <- diag_n
  stopifnot(all(d$reps%%d$G==0L),all(d$reps<1e6),all(d$diag_reps<1e5))
  j <- hs2_jobs(d,cost,diag_n,diag_cost,nn,s$workers,profile,train,slow)
  stopifnot(sum(as.double(j$last)-j$first+1)==sum(as.double(d$reps)+d$diag_reps),
            all(j$last>=j$first),all(j$rank>=0L & j$rank<nn),!anyDuplicated(j$task))
  alloc <- data.frame(rank=seq_len(nn)-1L,slow=slow,estimated_s=0)
  byrank <- tapply(j$seconds,j$rank,sum)
  alloc$estimated_s[as.integer(names(byrank))+1L] <- as.numeric(byrank)/s$workers
  alloc$estimated_s <- alloc$estimated_s*slow
  workload <- data.frame(stage=if(train)"training" else "test",nodes=nn,workers=W,
    B=cfg$B,L=cfg$L,grids=cfg$G,cases=nrow(d),trials=sum(d$reps),
    bootstrap_draws=sum(as.numeric(d$reps)*d$B),diagnostic_trials=sum(d$diag_reps),
    min_null=min(d$reps[d$family=="null"]),max_null=max(d$reps[d$family=="null"]),
    batches=nrow(j),estimated_hours=max(alloc$estimated_s)/3600,remaining_hours=left/3600)
  for (k in unique(j$kind)) for(id in unique(j$id[j$kind==k]))
    dir.create(file.path(out,k,as.character(id)),showWarnings=FALSE)
  p <- list(parent=parent$key,d=d,j=j,workload=workload,profile=profile,
            selection=if(train) NULL else parent$winners)
  p$key <- hs2_hash(p)
  p$benchmark <- times; p$allocation <- alloc
  hs_csv(times,file.path(out,paste0(phase,".csv")))
  hs_csv(j,file.path(out,paste0(key,"_jobs.csv")))
  hs_csv(d,file.path(out,paste0(key,"_design.csv")))
  hs_csv(workload,file.path(out,paste0(key,"_workload.csv")))
  hs2_save(p,hs2_path(out,key))
  print(workload)
}

hs2_partpath <- function(out,j) file.path(out,j$kind,j$id,sprintf("batch-%07d.rds",j$task))
hs2_seed <- function(z,r) (if(z$phase=="train") 400000000 else 800000000)+1000000*z$id+r
hs2_gridseed <- function(z,g) 1490000000+1000*z$id+10*g
hs2_task_data <- function(z,rr,kind,profile,selection) {
  if(kind=="diag") {
    v <- lapply(rr,function(i) hs2_diag(z,i,1150000000+z$id*1e5+i,1200000000+z$id*1e5+i,profile))
    return(data.frame(rep=rr,do.call(rbind,v),row.names=NULL,check.names=FALSE))
  }
  g <- 1L+(rr-1L)%%z$G
  gr <- vector("list",z$G)
  for(i in unique(g)) gr[[i]] <- hs2_grid(z$m,z$L,hs2_gridseed(z,i),profile,selection)
  v <- lapply(seq_along(rr),function(k)hs2_trial(z,hs2_seed(z,rr[k]),gr[[g[k]]]))
  data.frame(rep=rr,grid=g,seed=hs2_seed(z,rr),node_seed=hs2_gridseed(z,g),
             do.call(rbind,v),row.names=NULL,check.names=FALSE)
}
hs2_validate_batch <- function(v,j,key,z) {
  rr <- seq.int(j$first,j$last)
  x <- v$data
  stopifnot(identical(v$key,key),v$task==j$task,v$id==j$id,v$kind==j$kind,
            is.data.frame(x),nrow(x)==length(rr),all(x$rep==rr),!anyDuplicated(names(x)))
  if(j$kind=="diag") {
    stopifnot(all(x$diag_gridseed==1200000000+1e5*z$id+rr),
              all(x$diag_seed==1150000000+1e5*z$id+rr),all(is.finite(x$p_main)))
  } else {
    stopifnot(all(x$grid==1L+(rr-1L)%%z$G),all(x$seed==hs2_seed(z,rr)),
              all(x$node_seed==hs2_gridseed(z,x$grid)))
    if (j$kind=="test") {
      p <- as.matrix(x[hs2_methods])
      stopifnot(all(is.finite(as.matrix(x))),all(p>0 & p<=1),
                all(abs(p*(z$B+1)-round(p*(z$B+1)))<1e-7))
    } else stopifnot(all(is.finite(x$HS_w1)),all(is.finite(x$bad_weights)))
  }
  v
}
hs2_batch <- function(j,cx) {
  path <- hs2_partpath(cx$out,j)
  z <- cx$d[match(j$id,cx$d$id),]
  if(file.exists(path)) {
    good <- tryCatch({hs2_validate_batch(hs2_read(path),j,cx$key,z);TRUE},error=function(e)FALSE)
    if(good) return("reused")
    if(!file.rename(path,tempfile("corrupt-",file.path(cx$out,"errors"))))
      stop("Cannot quarantine invalid checkpoint")
  }
  if(as.numeric(Sys.time())+max(90,1.15*j$seconds+50)>cx$end && cx$setup$profile=="production")
    return("deadline")
  before <- proc.time()[[3]]
  warnings <- character()
  x <- withCallingHandlers(hs2_task_data(z,seq.int(j$first,j$last),j$kind,cx$setup$profile,cx$selection),
        warning=function(w){warnings<<-unique(c(warnings,conditionMessage(w)));invokeRestart("muffleWarning")})
  record <- list(key=cx$key,id=j$id,task=j$task,kind=j$kind,host=Sys.info()[["nodename"]],
                 job=Sys.getenv("SLURM_JOB_ID","local"),seconds=proc.time()[[3]]-before,
                 warnings=warnings,data=x)
  hs2_save(hs2_validate_batch(record,j,cx$key,z),path)
  "saved"
}
hs2_dispatch <- function(job) {
  cx <- get(".hs2_ctx",envir=.GlobalEnv)
  what <- cx$phase
  if(what %in% c("benchmark","validatebench")) return(hs2_timing(job,cx))
  tryCatch({
    if(what %in% c("train","test")) hs2_batch(job,cx)
    else if(what=="pack") hs2_pack(job,cx)
    else if(what=="reduce") hs2_reduce(job,cx)
    else stop("Unknown phase")
  },error=function(e) {
    which_job <- if(is.data.frame(job)) job$task else job
    msg <- paste0(what," task ",which_job," / ",conditionMessage(e))
    message(msg)
    writeLines(msg,file.path(cx$out,"errors",paste0(what,"-",which_job,".txt")))
    "error"
  })
}
hs2_run <- function(out,s,rank,phase,nodes,workers) {
  a <- hs2_load(out,"plan",s)
  if(phase=="train" && file.exists(hs2_path(out,"selection"))) {
    hs2_load(out,"selection",a)
    return(invisible(NULL))
  }
  p <- if(phase=="train") a else hs2_state(out,s)$p
  ctx <- list(out=out,phase=phase,setup=s,d=p$d,key=p$key,selection=p$selection,
              end=hs2_num("HS_MC_END_EPOCH",as.numeric(Sys.time())+43200))
  if(phase %in% c("train","test")) {
    k <- which(p$j$rank==rank)
    tasks <- lapply(k,function(i)p$j[i,,drop=FALSE])
  } else {
    # Map complete settings to ranks, independent of their MC placement.
    # This also supports report-only regeneration with a smaller allocation.
    a <- hs2_read(hs2_path(out,"attempt"))
    stopifnot(a$nodes==nodes,a$workers==workers)
    ctx$attempt <- a$attempt
    keys <- order(-p$d$reps,p$d$id)
    ids <- p$d$id[keys[(seq_along(keys)-1L)%%nodes==rank]]
    tasks <- as.list(ids)
    if(phase=="pack") ctx$jobs <- split(p$j[p$j$id %in% ids,],p$j$id[p$j$id %in% ids])
  }
  z <- unlist(hs2_pool(tasks,ctx,rank,workers))
  if(length(z)) print(table(z))
  if(length(z)!=length(tasks) || any(!z %in% c("saved","reused")))
    stop("Incomplete ",phase,", rank ",rank,". Inspect log/ and errors/ before resubmitting.")
}

# Read small signed records once. Failed consistency checks invalidate a
# whole setting, never a hand-picked subset of its trials.
hs2_collect <- function(out,j,key,z) {
  j <- j[order(j$first),]
  x <- vector("list",nrow(j)); audit <- j
  audit$elapsed <- audit$bytes <- NA_real_
  audit$state <- audit$warnings <- audit$host <- audit$job <- ""
  for(i in seq_len(nrow(j))) {
    u <- j[i,]; path <- hs2_partpath(out,u)
    a <- tryCatch(hs2_validate_batch(hs2_read(path),u,key,z),error=identity)
    if(inherits(a,"error")) {
      audit$state[i] <- if(file.exists(path)) paste("invalid",conditionMessage(a)) else "missing"
    } else {
      audit$state[i] <- "ok"; x[[i]] <- a$data
      audit$elapsed[i] <- a$seconds; audit$bytes[i] <- file.size(path)
      audit$warnings[i] <- paste(a$warnings,collapse=" | ")
      audit$host[i] <- a$host; audit$job[i] <- a$job
    }
  }
  good <- all(audit$state=="ok")
  d <- if(good) hs2_join(x) else NULL
  if(good) {
    N <- if(j$kind[1]=="diag") z$diag_reps else z$reps
    stopifnot(nrow(d)==N,all(d$rep==seq_len(N)))
  }
  list(data=d,audit=audit,good=good)
}

# Tuning uses independent training cases only. Estimate power at the
# empirical matched-null 5% threshold with fractional boundary rejection.
# Give equal weight to mechanisms within a dimension, then break exact ties
# in favour of the original weight. Selection does not certify validation size.
hs2_select <- function(out,s) {
  a <- hs2_load(out,"plan",s)
  file <- hs2_path(out,"selection")
  if(file.exists(file)) {
    v <- hs2_load(out,"selection",a)
    print(v$winners);return(invisible(NULL))
  }
  d <- a$d
  folders <- split(a$j,a$j$id)
  # No archives or B-length vectors are read. The training plan is small.
  raw <- lapply(seq_len(nrow(d)),function(i) {
    z <- d[i,]; y <- hs2_collect(out,folders[[as.character(z$id)]],a$key,z)
    if(!y$good) stop("Missing or invalid training batches for ",z$id)
    y
  })
  names(raw) <- d$id
  scores <- list(); details <- list()
  for(m in 2:3) {
    tab <- hs2_candidates(m,s$profile)
    ids <- d$id[d$m==m]; null <- ids[d$family[match(ids,d$id)]=="null"]
    alt <- setdiff(ids,null)
    for (method in hs2_trans) {
      cols <- paste0(method,"_w",tab$weight_id)
      mat <- lapply(raw[as.character(ids)],function(r)as.matrix(r$data[cols]))
      bad <- Reduce("+",lapply(mat,function(x)colSums(!is.finite(x))))
      ref <- lapply(mat[as.character(null)],function(x) {
        k <- apply(x,2,quantile,probs=.05,type=1L,na.rm=TRUE,names=FALSE)
        at <- colMeans(sweep(x,2,k,"==")); below <- colMeans(sweep(x,2,k,"<"))
        list(k=k,prob=pmin(1,pmax(0,(.05-below)/at)),rate=colMeans(x<=.05))
      })
      t <- hs2_join(lapply(alt,function(id) {
        i <- match(id,d$id)
        x <- mat[[as.character(id)]]
        v <- ref[[as.character(d$null_id[i])]]
        power <- colMeans(sweep(x,2,v$k,"<"))+v$prob*colMeans(sweep(x,2,v$k,"=="))
        data.frame(id=id,m=m,scenario=d$scenario[i],mechanism=d$mechanism[i],
                   method=method,weight_id=tab$weight_id,calibrated_power=power,
                   raw_power=colMeans(x<=.05),raw_size=v$rate,cutoff=v$k,probability=v$prob,row.names=NULL)
      }))
      key <- paste(m,method)
      details[[key]] <- t
      row <- hs2_join(lapply(tab$weight_id,function(w) {
        v <- t[t$weight_id==w,]
        data.frame(score=mean(tapply(v$calibrated_power,v$mechanism,mean)),
                   worst_null_gap=max(abs(v$raw_size-.05)))
      }))
      row <- data.frame(tab,method=method,row,failed=unname(bad))
      row$eligible <- row$failed==0 & is.finite(row$score) &
           (s$profile!="production" | row$worst_null_gap<=.025)
      # Fixed fallback if no candidate passes the exploratory size screen.
      win <- if(any(row$eligible)) which.max(ifelse(row$eligible,row$score,-Inf)) else 1L
      if(row$failed[win]>0) stop("Original weight failed during training")
      row$selected <- seq_len(nrow(row))==win
      row$fallback <- !any(row$eligible)
      scores[[key]] <- row
    }
  }
  t <- hs2_join(scores)
  w <- t[t$selected,]
  stopifnot(nrow(w)==6L,all(t$failed[t$weight_id %in% c(1,5)]==0))
  sel <- list(parent=a$key,winners=w,scores=t,training=hs2_join(details),
              audit=hs2_join(lapply(raw,"[[","audit")))
  sel$key <- hs2_hash(list(a$key,w,t))
  hs_csv(t,file.path(out,"training_scores.csv"));hs_csv(w,file.path(out,"selection.csv"))
  hs2_save(sel,file)
  print(w)
}


# ========================= AGGREGATE =========================
# Two parallel passes, separated by an srun barrier. The second pass reads
# only the current attempt's checksummed packs. No host reads B-vectors.
hs2_casepath <- function(out,id,area="data") file.path(out,area,sprintf("case-%04d.rds",id))
hs2_case <- function(out,id,key,attempt,area="data") {
  a <- hs2_read(hs2_casepath(out,id,area))
  stopifnot(identical(a$key,key),identical(a$attempt,attempt),identical(a$id,id))
  a
}
hs2_pack <- function(id,cx) {
  z <- cx$d[match(id,cx$d$id),]
  j <- cx$jobs[[as.character(id)]]
  stopifnot(nrow(j)>0,any(j$kind=="test"),any(j$kind=="diag")==as.logical(z$diag_reps))
  v <- lapply(split(j,j$kind),function(batch)hs2_collect(cx$out,batch,cx$key,z))
  a <- list(key=cx$key,attempt=cx$attempt,id=id,good=all(vapply(v,"[[",logical(1),"good")),
            x=v$test$data,diag=v$diag$data,audit=hs2_join(lapply(v,"[[","audit")))
  hs2_save(a,hs2_casepath(cx$out,id))
  "saved"
}
hs2_reduce <- function(id,cx) {
  z <- cx$d[match(id,cx$d$id),]
  a <- hs2_case(cx$out,id,cx$key,cx$attempt)
  b <- if(z$null_id==id) a else hs2_case(cx$out,z$null_id,cx$key,cx$attempt)
  reason <- if(!a$good)"incomplete batch set" else if(!b$good)"incomplete matched null" else "ok"
  t <- list()
  if(reason=="ok") {
    x <- a$x
    t <- hs2_infer(z,x,b$x,cx$setup$profile)
    if(z$diag_reps>0) {
      t$diagnostic <- hs2_diag_summary(z,a$diag)$diagnostic
      t$sensitivity_pairs <- hs2_sensitivity_pairs(z,a$diag,cx$setup$profile)
    }
    t$numerics <- data.frame(id=id,trials=nrow(x),max_degree=max(x$degree),
         max_bound=max(x$bound),max_roundoff=max(x$roundoff),total_retries=sum(x$retries),
         any_retry_rate=mean(x$retries>0),boot_clip=mean(x$boot_clip),
         HS_tie_rate=mean(x$ties/z$B),HS_any_tie=mean(x$ties>0),
         lower=mean(x$lower),upper=mean(x$upper),alpha_mean=mean(x$alpha_hat))
    t$grid_rates <- hs2_join(lapply(split(x,x$grid),function(y) {
      data.frame(id=id,grid=y$grid[1],node_seed=y$node_seed[1],trials=nrow(y),
                 method=hs2_methods,rate=colMeans(y[hs2_methods]<=.05),row.names=NULL)
    }))
    if(z$family=="null") {
      rms <- function(v) 100*sqrt(mean(v^2))
      err <- x$alpha_hat/z$alpha-1
      t$fit <- data.frame(id=id,alpha_mean=mean(x$alpha_hat),alpha_sd=sd(x$alpha_hat),
            alpha_bias_pct=100*mean(err),alpha_rmse_pct=rms(err),sigma_rmse_pct=rms(x$sigma_rel),
            omega_rmse_pct=rms(x$omega_rel),clip=mean(x$lower+x$upper>0),
            sigma_p95_pct=100*unname(quantile(x$sigma_rel,.95)),
            omega_p95_pct=100*unname(quantile(x$omega_rel,.95)))
    }
  }
  hs2_save(list(key=cx$key,attempt=cx$attempt,id=id,good=reason=="ok",reason=reason,
                audit=a$audit,tables=t),hs2_casepath(cx$out,id,"reduced"))
  "saved"
}

hs2_compare <- function(tabs) {
  # Freeze multiplicity families before screening on size. No p-value
  # correction is recalculated on a favorable subset of contrasts.
  t <- tabs$paired
  r <- subset(tabs$rates,family=="null" & nominal==.05)
  certified <- function(method) r$status[match(paste(t$null_id,method),paste(r$id,r$method))]=="equiv"
  t$both_ok <- certified(t$method) & certified(t$comparator)
  t$adj_holm <- p.adjust(t$adj_p,"holm")
  i <- seq_len(nrow(t))
  marg <- p.adjust(c(t$adj_highmargin_p,t$adj_lowmargin_p),"holm")
  t$first_holm <- marg[i]; t$second_holm <- marg[i+nrow(t)]
  t$useful <- ifelse(t$first_holm<=.05,"HS",ifelse(t$second_holm<=.05,"other","unresolved"))
  stopifnot(!anyNA(t$both_ok),all(is.finite(t$adj_gap)),all(is.finite(marg)),
            nrow(t)==18L*sum(tabs$design$family %in% c("alternative","local")),
            nrow(tabs$rates)==3L*length(hs2_methods)*nrow(tabs$design),nrow(tabs$rank)==nrow(r))
  tabs$paired <- t
  v <- subset(tabs$sensitivity_pairs,change=="oracle")
  if(nrow(v)) {
    cols <- c("id","m","n","alpha","scale","trials","B")
    u <- subset(v,comparator=="direct")
    oracle <- rbind(data.frame(u[cols],method="HS",rate=u$hs_rate,D=u$hs_D,any_tie=u$hs_any_tie),
            data.frame(v[cols],method=v$comparator,rate=v$other_rate,D=v$other_D,any_tie=v$other_any_tie))
    oracle$p_uniform_bound <- pmin(1,2*exp(-2*oracle$trials*oracle$D^2))
    oracle$holm <- p.adjust(oracle$p_uniform_bound,"holm")
    tabs$oracle_ranks <- oracle
  }
  tabs$rank$p_holm <- p.adjust(tabs$rank$p_bound,"holm")
  tabs$rank$p_marginal_holm <- p.adjust(tabs$rank$p_marginal,"holm")
  tabs$null_guide <- r
  tabs$power_guide <- t[t$method=="HS",]
  tabs$by_mechanism <- hs2_join(lapply(split(t,paste(t$family,t$method,t$comparator,t$mechanism)),function(v){
    w <- v[v$both_ok,]
    data.frame(v[1,c("family","method","comparator","mechanism")],cases=nrow(v),eligible=nrow(w),
       raw_gap_all=mean(v$raw_gap),adj_gap_all=mean(v$adj_gap),
       min_gap=if(nrow(w))min(w$adj_gap) else NA_real_,max_gap=if(nrow(w))max(w$adj_gap) else NA_real_,
       adj_gap_eligible=if(nrow(w))mean(w$adj_gap) else NA_real_,
       first_leads=sum(w$useful=="HS"),second_leads=sum(w$useful=="other"),
       unresolved=sum(w$useful=="unresolved"))
  }))
  # Same set of settings across all rivals. Keep local and fixed separate.
  rivals <- list(HS=c("direct","laplace","moment"),HS_tuned=c("direct_tuned","laplace_tuned","moment"),
                 HS_adapt=c("direct_adapt","laplace_adapt","moment"),HS_075=c("direct_075","laplace_075","moment"))
  tabs$joint <- hs2_join(lapply(names(rivals),function(k) {
    q <- t[t$method==k & t$comparator %in% rivals[[k]],]
    hs2_join(lapply(split(q,q$id),function(v) {
      stopifnot(nrow(v)==3L)
      data.frame(v[1,c("id","family","mechanism","scenario","m","n","alpha","scale","method")],
         all_ok=all(v$both_ok),min_gap=min(v$adj_gap),max_gap=max(v$adj_gap),
         first_leads=sum(v$useful=="HS"),rival_leads=sum(v$useful=="other"),
         strongest_rival=v$comparator[which.min(v$adj_gap)])
    }))
  }))
  u <- tabs$power_guide
  ii <- match(paste(u$orig_id,u$comparator),paste(tabs$baseline$orig_id,tabs$baseline$method))
  if(any(!is.na(ii))) {
    v <- u[!is.na(ii),]; first <- tabs$baseline[na.omit(ii),]
    tabs$replication <- data.frame(v,run1_eligible=first$eligible,run1_gap=first$adj_gap,
      run1_raw_gap=first$raw_gap,gap_change=v$adj_gap-first$adj_gap)
  }
  tabs
}

hs2_report <- function(out,s) {
  a <- hs2_read(hs2_path(out,"attempt"))
  stopifnot(identical(s$key,a$key))
  note <- c(paste("Attempt",a$attempt),paste("Profile",s$profile,"on",s$nodes,"sampling nodes with",s$workers,"workers each."),
            paste("Aggregation on",a$nodes,"nodes.",s$version))
  fail <- c(Sys.getenv("HS_SAMPLING_FAILED","0"),Sys.getenv("HS_REDUCE_FAILED","0"))!="0"
  if(any(fail)) note <- c(note,paste("Failed phases",paste(c("sampling","aggregation")[fail],collapse=", ")))
  st <- tryCatch(hs2_state(out,s),error=identity)
  tabs <- c(list(checks=s$checks,generator_checks=s$generator_checks,baseline=hs2_baseline()),s$extras)
  complete <- FALSE
  if(inherits(st,"error")) {
    note <- c(note,paste("Validation plan unavailable.",conditionMessage(st)))
  } else {
    p <- st$p
    d <- p$d
    rows <- lapply(d$id,function(id) {
      tryCatch(hs2_case(out,id,p$key,a$attempt,"reduced"),error=function(e)
         list(id=id,good=FALSE,reason=paste("Reduction unavailable.",conditionMessage(e))))
    })
    good <- vapply(rows,"[[",logical(1),"good")
    tabs$cases <- data.frame(id=d$id,complete=good,reason=vapply(rows,"[[",character(1),"reason"))
    j <- p$j
    have <- hs2_join(lapply(rows,"[[","audit"))
    stopifnot(!anyDuplicated(have$task),all(have$task %in% j$task))
    loc <- match(j$task,have$task)
    j$state <- "no current reduction"
    for(k in c("state","bytes","elapsed","warnings","host","job"))
      if(k %in% names(have)) j[[k]] <- have[[k]][loc]
    j$state[is.na(loc)] <- "no current reduction"
    tabs$audit <- j
    tabs$training_audit <- st$b$audit
    tabs$workload <- rbind(st$a$workload,p$workload)
    tabs$design <- d
    tabs$training_design <- st$a$d
    tabs$selection <- st$b$winners
    tabs$training_scores <- st$b$scores
    tabs$training_detail <- st$b$training
    tabs$allocation <- p$allocation
    ok <- j$state=="ok"
    complete <- all(good) && all(ok) && !any(fail) &&
       nrow(tabs$training_audit)==nrow(st$a$j) && all(tabs$training_audit$state=="ok")
    note <- c(note,sprintf("Verified %d of %d test and diagnostic batches. %d of %d settings complete.",
                sum(ok),nrow(j),sum(good),nrow(d)),
              sprintf("Verified batches with warnings, %d. See audit.csv.",sum(nzchar(j$warnings[ok]))))
    if(!all(good)) note <- c(note,paste("Incomplete settings",paste(head(d$id[!good],30L),collapse=", ")))
    if(complete) {
      for(k in unique(unlist(lapply(rows,function(v)names(v$tables))))) {
        t <- hs2_join(lapply(rows,function(v)v$tables[[k]]))
        extra <- setdiff(names(d),names(t))
        tabs[[k]] <- data.frame(t,d[match(t$id,d$id),extra,drop=FALSE],row.names=NULL)
      }
      tabs <- hs2_compare(tabs)
      note <- c(note,sprintf("The separate unfitted-model simulation flagged %d of %d checks after Holm correction. See moments.csv.",
          sum(tabs$moments$flag_05,na.rm=TRUE),nrow(tabs$moments)),
          sprintf("Largest evaluated degree %d. Bootstrap or sample feature retries %.0f. See numerics.csv.",
          max(tabs$numerics$max_degree),sum(tabs$numerics$total_retries)))
    }
  }
  stage <- tempfile(".writing-report-",tmpdir=out)
  stopifnot(dir.create(stage),dir.create(file.path(stage,"tables")))
  for(k in names(tabs)) hs_csv(tabs[[k]],file.path(stage,"tables",paste0(k,".csv")))
  atomic_save(tabs,file.path(stage,"tables.rds"))
  if(complete) {
    note <- c(note,paste("True-generator uniform rank flags across settings and procedures after Holm correction,",
          sum(tabs$oracle_ranks$holm<=.05),"of",NROW(tabs$oracle_ranks),". Inspect oracle_ranks.csv for ties."),
          paste("Tuning fallbacks,",sum(tabs$selection$fallback),"of",nrow(tabs$selection),"."))
    hs2_methods_note(stage)
  }
  hs2_publish(tabs,stage,s$profile,complete,note)
  writeLines(c(note,"",capture.output(print(s$sources))),file.path(stage,"RUN.txt"))
  paths <- list.files(stage,recursive=TRUE)
  md <- file_md5(file.path(stage,paths))
  stopifnot(!anyNA(md),all(file.size(file.path(stage,paste0("SUMMARY.",c("txt","pdf","md"))))>0))
  writeLines(paste(md,paths,sep="  "),file.path(stage,"MD5SUMS"))
  key <- if(complete)"report" else "report_incomplete"
  final <- file.path(out,key)
  old <- tempfile(paste0("previous-",key,"-"),tmpdir=out)
  if(dir.exists(final) && !file.rename(final,old)) stop("Cannot archive old report")
  if(!file.rename(stage,final)) {
    if(dir.exists(old)) file.rename(old,final)
    stop("Cannot publish the report")
  }
  status <- if(complete)"COMPLETE" else "INCOMPLETE"
  writeLines(c(paste(status,a$attempt),file.path(final,"SUMMARY.pdf"),note),file.path(out,"STATUS"))
  message(status,". ",file.path(final,"SUMMARY.pdf"))
  if(!complete) stop("Results incomplete. Inspect STATUS and report_incomplete/. Resubmit the unchanged scripts to resume.")
  invisible(TRUE)
}

hs2_methods_note <- function(stage) writeLines(strsplit(r"---(# Reading the second study

Use SUMMARY.pdf first. Read the study profile on the first page. Only a COMPLETE production report supports scientific interpretation. The smoke and pilot profiles test computation. Any report_incomplete is for recovery only.

## Decision and scope

The target is independent positive definite matrices in dimensions 2 and 3. The reference test uses an estimated shape a and scale S. Its precision parameter is one half of the inverse scale. Bootstrap draws refit both parameters. The shape search interval is [m - 0.5 + 1/n^2, 100n]. Some stress cases deliberately challenge those bounds. Serial dependence lies outside the null.

For the 5% decision, require the entire pointwise Monte Carlo interval for the null rejection rate to lie in [4%, 6%]. Inspect 1% and 10% separately. The rank test asks a stronger question about the entire p-value distribution. A size check applies to one setting and one level. It supplies no guarantee at other parameters or for an individual new dataset.

A positive paired gap favors the first method. In paired.csv, both_ok means the two 5% checks passed. The practical margin is 0.02 on the probability scale. The first_holm and second_holm columns test one-sided superiority by more than that amount using an approximate t calculation. Both directions across all 18 contrasts in every fixed and local setting form one Holm family before eligibility screening. The adj_holm column tests a zero gap in a separate two-sided family. A useful value of HS refers to the first method, other to the second, including comparisons between HS variants. Unresolved results can include small effects, low precision and ceiling effects.

Check joint.csv with all_ok true to ask whether a single HS rule beat all three rivals in the same setting. A first_leads value of 3 means all three cleared the margin. Check the signs and intervals in paired.csv. Only a same-weight comparison to direct Hankel isolates the derivative. A gain over the covariance moment test alone gives evidence for a transform approach. Claims about universal superiority or global p-value validity lie outside this experiment.

## Tuning and validation

For production, each transform screens 36 beta and mean-trace combinations plus the reference in each dimension. The integration distribution has precision c I with c = m beta / mu. The three transforms use the same draws for a given weight. Selection averages empirically calibrated 5% power equally across training mechanisms. Numerical failures or a raw size error exceeding 0.025 at either training null exclude a candidate. A reference fallback is recorded if no candidate qualifies. All assessment data and grids use separate seeds. Intervals condition on this training split.

The unsuffixed methods use the reference weight (beta = (m+1)/2, mu = 1.25). The suffix _075 uses the same beta with mu = 0.75. Each _tuned transform uses its own training choice. The suffix _common on the rival uses the HS winner. Each _adapt transform uses the union of the reference, the 0.75 choice and all three winners. For each of the B+1 rows, take the smallest upper-tail rank across that union, then rank this minimum in the lower tail, counting ties conservatively. The moment statistic has no tuning weight.

The M4 and M6 alternatives alter one off-diagonal Bartlett factor. They preserve the first four or six normal moments of that entry, respectively, and hence matrix moments up to orders two or three. The determinant distribution is unchanged. The population covariance discrepancy delta_M vanishes there. This allows a check of sensitivity beyond covariance. A moment test can still have nontrivial finite-sample power. The design table distinguishes analytic and simulated targets and records their numerical precision where relevant.

## Tables and uncertainty

- workload gives actual frozen counts. Bootstrap draws there exclude additional diagnostics, preflight and timing. training_design, training_detail, training_scores and selection record how each choice was made.
- design maps new id to orig_id where possible. baseline contains the archived first-run contrasts. replication compares the exact repeated matrix settings without pooling runs. by_mechanism gives average and extreme gaps. Use equal weight per mechanism to avoid counting the same model many times just because n varies.
- rates and grid_rates give raw rejections. Null intervals combine a conditional Chernoff bound with approximate t uncertainty across independent integration grids. rank compares the CDF with discrete uniform ranks on 1,...,B+1. The conditional bound assumes uniformity on every grid. The marginal bound is weaker. The two Holm families are separate.
- adjusted uses the matched generating null at the design parameters. The empirical critical rank is randomized at its boundary in expectation to reach 5%. The heldout column checks the calibration rule on omitted null grids. The empirical rule is a simulation diagnostic requiring knowledge of the design null. A data analyst does not know these generating parameters.
- paired intervals for adjusted gaps include independent delete-one-grid jackknife components for both estimated cutoffs and alternative power. Within each component, delete the same grid for all methods. Conditional concentration and one-rank floors reduce spuriously small uncertainty. These intervals and test probabilities are approximate. Noninformative contrasts receive a full interval and no superiority flag. Treat averages, selected extremes and counts as descriptive. Matching on calibration changes which settings enter each average.
- diagnostic uses independent fresh datasets and grids, coupled bootstrap draws and nested B or L. The corrected score replaces g(a) by g(a)-g(na). Known parameters change the statistic. Oracle generators retain refitting. The double bootstrap uses every eighth diagnostic trial and an equally sized single-bootstrap control. These checks are exploratory.
- sensitivity_pairs compares raw gaps at larger B and L against the same baseline datasets. oracle_ranks tests discrete uniformity when both observed and reference samples use the true null and all four methods refit. Check the tie frequency before interpreting a uniformity flag. The DKW bound is conservative and Holm adjustment covers the four methods and all selected null settings.
- fit contains null estimation errors. estimation includes independent coverage checks. conditioning, moments, numerics, checks and generator_checks document stability, theoretical benchmarks and software checks. Numerical warning indicators cannot certify floating-point accuracy.
- audit and training_audit index checkpoints. tables.rds contains the same tables in R format. MD5SUMS covers the published files. Probabilities and gaps are proportions except where a percent sign or _pct is used.

## Reproducibility

Keep the original three scripts and the full results directory for replay or resumption. The compact data/case-*.rds files retain seeds, ranks, fitted-shape summaries and numerical diagnostics. On an allocated compute node with the same module and scripts, use Rscript --vanilla simulations_Hankel_Stein_2.R replay production 38 1 to regenerate the first trial of test setting 38. The code verifies the ranks against the saved record and writes the bootstrap panel. The scheduler controls the job clock. An interrupted run can resume by submitting the unchanged job_script_2.sh again. The original first-run GitHub directory is never needed at runtime.
)---","\n",fixed=TRUE)[[1]],file.path(stage,"METHODS.md"))


# ========================= DRIVER =========================
# END WORKER CODE
hs2_main <- function(args=commandArgs(TRUE)) {
  options(warn=1)
  if(!length(args)) stop("Submit with sbatch job_script_2.sh or use local smoke 2")
  cmd <- args[1]
  standalone <- cmd %in% c("local","status","replay")
  profile <- if(standalone && length(args)>=2) args[2] else Sys.getenv("HS_PROFILE","production")
  stopifnot(profile %in% c("production","smoke","pilot"))
  run <- Sys.getenv("HS_RUN",if(profile=="production")"hs_second" else paste0("hs_second_",profile))
  if(!grepl("^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$",run) || run %in% c("hs_ultimate","results_2026-12-16"))
    stop("Choose a valid separate run name")
  out <- file.path("results",run)
  if(isTRUE(nzchar(Sys.readlink(out),keepNA=TRUE))) stop("Refusing a symlink as run directory")
  if(cmd=="status") {
    cat(readLines(file.path(out,"STATUS")),sep="\n")
    for(key in c("plan","validation")) if(file.exists(hs2_path(out,key))) print(hs2_read(hs2_path(out,key))$workload)
    return(invisible(NULL))
  }
  if(cmd=="replay") {
    if(length(args)!=4L) stop("Expected replay PROFILE TEST_ID REPLICATION")
    s <- hs2_check(out,profile)
    p <- hs2_state(out,s)$p
    hs2_activate(out,s)
    id <- as.integer(args[3]); r <- as.integer(args[4])
    z <- p$d[p$d$id==id,]
    stopifnot(nrow(z)==1L,r>=1L,r<=z$reps)
    g <- 1L+(r-1L)%%z$G
    grid <- hs2_grid(z$m,z$L,hs2_gridseed(z,g),profile,p$selection)
    u <- hs2_trial(z,hs2_seed(z,r),grid,TRUE)
    old <- hs2_read(hs2_casepath(out,id))
    stopifnot(old$key==p$key,old$good,old$x$rep[r]==r)
    orig <- unlist(old$x[r,names(u$data)],use.names=TRUE)
    stopifnot(all(orig[hs2_methods]==u$data[hs2_methods]),
        isTRUE(all.equal(unname(orig),unname(u$data),tolerance=1e-10)))
    path <- file.path(out,sprintf("replay-%04d-%06d.rds",id,r))
    hs2_save(u,path);message("Verified. Saved individual bootstrap values to ",path)
    return(invisible(NULL))
  }
  nodes <- as.integer(hs2_num("HS_NODES",1))
  workers <- as.integer(hs2_num("HS_WORKERS",1))
  only <- Sys.getenv("HS_REPORT_ONLY","0")=="1"
  if(cmd=="local") {
    stopifnot(profile %in% c("pilot","smoke"))
    nodes <- 1L
    workers <- if(length(args)>=3L)as.integer(args[3]) else 2L
    stopifnot(workers>=1L,workers<=64L)
  }
  dispatch <- function(phase,rank=0L) {
    if(phase=="prepare") return(hs2_prepare(out,profile,nodes,workers,only))
    s <- hs2_check(out,profile)
    if(phase %in% c("benchmark","train","validatebench","test","pack","reduce"))
      stopifnot(rank>=0L,rank<nodes)
    if(phase %in% c("benchmark","validatebench")) hs2_bench(out,s,rank,phase=="benchmark")
    else if(phase %in% c("plan","freeze")) hs2_plan(out,s,phase=="plan")
    else if(phase=="select") hs2_select(out,s)
    else if(phase %in% c("train","test","pack","reduce")) hs2_run(out,s,rank,phase,nodes,workers)
    else if(phase=="report") hs2_report(out,s)
    else stop("Unknown phase ",phase)
    invisible(NULL)
  }
  if(cmd=="local") {
    for(phase in c("prepare",if(!only)c("benchmark","plan","train","select","validatebench","freeze","test"),
                   "pack","reduce","report")) dispatch(phase)
  } else dispatch(cmd,if(length(args)>1L) as.integer(args[2]) else 0L)
  invisible(NULL)
}
if(sys.nframe()==0L) hs2_main()
