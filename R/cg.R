# Solve n x n linear system of equations Ax = b using the conjugate
# gradient algorithm. For reference, see Chapter 38 of Trefethen &
# Bau, 1997. Here's a small example to illustrate usage:
#
# set.seed(1)
# m <- 100
# n <- 8
# X <- matrix(rnorm(m*n),m,n)
# A <- crossprod(X)
# b <- rnorm(n)
# f <- function (x) 
#   drop(A %*% x)
# res <- cg(f,b,maxiter = 5)
# print(res$converged)
# res <- cg(f,b,x = res$x,maxiter = 10)
# print(res$converged)
# x <- res$x
# print(range(A %*% x - b))
# print(range(x - solve(A,b)))
# 
cg <- function (compute_Ax, b, x = rep(0,length(b)),
                maxiter = 100, tol = 1e-8,
                verbose = c("detailed","none")) {
  verbose <- match.arg(verbose)
  r <- b - compute_Ax(x)
  p <- r
  if (verbose == "detailed")
    cat("iter max(res)\n")
  converged <- FALSE
  for (iter in 1:maxiter) {
    r0 <- r
    a <- sum(r^2)/sum(r*compute_Ax(r))
    x <- x + a*p
    r <- r0 - a*compute_Ax(p) # Same as b - A*x.
    maxr <- max(abs(r))
    if (verbose == "detailed")
      cat(sprintf("%4d %8.3g\n",iter,maxr))
    if (maxr < tol) {
      converged <- TRUE
      break
    }
    b <- sum(r^2)/sum(r0^2)
    p <- r + b*p
  }
  if (verbose != "none") {
    if (converged)
      message("CG is stopped because residuals satisfy tolerance setting",
              domain = NA)
    else
      message("CG is stopped because maximum number of iterations was ",
              "reached",domain = NA)
  }
  return(list(x = x,converged = converged))
}
