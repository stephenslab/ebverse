# Solve Ax = b using the conjugate gradient algorithm. Here's a
# small example to illustrate usage:
# 
#   set.seed(1)
#   n <- 100
#   J <- 8
#   X <- matrix(rnorm(n*J),n,J)
#   A <- crossprod(X)
#   b <- rnorm(J)
#   f <- function (x) 
#     drop(A %*% x)
#   x <- cg(f,b)
#   print(range(A %*% x - b))
#   print(range(x - solve(A,b)))
# 
cg <- function (compute_Ax, b, x = rep(0,ncol(A)), 
                maxiter = 100, tol = 1e-8, verbose = TRUE) {
  #
  # TO DO:
  # - Add progress data frame output.
  # - Add messages about meeting tolerance or reaching
  #   upper limit on iterations.
  r <- b
  p <- b
  if (verbose)
    cat("iter max(res)\n")
  for (iter in 1:maxiter) {
    r0 <- r
    a <- sum(r^2)/sum(r*compute_Ax(r))
    x <- x + a*p
    r <- r0 - a*compute_Ax(p)
    maxr <- max(abs(r))
    if (verbose)
      cat(sprintf("%4d %8.3g\n",iter,maxr))
    if (maxr < tol)
      break
    b <- sum(r^2)/sum(r0^2)
    p <- r + b*p
  }
  return(x)
}
