# Solve Ax = b using the conjugate gradient algorithm. Here's an
# example:
# 
# 
cg <- function (A, b, x = rep(0,ncol(A)), maxiter = 100, tol = 1e-8,
                verbose = TRUE) {
  r <- b
  p <- b
  if (verbose)
    cat("iter max(res)\n")
  for (iter in 1:maxiter) {
    r0 <- r
    a <- sum(r^2)/sum((r %*% A)*r)
    x <- x + a*p
    r <- r0 - a*drop(A %*% p)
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

set.seed(1)
n <- 100
J <- 8
X <- matrix(rnorm(n*J),n,J)
A <- crossprod(X)
b <- rnorm(J)
x <- cg(A,b,maxiter = 100)
print(range(A %*% x - b))
print(range(x - solve(A,b)))
