# Profile out the retained coefficients of the working weighted regression.
# The best two-for-two exchange is only a proposal for the usual refit and
# acceptance test. Neither starts nor mandatory terms change eligibility.
L0glm_local_pair <- function(model,d,active,scan,width) {
  eligible <- which(!active %in% d$mandatory)
  available <- length(d$pool)-length(eligible)
  incoming <- if(available<=width) setdiff(d$pool,active) else head(scan$indices,width)
  if(length(eligible)<2L || length(incoming)<2L) return(NULL)
  cols <- c(active,incoming)
  # Only the small Gram matrix is dense for sparse input. Charge the weighted
  # design copies against the same workspace budget as the coefficient solves.
  k <- length(cols)
  budget <- L0glm_solver_memory(d$control.solver)$.workspace.total
  sparse <- inherits(d$D,"sparseMatrix")
  if(48*k^2 + (if(sparse) 0 else 24*as.double(d$n)*k) > budget) return(NULL)
  A <- d$D[,cols,drop=FALSE]
  ctx <- scan$context$context
  h <- sqrt(as.numeric(ctx$weight))
  # Matrix inputs can be either sparse or dense S4 objects. Only pass
  # ordinary numeric score blocks to the native two-by-two solver.
  G <- as.matrix(Matrix::crossprod(A*h))
  score <- as.numeric(Matrix::crossprod(A,ctx$score))

  # Scale before checking rank and forming Schur complements. A constant
  # zero candidate cannot participate in a full-rank exchange.
  i <- seq_along(active)
  j <- length(i)+seq_along(incoming)
  norms <- sqrt(diag(G))
  if(any(!is.finite(norms)) || any(norms[i]<=0)) return(NULL)
  norms[norms==0] <- 1
  G <- G/tcrossprod(norms)
  score <- score/norms
  R <- tryCatch(base::chol(G[i,i]),error=function(e)NULL)
  if(is.null(R) || !L0glm_relaxed_gram(G[i,i],R)) return(NULL)
  H <- base::chol2inv(R)
  C <- H %*% G[i,j]
  U <- G[j,j]-crossprod(G[i,j],C)
  b <- as.numeric(coef(model)[active,1])*norms[i]+drop(H %*% score[i])
  v <- score[j]-drop(crossprod(C,score[i]))
  z <- local_pair_search_cpp(H,C,U,b,v,eligible)
  z$out <- active[z$out]
  z$inward <- incoming[z$inward]
  z$available <- available
  z$considered <- length(incoming)
  z
}
