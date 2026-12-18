# Four disjoint triples and eight competing triples (exact-cover seed 17).
pair_cover <- function() {
  extra <- list(c(1,2,8),c(7,11,12),c(6,7,10),c(1,10,12),
                c(4,6,8),c(4,5,11),c(2,5,9),c(3,8,9))
  cbind(diag(4)[rep(1:4,each=3),],vapply(extra,function(j) as.numeric(1:12 %in% j),numeric(12)))
}

test_that("a stalled single exchange can be escaped by one simultaneous exchange", {
  X <- pair_cover()
  fit <- function(x=X,...) l0glmFit(x,rep(1,12),dispersion=1,lambda=1,
    intercept=FALSE,normalize=FALSE,ncores=1L,...)
  objective <- function(z) z$local.search$final$value-12*log(2*pi)
  expect_equal(objective(fit(control.local=list(pair.width=0L))),5.5)
  for(x in list(X,Matrix::Matrix(X,sparse=TRUE))) {
    z <- fit(x)
    s <- z$local.search
    expect_equal(objective(z),4)
    expect_equal(which(as.numeric(coef(z))!=0),1:4)
    expect_true("swap2:6:12:3:4" %in% s$history$move)
    expect_true(all(diff(s$history$value)<0))
    expect_equal(s$pair.trials[[1]]$gain,1.5)
    expect_equal(s$pair.trials[[1]]$scored,choose(4,2)*choose(8,2))
  }
  expect_length(fit(control.local=list(max.swap=1L))$local.search$pair.trials,0)
  expect_length(fit(control.local=list(max.evals=12L))$local.search$pair.trials,0)
  expect_equal(fit(control.local=list(pair.width=2L))$local.search$pair.trials[[1]]$considered,2)
  expect_length(fit(validation=list(X=X,y=rep(1,12)))$local.search$pair.trials,0)
  z <- fit(start=replace(rep(1,12),3,0))
  expect_equal(as.numeric(coef(z))[3],0)
  for(p in z$local.search$pair.trials) expect_false(3L %in% p$inward)
  for(w in list(1,-1,Inf,NA,2.1,c(1,2)))
    expect_error(L0glm_local_control(list(pair.width=w)),"pair.width")
})

test_that("profiled pair gains agree with independent weighted least squares", {
  set.seed(2042)
  X <- cbind(1,matrix(rnorm(55*11),55,11))
  X[,3] <- X[,3]+0.8*X[,2]
  X[,8] <- X[,8]+0.7*X[,4]
  X <- sweep(X,2,10^runif(ncol(X),-2,2),'*')
  y <- rnorm(55)
  w <- c(rep(0,3),runif(52,.1,2))
  active <- 1:5
  b <- numeric(12)
  b[active] <- 1.05*lm.wfit(X[,active],y,w)$coefficients
  scan <- list(context=list(context=list(score=w*as.numeric(y-X%*%b),weight=w)))
  d <- list(n=55L,D=X,pool=2:12,mandatory=1L,control.solver=list())
  z <- L0glm_local_pair(list(coefficients=matrix(b)),d,active,scan,32L)
  rss <- function(s)sum(w * lm.wfit(X[,s,drop=FALSE],y,w)$residuals^2)
  scores <- unlist(lapply(combn(2:5,2,simplify=FALSE),function(out)
    combn(6:12,2,function(add)rss(c(setdiff(active,out),add)))))
  expect_false(1L %in% z$out)
  expect_equal(z$scored,length(scores))
  expect_equal(z$gain,rss(active)-min(scores),tolerance=1e-10)
  expect_equal(rss(c(setdiff(active,z$out),z$inward)),min(scores))
  d$control.solver <- list(max.memory=0)
  expect_null(L0glm_local_pair(list(coefficients=matrix(b)),d,active,scan,32L))
  d$control.solver <- list()
  d$D[,2] <- d$D[,3]
  expect_null(L0glm_local_pair(list(coefficients=matrix(b)),d,active,scan,32L))
})

test_that("screened pair diagnostics refer to original coefficient rows", {
  X <- matrix(0,12,48)
  X[,2*(1:12)] <- pair_cover()
  args <- list(X=X,y=rep(1,12),normalize=FALSE,lambda=1,dispersion=1,ncores=1L,
               screen="SIS",nsis=12L,screen.nthreads=1L)
  small <- do.call(l0glmFit,args)
  full <- local({
    local_mocked_bindings(.package="L0glm",L0glm_local_workspace=function(...) NULL)
    do.call(l0glmFit,args)
  })
  expect_lt(small$local.search$workspace[["working.rows"]],48L)
  expect_true(length(small$local.search$pair.trials)>0L)
  expect_equal(small$local.search$pair.trials,full$local.search$pair.trials)
  expect_equal(small$local.search$history,full$local.search$history)
  expect_equal(coef(small),coef(full))
})
