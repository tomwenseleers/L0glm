# Run in a fresh R session from the repository root with the installed package.
# The stripped-down control disables only the additional two-predictor search.
library(L0glm)
source("benchmarks/benchmark_local_search.R")
source("benchmarks/benchmark_support_difficulty.R")

pair_cover_design <- function(seed) {
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  planted <- diag(4)[rep(seq_len(4),each=3),]
  extra <- replicate(8,as.numeric(seq_len(12) %in% sample.int(12,3)))
  unique(cbind(planted,extra),MARGIN=2)
}

# Every selected column can cover at most three rows. Four disjoint columns
# attain the lower bound of 4 for residual sum of squares plus support size.
benchmark_pair_covers <- function(output="benchmarks/plots/website",seeds=1:100) {
  dir.create(output,showWarnings=FALSE,recursive=TRUE)
  l0glmThreads(blas=1L,openmp=1L)
  y <- rep(1,12)
  fit <- function(X,variant) {
    control <- if(variant=="auto") list() else list(pair.width=0L)
    l0glmFit(X,y,intercept=FALSE,dispersion=1,lambda=1,normalize=FALSE,
             control.local=control,ncores=1L)
  }
  arms <- c("no_pairs","auto")
  for(v in arms) invisible(fit(pair_cover_design(17),v))
  runs <- do.call(rbind,lapply(seeds,function(seed) {
    X <- pair_cover_design(seed)
    if(seed%%10L==1L) gc()
    do.call(rbind,lapply(if(seed%%2L) arms else rev(arms),function(variant){
      started <- Sys.time()
      f <- fit(X,variant)
      seconds <- as.numeric(difftime(Sys.time(),started,units="secs"))
      b <- as.numeric(coef(f))
      s <- f$local.search
      objective <- sum((y-X%*%b)^2)+sum(b!=0)
      stopifnot(abs(s$final$value-12*log(2*pi)-objective)<1e-7,objective>=4-1e-7)
      data.frame(seed,p=ncol(X),variant,seconds,pair_seconds=s$pair.seconds,
        objective,optimal=abs(objective-4)<1e-7,planted=identical(which(b!=0),1:4),
        selected=paste(which(b!=0),collapse=","),
        moves=paste(grep("^swap2:",s$history$move,value=TRUE),collapse="|"))
    }))
  }))
  write.csv(runs,file.path(output,"pair-cover-runs.csv"),row.names=FALSE)
  pair_cover_solutions(runs,output)
  # Independently enumerate every support of each missed control, outside timings.
  missed <- subset(runs,variant=="no_pairs" & !optimal)
  check <- do.call(rbind,lapply(seq_len(nrow(missed)),function(i) {
    seed <- missed$seed[i]
    X <- pair_cover_design(seed)
    active <- as.integer(strsplit(missed$selected[i],",")[[1L]])
    scores <- vapply(0:(2^ncol(X)-1),function(mask) {
      J <- which(as.logical(intToBits(mask)[seq_len(ncol(X))]))
      rss <- if(length(J))sum(lm.fit(X[,J,drop=FALSE],y)$residuals^2) else sum(y^2)
      c(rss+length(J),length(setdiff(active,J)),length(setdiff(J,active)))
    },numeric(3))
    best <- function(k)min(scores[1,scores[2,]==k & scores[3,]==k])
    data.frame(seed,subsets=ncol(scores),minimum=min(scores[1,]),
      minimisers=sum(abs(scores[1,]-4)<1e-7),one_swap=best(1),two_swaps=best(2))
  }))
  write.csv(check,file.path(output,"pair-cover-enumeration.csv"),row.names=FALSE)
  print(aggregate(cbind(optimal,planted,seconds)~variant,runs,sum))
  invisible(runs)
}

# Count all supports attaining 4 independently of the solver. At that value
# exactly four columns must cover the 12 rows and hence must be disjoint.
pair_cover_solutions <- function(runs,output) {
  default <- subset(runs,variant=="auto",select=c(seed,selected,objective,optimal,planted))
  default$optimal_supports <- vapply(default$seed,function(seed) {
    X <- pair_cover_design(seed)
    sum(combn(ncol(X),4L,function(j)all(rowSums(X[,j])==1)))
  },numeric(1))
  default$R <- as.character(getRversion())
  write.csv(default,file.path(output,paste0("pair-cover-R",getRversion(),".csv")),row.names=FALSE)
  invisible(default)
}

# Refresh only the L0glm entries in the comparison to other methods. Check
# that all paired fits used the original training and test draws.
benchmark_pair_regression <- function(output="benchmarks/plots/website") {
  path <- function(x)file.path(output,paste0(x,".csv"))
  old <- read.csv(path("support-difficulty-runs"))
  previous <- read.csv(path("local-search-runs"))
  # Leave existing benchmark files intact if the local BLAS or generator
  # changes the simulated data. Verify both designs before publishing.
  stage <- tempfile("paired-")
  benchmark_local_search(stage)
  local <- read.csv(file.path(stage,"local-search-runs.csv"))
  stopifnot(setequal(previous$data_hash,local$data_hash))
  ar <- benchmark_support_difficulty(stage,compare.pairs=TRUE)
  selected <- subset(ar,variant=="auto")
  index <- match(selected$data_hash,ifelse(old$method=="L0glm",old$data_hash,NA))
  stopifnot(!anyNA(index),!anyDuplicated(index),length(index)==sum(old$method=="L0glm"))
  stopifnot(all(file.copy(list.files(stage,full.names=TRUE),output,overwrite=TRUE)))
  old[index,] <- selected[,names(old)]
  write.csv(old,path("support-difficulty-runs"),row.names=FALSE)
  ok <- subset(old,status=="ok")
  tab <- merge(aggregate(cbind(GIC,TP,FP,F1,MCC,prediction)~model+n+p+k+method+tune,ok,mean),
    aggregate(seconds~model+n+p+k+method+tune,ok,median),by=c("model","n","p","k","method","tune"))
  write.csv(tab,path("support-difficulty"),row.names=FALSE)
  keep <- c("model","seed","data_hash","variant","GIC","TP","FP","prediction",
            "seconds","pair_seconds","coefficients")
  results <- rbind(data.frame(design="abess",local[local$variant!="disabled",keep]),
                   data.frame(design="AR(1)",ar[,keep]))
  paired <- merge(subset(results,variant=="no_pairs"),subset(results,variant=="auto"),
                  by=c("design","model","seed","data_hash"),suffixes=c(".control",".default"))
  stopifnot(2*nrow(paired)==nrow(results))
  print(aggregate(cbind(seconds.control,seconds.default)~design,paired,sum))
  print(table(identical_coefficients=paired$coefficients.control==paired$coefficients.default))
  invisible(paired)
}

# Same Gaussian design and random-number sequence as benchmark_website_examples.R.
# File-backed mode needs 8 GB of temporary storage. It uses ordinary streamed
# ISIS, without restricting subsequent scans to a resident working set.
benchmark_pair_million <- function(output="benchmarks/plots/website",filebacked=TRUE) {
  if(filebacked) library(bigmemory)
  l0glmThreads(blas=1L,openmp=1L)
  n <- 1000L
  p <- 1000000L
  src <- if(filebacked) filebacked.big.matrix(nrow=n,ncol=p,type="double",
      backingfile=basename(tempfile(fileext=".bin")),descriptorfile=basename(tempfile(fileext=".desc")),
      backingpath=tempdir()) else matrix(0,n,p)
  set.seed(123,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  for(j in seq.int(1L,p,by=1000L))
    src[,j:(j+999L)] <- matrix(rnorm(n*1000L),n,1000L)
  active <- sample.int(p,60L)
  beta <- numeric(p)
  beta[active] <- runif(60L,-.8,.8)
  set.seed(1L)
  y <- as.numeric(src[,active]%*%beta[active])+rnorm(n)
  X <- if(filebacked) l0glmData(src,control=list(block.columns=4096L,block.cells=4096000L,
    working.columns=0L,nthreads=8L)) else src
  records <- list()
  for(i in 1:3) for(v in if(i%%2L)c("no_pairs","auto") else c("auto","no_pairs")) {
    ctl <- if(v=="auto") list() else list(pair.width=0L)
    gc()
    started <- Sys.time()
    fit <- l0glmFit(X,y,family=gaussian(),control.local=ctl)
    seconds <- as.numeric(difftime(Sys.time(),started,units="secs"))
    m <- l0glmMetrics(fit,beta_true=beta)
    if(v=="auto") {
      metrics <- m
      metrics$screening_threads <- fit$screening$nthreads
    }
    records[[length(records)+1L]] <- data.frame(run=i,variant=v,filebacked,seconds,
      pair_seconds=sum(fit$local.search$pair.seconds),coefficients=digest::digest(coef(fit),algo="xxhash64"),
      m[c("gic","TP","FP")])
  }
  runs <- do.call(rbind,records)
  stopifnot(length(unique(runs$coefficients[runs$variant=="auto"]))==1L)
  times <- subset(runs,variant=="auto",select=c(run,seconds))
  metrics$seconds <- median(times$seconds)
  metrics <- metrics[,names(read.csv(file.path(output,"million-metrics.csv")))]
  name <- if(filebacked) "pair-million-runs.csv" else "pair-million-dense-runs.csv"
  write.csv(runs,file.path(output,name),row.names=FALSE)
  if(!filebacked) {
    write.csv(times,file.path(output,"million-timings.csv"),row.names=FALSE)
    write.csv(metrics,file.path(output,"million-metrics.csv"),row.names=FALSE)
  }
  print(runs)
  invisible(runs)
}
