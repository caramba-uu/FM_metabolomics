index_crossval <- function(y, nfold, nrep, balanced=is.factor(y), subset=TRUE) {
  sample1 <- function(x, ...) x[sample.int(length(x), ...)]
  
  ny <- length(y)
  idx <- (1:length(y))[subset]
  n <- length(idx)
  ## Number missing to same number of samples in every fold
  nmiss <- ceiling(n/nfold)*nfold - n
  folds <- do.call("cbind", replicate(nrep, {if (!balanced) {
    ind <- sample1(idx)
  } else {
    levs <- if(is.factor(y)) levels(y) else unique(y)
    ind <- do.call("c", lapply(levs, function(l) {
      i <- idx[y[idx]==l]
      sample1(i)
    }))
  }
    ind <- matrix(c(ind, rep(NA,nmiss)), byrow=TRUE, ncol=nfold)
    ind <- apply(ind, 2, function(i) 1:ny %in% i)
  }, simplify=FALSE))
  folds <- as.data.frame(folds)
  names(folds) <- sprintf("rep%ifold%i", rep(1:nrep,each = nfold), rep(1:nfold, nrep))
  return(folds)
}

ho <- function(X, Y, holdouts=index_crossval(Y, 5, 10), fitfn, predictfn, vipfn) {
  id <- rownames(X)
  fit0 <- fitfn(X, Y)
  pred <- predictfn(fit0, X)
  pred <- pred %>% dplyr::transmute("id"=id, "Y"=Y, "h"=0, "holdout"=FALSE, "pred"=prediction, "lpred"=probability, "p1"=scores.p1, "p2"=scores.p2)
  n <- ncol(holdouts)
  fits <- lapply(1:n, function(h) fitfn(X[!holdouts[[h]], ], Y[!holdouts[[h]]]))
  pred <- rbind(pred, do.call("rbind", lapply(1:n, function(h) {
    pred <- predictfn(fits[[h]], X)
    pred$holdout <- holdouts[[h]]
    pred %>% dplyr::transmute("id"=id, "Y"=Y, "h"=h, "holdout"=holdout, "pred"=prediction, "lpred"=probability, "p1"=scores.p1, "p2"=scores.p2)
  })))
  if (!missing(vipfn)) {
    vip <- vipfn(fit0)
    vip <- data.frame(var=names(vip), vip=vip, h=0)
    vip <- rbind(vip, do.call("rbind", lapply(1:n, function(h) { vp <- vipfn(fits[[h]]); data.frame(var=names(vp), vip=vp, h=h)})))
  }
  
  list(pred=pred, vip=vip, fit0=fit0)
}


permho <- function(X, Y, fixed=c(), holdouts=index_crossval(Y, 5, 10), fitfn, predictfn, vipfn, rep=100, seed, dir="plsdaperm") {
  toperm <- setdiff(colnames(X), fixed)
  if (!missing(seed)&!is.na(seed))
    set.seed(seed)
  dir.create(dir, showWarnings = FALSE)
  n <- nrow(X)
  order.perm <- lapply(1:rep, function(k) sample(1:n))
  perf.perm <- lapply(1:rep, function(k) {
    fnm <- file.path(dir, sprintf("perm%04i", k))
    if (file.exists(fnm)) {
      perfp <- readRDS(fnm)
    } else {
      f <- ho(X=cbind(X[, toperm] %>% mutate(order=order.perm[[k]]) %>% arrange(order) %>% dplyr::select(-order), X[, fixed, drop=FALSE]), Y=factor(X$FM1_HC0), holdouts = holdouts, fitfn, predictfn, vipfn)
      perfp <- f$pred %>% filter(holdout) %>% group_by(h) %>% dplyr::summarize(ER=mean(pred != Y), acc=mean(pred==Y), auc={a<-try(as.numeric(auc(roc(Y~lpred, levels=0:1, direction="<"))), silent=TRUE); if (inherits(a, "try-error")) NA else a})
      saveRDS(perfp, file=fnm)
    }
    perfp
  })
}