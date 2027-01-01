# Independent recomputation from saved tables, using pairwise concordance and threshold precision.
read <- function(n) read.csv(paste0("results/risk/",n,".csv"))
d <- subset(read.csv("data/risk/dataset_realism_diagnostics.csv"),simulator=="S2")
m <- read.csv("data/risk/replicate_metrics.csv")
stopifnot(all(m$FP+m$TP==m$calls),all(abs(m$TP/m$DE_injected-m$TPR_overall)<1e-10))
f <- tapply(m$FP/pmax(1,m$calls),m$dataset,max)
stopifnot(all(abs(f[d$dataset]-d$maximum_FDP)<1e-10))
for(n in c("matrix","matrix_exact","scenario")){
 b <- read(n)
 stopifnot(sum(b$N)==300,sum(b$events)==22,sum(b$above25)==37,all(b$lower<=b$rate+1e-12),all(b$upper>=b$rate-1e-12))
}
s <- read("summary")
for(a in unique(s$analysis)){
 p <- read(paste0(a,"_heldout"))
 tuning <- read(paste0(a,"_tuning"))
 stopifnot(nrow(tuning)==50,all(tuning$lambda>0),all(table(p$dataset,p$iteration)==1),
   all(p$event==(f[p$dataset]>if(a=="above25") .25 else .5)),length(unique(p$dataset))==if(a=="full_rank")288 else 300)
 for(h in c("tree","ridge","base")){
  v <- s[s$analysis==a & s$model==h,]
  z <- sapply(split(p,p$iteration),function(q){
   y <- q$event;w <- q[[h]]
   if(h=="base")for(j in 1:5)stopifnot(all(abs(w[q$fold==j]-mean(y[q$fold!=j]))<1e-10))
   u <- outer(w[y==1],w[y==0],"-")
   c(mean((u>0)+.5*(u==0)),mean(sapply(w[y==1],function(t)mean(y[w>=t]))),mean((y-w)^2))
  })
  delta <- abs(rowMeans(z)-unlist(v[c("AUC","AP","Brier")]))
  cat(a,h,"absolute metric differences",delta,"\n")
  stopifnot(max(delta)<1e-9)
 }
}
b <- read("risk_bands"); q <- read("primary_heldout")
stopifnot(all(abs(tapply(q$ridge,q$dataset,mean)[b$dataset]-b$ridge)<1e-10),sum(read("bootstrap_roots")$Freq)==500,sum(read("method_counts")$N)==1200)
print(table(b$band,b$event))
cat("PASS: archived counts, event labels, matrix totals, dataset folds, training baseline, metrics, ridge averages, bootstrap and method totals.\n")
# Verify calibration, alert coverage and identity of the highest band.
for(h in c("ridge","tree")){
  estimates <- sapply(split(q,q$iteration),function(u){
    logodds <- qlogis(pmax(.001,pmin(.999,u[[h]])))
    coef(glm(event~logodds,data=u,family=binomial()))
  })
  target <- subset(s,analysis=="primary" & model==h)
  stopifnot(max(abs(rowMeans(estimates)-c(target$intercept_mean,target$slope_mean)))<1e-7)
  cat(h,"joint calibration",rowMeans(estimates),"\n")
}
stopifnot(setequal(b$dataset[b$band=="high"],d$dataset[!d$batch_design_full_rank]))
for(i in seq_len(nrow(read("alerts")))){
 row <- read("alerts")[i,]; a <- b[[row$model]]>=row$threshold
 stopifnot(sum(a)==row$flagged,abs(mean(a[b$event==1])-row$sensitivity)<1e-9,
 abs(mean(!a[b$event==0])-row$specificity)<1e-9,abs(mean(b$event[a])-row$precision)<1e-9)
}
cat("PASS: joint calibration coefficients, alerts and high-band overlap with rank deficiency.\n")
