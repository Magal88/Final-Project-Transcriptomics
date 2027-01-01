#!/usr/bin/env Rscript
# Run from repository root: Rscript scripts/07_risk_analysis.R
# Dependencies: rpart, glmnet. Uses existing metrics only; never fabricates observations.
suppressPackageStartupMessages({library(rpart);library(glmnet)})
set.seed(71)
out <- 'results/risk'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
save_csv <- function(x,name) write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE)
required_file <- function(p) {if(!file.exists(p)) stop('Missing input: ',p);read.csv(p,check.names=FALSE)}
stopifnot(file.exists('results/sample_metadata.csv'),file.exists('data/risk/dataset_realism_diagnostics.csv'),file.exists('data/risk/replicate_metrics.csv'))
# Real experiment: identifiability and batch allocation, NOT biological FDP prediction.
a <- required_file('results/sample_metadata.csv')
stopifnot(all(c('sample.id','condition','experiment.number') %in% names(a)),!anyDuplicated(a$sample.id),!anyNA(a[c('condition','experiment.number')]))
tab <- table(a$condition,a$experiment.number)
stopifnot(nrow(tab)==2)
design <- model.matrix(~ factor(experiment.number)+factor(condition),a)
bp <- prop.table(tab,margin=1)
tv_real <- sum(abs(bp[1,]-bp[2,]))/2
save_csv(data.frame(condition=rownames(tab),as.data.frame.matrix(tab),check.names=FALSE),'real_allocation')
save_csv(data.frame(N=nrow(a),rank=qr(design)$rank,columns=ncol(design),TV=tv_real,condition_number=kappa(design,exact=TRUE)),'real_design')
# Strict data contract. One row per dataset, four evaluations per dataset.
d <- required_file('data/risk/dataset_realism_diagnostics.csv')
m <- required_file('data/risk/replicate_metrics.csv')
reqd <- c('dataset','simulator','maximum_FDP','batch_total_variation','batch_design_full_rank','n','prop_de','baseline_fraction_abs_log2FC_gt_1')
reqm <- c('dataset','method','status','FDP','FP','calls','TPR_overall')
if(!all(reqd %in% names(d))) stop('Missing diagnostic columns: ',paste(setdiff(reqd,names(d)),collapse=', '))
if(!all(reqm %in% names(m))) stop('Missing metric columns: ',paste(setdiff(reqm,names(m)),collapse=', '))
stopifnot(nrow(d)==750,!anyDuplicated(d$dataset),nrow(m)==3000,all(m$status=='success'),!anyDuplicated(m[c('dataset','method')]),all(table(m$dataset)==4),all(is.finite(m$FDP)),all(abs(m$FDP-m$FP/pmax(m$calls,1))<1e-10))
mx <- tapply(m$FDP,m$dataset,max)[as.character(d$dataset)]
stopifnot(!anyNA(mx),all(abs(mx-d$maximum_FDP)<1e-10))
s <- subset(d,simulator=='S2');s$TV <- s$batch_total_variation
s$rank_ok <- as.integer(s$batch_design_full_rank)
s$event <- as.integer(s$maximum_FDP>.50);s$secondary <- as.integer(s$maximum_FDP>.25)
stopifnot(nrow(s)==300,sum(s$event)==22,sum(s$rank_ok)==288,all(s$TV>=0&s$TV<=1))
# Fixed descriptive categories; do not conflate these with predicted-risk bands.
# Snap rounded CSV representations of exact thirds only for descriptive bands.
tv_group <- s$TV
for (b in c(1/3,2/3)) tv_group[abs(tv_group-b)<1e-12] <- b
s$TV_band <- cut(tv_group,c(-Inf,1/3,2/3,Inf),labels=c('low','moderate','high'))
matrix_report <- function(keys,name) {
 t <- aggregate(cbind(N=rep(1,nrow(s)),events=s$event,above25=s$secondary),s[keys],sum)
 z <- qnorm(.975);n <- t$N;p <- t$events/n
 mid <- (p+z*z/(2*n))/(1+z*z/n)
 half <- z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
 save_csv(data.frame(t,rate=p,lower=pmax(0,mid-half),upper=pmin(1,mid+half)),name)
}
matrix_report(c('n','TV_band','rank_ok'),'matrix');matrix_report(c('n','prop_de'),'scenario')
matrix_report(c('n','TV','rank_ok'),'matrix_exact')
stopifnot(all(table(m$dataset,m$method)==1))
# Stratification is at the DATASET level. A new fold partition per repeat.
folds <- function(y,k) {
 f <- integer(length(y));for(v in 0:1) {i <- sample(which(y==v));f[i] <- rep(seq_len(k),length.out=length(i))};f
}
# Regression tree predicts probabilities under squared error; no extrapolation.
grow <- function(x,y,leaf) rpart(target~.,data=data.frame(target=y,x),method='anova',control=rpart.control(minbucket=leaf,minsplit=2*leaf,maxdepth=2,cp=0,xval=0))
trim <- function(f,cp) if(cp==0) f else prune(f,cp=cp)
grid <- expand.grid(cp=c(.01,.002,0),leaf=c(40,20))
tune_tree <- function(x,y) {
 f <- folds(y,4);loss <- numeric(nrow(grid))
 for(j in 1:4) {v <- f==j
  for(l in unique(grid$leaf)) {fit <- grow(x[!v,,drop=FALSE],y[!v],l)
   for(h in which(grid$leaf==l)) {p <- predict(trim(fit,grid$cp[h]),x[v,,drop=FALSE]);loss[h] <- loss[h]+sum((y[v]-p)^2)}
  }
 }
 grid[which.min(loss),,drop=FALSE]
}
# Ridge tuning is entirely inside outer training folds. glmnet standardizes training data internally.
ridge_predict <- function(x,y,test) {
 x <- as.matrix(x);test <- as.matrix(test)
 if(length(unique(y))<2) stop('Inner ridge training has one outcome class')
 # glmnet requires two columns. A constant column is discarded during fitting.
 if(ncol(x)==1){x <- cbind(x,pad=0);test <- cbind(test,pad=0)}
 inner <- folds(y,4)
 cv <- cv.glmnet(x,y,alpha=0,family='binomial',foldid=inner,nfolds=4,type.measure='deviance',standardize=TRUE)
 list(prob=as.numeric(predict(cv,newx=test,s='lambda.1se',type='response')),lambda=cv$lambda.1se)
}
# Average precision with ties handled as score groups, not arbitrary row order.
scores <- function(y,p) {
 stopifnot(all(is.finite(p)),all(p>=0&p<=1),sum(y)>0,sum(y==0)>0)
 n <- sum(y);o <- order(-p);last <- !duplicated(p[o],fromLast=TRUE)
 tp <- cumsum(y[o])[last];ap <- sum(diff(c(0,tp))/n * tp/which(last))
 auc <- (sum(rank(p,ties.method='average')[y==1])-n*(n+1)/2)/(n*sum(y==0))
 z <- qlogis(pmin(.999,pmax(.001,p)))
 cal <- if(length(unique(p))<=2) rep(NA_real_,2) else tryCatch({fit <- suppressWarnings(glm(y~z,family=binomial()));if(!fit$converged || fit$boundary || any(fit$fitted.values<1e-12 | fit$fitted.values>1-1e-12)) c(NA_real_,NA_real_) else unname(coef(fit))},error=function(e)c(NA_real_,NA_real_))
 c(prevalence=mean(y),AUC=auc,AP=ap,Brier=mean((y-p)^2),intercept=cal[1],slope=cal[2])
}
vars <- c('n','TV','rank_ok')
run <- function(dat,label,features=vars,target='event') {
 set.seed(71); choices <- list()
 x <- dat[features];y <- dat[[target]]
 stopifnot(!anyNA(x),all(vapply(x,is.numeric,logical(1))),!anyDuplicated(dat$dataset),sum(y)>=5,sum(y==0)>=5)
 results <- list();predictions <- list();roots <- character()
 for(r in 1:10) {
  f <- folds(y,5);p <- data.frame(base=rep(NA_real_,length(y)),tree=NA_real_,ridge=NA_real_)
  for(j in 1:5) {
   v <- f==j;train <- x[!v,,drop=FALSE];test <- x[v,,drop=FALSE]
   g <- tune_tree(train,y[!v]);fit <- trim(grow(train,y[!v],g$leaf),g$cp)
   roots <- c(roots,as.character(fit$frame$var[1]))
   p$base[v] <- mean(y[!v]);p$tree[v] <- pmin(1,pmax(0,predict(fit,test)))
   rr <- ridge_predict(train,y[!v],test)
   p$ridge[v] <- rr$prob
   choices[[length(choices)+1]] <- data.frame(iteration=r,fold=j,lambda=rr$lambda,leaf=g$leaf,cp=g$cp)
  }
  stopifnot(!anyNA(p))
  predictions[[r]] <- data.frame(dataset=dat$dataset,iteration=r,fold=f,event=y,p)
  for(h in names(p)) results[[length(results)+1]] <- data.frame(analysis=label,iteration=r,model=h,as.list(scores(y,p[[h]])))
 }
 save_csv(do.call(rbind,choices),paste0(label,'_tuning'))
 pred <- do.call(rbind,predictions);save_csv(pred,paste0(label,'_heldout'))
 save_csv(data.frame(root=roots),paste0(label,'_roots'))
 do.call(rbind,results)
}
all_scores <- rbind(run(s,'primary'),run(s,'TV_only','TV'),run(subset(s,rank_ok==1),'full_rank'),run(s,'above25',target='secondary'),run(s,'oracle',c(vars,'baseline_fraction_abs_log2FC_gt_1')))
all_scores[all_scores$model=='base',c('intercept','slope')] <- NA_real_
save_csv(all_scores,'performance')
summary <- aggregate(cbind(AUC,AP,Brier)~analysis+model,all_scores,mean)
for(metric in c('AUC','AP','Brier','prevalence','intercept','slope')){
  for(i in seq_len(nrow(summary))){
   a <- all_scores[all_scores$analysis==summary$analysis[i] & all_scores$model==summary$model[i],metric]
   if(any(is.finite(a))) for(fun in c('mean','min','max')){
     summary[i,paste(metric,fun,sep='_')] <- match.fun(fun)(a,na.rm=TRUE)
   }
  }
}
save_csv(summary,'summary');print(summary[,1:5])
# Repeated OOF predictions are dependent; these summaries are descriptive, not independent CIs.
oof <- required_file(file.path(out,'primary_heldout.csv'))
z <- aggregate(cbind(tree,ridge)~dataset,oof,mean)
z <- merge(s[c('dataset','event')],z)
band <- function(p) cut(p,c(-Inf,.05,.15,Inf),right=FALSE,labels=c('low','moderate','high'))
z$band <- band(z$ridge);save_csv(z,'risk_bands')
alerts <- list()
for(h in c('tree','ridge')) for(t in c(.05,.15)) {
 q <- z[[h]]>=t;e <- z$event==1
 alerts[[length(alerts)+1]] <- data.frame(model=h,threshold=t,flagged=sum(q),sensitivity=mean(q[e]),specificity=mean(!q[!e]),precision=if(any(q))mean(e[q])else NA_real_)
}
save_csv(do.call(rbind,alerts),'alerts')
mm <- merge(m,z[c('dataset','band')]);mm$extreme <- as.integer(mm$FDP>.5)
save_csv(aggregate(cbind(N=rep(1,nrow(mm)),events=mm$extreme)~band+method,mm,sum),'method_counts')
save_csv(aggregate(cbind(FDP,TPR_overall)~band+method,mm,mean),'method_means')
# Full-data tree is descriptive ONLY, after CV. Root stability uses dataset bootstrap.
set.seed(71);x <- s[vars];y <- s$event;g <- tune_tree(x,y);fit <- trim(grow(x,y,g$leaf),g$cp)
capture.output(g,print(fit),file=file.path(out,'tree.txt'))
roots <- replicate(500,{i <- sample.int(nrow(s),replace=TRUE);as.character(trim(grow(x[i,,drop=FALSE],y[i],g$leaf),g$cp)$frame$var[1])})
save_csv(as.data.frame(table(roots)),'bootstrap_roots')
calibration <- do.call(rbind,lapply(c('ridge','tree'),function(h){
 v <- z[[h]]
 data.frame(model=h,aggregate(cbind(N=rep(1,length(v)),events=z$event,pred_sum=v),list(band=band(v)),sum))
}))
save_csv(transform(calibration,observed=events/N,predicted=pred_sum/N),'calibration')
pdf(file.path(out,'figures.pdf'),width=10,height=7)
if(nrow(fit$frame)>1){
  par(mar=c(1,1,3,1))
  xy <- plot(fit,uniform=TRUE,margin=.17,branch=.55)
  frame <- fit$frame
  split <- labels(fit,pretty=0)
  for(i in seq_len(nrow(frame))){
    id <- as.integer(row.names(frame)[i])
    title0 <- if(id==1) "All S2 datasets" else split[i]
    txt <- sprintf("%s\n%d/%d events (%.1f%%)",title0,round(frame$n[i]*frame$yval[i]),frame$n[i],100*frame$yval[i])
    x0 <- xy$x[i]; y0 <- xy$y[i]
    w <- strwidth(txt,cex=1.05)/2+.05
    rect(x0-w,y0-.045,x0+w,y0+.045,col="#e6f1f5",border="#225678")
    text(x0,y0,txt,cex=1.05,col="#143954")
  }
  title("Figure 8. Full S2 probability tree (descriptive)")
}
mt <- required_file(file.path(out,'matrix.csv'));i <- seq_len(nrow(mt))
par(mar=c(5,13,4,2));plot(mt$rate,i,xlim=c(0,1.12),yaxt='n',ylab='',xlab='Extreme event proportion (95% Wilson interval)',main='Figure 9. Observed S2 risk by design',pch=19,col='navy')
axis(2,i,sprintf('n=%s TV=%s full rank=%s',mt$n,mt$TV_band,mt$rank_ok),las=1,cex.axis=.78)
segments(mt$lower,i,mt$upper,i,col='steelblue',lwd=2)
text(1.07,i,paste0(mt$events,'/',mt$N),cex=.8)
par(mfrow=c(1,2),mar=c(5,4,4,1),pty='s');cols <- c(tree='navy',ridge='darkorange3')
for(k in 1:2) {
 plot(0:1,0:1,type='n',xlab=c('False positive rate','Predicted probability')[k],ylab=c('Sensitivity','Observed proportion')[k],main=c('Figure 10A. OOF ROC','10B. Calibration by band')[k]);abline(0,1,lty=2,col='grey')
 for(h in names(cols)) {
  p <- z[[h]];yy <- z$event
  if(k==1) {o <- order(-p);end <- !duplicated(p[o],fromLast=TRUE);lines(c(0,cumsum(1-yy[o])[end]/sum(1-yy)),c(0,cumsum(yy[o])[end]/sum(yy)),lwd=2,col=cols[h])}
  else {b <- aggregate(cbind(p,yy)~group,data.frame(p,yy,group=band(p)),mean);points(b$p,b$yy,pch=if(h=='tree')16 else 17,col=cols[h],cex=1.2)}
 }
 legend('bottomright',names(cols),col=cols,pch=c(16,17),bty='n')
}
dev.off()
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines(c('Exploratory post hoc internal validation; no external cohort.','Repeated CV iterations share datasets and are not independent confidence intervals.','Oracle model uses injected truth labels and cannot be deployed on biological data.','Risk-band method comparisons are descriptive and reuse outcomes; not independent tests.','Figure 10B uses repeat-averaged OOF predictions, not a separate holdout.'),file.path(out,'INTERPRETATION.txt'))
