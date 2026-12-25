library(clubSandwich)
data <- read.delim("cvdata.tsv")
scores <- read.delim("scores.tsv",header=FALSE,col.names=c("fold","group","id","regions","score"))
stopifnot(nrow(scores)==120,!anyDuplicated(scores[c("group","id")]),all(scores$fold==data$fold[scores$id]))
traits <- read.delim("mss/traits.tsv",encoding="UTF-8")$trait
old <- read.delim("mss/mss_models.tsv")
res <- list()
for(g in unique(scores$group)){
 x <- merge(data,subset(scores,group==g),by=c("id","fold"))
 print(c(g,nrow(x),sum(is.finite(x$score)),cor(x$score,x$gdm,use="complete.obs")))
 x$score <- as.numeric(scale(x$score))
 for(adjust in 0:1){
  covars <- c("score","maternal_age","pre_bmi","pc1","pc2",if(g=="Overall")"male",if(adjust)"gdm")
  tab <- do.call(rbind,lapply(traits,function(tr){
   x$y <- as.numeric(scale(x[[tr]]))
   a <- subset(x,is.finite(score)&is.finite(y))
   fit <- lm(reformulate(covars,"y"),a)
   b <- unname(coef(fit)["score"])
   test <- coef_test(fit,vcov="CR2",cluster=a$pair,coefs="score",test="Satterthwaite")
   width <- qt(.975,test$df_Satt)*test$SE
   ref <- subset(old,stratum==tolower(g)&trait==tr&specification=="archived"&added_gdm==adjust)
   data.frame(group=g,adjust_GDM=adjust,trait=tr,n=nrow(a),original_beta=ref$beta,beta=b,lower=b-width,upper=b+width,p=test$p_Satt)
  }))
  tab$q23 <- p.adjust(tab$p,"BH")
  orig <- tab$trait!="non_hdl"
  tab$q22 <- NA_real_
  tab$q22[orig] <- p.adjust(tab$p[orig],"BH")
  res[[length(res)+1]] <- tab
 }
}
results <- do.call(rbind,res)
print(subset(results,trait %in% c("hdl","bmi","bf","tc","non_hdl")),digits=3)
write.csv(results,"results/CV_associations.csv",row.names=FALSE,na="")
