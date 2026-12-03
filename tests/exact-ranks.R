library(robslopes)
source(file.path("fixtures", "exact-ranks.R"))
checks <- 0L; failures <- 0L
check <- function(ok, label) {
  checks <<- checks+1L
  if (!isTRUE(ok)) { failures <<- failures+1L; cat("FAIL",label,"\n") }
}
for (d in cases) {
  n <- length(d$x)
  set.seed(6023)
  orders <- list(seq_len(n),rev(seq_len(n)),sample.int(n))
  for (p in seq_along(orders)) {
    x <- d$x[orders[[p]]]; y <- d$y[orders[[p]]]
    for (i in seq_along(d$ranks)) {
      set.seed(6023)
      got <- tryCatch(robslopes:::rcpp_TheilSen(x,y,FALSE,floor((n+2)/2),d$ranks[i])[2],error=identity)
      check(is.numeric(got) && isTRUE(got==d$expected[i]), paste(d$name,p,"rank",d$ranks[i],"expected",format(d$expected[i],digits=17),"got",if(is.numeric(got)) format(got,digits=17) else conditionMessage(got)))
    }
    for (i in seq_along(d$thresholds)) {
      got <- robslopes:::rcpp_countIAs(x,y,-Inf,d$thresholds[i])
      check(all(got==c(d$below[i],d$equal[i])),paste(d$name,p,"threshold",format(d$thresholds[i],digits=17),"expected",paste(c(d$below[i],d$equal[i]),collapse=","),"got",paste(got,collapse=",")))
    }
    got <- robslopes:::rcpp_countIAs(x,y,-Inf,Inf)
    check(all(got==c(d$finite,d$vertical)),paste(d$name,p,"finite/vertical population"))
  }
  cat("Completed",d$name,"cumulative checks",checks,"failures",failures,"\n")
}
# Large exact degeneracies must terminate without enumerating all pairs.
for (duplicates in c(FALSE,TRUE)) {
  x <- if(duplicates) rep(seq_len(2048),each=2) else seq_len(4096)
  y <- 2*x+1
  set.seed(6023)
  output <- capture.output(got <- TheilSen(x,y,verbose=TRUE)$slope)
  cat(output,sep="\n")
  check(got==2 && any(grepl("without enumeration",output)),paste("large degeneracy",duplicates))
}
cat("EXACT_CHECKS",checks,"EXACT_FAILURES",failures,"\n")
if(failures) quit(status=1)
