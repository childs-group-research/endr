# Summarise paired measurements and draw the figure. Run after study.R.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
folder <- args[1]
read_result <- function(name) read.delim(file.path(folder,name),check.names=FALSE)
rhs <- read_result("rhs.tsv.gz")
solves <- read_result("solves.tsv.gz")
accuracy <- read_result("accuracy.tsv.gz")
geo <- function(x) exp(mean(log(x)))
paired <- function(x, fields, metric) {
  groups <- split(x, interaction(x[fields],drop=TRUE))
  do.call(rbind,lapply(groups,function(g) {
    by_layout <- split(g,g$layout)
    med <- vapply(by_layout,function(z) geo(z[[metric]]),numeric(1))
    winner <- names(which.min(med))
    ref <- by_layout[[winner]]
    do.call(rbind,lapply(by_layout,function(z) {
      ratios <- log(z[[metric]]/ref[[metric]][match(z$block,ref$block)])
      margin <- qt(.975,length(ratios)-1L)*sd(ratios)/sqrt(length(ratios))
      data.frame(z[1L,fields,drop=FALSE],metric=metric,layout=z$layout[1],
                 geometric_mean=geo(z[[metric]]),comparator=winner,
                 ratio=exp(mean(ratios)),lower=exp(mean(ratios)-margin),
                 upper=exp(mean(ratios)+margin))
    }))
  }))
}
rhs_comp <- paired(rhs,c("id","seed","feed"),"rhs_us")
solve_comp <- paired(solves,c("id","seed","feed","entry","method"),"ms")
write_output <- function(x,name) {
  con <- gzfile(file.path(folder,name),"wt")
  on.exit(close(con))
  write.table(x,con,sep="\t",quote=FALSE,row.names=FALSE)
}
write_output(rhs_comp,"rhs-comparisons.tsv.gz")
write_output(solve_comp,"solve-comparisons.tsv.gz")

# Keep access fixed when comparing the two actual bioenergetic feeding kernels.
compare_feeding <- function(x,more,metric) {
  x <- subset(x,law=="bio" & consumers>0 & layout=="sparse")
  x$layout <- x$feed
  paired(x,c("id","seed",more),metric)
}
write_output(compare_feeding(rhs,character(),"rhs_us"),"feeding-comparisons.tsv.gz")
write_output(compare_feeding(solves,c("entry","method"),"ms"),"feeding-solve-comparisons.tsv.gz")

# Use the ordinary feeding choice for layout comparisons, with the empty-web bypass.
primary <- subset(rhs,(consumers==0 & feed=="skip") |
                    (consumers>0 & feed==ifelse(law=="bio","grouped","sparse")))
point <- aggregate(cbind(rhs_us,feeding_us,build_us,occupancy) ~ id + layout,primary,median)
webs <- c("large-thin","large-mid-low","large-mid-high","large-quarter","large-half","large-full")
if (all(webs %in% point$id)) {
  png(file.path(folder,"access-and-feeding.png"),width=1800,height=820,res=160)
  par(mfrow=c(1,2),mar=c(4.4,4.0,3.4,1.3),mgp=c(2.4,.75,0),bty="l",las=1)
  colours <- c(routes="#9A4F12",sparse="#14645C",dense="#3456A3")
  x <- subset(point,id %in% webs & layout %in% names(colours))
  plot(NA,xlim=c(0,100),ylim=c(0,1.1*max(x$rhs_us)),xlab="Occupied actor–stock pairs (%)",
       ylab="Full derivative (µs)",main="Distinct profiles, 32 stocks",font.main=2)
  for (name in names(colours)) {
    z <- x[x$layout==name,]
    z <- z[order(z$occupancy),]
    lines(z$occupancy*100,z$rhs_us,type="o",pch=16,lwd=2,col=colours[name])
  }
  legend("topleft",legend=c("Packed routes","Sparse Eigen","Dense Eigen"),col=colours,lwd=2,bty="n",cex=.82)
  ids <- c("large-thin","large-grazers","large-diets","large-heterogeneous","large-classic","large-linear")
  z <- subset(point,layout=="sparse")
  z <- z[match(ids,z$id),]
  labels <- c("No consumers","Bio, 3 prey","Bio, 128 prey","Bio, varied links","Classic, 128 prey","Linear, 128 prey")
  par(mar=c(4.4,8.2,3.4,1.2))
  bound <- max(z$rhs_us)*1.15
  barplot(rbind(z$feeding_us,z$rhs_us-z$feeding_us)[,rev(seq_along(ids))],
                horiz=TRUE,space=.48,axes=FALSE,names.arg=rev(labels),cex.names=.80,
                xlim=c(0,bound),col=c("#365D77","#C4DCDA"),border=NA,
                main="Cost of including consumers",xlab="Full derivative (µs)")
  axis(1)
  legend("topright",fill=c("#365D77","#C4DCDA"),border=NA,bty="n",cex=.75,
         legend=c("Feeding and species losses","Remaining derivative"))
  dev.off()
}
cat(nrow(rhs),"matched RHS timings and",nrow(solves),"checked native solves;",
    "maximum tolerance fractions",max(accuracy$rate_error),"and",max(solves$state_error),"\n")
