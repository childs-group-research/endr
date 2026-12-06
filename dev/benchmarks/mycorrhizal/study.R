# Run at the repository root with Rscript --vanilla dev/benchmarks/mycorrhizal/study.R OUTPUT [smoke|feeding]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
out <- normalizePath(args[1], mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
smoke <- length(args) == 2L && identical(args[2], "smoke")
feeding_sweep <- length(args) == 2L && identical(args[2], "feeding")
stopifnot(length(args)==1L || smoke || feeding_sweep)
root <- normalizePath(".")
build <- tempfile("myco-dll-")
dir.create(build)
stopifnot(file.copy("dev/benchmarks/mycorrhizal/probe.cpp", build))
includes <- c(file.path(root, "src"), system.file("include", package = "Rcpp"),
              system.file("include", package = "RcppEigen"))
flags <- paste0("-I", shQuote(includes), collapse = " ")
if (Sys.info()[["sysname"]] == "Darwin") {
  sdk <- system2("xcrun", "--show-sdk-path", stdout = TRUE)
  cpp <- file.path(sdk, "usr/include/c++/v1")
  if (file.exists(file.path(cpp, "iterator"))) flags <- paste(flags, "-isystem", shQuote(cpp))
}
withr::with_envvar(c(PKG_CPPFLAGS = flags),
                   pkgload::load_all(root, quiet = TRUE, helpers = FALSE))
dll <- paste0("mycostudy", .Platform$dynlib.ext)
status <- withr::with_dir(build, withr::with_envvar(
  c(PKG_CPPFLAGS = flags),
  system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", "-o", dll, "probe.cpp"),
          stdout = "compile.log", stderr = "compile.log")))
if (status != 0L) stop(paste(readLines(file.path(build, "compile.log")), collapse = "\n"))
dyn.load(file.path(build, dll))
call <- function(name, ...) .Call(name, ..., PACKAGE = "mycostudy")
clock <- function() as.numeric(Sys.time())

case <- function(id, p, f, k, j, density, shared = FALSE, consumers = 0L,
                 diet = "few", law = "bio", strength = 0, solve = "",
                 profile_fraction = NA_real_, heterogeneous = FALSE) {
  data.frame(id, p, f, k, j, density, shared, consumers, diet, law, strength, solve,
             profile_fraction, heterogeneous)
}
design <- do.call(rbind, list(
  case("pair", 2,2,2,3, .30, solve = "both"),
  case("pair-grazer", 2,2,2,3, .30, consumers = 1, solve = "both"),
  case("pair-selective", 2,2,2,3, .30, consumers = 1, strength = 1, solve = "both"),
  case("small", 8,16,2,6, .20, solve = "lsodar"),
  case("small-grazers", 8,16,2,6, .20, consumers = 8, solve = "both"),
  case("small-shared", 8,16,2,6, .8, TRUE, 8),
  case("medium-thin", 32,64,4,24, .06, solve = "lsodar"),
  case("medium-half", 32,64,4,24, .45),
  case("medium-full", 32,64,4,24, 1),
  case("medium-selective", 32,64,4,24, .06, consumers = 32, strength = .65, solve = "both"),
  case("medium-classic", 32,64,4,24, .06, consumers = 32, law = "classic", solve = "both"),
  case("medium-linear", 32,64,4,24, .06, consumers = 32, law = "linear", solve = "both"),
  case("large-thin", 256,512,4,32, .025, solve = "lsodar"),
  case("large-few-forms", 256,512,2,4, .25),
  case("large-quarter", 256,512,4,32, .20),
  case("large-half", 256,512,4,32, .50),
  case("large-full", 256,512,4,32, 1, solve = "lsodar"),
  case("large-shared-thin", 256,512,4,32, .025, TRUE, solve = "lsodar"),
  case("large-shared-full", 256,512,4,32, 1, TRUE, solve = "lsodar"),
  case("large-grazers", 256,512,4,32, .025, consumers = 256, solve = "lsodar"),
  case("large-diets", 256,512,4,32, .025, consumers = 256, diet = "many", solve = "lsodar"),
  case("large-shared-diets", 256,512,4,32, 1, TRUE, 256, "many", solve = "lsodar"),
  case("large-selective", 256,512,4,32, .025, consumers = 256, strength = .65, solve = "lsodar"),
  case("large-strict", 256,512,4,32, .025, strength = 1),
  case("large-classic", 256,512,4,32, .025, consumers = 256, diet = "many", law = "classic", solve = "lsodar"),
  case("large-linear", 256,512,4,32, .025, consumers = 256, diet = "many", law = "linear", solve = "lsodar"),
  case("wide-thin", 512,1024,8,128, .01),
  case("wide-quarter", 512,1024,8,128, .20),
  case("wide-full", 512,1024,8,128, 1),
  case("wide-shared", 512,1024,8,128, 1, TRUE),
  case("fungus-free", 2,0,2,2, 1, consumers = 1, solve = "both"),
  case("four-hosts", 4,4,2,6, .20, consumers = 4),
  case("large-mid-low", 256,512,4,32, .075),
  case("large-mid-high", 256,512,4,32, .14),
  case("wide-mid-low", 512,1024,8,128, .085),
  case("wide-mid-high", 512,1024,8,128, .145),
  case("large-repeated-quarter", 256,512,4,32, 1, TRUE, profile_fraction=.25),
  case("large-repeated-half", 256,512,4,32, 1, TRUE, profile_fraction=.5),
  case("large-heterogeneous", 256,512,4,32, .025, consumers=256, diet="many", heterogeneous=TRUE, solve="lsodar"),
  case("radau-grazers", 64,128,4,16, .10, consumers=64, solve="both")
))
seeds <- if (smoke) 17011L else c(17011L,35023L,68041L)
blocks <- if (smoke) 2L else 7L
if (smoke) design <- design[design$id %in% c("pair", "medium-selective", "fungus-free"), ]
if (feeding_sweep) {
  diets <- expand.grid(degree=c(3L,16L,32L,64L,128L),
                       pattern=c("weight","efficiency","both","uniform"),stringsAsFactors=FALSE)
  design <- do.call(rbind,lapply(seq_len(nrow(diets)),function(i) {
    degree <- diets$degree[i]
    pattern <- diets$pattern[i]
    case(paste(pattern,degree,sep="-"),256,512,4,32,.025,consumers=256,
         diet=as.character(degree),heterogeneous=pattern,
         solve=if (degree %in% c(16,128) && pattern %in% c("both","efficiency")) "lsodar" else "")
  }))
}

make_input <- function(z, seed) {
  p <- z$p
  f <- z$f
  k <- z$k
  j <- z$j
  s <- p + z$consumers
  # The ecological community is paired across the food-web treatments.
  set.seed(seed + 17L*p + j)
  cls <- rep(seq_len(k), length.out = j)
  draw <- function(n, root_profile) {
    count <- if (is.finite(z$profile_fraction)) ceiling(n*z$profile_fraction) else
      if (z$shared) min(n, if (root_profile) 2L else 4L) else n
    m <- matrix(runif(count*j,.12,1.25), count, j)
    present <- matrix(runif(count*j) < z$density, count, j)
    for (a in seq_len(count)) {
      if (root_profile) for (c in seq_len(k)) {
        cols <- which(cls == c)
        present[a, cols[sample.int(length(cols),1L)]] <- TRUE
      } else present[a, sample.int(j,1L)] <- TRUE
    }
    (m * present)[rep(seq_len(count), length.out = n), , drop = FALSE]
  }
  access <- rbind(draw(p,TRUE), draw(f,FALSE))
  h <- if (p == 2L && f == 2L) c(1L,1L) else sample(rep(seq_len(p), length.out = f))
  owner <- c(seq_len(p), h)
  rowcol <- which(access != 0, arr.ind = TRUE)
  half <- matrix(runif(p*k,.3,.75),p,k)
  if (k > 2L) half[seq(1L,p,by=3L), k] <- 0 # zero encodes an unused class inside the probe
  v <- list(classes = as.integer(k), class = cls - 1L, owner = owner - 1L,
            row = rowcol[,1]-1L, col = rowcol[,2]-1L, value = access[rowcol],
            half = half, content = (half>0)*matrix(runif(p*k,.02,.08),p,k),
            growth = runif(p,.18,.32), cap = runif(p,.03,.07), yield = runif(f,.4,.7),
            loss = runif(f,.06,.12), demand_rate = runif(f,.3,.6),
            strength = rep(z$strength,p), selective = z$strength > 0,
            threshold = rep(.0001,p), turnover = rep(.12,j), supply = rep(3,j))
  v$turnover[j] <- 0
  bp <- runif(p,.55,.85)
  x <- runif(j,1.7,2.4)
  m <- runif(f,.08,.22)
  set.seed(seed+31L*p+z$consumers)
  prod <- as.integer(round(seq(1,s,length.out=p)))
  consumers <- setdiff(seq_len(s),prod)
  species_ids <- paste0("sp",seq_len(s))
  adjacency <- matrix(FALSE,s,s,dimnames=list(species_ids,species_ids))
  for (idx in seq_along(consumers)) {
    pool <- c(prod, head(consumers,idx-1L))
    degree <- switch(z$diet, few=3L, many=ceiling(s/4), as.integer(z$diet))
    adjacency[consumers[idx], pool[sample.int(length(pool),min(degree,length(pool)))]] <- TRUE
  }
  preferences <- "homogeneous"
  eff <- .65
  pattern <- as.character(z$heterogeneous)
  if (pattern %in% c("TRUE","weight","efficiency","both")) {
    edges <- which(adjacency, arr.ind=TRUE)
    weights <- runif(nrow(edges),.4,1.6)
    sums <- rowsum(weights,edges[,1],reorder=TRUE)
    weights <- weights/as.numeric(sums[match(edges[,1],consumers),1L])
    link_matrix <- function(a) Matrix::sparseMatrix(i=edges[,1],j=edges[,2],x=a,
                                  dims=c(s,s),dimnames=dimnames(adjacency))
    if (pattern %in% c("TRUE","weight","both")) preferences <- link_matrix(weights)
    if (pattern %in% c("TRUE","efficiency","both")) eff <- link_matrix(runif(nrow(edges),.4,.85))
  }
  feeding <- switch(z$law,
    bio = bioenergetic_response(efficiency=eff, maximum_consumption=.7, consumers_preferences=preferences),
    classic = classic_response(attack_rate=.7, handling_time=.3),
    linear = linear_response(consumption_rate=.12, efficiency=.65))
  web <- species(species_ids) + food_web(Matrix::Matrix(adjacency,sparse=TRUE))
  metab <- rep(.12,s)
  metab[prod] <- .02
  spec <- default_model(web, nutrient_intake("ref",growth_rate=0), feeding,
                        body_mass(1), metabolism(metab), mortality(.01))
  food <- build_model(spec)[["plan"]]
  stopifnot(identical(as.integer(food$producer),prod))
  b <- runif(s,.08,.18)
  b[prod] <- bp
  y <- unname(c(b,x,m))
  bank <- replicate(4, y*runif(length(y),.97,1.03))
  bank[,1L] <- y
  list(v=v, access=access, food=food, initial=y, bank=bank, links=sum(adjacency),
       uniques=nrow(unique(access)), occupancy=nrow(rowcol)/length(access))
}

# Independent expressions on labelled model coordinates. The existing R food-web
# evaluator contributes feeding, metabolism and mortality; its producer growth is zero.
reference <- function(d, y, live = rep(TRUE,length(d$food$labels))) {
  v <- d$v
  p <- nrow(v$half)
  s <- length(live)
  f <- length(v$loss)
  j <- length(v$class)
  h <- tail(v$owner,f)+1L
  biomass <- y[seq_len(s)]*live
  x <- y[s+seq_len(j)]
  m <- y[s+j+seq_len(f)]
  species_rate <- endr:::biomass_fluxes(c(biomass,1),d$food,live)$derivative[seq_len(s)]
  weighted <- d$access * c(rep(1,p),m)
  routes <- sweep(weighted,2L,x,"*")
  class_total <- t(rowsum(t(routes),v$class,reorder=TRUE))
  e <- rowsum(class_total,v$owner,reorder=TRUE)
  limiting <- function(input, half) {
    saturation <- input/(half+input)
    saturation[half==0] <- Inf
    apply(saturation,1L,min)
  }
  g <- limiting(e,v$half)
  gross <- v$growth * biomass[d$food$producer] * g
  scale <- v$content * gross/e
  scale[e==0] <- 0
  taken <- colSums(routes * scale[v$owner+1L,v$class+1L,drop=FALSE])
  q <- v$demand_rate*m
  pay <- numeric(f)
  if (f) {
    if (v$selective) {
      # Re-sum the other routes for small systems. This tests the subtraction shortcut.
      residual <- e[h,,drop=FALSE] - class_total[p+seq_len(f),,drop=FALSE]
      if (f <= 16L) for (a in seq_len(f)) {
        keep <- v$owner+1L == h[a]
        keep[p+a] <- FALSE
        residual[a,] <- colSums(class_total[keep,,drop=FALSE])
      }
      benefit <- g[h] - limiting(pmax(residual,0),v$half[h,,drop=FALSE])
      for (id in unique(h)) {
        a <- which(h==id & q>0)
        if (!length(a)) next
        best <- max(v$threshold[id],benefit[a])
        strength <- v$strength[id]
        q[a] <- if (strength == 1) q[a]*(benefit[a]==best) else
          q[a]*exp(-strength/(1-strength)*(best-benefit[a]))
      }
    }
    grouped <- rowsum(matrix(c(numeric(p),q),ncol=1L),v$owner,reorder=TRUE)[,1L]
    positive <- grouped[h]>0
    pay[positive] <- q[positive]*pmin(1,(v$cap*biomass[d$food$producer])[h[positive]]/grouped[h[positive]])
  }
  charges <- rowsum(matrix(c(numeric(p),pay),ncol=1L),v$owner,reorder=TRUE)[,1L]
  species_rate[d$food$producer] <- species_rate[d$food$producer]+gross-charges
  unname(c(species_rate,v$turnover*(v$supply-x)-taken,v$yield*pay-v$loss*m))
}

bounded <- function(value,expected,atol,rtol) {
  stopifnot(identical(dim(value),dim(expected)), length(value)==length(expected))
  err <- max(abs(value-expected)/(atol+rtol*abs(expected)))
  if (!is.finite(err) || err>1) stop("Numerical comparison failed at tolerance fraction ",err)
  err
}
solve_one <- function(d, ptr, method) {
  times <- seq(0,.6,length.out=7)
  args <- list(y=d$initial,times=times,method=method,rtol=1e-9,atol=1e-11)
  if (method=="lsodar") args$tcrit <- tail(times,1)
  if (is.null(ptr)) {
    args$func <- function(t,y,parms) list(reference(d,y))
    args$parms <- NULL
  } else {
    call("probe_bind",ptr)
    on.exit(call("probe_bind",NULL))
    args$func <- "probe_rhs"
    args$dllname <- "mycostudy"
    args$initfunc <- NULL
    args$parms <- numeric()
  }
  start <- clock()
  trajectory <- do.call(deSolve::ode,args)
  ms <- (clock()-start)*1e3
  calls <- if (is.null(ptr)) NA_integer_ else call("probe_calls")
  stopifnot(nrow(trajectory)==length(times), identical(as.numeric(trajectory[,1]),times),
            all(is.finite(trajectory)), attr(trajectory,"istate")[1] > 0L,
            is.null(ptr) || calls > 0)
  list(value=unname(as.matrix(trajectory)[,-1,drop=FALSE]),ms=ms,calls=calls)
}
store_table <- function(x,name) {
  file <- file.path(out,name)
  con <- if (endsWith(file,".gz")) gzfile(file,"wt") else file(file,"wt")
  on.exit(close(con))
  write.table(x,con,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
}

# Hand-calculated cases are independent of both the R and native implementations.
check_case <- function(name, access, stocks, fungal, demand_rate, cap, strength, threshold, expected,
                       content=0, conversion=1, loss=0, mortality=0) {
  d <- make_input(case("hand",1,length(fungal),1,length(stocks),1),17011L)
  d$access <- access
  coords <- which(access != 0,arr.ind=TRUE)
  v <- d$v
  v$row <- coords[,1]-1L
  v$col <- coords[,2]-1L
  v$value <- access[coords]
  v$half[,] <- 1
  v$content[,] <- content
  v$growth <- 1
  v$cap <- cap
  v$strength <- strength
  v$selective <- strength>0
  v$threshold <- threshold
  v$demand_rate <- demand_rate
  v$loss[] <- loss
  v$yield[] <- conversion
  v$turnover[] <- 0
  d$v <- v
  d$food$parameters$metabolism[] <- 0
  d$food$parameters$mortality[] <- mortality
  y <- c(1,stocks,fungal)
  err_r <- bounded(reference(d,y),expected,1e-12,1e-9)
  layouts <- c("routes","sparse","dense","profiles")
  err <- vapply(layouts,function(l) {
    ptr <- call("probe_make",d$food,v,l,"skip")
    bounded(call("probe_rate",ptr,y,TRUE),expected,1e-12,1e-9)
  },numeric(1))
  data.frame(case=name,layout=layouts,R_error=err_r,native_error=unname(err))
}
analytic <- rbind(
  check_case("two P stocks",diag(2),c(1,2),.5,2,.1,0,.01,c(31/60,-.2,-.2,-.05),
             content=.6,conversion=.5,loss=.2,mortality=.05),
  check_case("exact qualifying tie",matrix(c(1,1,1),3L),1,c(1,1),c(1,2),1,1,1/16,
             c(-.25,0,1/3,2/3)),
  check_case("threshold equality",matrix(c(1,2,0),3L),1,c(1,1),c(1,1),1,1,.25,
             c(-.25,0,1,0)),
  check_case("graded discount",matrix(c(1,2,0),3L),1,c(1,1),c(1,1),1,
             4*log(2)/(1+4*log(2)),1/8,c(-.25,0,2/3,1/3)),
  check_case("small residual decides funding",matrix(c(1,1e20),2L),1,1,1,1,1,.75,c(1,0,0))
)
store_table(analytic,"analytic.tsv")
timings <- list()
solves <- list()
accuracy <- list()
for (idx in seq_len(nrow(design))) for (seed in seeds) {
  z <- design[idx,]
  d <- make_input(z,seed)
  feed <- if (!z$consumers) c("skip","grouped") else if (z$law=="bio") c("grouped","sparse") else "sparse"
  choices <- expand.grid(layout=c("routes","sparse","dense","profiles"),feed=feed,stringsAsFactors=FALSE)
  if (feeding_sweep) choices <- subset(choices,layout=="sparse")
  # Compare the ordinary empty feeding loop with a zero-link fast path on one layout.
  if (!z$consumers) choices <- subset(choices,feed=="skip" | layout=="routes")
  variants <- lapply(seq_len(nrow(choices)),function(i) {
    call("probe_make",d$food,d$v,choices$layout[i],choices$feed[i])
  })
  masks <- rep(TRUE,length(d$food$labels))
  removed <- masks
  removed[c(1L,length(removed))] <- FALSE
  boundary <- d$initial
  boundary[length(masks)+1L] <- 0
  if (z$f) boundary[length(masks)+z$j+1L] <- 0
  refs <- list(reference(d,d$initial),reference(d,d$bank[,2L]),reference(d,boundary,removed))
  ratios <- sapply(variants,function(ptr) max(
    bounded(call("probe_rate",ptr,d$initial,masks),refs[[1]],1e-12,1e-9),
    bounded(call("probe_rate",ptr,d$bank[,2L],masks),refs[[2]],1e-12,1e-9),
    bounded(call("probe_rate",ptr,boundary,removed),refs[[3]],1e-12,1e-9)))
  meta <- data.frame(id=z$id,seed,p=z$p,f=z$f,k=z$k,j=z$j,consumers=z$consumers,law=z$law,
                     links=d$links,occupancy=d$occupancy,unique_profiles=d$uniques,strength=z$strength)
  accuracy[[length(accuracy)+1L]] <- cbind(meta[rep(1,nrow(choices)),],choices,rate_error=ratios,
                                             access_bytes=sapply(variants,function(ptr) call("probe_bytes",ptr)))
  # Calibrate native batches above timer resolution, then randomise within matched blocks.
  budget_us <- if (smoke) 1200 else 4500
  reps <- sapply(variants,function(ptr) {
    estimate <- call("probe_time",ptr,d$bank,30L,FALSE)
    ceiling(budget_us/max(.02,estimate))
  })
  set.seed(seed+idx)
  for (b in seq_len(blocks)) for (i in sample.int(nrow(choices))) {
    start <- clock()
    fresh <- call("probe_make",d$food,d$v,choices$layout[i],choices$feed[i])
    build_us <- 1e6*(clock()-start)
    rhs_us <- call("probe_time",variants[[i]],d$bank,as.integer(reps[i]),FALSE)
    feeding_us <- call("probe_time",variants[[i]],d$bank,as.integer(reps[i]),TRUE)
    timings[[length(timings)+1L]] <- cbind(meta,choices[i,],block=b,build_us,rhs_us,feeding_us)
  }
  if (nzchar(z$solve)) for (method in if (z$solve=="both") c("lsodar","radau") else z$solve) {
    # Use the independent R trajectory once. Time warmed direct deSolve calls separately.
    ref <- solve_one(d,NULL,method)
    for (i in seq_along(variants)) solve_one(d,variants[[i]],method)
    trials <- expand.grid(i=seq_along(variants),entry=c("first","reuse"),stringsAsFactors=FALSE)
    for (b in seq_len(if (smoke) 1L else 5L)) for (trial in sample.int(nrow(trials))) {
      i <- trials$i[trial]
      entry <- trials$entry[trial]
      start <- clock()
      ptr <- if (entry=="reuse") variants[[i]] else
        call("probe_make",d$food,d$v,choices$layout[i],choices$feed[i])
      sol <- solve_one(d,ptr,method)
      elapsed <- 1e3*(clock()-start)
      err <- bounded(sol$value,ref$value,1e-8,1e-6)
      solves[[length(solves)+1L]] <- cbind(meta,choices[i,],method,entry,block=b,ms=elapsed,deSolve_ms=sol$ms,
        calls=sol$calls,R_reference_ms=ref$ms,state_error=err)
    }
  }
  message(z$id," seed ",seed," passed")
}
store_table(do.call(rbind,timings),"rhs.tsv.gz")
store_table(do.call(rbind,solves),"solves.tsv.gz")
store_table(do.call(rbind,accuracy),"accuracy.tsv.gz")
store_table(design,"workloads.tsv")
packages <- c("endr","Rcpp","RcppEigen","Matrix","deSolve")
information <- c(R=R.version.string,platform=R.version$platform,
  kernel=unname(Sys.info()[["release"]]),setNames(vapply(packages,function(x) as.character(packageVersion(x)),""),packages),
  CXX=system2(file.path(R.home("bin"),"R"),c("CMD","config","CXX"),stdout=TRUE),
  flags=system2(file.path(R.home("bin"),"R"),c("CMD","config","CXXFLAGS"),stdout=TRUE),
  source=system2("git",c("rev-parse","HEAD"),stdout=TRUE),BLAS=unname(extSoftVersion()["BLAS"]))
store_table(data.frame(item=names(information),value=unname(information)),"environment.tsv")
