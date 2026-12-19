# ab/oldgrad.R TILES.tsv OUT.tsv: the pipeline's gradient method (scripts/abmodel_gradient_scatter.R): optim
# L-BFGS-B with numerical derivatives, natural-scale b and d, parscale c(1, 1000, 1, 10000), 10 random starts.
suppressMessages(library(scan2))
a <- commandArgs(TRUE)
h <- data.table::fread(a[1])
ctx <- abmodel_approx_ctx(x=h$pos, y=h$hap1, d=h$hap1 + h$hap2, hsnp.chunksize=100)
res <- parallel::mclapply(1:10, function(i) {
    lower <- c(a=-7, b=10^2, c=-7, d=10^2); upper <- c(a=2, b=10^6, c=2, d=10^6)
    set.seed(i)
    s <- runif(n=4, min=c(-7,2,-7,2), max=c(2,6,2,6)); s[2] <- 10^s[2]; s[4] <- 10^s[4]
    if (s[2] > s[4]) s[c(2,4)] <- s[c(4,2)]
    n <- 0
    t <- system.time(o <- optim(par=s, fn=function(ps) { n <<- n + 1; abmodel_approx_logp(ps[1], ps[2], ps[3], ps[4], ctx=ctx) },
        method='L-BFGS-B', lower=lower, upper=upper, control=list(fnscale=-1, parscale=c(1, 1000, 1, 10000))))
    p <- o$par; if (p[2] > p[4]) p <- p[c(3,4,1,2)]
    data.frame(start=i, a=p[1], b=p[2], c=p[3], d=p[4], logp=o$value, evals=n, conv=o$convergence, secs=t[['elapsed']])
}, mc.cores=10)
r <- do.call(rbind, res); data.table::fwrite(r, a[2], sep='\t'); print(r, row.names=FALSE)
