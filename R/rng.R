# Random number streams of future_lapply(future.seed=seed), without future.
#
# future.apply gives element i of count the L'Ecuyer-CMRG stream
# nextRNGSubStream(s_i), where s_1 is the state after
# RNGkind("L'Ecuyer-CMRG"); set.seed(seed) and s_(i+1) = nextRNGStream(s_i).
# Calls FUN(i) for each i with R's random number generator set to element
# i's stream, as in a future worker, and returns the results in a list.
# Afterwards the caller's generator is where future_lapply() left it: its
# kind and state restored, then advanced by two draws (future draws one
# random seed when it makes the streams and one when it runs them).
with_future_seed_streams <- function(count, seed, FUN) {
    genv <- globalenv()
    had.seed <- exists('.Random.seed', envir=genv, inherits=FALSE)
    if (had.seed)
        old.seed <- get('.Random.seed', envir=genv, inherits=FALSE)
    old.kind <- RNGkind()
    restore <- function() {
        RNGkind(old.kind[1], old.kind[2], old.kind[3])
        if (had.seed)
            assign('.Random.seed', old.seed, envir=genv)
        else if (exists('.Random.seed', envir=genv, inherits=FALSE))
            rm('.Random.seed', envir=genv)
    }
    ret <- local({
        on.exit(restore())
        RNGkind("L'Ecuyer-CMRG")
        set.seed(seed)
        s <- get('.Random.seed', envir=genv, inherits=FALSE)
        out <- vector('list', count)
        for (i in seq_len(count)) {
            assign('.Random.seed', parallel::nextRNGSubStream(s), envir=genv)
            out[[i]] <- FUN(i)
            s <- parallel::nextRNGStream(s)
        }
        out
    })
    invisible(sample.int(n=1L, size=1L))
    invisible(sample.int(n=1L, size=1L))
    ret
}
