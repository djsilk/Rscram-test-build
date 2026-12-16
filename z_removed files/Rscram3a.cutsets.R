Rscram3a.cutsets <- function(DF,
                          method = c("bdd", "zbdd", "mocus"),
                          limit_order = 0L,
                          cut_off = 0.0,
                          mission_time = NULL) {
						  
	DFname<-paste(deparse(substitute(DF)))
	packed<-ftree2cpp(DF, DFname)
					  
						  
  method <- match.arg(method)
  alg_code <- switch(method, bdd = 0, zbdd = 1, mocus = 2) # verify enum order in settings.h

  keys <- c(0L)
  vals <- c(alg_code)

  if (!is.null(mission_time)) {
    keys <- c(keys, 8L)
    vals <- c(vals, as.numeric(mission_time))
  }
  if (limit_order > 0L) {
    keys <- c(keys, 13L)
    vals <- c(vals, as.numeric(limit_order))
  }
  if (cut_off > 0.0) {
    keys <- c(keys, 15L)
    vals <- c(vals, as.numeric(cut_off))
  }

  packed <- ftree2cpp(DF, deparse(substitute(DF)))
  res <- .Call("calc_test3a",
               packed$chars, packed$ints, packed$nums,
               as.integer(keys), as.numeric(vals),
               PACKAGE = "Rscram")
  res
}
