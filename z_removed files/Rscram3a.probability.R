




Rscram3a.probability <- function(DF,
                          method = c("bdd"),
						  approx = NULL,
                          mission_time = 8760) {
						  
	DFname<-paste(deparse(substitute(DF)))
	packed<-ftree2cpp(DF, DFname)
					  
						  
  method <- match.arg(method)
  alg_code <- switch(method, bdd = 0, zbdd = 1, mocus = 2) # verify enum order in settings.h
  

	keys<-2L
	vals<-1L
	if(mission_time!=8760) {
	if(!mission_time>0) stop("mission_time must be greater than zero")
	keys<-c(keys,8L)
	vals<-vals <- c(vals, as.numeric(mission_time))
	}

 packed <- ftree2cpp(DF, deparse(substitute(DF)))
  res <- .Call("calc_test3a",
               packed$chars, packed$ints, packed$nums,
               as.integer(keys), as.numeric(vals),
               PACKAGE = "Rscram")
  res
}
