


Rscram.uncertainty<-function(DF, mission_time=8760, ntrials=1000, nbin=20, seed=12345, show=c(FALSE, FALSE))  {

  DFname<-paste(deparse(substitute(DF)))
  
	#uncertainty_settings
	keys<-4
	vals<-1

	if(mission_time!=8760) {
	if(!mission_time>0) stop("mission_time must be greater than zero")
	keys<-c(keys,8)
	vals<-c(vals,mission_time)
	}

	if(ntrials!=1000) {
	if(!ntrials>0) stop("number of trials must be greater than zero")
	## could warn if trials less than say 100 or so . . . 
	keys<-c(keys,10)
	vals<-c(vals,ceiling(ntrials))
	}

	if(nbin!=20) {
	if(!nbin>0) stop("number of bins must be greater than zero")
	## could warn if nbins less than say 10 or so . . . 
	## remember this R function sets both num_bins and num_quantiles the same
	keys<-c(keys,11,12)
	vals<-c(vals,ceiling(nbin),ceiling(nbin))
	}
	
	# need an appropriate test
	#if(!is.integer(seed)|| !is.null(seed) ) stop("invalid seed")
	keys<-c(keys,9)
	vals<-c(vals,seed)
	
		## test for PBF value in all basic component events (except Dynamic) - fail if not all >0
	## House events are Type= 9 Undefined events are Type=6	
	event_probs<-DF$PBF[which(DF$Type<6)]
	if(any(event_probs<=0)) {
	## this warning should never be seen
		warning("incomplete basic-event probability data in model")
	## NOTE:
	## ftree construction mandates probability value in addProbability
	## ftree construction always includes probability calculated into PBF for basic events	
	## Dynamic components  will have probability generated within SCRAM
	## based on CFR, CRT, P1, P2, and mission_time values provided.	
	}
	if(length(event_probs)<2) {
		stop("insufficient events for importance analysis")
	}
	
  packed <- ftree2cpp(DF, deparse(substitute(DF)))
  res <- .Call("calc_test5a",
               packed$chars, packed$ints, packed$nums,
               as.integer(keys), as.numeric(vals),
               PACKAGE = "Rscram")
  res$uncertainty
}
	