Rscram3a.importance<-function(DF,mission_time = 8760) {
  if(!FaultTree::test.ftree(DF)) stop("first argument must be a fault tree")
  
  DFname<-paste(deparse(substitute(DF)))
  
	#importance_settings
		keys<-3
		vals<-1
		if(mission_time!=8760) {
		if(!mission_time>0) stop("mission_time must be greater than zero")
		}
		keys<-c(keys,8)
		vals<-c(vals,mission_time)
		#}
		#return(list(keys, vals))
		#}	
		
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
  res <- .Call("calc_test3a",
               packed$chars, packed$ints, packed$nums,
               as.integer(keys), as.numeric(vals),
               PACKAGE = "Rscram")
  res
}
	