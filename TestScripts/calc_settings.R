# calc_settings.R
#
# Nine years ago I established how to provide settings for calculations of interest.
# I am not sure now how I figured this information out. Possibly from example MEF XML files.
# Possibly by reading source files (doubtful). This file summarizes all I knew at the time.
# cutsets, probability, and importance.

cutsets_settings<-function(method="mocus") {
keys<-0
vals<-switch(method,
	bdd=0,
	zbdd=1,
	mocus=2)
return(test.settings(keys,vals))
}


probability_settings<-function(mission_time=8760) {
keys<-2
vals<-1
if(mission_time!=8760) {
if(!mission_time>0) stop("mission_time must be greater than zero")
keys<-c(keys,8)
vals<-c(vals,mission_time)
}
return(test.settings(keys, vals))
}


importance_settings<-function(mission_time=8760) {
keys<-3
vals<-1
if(mission_time!=8760) {
if(!mission_time>0) stop("mission_time must be greater than zero")
keys<-c(keys,8)
vals<-c(vals,mission_time)
}
return(test.settings(keys, vals))
}



uncertainty_settings<-function(mission_time=8760, ntrials=1000, nbin=20) {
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

return(test.settings(keys, vals))
}