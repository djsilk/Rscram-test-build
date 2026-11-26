mission_time=8760
SmallTree<-ftree.make(type="or", label="SmallTree MEF Example")
SmallTree<-addLogic(SmallTree, at="top", type="and", tag="g1", label="Gate 1")


#SmallTree<-addExposed(SmallTree, at="g1", dist="exponential", mttf=1/2.0e-5, tag="e1", label="Element 1")
 #addExposed<-function (DF, at, mttf, dist="exponential", param=NULL, display_under=NULL, 
#		tag="", exposure=NULL, label="", name="",name2="", description="")  {

DF=SmallTree
at= "g1"
mttf=1/2.0e-5 
dist="exponential"
param=NULL
display_under=NULL
tag="e1"
exposure=NULL
label="Element 1"
name=""
name2="" 
description=""

	if(!test.ftree(DF)) stop("first argument must be a fault tree")		

	at <- tagconnect(DF, at)

	if(label!="")  {
		if(any(DF$Name!="") || any(DF$Name2!="")) {
			stop("Cannot use label once name convention has been established.")
		}
	}
	if(any(DF$Label!="")) {
		if(name!="" || name2!="") {
			stop("Cannot use name convention once label has been established.")
		}
	}

  	tp <-5
	
#info<-test_and_set_parent_condition_and_display<-function(DF, at,  display_under)	
	
# test_and_set_parent_condition_and_display<-function(DF, at,  display_under)  {


		parent<-which(DF$ID== at)
	if(length(parent)==0) {stop("connection reference not valid")}
	thisID<-max(DF$ID)+1
	if(DF$Type[parent]<10) {stop("non-gate connection requested")}

	if(!DF$MOE[parent]==0) {
		stop("connection cannot be made to duplicate nor source of duplication")
	}
	
	if(DF$Type[parent]==15) {
		if(length(which(DF$CParent==at))>0)  {
		stop("connection slot not available")
		}
	}

	if(DF$Type[parent]==11 && length(which(DF$Parent==at))>2) {
		warning("More than 3 connections to AND gate.")
	}

	
	
	condition=0
	if(DF$Type[parent]>11 && DF$Type[parent]<15 )  {
		if(length(which(DF$CParent==at))>1)  {
		stop("connection slot not available")
		}
		if( length(which(DF$CParent==at))==0)  {
			if(DF$Cond_Code[parent]<10)  {
				condition=1
			}
		}else{
##  length(which(DF$CParent==at))==1
			if(DF$Cond_Code[parent]>9)  {
				condition=1
			}
		}
	}

	gp<-at
	if(length(display_under)!=0)  {
		if(DF$Type[parent]!=10) {stop("Component stacking only permitted under OR gate")}
		if (is.character(display_under) & length(display_under) == 1) {
			# display_under argument is a string
				siblingDF<-DF[which(DF$CParent==DF$ID[parent]),]
				display_under<-siblingDF$ID[which(siblingDF$Tag==display_under)]
			}
		if(!is.numeric(display_under)) {
		stop("display under request not found")
		}

		if(DF$CParent[which(DF$ID==display_under)]!=at) {stop("Must stack at component under same parent")}
		if(length(which(DF$GParent==display_under))>0 )  {
			stop("display under connection not available")
		}else{
			gp<-display_under
		}
	}
	
	

	info_vec<-c(thisID, parent, gp, condition)
	
	
	info<-info_vec
	
	thisID<-info[1]
	parent<-info[2]
	gp<-info[3]
	condition<-info[4]
	
	
	
	
	
