test_calc<-function(DF)  {
  if(!FaultTree::test.ftree(DF)) stop("first argument must be a fault tree")
  
  DFname<-paste(deparse(substitute(DF)))
  if(!DFname=="SmallTree") stop("wrong test calc version for this model")
  
  cpp_args<-ftree2cpp(DF,DFname)
  ##cpp_args
  
  calc_args<-cutsets_settings("bdd")

outdf<-.Call( "calc_test", cpp_args[[1]], cpp_args[[2]], cpp_args[[3]], calc_args[[1]], calc_args[[2]], PACKAGE = "Rscram" )
outdf 


}
