test_calc3a<-function(DF)  {
  if(!FaultTree::test.ftree(DF)) stop("first argument must be a fault tree")
  
  DFname<-paste(deparse(substitute(DF)))
  
  cpp_args<-ftree2cpp(DF,DFname)
  ##cpp_args
  
  calc_args<-cutsets_settings("bdd")

outdf<-.Call( "calc_test3a", cpp_args[[1]], cpp_args[[2]], cpp_args[[3]], calc_args[[1]], calc_args[[2]], PACKAGE = "Rscram" )
outdf 


}
