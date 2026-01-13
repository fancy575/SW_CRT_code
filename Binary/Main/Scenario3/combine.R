combine_series_RData <- function(rootname, nseries, out_file, keep = 1000) {
  # rootname:    e.g. "ATE_aug_s1"  (we will look for "ATE_aug_s1(1).RData", etc)
  # nseries:     how many files in the series, e.g. 3  => (1),(2),(3)
  # out_file:    e.g. "ATE_aug_s1.RData"
  # keep:        how many list-elements to keep (default 1000)
  
  combined <- list()
  first_obj <- NULL
  
  for (i in seq_len(nseries)) {
    fname <- sprintf("%s(%d).RData", rootname, i)
    if (!file.exists(fname)) {
      stop("File not found: ", fname)
    }
    e <- new.env()
    load(fname, envir = e)
    objs <- ls(envir = e)
    if (length(objs) != 1) {
      stop("Expected exactly one object in ", fname, ", got: ", paste(objs, collapse=", "))
    }
    this_name <- objs[[1]]
    this_list <- e[[this_name]]
    if (!is.list(this_list)) {
      stop("Object in ", fname, " is not a list")
    }
    if (is.null(first_obj)) {
      first_obj <- this_name
    }
    combined <- c(combined, this_list)
  }
  
  combined <- combined[ ! sapply(combined, is.null) ]
  
  
  # truncate
  if (length(combined) > keep) {
    combined <- combined[seq_len(keep)]
  }
  
  # assign back under the original name
  assign(first_obj, combined)
  save(list = first_obj, file = out_file)
  message("Saved ", length(combined), " elements in '", first_obj,
          "' to ", out_file)
}

# example call:
combine_series_RData("aug_sm_s3", 22, "aug_sm_s3.RData")
combine_series_RData("ancova_sm_s3", 2, "ancova_sm_s3.RData")
