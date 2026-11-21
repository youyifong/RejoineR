#' Sample from a \code{jointdata} x
#' 
#' @description Generic function used to sampling a subset of data from an x of
#'   class \code{jointdata}, with a specific size of number of subjects.
#' 
#' @param x an object of class \code{jointdata}.
#' @param size number of subjects to include in the sampled subset.
#' @param replace should sampling be with replacement? Default is \code{replace
#'   = TRUE}.
#' @param strata an optional vector giving the stratum of each subject, in the
#'   order of \code{x$subject}. When supplied, subjects are sampled within
#'   strata: each stratum contributes as many subjects as it contains, so the
#'   sample has the same stratum sizes as \code{x}. \code{size} is then ignored
#'   and \code{replace} must be \code{TRUE}.
#'
#' @author Ines Sousa
#' @seealso \code{\link{sample}}, \code{\link{jointdata}}, 
#'   \code{\link{UniqueVariables}}.
#' @keywords data
#'   
#' @return An object of class \code{jointdata}, with data only on the subjects
#'   sampled. It carries an attribute \code{"sampled.index"}: the positions of
#'   the sampled subjects in \code{x$subject}, one per subject in the returned
#'   object and in the same order as its rows. Use it to subset any
#'   per-subject vector, such as sampling weights, to match the sample.
#' @export
#' 
#' @examples
#' data(heart.valve)
#' heart.surv <- UniqueVariables(heart.valve, 
#'                               var.col = c("fuyrs", "status"), 
#'                               id.col = "num")
#' heart.valve.jd <- jointdata(survival = heart.surv, 
#'                             id.col = "num", 
#'                             time.col = "time")
#' sample.jointdata(heart.valve.jd, size = 10)
#'
#' ## Sampling within strata, and carrying weights along with the sample
#'
#' # One stratum and one weight per subject, in the order of
#' # heart.valve.jd$survival (weights of 1 and 3 just for illustration)
#' stratum <- ifelse(heart.valve.jd$survival$status == 1, "case", "control")
#' wt <- ifelse(stratum == "case", 1, 3)
#'
#' # A bootstrap sample with the same number of cases and controls as the data
#' boot <- sample.jointdata(heart.valve.jd, replace = TRUE, strata = stratum)
#'
#' # The "sampled.index" attribute says which original subject each sampled
#' # subject is; use it to subset per-subject vectors to match the sample
#' idx <- attr(boot, "sampled.index")
#' table(stratum)
#' table(stratum[idx])
#' wt.boot <- wt[idx]
sample.jointdata <- function(x, size, replace = FALSE, strata = NULL) {

  if (!inherits(x, "jointdata")) {
    stop("Data must be of class 'jointdata'\n")
  }

  origid <- x$subject
  if (is.null(strata)) {
    id <- sample(x$subject, size = size, replace = replace)
  } else {
    if (length(strata) != length(origid)) {
      stop("'strata' must have one element per subject\n")
    }
    if (anyNA(strata)) {
      stop("'strata' must not contain missing values\n")
    }
    if (!replace) {
      stop("Sampling within strata requires replace = TRUE\n")
    }
    # draw within each stratum, keeping every stratum at its own size
    # (index with sample.int: sample() on a single id would sample from 1:id)
    id <- unlist(lapply(split(origid, strata), function(s) {
      s[sample.int(length(s), length(s), replace = TRUE)]
    }), use.names = FALSE)
  }
  re <- x
  
  if (replace) { # with replacement
    re$subject <- re$subject[match(id, re$subject)]
    # positions of the sampled subjects in the original subject order
    mid <- match(id, origid)
    if (is.data.frame(re$longitudinal)) {
      nn <- diff(match(unique(x$longitudinal[, 1]), x$longitudinal[, 1]))
      nn[length(nn) + 1] <- length(x$longitudinal[, 1]) - sum(nn)
      geti <- match(id, re$longitudinal[[re$subj.col]])
      getirep <- rep(geti, nn[mid])
      ninc <- sequence(nn[mid]) - 1
      lid <- getirep + ninc
      re$longitudinal <- re$longitudinal[lid, ]
      re$longitudinal[[re$subj.col]] <- rep(1:length(id), nn[mid])
      row.names(re$longitudinal) <- 1:(dim(re$longitudinal)[1])
    }
    if (is.data.frame(re$survival)) {
      re$survival <- re$survival[mid, ]
      re$survival[[re$subj.col]] <- 1:length(id)
      row.names(re$survival) <- 1:(dim(re$survival)[1])
    }
    if (is.data.frame(re$baseline)) {
      re$baseline <- re$baseline[mid, ]
      re$baseline[[re$subj.col]] <- 1:length(id)
      row.names(re$baseline) <- 1:(dim(re$baseline)[1])
    }
  } else { # without replacement
    mid <- which(origid %in% id)
    re$subject <- re$subject[re$subject %in% id]
    if (is.data.frame(re$longitudinal)) {
      re$longitudinal <- re$longitudinal[re$longitudinal[[re$subj.col]] %in% id, ]
      row.names(re$longitudinal) <- 1:(dim(re$longitudinal)[1])
    }
    if (is.data.frame(re$survival)) {
      re$survival <- re$survival[re$survival[[re$subj.col]] %in% id, ]
      row.names(re$survival) <- 1:(dim(re$survival)[1])
    }
    if (is.data.frame(re$baseline)) {
      re$baseline <- re$baseline[re$baseline[[re$subj.col]] %in% id, ]
      row.names(re$baseline) <- 1:(dim(re$baseline)[1])
    }
  }
  
  class(re) <- c("jointdata", "list")
  # lets per-subject quantities (e.g. sampling weights) follow the sample
  attr(re, "sampled.index") <- mid
  return(re)
  
}
