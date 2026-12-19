dcor.bs <- function(y, x, alpha = 0.05, B = 299) {

  runtime <- proc.time()
  dm <- dim(x)
  n <- dm[1]  ;  p <- dm[2]
  poies <- 1:p
  pval <- stat <- rep(0, p)

  for ( vim in 1:p ) {
    mod <- pdcor::cdcov.test( y, x[, vim], x[, -vim], R = B)
    stat[vim] <- mod[1]
    pval[vim] <- mod[2]
  }

  pvalue <- pval

  poia <- which( pval == max(pval) )
  if ( length(poia) > 1 ) {
    sel <- which.min(stat)
  } else  sel <- which.max(pval)
  ide <- pval[sel] > alpha

  if ( ide ) {

    sela <- sel
    pval <- rep(-Inf, p)

    while ( ide  &  length( poies[-sela] ) > 1 ) {
      for ( vim in poies[-sela] ) {
        mod <- pdcor::cdcov.test( y, x[, vim], x[, -c(vim, sela)], R = B )
        stat[vim] <- mod[1]
        pval[vim] <- mod[2]
      }
      poia <- which( pval == max(pval) )
      if ( length(poia) > 1 ) {
        sel <- which.min(stat)
      } else  sel <- which.max(pval)
      ide <- pval[sel] > alpha
      if (ide) {
        sela <- c(sela, sel)
        pval[sela] <-  -Inf
      }
    } ##  end  while ( ide  &  length( poies[-sela] ) > 1 ) {

    if ( ide  &  length( poies[-sela] ) == 1 ) {
      vim <- poies[-sela]
      stat <- dcov::dcor( y, x[, vim], type = "U" )
      pval[vim] <- pchisq(n * stat + 1, 1, lower.tail = FALSE)
      ide <- pval[vim] > alpha
      if (ide) {
        sela <- c(sela, vim)
        pval[vim] <-  -Inf
      }
    } ##  end  if ( ide  &  length( poies[-sela] ) == 1 ) {

    if ( length(sela) > 0 )  pvalue[sela] <- pval[sela]

  } ##  end  if ( ide ) {

  runtime <- proc.time() - runtime

  len <- which( is.infinite(pvalue) )
  if ( length(len) > 0 )  pvalue[len] <- 0
  res <- cbind(1:p, pvalue)
  colnames(res) <- c("Vars", "p-value")

  list(runtime = runtime, res = res)
}










