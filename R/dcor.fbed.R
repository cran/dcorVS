dcor.fbed <- function(y, x, alpha = 0.05, K = 0, B = 299, backward = TRUE) {

  runtime <- proc.time()
  dm <- dim(x)
  n <- dm[1]  ;  p <- dm[2]

  r <- as.vector( dcov::mdcor(y, x, type = "U") )
  ini.stat <- n * r + 1

  ini.pvalue <- pchisq( ini.stat, 1, lower.tail = FALSE)
  pval <- ini.pvalue
  stat <- rep(-Inf, p)
  vars <- which(pval < alpha)
  if ( length(vars) > 0 ) {
    sela <- which.min(pval)
  } else  sela <- vars
  vars <- setdiff(vars, sela)

  while ( length(vars) > 0 ) {
    for ( vim in vars ) {
      mod <- pdcor::cdcov.test( y, x[, vim], x[, sela], R = B)
      stat[vim] <- mod[1]
      pval[vim] <- mod[2]
    }
    ide <- which(pval[vars] < alpha)
    vars <- vars[ide]
    poia <- which( pval[vars] == min(pval[res]) )
    if ( length(poia) > 1 ) {
      sel <- which.max(stat[vars])
    } else  sel <- which.min(pval[vars])
    sela <- c(sela, vars[sel] )
    vars <- setdiff(vars, vars[sel])
  } ## end  while ( length(vars) > 0 ) {
  pvalue <- pval[sela]

  if ( K > 0 ) {
    for ( j in 1: K ) {
      pval <- numeric(p)
      vars <- setdiff(1:p, sela)

      while ( length(vars) > 0 ) {
        stat <- pval <- numeric(p)
        for ( vim in vars ) {
          mod <- dcov::pdcor( y, x[, vim], x[, sela], R = B)
          stat[vim] <- mod[1]
          pval[vim] <- mod[2]
        }
        ide <- which(pval < alpha)
        vars <- vars[ide]
        if ( length(ide) > 0 ) {
          poia <- which( pval == min(pval) )
          if ( length(poia) > 1 ) {
            sel <- which.max(stat)
          } else  sel <- which.min(pval)
          sela <- c(sela, sel)
          pvalue <- c(pvalue, pval[sel])
          vars <- setdiff(vars, vars[sel])
        }
      } ##  end  while ( length(vars) > 0 ) {
    } ##  end  for (j in 1:K) {
  } ##  end  if ( K > 0 ) {

  runtime <- proc.time() - runtime

  len <- sum(sela > 0)
  if (len > 0) {
    res <- cbind(sela, pvalue)
  } else  res <- matrix(c(0, 0), ncol = 2)
  colnames(res) <- c("Vars", "p-value")

  if ( backward ) {
    b <- dcorVS::dcor.bs(y, x[, sela])
    res <- cbind(res, b$res[, 2])
    runtime <- runtime + b$runtime
    colnames(res)[3] <- "BS p-value"
  }

  list(runtime = runtime, res = res)
}


