survival_fixture <- function(n = 180, seed = 241) {
  set.seed(seed)
  dat <- expand.grid(time = 1:3, id = seq_len(n))
  dat$V <- rep(rnorm(n), each = 3)
  dat$group <- factor(rep(rep(c("a", "b", "c"), length.out = n), each = 3))
  contrasts(dat$group) <- contr.sum(3)
  dat$A <- rbinom(nrow(dat), 1, 0.5)
  dat$event <- rbinom(nrow(dat), 1, plogis(-2 + 0.2 * dat$time - 0.5 * dat$A + 0.4 * dat$V))
  dat$weights <- runif(nrow(dat), 0.5, 1.5)
  keep <- unlist(lapply(split(seq_len(nrow(dat)), factor(dat$id, levels = seq_len(n))), function(rows) {
    c(TRUE, head(cumsum(dat$event[rows]), -1) == 0)
  }), use.names = FALSE)
  dat[keep, ]
}
