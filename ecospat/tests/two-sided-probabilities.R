library(ecospat)

# Every reallocation has the same grid, so every draw ties the observation.
z <- ecospat.grid.clim.dyn(1:20, 1:20, rep(5, 8), R = 40)
set.seed(100)
fit <- ecospat.niche.equivalency.test(
  z, z, rep = 4,
  overlap.alternative = "different", expansion.alternative = "different",
  stability.alternative = "different", unfilling.alternative = "different"
)
p <- unlist(fit[c("p.D", "p.I", "p.expansion", "p.stability", "p.unfilling")])
stopifnot(length(p) == 5, all(p == 1))

# With no draws in the lower tail, keep the two-sided plus-one correction.
other <- ecospat.grid.clim.dyn(1:20, 1:20, rep(15, 8), R = 40)
set.seed(100)
fit <- ecospat.niche.equivalency.test(z, other, rep = 4, overlap.alternative = "different")
stopifnot(all(fit$sim$D > fit$obs$D), fit$p.D == 2 / 5)
