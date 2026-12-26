library(ecospat)

axis <- c(1:80, 20:45, 26:44, 60:70)
z1 <- ecospat.grid.clim.dyn(axis, axis, c(8:20, 31, 32, 34), R = 40)
z2 <- ecospat.grid.clim.dyn(axis, axis, c(15:25, 47, 51, 52), R = 40)

# Changing the mask should affect simulated dynamics, not the overlap draws.
for (test in list(ecospat.niche.equivalency.test, ecospat.niche.similarity.test)) {
  set.seed(251)
  full <- test(z1, z2, rep = 10, intersection = 0)
  set.seed(251)
  trimmed <- test(z1, z2, rep = 10, intersection = 0.5)
  stopifnot(identical(full$sim[c("D", "I")], trimmed$sim[c("D", "I")]),
            !isTRUE(all.equal(full$sim$unfilling, trimmed$sim$unfilling)))
}
