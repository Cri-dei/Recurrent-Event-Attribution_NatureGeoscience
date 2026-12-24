# Synthetic data used by the tests: 70 years of smoothed GMST, a hot index (tx) and a water balance (pe)

make_synthetic <- function(nyears = 70, seed = 1) {
  set.seed(seed)
  year <- 1953:(1953 + nyears - 1)
  gmst <- seq(-0.2, 1.1, length.out = nyears) + rnorm(nyears, 0, 0.05)
  # hot index increases and water balance decreases with GMST, with some correlation between them
  z <- rnorm(nyears)
  tx <- extRemes::revd(nyears, loc = 10 + 4 * gmst, scale = 2, shape = -0.1)
  pe <- 50 - 20 * gmst + 15 * (0.5 * z + sqrt(0.75) * rnorm(nyears))
  data.frame(year = year, gmst = gmst, tx = tx, pe = pe)
}
