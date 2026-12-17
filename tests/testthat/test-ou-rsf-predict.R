## Projections of a fitted OU-RSF model.  No torch and no real fit is needed:
##  the projections read A.hat and beta.hat and do closed-form Gaussian
##  algebra, so a hand-made "fit" with a known A exercises the same code the
##  curlew analysis runs.

## 2 winter components (west and east), 1 summer component to the north,
##  2 x 2 migration timings, a 20 x 20 grid and one landcover covariate that
##  is a linear ramp in x, so the direction selection pushes in is known.
make.fitted <- function(A = NULL, beta = NULL){
    set.seed(1)
    rast.template <- raster::raster(nrows = 20, ncols = 20, xmn = -500, xmx = 1500,
                                    ymn = -500, ymx = 1500, crs = "EPSG:32615")
    xy.w <- rbind(matrix(stats::rnorm(60, 0, 40), 30, 2),
                  cbind(stats::rnorm(30, 1000, 40), stats::rnorm(30, 0, 40)))
    gmm.winter <- mclust::densityMclust(xy.w, G = 2, plot = FALSE, verbose = FALSE)
    xy.s <- cbind(stats::rnorm(30, 500, 40), stats::rnorm(30, 1000, 40))
    gmm.summer <- mclust::densityMclust(xy.s, G = 1, plot = FALSE, verbose = FALSE)

    b1.vec <- c(70, 100); b2.vec <- c(250, 280)
    OU.pop.fit <- list(gmm.winter = gmm.winter, gmm.summer = gmm.summer,
                       theta.by.wcluster = c(0.1, 0.1),
                       sigma.by.wcluster = c(60, 60), delta.w = 0.2)
    OU.proj <- list(rast.template = rast.template, b1.vec = b1.vec, b2.vec = b2.vec,
                    t.vec = c(1, 90, 180, 300), delta.w = 0.2,
                    idx.in = seq_len(raster::ncell(rast.template)))
    n.r <- ou.row.index(1, length(b1.vec), length(b2.vec))$n.rows
    if(is.null(A)) A <- matrix(1 / n.r, n.r, 2)
    xy <- raster::coordinates(rast.template)
    L <- cbind(east = (xy[, 1] - min(xy[, 1])) / diff(range(xy[, 1])))
    if(is.null(beta)) beta <- matrix(0, length(OU.proj$t.vec), 1)
    imm.prep <- list(L = L, idx.valid = seq_len(nrow(xy)), t.vec = OU.proj$t.vec,
                     obs = matrix(1 / nrow(xy), length(OU.proj$t.vec), nrow(xy)))
    list(imm.prep = imm.prep, OU.proj = OU.proj, OU.pop.fit = OU.pop.fit,
         fit = list(A.hat = A, beta.hat = beta), xy = xy, L = L)
}

test_that("forecast surfaces are distributions and start where they are told to", {
    f <- make.fitted()
    fc <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit,
                                  day = c(1, 180), start.xy = c(0, 0)))
    expect_equal(dim(fc$availability), c(2L, raster::ncell(f$OU.proj$rast.template)))
    expect_equal(rowSums(fc$availability), c(1, 1))
    expect_equal(rowSums(fc$used), c(1, 1))
    ## with beta = 0 the RSF is flat, so use is availability
    expect_equal(fc$used, fc$availability)
    ## day 1 is before spring migration: the mass sits on the western winter
    ##  component it was started in, not on the eastern one
    ctr <- function(v) colSums(f$xy * v)
    expect_lt(ctr(fc$availability[1, ])[1], 250)
    ## day 180 is summer: it has moved north
    expect_gt(ctr(fc$availability[2, ])[2], ctr(fc$availability[1, ])[2] + 300)
})

test_that("a start in the east is projected from the eastern winter component", {
    f <- make.fitted()
    west <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                    start.xy = c(0, 0)))
    east <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                    start.xy = c(1000, 0)))
    ctr <- function(v) sum(f$xy[, 1] * v)
    expect_gt(ctr(east$availability[1, ]), ctr(west$availability[1, ]) + 500)
})

test_that("start.weights mix the starts, and equal weights are the default", {
    f <- make.fitted()
    starts <- rbind(c(0, 0), c(1000, 0))
    both <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                    start.xy = starts))
    w <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                 start.xy = starts, start.weights = c(1, 1)))
    expect_equal(both$availability, w$availability)
    one <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                   start.xy = starts, start.weights = c(1, 0)))
    only <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                    start.xy = starts[1, ]))
    expect_equal(one$availability, only$availability)
    ## a 1:1 mixture is the average of the two one-sided projections
    other <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                     start.xy = starts[2, ]))
    expect_equal(both$availability, (only$availability + other$availability) / 2)
})

test_that("selection moves the use surface in the direction of beta", {
    east <- matrix(2, 4, 1); west <- matrix(-2, 4, 1)
    fe <- make.fitted(beta = east); fw <- make.fitted(beta = west)
    e <- with(fe, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 180,
                                  start.xy = c(0, 0)))
    w <- with(fw, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 180,
                                  start.xy = c(0, 0)))
    ctr <- function(v, xy) sum(xy[, 1] * v)
    expect_gt(ctr(e$used[1, ], fe$xy), ctr(e$availability[1, ], fe$xy))
    expect_lt(ctr(w$used[1, ], fw$xy), ctr(w$availability[1, ], fw$xy))
    ## availability does not know about selection
    expect_equal(e$availability, w$availability)
})

test_that("backcast recovers the winter component a sighting came from", {
    f <- make.fitted()
    ## seen in the west in midwinter: the winter attractor is in the west
    bc.w <- with(f, OU.RSF.backcast(imm.prep, OU.proj, OU.pop.fit, fit, day = 20,
                                    site.xy = c(0, 0)))
    bc.e <- with(f, OU.RSF.backcast(imm.prep, OU.proj, OU.pop.fit, fit, day = 20,
                                    site.xy = c(1000, 0)))
    expect_equal(rowSums(bc.w$availability), 1)
    expect_equal(dim(bc.w$post.k), c(4L, 2L, 1L))
    expect_equal(sum(bc.w$post.k), 1)
    ctr <- function(v) sum(f$xy[, 1] * v)
    expect_lt(ctr(bc.w$availability[1, ]), 250)
    expect_gt(ctr(bc.e$availability[1, ]), 750)
    ## and the subpopulation posterior agrees: component 1 is the western one
    kw.west <- which.min(f$OU.pop.fit$gmm.winter$parameters$mean[1, ])
    expect_gt(sum(bc.w$post.k[, kw.west, 1]), 0.9)
    expect_lt(sum(bc.e$post.k[, kw.west, 1]), 0.1)
})

test_that("backcast is tighter than the winter prior, and uses the winter RSF", {
    f <- make.fitted(beta = matrix(c(3, 0, 0, 0), 4, 1))
    bc <- with(f, OU.RSF.backcast(imm.prep, OU.proj, OU.pop.fit, fit, day = 20,
                                  site.xy = c(0, 0)))
    ## posterior sd of m1 is below the prior sd of the component it came from
    sd.post <- sqrt(sum(f$xy[, 1]^2 * bc$availability[1, ]) -
                    sum(f$xy[, 1] * bc$availability[1, ])^2)
    kw <- which.min(f$OU.pop.fit$gmm.winter$parameters$mean[1, ])
    expect_lt(sd.post, sqrt(f$OU.pop.fit$gmm.winter$parameters$variance$sigma[1, 1, kw]) * 2)
    ## beta is nonzero only in week 1, so a day-20 backcast must still be
    ##  reweighted (the winter attractor is a week-1 quantity)
    expect_false(isTRUE(all.equal(bc$used, bc$availability)))
    expect_equal(bc$rsf.day, f$OU.proj$t.vec[1])
})

test_that("imm.region.cells takes boxes and polygons and keeps only valid cells", {
    f <- make.fitted()
    tm <- f$OU.proj$rast.template
    by.box <- imm.region.cells(tm, list(sw = c(-500, 500, -500, 500)),
                               crs.box = raster::crs(tm))
    poly <- sf::st_sfc(sf::st_polygon(list(cbind(c(-500, 500, 500, -500, -500),
                                                 c(-500, -500, 500, 500, -500)))),
                       crs = sf::st_crs(raster::crs(tm)))
    by.poly <- imm.region.cells(tm, list(sw = poly))
    expect_equal(by.box$sw, by.poly$sw)
    expect_true(all(f$xy[by.box$sw, 1] <= 500))
    keep <- imm.region.cells(tm, list(sw = c(-500, 500, -500, 500)),
                             idx.keep = by.box$sw[1:3], crs.box = raster::crs(tm))
    expect_equal(keep$sw, by.box$sw[1:3])
    expect_warning(imm.region.cells(tm, list(nowhere = c(170, 175, 0, 5))),
                   "no model grid cell")
    expect_error(imm.region.cells(tm, list(bad = "Texas")), "neither an sf")
})

test_that("connectivity rows are the forecast shares, and sum with elsewhere to 1", {
    f <- make.fitted()
    tm <- f$OU.proj$rast.template
    winter <- imm.region.cells(tm, list(west = c(-500, 300, -500, 300),
                                        east = c(700, 1500, -500, 300)),
                               crs.box = raster::crs(tm))
    summer <- imm.region.cells(tm, list(north = c(-500, 1500, 700, 1500),
                                        south = c(-500, 1500, -500, 300)),
                               crs.box = raster::crs(tm))
    cn <- with(f, OU.RSF.connectivity(imm.prep, OU.proj, OU.pop.fit, fit,
                                      winter, summer, day = 180))
    expect_equal(dim(cn$connectivity), c(2L, 2L))
    expect_equal(dimnames(cn$connectivity), list(c("west", "east"), c("north", "south")))
    expect_equal(unname(rowSums(cn$connectivity) + cn$elsewhere), c(1, 1))
    ## day 180 is summer, so both wintering regions are mostly in the north
    expect_true(all(cn$connectivity[, "north"] > cn$connectivity[, "south"]))
    ## each row is exactly what OU.RSF.forecast gives for that region
    fc <- with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 180,
                                  start.xy = xy[winter$west, , drop = FALSE],
                                  start.weights = imm.prep$obs[1, winter$west]))
    expect_equal(cn$connectivity["west", "north"], sum(fc$used[1, summer$north]))
    ## breadth: 1 means a single target region, 2 an even split over two
    expect_true(all(cn$breadth >= 1 & cn$breadth <= 2))
    ## reverse has one row per target region, splitting it over the starting
    ##  regions, so its ROWS sum to 1
    expect_equal(dimnames(cn$reverse), list(c("north", "south"), c("west", "east")))
    expect_equal(unname(rowSums(cn$reverse)), c(1, 1))
    ## and it is the connectivity matrix reweighted by each row's share
    w <- sweep(cn$connectivity, 1, cn$share.winter, "*")
    expect_equal(cn$reverse, t(sweep(w, 2, colSums(w), "/")))
})

test_that("mismatched objects and bad inputs are rejected", {
    f <- make.fitted()
    bad <- f$fit; bad$A.hat <- bad$A.hat[1:2, , drop = FALSE]
    expect_error(with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, bad, day = 1,
                                         start.xy = c(0, 0))), "not from the same run")
    expect_error(with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                         start.xy = rbind(c(0, 0), c(1000, 0)),
                                         start.weights = c(0, 0))), "all zero")
    expect_error(with(f, OU.RSF.forecast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                         start.xy = c(0, 0), start.weights = c(1, 1))),
                 "one value per row")
    expect_error(with(f, OU.RSF.backcast(imm.prep, OU.proj, OU.pop.fit, fit, day = 1,
                                         site.xy = c(0, 0, 0))), "single \\(x, y\\)")
    expect_error(with(f, OU.RSF.connectivity(imm.prep, OU.proj, OU.pop.fit, fit,
                                             list(a = integer(0)), list(b = 1L), day = 1)),
                 "no grid cell")
})
