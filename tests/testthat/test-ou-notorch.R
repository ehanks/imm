## The torch-free OU backend.  The mathematical claim it rests on is that
##  without an RSF the fitted surface is linear in the subpopulation weights,
##  so the eBird sum of squares is a quadratic form whose coefficients do not
##  depend on the parameters.  Most of what is worth testing is that identity.

make.ou.tiny <- function(G.w = 2, G.s = 1, n.b = 2, W = 4) {
    set.seed(4)
    rast.template <- raster::raster(nrows = 12, ncols = 12, xmn = -500, xmx = 1500,
                                    ymn = -500, ymx = 1500, crs = "EPSG:32615")
    xy.w <- rbind(matrix(stats::rnorm(60, 0, 40), 30, 2),
                  cbind(stats::rnorm(30, 1000, 40), stats::rnorm(30, 0, 40)))
    gw <- mclust::densityMclust(xy.w, G = G.w, plot = FALSE, verbose = FALSE)
    xy.s <- cbind(stats::rnorm(30, 500, 40), stats::rnorm(30, 1000, 40))
    gs <- mclust::densityMclust(xy.s, G = G.s, plot = FALSE, verbose = FALSE)
    pop <- list(gmm.winter = gw, gmm.summer = gs,
                theta.by.wcluster = rep(0.1, G.w),
                sigma.by.wcluster = rep(60, G.w), delta.w = 0.2)
    proj <- OU.project.base(OU.pop.fit = pop, b1.vec = seq(70, 100, length.out = n.b),
                            b2.vec = seq(250, 280, length.out = n.b),
                            t.vec = seq(1, 330, length.out = W),
                            rast.template = rast.template)
    C <- raster::ncell(rast.template)
    n.rows <- G.s * n.b * n.b
    N <- 8
    set.seed(5)
    obs <- matrix(stats::runif(W * C), W, C); obs <- obs / rowSums(obs)
    prep <- list(obs = obs, obs.ok = matrix(TRUE, W, C),
                 idx.valid = seq_len(C), n.rows = n.rows,
                 G.w = G.w, G.s = G.s, n.b1 = n.b, n.b2 = n.b,
                 pro.w = gw$parameters$pro,
                 z.w = matrix(1/G.w, N, G.w), z.s = matrix(1/G.s, N, G.s),
                 bird.kw = rep(seq_len(G.w), length.out = N),
                 bird.ks = rep(seq_len(G.s), length.out = N),
                 bird.ib1 = rep(seq_len(n.b), length.out = N),
                 bird.ib2 = rep(seq_len(n.b), length.out = N),
                 L = matrix(0, C, 0))
    list(proj = proj, prep = prep, pop = pop, C = C, W = W, n.rows = n.rows)
}

test_that("OU.project.base carries what the rest of the package reads", {
    f <- make.ou.tiny()
    p <- f$proj
    expect_null(p$U)
    expect_identical(p$backend, "base")
    expect_equal(p$K, p$G.w * p$G.s * p$n.b1 * p$n.b2)
    for (fld in c("rast.template", "idx.in", "b1.vec", "b2.vec", "t.vec", "delta.w",
                  "G.w", "G.s", "n.b1", "n.b2"))
        expect_false(is.null(p[[fld]]), info = fld)
})

test_that("the quadratic form reproduces the residual sum of squares exactly", {
    f <- make.ou.tiny()
    qf <- imm:::ou.quadform(f$proj, f$prep)
    expect_equal(dim(qf$M), c(qf$K, qf$K, f$W))
    expect_equal(dim(qf$b), c(qf$K, f$W))

    ## a weight vector on the subpopulations, and the surface it implies
    set.seed(6); w <- runif(qf$K); w <- w / sum(w)
    xy <- raster::coordinates(f$proj$rast.template)
    sp <- ou.row.index(f$proj$G.s, f$proj$n.b1, f$proj$n.b2, G.w = f$proj$G.w)$subpops
    direct <- 0
    for (t in seq_len(f$W)) {
        Z <- imm:::ou.avail.week(f$proj, f$proj$t.vec[t], xy, sp)
        direct <- direct + sum((f$prep$obs[t, ] - drop(crossprod(Z, w)))^2)
    }
    viaqf <- sum(qf$ss) - 2 * sum(w * rowSums(qf$b)) +
             drop(crossprod(w, apply(qf$M, c(1, 2), sum) %*% w))
    expect_equal(viaqf, direct)
})

test_that("each subpopulation's weekly distribution is a distribution", {
    f <- make.ou.tiny()
    xy <- raster::coordinates(f$proj$rast.template)
    sp <- ou.row.index(f$proj$G.s, f$proj$n.b1, f$proj$n.b2, G.w = f$proj$G.w)$subpops
    Z <- imm:::ou.avail.week(f$proj, 100, xy, sp)
    expect_equal(dim(Z), c(f$proj$K, f$C))
    expect_equal(rowSums(Z), rep(1, f$proj$K))
    expect_true(all(Z >= 0))
})

test_that("the softmax parameterisation gives columns that sum to one", {
    A <- imm:::ou.softmax(c(0.3, -1.2, 0.8, 2, -0.5, 0.1), n.rows = 4, G.w = 2)
    expect_equal(dim(A), c(4L, 2L))
    expect_equal(colSums(A), c(1, 1))
    expect_true(all(A > 0))
    ## the baseline row is the last one: all-zero logits give a uniform column
    expect_equal(imm:::ou.softmax(rep(0, 6), 4, 2)[, 1], rep(0.25, 4))
})

test_that("the base fit converges and respects the simplex constraint", {
    f <- make.ou.tiny()
    fit <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3)
    expect_true(fit$converged)
    expect_equal(dim(fit$A.hat), c(f$n.rows, f$proj$G.w))
    expect_equal(colSums(fit$A.hat), rep(1, f$proj$G.w))
    expect_true(all(fit$A.hat >= 0))
    expect_true(is.finite(fit$rss) && fit$rss > 0)
    expect_equal(dim(fit$beta.hat), c(f$W, 0L))      # no selection coefficients
    expect_identical(fit$backend, "base")
})

test_that("the fit improves on its own starting point", {
    f <- make.ou.tiny()
    fit <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3)
    start <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3,
                               maxit = 0, qf = fit$qf)
    obj <- function(z) 1e-3 * z$ll.ebird + z$ll.telem
    expect_gt(obj(fit), obj(start))
})

test_that("reusing the quadratic form gives the identical fit", {
    f <- make.ou.tiny()
    a <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3)
    b <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3, qf = a$qf)
    expect_equal(a$A.hat, b$A.hat)
    expect_equal(a$rss, b$rss)
})

test_that("week weights and holdout weeks change the fit, and conflict", {
    f <- make.ou.tiny()
    a <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3)
    w <- c(2, 0, 1, 1) * f$W / 4
    b <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3,
                           week.weights = w, qf = a$qf)
    expect_false(isTRUE(all.equal(a$A.hat, b$A.hat)))
    ## a week dropped by weight 0 is the same as holding it out
    h <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3,
                           holdout.weeks = 2, qf = a$qf)
    w2 <- c(1, 0, 1, 1)
    b2 <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3,
                            week.weights = w2, qf = a$qf)
    expect_equal(h$A.hat, b2$A.hat)
    expect_error(OU.joint.mle.base(f$prep, f$proj, f$pop, week.weights = w,
                                   holdout.weeks = 2, qf = a$qf), "not both")
    expect_error(OU.joint.mle.base(f$prep, f$proj, f$pop,
                                   week.weights = c(1, -1, 1, 1), qf = a$qf),
                 "non-negative")
})

test_that("OU.pop.surface returns weekly distributions on the model grid", {
    f <- make.ou.tiny()
    fit <- OU.joint.mle.base(f$prep, f$proj, f$pop, ebird.df = 1e-3)
    pop <- OU.pop.surface(fit, f$proj, f$prep, weeks = c(1, 3))
    expect_equal(dim(pop), c(2L, f$C))
    expect_equal(rowSums(pop), c(1, 1))
    expect_true(all(pop >= 0))
})

test_that("the base fitter refuses an OU-RSF prep", {
    f <- make.ou.tiny()
    bad <- f$prep; bad$L <- matrix(0, f$C, 3)
    expect_error(OU.joint.mle.base(bad, f$proj, f$pop), "OU model only")
})

test_that("OU.joint.mle picks the backend from OU.proj", {
    f <- make.ou.tiny()
    fit <- OU.joint.mle(f$prep, f$proj, f$pop, ebird.df = 1e-3)
    expect_identical(fit$backend, "base")
    expect_error(OU.joint.mle(f$prep, f$proj, f$pop, use.torch = TRUE),
                 "needs the low-rank availability")
})
