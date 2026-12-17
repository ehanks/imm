test_that("interp.track linear interpolation matches hand-computed values", {
    r <- interp.track(t = c(1, 2, 4, 5), x = c(10, 20, 40, 50), y = c(1, 2, 4, 5),
                       t.out = c(1, 2, 3, 4, 5))
    expect_equal(r$x, c(10, 20, 30, 40, 50))
    expect_equal(r$y, c(1, 2, 3, 4, 5))
})

test_that("interp.track does not extrapolate outside range(t)", {
    r <- interp.track(t = c(1, 2, 3), x = c(1, 2, 3), y = c(1, 2, 3), t.out = c(0, 1, 2, 3, 4))
    expect_true(is.na(r$x[1]))
    expect_true(is.na(r$x[5]))
})

test_that("interp.track NoInterp returns exact fixes when t.out matches t", {
    r <- interp.track(t = c(0, 1, 2, 3), x = c(0, 10, 20, 30), y = c(0, 10, 20, 30),
                       t.out = c(0, 1, 2, 3), method = "NoInterp")
    expect_equal(r$x, c(0, 10, 20, 30))
})

test_that("interp.track NoInterp returns NA when no fix is close enough", {
    r <- interp.track(t = c(0, 100), x = c(0, 100), y = c(0, 100),
                       t.out = c(0, 50, 100), method = "NoInterp")
    expect_equal(r$x, c(0, NA, 100))
})

test_that("link.groups merges chains of linked items", {
    link <- matrix(c(TRUE, TRUE, FALSE,
                      TRUE, TRUE, FALSE,
                      FALSE, FALSE, TRUE), 3, 3)
    expect_equal(as.numeric(link.groups(link)), c(1, 1, 3))
})

test_that("link.groups leaves fully unlinked items in their own group", {
    link <- diag(TRUE, 3)
    expect_equal(as.numeric(link.groups(link)), c(1, 2, 3))
})

test_that("eval.2d.basis returns a tensor-product basis of the right shape", {
    basis.x <- fda::create.bspline.basis(c(0, 10), nbasis = 4)
    basis.y <- fda::create.bspline.basis(c(0, 10), nbasis = 4)
    xy <- cbind(x = c(0, 5, 10), y = c(0, 5, 10))
    Psi <- eval.2d.basis(xy, basis.x, basis.y)
    expect_equal(dim(Psi), c(3, 16))
    expect_equal(colnames(Psi)[1], "x1y1")
})

test_that("stop.mig.split splits a track into stop/migration segments", {
    ani <- list(ID = "bird1", yr = 2022,
                xyt.utm = data.frame(x = 1:10, y = 1:10, jday = 1:10,
                                      clust.grp = c(1, 1, 1, NA, NA, NA, 2, 2, 2, 2)))
    out <- stop.mig.split(ani)
    expect_true(all(out$stop.utm$clust.grp %in% c(1, 2)))
    expect_true(all(out$stop.utm$segment.id %% 2 == 1))
    expect_true(all(out$mig.utm$segment.id %% 2 == 0))
    expect_equal(nrow(out$summary.mig.stop), length(unique(c(out$stop.utm$segment.id, out$mig.utm$segment.id))))
})
