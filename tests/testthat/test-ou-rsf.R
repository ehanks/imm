## a tiny OU population model: 2 winter components, 1 summer component,
##  2 x 2 migration timings, 3 times, 15 x 15 grid
make.tiny <- function(){
    set.seed(1)
    rast.template <- raster::raster(nrows = 15, ncols = 15,
                                    xmn = -500, xmx = 1000, ymn = -500, ymx = 1000)
    xy.w <- rbind(matrix(rnorm(60, 0, 30), 30, 2),
                  cbind(rnorm(30, 800, 30), rnorm(30, 0, 30)))
    gmm.winter <- mclust::densityMclust(xy.w, G = 2, plot = FALSE, verbose = FALSE)
    xy.s <- cbind(rnorm(30, 500, 30), rnorm(30, 800, 30))
    gmm.summer <- mclust::densityMclust(xy.s, G = 1, plot = FALSE, verbose = FALSE)
    args <- list(gmm.winter = gmm.winter, gmm.summer = gmm.summer, b1.vec = c(70, 100),
                 b2.vec = c(250, 280), theta.w = c(0.1, 0.15), sigma.w = c(60, 60),
                 t.vec = c(1, 90, 180), rast.template = rast.template, delta.w = 0.5)
    tens <- do.call(ou.eq24.tensor, args)
    list(rast.template = rast.template, gmm.winter = gmm.winter, gmm.summer = gmm.summer,
         tens = tens, args = args, xy = raster::coordinates(rast.template))
}

torch.ok <- function() requireNamespace("torch", quietly = TRUE) && torch::torch_is_installed()

test_that("cyclic.basis is periodic, sums to 1, and leaves constants unpenalized", {
    cb <- cyclic.basis(seq(4, 361, by = 7), n.basis = 8)
    expect_equal(dim(cb$B), c(52, 8))
    expect_equal(rowSums(cb$B), rep(1, 52))
    expect_equal(sum(cb$w), 1)
    expect_equal(drop(cb$S %*% rep(1, 8)), rep(0, 8), tolerance = 1e-8)
    expect_equal(cyclic.basis.predict(cb, 10), cyclic.basis.predict(cb, 10 + 365))
    a <- sin(2 * pi * (1:8) / 8)
    expect_gt(drop(t(a) %*% cb$S %*% a), 0)
})

test_that("eq. 24 marginal stays at the stationary distribution before spring migration", {
    Sw <- diag(c(3e5, 2e5)^2); th <- 0.15; sg <- 44000
    d <- ou.eq24.dist(c(1, 5, 10, 30, 60), b1 = 80, b2 = 300, theta = th, sigma = sg,
                      mu.w = c(0, 0), Sigma.w = Sw, mu.s = c(0, 1e6), Sigma.s = diag(2) * 4e10,
                      delta.w = 0.1)
    for(i in 1:5) expect_equal(d$cov[, , i], Sw + sg^2 / (2 * th) * diag(2))
    expect_equal(unname(d$mean), matrix(0, 5, 2))
})

test_that("eq. 24 known-start version averages back to the marginal", {
    set.seed(3)
    Sw <- matrix(c(4e10, 1e10, 1e10, 2e10), 2); Ss <- diag(2) * 3e10
    th <- 0.1; sg <- 40000; s <- sg^2 / (2 * th); tt <- c(20, 120, 330)
    marg <- ou.eq24.dist(tt, 80, 300, th, sg, c(0, 0), Sw, c(5e5, 1e6), Ss, delta.w = 0.3)
    x0 <- MASS::mvrnorm(4000, c(0, 0), Sw + s * diag(2))
    cond <- lapply(seq_len(nrow(x0)), function(i)
        ou.eq24.dist(tt, 80, 300, th, sg, c(0, 0), Sw, c(5e5, 1e6), Ss, delta.w = 0.3, x0 = x0[i, ]))
    for(it in seq_along(tt)){
        m <- t(sapply(cond, function(d) d$mean[it, ]))
        V <- cov(m) + Reduce(`+`, lapply(cond, function(d) d$cov[, , it])) / length(cond)
        expect_equal(colMeans(m), marg$mean[it, ], tolerance = 0.05 * sqrt(max(diag(marg$cov[, , it]))))
        expect_equal(V, marg$cov[, , it], tolerance = 0.08)
    }
})

test_that("classify.gmm gives exact posteriors far from every component", {
    xy <- rbind(cbind(rnorm(50, 0, 1), rnorm(50, 0, 1)), cbind(rnorm(50, 10, 1), rnorm(50, 10, 1)))
    gmm <- mclust::densityMclust(xy, G = 2, plot = FALSE, verbose = FALSE)
    cl <- classify.gmm(gmm, rbind(c(0, 0), c(1e4, 1e4)))
    expect_true(all(is.finite(cl$z)))
    expect_equal(rowSums(cl$z), c(1, 1))
    expect_equal(length(cl$classification), 2)
})

test_that("ou.row.index orders rows and subpopulations consistently", {
    ri <- ou.row.index(G.s = 2, n.b1 = 3, n.b2 = 2, G.w = 2)
    expect_equal(ri$row(ri$table$ks, ri$table$ib1, ri$table$ib2), ri$table$r)
    expect_equal(ri$n.rows, 12)
    expect_equal(ri$subpops$k, ri$subpops$kw + 2 * (ri$subpops$r - 1))
})

test_that("gmm.to.attractor subtracts the stationary variance and floors it", {
    g <- imm:::gmm.vvv(c(0.5, 0.5), cbind(c(0, 0), c(5, 5)), array(c(diag(c(4, 4)), diag(c(1, 1))), c(2, 2, 2)),
                 data = matrix(0, 2, 2))
    a <- imm:::gmm.to.attractor(g, theta = c(0.5, 0.5), sigma = c(1, 2), min.var = 0.01)
    expect_equal(a$parameters$variance$sigma[, , 1], diag(c(3, 3)))
    expect_equal(a$parameters$variance$sigma[, , 2], diag(c(0.01, 0.01)))
    expect_equal(a$floored, c(FALSE, TRUE))
    ## mclust uses the new covariances
    expect_equal(predict(a, newdata = rbind(c(0, 0)))[[1]],
                 0.5 * dmvnorm2(rbind(c(0, 0)), c(0, 0), diag(c(3, 3))) +
                 0.5 * dmvnorm2(rbind(c(0, 0)), c(5, 5), diag(c(0.01, 0.01))))
})

test_that("ou.pop.combine: rows sum to 1, and selection moves mass toward selected landcover", {
    tt <- make.tiny()
    A <- matrix(0.25, 4, 2)
    L <- cbind(x = tt$xy[, 1] / 500)
    pop0 <- ou.pop.combine(tt$tens, A, tt$gmm.winter)
    pop1 <- ou.pop.combine(tt$tens, A, tt$gmm.winter, L = L, beta = 1)
    expect_equal(rowSums(pop0), rep(1, 3))
    expect_equal(rowSums(pop1), rep(1, 3))
    expect_equal(ou.pop.combine(tt$tens, A, tt$gmm.winter, L = L, beta = 0), pop0)
    expect_true(all(pop1 %*% L[, 1] > pop0 %*% L[, 1]))
})

test_that("lc.to.grid averages fine cells within coarse cells", {
    fine <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40,
                        nlyrs = 2, crs = "EPSG:32615")
    set.seed(2)
    v <- runif(1600)
    terra::values(fine) <- cbind(v, 1 - v)
    names(fine) <- c("a", "b")
    coarse <- raster::raster(nrows = 4, ncols = 4, xmn = 0, xmx = 40, ymn = 0, ymx = 40,
                             crs = "EPSG:32615")
    g <- lc.to.grid(fine, coarse)
    expect_equal(colnames(g$L), c("a", "b"))
    expect_equal(rowSums(g$L), rep(1, 16))
    m <- matrix(v, 40, 40, byrow = TRUE)
    expect_equal(unname(g$L[1, "a"]), mean(m[1:10, 1:10]))
    expect_equal(g$cover, rep(1, 16))
    coarse2 <- raster::raster(nrows = 4, ncols = 8, xmn = 0, xmx = 80, ymn = 0, ymx = 40,
                              crs = "EPSG:32615")
    g2 <- lc.to.grid(fine, coarse2)
    expect_equal(sum(stats::complete.cases(g2$L)), 16)
})

test_that("the low-rank availability reproduces the full tensor", {
    skip_if_not(torch.ok())
    tt <- make.tiny()
    proj <- do.call(ou.eq24.lowrank, c(tt$args, list(tol = 1e-6, device = torch::torch_device("cpu"))))
    expect_true(all(proj$errors < 1e-6))
    A <- matrix(c(0.1, 0.2, 0.3, 0.4, 0.4, 0.3, 0.2, 0.1), 4, 2)
    L <- cbind(x = tt$xy[, 1] / 500)
    for(beta in c(0, 0.8)){
        p.full <- ou.pop.combine(tt$tens, A, tt$gmm.winter, L = L, beta = beta)
        p.low <- ou.pop.combine(proj, A, tt$gmm.winter, L = L, beta = beta)
        expect_equal(p.low, p.full, tolerance = 1e-4)
    }
})

test_that("OU.RSF.joint.mle recovers selection from simulated eBird data", {
    skip_if_not(torch.ok())
    tt <- make.tiny()
    cpu <- torch::torch_device("cpu")
    proj <- do.call(ou.eq24.lowrank, c(tt$args, list(tol = 1e-6, device = cpu)))
    n.cell <- nrow(tt$xy)
    A <- matrix(c(0.1, 0.2, 0.3, 0.4, 0.4, 0.3, 0.2, 0.1), 4, 2)
    L.raw <- tt$xy[, 1] / 500
    L.std <- cbind(x = L.raw / sd(L.raw))
    beta.true <- 0.7
    truth <- ou.pop.combine(proj, A, tt$gmm.winter, L = L.std, beta = beta.true)

    ## hand-built prep (what OU.RSF.joint.inf.prep returns), no telemetry
    cb <- cyclic.basis(proj$t.vec, n.basis = 4)
    prep <- list(obs = truth, obs.ok = matrix(TRUE, 3, n.cell), bird.kw = integer(0), bird.ks = integer(0),
                 bird.ib1 = integer(0), bird.ib2 = integer(0), bird.r = integer(0),
                 z.w = matrix(0, 0, 2), z.s = matrix(0, 0, 1), pro.w = tt$gmm.winter$parameters$pro,
                 n.rows = 4, G.w = 2, G.s = 1, n.b1 = 2, n.b2 = 2, idx.valid = proj$idx.in,
                 L = L.std, L.sd = sd(L.raw), L.names = "x", B = cb$B, S = cb$S, w = cb$w, basis = cb)

    fit0 <- OU.RSF.joint.mle(prep, proj, fit.rsf = FALSE, device = cpu)
    expect_true(fit0$converged)
    expect_equal(fit0$pop.fit, ou.pop.combine(proj, fit0$A.hat, tt$gmm.winter), tolerance = 1e-4)
    expect_equal(unname(fit0$beta.hat), matrix(0, 3, 1))

    fit <- OU.RSF.joint.mle(prep, proj, lambda.s = 100, init.fit = fit0, se.fit = TRUE, device = cpu)
    expect_equal(rowSums(fit$pop.fit), rep(1, 3), tolerance = 1e-4)
    expect_equal(unname(fit$beta.hat[, 1]), rep(beta.true, 3), tolerance = 0.1)
    expect_lt(fit$rss, fit0$rss)
    expect_equal(fit$tau2.hat, fit$rss / (3 * n.cell))
    expect_equal(fit$pop.fit, ou.pop.combine(proj, fit$A.hat, tt$gmm.winter, L = L.std, beta = fit$beta.hat),
                 tolerance = 1e-4)
    expect_true(all(is.finite(fit$se.beta)) && all(fit$se.beta >= 0))
    expect_equal(dim(fit$se.A), dim(fit$A.hat))
})
