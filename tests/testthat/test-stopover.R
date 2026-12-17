test_that("stop.time.weights gives midpoint weights", {
    expect_equal(stop.time.weights(1:5), rep(1, 5))
    expect_equal(stop.time.weights(c(0, 1, 3, 4)), c(1, 1.5, 1.5, 1))
    expect_equal(stop.time.weights(5), 0)
    expect_error(stop.time.weights(c(1, NA, 3)), "NA")
    expect_warning(w <- stop.time.weights(c(1, 3, 2.9, 4)), "negative")
    expect_equal(w, c(2, 1, 0.55, 1.1))
})

test_that("relabel.short.visits on a regular grid matches the old consecutive-locations rule", {
    ## old rule: visits with fewer than min.consec.locs locations are relabeled
    old.rule <- function(clust.adj, min.consec.locs) {
        repeat {
            runs <- rle(ifelse(is.na(clust.adj), -1, clust.adj))
            idx.short <- which(runs$values != -1 & runs$lengths < min.consec.locs)
            if (length(idx.short) == 0) break
            n.runs <- length(runs$lengths)
            run.end <- cumsum(runs$lengths)
            run.start <- run.end - runs$lengths + 1
            clust.new <- clust.adj
            for (r in idx.short) {
                before <- ifelse(r > 1, runs$values[r - 1], -1)
                after <- ifelse(r < n.runs, runs$values[r + 1], -1)
                clust.new[run.start[r]:run.end[r]] <-
                    if (before != -1 && before == after) before else NA
            }
            clust.adj <- clust.new
        }
        clust.adj
    }
    set.seed(1)
    for (dt in c(1, 1/24, 0.1)) {
        for (k in 1:4) {
            lab <- sample(c(1:4, NA), 300, replace = TRUE, prob = c(4, 4, 1, 1, 1))
            lab <- rep(lab, sample(1:4, 300, replace = TRUE))
            w <- stop.time.weights(seq(0, by = dt, length.out = length(lab)))
            expect_equal(as.numeric(relabel.short.visits(lab, w, k * dt)),
                         as.numeric(old.rule(lab, k)))
        }
    }
})

test_that("relabel.short.visits uses the time of each visit", {
    ## times: the visit to cluster 2 has 1 location next to a 2-day gap
    t <- c(1, 2, 3, 4, 6, 7, 8, 9)
    lab <- c(1, 1, 1, 1, 2, 3, 3, 3)
    w <- stop.time.weights(t)
    ## the visit to 2 lasts (6-4)/2 + (7-6)/2 = 1.5 days; the visit to 3 lasts 3
    expect_equal(relabel.short.visits(lab, w, 1.5), lab)
    expect_equal(relabel.short.visits(lab, w, 2),
                 c(1, 1, 1, 1, NA, 3, 3, 3))
    ## a short visit between two visits to the same cluster joins them
    lab2 <- c(1, 1, 1, 1, 2, 1, 1, 1)
    expect_equal(relabel.short.visits(lab2, w, 2), rep(1, 8))
    ## everything short -> all NA
    expect_equal(relabel.short.visits(lab, w, 100), rep(NA_real_, 8))
})

test_that("stopover.cluster uses min.stop.time and tname", {
    set.seed(2)
    x <- c(rnorm(15, 0, 50), seq(0, 5000, length.out = 5), rnorm(15, 5000, 50),
           seq(5000, 0, length.out = 5), rnorm(15, 0, 50))
    ani <- list(ID = "bird1", yr = 2019,
                xyt.utm = data.frame(x = x, y = 0, jday = seq_along(x),
                                     hours = 24 * seq_along(x)))
    a1 <- stopover.cluster(ani, min.clust.sep = 500, min.stop.time = 3)
    a2 <- stopover.cluster(ani, min.clust.sep = 500, min.stop.time = 72, tname = "hours")
    expect_equal(a1$xyt.utm$clust.adj, a2$xyt.utm$clust.adj)
    expect_equal(a1$xyt.utm$clust.grp, a2$xyt.utm$clust.grp)
    expect_error(stopover.cluster(ani, tname = "nope"), "nope")
})
