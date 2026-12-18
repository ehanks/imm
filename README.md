# imm

Integrated movement models for animal telemetry and citizen-science data.

`imm` fits models that combine individual GPS telemetry with population-level
relative abundance surfaces (eBird Status and Trends) to estimate and project
population space use. The headline model is **OU-RSF**: a time-varying
Ornstein-Uhlenbeck movement process per bird-year, a Gaussian-mixture
subpopulation structure over wintering and breeding attractors, and a
time-varying resource selection function fitted jointly against both data
sources by penalised maximum likelihood.

Because every component is Gaussian with closed-form conditionals, a fitted
model answers forward- and backward-in-time questions without refitting: where
birds wintering in a given region go over the year, where a bird seen at a
site on a given day is likely to have wintered, and how wintering and breeding
regions are connected.

## Status

**Under active development and not on CRAN.** The API changes between
versions and the version number is the only thing that tracks it. If you are
using it for something that has to keep working, install a specific commit and
record which one.

## Installing

### 1. System libraries

`imm` depends on **sf**, **terra** and **raster**, which need GDAL, GEOS and
PROJ. On Windows and macOS these come with the CRAN binaries and you need do
nothing. On Linux they are compiled, so install the system packages first --
on Debian/Ubuntu:

```sh
sudo apt install libgdal-dev libgeos-dev libproj-dev libudunits2-dev
```

### 2. torch (only for the OU-RSF model)

Fitting a resource selection function needs automatic differentiation, which
runs on [torch](https://torch.mlverse.org). It is in `Suggests`, so it is
**not** installed with `imm`, and `OU.RSF.joint.mle()` stops with an error if
it is missing:

```r
install.packages("torch")
torch::install_torch()      # downloads LibTorch, roughly 2 GB, once
```

A GPU is optional. Everything runs on CPU; pass
`device = torch::torch_device("cuda")` if you have one, and use
`OU.RSF.mem.check()` to see whether a given model fits in GPU memory before
you try.

**The OU model needs none of this.** Without a selection function the fitted
surface is linear in the subpopulation weights, so the eBird term collapses
to a small per-week quadratic form and the fit is plain base-R optimisation.
Build the availability with `OU.project.base()` instead of
`imm.project.movement()` and `OU.joint.mle()` takes the torch-free path by
itself. On the curlew data the two backends agree to float32 rounding, and
the base one is about twelve times faster to fit and some hundreds of times
faster to refit, which makes a 200-replicate bootstrap routine.

### 3. imm

```r
# install.packages("remotes")
remotes::install_github("ehanks/imm")
```

or, pinned to a specific commit, which is what to do if you want a run to stay
reproducible:

```r
remotes::install_github("ehanks/imm@<commit-sha>")
```

## The pipeline

Six calls, in order. `imm.combine()` through `imm.joint.inf.prep()` are
preparation and are run once; only the last is fitted repeatedly.

```r
library(imm)

cc   <- imm.combine(ani.list, ebird.ll, utm.rast.res = 50000, boundary = land)
cc   <- imm.fit.move(cc, move.model = "OU-RSF")      # an OU process per bird-year
cc   <- imm.fit.pop(cc,  move.model = "OU-RSF")      # subpopulations
proj <- imm.project.movement(cc, move.model = "OU-RSF", b1.vec = , b2.vec = ,
                             t.vec = , rast.template = )   # availability
prep <- imm.joint.inf.prep(cc, proj, move.model = "OU-RSF",
                           landcover = , ref.layer = "shrubs")
fit  <- OU.RSF.joint.mle(prep, proj, cc$OU.pop.fit, lambda.s = , lambda.r = )
```

`OU.RSF.cv()` cross-validates the penalties; `OU.RSF.cl.weight()` helps choose
the composite-likelihood weight on the abundance term.

For the OU model without selection, swap the last three calls and drop torch
entirely:

```r
proj <- OU.project.base(cc, b1.vec = , b2.vec = , t.vec = , rast.template = )
prep <- imm.joint.inf.prep(cc, proj, move.model = "OU", OU.pop.fit = cc$OU.pop.fit)
fit  <- OU.joint.mle(prep, proj, cc$OU.pop.fit, ebird.df = 1e-3)
pop  <- OU.pop.surface(fit, proj, prep)      # the fitted surface, on request
```

## Projecting a fitted model

```r
OU.RSF.forecast(prep, proj, pop.fit, fit, day = , start.xy = )  # where they go
OU.RSF.backcast(prep, proj, pop.fit, fit, day = , site.xy = )   # where they wintered
OU.RSF.connectivity(prep, proj, pop.fit, fit, winter.cells, summer.cells, day = )
imm.region.cells(rast.template, regions)   # sf polygons or lon/lat boxes -> cells
```

Nothing is refitted; these read the estimates already in hand and return both
an *availability* surface (movement alone) and a *use* surface (reweighted by
the fitted RSF).

Also here: `stopover.cluster()` and `stop.mig.split()` for identifying
migratory stopovers in tracks, and a `"nimm"` movement model as a
spline-based alternative to OU.

## Vignettes

The vignettes are **not in this repository.** They run real analyses over
telemetry and abundance data that is far too large to ship, so they are
knitted ahead of time and distributed separately. A fresh clone therefore
builds a package with no vignettes.

There are six, and between them they walk the whole pipeline end to end on
real data:

| vignette | what it covers |
|---|---|
| `curlew-OU-RSF` | the full OU-RSF pipeline and all three projections, on long-billed curlews |
| `curlew-OU` | the same data and the same projections with the OU model alone, and no torch |
| `OU-RSF-mallard` | the same model on mallards |
| `OU-fullyear` | the OU movement model without selection |
| `nimm-example` | the spline-based `"nimm"` model |
| `mallard-stopover` | stopover identification |
| `imm-data-prep` | getting telemetry and eBird onto one grid |

Ask me for the pre-knitted HTML. To rebuild them yourself you need the
analysis data as well as the sources, then:

```sh
Rscript vignettes/precompile.R              # all of them
Rscript vignettes/precompile.R curlew-OU-RSF  # just one
```

## Tests

```r
testthat::test_local(".")
```

## License

MIT. See `LICENSE`.
