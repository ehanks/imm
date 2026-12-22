## Time-varying Ornstein-Uhlenbeck (OU) individual and population movement
##  model (Shull et al., In Review, eqs 5-9, 17, 22, 24), as the "OU"
##  move.model option for imm.fit.move/imm.fit.pop/imm.project.movement/
##  imm.joint.inf.prep/imm.joint.mle.


## gamma weights on m1, m2 (eqs 7-9 of Shull-InReview.pdf). Uses that the
##  OU model's "state" (0 = before spring migration b1, attracted to m1; 1
##  = summer, attracted to m2; 2 = after fall migration b2, attracted to
##  m3) is non-decreasing in time, so of the 6 cases in eqs 8-9, exactly
##  one applies to each (t, t+delta) pair, determined by (state(t),
##  state(t+delta)).
ou.gamma12=function(t,delta,theta,b1,b2){
    tpd=t+delta
    state.t  =(t  >=b1)+(t  >=b2)
    state.tpd=(tpd>=b1)+(tpd>=b2)
    g1=g2=numeric(length(t))
    ##  delta is either one value per step or, for the uniformly spaced data
    ##  ou.profile() works on, a single value for all of them. In the latter
    ##  case it must not be subset by the logical index.
    one.d=length(delta)==1L

    i=state.t==0 & state.tpd==0   ## entirely before spring migration
    g1[i]=1-exp(-theta*(if(one.d) delta else delta[i]))

    i=state.t==0 & state.tpd==1   ## spans spring migration only
    g1[i]=(1-exp(-theta*(b1-t[i])))*exp(-theta*(tpd[i]-b1))
    g2[i]=1-exp(-theta*(tpd[i]-b1))

    i=state.t==0 & state.tpd==2   ## spans both migrations
    g1[i]=(1-exp(-theta*(b1-t[i])))*exp(-theta*(tpd[i]-b1))
    g2[i]=(1-exp(-theta*(b2-b1)))*exp(-theta*(tpd[i]-b2))

    i=state.t==1 & state.tpd==1   ## entirely summer
    g2[i]=1-exp(-theta*(if(one.d) delta else delta[i]))

    i=state.t==1 & state.tpd==2   ## spans fall migration only
    g2[i]=(1-exp(-theta*(b2-t[i])))*exp(-theta*(tpd[i]-b2))

    ## state.t==2 & state.tpd==2 (entirely 2nd winter): g1=g2=0 already

    cbind(g1=g1,g2=g2)
}



#' Profile likelihood of the individual OU movement model, for fixed (theta,b1,b2)
#'
#' For FIXED `theta`, `b1`, `b2`, eq. 6 of Shull-InReview.pdf is a linear
#' Gaussian (heteroscedastic weighted least squares) problem in `m1`, `m2`,
#' `m3` and `sigma`, with an exact closed-form solution. Solving for them
#' this way - rather than treating all 7 parameters as free parameters for
#' a general optimizer - avoids jointly optimizing O(1) rate parameters
#' together with spatial coordinates on a much larger scale, whose
#' mismatched scales make a joint numerical search poorly conditioned.
#'
#' @param theta,b1,b2 OU attraction rate and spring/fall migration timing
#' @param t,x,y the bird-year's observed times (days) and locations
#' @param sigma.min floor on the estimated `sigma`, to avoid the degenerate
#'   MLE spike (`sigma -> 0`) that repeated/duplicate daily fixes (e.g.
#'   pre-fledging nestlings sitting at the nest) can otherwise cause
#'
#' @return A list `m1`, `m2`, `m3` (length-2 vectors), `sigma`, `nll` (the
#'   negative log-likelihood at these profiled values)
#' @examples
#' ## a short synthetic track visiting all three states (winter/summer/winter)
#' t <- 1:60
#' x <- c(rnorm(20, 0, 5), rnorm(20, 100, 5), rnorm(20, 0, 5))
#' y <- c(rnorm(20, 0, 5), rnorm(20, 50, 5), rnorm(20, 0, 5))
#' @param prep internal: the parameter-free part of the track, from
#'   `ou.prep.track()`. Built from `t`, `x` and `y` when `NULL`.
#'   Passing it once avoids rebuilding it on every call.
#'
#' @section Uniform spacing:
#' `t` must be uniformly spaced; an irregular `t` is an error. One step
#' length makes the transition decay and the conditional variance scalars,
#' collapses the weighted least squares fit to an unweighted one and gives
#' the Gaussian loglikelihood a closed form. Use [interp.data()] to put an
#' irregular track on a regular grid first.
#'
#' pr <- ou.profile(theta = 0.3, b1 = 20, b2 = 40, t = t, x = x, y = y)
#' pr$m1; pr$m2; pr$m3; pr$sigma
#' @export
##  The parameter-free part of a track: the step length, the lagged location
##  matrices and the step times. None of it depends on (theta, b1, b2), so it
##  is built once per bird-year instead of on every objective evaluation --
##  which is where the two cbind() calls and the diff() used to be.
##
##  This is also where the uniform-spacing requirement is enforced. The OU
##  model as fitted here assumes a single step length: with one delta the
##  transition decay, the conditional variance and hence the least squares
##  weights are all scalars, the weighted fit collapses to an unweighted one,
##  and the Gaussian loglikelihood has a closed form. Irregular times would
##  silently get the wrong answer, so they are refused.
ou.prep.track=function(t,x,y){
    n=length(t)
    if(n<4) stop("need at least four locations to fit the OU model, got ",n,
                 call.=FALSE)
    if(length(x)!=n||length(y)!=n)
        stop("t, x and y must be the same length",call.=FALSE)
    delta=diff(t)
    d=delta[1]
    if(!is.finite(d)||d<=0) stop("t must be finite and strictly increasing",call.=FALSE)
    if(any(abs(delta-d)>1e-8*d))
        stop("the OU model requires uniformly spaced times: diff(t) ranges ",
             "from ",signif(min(delta),6)," to ",signif(max(delta),6),
             ". Interpolate the track onto a regular grid first (see ",
             "interp.data()).",call.=FALSE)
    list(n=n,tt=t[-n],d=d,
         X.prev=cbind(x[-n],y[-n]),    ## locations at the start of each step
         X.next=cbind(x[-1],y[-1]))    ## locations at the end of each step
}

ou.profile=function(theta,b1,b2,t,x,y,sigma.min=10,prep=NULL){
    if(is.null(prep)) prep=ou.prep.track(t,x,y)
    n=prep$n; d=prep$d; X.prev=prep$X.prev; X.next=prep$X.next

    ##  One step length, so these are scalars rather than length n-1 vectors.
    decay=exp(-theta*d)
    cvar=(1-exp(-2*theta*d))/(2*theta)     ## var_i = sigma^2 * cvar

    g=ou.gamma12(prep$tt,d,theta,b1,b2)
    G=cbind(g[,"g1"],g[,"g2"],(1-decay)-g[,"g1"]-g[,"g2"])
    Z=X.next-decay*X.prev                  ## (n-1) x 2: Z = G %*% M + error

    ##  The least squares weights are 1/cvar for every step, so they cancel
    ##  out of the normal equations and the weighted fit is the unweighted
    ##  one. M is 3 x 2, rows m1, m2, m3, columns x, y. A singular G -- which
    ##  happens when b1 or b2 wanders outside the observed days, leaving a
    ##  column of G all zero -- makes solve() throw, and ou.nll.profile()
    ##  turns that into 1e10.
    M=solve(crossprod(G),crossprod(G,Z))

    mean.xy=decay*X.prev+G%*%M
    ss=sum((X.next-mean.xy)^2)             ## unweighted residual sum of squares
    sigma=max(sqrt((ss/cvar)/(2*(n-1))),sigma.min)
    var.t=sigma^2*cvar

    ##  Closed form of -sum(dnorm(X.next, mean.xy, sqrt(var.t), log = TRUE)):
    ##  2(n-1) terms sharing one variance.
    nll=(n-1)*log(2*pi*var.t)+ss/(2*var.t)

    list(m1=unname(M[1,]),m2=unname(M[2,]),m3=unname(M[3,]),sigma=sigma,nll=nll)
}




## negative log-likelihood for optim(), as a function of the transformed
##  (unconstrained) parameters (log-odds theta, logit b1, logit b2); a
##  large-but-finite penalty is substituted for any non-finite value, to
##  avoid propagating NA/Inf into optim()'s line search.
ou.nll.profile=function(par,t,x,y,spring.mig.window=c(15,166),fall.mig.window=c(196,350),theta.max=3,sigma.min=10,prep=NULL){
    theta=theta.max*stats::plogis(par[1])
    b1=spring.mig.window[1]+diff(spring.mig.window)*stats::plogis(par[2])
    b2=fall.mig.window[1]+diff(fall.mig.window)*stats::plogis(par[3])
    nll=tryCatch(ou.profile(theta,b1,b2,t,x,y,sigma.min=sigma.min,prep=prep)$nll,error=function(e) NA)
    if(!is.finite(nll)) nll=1e10
    nll
}



#' Fit the individual time-varying OU movement model to one bird-year
#'
#' MLE of the time-varying OU model (Shull-InReview.pdf eqs 5-9) for one
#' bird-year: `theta`, `sigma`, the two winter and one summer attractive
#' points (`m1`, `m2`, `m3`), and the spring/fall migration timings (`b1`,
#' `b2`). For fixed `(theta, b1, b2)`, `m1`/`m2`/`m3`/`sigma` have a
#' closed-form solution ([ou.profile()]), so the numerical search
#' ([stats::optim()], multiple starting points) is only over
#' `(theta, b1, b2)`.
#'
#' @param t,x,y the bird-year's observed times (days since Jan 1) and
#'   locations (in a projected, equal-area-ish CRS, meters)
#' @param spring.mig.window,fall.mig.window allowed range (`c(earliest,
#'   latest)`, in days of the year) for the start of spring migration
#'   (`b1`) and of fall migration (`b2`); defaults (Jan 15 - Jun 15 and
#'   Jul 15 - Dec 15) from Shull-InReview.pdf
#' @param theta.max,sigma.min bounds as in [ou.profile()]/`ou.nll.profile()`
#'
#' @return A list: `theta`, `sigma`, `m1`, `m2`, `m3`, `b1`, `b2`,
#'   `convergence` (optim's code), `nll`, `n` (number of observations)
#' @examples
#' ## a synthetic full-year track: winter (days 1-80), summer (80-270),
#' ##  winter again (270-360)
#' t <- seq(1, 360, by = 5)
#' state <- findInterval(t, c(80, 270))
#' mx <- c(0, 300, 0)[state + 1]; my <- c(0, 150, 0)[state + 1]
#' x <- mx + rnorm(length(t), 0, 8)
#' y <- my + rnorm(length(t), 0, 8)
#' fit <- OU.fit.animal(t, x, y)
#' fit$theta; fit$b1; fit$b2
#' @export
OU.fit.animal=function(t,x,y,spring.mig.window=c(15,166),fall.mig.window=c(196,350),theta.max=3,sigma.min=10){
    n=length(t)
    ##  Built once here and reused by all 9 restarts x 2 optimizers; it also
    ##  checks that the track is uniformly spaced, so that fails immediately
    ##  rather than on the first objective evaluation.
    prep=ou.prep.track(t,x,y)
    b1.starts=spring.mig.window[1]+diff(spring.mig.window)*c(0.25,0.5,0.75)
    b2.starts=fall.mig.window[1]+diff(fall.mig.window)*c(0.25,0.5,0.75)
    starts=expand.grid(b10=b1.starts,b20=b2.starts)

    best=NULL
    for(s in seq_len(nrow(starts))){
        par0=c(stats::qlogis(0.1/theta.max),
               stats::qlogis((starts$b10[s]-spring.mig.window[1])/diff(spring.mig.window)),
               stats::qlogis((starts$b20[s]-fall.mig.window[1])/diff(fall.mig.window)))
        opt=stats::optim(par0,ou.nll.profile,t=t,x=x,y=y,spring.mig.window=spring.mig.window,fall.mig.window=fall.mig.window,
                          theta.max=theta.max,sigma.min=sigma.min,prep=prep,
                          method="Nelder-Mead",control=list(maxit=2000,reltol=1e-12))
        opt=stats::optim(opt$par,ou.nll.profile,t=t,x=x,y=y,spring.mig.window=spring.mig.window,fall.mig.window=fall.mig.window,
                          theta.max=theta.max,sigma.min=sigma.min,prep=prep,
                          method="BFGS",control=list(maxit=500))
        if(is.null(best)||opt$value<best$value) best=opt
    }

    par=best$par
    theta=theta.max*stats::plogis(par[1])
    b1=spring.mig.window[1]+diff(spring.mig.window)*stats::plogis(par[2])
    b2=fall.mig.window[1]+diff(fall.mig.window)*stats::plogis(par[3])
    prof=ou.profile(theta,b1,b2,t,x,y,sigma.min=sigma.min,prep=prep)

    list(theta=theta,sigma=prof$sigma,m1=prof$m1,m2=prof$m2,m3=prof$m3,
         b1=b1,b2=b2,convergence=best$convergence,nll=best$value,n=n)
}



#' Classify points under a fitted Gaussian mixture model
#'
#' Posterior component probabilities (`z`) and the MAP component of each
#' point, under a fitted (density)Mclust model or one of the mixtures
#' returned by [OU.fit.pop()]. Computed in log space: the log component
#' densities (`mclust::cdens(..., logarithm = TRUE)`) plus the log mixing
#' proportions, normalized with log-sum-exp. The posteriors are therefore
#' exact for any point, however far it is from every component (densities
#' that would underflow to 0 never have to be exponentiated on their own).
#'
#' @param gmm a fitted `mclust::Mclust`/`mclust::densityMclust` object, or a
#'   mixture from [OU.fit.pop()]
#' @param newdata two-column matrix of (x,y) points to classify
#' @return A list: `classification` (MAP component for each row of
#'   `newdata`), `z` (posterior probability matrix, `nrow(newdata) x
#'   gmm$G`)
#' @examples
#' xy <- rbind(cbind(rnorm(50, 0, 1), rnorm(50, 0, 1)),
#'             cbind(rnorm(50, 10, 1), rnorm(50, 10, 1)))
#' gmm <- mclust::densityMclust(xy, G = 2, plot = FALSE, verbose = FALSE)
#' classify.gmm(gmm, newdata = matrix(c(0, 0, 10, 10, 1e4, 1e4), 3, 2, byrow = TRUE))
#' @export
classify.gmm=function(gmm,newdata){
    newdata=as.matrix(newdata)
    lcd=mclust::cdens(modelName=gmm$modelName,data=newdata,parameters=gmm$parameters,logarithm=TRUE)
    lp=sweep(matrix(lcd,nrow(newdata)),2,log(gmm$parameters$pro),"+")
    z=exp(lp-apply(lp,1,max))
    z=z/rowSums(z)
    list(classification=max.col(z,ties.method="first"),z=z)
}



## A two-dimensional Gaussian mixture as a densityMclust-like object with an
##  unconstrained ("VVV") covariance parameterization, so that mclust's
##  cdens()/dens()/predict() use exactly these covariances. (For constrained
##  models such as "EEV", mclust computes densities from a scale/shape/
##  orientation decomposition rather than from `sigma`, so editing `sigma`
##  alone would be silently ignored.) `data` is stored only because
##  predict.densityMclust() checks its number of columns.
gmm.vvv=function(pro,mean,sigma,data,extra=list()){
    G=length(pro)
    sigma=array(sigma,c(2,2,G))
    cholsigma=array(0,c(2,2,G))
    for(k in seq_len(G)){
        sigma[,,k]=(sigma[,,k]+t(sigma[,,k]))/2
        cholsigma[,,k]=chol(sigma[,,k])
    }
    obj=c(list(data=as.matrix(data),n=nrow(data),d=2L,G=G,modelName="VVV",
               parameters=list(pro=pro/sum(pro),mean=matrix(mean,2,G),
                               variance=list(modelName="VVV",d=2L,G=G,sigma=sigma,cholsigma=cholsigma)),
               hypvol=NA),extra)
    class(obj)=c("densityMclust","Mclust")
    obj
}



## Gaussian mixture fit to a raster surface by weighted EM on the cell
##  centres, with the cell values as weights (mclust::me.weighted). For each
##  number of components G = 1, ..., G.max, starting values come from
##  k-means on a seeded, value-weighted resample of the cells (the only
##  random step); every mclust covariance model is then fit by weighted EM
##  from that start, and the fit with the largest BIC over all G and models
##  is kept. Because the data are cell centres, the variance of a uniform
##  location within a cell (width^2/12 per axis) is added to every component
##  covariance afterwards. Returned as a "VVV" object (gmm.vvv) whatever the
##  selected model, with the selected model in `fit.modelName`.
gmm.weighted.fit=function(rast,G.max=5,n.init=8000,seed=1,
                          model.names=mclust::mclust.options("emModelNames")){
    xy=raster::coordinates(rast)
    v=raster::values(rast)
    ok=!is.na(v)&v>0
    X=xy[ok,,drop=FALSE]; w=v[ok]
    rx=raster::res(rast)

    set.seed(seed)
    idx=sample(seq_len(nrow(X)),n.init,replace=TRUE,prob=w)
    pts=X[idx,,drop=FALSE]+cbind(stats::runif(n.init,-rx[1]/2,rx[1]/2),stats::runif(n.init,-rx[2]/2,rx[2]/2))

    best=NULL
    for(G in seq_len(G.max)){
        ## two starts per G: k-means on the resample (hard), and an
        ##  unweighted mixture fit to the resample (soft), each mapped to
        ##  the cells; EM can stop at a local maximum, so keep the better
        starts=list()
        if(G==1){
            starts[[1]]=matrix(1,nrow(X),1)
        }else{
            km=stats::kmeans(pts,centers=G,nstart=10,iter.max=100)
            d2=sapply(seq_len(G),function(k) colSums((t(X)-km$centers[k,])^2))
            cl=max.col(-d2,ties.method="first")
            if(length(unique(cl))==G) starts[[length(starts)+1]]=mclust::unmap(cl,groups=seq_len(G))
            mc=tryCatch(mclust::Mclust(pts,G=G,verbose=FALSE),error=function(e) NULL)
            if(!is.null(mc)) starts[[length(starts)+1]]=stats::predict(mc,newdata=X)$z
        }
        for(z0 in starts){
            for(mn in model.names){
                fit=tryCatch(suppressWarnings(mclust::me.weighted(data=X,modelName=mn,z=z0,weights=w,warn=FALSE)),
                             error=function(e) NULL)
                if(is.null(fit)||is.null(fit$bic)||!is.finite(fit$bic)) next
                sg=fit$parameters$variance$sigma
                if(is.null(sg)||any(!is.finite(sg))) next
                if(is.null(best)||fit$bic>best$bic) best=fit
            }
        }
    }
    if(is.null(best)) stop("weighted EM failed for every number of components and covariance model")

    sigma=array(best$parameters$variance$sigma,c(2,2,best$G))
    for(k in seq_len(best$G)) sigma[,,k]=sigma[,,k]+diag(rx^2/12)
    gmm.vvv(best$parameters$pro,best$parameters$mean,sigma,data=X,
            extra=list(loglik=best$loglik,bic=best$bic,fit.modelName=best$modelName,weights=w))
}



## Location mixture -> attractor mixture. Under the OU model, the locations
##  of birds whose attractive points follow N(mu, Sigma) are distributed
##  N(mu, Sigma + sigma^2/(2 theta) I) (the stationary spread of the OU
##  process around its attractor), so the attractor covariance is the
##  fitted location covariance minus sigma^2/(2 theta) I. Eigenvalues are
##  floored at min.var (default (1 km)^2 in metres) to keep each covariance
##  positive definite; `floored` records which components needed it.
gmm.to.attractor=function(gmm,theta,sigma,min.var=1e6){
    G=gmm$G
    S=gmm$parameters$variance$sigma
    s=sigma^2/(2*theta)
    floored=logical(G)
    for(k in seq_len(G)){
        Sk=S[,,k]-s[k]*diag(2)
        e=eigen((Sk+t(Sk))/2,symmetric=TRUE)
        if(any(e$values<min.var)){
            floored[k]=TRUE
            e$values=pmax(e$values,min.var)
        }
        S[,,k]=e$vectors%*%diag(e$values)%*%t(e$vectors)
    }
    gmm.vvv(gmm$parameters$pro,gmm$parameters$mean,S,data=gmm$data,
            extra=list(loglik=gmm$loglik,bic=gmm$bic,fit.modelName=gmm$fit.modelName,weights=gmm$weights,
                       floored=floored,stationary.var=s))
}



#' Fit the OU population model: winter and summer attractor distributions
#'
#' For `move.model="OU"`/`"OU-RSF"`, this is what [imm.fit.pop()]
#' dispatches to.
#'
#' 1. **Location mixtures.** A Gaussian mixture is fit to the eBird
#'    relative-abundance surface in each of the weeks closest to Jan 1 and
#'    Jul 1, by weighted EM directly on the raster cell centres with the
#'    abundances as weights (`mclust::me.weighted`). For each number of
#'    components up to `G.max`, starting values come from k-means on a
#'    seeded, abundance-weighted resample of `n.init` cells; every mclust
#'    covariance model is fit from that start and the largest BIC over all
#'    numbers of components and models is kept. The variance of a uniform
#'    location within a cell is added to every component covariance (the
#'    data are cell centres).
#' 2. **Classification.** Each bird-year's fitted winter (`m1`, `m3`) and
#'    summer (`m2`) attractive points from [OU.fit.animal()] are classified
#'    against the location mixtures ([classify.gmm()]), giving MAP
#'    components and posterior probabilities `z`.
#' 3. **Movement rates.** For each winter component, `theta` and `sigma`
#'    are the means over the bird-years whose `m1` is classified to it; for
#'    each summer component, over those whose `m2` is (the overall mean for
#'    a component with no bird-years).
#' 4. **Attractor mixtures.** Under the OU model, locations are spread
#'    around their attractive points by the stationary variance
#'    `sigma^2/(2 theta) I`, so each component covariance of the location
#'    mixtures is reduced by that amount (with that component's rates),
#'    flooring eigenvalues at `min.var`. These attractor mixtures
#'    (`gmm.winter`, `gmm.summer`) are what the population model uses.
#' 5. **Winter persistence.** The persistence of a bird's winter attractive
#'    point from the start of the year (`m1`) to the end (`m3`) is
#'    estimated from the fitted pairs: pooling all bird-years and both
#'    coordinates, the no-intercept regression slope `rho` of `m3 - mu` on
#'    `m1 - mu` (with `mu` the mean of the bird-year's winter component),
#'    clipped to (0,1), gives `delta.w = -log(rho)`. Because `m1` is itself
#'    estimated with error, `rho` is biased toward 0 (too little
#'    persistence).
#'
#' @param imm.combined output of [imm.combine()], after
#'   `imm.fit.move(move.model="OU")` (uses `ani.list` for each bird-year's
#'   `OU.fit`, and `weekly.crop.utm` for the eBird raster, whose layer names
#'   must be dates `"wYYYY.MM.DD"`)
#' @param G.max maximum number of components considered for each mixture
#' @param n.init number of resampled cells used for the k-means starting
#'   values
#' @param jan1.date,jul1.date reference dates (any year; only month/day
#'   matter) used to pick the closest available week in `weekly.crop.utm`,
#'   by circular (wrapping across the Dec/Jan boundary) day-of-year distance
#' @param seed random seed for the k-means starting values
#' @param model.names covariance families `mclust` may use for the location
#'   mixtures. The default allows every family, including the unconstrained
#'   `"VVV"`, which on a gridded abundance surface can place a component on a
#'   single cell (its covariance is then the cell's own discretization
#'   variance) while another component spans the rest of the domain. Both are
#'   bad for projection: a point component has no spread to subtract the OU
#'   stationary variance from, so its attractor covariance is floored, and a
#'   very broad one absorbs several distinct wintering regions into one
#'   cluster, erasing the migratory connectivity the mixture is supposed to
#'   carry. `"EEV"` (equal volume and shape, varying orientation) avoids both.
#' @param min.var floor on the eigenvalues of the attractor covariances
#'   (squared map units; default `(1 km)^2` in metres)
#'
#' @return A list:
#'   * `gmm.winter`, `gmm.summer` - the attractor mixtures used downstream
#'     (densityMclust-like objects with an unconstrained, `"VVV"`,
#'     parameterization; `fit.modelName` is the model selected for the
#'     location fit, `floored` flags components whose covariance hit
#'     `min.var`)
#'   * `gmm.winter.loc`, `gmm.summer.loc` - the location mixtures fit to
#'     eBird
#'   * `cluster.m1`, `cluster.m3`, `cluster.m2` and `z.m1`, `z.m3`, `z.m2` -
#'     MAP component and posterior probabilities for every bird-year
#'   * `theta.by.wcluster`, `sigma.by.wcluster`, `theta.by.scluster`,
#'     `sigma.by.scluster` - movement rates for each winter and summer
#'     component
#'   * `delta.w`, `rho.w` - winter persistence estimate and its slope
#'   * `idx.ok`, `move.model="OU"`
#' @examples
#' \dontrun{
#' ## needs the full combined object from imm.combine() + imm.fit.move(),
#' ##  with real telemetry and eBird data; see vignette("OU-RSF-mallard")
#' combined <- imm.fit.move(combined, move.model = "OU")
#' OU.pop.fit <- OU.fit.pop(combined)
#' }
#' @export
OU.fit.pop=function(imm.combined,G.max=5,n.init=8000,
                     jan1.date="2019-01-01",jul1.date="2019-07-01",seed=1,min.var=1e6,
                     model.names=mclust::mclust.options("emModelNames")){
    ani.list=imm.combined$ani.list
    fits=lapply(ani.list,function(a) a$OU.fit)
    ok=which(!sapply(fits,is.null))
    if(length(ok)<length(fits)) cat(length(fits)-length(ok)," bird-years have no OU.fit (imm.fit.move not run?); dropped\n")
    fits=fits[ok]

    theta.all=sapply(fits,function(f) f$theta)
    sigma.all=sapply(fits,function(f) f$sigma)
    m1.xy=t(sapply(fits,function(f) f$m1))
    m2.xy=t(sapply(fits,function(f) f$m2))
    m3.xy=t(sapply(fits,function(f) f$m3))

    ## 1. location mixtures in the eBird weeks closest to Jan 1 / Jul 1
    weekly.crop.utm=imm.combined$weekly.crop.utm
    wk.dates=as.Date(sub("^w","",names(weekly.crop.utm)),format="%Y.%m.%d")
    if(any(is.na(wk.dates))) stop("the layer names of weekly.crop.utm must be dates 'wYYYY.MM.DD'")
    circ.diff=function(d,target){
        dd=((as.numeric(d-target)+182)%%365)-182
        abs(dd)
    }
    i.win=which.min(circ.diff(wk.dates,as.Date(jan1.date)))
    i.sum=which.min(circ.diff(wk.dates,as.Date(jul1.date)))
    cat("using eBird weeks: ",names(weekly.crop.utm)[i.win]," (winter), ",
        names(weekly.crop.utm)[i.sum]," (summer)\n")

    gmm.winter.loc=gmm.weighted.fit(weekly.crop.utm[[i.win]],G.max,n.init,seed,model.names)
    gmm.summer.loc=gmm.weighted.fit(weekly.crop.utm[[i.sum]],G.max,n.init,seed,model.names)
    cat("winter mixture: ",gmm.winter.loc$G," components (",gmm.winter.loc$fit.modelName,")\n",sep="")
    cat("summer mixture: ",gmm.summer.loc$G," components (",gmm.summer.loc$fit.modelName,")\n",sep="")
    G.w=gmm.winter.loc$G; G.s=gmm.summer.loc$G

    ## 2. classify each bird-year's m1/m3 (winter) and m2 (summer)
    res.m1=classify.gmm(gmm.winter.loc,m1.xy)
    res.m3=classify.gmm(gmm.winter.loc,m3.xy)
    res.m2=classify.gmm(gmm.summer.loc,m2.xy)

    ## 3. movement rates per component (overall mean for an empty component)
    by.class=function(v,cl,G) sapply(seq_len(G),function(k){
        x=v[cl==k]; if(length(x)==0) mean(v) else mean(x)
    })
    theta.by.wcluster=by.class(theta.all,res.m1$classification,G.w)
    sigma.by.wcluster=by.class(sigma.all,res.m1$classification,G.w)
    theta.by.scluster=by.class(theta.all,res.m2$classification,G.s)
    sigma.by.scluster=by.class(sigma.all,res.m2$classification,G.s)

    ## 4. attractor mixtures: remove the stationary OU spread
    gmm.winter=gmm.to.attractor(gmm.winter.loc,theta.by.wcluster,sigma.by.wcluster,min.var)
    gmm.summer=gmm.to.attractor(gmm.summer.loc,theta.by.scluster,sigma.by.scluster,min.var)
    if(any(gmm.winter$floored)) cat("winter component(s) ",paste(which(gmm.winter$floored),collapse=", "),
                                   ": attractor covariance floored at min.var\n",sep="")
    if(any(gmm.summer$floored)) cat("summer component(s) ",paste(which(gmm.summer$floored),collapse=", "),
                                   ": attractor covariance floored at min.var\n",sep="")

    ## 5. winter persistence m1 -> m3, pooled over bird-years and coordinates
    mu=gmm.winter$parameters$mean[,res.m1$classification,drop=FALSE]
    x=t(m1.xy)-mu; y=t(m3.xy)-mu
    rho.w=sum(x*y)/sum(x*x)
    delta.w=-log(min(max(rho.w,1e-6),1-1e-6))
    cat("winter persistence (m1 -> m3): rho = ",round(rho.w,3),", delta.w = ",round(delta.w,3),"\n",sep="")

    list(gmm.winter=gmm.winter,gmm.summer=gmm.summer,
         gmm.winter.loc=gmm.winter.loc,gmm.summer.loc=gmm.summer.loc,
         cluster.m1=res.m1$classification,z.m1=res.m1$z,
         cluster.m3=res.m3$classification,z.m3=res.m3$z,
         cluster.m2=res.m2$classification,z.m2=res.m2$z,
         theta.by.wcluster=theta.by.wcluster,sigma.by.wcluster=sigma.by.wcluster,
         theta.by.scluster=theta.by.scluster,sigma.by.scluster=sigma.by.scluster,
         delta.w=delta.w,rho.w=rho.w,idx.ok=ok,move.model="OU")
}



#' Population-level spatial distribution at time t (eq. 24)
#'
#' The spatial distribution at time `t` (days of the year) of one OU
#' subpopulation: one winter and one summer attractor component, with
#' fixed migration times `b1`, `b2`. It integrates the individual movement
#' model (eq. 6) over the distribution of each bird's own attractive points
#' (`m1 ~ N(mu.w,Sigma.w)`, `m2 ~ N(mu.s,Sigma.s)`, and `m3 | m1` as in
#' eq. 17, with persistence `exp(-delta.w)`) and over the bird's starting
#' location. The result is Gaussian, with weights `g1`, `g2`, `g3` on the
#' three attractors from time 0 to `t` (`ou.gamma12()`, internal) and
#' `s = sigma^2/(2 theta)`.
#'
#' **Marginal (default).** Each bird starts at the stationary distribution
#' around its own winter attractor, `x0 | m1 ~ N(m1, s I)` (eq. 10), so `x0`
#' and `m1` are dependent and the total weight on `m1` is
#' `a = exp(-theta t) + g1`:
#' \deqn{\mathrm{mean}(t) = (e^{-\theta t} + g_1 + g_3)\,\mu_w + g_2\,\mu_s}
#' \deqn{\mathrm{cov}(t) = s I + g_2^2\Sigma_s +
#'   \big(a^2+g_3^2+2a g_3e^{-\delta_w}\big)\Sigma_w}
#' Before spring migration this stays at the stationary distribution
#' `N(mu.w, Sigma.w + s I)`.
#'
#' **Known start.** If `x0` is given, `m1` is first conditioned on it:
#' `m1 | x0 ~ N(mu.tilde, Sigma.tilde)` with `K = Sigma.w (Sigma.w + s I)^-1`,
#' `mu.tilde = mu.w + K (x0 - mu.w)` and `Sigma.tilde = (I - K) Sigma.w`.
#' With `a = g1 + g3 exp(-delta.w)`:
#' \deqn{\mathrm{mean}(t) = e^{-\theta t}x_0 + a\tilde\mu + g_3(1-e^{-\delta_w})\mu_w + g_2\mu_s}
#' \deqn{\mathrm{cov}(t) = a^2\tilde\Sigma + g_3^2(1-e^{-2\delta_w})\Sigma_w + g_2^2\Sigma_s +
#'   s(1-e^{-2\theta t}) I}
#'
#' @param t time(s) (days of the year) to evaluate at; may be a vector
#' @param b1,b2 migration timing (spring, fall)
#' @param theta,sigma OU movement-model parameters (e.g. a winter
#'   component's `theta.by.wcluster`/`sigma.by.wcluster` from [OU.fit.pop()])
#' @param mu.w,Sigma.w winter attractor mean (length-2) and covariance (2x2)
#' @param mu.s,Sigma.s summer attractor mean/covariance, likewise
#' @param delta.w persistence of the winter attractor from `m1` to `m3`
#'   (eq. 17); `Inf` treats them as independent draws
#' @param x0 optional known starting location (length-2); if given, the
#'   conditional distribution is returned (see Details)
#'
#' @return A list: `t` (the input times), `mean` (`length(t) x 2` matrix),
#'   `cov` (`2 x 2 x length(t)` array)
#' @examples
#' d <- ou.eq24.dist(t = c(1, 100, 200), b1 = 80, b2 = 250, theta = 0.1, sigma = 10,
#'                    mu.w = c(0, 0), Sigma.w = diag(2) * 100,
#'                    mu.s = c(500, 500), Sigma.s = diag(2) * 100)
#' d$mean
#' d$cov[, , 2]
#' @export
ou.eq24.dist=function(t,b1,b2,theta,sigma,mu.w,Sigma.w,mu.s,Sigma.s,delta.w=Inf,x0=NULL){
    t=as.numeric(t)
    n=length(t)
    g=ou.gamma12(rep(0,n),t,theta,b1,b2)
    g1=g[,"g1"]; g2=g[,"g2"]
    g3=(1-exp(-theta*t))-g1-g2
    decay=exp(-theta*t)
    s=sigma^2/(2*theta)
    rho=exp(-delta.w)

    cov.t=array(0,dim=c(2,2,n))
    if(is.null(x0)){
        mean.t=outer(decay+g1+g3,mu.w)+outer(g2,mu.s)
        a=decay+g1                        ## total weight on m1 (x0 = m1 + stationary noise)
        c.w=a^2+g3^2+2*a*g3*rho
        for(i in seq_len(n)) cov.t[,,i]=s*diag(2)+g2[i]^2*Sigma.s+c.w[i]*Sigma.w
    }else{
        K=Sigma.w%*%solve(Sigma.w+s*diag(2))
        mu.tilde=drop(mu.w+K%*%(x0-mu.w))
        Sigma.tilde=(diag(2)-K)%*%Sigma.w
        Sigma.tilde=(Sigma.tilde+t(Sigma.tilde))/2
        a=g1+g3*rho
        mean.t=outer(decay,x0)+outer(a,mu.tilde)+outer(g3*(1-rho),mu.w)+outer(g2,mu.s)
        for(i in seq_len(n)) cov.t[,,i]=a[i]^2*Sigma.tilde+g3[i]^2*(1-rho^2)*Sigma.w+g2[i]^2*Sigma.s+
                                         s*(1-exp(-2*theta*t[i]))*diag(2)
    }
    list(t=t,mean=mean.t,cov=cov.t)
}



#' Bivariate normal density, vectorized over points
#'
#' @param xy two-column matrix of (x,y) points
#' @param mean length-2 mean vector
#' @param cov 2x2 covariance matrix
#' @param log if `TRUE`, return the log density (which, unlike the density,
#'   does not underflow to 0 far from the mean)
#' @return Density (or log density) at each row of `xy`
#' @examples
#' xy <- cbind(x = c(0, 1, 2), y = c(0, 1, -1))
#' dmvnorm2(xy, mean = c(0, 0), cov = diag(2))
#' dmvnorm2(cbind(100, 0), mean = c(0, 0), cov = diag(2), log = TRUE)
#' @export
dmvnorm2=function(xy,mean,cov,log=FALSE){
    d=sweep(as.matrix(xy),2,mean,"-")
    det.cov=cov[1,1]*cov[2,2]-cov[1,2]*cov[2,1]
    inv.cov=matrix(c(cov[2,2],-cov[2,1],-cov[1,2],cov[1,1]),2,2)/det.cov
    quad=rowSums((d%*%inv.cov)*d)
    ld=-0.5*quad-log(2*pi)-0.5*log(det.cov)
    if(log) ld else exp(ld)
}



#' Evaluate the eq. 24 population distribution on a raster grid
#'
#' Applies [ou.eq24.dist()] to approximate the population density as a
#' raster, using an existing raster purely as a spatial template (its
#' extent/resolution/crs).
#'
#' @param rast.template a raster used only for its grid
#'   (extent/resolution/crs)
#' @param t,b1,b2,theta,sigma,mu.w,Sigma.w,mu.s,Sigma.s,delta.w,x0 as in
#'   [ou.eq24.dist()]
#'
#' @return A `RasterLayer` (single `t`) or `RasterBrick` (one layer per
#'   `t`, named `"t<value>"`) of the fitted density
#' @examples
#' rast.template <- raster::raster(nrows = 20, ncols = 20,
#'                                  xmn = -500, xmx = 1000, ymn = -500, ymx = 1000)
#' r <- ou.eq24.raster(rast.template, t = c(1, 100, 200), b1 = 80, b2 = 250,
#'                      theta = 0.1, sigma = 10, mu.w = c(0, 0), Sigma.w = diag(2) * 100,
#'                      mu.s = c(500, 500), Sigma.s = diag(2) * 100)
#' r
#' @export
ou.eq24.raster=function(rast.template,t,b1,b2,theta,sigma,mu.w,Sigma.w,mu.s,Sigma.s,delta.w=Inf,x0=NULL){
    dist=ou.eq24.dist(t,b1,b2,theta,sigma,mu.w,Sigma.w,mu.s,Sigma.s,delta.w,x0=x0)
    xy=raster::coordinates(rast.template)
    layers=vector("list",length(dist$t))
    for(i in seq_along(dist$t)){
        dens=dmvnorm2(xy,dist$mean[i,],dist$cov[,,i])
        layers[[i]]=raster::setValues(raster::raster(rast.template),dens)
    }
    out=if(length(layers)==1) layers[[1]] else raster::brick(layers)
    names(out)=paste0("t",round(dist$t))
    out
}



#' Tensor of eq. 24 population rasters over every cluster/timing combination
#'
#' The full (dense) availability tensor: for every combination of winter
#' component, summer component, `b1` and `b2`, the eq. 24 distribution
#' ([ou.eq24.dist()]) at every time in `t.vec`, evaluated at every grid
#' cell centre and normalized to sum to 1 over the in-bounds cells (cells
#' outside the study area are 0). Densities are computed in log space and
#' normalized with log-sum-exp, so a subpopulation far from the study area
#' cannot produce 0/0.
#'
#' [imm.project.movement()] no longer builds this tensor (it builds the
#' low-rank factorization of [ou.eq24.lowrank()] instead); it remains for
#' small problems, checks and plots.
#'
#' @param gmm.winter,gmm.summer winter and summer attractor mixtures (from
#'   [OU.fit.pop()])
#' @param b1.vec,b2.vec vectors of migration timing values to evaluate
#' @param theta.w,sigma.w vectors of length `gmm.winter$G`: the OU movement
#'   parameters for each winter component
#' @param t.vec time points (days of the year) to evaluate
#' @param rast.template a raster used only for its grid
#'   (extent/resolution/crs)
#' @param idx.oob index of raster cells outside the study area;
#'   `integer(0)` (default) uses every cell
#' @param delta.w as in [ou.eq24.dist()]
#'
#' @return A 6-d array, `dim = c(winter component, summer component, b1,
#'   b2, time, raster cell)`; every `tensor[kw,ks,ib1,ib2,it,]` sums to 1
#'   over the in-bounds cells.
#' @examples
#' rast.template <- raster::raster(nrows = 15, ncols = 15,
#'                                  xmn = -500, xmx = 1000, ymn = -500, ymx = 1000)
#' xy.w <- rbind(matrix(rnorm(60, 0, 30), 30, 2), matrix(rnorm(60, c(800,0), 30), 30, 2))
#' gmm.winter <- mclust::densityMclust(xy.w, G = 2, plot = FALSE, verbose = FALSE)
#' xy.s <- matrix(rnorm(60, c(500, 800), 30), 30, 2)
#' gmm.summer <- mclust::densityMclust(xy.s, G = 1, plot = FALSE, verbose = FALSE)
#' tens <- ou.eq24.tensor(gmm.winter, gmm.summer, b1.vec = c(70, 100), b2.vec = c(250, 280),
#'                         theta.w = c(0.1, 0.15), sigma.w = c(10, 10), t.vec = c(1, 180),
#'                         rast.template = rast.template)
#' dim(tens)
#' @export
ou.eq24.tensor=function(gmm.winter,gmm.summer,b1.vec,b2.vec,theta.w,sigma.w,t.vec,
                         rast.template,idx.oob=integer(0),delta.w=Inf){
    G.w=gmm.winter$G
    G.s=gmm.summer$G
    n.cell=raster::ncell(rast.template)
    xy=raster::coordinates(rast.template)

    out=array(0,dim=c(G.w,G.s,length(b1.vec),length(b2.vec),length(t.vec),n.cell),
              dimnames=list(winter.cluster=seq_len(G.w),summer.cluster=seq_len(G.s),
                             b1=b1.vec,b2=b2.vec,t=t.vec,cell=NULL))
    idx.keep=if(length(idx.oob)>0) seq_len(n.cell)[-idx.oob] else seq_len(n.cell)
    xy.keep=xy[idx.keep,,drop=FALSE]

    for(kw in seq_len(G.w)){
        mu.w=gmm.winter$parameters$mean[,kw]
        Sigma.w=gmm.winter$parameters$variance$sigma[,,kw]
        for(ks in seq_len(G.s)){
            mu.s=gmm.summer$parameters$mean[,ks]
            Sigma.s=gmm.summer$parameters$variance$sigma[,,ks]
            for(ib1 in seq_along(b1.vec)){
                for(ib2 in seq_along(b2.vec)){
                    dist=ou.eq24.dist(t.vec,b1.vec[ib1],b2.vec[ib2],theta.w[kw],sigma.w[kw],
                                       mu.w,Sigma.w,mu.s,Sigma.s,delta.w)
                    for(it in seq_along(t.vec)){
                        ld=dmvnorm2(xy.keep,dist$mean[it,],dist$cov[,,it],log=TRUE)
                        p=exp(ld-max(ld))
                        out[kw,ks,ib1,ib2,it,idx.keep]=p/sum(p)
                    }
                }
            }
        }
    }
    out
}



#' Index of the rows of A and of the subpopulations
#'
#' The weight matrix `A` of the OU population model has one row for every
#' combination of summer component `ks`, spring-timing index `ib1` and
#' fall-timing index `ib2`, ordered with `ks` fastest, then `ib1`, then
#' `ib2`; and one column for every winter component. Subpopulations
#' (winter component, row of `A`) are ordered with the winter component
#' fastest: `k = kw + G.w * (r - 1)`. Every function that indexes rows of
#' `A` or subpopulations uses this helper, so the orderings cannot drift
#' apart.
#'
#' @param G.s,n.b1,n.b2 number of summer components and of `b1` and `b2`
#'   grid values
#' @param G.w number of winter components (optional; needed only for
#'   `subpops`)
#'
#' @return A list:
#'   * `table` - data.frame with columns `ks`, `ib1`, `ib2`, `r`, one row per
#'     row of `A`
#'   * `n.rows` - number of rows of `A`
#'   * `row` - function `(ks, ib1, ib2)` returning the row of `A`
#'     (vectorized)
#'   * `subpops` - if `G.w` is given, data.frame with columns `k`, `kw`,
#'     `r`, `ks`, `ib1`, `ib2`, one row per subpopulation
#' @examples
#' ri <- ou.row.index(G.s = 2, n.b1 = 3, n.b2 = 2, G.w = 2)
#' head(ri$table)
#' ri$row(ks = 2, ib1 = 3, ib2 = 1)
#' head(ri$subpops)
#' @export
ou.row.index=function(G.s,n.b1,n.b2,G.w=NULL){
    table=expand.grid(ks=seq_len(G.s),ib1=seq_len(n.b1),ib2=seq_len(n.b2))
    table$r=seq_len(nrow(table))
    out=list(table=table,n.rows=nrow(table),
             row=function(ks,ib1,ib2) ks+G.s*(ib1-1)+G.s*n.b1*(ib2-1))
    if(!is.null(G.w)){
        sp=expand.grid(kw=seq_len(G.w),r=table$r)
        sp=cbind(k=seq_len(nrow(sp)),sp,table[sp$r,c("ks","ib1","ib2")])
        rownames(sp)=NULL
        out$subpops=sp
    }
    out
}



## Randomized SVD of a (torch) matrix T, with the rank chosen so that the
##  relative Frobenius error of the rank-R approximation is below tol.
##  Returns U (with the singular values folded in) and V such that
##  T ~= U V^T. The error is the exact projection residual plus the
##  discarded singular values, so it does not rely on subtracting nearly
##  equal norms.
lowrank.svd=function(T,tol,r0=32,oversample=10,n.power=2){
    nr=T$shape[1]; nc=T$shape[2]; rmax=min(nr,nc)
    nrmT=torch::torch_norm(T)$item()
    r=min(r0,rmax)
    repeat{
        l=min(r+oversample,rmax)
        Y=T$matmul(torch::torch_randn(nc,l,dtype=T$dtype,device=T$device))
        for(it in seq_len(n.power)){
            Y=torch::linalg_qr(Y)[[1]]
            Y=T$matmul(T$t()$matmul(Y))
        }
        Q=torch::linalg_qr(Y)[[1]]
        Bm=Q$t()$matmul(T)
        e.proj=torch::torch_norm(T-Q$matmul(Bm))$item()
        sv=torch::linalg_svd(Bm,full_matrices=FALSE)
        s=as.numeric(sv[[2]]$cpu())
        tail2=rev(cumsum(rev(s^2)))                    ## sum of s^2 from i to l
        err=sqrt(e.proj^2+c(tail2[-1],0))/nrmT          ## error keeping 1..i
        k=which(err<tol)[1]
        if(!is.na(k)||l==rmax){
            if(is.na(k)) k=l
            break
        }
        r=2*r
    }
    U=Q$matmul(sv[[1]][,1:k,drop=FALSE])*sv[[2]][1:k]$unsqueeze(1)
    V=sv[[3]][1:k,,drop=FALSE]$t()
    list(U=U,V=V,rank=k,err=err[k])
}



#' Low-rank availability: the eq. 24 tensor factorized week by week
#'
#' Builds the availability distributions of every subpopulation (winter
#' component, summer component, `b1`, `b2`) at every time in `t.vec`, as in
#' [ou.eq24.tensor()], but never stores the full tensor. For each week `w`
#' the `K x C` matrix `T_w` (subpopulations by in-bounds cells, each row
#' normalized to sum to 1 over the in-bounds cells) is generated on the
#' torch device, in chunks of subpopulations, from the eq. 24 means and
#' covariances, and replaced by a rank-`R_w` factorization
#' `T_w ~= U_w V_w^T` from a randomized SVD, with `R_w` the smallest rank
#' whose relative Frobenius error is below `tol`. Because the Gaussian
#' surfaces are smooth, `R_w` is small (for the 100 km mallard grid, 5 in
#' the first week and of order 100 otherwise) and does not grow with the
#' number of cells, so memory is `W (K + C) R` instead of `W K C`.
#'
#' Subpopulations are ordered as in [ou.row.index()] (`subpops`); cells are
#' the in-bounds cells `idx.in`, in increasing order. Densities are
#' computed in log space (coordinates centred and in km) and normalized
#' with log-sum-exp.
#'
#' This function requires the \pkg{torch} package.
#'
#' @param gmm.winter,gmm.summer,b1.vec,b2.vec,theta.w,sigma.w,t.vec,rast.template,idx.oob,delta.w
#'   as in [ou.eq24.tensor()]
#' @param tol relative Frobenius error allowed in each week's factorization
#' @param device torch device; if `NULL`, uses cuda when available
#' @param max.elements largest number of matrix elements generated at once
#'   (controls device memory when building)
#' @param seed seed for the randomized SVD
#'
#' @return A list (the `OU.proj` object used downstream):
#'   * `U` - `W x K x R` array (singular values folded in), `V` - `W x C x R`
#'     array, zero-padded to the largest rank `R`
#'   * `ranks`, `errors` - each week's rank and relative error; `tol`
#'   * `idx.in` - the in-bounds cells (rows of `V`), `K`, `G.w`, `G.s`,
#'     `n.b1`, `n.b2`
#'   * `rast.template`, `idx.oob`, `b1.vec`, `b2.vec`, `t.vec`, `delta.w`
#' @examples
#' \dontrun{
#' OU.proj <- ou.eq24.lowrank(gmm.winter, gmm.summer, b1.vec, b2.vec, theta.w, sigma.w,
#'                            t.vec, rast.template, idx.oob, delta.w = 0.5)
#' OU.proj$ranks
#' }
#' @export
ou.eq24.lowrank=function(gmm.winter,gmm.summer,b1.vec,b2.vec,theta.w,sigma.w,t.vec,
                         rast.template,idx.oob=integer(0),delta.w=Inf,tol=1e-5,
                         device=NULL,max.elements=2e7,seed=1){
    if(!requireNamespace("torch",quietly=TRUE))
        stop("ou.eq24.lowrank() requires the 'torch' package.",call.=FALSE)
    dev=if(is.null(device)){
        if(torch::cuda_is_available()) torch::torch_device("cuda") else torch::torch_device("cpu")
    }else device
    torch::torch_manual_seed(seed)
    flt=torch::torch_float()

    G.w=gmm.winter$G; G.s=gmm.summer$G
    n.b1=length(b1.vec); n.b2=length(b2.vec); W=length(t.vec)
    sp=ou.row.index(G.s,n.b1,n.b2,G.w=G.w)$subpops
    K=nrow(sp)
    n.cell=raster::ncell(rast.template)
    idx.in=sort(setdiff(seq_len(n.cell),idx.oob))
    C=length(idx.in)
    if(C==0) stop("no in-bounds cells")

    ## coordinates centred on the grid and in km (float32-friendly)
    xy=raster::coordinates(rast.template)[idx.in,,drop=FALSE]
    ctr=colMeans(xy); sc=1000
    xy.c=sweep(xy,2,ctr,"-")/sc

    ## eq. 24 moments of every subpopulation in every week
    M=array(0,c(K,W,2)); Cv=array(0,c(K,W,3))
    for(i in seq_len(K)){
        kw=sp$kw[i]; ks=sp$ks[i]
        d=ou.eq24.dist(t.vec,b1.vec[sp$ib1[i]],b2.vec[sp$ib2[i]],theta.w[kw],sigma.w[kw],
                       gmm.winter$parameters$mean[,kw],gmm.winter$parameters$variance$sigma[,,kw],
                       gmm.summer$parameters$mean[,ks],gmm.summer$parameters$variance$sigma[,,ks],delta.w)
        M[i,,]=sweep(d$mean,2,ctr,"-")/sc
        Cv[i,,1]=d$cov[1,1,]/sc^2; Cv[i,,2]=d$cov[2,2,]/sc^2; Cv[i,,3]=d$cov[1,2,]/sc^2
    }

    xyt=torch::torch_tensor(xy.c,dtype=flt,device=dev)
    nk=max(1,floor(max.elements/C))
    U.list=V.list=vector("list",W); ranks=errs=numeric(W)
    for(w in seq_len(W)){
        Tw=torch::torch_empty(K,C,dtype=flt,device=dev)
        for(k0 in seq(1,K,by=nk)){
            k1=min(K,k0+nk-1)
            mu=torch::torch_tensor(M[k0:k1,w,,drop=FALSE][,1,],dtype=flt,device=dev)$reshape(c(-1,2))
            cv=torch::torch_tensor(Cv[k0:k1,w,,drop=FALSE][,1,],dtype=flt,device=dev)$reshape(c(-1,3))
            a=cv[,1]$unsqueeze(2); b=cv[,2]$unsqueeze(2); cc=cv[,3]$unsqueeze(2)
            det=a*b-cc^2
            dx=xyt[,1]$unsqueeze(1)-mu[,1]$unsqueeze(2)
            dy=xyt[,2]$unsqueeze(1)-mu[,2]$unsqueeze(2)
            ld=-0.5*(b*dx^2-2*cc*dx*dy+a*dy^2)/det-0.5*torch::torch_log(det)
            ld=ld-torch::torch_logsumexp(ld,dim=2,keepdim=TRUE)
            Tw[k0:k1,]=torch::torch_exp(ld)
        }
        f=lowrank.svd(Tw,tol)
        U.list[[w]]=as.matrix(f$U$cpu()); V.list[[w]]=as.matrix(f$V$cpu())
        ranks[w]=f$rank; errs[w]=f$err
        rm(Tw,f)
    }
    R=max(ranks)
    U=array(0,c(W,K,R)); V=array(0,c(W,C,R))
    for(w in seq_len(W)){
        U[w,,seq_len(ranks[w])]=U.list[[w]]
        V[w,,seq_len(ranks[w])]=V.list[[w]]
    }
    list(U=U,V=V,ranks=ranks,errors=errs,tol=tol,idx.in=idx.in,K=K,G.w=G.w,G.s=G.s,n.b1=n.b1,n.b2=n.b2,
         rast.template=rast.template,idx.oob=idx.oob,b1.vec=b1.vec,b2.vec=b2.vec,t.vec=t.vec,delta.w=delta.w)
}



#' Combine the availability into the population distribution
#'
#' The population distribution of the OU (and OU-RSF) model,
#' \deqn{\Pi_t(c)=\sum_{k_w}\eta^w_{k_w}\sum_r A_{r,k_w}V_{k_w,r,t,c},\qquad
#'   V_{k,t,c}=\frac{T_{k,t,c}\,\mathrm{rsf}(c,t)}{\sum_g T_{k,t,g}\,\mathrm{rsf}(g,t)},}
#' with \eqn{\mathrm{rsf}(c,t)=\exp(\sum_j L_j(c)\beta_j(t))}. With no
#' landcover (`L = NULL` or `beta = NULL`), `rsf = 1` and this is the plain
#' OU population distribution. Plain R (no torch).
#'
#' @param OU.proj the availability: either the low-rank `OU.proj` from
#'   [imm.project.movement()]/[ou.eq24.lowrank()], or a full tensor from
#'   [ou.eq24.tensor()]
#' @param A `n x p` weight matrix: one row per (summer component, `b1`,
#'   `b2`) in the order of [ou.row.index()], one column per winter
#'   component; each column sums to 1
#' @param gmm.winter the winter mixture (for its mixing proportions)
#' @param L optional `n.cell x J` landcover matrix (e.g. `imm.prep$L`)
#' @param beta optional `n.t x J` selection coefficients at the availability's
#'   times (e.g. `fit$beta.hat`), or a length-`J` vector for constant
#'   selection
#' @param idx.valid grid cells in the model (e.g. `imm.prep$idx.valid`); all
#'   other cells get 0. `NULL` uses every in-bounds cell (low-rank) or every
#'   cell (full tensor).
#'
#' @return An `n.t x n.cell` matrix: the population distribution, one row
#'   per time point
#' @examples
#' rast.template <- raster::raster(nrows = 15, ncols = 15,
#'                                  xmn = -500, xmx = 1000, ymn = -500, ymx = 1000)
#' xy.w <- rbind(matrix(rnorm(60, 0, 30), 30, 2), matrix(rnorm(60, c(800,0), 30), 30, 2))
#' gmm.winter <- mclust::densityMclust(xy.w, G = 2, plot = FALSE, verbose = FALSE)
#' xy.s <- matrix(rnorm(60, c(500, 800), 30), 30, 2)
#' gmm.summer <- mclust::densityMclust(xy.s, G = 1, plot = FALSE, verbose = FALSE)
#' tens <- ou.eq24.tensor(gmm.winter, gmm.summer, b1.vec = c(70, 100), b2.vec = c(250, 280),
#'                         theta.w = c(0.1, 0.15), sigma.w = c(10, 10), t.vec = c(1, 180),
#'                         rast.template = rast.template)
#' A <- matrix(0.25, 4, 2)
#' pop <- ou.pop.combine(tens, A, gmm.winter)
#' rowSums(pop)
#' L <- cbind(x = raster::coordinates(rast.template)[, 1] / 500)
#' pop.rsf <- ou.pop.combine(tens, A, gmm.winter, L = L, beta = 2)
#' @export
ou.pop.combine=function(OU.proj,A,gmm.winter,L=NULL,beta=NULL,idx.valid=NULL){
    pro.w=gmm.winter$parameters$pro
    has.rsf=!is.null(L)&&!is.null(beta)&&ncol(as.matrix(L))>0

    if(is.array(OU.proj)&&length(dim(OU.proj))==6){
        tensor=OU.proj
        d=dim(tensor)
        G.w=d[1]; G.s=d[2]; n.b1=d[3]; n.b2=d[4]; n.t=d[5]; n.cell=d[6]
        if(is.null(idx.valid)) idx.valid=seq_len(n.cell)
        tab=ou.row.index(G.s,n.b1,n.b2)$table
    }else{
        G.w=OU.proj$G.w; n.t=length(OU.proj$t.vec)
        n.cell=raster::ncell(OU.proj$rast.template)
        if(is.null(idx.valid)) idx.valid=OU.proj$idx.in
        sel=match(idx.valid,OU.proj$idx.in)
        if(anyNA(sel)) stop("idx.valid includes cells outside the in-bounds cells of OU.proj")
        tab=NULL
    }
    n.rows=if(is.null(tab)) OU.proj$K/G.w else nrow(tab)
    if(!all(dim(A)==c(n.rows,G.w)))
        stop("A must be ",n.rows," x ",G.w," (rows: summer components x b1 x b2; columns: winter components)")
    col.sums=colSums(A)
    if(any(abs(col.sums-1)>1e-6))
        warning("some columns of A do not sum to 1 (range: ",paste(round(range(col.sums),4),collapse=" to "),")")

    ## rsf on the model cells, rescaled by its weekly maximum (which cancels)
    rsf=matrix(1,n.t,length(idx.valid))
    if(has.rsf){
        L=as.matrix(L)
        if(!is.matrix(beta)) beta=matrix(beta,n.t,ncol(L),byrow=TRUE)
        lrsf=beta%*%t(L[idx.valid,,drop=FALSE])
        rsf=exp(lrsf-apply(lrsf,1,max))
    }

    out=matrix(0,n.t,n.cell)
    if(is.null(tab)){
        w.k=as.vector(t(A)*pro.w)            ## subpopulation weights, k = kw + G.w*(r-1)
        R=dim(OU.proj$U)[3]
        for(w in seq_len(n.t)){
            U=matrix(OU.proj$U[w,,],ncol=R)
            V=matrix(OU.proj$V[w,sel,],ncol=R)
            Z=drop(U%*%crossprod(V,rsf[w,]))
            out[w,idx.valid]=rsf[w,]*drop(V%*%crossprod(U,w.k/Z))
        }
    }else{
        for(kw in seq_len(G.w)){
            w.kw=A[,kw]*pro.w[kw]
            for(r in which(w.kw!=0)){
                V=matrix(tensor[kw,tab$ks[r],tab$ib1[r],tab$ib2[r],,idx.valid],n.t)*rsf
                out[,idx.valid]=out[,idx.valid]+w.kw[r]*V/rowSums(V)
            }
        }
    }
    out
}



#' Prepare eBird + telemetry quantities for OU joint inference
#'
#' For `move.model="OU"`, this is what [imm.joint.inf.prep()] dispatches
#' to (and [OU.RSF.joint.inf.prep()] builds on it). Builds the eBird
#' observation matrix, matched to the availability's grid (each week
#' normalized to sum to 1 over the valid cells, with a per-`(week,cell)`
#' validity mask), and the telemetry quantities for every bird-year: its
#' winter and summer component posterior probabilities (`z.w`, `z.s`, from
#' [OU.fit.pop()]), its MAP components, and the indices of the timing grid
#' values nearest its fitted `b1`, `b2`. Rows of `A` follow
#' [ou.row.index()].
#'
#' @param imm.combined output of [imm.combine()] (uses `ani.list`, and
#'   `weekly.crop.utm` for all weeks of eBird data)
#' @param OU.pop.fit output of [OU.fit.pop()]
#' @param OU.proj output of [imm.project.movement()] (`move.model="OU"`)
#'
#' @return A list:
#'   * `obs`, `obs.ok` - `n.t x n.cell` eBird data and validity mask
#'   * `bird.kw`, `bird.ks`, `bird.ib1`, `bird.ib2`, `bird.r` - each
#'     bird-year's MAP winter and summer component, timing indices, and row
#'     of `A`
#'   * `z.w`, `z.s` - each bird-year's winter and summer component
#'     probabilities
#'   * `pro.w` - the winter mixing proportions
#'   * `n.rows`, `G.w`, `G.s`, `n.b1`, `n.b2`
#'   * `idx.valid` - cells in the model (all in-bounds cells), and empty
#'     landcover fields (`L`, `L.sd`, `L.names`) so the same fitting code
#'     serves the OU and OU-RSF models
#' @examples
#' \dontrun{
#' OU.prep <- OU.joint.inf.prep(combined, OU.pop.fit, OU.proj)
#' }
#' @export
OU.joint.inf.prep=function(imm.combined,OU.pop.fit,OU.proj){
    rast.template=OU.proj$rast.template
    idx.oob=OU.proj$idx.oob
    t.vec=OU.proj$t.vec
    if(is.null(OU.proj$U)&&!identical(OU.proj$backend,"base"))
        stop("OU.proj must be the low-rank availability from imm.project.movement(), ",
             "or a torch-free one from OU.project.base()")

    weekly.utm=raster::crop(imm.combined$weekly.crop.utm,raster::extent(rast.template))
    if(!raster::compareRaster(weekly.utm,rast.template,stopiffalse=FALSE))
        stop("imm.combined$weekly.crop.utm does not align with OU.proj$rast.template")
    if(raster::nlayers(weekly.utm)!=length(t.vec))
        stop("the eBird data have ",raster::nlayers(weekly.utm)," weeks but the availability has ",
             length(t.vec)," times (OU.proj$t.vec); they must match, week for week")

    V=raster::values(weekly.utm)                 ## cell x week
    V.ok=!is.na(V)
    if(length(idx.oob)>0) V.ok[idx.oob,]=FALSE
    V[is.na(V)]=0
    week.sums=colSums(V*V.ok)
    V.norm=sweep(V,2,week.sums,"/")
    V.norm[!V.ok]=0
    obs=t(V.norm)
    obs.ok=t(V.ok)

    G.w=OU.proj$G.w; G.s=OU.proj$G.s; n.b1=OU.proj$n.b1; n.b2=OU.proj$n.b2
    ri=ou.row.index(G.s,n.b1,n.b2)

    fits=lapply(imm.combined$ani.list,function(a) a$OU.fit)[OU.pop.fit$idx.ok]
    b1.all=sapply(fits,function(f) f$b1)
    b2.all=sapply(fits,function(f) f$b2)
    bird.ib1=sapply(b1.all,function(v) which.min(abs(OU.proj$b1.vec-v)))
    bird.ib2=sapply(b2.all,function(v) which.min(abs(OU.proj$b2.vec-v)))
    bird.kw=OU.pop.fit$cluster.m1
    bird.ks=OU.pop.fit$cluster.m2
    bird.r=ri$row(bird.ks,bird.ib1,bird.ib2)

    list(obs=obs,obs.ok=obs.ok,bird.kw=bird.kw,bird.ks=bird.ks,bird.ib1=bird.ib1,bird.ib2=bird.ib2,
         bird.r=bird.r,z.w=OU.pop.fit$z.m1,z.s=OU.pop.fit$z.m2,pro.w=OU.pop.fit$gmm.winter$parameters$pro,
         n.rows=ri$n.rows,G.w=G.w,G.s=G.s,n.b1=n.b1,n.b2=n.b2,
         idx.valid=OU.proj$idx.in,L=matrix(0,raster::ncell(rast.template),0),L.sd=numeric(0),L.names=character(0))
}



#' Fit the OU population weight matrix A by maximum likelihood (torch)
#'
#' For `move.model="OU"`, this is what [imm.joint.mle()] dispatches to. It
#' is the OU-RSF fit ([OU.RSF.joint.mle()]) with no resource selection
#' (`rsf = 1`): it maximizes the eBird Gaussian likelihood (with the
#' variance profiled out) plus the telemetry likelihood of the bird-years'
#' (soft) component labels, over `A`. See [OU.RSF.joint.mle()] for the
#' details, arguments and return value.
#'
#' @param imm.prep output of [OU.joint.inf.prep()]
#' @param OU.proj output of [imm.project.movement()], or of
#'   [OU.project.base()] for the torch-free backend
#' @param OU.pop.fit not used by the torch backend (kept for compatibility;
#'   the winter mixing proportions are in `imm.prep`)
#' @param use.torch which backend to use. The default picks it from
#'   `OU.proj`: the low-rank availability from [imm.project.movement()]
#'   carries torch factors and is fitted with them, while one from
#'   [OU.project.base()] has none and goes to [OU.joint.mle.base()], which
#'   needs no torch at all. The two maximize the same objective.
#' @param ... passed to the chosen backend: [OU.RSF.joint.mle()] (e.g.
#'   `total.steps`, `tol`, `soft.labels`, `se.fit`, `device`) or
#'   [OU.joint.mle.base()] (e.g. `ebird.df`, `week.weights`, `maxit`, `qf`)
#'
#' @return As [OU.RSF.joint.mle()] (with no selection coefficients)
#' @examples
#' \dontrun{
#' OU.fit <- OU.joint.mle(OU.prep, OU.proj)
#' }
#' @export
OU.joint.mle=function(imm.prep,OU.proj,OU.pop.fit=NULL,use.torch=NULL,...){
    if(is.null(use.torch)) use.torch=!is.null(OU.proj$U)
    if(use.torch){
        if(is.null(OU.proj$U))
            stop("use.torch = TRUE needs the low-rank availability from ",
                 "imm.project.movement(); this OU.proj has none",call.=FALSE)
        return(OU.RSF.joint.mle(imm.prep,OU.proj,OU.pop.fit,fit.rsf=FALSE,...))
    }
    OU.joint.mle.base(imm.prep,OU.proj,OU.pop.fit,...)
}
