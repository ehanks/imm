## A torch-free path for the OU model (no resource selection).
##
## Why one is possible at all: without an RSF the fitted population surface is
## LINEAR in the subpopulation weights,
##
##     pi_t(c) = sum_k w_k zhat_{k,t,c},     w_k = eta^w_{k_w} a_{r,k_w},
##
## so the eBird sum of squares is a quadratic form in w:
##
##     RSS(w) = sum_t omega_t ( ss_t - 2 w' b_t + w' M_t w ),
##
## with ss_t a scalar, b_t a K-vector and M_t a K x K matrix, all free of the
## parameters. They are accumulated one week at a time and the availability
## tensor itself is never stored: K x K x W doubles instead of K x C x W. For
## the curlew vignette that is 8 MB rather than 190 MB, and the optimisation
## afterwards touches no raster at all.
##
## The telemetry term and the softmax parameterisation of A are exactly those
## of OU.RSF.joint.mle(), so the two fits target the same objective and can be
## compared directly. There is no approximation here: the low-rank
## factorisation that the torch path uses is not needed, so this route is if
## anything the more exact of the two.
##
## It does not extend to the OU-RSF model. With selection the surface is no
## longer linear in w -- each subpopulation is reweighted and renormalised
## separately -- so no fixed quadratic form exists and the tensor has to be
## carried through every iteration, which is what torch is there for.


#' Availability geometry for a torch-free OU fit
#'
#' The torch-free counterpart of [imm.project.movement()] for
#' `move.model = "OU"`. It records what the fit needs to rebuild each
#' subpopulation's distribution on demand -- the fitted mixtures, the movement
#' parameters, the migration-timing grid and the model grid -- rather than
#' precomputing and storing the availability tensor. Nothing is evaluated on
#' the raster here, so it is instant and tiny.
#'
#' The returned object carries the same fields the rest of the package reads
#' off an `imm.project.movement()` result (`rast.template`, `idx.in`,
#' `b1.vec`, `b2.vec`, `t.vec`, `delta.w`, `K`, `G.w`, `G.s`, `n.b1`,
#' `n.b2`), so [imm.joint.inf.prep()], [OU.RSF.forecast()],
#' [OU.RSF.backcast()] and [OU.RSF.connectivity()] all accept it unchanged.
#' What it does not carry is `U` and `V`, the low-rank factors, which is how
#' [OU.joint.mle()] tells the two backends apart.
#'
#' @param imm.combined output of [imm.fit.pop()], or `NULL` if `OU.pop.fit`
#'   is given directly
#' @param OU.pop.fit the population fit; defaults to
#'   `imm.combined$OU.pop.fit`
#' @param b1.vec,b2.vec,t.vec the spring-timing, fall-timing and week grids,
#'   as in [imm.project.movement()]
#' @param rast.template the model grid
#' @param idx.oob cells to treat as out of bounds
#' @param delta.w winter attractor persistence; defaults to
#'   `OU.pop.fit$delta.w`
#'
#' @return A list of class `"imm.proj.base"`; see Details for the fields.
#' @examples
#' \dontrun{
#' OU.proj <- OU.project.base(cc, b1.vec = b1.vec, b2.vec = b2.vec,
#'                            t.vec = t.vec, rast.template = rast.template,
#'                            idx.oob = idx.oob)
#' prep <- imm.joint.inf.prep(cc, OU.proj, move.model = "OU", OU.pop.fit = pf)
#' fit  <- OU.joint.mle(prep, OU.proj, pf)       # no torch anywhere
#' }
#' @export
OU.project.base=function(imm.combined=NULL,OU.pop.fit=NULL,b1.vec,b2.vec,t.vec,
                         rast.template,idx.oob=integer(0),delta.w=NULL){
    if(is.null(OU.pop.fit)) OU.pop.fit=imm.combined$OU.pop.fit
    if(is.null(OU.pop.fit)) stop("no OU.pop.fit given, and none found in imm.combined")
    if(is.null(delta.w)) delta.w=OU.pop.fit$delta.w
    if(is.null(delta.w)) stop("no delta.w given, and none in OU.pop.fit")
    gw=OU.pop.fit$gmm.winter; gs=OU.pop.fit$gmm.summer
    n.cell=raster::ncell(rast.template)
    idx.in=sort(setdiff(seq_len(n.cell),idx.oob))
    structure(list(U=NULL,V=NULL,backend="base",
                   gmm.winter=gw,gmm.summer=gs,
                   theta.w=OU.pop.fit$theta.by.wcluster,
                   sigma.w=OU.pop.fit$sigma.by.wcluster,
                   G.w=gw$G,G.s=gs$G,n.b1=length(b1.vec),n.b2=length(b2.vec),
                   K=gw$G*gs$G*length(b1.vec)*length(b2.vec),
                   b1.vec=b1.vec,b2.vec=b2.vec,t.vec=t.vec,delta.w=delta.w,
                   rast.template=rast.template,idx.oob=idx.oob,idx.in=idx.in),
              class="imm.proj.base")
}


## Each subpopulation's distribution on the model cells in one week, as a
##  K x C matrix, normalised over those cells exactly as the torch path
##  normalises it. Subpopulations are in ou.row.index() order, winter
##  component fastest, which is the order the weights are flattened in.
ou.avail.week=function(p,t,xy,sp){
    K=nrow(sp); C=nrow(xy)
    Z=matrix(0,K,C)
    gw=p$gmm.winter; gs=p$gmm.summer
    for(k in seq_len(K)){
        kw=sp$kw[k]; ks=sp$ks[k]
        d=ou.eq24.dist(t,p$b1.vec[sp$ib1[k]],p$b2.vec[sp$ib2[k]],
                       p$theta.w[kw],p$sigma.w[kw],
                       gw$parameters$mean[,kw],gw$parameters$variance$sigma[,,kw],
                       gs$parameters$mean[,ks],gs$parameters$variance$sigma[,,ks],
                       delta.w=p$delta.w)
        ld=dmvnorm2(xy,d$mean[1,],d$cov[,,1],log=TRUE)
        z=exp(ld-max(ld))
        s=sum(z)
        Z[k,]=if(s>0) z/s else 0
    }
    Z
}


## The quadratic form, one week at a time. ss, b and M are all the eBird term
##  ever needs; the tensor is built, used and dropped week by week.
ou.quadform=function(OU.proj,imm.prep,verbose=FALSE){
    idx.valid=imm.prep$idx.valid
    xy=raster::coordinates(OU.proj$rast.template)[idx.valid,,drop=FALSE]
    sp=ou.row.index(OU.proj$G.s,OU.proj$n.b1,OU.proj$n.b2,G.w=OU.proj$G.w)$subpops
    W=length(OU.proj$t.vec); K=nrow(sp)
    obs=imm.prep$obs[,idx.valid,drop=FALSE]
    ok=imm.prep$obs.ok[,idx.valid,drop=FALSE]*1
    ss=numeric(W); b=matrix(0,K,W); M=array(0,c(K,K,W)); n.ok=numeric(W)
    if(verbose) cat("building the availability quadratic form:")
    for(t in seq_len(W)){
        if(verbose&&t%%10==0) cat(" ",t)
        Z=ou.avail.week(OU.proj,OU.proj$t.vec[t],xy,sp)
        y=obs[t,]*ok[t,]
        Zm=sweep(Z,2,ok[t,],"*")          ## mask cells this week has no data for
        ss[t]=sum(y^2)
        b[,t]=Zm%*%y
        M[,,t]=tcrossprod(Zm)
        n.ok[t]=sum(ok[t,])
    }
    if(verbose) cat("\n")
    list(ss=ss,b=b,M=M,n.ok=n.ok,K=K,W=W,subpops=sp)
}


## A(u): the same baseline-last softmax the torch path uses, so the two
##  parameterise the columns of A identically.
ou.softmax=function(u,n.rows,G.w){
    U=rbind(matrix(u,n.rows-1,G.w),0)
    U=sweep(U,2,apply(U,2,max),"-")
    E=exp(U)
    sweep(E,2,colSums(E),"/")
}

## The telemetry term, soft labels and all, exactly as ou.rsf.pieces() has it:
##   lik_i = sum_kw z.w[i,kw] sum_ks z.s[i,ks] A[r(ks, b1_i, b2_i), kw]
ou.telem.parts=function(imm.prep){
    N=length(imm.prep$bird.kw)
    if(N==0) return(NULL)
    G.w=imm.prep$G.w; G.s=imm.prep$G.s
    zw=matrix(imm.prep$z.w,N); zs=matrix(imm.prep$z.s,N)
    ri=ou.row.index(G.s,imm.prep$n.b1,imm.prep$n.b2)
    rows=sapply(seq_len(G.s),function(ks) ri$row(ks,imm.prep$bird.ib1,imm.prep$bird.ib2))
    list(N=N,zw=zw,zs=zs,rows=matrix(rows,N,G.s))
}


#' Fit the OU model without torch
#'
#' The default backend for [OU.joint.mle()] when `OU.proj` comes from
#' [OU.project.base()]. It maximises the same penalised composite likelihood
#' the torch path does -- a profiled Gaussian eBird term down-weighted by
#' `ebird.df`, plus the soft-label telemetry term -- over the same
#' softmax-parameterised `A`, by L-BFGS-B with analytic gradients.
#'
#' It can do this because without an RSF the fitted surface is linear in the
#' subpopulation weights, so the eBird sum of squares is a quadratic form
#' whose coefficients do not depend on the parameters. They are accumulated
#' once, a week at a time, and the optimisation that follows never touches a
#' raster. See `OU.project.base()` for why the same trick does not work for
#' OU-RSF.
#'
#' @param imm.prep output of [imm.joint.inf.prep()] with `move.model = "OU"`
#' @param OU.proj output of [OU.project.base()]
#' @param OU.pop.fit the population fit (used only for `pro.w` if
#'   `imm.prep` lacks it)
#' @param ebird.df composite-likelihood weight `c` on the eBird term, as in
#'   [OU.RSF.joint.mle()]
#' @param holdout.weeks weeks to leave out of the fit
#' @param week.weights non-negative multiplicities for the weeks, for a
#'   moving-block bootstrap; cannot be combined with `holdout.weeks`
#' @param init.A starting value for every logit of `A`
#' @param maxit,factr,pgtol passed to `optim(method = "L-BFGS-B")`
#' @param qf a precomputed quadratic form, from a previous fit on the same
#'   data (see the `qf` element of the return value). Supplying it makes a
#'   refit -- a bootstrap replicate, say -- essentially free.
#' @param verbose report progress while the quadratic form is built
#'
#' @return A list shaped like [OU.RSF.joint.mle()]'s: `A.hat`, `tau2.hat`,
#'   `pop.fit`, `ll.ebird`, `ll.telem`, `rss`, `converged`, `n.steps.run`,
#'   plus `beta.hat` (`W x 0`, there being no selection) and `qf`, the
#'   quadratic form, to hand back for a refit.
#' @examples
#' \dontrun{
#' fit <- OU.joint.mle.base(prep, OU.proj, pf, ebird.df = 1e-3)
#' ## a bootstrap replicate, reusing the quadratic form
#' b <- OU.joint.mle.base(prep, OU.proj, pf, ebird.df = 1e-3,
#'                        week.weights = w, qf = fit$qf)
#' }
#' @export
OU.joint.mle.base=function(imm.prep,OU.proj,OU.pop.fit=NULL,ebird.df=1,
                           holdout.weeks=NULL,week.weights=NULL,init.A=0,
                           maxit=500,factr=1e7,pgtol=0,qf=NULL,verbose=FALSE){
    if(ncol(imm.prep$L)>0)
        stop("OU.joint.mle.base() fits the OU model only; imm.prep has ",
             ncol(imm.prep$L)," landcover covariates, so it is an OU-RSF prep. ",
             "Use OU.RSF.joint.mle(), which needs torch.",call.=FALSE)
    if(is.null(qf)) qf=ou.quadform(OU.proj,imm.prep,verbose=verbose)
    K=qf$K; W=qf$W
    n.rows=imm.prep$n.rows; G.w=imm.prep$G.w
    pro=if(!is.null(imm.prep$pro.w)) imm.prep$pro.w else
        OU.pop.fit$gmm.winter$parameters$pro
    if(K!=n.rows*G.w) stop("the availability has ",K," subpopulations but A is ",
                           n.rows," x ",G.w,call.=FALSE)

    ## week weights: 0/1 from holdout.weeks, or multiplicities for a bootstrap
    if(!is.null(week.weights)){
        if(!is.null(holdout.weeks))
            stop("give week.weights or holdout.weeks, not both",call.=FALSE)
        if(length(week.weights)!=W||any(week.weights<0)||!all(is.finite(week.weights)))
            stop("week.weights must be ",W," non-negative finite values",call.=FALSE)
        om=as.numeric(week.weights)
    }else{
        om=rep(1,W)
        if(length(holdout.weeks)>0) om[holdout.weeks]=0
    }
    N.train=sum(om*qf$n.ok)
    if(N.train<=0) stop("no eBird cells are left in the fit",call.=FALSE)

    ## the quadratic form at these week weights, collapsed over weeks once
    ss.w=sum(om*qf$ss)
    b.w=drop(qf$b%*%om)
    M.w=matrix(0,K,K)
    for(t in which(om>0)) M.w=M.w+om[t]*qf$M[,,t]

    tp=ou.telem.parts(imm.prep)

    ## k = kw + G.w * (r - 1): the subpopulation flattening ou.row.index()
    ##  defines and the availability rows are built in, so kidx[r, kw] is the
    ##  row of the quadratic form that the weight of (r, kw) belongs to.
    kidx=outer(seq_len(n.rows),seq_len(G.w),function(r,kw) kw+G.w*(r-1))
    stopifnot(all(sort(as.vector(kidx))==seq_len(K)))   ## a permutation of 1..K

    negll=function(u,grad=FALSE){
        A=ou.softmax(u,n.rows,G.w)
        w=numeric(K)
        w[kidx]=sweep(A,2,pro,"*")
        rss=ss.w-2*sum(w*b.w)+drop(crossprod(w,M.w%*%w))
        rss=max(rss,1e-300)
        ll.e=-0.5*N.train*(log(2*pi*rss/N.train)+1)
        ll.t=0; dA.t=matrix(0,n.rows,G.w)
        if(!is.null(tp)){
            lik=numeric(tp$N)
            for(ks in seq_len(imm.prep$G.s))
                lik=lik+rowSums(sweep(A[tp$rows[,ks],,drop=FALSE],1,tp$zs[,ks],"*")*tp$zw)
            lik=pmax(lik,1e-30)
            ll.t=sum(log(lik))
            if(grad)
                for(ks in seq_len(imm.prep$G.s)){
                    cf=(tp$zs[,ks]/lik)
                    for(kw in seq_len(G.w)){
                        g=cf*tp$zw[,kw]
                        dA.t[,kw]=dA.t[,kw]+as.vector(tapply(g,factor(tp$rows[,ks],
                                                    levels=seq_len(n.rows)),sum,default=0))
                    }
                }
        }
        val=-(ebird.df*ll.e+ll.t)
        if(!grad) return(val)
        drss.dw=-2*b.w+2*drop(M.w%*%w)
        dll.e.dw=(-0.5*N.train/rss)*drss.dw
        dA=matrix(dll.e.dw[kidx],n.rows,G.w)*ebird.df
        dA=sweep(dA,2,pro,"*")+dA.t
        ## softmax chain rule, column by column, baseline row last
        dU=matrix(0,n.rows,G.w)
        for(kw in seq_len(G.w))
            dU[,kw]=A[,kw]*(dA[,kw]-sum(A[,kw]*dA[,kw]))
        attr(val,"gradient")=-as.vector(dU[-n.rows,,drop=FALSE])
        val
    }

    u0=rep(init.A,(n.rows-1)*G.w)
    opt=stats::optim(u0, fn=function(u) as.numeric(negll(u)),
                     gr=function(u) attr(negll(u,grad=TRUE),"gradient"),
                     method="L-BFGS-B",
                     control=list(maxit=maxit,factr=factr,pgtol=pgtol))

    A=ou.softmax(opt$par,n.rows,G.w)
    w=numeric(K); w[kidx]=sweep(A,2,pro,"*")
    rss=max(ss.w-2*sum(w*b.w)+drop(crossprod(w,M.w%*%w)),1e-300)
    ll.e=-0.5*N.train*(log(2*pi*rss/N.train)+1)
    lik=numeric(max(1,if(is.null(tp)) 1 else tp$N)); ll.t=0
    if(!is.null(tp)){
        lik=numeric(tp$N)
        for(ks in seq_len(imm.prep$G.s))
            lik=lik+rowSums(sweep(A[tp$rows[,ks],,drop=FALSE],1,tp$zs[,ks],"*")*tp$zw)
        ll.t=sum(log(pmax(lik,1e-30)))
    }
    list(A.hat=A,tau2.hat=rss/N.train,rss=rss,
         ll.ebird=ll.e,ll.telem=ll.t,
         beta.hat=matrix(0,W,0),beta.hat.raw=matrix(0,W,0),
         alpha.hat=matrix(0,0,0),
         converged=opt$convergence==0,diverged=!is.finite(opt$value),
         n.steps.run=if(is.null(opt$counts[["function"]])) NA_integer_ else
             opt$counts[["function"]],
         message=opt$message,lambda.s=0,lambda.r=0,
         w=w,qf=qf,backend="base")
}


#' Fitted population surface from a torch-free OU fit
#'
#' Rebuilds `pop.fit` for the weeks asked for. The torch path returns the
#' whole `W x n.cell` surface with the fit; the base path does not keep the
#' availability tensor, so the surface is recomputed on request -- which is
#' cheap, and usually only a handful of weeks are wanted.
#'
#' @param fit output of [OU.joint.mle.base()]
#' @param OU.proj output of [OU.project.base()]
#' @param imm.prep output of [imm.joint.inf.prep()]
#' @param weeks which weeks (indices into `OU.proj$t.vec`); default all
#'
#' @return A `length(weeks) x ncell(rast.template)` matrix, zero outside the
#'   model cells
#' @examples
#' \dontrun{
#' pop <- OU.pop.surface(fit, OU.proj, prep, weeks = c(3, 15, 24, 32))
#' }
#' @export
OU.pop.surface=function(fit,OU.proj,imm.prep,weeks=NULL){
    if(is.null(weeks)) weeks=seq_along(OU.proj$t.vec)
    idx.valid=imm.prep$idx.valid
    xy=raster::coordinates(OU.proj$rast.template)[idx.valid,,drop=FALSE]
    sp=ou.row.index(OU.proj$G.s,OU.proj$n.b1,OU.proj$n.b2,G.w=OU.proj$G.w)$subpops
    out=matrix(0,length(weeks),raster::ncell(OU.proj$rast.template))
    for(i in seq_along(weeks)){
        Z=ou.avail.week(OU.proj,OU.proj$t.vec[weeks[i]],xy,sp)
        out[i,idx.valid]=drop(crossprod(Z,fit$w))
    }
    out
}
