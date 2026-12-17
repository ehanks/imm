#' Prepare loglinear-model quantities for joint inference
#'
#' Builds the quantities needed for joint inference, from the combined
#' telemetry/eBird data and the projected movement distributions.
#'
#' For `move.model="nimm"`, the eBird part of the likelihood is a linear
#' regression of the eBird surface `s` (every in-bounds cell of weeks
#' 2, 3, ...) on the projected distributions, `s ~ N(Q.star b, tau2 I)`, with
#' `b` the cluster probabilities of the first `n.clust - 1` clusters at the
#' spline basis functions (the last cluster is the baseline, so its
#' contribution is subtracted from `s`). Its residual sum of squares depends
#' on the data only through the small Gram quantities
#' \deqn{\mathrm{RSS}(b)=s's-2b'(Q'_\star s)+b'(Q'_\star Q_\star)b,}
#' so those are accumulated week by week from `PHD` and the large design
#' matrix `Q.star` (rows = cells x weeks) is never formed. The likelihood
#' then costs the same no matter how many cells and weeks there are.
#'
#' Along the way, the following are computed, or grabbed from the inputs:
#' * `R` - raster for prediction (one layer per week to predict)
#' * `idx.nonzero` - index of cells with population mass at the start
#' * `idx.oob` - index of "out of bounds" raster cells in `R`
#' * `PHD` - array of dim (# starting cells, # of clusters, # of cells in
#'   `R`, # of weeks to predict)
#' * `Psi.rast` - matrix mapping spline basis functions to starting raster
#'   cells
#' * `cells.jan1` - vector of raster cell locations for animals on Jan 1,
#'   compiled from `imm.combined$ani.list[[i]]$cell.strt` for every
#'   animal
#' * `n.clust` - number of movement clusters
#' * `n.basis` - number of spatial spline basis functions
#'
#' @param imm.combined list output of [imm.combine()]/[imm.fit.move()]/
#'   [imm.fit.pop()] (uses `weekly.crop.utm`, `idx.oob.utm`, `ani.list`)
#' @param imm.proj the projected movement model: the output of
#'   [imm.project.movement()] for the same `move.model` (for `"nimm"`, uses
#'   `idx.nonzero`, `PHD`, `Psi`)
#' @param move.model (required) `"nimm"` (as described here), `"OU"` (see
#'   [OU.joint.inf.prep()]) or `"OU-RSF"` (see [OU.RSF.joint.inf.prep()])
#' @param OU.pop.fit `"OU"`/`"OU-RSF"` only: the output of [OU.fit.pop()];
#'   if `NULL`, `imm.combined$OU.pop.fit` is used
#' @param OU.proj deprecated alias for `imm.proj`
#' @param landcover,n.basis,ref.layer,period only used when
#'   `move.model="OU-RSF"`: the landcover raster, the number of cyclic
#'   spline basis functions for the time-varying selection coefficients
#'   (default 8), the landcover layer used as the reference class (required,
#'   no default), and the period (days) of the cyclic spline; passed straight
#'   through to [OU.RSF.joint.inf.prep()]
#' @param ... further arguments passed to [OU.RSF.joint.inf.prep()] (e.g.
#'   `min.cover`)
#'
#' @return A list:
#'   * `QtQ` - `Q.star'Q.star`, `(n.clust-1)*n.basis` square; rows/columns
#'     ordered cluster-major (all basis functions of cluster 1, then of
#'     cluster 2, ...), i.e. `as.vector(beta[, 1:(n.clust-1)])`
#'   * `Qts` - `Q.star's`, in the same order
#'   * `sts` - `s's`; `N` - the number of eBird values (cells x weeks)
#'   * `n.basis`, `n.clust`
#'   * `G` - matrix mapping spline basis coefficients to the movement-
#'     cluster probabilities at each telemetered animal's starting cell
#'   * `idx.telem.ok` - indices (into the original animal list) of animals
#'     kept in `G` (animals whose starting cell has zero week-1 eBird
#'     population are dropped; see Details)
#'
#'   (for `move.model="OU"`, see [OU.joint.inf.prep()]'s return value
#'   instead; for `move.model="OU-RSF"`, see [OU.RSF.joint.inf.prep()]'s)
#' @examples
#' \dontrun{
#' ## needs the full combined object and an imm.project.clust() fit;
#' ##  see vignette("nimm-example")
#' nimm.prep <- imm.joint.inf.prep(combined, nimm.proj, move.model = "nimm")
#' }
#' @export
imm.joint.inf.prep=function(imm.combined,imm.proj=NULL,move.model,OU.pop.fit=NULL,OU.proj=NULL,
                            landcover=NULL,n.basis=8,ref.layer,period=365,...){
    if(missing(move.model)) move.model=NULL
    check.move.model(move.model,c("nimm","OU","OU-RSF"))
    if(!is.null(OU.proj)){
        warning("OU.proj is deprecated; pass the projection as the second argument (imm.proj)",call.=FALSE)
        if(is.null(imm.proj)) imm.proj=OU.proj
    }
    if(move.model %in% c("OU","OU-RSF")){
        if(is.null(imm.proj)) stop("imm.proj (the output of imm.project.movement()) is required")
        if(is.null(OU.pop.fit)) OU.pop.fit=imm.combined$OU.pop.fit
        if(is.null(OU.pop.fit)) stop("no OU.pop.fit given, and none found in imm.combined (run imm.fit.pop() first)")
    }
    if(move.model=="OU"){
        return(OU.joint.inf.prep(imm.combined,OU.pop.fit,imm.proj))
    }
    if(move.model=="OU-RSF"){
        if(missing(ref.layer)) stop("move.model='OU-RSF' needs ref.layer: the name of the landcover layer to use as the reference class (or NULL to keep every layer)")
        return(OU.RSF.joint.inf.prep(imm.combined,OU.pop.fit,imm.proj,landcover=landcover,
                                     n.basis=n.basis,ref.layer=ref.layer,period=period,...))
    }
    R=imm.combined$weekly.crop.utm
    idx.oob=imm.combined$idx.oob.utm
    cells.jan1=sapply(imm.combined$ani.list,function(b) b$cell.strt)
    ##
    idx.nonzero=imm.proj$idx.nonzero
    PHD=imm.proj$PHD
    Psi.rast=imm.proj$Psi
    ##
    n.clust=dim(PHD)[2]
    n.basis=ncol(Psi.rast)
    ##
    V=values(R)
    ## idx.oob only flags cells that are NA in every week; some in-bounds
    ##  cells are still NA in individual weeks (e.g. from reprojection edge
    ##  effects), so without this they'd leak NAs into sd.tilde/sd.minus.QM
    V[is.na(V)]=0
    ## R's raw values are "proportion of the GLOBAL eBird population",
    ##  restricted to this cropped region (so they sum to <<1 per week over
    ##  the crop). PHD (and hence Q/mn below) was built in imm.project.clust
    ##  from the SAME raster renormalized so each week sums to 1 over the
    ##  crop - i.e. "proportion of the REGIONAL population". Without
    ##  renormalizing here too, sd.tilde and mn are on different scales
    ##  (off by the week's total, ~40-130x in practice), which creates a
    ##  large structural residual that can destabilize the optimizer.
    week.sums=colSums(V)
    V=t(t(V)/week.sums)
    keep=if(length(idx.oob)>0) seq_len(nrow(V))[-idx.oob] else seq_len(nrow(V))
    ## Gram quantities of the full design matrix Q (one column per (basis
    ##  function, cluster), cluster-major; one row per (cell, week)),
    ##  accumulated a week at a time. eBird week t is matched to PHD's
    ##  time t-1 (week 1 is the starting distribution).
    p=n.basis*n.clust
    QtQ.full=matrix(0,p,p); Qts.full=numeric(p); sts=0; N=0
    for(t in 2:ncol(V)){
        s=V[keep,t]
        Qt=matrix(PHD[,,keep,t-1],p,length(keep))       ## p x cells: row b+n.basis*(m-1)
        QtQ.full=QtQ.full+tcrossprod(Qt)
        Qts.full=Qts.full+drop(Qt%*%s)
        sts=sts+sum(s^2)
        N=N+length(s)
    }
    ## Baseline (last) cluster: its probabilities are 1 minus the others',
    ##  so Q b.full = Q C b + Q c0, with b the first n.clust-1 clusters'
    ##  probabilities. Q.star = Q C, and the response is s - Q c0.
    p1=n.basis*(n.clust-1)
    C=matrix(0,p,p1)
    for(m in seq_len(n.clust-1)){
        C[n.basis*(m-1)+seq_len(n.basis),n.basis*(m-1)+seq_len(n.basis)]=diag(n.basis)
        C[n.basis*(n.clust-1)+seq_len(n.basis),n.basis*(m-1)+seq_len(n.basis)]=-diag(n.basis)
    }
    c0=c(rep(0,p1),rep(1,n.basis))
    QtQ.c0=drop(QtQ.full%*%c0)
    QtQ=crossprod(C,QtQ.full%*%C)
    QtQ=(QtQ+t(QtQ))/2
    Qts=drop(crossprod(C,Qts.full-QtQ.c0))
    sts=sts-2*sum(c0*Qts.full)+sum(c0*QtQ.c0)
    ##
    ## data object for Jan 1 locations
    idx.telem=rep(NA,length(cells.jan1))
    for(i in 1:length(idx.telem)){
        iii=which(idx.nonzero==cells.jan1[i])
        if(length(iii)>0){
            idx.telem[i]=iii #
        }
    }
    ## An animal's starting cell can be in-bounds but still not in
    ##  idx.nonzero (zero week-1 eBird population there), leaving no match.
    ##  Keeping such an animal would give it an all-NA row of G, which is
    ##  disastrous downstream (e.g. in torch: NaN rows of G poison the
    ##  gradient of the *whole* shared beta matrix via G%*%beta, even when
    ##  the corresponding loss term is otherwise correctly masked out) - so
    ##  drop these animals from G and report which ones were kept, so the
    ##  caller can subset any other per-animal vectors (e.g. clust.assign)
    ##  to match.
    idx.telem.ok=which(!is.na(idx.telem))
    if(length(idx.telem.ok)<length(idx.telem)){
        cat(length(idx.telem)-length(idx.telem.ok)," of ",length(idx.telem),
            " animals' starting cells have zero week-1 eBird population",
            " (not in idx.nonzero) and are dropped from G\n")
    }
    G=Psi.rast[idx.telem[idx.telem.ok],,drop=FALSE]
    ## G%*%beta = (animals x n.clust) cluster probabilities at each kept
    ##  animal's starting location
    list(QtQ=QtQ,Qts=Qts,sts=sts,N=N,n.basis=n.basis,n.clust=n.clust,G=G,idx.telem.ok=idx.telem.ok)
}



#' Fit the joint telemetry/eBird loglinear movement model by maximum likelihood
#'
#' Fits the joint (eBird + telemetry) loglinear movement model by maximum
#' likelihood. For `move.model="nimm"` this is plain R (no \pkg{torch}, no
#' GPU); `"OU"`/`"OU-RSF"` dispatch to [OU.RSF.joint.mle()].
#'
#' **Model (`"nimm"`).** `beta` (`n.basis x n.clust`) gives each spline
#' basis function's movement-cluster probabilities; each row is a softmax of
#' `n.clust - 1` unconstrained logits `A` (the last cluster is the
#' baseline). The log-likelihood is
#' * eBird: `s ~ N(Q.star b, tau2 I)`, with `b = as.vector(beta[, -n.clust])`,
#'   whose residual sum of squares is computed from the Gram quantities in
#'   `imm.prep` (see [imm.joint.inf.prep()]); and
#' * telemetry: `sum(log((G %*% beta)[i, clust.assign[i]]))`.
#'
#' `tau2` is profiled out (`tau2.hat = RSS/N`), so the optimization is over
#' `A` only.
#'
#' **Optimization.** `total.steps` Adam steps (with optional decoupled
#' weight decay, as AdamW), then, if `polish = TRUE`, L-BFGS-B
#' ([stats::optim()]) from the Adam solution. Adam is used first because many
#' cluster probabilities sit at (or near) 0 or 1, i.e. their logits are
#' heading to infinity; quasi-Newton methods started cold stall in that
#' flat, badly conditioned region, while Adam's normalized steps keep
#' moving. The polish then finishes the job precisely. Each step costs
#' `O(((n.clust-1) n.basis)^2)`, independent of the number of cells and
#' weeks.
#'
#' **Standard errors** (`se.fit = TRUE`): the Hessian of the negative
#' log-likelihood in `(log tau2, A)` at the MLE (central differences of the
#' analytic gradient) is inverted (the Moore-Penrose pseudoinverse if it is
#' singular, e.g. for a basis function with no support in the data, whose
#' standard errors are then ~0), and propagated to `tau2.hat` and
#' `beta.hat` by the delta method.
#'
#' @param imm.prep list output of [imm.joint.inf.prep()] (for `"nimm"`:
#'   uses `QtQ`, `Qts`, `sts`, `N`, `n.basis`, `n.clust`, `G`,
#'   `idx.telem.ok`)
#' @param clust.assign movement-cluster assignment for every animal in
#'   `imm.combined$ani.list` (e.g. from `imm.fit.pop()`'s
#'   `nimm.pop.fit$clust.assign`); this function subsets it to the animals
#'   kept in `imm.prep$G` via `imm.prep$idx.telem.ok`. Not used
#'   when `move.model="OU"`.
#' @param n.clust number of movement clusters (optional; taken from
#'   `imm.prep`, and checked against it if given). Not used when
#'   `move.model="OU"`.
#' @param lr,weight.decay,total.steps Adam(W) settings. `weight.decay`
#'   shrinks the logits towards 0 at every step (a regularizer, not part of
#'   the likelihood; default 0). For `"OU"`/`"OU-RSF"`, weight decay is
#'   always 0 and `total.steps` (if not given) is [OU.RSF.joint.mle()]'s
#'   default maximum.
#' @param init.log.tau2 not used (`tau2` is profiled out); kept for
#'   compatibility
#' @param init.A starting value for every logit of `A`
#' @param polish `"nimm"` only: if `TRUE`, finish with L-BFGS-B from the
#'   Adam solution (kept only if it improves the likelihood). The polish
#'   maximizes the likelihood itself, so with `weight.decay > 0` it removes
#'   the shrinkage; use `polish = FALSE` to keep it.
#' @param se.fit if `TRUE`, approximate standard errors (see Details). For
#'   `"OU"`/`"OU-RSF"`, see [OU.RSF.joint.mle()].
#' @param device `"OU"`/`"OU-RSF"` only: torch device; if `NULL`, uses cuda
#'   when available
#' @param print.every print the loss every this many Adam steps (0 = never)
#' @param move.model (required) `"nimm"` (as described here), `"OU"` (see
#'   [OU.joint.mle()]) or `"OU-RSF"` (see [OU.RSF.joint.mle()])
#' @param OU.proj `"OU"`/`"OU-RSF"` only: the output of
#'   [imm.project.movement()]
#' @param OU.pop.fit not used (kept for compatibility)
#' @param ... `"OU"`/`"OU-RSF"` only: further arguments passed to
#'   [OU.RSF.joint.mle()] (e.g. `lambda.s`, `lambda.r`, `init.fit`,
#'   `holdout.weeks`, `tol`, `soft.labels`)
#'
#' @return A list:
#'   * `tau2.hat`, `beta.hat` - parameter estimates (`beta.hat` is
#'     `n.basis x n.clust`, columns = clusters, last column is the
#'     baseline/remainder)
#'   * `se.tau2`, `se.beta.hat` - approximate standard errors (`NULL`
#'     unless `se.fit = TRUE`; `se.beta.hat` has the same shape as
#'     `beta.hat`)
#'   * `theta` - `c(log(tau2.hat), as.vector(A))`, with `A` the
#'     `n.basis x (n.clust-1)` logits (column-major)
#'   * `nll`, `ll.ebird`, `ll.telem` - the negative log-likelihood at the
#'     MLE and its two parts
#'   * `lost_history`, `n.steps.run` - the negative log-likelihood at every
#'     Adam step actually run (for plotting outside this function)
#'   * `polish` - the L-BFGS-B result (`value`, `convergence`, `message`,
#'     `counts`, `improved`), or `NULL`
#'
#'   (for `move.model="OU"`/`"OU-RSF"`, see [OU.RSF.joint.mle()]'s return value instead)
#' @examples
#' \dontrun{
#' ## needs the full nimm.prep object; see vignette("nimm-example")
#' nimm.fit <- imm.joint.mle(nimm.prep, clust.assign = clust.assign, move.model = "nimm")
#' }
#' @export
imm.joint.mle=function(imm.prep,clust.assign=NULL,n.clust=NULL,lr=0.1,weight.decay=0,
                       total.steps=8000,init.log.tau2=NULL,init.A=1,polish=TRUE,
                       se.fit=FALSE,device=NULL,print.every=10,
                       move.model,OU.proj=NULL,OU.pop.fit=NULL,...){
    if(missing(move.model)) move.model=NULL
    check.move.model(move.model,c("nimm","OU","OU-RSF"))
    if(move.model %in% c("OU","OU-RSF")){
        if(is.null(OU.proj)) stop("OU.proj (the output of imm.project.movement()) is required")
        args=list(imm.prep,OU.proj,OU.pop.fit,lr=lr,se.fit=se.fit,device=device,
                  print.every=if(missing(print.every)) 0 else print.every,...)
        if(!missing(total.steps)) args$total.steps=total.steps
        if(!missing(init.A)) args$init.A=init.A
        if(move.model=="OU") args$fit.rsf=FALSE
        return(do.call(OU.RSF.joint.mle,args))
    }
    if(is.null(imm.prep$QtQ))
        stop("imm.prep has no Gram quantities (QtQ); it is from an older version of imm.joint.inf.prep() - rerun it")
    nb=imm.prep$n.basis; M=imm.prep$n.clust
    if(!is.null(n.clust)&&n.clust!=M) stop("n.clust = ",n.clust," but imm.prep has ",M," clusters")
    if(M<2) stop("need at least 2 movement clusters")
    if(is.null(clust.assign)) stop("clust.assign is required for move.model='nimm'")
    cl=clust.assign[imm.prep$idx.telem.ok]
    N=imm.prep$N
    obj=nimm.objective(imm.prep$QtQ,imm.prep$Qts,imm.prep$sts,N,imm.prep$G,cl,nb,M)

    ## Adam(W)
    a=rep(init.A,nb*(M-1))
    m1=v1=numeric(length(a)); b1=0.9; b2=0.999
    lost_history=numeric(total.steps)
    n.steps.run=0
    for(step in seq_len(total.steps)){
        fg=obj$fg(a)
        lost_history[step]=fg$f
        n.steps.run=step
        if(!is.finite(fg$f)) break
        if(print.every>0&&step%%print.every==0) cat(paste0("Step: ",step," | Loss: ",fg$f),"\n")
        a=a*(1-lr*weight.decay)
        m1=b1*m1+(1-b1)*fg$g
        v1=b2*v1+(1-b2)*fg$g^2
        a=a-lr*(m1/(1-b1^step))/(sqrt(v1/(1-b2^step))+1e-8)
    }
    lost_history=lost_history[seq_len(n.steps.run)]

    ## L-BFGS-B polish
    polish.out=NULL
    if(polish){
        f.adam=obj$f(a)
        o=stats::optim(a,obj$f,obj$g,method="L-BFGS-B",control=list(maxit=10000,factr=10,lmm=20))
        improved=is.finite(o$value)&&o$value<f.adam
        if(improved) a=o$par
        polish.out=list(value=o$value,convergence=o$convergence,message=o$message,counts=o$counts,
                        improved=improved)
    }

    pc=obj$pieces(a,grad=FALSE)
    tau2.hat=pc$rss/N
    beta.hat=pc$B
    ll.ebird=-N/2*(log(2*pi*tau2.hat)+1)
    theta=c(log(tau2.hat),a)

    se.tau2=NULL
    se.beta.hat=NULL
    if(se.fit){
        cat("Approximating standard errors (Hessian + delta method)\n")
        ## gradient of the full (tau2 not profiled) negative log-likelihood
        ##  in (log tau2, A)
        g.full=function(th){
            tau2=exp(th[1]); p=obj$pieces(th[-1])
            c(-p$rss/(2*tau2)+N/2,p$g.rss/(2*tau2)-p$g.telem)
        }
        p=length(theta)
        H=matrix(0,p,p)
        for(i in seq_len(p)){
            h=1e-5*max(1,abs(theta[i]))
            e=replace(numeric(p),i,h)
            H[i,]=(g.full(theta+e)-g.full(theta-e))/(2*h)
        }
        H=(H+t(H))/2
        ## H can be singular - e.g. a tensor-product spline basis function
        ##  with no support in either the eBird data or G is unidentified
        ##  (all-zero row/column) - so fall back to the Moore-Penrose
        ##  pseudoinverse, which gives ~0 variance in those directions
        Cov.theta=tryCatch(solve(H),error=function(e) NULL)
        if(is.null(Cov.theta)){
            cat("Observed information (Hessian) is singular - some parameters",
                "are not identified by the data (e.g. a basis function with no",
                "support in the observations). Falling back to the",
                "Moore-Penrose pseudoinverse (MASS::ginv); standard errors for",
                "unidentified parameters will be ~0, not NA.\n")
            Cov.theta=MASS::ginv(H)
        }
        ## delta method; clip at 0 (a pseudo-inverse can leave tiny negative
        ##  variances from rounding)
        se.tau2=tau2.hat*sqrt(max(Cov.theta[1,1],0))
        se.beta.hat=matrix(0,nb,M)
        for(i in seq_len(nb)){
            idx=1+i+nb*(seq_len(M-1)-1)                 ## logits of basis function i
            Bi=beta.hat[i,]
            J=-outer(Bi,Bi[-M])                         ## d beta[i,m] / d A[i,j]
            J[cbind(seq_len(M-1),seq_len(M-1))]=J[cbind(seq_len(M-1),seq_len(M-1))]+Bi[-M]
            V=J%*%Cov.theta[idx,idx,drop=FALSE]%*%t(J)
            se.beta.hat[i,]=sqrt(pmax(diag(V),0))
        }
    }

    list(tau2.hat=tau2.hat,beta.hat=beta.hat,se.tau2=se.tau2,se.beta.hat=se.beta.hat,
         theta=theta,nll=-(ll.ebird+pc$ll.telem),ll.ebird=ll.ebird,ll.telem=pc$ll.telem,
         lost_history=lost_history,n.steps.run=n.steps.run,polish=polish.out)
}



## The nimm negative log-likelihood (tau2 profiled out) and its analytic
##  gradient, as functions of the logits a = as.vector(A), A n.basis x
##  (n.clust-1) (column-major, matching the order of QtQ/Qts).
##  pieces(a) also returns the gradients of the RSS and of the telemetry
##  log-likelihood separately (used for the standard errors).
nimm.objective=function(QtQ,Qts,sts,N,G,cl,nb,M){
    tel=cbind(seq_along(cl),cl)
    ## telemetry: d p_i / d beta[,m] = G[i,] * ([cl_i == m] - [cl_i == M])
    W.sign=matrix(sapply(seq_len(M-1),function(m) (cl==m)-(cl==M)),length(cl),M-1)
    pieces=function(a,grad=TRUE){
        A=matrix(a,nb,M-1)
        mx=pmax(apply(A,1,max),0)                     ## stable softmax with baseline
        e=exp(A-mx); eb=exp(-mx); den=eb+rowSums(e)
        B=e/den
        b=as.vector(B)
        Hb=drop(QtQ%*%b)
        rss=sts-2*sum(Qts*b)+sum(b*Hb)
        pn=(G%*%cbind(B,eb/den))[tel]
        out=list(rss=rss,ll.telem=sum(log(pn)),B=cbind(B,eb/den))
        if(grad){
            chain=function(gB) as.vector(B*(gB-rowSums(gB*B)))   ## through the softmax
            out$g.rss=chain(matrix(2*(Hb-Qts),nb,M-1))
            out$g.telem=chain(crossprod(G,W.sign/pn))
        }
        out
    }
    nll=function(p) if(p$rss>0) N/2*(log(2*pi*p$rss/N)+1)-p$ll.telem else Inf
    f=function(a) nll(pieces(a,grad=FALSE))
    g=function(a){ p=pieces(a); N/(2*p$rss)*p$g.rss-p$g.telem }
    fg=function(a){ p=pieces(a); list(f=nll(p),g=N/(2*p$rss)*p$g.rss-p$g.telem) }
    list(pieces=pieces,f=f,g=g,fg=fg)
}
