## OU-RSF: the time-varying OU population model (ou-movement.R) with its
##  precomputed subpopulation distributions treated as AVAILABILITY and
##  reweighted by a resource selection function of landcover, as the
##  "OU-RSF" move.model option. Everything up to and including
##  imm.project.movement() is shared with move.model="OU"; only the joint
##  inference step (imm.joint.inf.prep/imm.joint.mle) differs.
##
##  Notation used throughout (matching vignette("OU-RSF-mallard")):
##   T[kw,r,t,c]  availability: the eq. 24 distributions, stored per week as
##                low-rank factors T_t ~= U_t V_t^T (ou.eq24.lowrank)
##   L[c,j]       landcover covariate j in grid cell c (standardized)
##   beta[t,j]    selection coefficient, beta_j(t) = sum_m B[t,m]*alpha[j,m]
##   rsf[t,c]     exp(sum_j L[c,j]*beta[t,j])
##   V[kw,r,t,c]  T*rsf / sum_c(T*rsf)   ("used" distribution)
##   Pi[t,c]      sum_kw eta[kw] sum_r A[r,kw] V[kw,r,t,c]



#' Cyclic cubic spline basis in time, with its smoothing penalty
#'
#' Builds a cyclic cubic regression spline basis (`mgcv`'s `bs="cc"`) in
#' day-of-year, with `n.basis` basis functions and evenly spaced knots, so
#' that any function in its span is smooth and satisfies
#' `f(t) = f(t + period)`. Time is rescaled to `u = (t mod period)/period`
#' in `[0,1)` before the basis is built, so the penalty matrix does not
#' depend on the units of `t`.
#'
#' @param t times (days) to evaluate the basis at
#' @param n.basis number of basis functions
#' @param period period of the cycle, in the units of `t`
#'
#' @return A list:
#'   * `B` - `length(t) x n.basis` basis matrix (rows sum to 1)
#'   * `S` - `n.basis x n.basis` penalty matrix: for coefficients `a`,
#'     `t(a) %*% S %*% a` is the integral over one period of the squared
#'     second derivative (with respect to `u`) of the spline. Its only
#'     null vector is the constant.
#'   * `w` - length-`n.basis` weights such that `sum(w*a)` is the mean of
#'     the spline over one period
#'   * `n.basis`, `period`, `sm` (the `mgcv` smooth object, used by
#'     [cyclic.basis.predict()])
#' @examples
#' cb <- cyclic.basis(t = seq(4, 361, by = 7), n.basis = 8)
#' dim(cb$B)
#' range(rowSums(cb$B))
#' ## a constant is unpenalized
#' drop(t(rep(1, 8)) %*% cb$S %*% rep(1, 8))
#' @export
cyclic.basis=function(t,n.basis=8,period=365){
    if(n.basis<3) stop("n.basis must be at least 3 for a cyclic cubic spline")
    u=(t%%period)/period
    ## a cyclic cubic regression spline with k knots has k-1 basis functions
    sm=mgcv::smoothCon(mgcv::s(u,bs="cc",k=n.basis+1),data=data.frame(u=u),
                       knots=list(u=seq(0,1,length.out=n.basis+1)))[[1]]
    u.fine=seq(0,1,length.out=2001)[-2001]
    w=colMeans(mgcv::PredictMat(sm,data.frame(u=u.fine)))
    list(B=sm$X,S=sm$S[[1]],w=w,n.basis=n.basis,period=period,sm=sm)
}



#' Evaluate a cyclic spline basis at new times
#'
#' @param basis output of [cyclic.basis()]
#' @param t times (days) to evaluate the basis at
#' @return `length(t) x basis$n.basis` basis matrix
#' @examples
#' cb <- cyclic.basis(t = seq(4, 361, by = 7), n.basis = 8)
#' B.daily <- cyclic.basis.predict(cb, 1:365)
#' dim(B.daily)
#' @export
cyclic.basis.predict=function(basis,t){
    u=(t%%basis$period)/basis$period
    mgcv::PredictMat(basis$sm,data.frame(u=u))
}



#' Put a fine landcover raster onto a (coarser) model grid
#'
#' Averages every layer of a fine-resolution landcover raster over each
#' cell of a coarser model grid, with terra's area-weighted averaging
#' (`terra::project(..., method = "average")`), which also handles a
#' landcover raster in a different coordinate system. For fractional
#' landcover layers (each the fraction of a fine cell in one class), the
#' result is the fraction of each model grid cell in that class. A fine
#' cell missing any layer is excluded from every layer.
#'
#' A model grid cell's coverage is the number of fine cells with complete
#' landcover inside it, relative to the number expected (the larger of the
#' number of fine cells of any kind inside it and the median of that number
#' over all grid cells with any), both counted with
#' `terra::project(..., method = "sum")`. Grid cells with coverage below
#' `min.cover` are returned as `NA`.
#'
#' @param landcover a multi-layer landcover raster: a `terra` `SpatRaster`,
#'   a `raster` `RasterBrick`/`RasterStack`, or a file name. It should be
#'   (much) finer than `rast.template`.
#' @param rast.template the model grid (a `raster` `RasterLayer`, e.g.
#'   `OU.proj$rast.template`), used only for its extent/resolution/crs
#' @param min.cover minimum coverage for a grid cell to be given a value
#'
#' @return A list: `L` (`ncell(rast.template) x nlyr(landcover)` matrix of
#'   grid-cell means, columns named by layer, `NA` where coverage is below
#'   `min.cover`) and `cover` (the coverage of every grid cell)
#' @examples
#' ## 10 x 10 fine cells per coarse cell, two complementary layers
#' fine <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40,
#'                     nlyrs = 2, crs = "EPSG:32615")
#' terra::values(fine) <- cbind(a = runif(1600), b = 0)
#' fine[[2]] <- 1 - fine[[1]]
#' names(fine) <- c("a", "b")
#' coarse <- raster::raster(nrows = 4, ncols = 4, xmn = 0, xmx = 40, ymn = 0, ymx = 40,
#'                          crs = "EPSG:32615")
#' g <- lc.to.grid(fine, coarse)
#' dim(g$L)
#' range(rowSums(g$L))
#' @export
lc.to.grid=function(landcover,rast.template,min.cover=0.5){
    lc=if(inherits(landcover,"SpatRaster")) landcover else terra::rast(landcover)
    tmpl=terra::rast(terra::rast(rast.template))      ## geometry only

    n.na=sum(is.na(lc))
    complete=terra::ifel(n.na==0,1,NA)                 ## 1 where every layer is present
    all.cells=terra::ifel(is.na(n.na),NA,1)            ## 1 on every fine cell

    L=terra::values(terra::project(terra::mask(lc,complete),tmpl,method="average",datatype="FLT8S"),mat=TRUE)
    n.ok=terra::values(terra::project(complete,tmpl,method="sum",datatype="FLT8S"))[,1]
    n.tot=terra::values(terra::project(all.cells,tmpl,method="sum",datatype="FLT8S"))[,1]
    n.ok[is.na(n.ok)]=0; n.tot[is.na(n.tot)]=0

    n.expected=if(any(n.tot>0)) stats::median(n.tot[n.tot>0]) else 1
    cover=pmin(1,n.ok/pmax(n.tot,n.expected))
    L[cover<min.cover|n.ok==0,]=NA
    colnames(L)=names(lc)
    list(L=L,cover=cover)
}



#' Prepare eBird, telemetry and landcover quantities for OU-RSF joint inference
#'
#' For `move.model="OU-RSF"`, this is what [imm.joint.inf.prep()]
#' dispatches to. Does everything [OU.joint.inf.prep()] does (the eBird
#' observation matrix and every bird-year's telemetry quantities), then
#' adds what the resource selection function needs: landcover on the model
#' grid, and the cyclic spline basis for the time-varying selection
#' coefficients `beta_j(t)`.
#'
#' The landcover layer `ref.layer` is dropped: for fractional landcover
#' (layers summing to 1 in every cell) a constant added to every
#' `beta_j(t)` cancels out of the model, so one class must be the
#' reference, and every remaining `beta_j(t)` is selection relative to it.
#' Each remaining layer is divided by its standard deviation over the
#' valid grid cells (it is not centered: centering cancels out of the
#' model), so selection coefficients are per standard deviation of
#' landcover and one penalty treats all layers alike.
#'
#' Grid cells with missing landcover (`idx.oob.lc`) are removed from the
#' model: they are flagged invalid in `obs.ok`, and each eBird week is
#' renormalized to sum to 1 over the remaining valid cells.
#'
#' @param imm.combined,OU.pop.fit,OU.proj as in [OU.joint.inf.prep()]
#' @param landcover the landcover raster (anything [lc.to.grid()] accepts),
#'   or an `ncell(OU.proj$rast.template) x J` matrix of landcover already
#'   on the model grid (columns named by layer)
#' @param n.basis number of cyclic spline basis functions for each
#'   `beta_j(t)`
#' @param ref.layer (required; no default) name of the landcover layer to
#'   drop as the reference class. Choose a common class: with a rare
#'   reference the common level of the selection coefficients is set by
#'   only a few grid cells. Use `NULL` to keep every layer.
#' @param period period (days) of the cyclic spline
#' @param min.cover as in [lc.to.grid()]
#'
#' @return The list returned by [OU.joint.inf.prep()] (with `obs`/`obs.ok`
#'   updated as described above, and the landcover fields filled in), plus:
#'   * `L` - `n.cell x J` standardized landcover (0 in invalid cells)
#'   * `L.sd`, `L.names` - the standard deviations divided by, and the
#'     names of the `J` retained layers
#'   * `idx.valid` - grid cells in the model (in bounds, with landcover)
#'   * `idx.oob.lc` - in-bounds grid cells removed for missing landcover
#'   * `B`, `S`, `w`, `basis` - the cyclic spline basis at the eBird weeks
#'     (`OU.proj$t.vec`), its penalty matrix and mean weights, and the
#'     basis object (see [cyclic.basis()])
#'   * `t.vec` - the eBird week times
#' @examples
#' \dontrun{
#' ## needs the full combined/OU.pop.fit/OU.proj objects from a real
#' ##  telemetry + eBird dataset; see vignette("OU-RSF-mallard")
#' prep <- imm.joint.inf.prep(combined, OU.proj, move.model = "OU-RSF",
#'                            landcover = "mallard.lc.utm.tif", ref.layer = "grassland")
#' }
#' @export
OU.RSF.joint.inf.prep=function(imm.combined,OU.pop.fit,OU.proj,landcover,n.basis=8,
                               ref.layer,period=365,min.cover=0.5){
    if(missing(landcover)||is.null(landcover)) stop("OU-RSF needs a landcover raster (landcover=)")
    if(missing(ref.layer)) stop("ref.layer must be given: the name of the landcover layer to use as the reference class (or NULL to keep every layer)")
    prep=OU.joint.inf.prep(imm.combined,OU.pop.fit,OU.proj)
    n.cell=raster::ncell(OU.proj$rast.template)

    if(is.matrix(landcover)){
        L=landcover
        if(nrow(L)!=n.cell) stop("landcover matrix must have one row per cell of OU.proj$rast.template")
        if(is.null(colnames(L))) colnames(L)=paste0("L",seq_len(ncol(L)))
    }else{
        L=lc.to.grid(landcover,OU.proj$rast.template,min.cover=min.cover)$L
    }
    if(!is.null(ref.layer)){
        if(!(ref.layer %in% colnames(L)))
            stop("ref.layer '",ref.layer,"' is not a landcover layer (",paste(colnames(L),collapse=", "),")")
        L=L[,colnames(L)!=ref.layer,drop=FALSE]
    }

    in.bounds=seq_len(n.cell) %in% OU.proj$idx.in
    has.lc=stats::complete.cases(L)
    idx.valid=which(in.bounds&has.lc)
    idx.oob.lc=which(in.bounds&!has.lc)
    if(length(idx.oob.lc)>0)
        cat(length(idx.oob.lc)," of ",sum(in.bounds)," in-bounds grid cells have no landcover and are removed from the model\n")
    if(length(idx.valid)==0) stop("no grid cell has landcover - does the landcover raster overlap the model grid?")

    L.sd=apply(L[idx.valid,,drop=FALSE],2,stats::sd)
    if(any(L.sd==0)){
        cat("dropping constant landcover layer(s): ",paste(colnames(L)[L.sd==0],collapse=", "),"\n")
        L=L[,L.sd>0,drop=FALSE]; L.sd=L.sd[L.sd>0]
    }
    L=sweep(L,2,L.sd,"/")
    L[-idx.valid,]=0

    ## remove the no-landcover cells from the eBird data, and renormalize
    ##  each week over the cells that are left
    obs.ok=prep$obs.ok
    obs.ok[,-idx.valid]=FALSE
    obs=prep$obs*obs.ok
    obs=obs/rowSums(obs)

    cb=cyclic.basis(OU.proj$t.vec,n.basis=n.basis,period=period)

    prep$obs=obs; prep$obs.ok=obs.ok
    prep$L=L; prep$L.sd=L.sd; prep$L.names=colnames(L); prep$idx.valid=idx.valid
    c(prep,list(idx.oob.lc=idx.oob.lc,B=cb$B,S=cb$S,w=cb$w,basis=cb,t.vec=OU.proj$t.vec))
}



#' Memory needed to fit the OU / OU-RSF model
#'
#' Reports how much memory [OU.RSF.joint.mle()] (and [OU.joint.mle()]) will
#' need, before running it. The only large objects on the torch device are
#' the low-rank availability factors from [imm.project.movement()]:
#' `U` (`W x K x R`) and `V` restricted to the model cells (`W x C x R`),
#' in single precision, i.e. `4 W (K + C) R` bytes, for `W` weeks, `K`
#' subpopulations, `C` model cells and padded rank `R`. Working memory is
#' allowed for with a 25% margin. Standard errors (`se.fit = TRUE`) need a
#' second, double-precision copy.
#'
#' @param imm.prep output of [imm.joint.inf.prep()]
#' @param OU.proj output of [imm.project.movement()]
#' @param se.fit include the memory for standard errors
#' @param verbose print the report
#'
#' @return (Invisibly) a list: `W`, `K`, `C`, `R`, `device.gb` (needed on
#'   the torch device, including the margin), `r.gb` (size of the factors
#'   held in R), `gpu.free.gb` (free GPU memory reported by `nvidia-smi`, or
#'   `NA`), `fits.gpu` (`TRUE`/`FALSE`, or `NA` if unknown)
#' @examples
#' \dontrun{
#' OU.RSF.mem.check(prep, OU.proj)
#' }
#' @export
OU.RSF.mem.check=function(imm.prep,OU.proj,se.fit=FALSE,verbose=TRUE){
    W=length(OU.proj$t.vec); K=OU.proj$K; C=length(imm.prep$idx.valid); R=dim(OU.proj$U)[3]
    fac=W*(K+C)*R
    device.gb=1.25*(4+if(se.fit) 8 else 0)*fac/2^30
    r.gb=8*W*(K+length(OU.proj$idx.in))*R/2^30
    gpu.free.gb=NA
    smi=tryCatch(suppressWarnings(system2("nvidia-smi",c("--query-gpu=memory.total,memory.used",
                                                         "--format=csv,noheader,nounits"),
                                          stdout=TRUE,stderr=FALSE)),error=function(e) NULL)
    if(length(smi)>0){
        v=suppressWarnings(as.numeric(strsplit(smi[1],",")[[1]]))
        if(length(v)==2 && all(is.finite(v))) gpu.free.gb=(v[1]-v[2])/1024
    }
    fits.gpu=if(is.na(gpu.free.gb)) NA else device.gb<0.9*gpu.free.gb
    if(verbose){
        cat("OU-RSF memory check\n")
        cat("  weeks W = ",W,", subpopulations K = ",K,", model cells C = ",C,", rank R = ",R,"\n",sep="")
        cat("  low-rank availability on the torch device",if(se.fit) " (incl. standard errors)",
            ": ",format(round(device.gb,3),nsmall=3)," GB\n",sep="")
        cat("  factors held in R: ",format(round(r.gb,3),nsmall=3)," GB\n",sep="")
        if(is.na(gpu.free.gb)){
            cat("  free GPU memory: unknown (nvidia-smi not available)\n")
        }else{
            cat("  free GPU memory: ",format(round(gpu.free.gb,2),nsmall=2)," GB -> ",
                if(fits.gpu) "fits on the GPU" else "does NOT fit on the GPU; use device = torch::torch_device('cpu')",
                "\n",sep="")
        }
    }
    invisible(list(W=W,K=K,C=C,R=R,device.gb=device.gb,r.gb=r.gb,gpu.free.gb=gpu.free.gb,fits.gpu=fits.gpu))
}



## Build the torch objects the joint fit needs (once; reused across the
##  many fits OU.RSF.cv() makes). Availability: the low-rank factors U
##  (W x K x R) and V restricted to the model cells (W x C x R).
##  Telemetry: P[i,ks,kw] = probability that bird-year i belongs to summer
##  component ks and winter component kw (soft labels: products of its
##  posterior probabilities; hard labels: 0/1), and rows[i,ks] = the row of
##  A for summer component ks and bird i's (snapped) migration timing.
ou.rsf.torch.data=function(imm.prep,OU.proj,dev,dtype=torch::torch_float(),soft.labels=TRUE,
                           icar=NULL){
    idx.valid=imm.prep$idx.valid
    sel=match(idx.valid,OU.proj$idx.in)
    if(anyNA(sel)) stop("imm.prep$idx.valid includes cells outside the in-bounds cells of OU.proj")
    tt=function(x) torch::torch_tensor(x,dtype=dtype,device=dev)
    G.w=imm.prep$G.w; G.s=imm.prep$G.s; n.rows=imm.prep$n.rows
    n.t=length(OU.proj$t.vec); K=OU.proj$K; C=length(idx.valid)
    J=ncol(imm.prep$L)

    N=length(imm.prep$bird.kw)
    if(soft.labels){
        zw=matrix(imm.prep$z.w,N); zs=matrix(imm.prep$z.s,N)
    }else{
        zw=mclust::unmap(imm.prep$bird.kw,groups=seq_len(G.w)); zs=mclust::unmap(imm.prep$bird.ks,groups=seq_len(G.s))
    }
    out=list(U=tt(OU.proj$U),V=tt(OU.proj$V[,sel,,drop=FALSE]),pro=tt(imm.prep$pro.w),
             obs=tt(imm.prep$obs[,idx.valid,drop=FALSE]),ok=tt(imm.prep$obs.ok[,idx.valid,drop=FALSE]*1),
             ones=tt(matrix(1,n.t,C)),
             G.w=G.w,G.s=G.s,n.rows=n.rows,n.t=n.t,K=K,C=C,J=J,N=N,dev=dev,dtype=dtype,
             icar=if(is.null(icar)) NULL else
                 list(ei=torch::torch_tensor(icar$ei,dtype=torch::torch_long(),device=dev),
                      ej=torch::torch_tensor(icar$ej,dtype=torch::torch_long(),device=dev),
                      deg=tt(icar$deg),rank=icar$rank,n.cells=icar$n.cells,
                      gamma=if(is.null(icar$gamma)) NULL else tt(icar$gamma),
                      log.det.D=icar$log.det.D))
    if(N>0){
        P=array(0,c(N,G.s,G.w))
        for(ks in seq_len(G.s)) for(kw in seq_len(G.w)) P[,ks,kw]=zs[,ks]*zw[,kw]
        ri=ou.row.index(G.s,imm.prep$n.b1,imm.prep$n.b2)
        rows=matrix(sapply(seq_len(G.s),function(ks) ri$row(ks,imm.prep$bird.ib1,imm.prep$bird.ib2)),N)
        out$P=tt(P)
        out$rows=torch::torch_tensor(as.integer(t(rows)),dtype=torch::torch_long(),device=dev)
    }
    if(J>0){
        out$L=tt(imm.prep$L[idx.valid,,drop=FALSE])
        out$B=tt(imm.prep$B); out$S=tt(imm.prep$S); out$w=tt(imm.prep$w)
        out$M=ncol(imm.prep$B)
    }else{
        out$M=0
    }
    out
}



## The pieces of the objective, for given A logits and selection
##  coefficients. Used by the optimizer and (in double precision) for the
##  standard errors.
##  Cyclic AR(1) correlation over n weeks: rho_d \propto phi^d + phi^(n-d),
##  which is the autocorrelation of the circulant AR(1) and so is guaranteed
##  positive definite, unlike phi^d wrapped onto a circle.
ou.ar1.cyclic.cov=function(phi,n,dtype,dev){
    d=torch::torch_tensor(abs(outer(seq_len(n),seq_len(n),"-")),dtype=dtype,device=dev)
    d=torch::torch_minimum(d,n-d)
    (phi^d+phi^(n-d))/(1+phi^n)
}

##  Profile log-likelihood of a residual field under the separable
##  AR(1) (time) x ICAR (space) error model, with kappa^2 concentrated out.
##
##  The quadratic form is tr(R' Q_t R Q_s). Q_s = D - W is never formed: the
##  spatial contraction is a degree-weighted diagonal term minus one term per
##  edge. Q_t is the marginal precision of the weeks actually supplied, which
##  for a held-out fold is the inverse of the SUBMATRIX of Sigma rather than
##  the submatrix of the full precision -- the two differ whenever any week is
##  missing.
##
##  kappa^2 is profiled against rank(Q_t (x) Q_s) = n.tr * (C - components),
##  not against n.tr * C, because the intrinsic spatial term is rank
##  deficient. log|Q_s|_+ is fixed by the graph, so it is an additive constant
##  and is dropped: eBird log-likelihoods are comparable within an error
##  model, never across them.
##
##  R is n.tr x C, already restricted to the weeks in use.
ou.car.loglik=function(R,phi,icar,n.t,train.idx,dtype,dev,rho=NULL){
    n.tr=train.idx$numel()
    Sig=ou.ar1.cyclic.cov(phi,n.t,dtype,dev)$index_select(1,train.idx)$index_select(2,train.idx)
    M=torch::torch_inverse(Sig)$matmul(R)
    diag.part=torch::torch_sum((R*M)$sum(dim=1)*icar$deg)
    edge.part=torch::torch_sum(R$index_select(2,icar$ei)*M$index_select(2,icar$ej))+
              torch::torch_sum(R$index_select(2,icar$ej)*M$index_select(2,icar$ei))
    if(is.null(rho)){
        ##  Intrinsic: rho fixed at 1, Q_s singular, log|Q_s|_+ constant and
        ##  dropped, kappa^2 profiled against the reduced rank.
        quad=diag.part-edge.part
        rank.s=icar$rank
        logdet.s=0
    }else{
        ##  Proper: Q_s = D - rho W is full rank for rho in (0, 1), so the
        ##  spatial determinant is part of the fit and the rank is n.cells.
        quad=diag.part-rho*edge.part
        rank.s=icar$n.cells
        logdet.s=icar$log.det.D+torch::torch_sum(torch::torch_log1p(-rho*icar$gamma))
    }
    rk=n.tr*rank.s
    -0.5*rk*(torch::torch_log(2*pi*quad/rk)+1)-0.5*rank.s*torch::torch_logdet(Sig)+
        0.5*n.tr*logdet.s
}

ou.rsf.pieces=function(Araw,alpha,td,train_t,N.train,lambda.s,lambda.r,use.rsf,
                       phi=NULL,train.idx=NULL,rho=NULL,ebird.df=1,dir.nu=0,dir.q=NULL){
    m=torch::torch_clamp(Araw$max(dim=1)[[1]],min=0)
    expA=torch::torch_exp(Araw-m$unsqueeze(1))
    expBase=torch::torch_exp(-m)
    denom=expBase+expA$sum(dim=1)
    A=torch::torch_cat(list(expA/denom$unsqueeze(1),(expBase/denom)$unsqueeze(1)),dim=1)

    if(use.rsf){
        lrsf=td$B$matmul(alpha$t())$matmul(td$L$t())
        rsf=torch::torch_exp(lrsf-lrsf$max(dim=2,keepdim=TRUE)[[1]])
    }else{
        rsf=td$ones
    }
    ## Z = U (V' rsf); Pi = rsf * V (U' (eta A / Z))
    Z=torch::torch_bmm(td$U,torch::torch_bmm(td$V$transpose(2,3),rsf$unsqueeze(3)))
    wK=(A*td$pro$unsqueeze(1))$reshape(c(1,td$K,1))
    u=wK/torch::torch_clamp(Z,min=1e-30)
    mn=torch::torch_bmm(td$V,torch::torch_bmm(td$U$transpose(2,3),u))$squeeze(3)*rsf

    resid2=((td$obs-mn)*td$ok)^2
    rss=torch::torch_sum(resid2*train_t)
    if(is.null(td$icar)){
        ll.ebird=-0.5*N.train*(torch::torch_log(2*pi*rss/N.train)+1)   ## tau2 profiled out
    }else{
        R=((td$obs-mn)*td$ok)$index_select(1,train.idx)
        ll.ebird=ou.car.loglik(R,phi,td$icar,td$n.t,train.idx,td$dtype,td$dev,rho=rho)
    }

    if(td$N>0){
        Ag=A$index_select(1,td$rows)$reshape(c(td$N,td$G.s,td$G.w))
        lik=(Ag*td$P)$sum(dim=c(2,3))
        ll.telem=torch::torch_sum(torch::torch_log(torch::torch_clamp(lik,min=1e-30)))
    }else{
        ll.telem=torch::torch_zeros(1,dtype=td$dtype,device=td$dev)$sum()
    }
    ##  ebird.df < 1 down-weights the eBird term, as a composite likelihood
    ##  does when the observations are not independent. It matters for more
    ##  than the standard errors: eBird carries no information about which
    ##  wintering birds become which breeding birds, so the mixture weights A
    ##  -- which are what migratory connectivity is encoded in -- are
    ##  identified only by the telemetry term, and at ebird.df = 1 that term
    ##  is several orders of magnitude smaller and has effectively no say.
    if(ebird.df!=1) ll.ebird=ll.ebird*ebird.df

    ##  Dirichlet prior on the columns of A.  Each column is a probability
    ##  vector over the R subpopulation rows; the prior is
    ##
    ##      a_{.,kw} ~ Dirichlet(1 + nu * q),   sum_r q_r = 1,
    ##
    ##  whose log density, up to a constant free of A, is
    ##
    ##      nu * sum_kw sum_r q_r log a_{r,kw},
    ##
    ##  i.e. nu times the cross-entropy between the base measure q and each
    ##  fitted column.  The shift by 1 is not cosmetic: a Dirichlet with
    ##  parameters below 1 has density diverging at the simplex boundary and
    ##  is sparsity-INDUCING, which is the opposite of the intent here.  With
    ##  the shift, maximizing this against a multinomial telemetry term gives
    ##  the add-nu estimator (n_{r,kw} + nu q_r) / (N_kw + nu).
    ##
    ##  The purpose is to stop the telemetry term making an infinitely strong
    ##  claim from a SAMPLING zero.  Tracking samples are not random samples
    ##  of a population -- tags go on captured individuals, and capture is
    ##  non-random with respect to the very behavioural states this model
    ##  estimates -- so a mixture category holding no tracked individual has
    ##  not been shown to be empty, merely never sampled.  A multinomial
    ##  cannot tell the two apart and drives such a category to the boundary.
    ##  nu is the number of bird-years' worth of behaviour the tracking
    ##  programme may have missed, PER COLUMN, so a winter component backed by
    ##  few birds is shrunk toward q more than one backed by many.
    ll.prior=if(dir.nu>0&&!is.null(dir.q)){
        dir.nu*torch::torch_sum(dir.q$unsqueeze(2)*torch::torch_log(torch::torch_clamp(A,min=1e-30)))
    }else torch::torch_zeros(1,dtype=td$dtype,device=td$dev)$sum()

    pen=if(use.rsf){
        lambda.s*torch::torch_sum(alpha$matmul(td$S)*alpha)+lambda.r*torch::torch_sum(alpha$matmul(td$w)^2)
    }else torch::torch_zeros(1,dtype=td$dtype,device=td$dev)$sum()
    list(A=A,mn=mn,resid2=resid2,rss=rss,ll.ebird=ll.ebird,ll.telem=ll.telem,
         ll.prior=ll.prior,pen=pen)
}



#' Fit the OU-RSF model by penalized maximum likelihood (torch)
#'
#' For `move.model="OU-RSF"`, this is what [imm.joint.mle()] dispatches to
#' (and, with `fit.rsf = FALSE`, what [OU.joint.mle()] calls for
#' `move.model="OU"`). The availability of subpopulation `k` in week `t`,
#' `T[k,t,]` (low-rank, from [imm.project.movement()]), is reweighted by a
#' resource selection function of landcover,
#' \deqn{\mathrm{rsf}(c,t)=\exp\Big(\sum_j L_j(c)\beta_j(t)\Big),\qquad
#'   V_{k,t,c}=\frac{T_{k,t,c}\,\mathrm{rsf}(c,t)}{\sum_g T_{k,t,g}\,\mathrm{rsf}(g,t)},}
#' with each \eqn{\beta_j(t)=\sum_m B_m(t)\alpha_{jm}} a cyclic spline
#' ([cyclic.basis()]), and the population distribution is
#' \eqn{\Pi_t(c)=\sum_{kw}\eta_{kw}\sum_r A_{r,kw}V_{kw,r,t,c}}. The weight
#' matrix `A` and the spline coefficients `alpha` are estimated jointly by
#' maximizing
#' \deqn{\ell^{eBird}(A,\alpha)+\ell^{tel}(A)-\lambda_s\sum_j\int\beta_j''(t)^2dt-\lambda_r\sum_j\bar\beta_j^2.}
#'
#' * **eBird:** independent Gaussian observations with mean
#'   \eqn{\Pi_t(c)} and a common variance `tau2`, profiled out: for fixed
#'   `A` and `alpha`, \eqn{\hat\tau^2=\mathrm{RSS}/N}, so
#'   \eqn{\ell^{eBird}=-\frac N2[\log(2\pi\,\mathrm{RSS}/N)+1]}.
#' * **Telemetry:** each bird-year's (uncertain) component labels,
#'   \eqn{\ell^{tel}=\sum_i\log\sum_{kw,ks}z^w_{i,kw}z^s_{i,ks}A_{r(ks,b_i),kw}},
#'   with \eqn{z^w}, \eqn{z^s} its winter and summer component posterior
#'   probabilities and \eqn{r(ks,b_i)} the row of `A` for summer component
#'   `ks` and its (snapped) migration timing. With `soft.labels = FALSE`,
#'   the MAP labels are used (\eqn{\sum_i\log A_{r_i,kw_i}}).
#' * **Penalty:** \eqn{\bar\beta_j} is the mean of \eqn{\beta_j(t)} over a
#'   year.
#'
#' `A` is parameterized by unconstrained logits (a softmax per column, last
#' row the baseline). Optimization is AdamW with automatic differentiation
#' and no weight decay (the penalty is part of the loss, so `A` is not
#' shrunk). It stops when the mean loss over the last `window` steps
#' differs from the mean over the `window` steps before by less than `tol`
#' (relative), or after `total.steps`.
#'
#' The reweighted distributions `V` are never formed: with
#' \eqn{T_t\approx U_tV_t^\top},
#' \eqn{Z_{k,t}=\sum_gT_{k,t,g}\mathrm{rsf}(g,t)=U_t(V_t^\top\mathrm{rsf}_t)} and
#' \eqn{\Pi_t=\mathrm{rsf}_t\odot V_t\big(U_t^\top(\eta A/Z_t)\big)}.
#'
#' **Standard errors** (`se.fit = TRUE`): the Hessian of the penalized
#' negative log-likelihood (with `tau2` profiled out) at the optimum, by
#' automatic differentiation in double precision, is inverted (the
#' Moore-Penrose pseudoinverse if it is singular). Logits of `A` whose
#' entry is below `se.min.A` are held fixed (they sit on the boundary).
#' Because the Hessian includes the penalty, this is the Bayesian
#' (penalized-likelihood) covariance used for GAM confidence bands, not a
#' frequentist sandwich. It treats everything estimated before Step 4 as
#' known and counts every eBird (week, cell) value as an independent
#' observation, so the standard errors are too small.
#'
#' This function requires the \pkg{torch} package (including its LibTorch
#' backend; see `torch::install_torch()`).
#'
#' @param imm.prep output of [imm.joint.inf.prep()]
#' @param OU.proj output of [imm.project.movement()]
#' @param OU.pop.fit not used (kept for compatibility; the winter mixing
#'   proportions are in `imm.prep`)
#' @param lambda.s,lambda.r smoothing and ridge penalty weights (default
#'   0: unpenalized)
#' @param init.fit optional earlier fit (from this function or
#'   [OU.joint.mle()]) to start `A` (and `alpha`, if it has one of the right
#'   size) from
#' @param holdout.weeks optional indices (into `OU.proj$t.vec`) of eBird
#'   weeks to leave out of the likelihood, for cross-validation
#' @param fit.rsf if `FALSE`, `alpha` is held at 0 (no selection)
#' @param soft.labels use each bird-year's component probabilities (`TRUE`)
#'   or its MAP labels (`FALSE`) in the telemetry term
#' @param lr AdamW learning rate
#' @param total.steps maximum number of AdamW steps
#' @param tol,window stopping rule (see Details)
#' @param init.A starting value of every logit of `A` (ignored if
#'   `init.fit` is given)
#' @param se.fit compute standard errors (see Details)
#' @param se.min.A logits of `A` entries below this are held fixed when
#'   computing standard errors
#' @param device torch device; if `NULL`, uses cuda when available
#' @param print.every print the loss every this many steps (0 = never)
#' @param torch.data for internal use ([OU.RSF.cv()] builds the torch
#'   objects once and reuses them)
#' @param icar the separable AR(1) x ICAR error structure for the eBird
#'   term, from [imm.icar.grid()]; `NULL` treats the `n.t * C` (week, cell)
#'   values as independent
#' @param init.phi starting value of the AR(1) correlation over weeks
#' @param car.rho the spatial correlation of the CAR: `"intrinsic"` (the
#'   default, an improper ICAR), `"estimate"` to fit it, or a number in
#'   (0, 1) to fix it there. Fixing it is usually what you want, because
#'   `rho` and the selection coefficients are confounded - `beta` can
#'   absorb structure that belongs in the residual, flattening the very
#'   correlogram that identifies `rho`. Estimating or fixing it needs the
#'   adjacency spectrum, i.e. `imm.icar.grid(..., eigen = TRUE)`.
#' @param init.rho starting value of `rho` when `car.rho = "estimate"`
#' @param ebird.df the composite-likelihood weight `c` on the eBird term.
#'   At `c = 1` every eBird value counts as an independent observation and
#'   the term outweighs the telemetry by orders of magnitude. The penalty
#'   is **not** scaled by `c`, so what the coefficients respond to is
#'   `lambda / c`, and a penalty cross-validated at one `c` is not the
#'   right penalty at another - which is why [OU.RSF.cv()] must be given
#'   the same value.
#' @param week.weights non-negative multiplicities for the eBird weeks,
#'   generalizing the 0/1 `holdout.weeks` mask: a week drawn twice enters
#'   the eBird sum twice. This is what a moving-block bootstrap over weeks
#'   needs, and resampling this way leaves the availability factors, the
#'   spline basis and the cell indexing untouched, so a replicate costs one
#'   fit rather than a rebuild. Cannot be combined with `holdout.weeks`.
#' @param dir.nu,dir.q strength and base measure of an optional Dirichlet
#'   prior on the columns of `A` (`dir.nu = 0`, the default, is no prior).
#'   `dir.q` is a probability vector over the `n.rows` subpopulation rows,
#'   shared across the columns of `A`: no data source links winter origin
#'   to summer destination except the telemetry, so a column-specific base
#'   measure would assert connectivity that has not been observed.
#'
#' @return A list:
#'   * `tau2.hat`, `A.hat` (`n.rows x G.w`)
#'   * `alpha.hat` - `J x M` spline coefficients (for this spline each is
#'     the value of `beta_j` at a knot)
#'   * `beta.hat` - `W x J` selection coefficients at the eBird weeks, per
#'     standard deviation of landcover; `beta.hat.raw` - the same per unit
#'     of landcover
#'   * `pop.fit` - `W x n.cell` fitted population distribution
#'   * `ll.ebird`, `ll.telem`, `penalty`, `rss` - the pieces of the
#'     objective at the optimum (`ll.ebird` and `rss` over the weeks not
#'     held out)
#'   * `ll.holdout`, `rss.holdout` - eBird log-likelihood (with the
#'     training `tau2.hat`) and residual sum of squares on `holdout.weeks`
#'     (`NULL` if none)
#'   * `converged`, `diverged`, `n.steps.run`, `lost_history`, `lambda.s`,
#'     `lambda.r`. `diverged` is `TRUE` if the loss became non-finite, in
#'     which case the last finite iterate is returned and `n.steps.run`
#'     counts the steps up to it.
#'   * with `se.fit = TRUE`: `se.alpha` (`J x M`), `vcov.alpha`, `se.beta`
#'     and `se.beta.raw` (`W x J`), `se.A` (`n.rows x G.w`)
#' @examples
#' \dontrun{
#' ## needs torch and the full prep/OU.proj objects from a real
#' ##  telemetry + eBird dataset; see vignette("OU-RSF-mallard")
#' fit <- OU.RSF.joint.mle(prep, OU.proj, lambda.s = 10, lambda.r = 1, se.fit = TRUE)
#' }
#' @export
OU.RSF.joint.mle=function(imm.prep,OU.proj,OU.pop.fit=NULL,lambda.s=0,lambda.r=0,init.fit=NULL,
                          holdout.weeks=NULL,fit.rsf=TRUE,soft.labels=TRUE,lr=0.1,total.steps=3000,
                          tol=1e-7,window=50,init.A=0,se.fit=FALSE,se.min.A=1e-6,device=NULL,
                          print.every=0,torch.data=NULL,icar=NULL,init.phi=0.5,
                          car.rho=c("intrinsic","estimate"),init.rho=0.9,ebird.df=1,
                          week.weights=NULL,dir.nu=0,dir.q=NULL){
    if(!requireNamespace("torch",quietly=TRUE)){
        stop("OU.RSF.joint.mle() requires the 'torch' package. Install it with ",
             "install.packages('torch'); you may also need to run ",
             "torch::install_torch() to install the LibTorch backend.",call.=FALSE)
    }
    dev=if(!is.null(torch.data)) torch.data$dev else if(is.null(device)){
        if(torch::cuda_is_available()) torch::torch_device("cuda") else torch::torch_device("cpu")
    }else device
    td=if(is.null(torch.data)) ou.rsf.torch.data(imm.prep,OU.proj,dev,soft.labels=soft.labels,
                                                 icar=icar) else torch.data
    flt=td$dtype
    G.w=td$G.w; n.rows=td$n.rows; n.t=td$n.t; J=td$J; M=td$M
    use.rsf=fit.rsf&&J>0

    ## weeks in / out of the likelihood
    ##  week.weights generalizes the 0/1 training mask to non-negative
    ##  multiplicities, which is what a block bootstrap over weeks needs: a
    ##  week drawn twice enters the eBird sum twice. Resampling this way leaves
    ##  the availability factors, the spline basis and the cell indexing
    ##  untouched, so a replicate costs one Step 4 fit rather than a rebuild.
    if(!is.null(week.weights)){
        if(length(week.weights)!=n.t||any(week.weights<0)||!all(is.finite(week.weights)))
            stop("week.weights must be ",n.t," non-negative finite values",call.=FALSE)
        if(!is.null(holdout.weeks))
            stop("give week.weights or holdout.weeks, not both",call.=FALSE)
    }
    train=rep(1,n.t)
    if(length(holdout.weeks)>0) train[holdout.weeks]=0
    w.t=if(is.null(week.weights)) train else week.weights
    train_t=torch::torch_tensor(matrix(w.t,n.t,1),dtype=flt,device=dev)
    train.idx=torch::torch_tensor(which(w.t>0),dtype=torch::torch_long(),device=dev)
    N.train=if(is.null(week.weights))
        sum(imm.prep$obs.ok[train==1,imm.prep$idx.valid,drop=FALSE]) else
        sum(week.weights*rowSums(imm.prep$obs.ok[,imm.prep$idx.valid,drop=FALSE]))
    N.hold=sum(imm.prep$obs.ok[train==0,imm.prep$idx.valid,drop=FALSE])

    ##  Dirichlet base measure.  q is a probability vector over the n.rows
    ##  subpopulation rows, SHARED across the columns of A.  Sharing it is
    ##  deliberate: no data source links winter origin to summer destination
    ##  except the telemetry itself, so a column-specific base measure would
    ##  assert connectivity that has not been observed.  Holding q constant
    ##  across columns lets the prior supply occupancy without inventing
    ##  connectivity.
    dir.q.t=NULL
    if(dir.nu>0){
        if(is.null(dir.q)) stop("dir.nu > 0 needs a base measure dir.q",call.=FALSE)
        if(length(dir.q)!=n.rows||any(dir.q<0)||!all(is.finite(dir.q)))
            stop("dir.q must be ",n.rows," non-negative finite values",call.=FALSE)
        if(any(dir.q==0))
            warning("dir.q has exact zeros; the prior gives those rows no support, ",
                    "which reintroduces the structural zero it exists to remove",
                    call.=FALSE,immediate.=TRUE)
        dir.q=dir.q/sum(dir.q)
        dir.q.t=torch::torch_tensor(as.numeric(dir.q),dtype=flt,device=dev)
    }

    ## starting values
    Araw0=matrix(init.A,n.rows-1,G.w)
    alpha0=if(J>0) matrix(0,J,M) else matrix(0,1,1)    ## a dummy when there is no landcover
    if(!is.null(init.fit)){
        A0=pmax(init.fit$A.hat,1e-12)
        Araw0=sweep(log(A0[-n.rows,,drop=FALSE]),2,log(A0[n.rows,]),"-")
        if(J>0&&!is.null(init.fit$alpha.hat)&&length(init.fit$alpha.hat)>0){
            if(all(dim(init.fit$alpha.hat)==c(J,M))) alpha0=init.fit$alpha.hat
            else warning("init.fit$alpha.hat is ",paste(dim(init.fit$alpha.hat),collapse=" x "),
                         ", not ",J," x ",M,"; starting alpha at 0")
        }
    }
    Araw=torch::torch_tensor(Araw0,dtype=flt,device=dev,requires_grad=TRUE)
    alpha=torch::torch_tensor(alpha0,dtype=flt,device=dev,requires_grad=use.rsf)

    ##  The AR(1) correlation is estimated jointly with everything else, on an
    ##  atanh scale so it cannot leave (-1, 1). kappa^2 stays profiled out, so
    ##  the error model adds exactly one free parameter.
    use.car=!is.null(td$icar)
    ##  car.rho may also be a number in (0, 1), which fixes rho there instead
    ##  of estimating it. That is usually what you want: rho and the selection
    ##  coefficients are confounded, because beta can absorb structure that
    ##  belongs in the residual and so flatten the correlogram that identifies
    ##  rho. Fixing rho from an empirical correlogram breaks the loop.
    fixed.rho=if(is.numeric(car.rho)) car.rho else NA_real_
    if(!is.na(fixed.rho)&&(fixed.rho<=0||fixed.rho>=1))
        stop("car.rho must be 'intrinsic', 'estimate', or a number in (0, 1)",call.=FALSE)
    car.rho=if(is.na(fixed.rho)) match.arg(car.rho) else "fixed"
    est.rho=use.car&&car.rho=="estimate"
    if((est.rho||car.rho=="fixed")&&is.null(td$icar$gamma))
        stop("a proper CAR needs the adjacency spectrum: build the ",
             "structure with imm.icar.grid(..., eigen = TRUE)",call.=FALSE)
    phi0=if(!is.null(init.fit)&&!is.null(init.fit$phi.hat)&&is.finite(init.fit$phi.hat))
        init.fit$phi.hat else init.phi
    rho0=if(!is.null(init.fit)&&!is.null(init.fit$rho.hat)&&is.finite(init.fit$rho.hat))
        init.fit$rho.hat else init.rho
    phi.raw=if(use.car) torch::torch_tensor(atanh(phi0),dtype=flt,device=dev,
                                            requires_grad=TRUE) else NULL
    ##  rho on a logit scale: the proper CAR needs rho < 1, and rho -> 1 is the
    ##  intrinsic limit where the spatial determinant diverges.
    rho.raw=if(est.rho) torch::torch_tensor(log(rho0/(1-rho0)),dtype=flt,device=dev,
                                            requires_grad=TRUE) else NULL
    getphi=function() if(use.car) torch::torch_tanh(phi.raw) else NULL
    rho.fix=if(car.rho=="fixed") torch::torch_tensor(fixed.rho,dtype=flt,device=dev) else NULL
    getrho=function() if(est.rho) torch::torch_sigmoid(rho.raw) else rho.fix
    params=if(use.rsf) list(Araw,alpha) else list(Araw)
    if(use.car) params=c(params,list(phi.raw))
    if(est.rho) params=c(params,list(rho.raw))
    optimizer=torch::optim_adamw(params=params,lr=lr,weight_decay=0)
    lost_history=numeric(total.steps)
    converged=FALSE; diverged=FALSE
    ##  The loss is evaluated at the current parameters and the step is taken
    ##  after, so the parameters that produced lost_history[step] are the ones
    ##  held in last.* at that moment. Keeping that copy means a step which
    ##  sends the loss to Inf or NaN -- which AdamW at this lr occasionally
    ##  does in a badly conditioned region -- costs the last few steps rather
    ##  than the whole fit. Araw and alpha are small, so the copy is cheap.
    last.Araw=NULL; last.alpha=NULL
    for(step in seq_len(total.steps)){
        optimizer$zero_grad()
        p=ou.rsf.pieces(Araw,alpha,td,train_t,N.train,lambda.s,lambda.r,use.rsf,
                        phi=getphi(),train.idx=train.idx,rho=getrho(),ebird.df=ebird.df,
                        dir.nu=dir.nu,dir.q=dir.q.t)
        loss=-(p$ll.ebird+p$ll.telem+p$ll.prior)+p$pen
        l=loss$item()
        if(!is.finite(l)){            ## is.finite, not is.nan: +Inf gets here first
            diverged=TRUE
            if(!is.null(last.Araw)) torch::with_no_grad({
                Araw$copy_(last.Araw); if(use.rsf) alpha$copy_(last.alpha)
            })
            break
        }
        last.Araw=Araw$detach()$clone()
        if(use.rsf) last.alpha=alpha$detach()$clone()
        loss$backward()
        optimizer$step()
        lost_history[step]=l
        if(print.every>0 && step%%print.every==0) cat(paste0("Step: ",step," | Loss: ",lost_history[step]),"\n")
        if(step>=2*window){
            m.old=mean(lost_history[(step-2*window+1):(step-window)])
            m.new=mean(lost_history[(step-window+1):step])
            if(abs(m.old-m.new)/max(1,abs(m.new))<tol){ converged=TRUE; break }
        }
    }
    n.steps.run=if(diverged) max(step-1L,0L) else step
    lost_history=lost_history[seq_len(max(n.steps.run,1L))]
    if(diverged) warning("the optimizer diverged at step ",step,
                         " (lambda.s = ",lambda.s,", lambda.r = ",lambda.r,
                         "); returning the last finite iterate, from step ",n.steps.run,
                         call.=FALSE)

    torch::with_no_grad({
        p=ou.rsf.pieces(Araw,alpha,td,train_t,N.train,lambda.s,lambda.r,use.rsf,
                        phi=getphi(),train.idx=train.idx,rho=getrho(),ebird.df=ebird.df,
                        dir.nu=dir.nu,dir.q=dir.q.t)
        A.hat=as.matrix(p$A$cpu())
        alpha.hat=if(J>0) matrix(as.matrix(alpha$cpu()),J,M) else matrix(0,0,0)
        Araw.hat=as.matrix(Araw$detach()$cpu())
        mn=as.matrix(p$mn$cpu())
        rss=p$rss$item(); ll.ebird=p$ll.ebird$item(); ll.telem=p$ll.telem$item(); penalty=p$pen$item()
        ll.prior=p$ll.prior$item()
        tau2.hat=rss/N.train
        ll.holdout=NULL; rss.holdout=NULL
        if(N.hold>0){
            rss.holdout=torch::torch_sum(p$resid2*(1-train_t))$item()
            ll.holdout=-0.5*(rss.holdout/tau2.hat+N.hold*log(2*pi*tau2.hat))
        }
    })
    dimnames(alpha.hat)=list(imm.prep$L.names,NULL)
    beta.hat=if(J>0) imm.prep$B%*%t(alpha.hat) else matrix(0,n.t,0)
    colnames(beta.hat)=imm.prep$L.names
    beta.hat.raw=sweep(beta.hat,2,imm.prep$L.sd,"/")
    pop.fit=matrix(0,n.t,ncol(imm.prep$obs))
    pop.fit[,imm.prep$idx.valid]=mn

    out=list(tau2.hat=tau2.hat,A.hat=A.hat,alpha.hat=alpha.hat,beta.hat=beta.hat,beta.hat.raw=beta.hat.raw,
             pop.fit=pop.fit,ll.ebird=ll.ebird,ll.telem=ll.telem,ll.prior=ll.prior,
             dir.nu=dir.nu,penalty=penalty,rss=rss,
             ll.holdout=ll.holdout,rss.holdout=rss.holdout,
             phi.hat=if(use.car) as.numeric(torch::torch_tanh(phi.raw)$cpu()) else NA_real_,
             rho.hat=if(est.rho) as.numeric(torch::torch_sigmoid(rho.raw)$cpu()) else
                 if(car.rho=="fixed") fixed.rho else if(use.car) 1 else NA_real_,
             converged=converged,diverged=diverged,
             n.steps.run=n.steps.run,
             lost_history=lost_history,lambda.s=lambda.s,lambda.r=lambda.r)

    if(se.fit){
        out=c(out,ou.rsf.se(imm.prep,OU.proj,dev,soft.labels,A.hat,Araw.hat,alpha.hat,train,N.train,
                            lambda.s,lambda.r,use.rsf,se.min.A,icar=icar,
                            phi.hat=if(use.car) out$phi.hat else NA_real_,
                            ebird.df=ebird.df,dir.nu=dir.nu,dir.q=dir.q))
    }
    out
}



## Standard errors for OU.RSF.joint.mle(): Hessian of the penalized
##  negative log-likelihood (tau2 profiled) in double precision, over the
##  logits of A whose entry is at least se.min.A and all of alpha.
ou.rsf.se=function(imm.prep,OU.proj,dev,soft.labels,A.hat,Araw.hat,alpha.hat,train,N.train,
                   lambda.s,lambda.r,use.rsf,se.min.A,icar=NULL,phi.hat=NA_real_,
                   ebird.df=1,dir.nu=0,dir.q=NULL){
    dbl=torch::torch_double()
    ##  The Hessian must be the curvature of the objective that was actually
    ##  optimized, so the Dirichlet prior belongs in it too -- and in float64,
    ##  like everything else here, rather than the fit's float32.
    dir.q.t=if(dir.nu>0&&!is.null(dir.q))
        torch::torch_tensor(as.numeric(dir.q),dtype=dbl,device=dev) else NULL
    td=ou.rsf.torch.data(imm.prep,OU.proj,dev,dtype=dbl,soft.labels=soft.labels,icar=icar)
    n.rows=nrow(A.hat); G.w=ncol(A.hat); J=nrow(alpha.hat); M=ncol(alpha.hat)
    n.t=td$n.t
    train_t=torch::torch_tensor(matrix(train,n.t,1),dtype=dbl,device=dev)
    train.idx=torch::torch_tensor(which(train==1),dtype=torch::torch_long(),device=dev)
    ##  phi is estimated jointly, so it belongs in the Hessian: leaving it out
    ##  would condition on a correlation that was itself estimated. It enters
    ##  on the atanh scale, as in the fit.
    use.car=!is.null(icar)

    a.vec=as.vector(Araw.hat)                                  ## column-major, (n.rows-1) x G.w
    inc=which(as.vector(A.hat[-n.rows,,drop=FALSE])>=se.min.A)
    n.inc=length(inc); n.a=if(use.rsf) J*M else 0
    p=n.inc+n.a

    base=a.vec; base[inc]=0
    E=matrix(0,length(a.vec),max(n.inc,1)); if(n.inc>0) E[cbind(inc,seq_len(n.inc))]=1
    base_t=torch::torch_tensor(base,dtype=dbl,device=dev)
    E_t=torch::torch_tensor(E,dtype=dbl,device=dev)
    n.phi=if(use.car) 1L else 0L
    p=p+n.phi
    theta0=c(a.vec[inc],if(use.rsf) as.vector(t(alpha.hat)),
             if(use.car) atanh(phi.hat))             ## alpha row-major, then atanh(phi)
    theta=torch::torch_tensor(theta0,dtype=dbl,device=dev,requires_grad=TRUE)

    loss.fn=function(theta){
        a=if(n.inc>0) base_t+E_t$matmul(theta[1:n.inc]) else base_t
        Ar=a$reshape(c(G.w,n.rows-1))$t()
        al=if(use.rsf) theta[(n.inc+1):(n.inc+n.a)]$reshape(c(J,M)) else
            torch::torch_zeros(1,1,dtype=dbl,device=dev)
        ph=if(use.car) torch::torch_tanh(theta[p]) else NULL
        ##  ebird.df must match the fit: the Hessian has to be the curvature of
        ##  the objective that was actually optimized, or the standard errors
        ##  describe a different, far more confident model than the one fitted.
        pc=ou.rsf.pieces(Ar,al,td,train_t,N.train,lambda.s,lambda.r,use.rsf,
                         phi=ph,train.idx=train.idx,ebird.df=ebird.df,
                         dir.nu=dir.nu,dir.q=dir.q.t)
        -(pc$ll.ebird+pc$ll.telem+pc$ll.prior)+pc$pen
    }
    loss=loss.fn(theta)
    g=torch::autograd_grad(loss,theta,create_graph=TRUE)[[1]]
    H=matrix(NA_real_,p,p)
    for(i in seq_len(p)) H[i,]=as.numeric(torch::autograd_grad(g[i],theta,retain_graph=TRUE)[[1]]$cpu())
    H=(H+t(H))/2
    Cov=tryCatch(solve(H),error=function(e) NULL)
    if(is.null(Cov)){
        cat("Hessian is singular; using the Moore-Penrose pseudoinverse for the standard errors\n")
        Cov=MASS::ginv(H)
    }

    out=list(se.n.A=n.inc)
    if(use.car){
        ##  delta method back to the phi scale: d tanh(x)/dx = 1 - tanh(x)^2
        out$se.phi=sqrt(max(Cov[p,p],0))*(1-phi.hat^2)
    }
    ## A: delta method through each column's softmax
    se.A=matrix(NA_real_,n.rows,G.w)
    for(kw in seq_len(G.w)){
        pos=(kw-1)*(n.rows-1)+seq_len(n.rows-1)                 ## this column's logits in a.vec
        th=match(pos,inc); keep=which(!is.na(th))
        if(length(keep)==0){ se.A[,kw]=0; next }
        a=A.hat[,kw]
        Jac=(diag(a)-tcrossprod(a))[,keep,drop=FALSE]
        CovL=Cov[th[keep],th[keep],drop=FALSE]
        se.A[,kw]=sqrt(pmax(rowSums((Jac%*%CovL)*Jac),0))
    }
    out$se.A=se.A
    if(use.rsf){
        idx.a=n.inc+seq_len(n.a)
        Cov.a=Cov[idx.a,idx.a,drop=FALSE]
        nm=paste0(rep(rownames(alpha.hat),each=M),":",rep(seq_len(M),J))
        dimnames(Cov.a)=list(nm,nm)
        se.alpha=matrix(sqrt(pmax(diag(Cov.a),0)),J,M,byrow=TRUE,dimnames=dimnames(alpha.hat))
        B=imm.prep$B
        se.beta=sapply(seq_len(J),function(j){
            pp=(j-1)*M+seq_len(M)
            sqrt(pmax(rowSums((B%*%Cov.a[pp,pp,drop=FALSE])*B),0))
        })
        se.beta=matrix(se.beta,n.t,J,dimnames=list(NULL,rownames(alpha.hat)))
        out$se.alpha=se.alpha; out$vcov.alpha=Cov.a
        out$se.beta=se.beta; out$se.beta.raw=sweep(se.beta,2,imm.prep$L.sd,"/")
    }
    out
}



#' Choose the OU-RSF penalty weights by cross-validation
#'
#' Fits the OU-RSF model ([OU.RSF.joint.mle()]) for every combination of
#' `lambda.s.grid` and `lambda.r.grid`, holding out eBird weeks, and
#' scores each combination by the eBird log-likelihood of the held-out
#' weeks. Weeks are assigned to the `n.folds` folds in rotation (week `i`
#' is in fold `((i-1) mod n.folds)+1`).
#'
#' Within each fold the grid is ordered from the heaviest to the lightest
#' penalty and every fit starts from a no-selection fit (`alpha = 0`) to
#' that fold's training weeks. The torch objects are built once and reused.
#'
#' With `warm.start = TRUE` each fit instead starts from the previous grid
#' point, which is faster but not safe by default: the chain can carry a
#' fold into a poor optimum and keep it there for every remaining, more
#' lightly penalized point. In one five-fold split of a curlew analysis a
#' chained fold stayed at `max|alpha| ~ 1.4` while the other folds reached
#' 5--7, and scored 483 held-out log-likelihood units worse than the same
#' fold started cold. Cold starts cost more steps and are the default.
#'
#' A fit that does not return a finite held-out score is excluded rather
#' than summed, and never chained from. Any grid point that lost a fold
#' this way is returned as `NA` with a count in `n.fail`, because a cell
#' scored on fewer folds than the others is not comparable with them.
#'
#' @param imm.prep,OU.proj as in [OU.RSF.joint.mle()]
#' @param OU.pop.fit not used (kept for compatibility)
#' @param lambda.s.grid,lambda.r.grid penalty weights to try
#' @param n.folds number of folds
#' @param total.steps,tol,lr,soft.labels,device settings for every fit, as
#'   in [OU.RSF.joint.mle()]
#' @param verbose print progress
#' @param icar the eBird error structure, from [imm.icar.grid()], passed
#'   through to every fit; `NULL` treats the eBird values as independent
#' @param warm.start start each fit from the previous grid point instead of
#'   from the fold's no-selection fit (see Details)
#'
#' @return A list: `cv` (a data.frame with one row per `(lambda.s,
#' @param ebird.df weight on the eBird term, as in [OU.RSF.joint.mle()]. It
#'   MUST match the value the reported fit will use. The objective is
#'   `ebird.df * l_eBird + l_tel - P(alpha)` and the penalty is not scaled, so
#'   what the selection coefficients actually feel is `lambda / ebird.df`.
#'   Cross-validating at one weight and fitting at another therefore chooses a
#'   penalty for a different amount of smoothing than the one in force: at
#'   `ebird.df = 1e-3` a `lambda` of 1 smooths a thousand times harder than
#'   the same `lambda` does at `ebird.df = 1`. Earlier versions of this
#'   function had no such argument and silently cross-validated at 1.
#'
#'   lambda.r)`, heaviest penalty first: `ll.holdout`, the held-out eBird
#'   log-likelihood summed over folds, `rss.holdout`, the held-out
#'   residual sum of squares, `steps`, the AdamW steps summed over folds,
#'   and `n.fail`, the number of folds whose fit was not finite),
#'   `no.rsf` (the same two scores for the no-selection model),
#'   `best` (the row of `cv` with the largest `ll.holdout`), `folds`, and
#'   `warm.start`
#' @examples
#' \dontrun{
#' cv <- OU.RSF.cv(prep, OU.proj, lambda.s.grid = c(1, 10, 100), lambda.r.grid = c(0.1, 1, 10))
#' cv$best
#' }
#' @export
OU.RSF.cv=function(imm.prep,OU.proj,OU.pop.fit=NULL,lambda.s.grid,lambda.r.grid,n.folds=4,
                   total.steps=2000,tol=1e-7,lr=0.1,soft.labels=TRUE,device=NULL,verbose=TRUE,
                   warm.start=FALSE,icar=NULL,ebird.df=1){
    if(!requireNamespace("torch",quietly=TRUE)) stop("OU.RSF.cv() requires the 'torch' package.",call.=FALSE)
    dev=if(is.null(device)){
        if(torch::cuda_is_available()) torch::torch_device("cuda") else torch::torch_device("cpu")
    }else device
    td=ou.rsf.torch.data(imm.prep,OU.proj,dev,soft.labels=soft.labels,icar=icar)
    n.t=td$n.t
    folds=((seq_len(n.t)-1)%%n.folds)+1
    cv=expand.grid(lambda.s=lambda.s.grid,lambda.r=lambda.r.grid)
    cv=cv[order(-cv$lambda.s,-cv$lambda.r),]
    rownames(cv)=NULL
    cv$ll.holdout=0; cv$rss.holdout=0; cv$steps=0; cv$n.fail=0L
    no.rsf=c(ll.holdout=0,rss.holdout=0)
    for(f in seq_len(n.folds)){
        hold=which(folds==f)
        base=OU.RSF.joint.mle(imm.prep,OU.proj,holdout.weeks=hold,fit.rsf=FALSE,lr=lr,
                              total.steps=total.steps,tol=tol,torch.data=td,
                              ebird.df=ebird.df)
        no.rsf=no.rsf+c(base$ll.holdout,base$rss.holdout)
        prev=base
        for(i in seq_len(nrow(cv))){
            fit=OU.RSF.joint.mle(imm.prep,OU.proj,lambda.s=cv$lambda.s[i],lambda.r=cv$lambda.r[i],
                                 init.fit=if(warm.start) prev else base,
                                 holdout.weeks=hold,lr=lr,total.steps=total.steps,
                                 tol=tol,torch.data=td,ebird.df=ebird.df)
            ok=is.finite(fit$ll.holdout)
            if(ok){
                cv$ll.holdout[i]=cv$ll.holdout[i]+fit$ll.holdout
                cv$rss.holdout[i]=cv$rss.holdout[i]+fit$rss.holdout
            }else{
                cv$n.fail[i]=cv$n.fail[i]+1L
            }
            cv$steps[i]=cv$steps[i]+fit$n.steps.run
            if(verbose) cat("fold ",f,"/",n.folds,"  lambda.s=",cv$lambda.s[i],"  lambda.r=",cv$lambda.r[i],
                            "  held-out ll=",round(fit$ll.holdout,1),"  steps=",fit$n.steps.run,
                            if(ok) "" else "  (not finite)","\n",sep="")
            ##  Never chain from a fit that did not return a finite score: with
            ##  warm.start=TRUE that would carry the failure into every
            ##  remaining, more lightly penalized point of this fold.
            if(warm.start&&ok) prev=fit
        }
    }
    ##  A cell scored on fewer folds than the rest is not comparable with them,
    ##  so it is returned as NA rather than as a smaller sum.
    bad=cv$n.fail>0L
    if(any(bad)){
        cv$ll.holdout[bad]=NA_real_; cv$rss.holdout[bad]=NA_real_
        warning(sum(bad)," of ",nrow(cv)," grid points lost at least one fold to a ",
                "divergent fit and are returned as NA; see the n.fail column",
                call.=FALSE)
    }
    list(cv=cv,no.rsf=no.rsf,best=cv[which.max(cv$ll.holdout),],folds=folds,
         warm.start=warm.start)
}


#' Separable AR(1) x ICAR error structure for the eBird likelihood
#'
#' Builds the fixed pieces of a separable error model for the eBird term of
#' [OU.RSF.joint.mle()]: a cyclic AR(1) over the 52 weeks and an intrinsic
#' conditional autoregression (ICAR) over the model cells, with one variance
#' \eqn{\kappa^2} and one correlation \eqn{\varphi} to estimate.
#'
#' The default error model treats all `n.t * C` (week, cell) values as
#' independent. They are not: in a long-billed curlew analysis the fitted
#' residuals correlate 0.80 at one week's lag and 0.67 between cells less
#' than 50 km apart. Independence makes the eBird term behave as though it
#' carried far more information than it does, which both narrows the
#' standard errors and lets the term overwhelm the roughness penalty, so
#' that cross-validation prefers almost no smoothing.
#'
#' The spatial part is intrinsic (`Q_s = D - W`), so it is improper: its
#' null space is the indicator of each connected component, and the model
#' says nothing about the residual mean within a component. That is
#' deliberate and cheap here, because the fitted and observed surfaces are
#' both normalized over the cells, so the per-week residual sum is zero to
#' within rounding and the null space carries no signal. It does mean the
#' generalized determinant is used, and \eqn{\kappa^2} is profiled against
#' the rank `n.t * (C - components)` rather than against `n.t * C`.
#'
#' @param rast.template the model grid, as passed to
#'   [imm.project.movement()]
#' @param idx.valid the in-model cells, as in `imm.prep$idx.valid`
#' @param queen if `TRUE` use eight-cell adjacency; the default is the
#'   four-cell rook adjacency
#' @param eigen if `TRUE`, also return `gamma`, the eigenvalues of the
#'   symmetrically normalized adjacency. These are needed only for a
#'   *proper* CAR - `OU.RSF.joint.mle(car.rho = "estimate")` or a fixed
#'   `car.rho` - and cost one dense eigendecomposition here instead of one
#'   per optimizer step, so they are not computed by default.
#'
#' @return A list with `ei`, `ej` (one entry per undirected edge, indexing
#'   positions in `idx.valid`), `deg`, `n.cells`, `n.comp` and `rank`
#'   (`n.cells - n.comp`).
#' @export
imm.icar.grid=function(rast.template,idx.valid,queen=FALSE,eigen=FALSE){
    rc=raster::rowColFromCell(rast.template,idx.valid)
    n=length(idx.valid)
    key=rc[,1]*1e6+rc[,2]
    ord=order(key); skey=key[ord]
    look=function(k){ p=findInterval(k,skey); ok=p>=1&p<=n; ok[ok]=skey[pmax(p[ok],1)]==k[ok]
                      out=rep(NA_integer_,length(k)); out[ok]=ord[p[ok]]; out }
    offs=if(queen) list(c(0,1),c(1,0),c(1,1),c(1,-1)) else list(c(0,1),c(1,0))
    ei=integer(0); ej=integer(0)
    for(d in offs){
        j=look((rc[,1]+d[1])*1e6+(rc[,2]+d[2]))
        keep=which(!is.na(j))
        ei=c(ei,keep); ej=c(ej,j[keep])
    }
    deg=tabulate(c(ei,ej),nbins=n)
    ## connected components by label propagation; avoids a `<<-` union-find,
    ## which at top level resolves against the search path rather than globalenv
    lab=seq_len(n)
    repeat{
        m=pmin(lab[ei],lab[ej])
        nl=lab
        for(k in seq_along(ei)){ nl[ei[k]]=min(nl[ei[k]],m[k]); nl[ej[k]]=min(nl[ej[k]],m[k]) }
        if(identical(nl,lab)) break
        lab=nl
    }
    n.comp=length(unique(lab))
    out=list(ei=ei,ej=ej,deg=deg,n.cells=n,n.comp=n.comp,rank=n-n.comp)
    if(eigen){
        ##  For a proper CAR, Q_s(rho) = D - rho W, the log-determinant has to
        ##  be recomputed whenever rho moves. It factors as
        ##    log|D - rho W| = sum(log d_i) + sum_k log(1 - rho gamma_k)
        ##  over the eigenvalues gamma of the symmetrically normalized
        ##  adjacency D^{-1/2} W D^{-1/2}, so one dense eigendecomposition here
        ##  makes every later evaluation an O(n) vector operation that is
        ##  differentiable in rho. gamma lies in [-1, 1], reaching 1 once per
        ##  connected component, which is where the intrinsic limit rho -> 1
        ##  becomes singular.
        A=matrix(0,n,n)
        A[cbind(ei,ej)]=1; A[cbind(ej,ei)]=1
        isd=1/sqrt(pmax(deg,1))
        out$gamma=eigen(A*outer(isd,isd),symmetric=TRUE,only.values=TRUE)$values
        out$log.det.D=sum(log(pmax(deg,1)))
    }
    out
}


## ===========================================================================
## Composite-likelihood weight for the eBird term
## ===========================================================================

#' Estimate the composite-likelihood weight for the eBird term
#'
#' `ebird.df` down-weights an eBird log-likelihood that treats
#' \eqn{n_t \times C} spatially and temporally correlated values as
#' independent. Choosing it by an effective-sample-size formula,
#' \eqn{c = 1/(\tau\sigma)}, needs a guess at the spatial correlation range,
#' and the answer moves by an order of magnitude on that guess. This function
#' estimates it from the data instead, by the Chandler-Bate magnitude
#' adjustment: rescale the independence log-likelihood so the composite
#' likelihood ratio statistic has the right mean.
#'
#' With \eqn{H} the negative Hessian of the eBird log-likelihood (the
#' information it CLAIMS, having assumed independence) and \eqn{J} the
#' variance of its score (the information it HAS),
#' \deqn{\hat c = p \,/\, \mathrm{tr}(\hat J \hat H^{-1}).}
#' Under independence and correct specification \eqn{J = H}, the trace is
#' \eqn{p} and \eqn{\hat c = 1}. For \eqn{n} observations whose dependence
#' costs a factor \eqn{\tau} in effective sample size, \eqn{H \propto n} and
#' \eqn{J \propto n\tau}, so \eqn{\hat c = 1/\tau} -- the estimator reduces to
#' the effective-sample-size correction without ever naming a correlation
#' range. Note that only \eqn{H} is inverted: \eqn{\hat J} may be, and here
#' is, rank deficient, which is what stops a full Godambe sandwich but does
#' not stop this.
#'
#' `J` is estimated by a Bartlett (Newey-West) HAC sum over the weekly score
#' contributions, with the year treated as a circle, so the dependence is
#' measured rather than assumed. Reporting it against the bandwidth is part
#' of the answer, not a robustness afterthought: `block = 1` drops every lag,
#' so it measures how far the variance model alone is from the truth --
#' heteroscedasticity and lack of fit, with no temporal dependence in it at
#' all -- and whatever that value is, it is not something a correlation
#' correction can fix. The rise from `block = 1` to larger bandwidths is the
#' part that is genuinely temporal dependence.
#'
#' @param imm.prep,OU.proj as for [OU.RSF.joint.mle()].
#' @param fit a fitted model from [OU.RSF.joint.mle()]; `alpha.hat`, `A.hat`
#'   and `tau2.hat` are read from it and held fixed.
#' @param blocks HAC bandwidths to report. A bandwidth of 1 uses no lags.
#' @param subspace which parameters to match information on. `"mean"` uses
#'   the `J` yearly-mean directions of the selection curves, `"all"` all
#'   `J * M` spline coefficients. `"mean"` is the default because `J` is
#'   estimated from 52 weekly scores: with `J * M` of them the HAC sum is
#'   rank deficient and \eqn{\mathrm{tr}(\hat J \hat H^{-1})} is biased
#'   downward (so \eqn{\hat c} is biased UP, toward too little
#'   down-weighting), while with `J` of them it is not.
#' @param device,soft.labels as for [OU.RSF.joint.mle()].
#'
#' @return a list with `c.hat` (a data frame of `block`, `trace`, `c.hat`),
#'   `p`, `H`, `U` (the `n.t` by `p` matrix of weekly scores), and `subspace`.
#' @export
OU.RSF.cl.weight=function(imm.prep,OU.proj,fit,blocks=c(1,2,4,8,12,16,26),
                          subspace=c("mean","all"),device=NULL,soft.labels=TRUE){
    if(!requireNamespace("torch",quietly=TRUE))
        stop("OU.RSF.cl.weight() requires the 'torch' package",call.=FALSE)
    subspace=match.arg(subspace)
    dev=if(is.null(device)){
        if(torch::cuda_is_available()) torch::torch_device("cuda") else torch::torch_device("cpu")
    }else device
    dbl=torch::torch_double()
    td=ou.rsf.torch.data(imm.prep,OU.proj,dev,dtype=dbl,soft.labels=soft.labels)
    n.t=td$n.t; J=nrow(fit$alpha.hat); M=ncol(fit$alpha.hat); p.full=J*M
    stopifnot(J>0,M>0)

    A=torch::torch_tensor(fit$A.hat,dtype=dbl,device=dev)
    tau2=fit$tau2.hat

    ##  The fitted surface at the fitted A, as a function of the selection
    ##  coefficients.  This mirrors ou.rsf.pieces() exactly; the scores have
    ##  to come from the objective that was actually optimized.
    pi.fn=function(al){
        lrsf=td$B$matmul(al$t())$matmul(td$L$t())
        rsf=torch::torch_exp(lrsf-lrsf$max(dim=2,keepdim=TRUE)[[1]])
        Z=torch::torch_bmm(td$U,torch::torch_bmm(td$V$transpose(2,3),rsf$unsqueeze(3)))
        wK=(A*td$pro$unsqueeze(1))$reshape(c(1,td$K,1))
        u=wK/torch::torch_clamp(Z,min=1e-30)
        torch::torch_bmm(td$V,torch::torch_bmm(td$U$transpose(2,3),u))$squeeze(3)*rsf
    }
    rss.by.week=function(al) torch::torch_sum(((td$obs-pi.fn(al))*td$ok)^2,dim=2)

    ##  The eBird log-likelihood is reported with tau^2 profiled out, but at
    ##  the optimum the score in alpha is the same as that of the Gaussian
    ##  log-likelihood at the fitted tau^2 (the envelope theorem), and the
    ##  latter is additive over weeks, which is what a HAC sum needs.  So
    ##      l_t = -rss_t / (2 tau^2) + const,   u_t = -grad(rss_t)/(2 tau^2),
    ##      H   = +hess(sum_t rss_t)/(2 tau^2).
    alpha=torch::torch_tensor(fit$alpha.hat,dtype=dbl,device=dev,requires_grad=TRUE)
    U=matrix(0,n.t,p.full)
    for(t in seq_len(n.t)){
        ##  autograd_grad() returns the gradient rather than accumulating into
        ##  alpha$grad, so there is nothing to zero between weeks.
        r=rss.by.week(alpha)[t]
        g=torch::autograd_grad(r,alpha)[[1]]
        U[t,]=as.numeric(as.matrix(g$cpu()))/(-2*tau2)
    }

    ##  H is the EXPECTED information, not the observed Hessian.  For a
    ##  Gaussian mean model the two differ by a term in (residual x d2pi),
    ##  which carries no information and, under misspecification, is large
    ##  enough to make the observed Hessian indefinite -- here it drove
    ##  tr(J H^-1) negative, which is meaningless.  The expected version
    ##
    ##      H = tau^-2 sum_{t,c} dpi_tc/dalpha (dpi_tc/dalpha)'
    ##
    ##  is the Gauss-Newton/Fisher information: positive semi-definite by
    ##  construction, and exactly equal to Var(score) when the observations
    ##  really are independent and the model correct, which is what makes
    ##  c.hat = 1 the right reference point.
    ##
    ##  dpi/dalpha in a given direction is a forward-mode derivative, built
    ##  here from two reverse-mode passes: differentiate <v, pi> in alpha to
    ##  get ga(v), then differentiate <ga(v), u> in v, which returns the
    ##  directional derivative of pi along u.
    v=torch::torch_zeros(c(n.t,td$C),dtype=dbl,device=dev,requires_grad=TRUE)
    gv=torch::autograd_grad(torch::torch_sum(v*pi.fn(alpha)),alpha,create_graph=TRUE)[[1]]
    D=matrix(0,n.t*td$C,p.full)
    for(k in seq_len(p.full)){
        uk=matrix(0,J,M); uk[k]=1          ## column-major, matching as.vector()
        ut=torch::torch_tensor(uk,dtype=dbl,device=dev)
        dk=torch::autograd_grad(torch::torch_sum(gv*ut),v,retain_graph=TRUE)[[1]]
        D[,k]=as.numeric(as.matrix((dk*td$ok)$cpu()))
    }
    H=crossprod(D)/tau2

    ##  Projection onto the reported subspace.  alpha is J x M and flattens
    ##  column-major, so the direction that reads off class j's yearly mean
    ##  puts imm.prep$w in the entries j, j+J, j+2J, ...
    P=if(subspace=="all") diag(p.full) else {
        w=as.numeric(imm.prep$w); Pm=matrix(0,p.full,J)
        for(j in seq_len(J)) Pm[j+J*(seq_len(M)-1),j]=w
        sweep(Pm,2,sqrt(colSums(Pm^2)),"/")
    }
    Hs=t(P)%*%H%*%P; Us=U%*%P; p=ncol(P)
    Hi=tryCatch(solve(Hs),error=function(e)
        stop("the Hessian on this subspace is singular; try subspace = \"mean\"",call.=FALSE))

    ##  Bartlett HAC over the weekly scores, with the year as a circle.
    gam=function(k){
        idx=((seq_len(n.t)-1-k)%%n.t)+1
        t(Us)%*%Us[idx,,drop=FALSE]
    }
    out=do.call(rbind,lapply(blocks,function(L){
        Jh=gam(0)
        if(L>1) for(k in seq_len(L-1)){
            G=gam(k); Jh=Jh+(1-k/L)*(G+t(G))
        }
        tr=sum(diag(Jh%*%Hi))
        data.frame(block=L,trace=tr,c.hat=p/tr)
    }))
    list(c.hat=out,p=p,H=Hs,U=Us,subspace=subspace,tau2=tau2)
}


## ===========================================================================
## Choosing the composite-likelihood weight
## ===========================================================================

#' Choose the composite-likelihood weight for the eBird term
#'
#' The weight \eqn{c} in \eqn{\ell^c = c\,\ell^{\mathrm{eBird}} +
#' \ell^{\mathrm{tel}} - \mathcal{P}} has to do two different jobs, and a rule
#' that addresses only one of them can land badly on a new data set. This
#' function applies a criterion for each and takes the smaller.
#'
#' \strong{The information criterion.} The eBird term treats
#' \eqn{n_t \times C} dependent values as independent, so it overstates its own
#' information. The Chandler-Bate magnitude adjustment
#' \eqn{\hat c_{\mathrm{CB}} = p / \mathrm{tr}(\hat J \hat H^{-1})}
#' rescales it so the composite likelihood ratio has the right mean
#' ([OU.RSF.cl.weight()] computes it). Under independence and correct
#' specification \eqn{J = H} and \eqn{\hat c_{\mathrm{CB}} = 1}; dependence
#' costing a factor \eqn{\tau} in effective sample size gives
#' \eqn{\hat c_{\mathrm{CB}} = 1/\tau}, so it reduces to the
#' effective-sample-size correction without anyone having to guess a spatial
#' correlation range. It needs selection coefficients to take a score of, so
#' it is available only when `fit.rsf = TRUE`.
#'
#' \strong{The identification criterion.} The first criterion is about how
#' much information eBird has. It says nothing about the second job, which is
#' that eBird has \emph{no} information of a particular kind: it cannot say
#' which wintering birds become which breeding birds, so the mixture weights
#' `A` -- and hence migratory connectivity -- are identified by the telemetry
#' term alone. Profiling the UNSCALED telemetry log-likelihood against
#' \eqn{c} shows this directly. It is flat for small \eqn{c}, where the
#' telemetry term sits at its own optimum, and falls away above a knee, where
#' eBird starts to overrule it. `c.knee` is the largest grid value still
#' within `knee.tol` of that floor, and the guard is `c.knee / safety`.
#'
#' The returned weight is `min(c.cl, c.guard)`. On the long-billed curlew data
#' the two criteria disagree -- the information criterion alone would sit
#' above the knee -- which is the case the guard exists for.
#'
#' @param imm.prep,OU.proj,OU.pop.fit as for [OU.RSF.joint.mle()].
#' @param c.grid weights to profile over, descending in influence. The default
#'   spans five decades at half-decade steps.
#' @param fit.rsf fit with selection (`TRUE`, the default) or without. With
#'   `FALSE` there are no selection coefficients, so only the identification
#'   criterion is available.
#' @param lambda.s.eff,lambda.r.eff penalties per unit \eqn{c}. The selection
#'   coefficients respond to \eqn{\lambda/c}, not to \eqn{\lambda}, so holding
#'   the ratio fixed is what keeps the smoothing comparable across the
#'   profile; the fit at grid point `cv` uses `lambda.s = lambda.s.eff * cv`.
#' @param knee.tol how far below its floor the telemetry log-likelihood may
#'   fall before a grid point counts as past the knee, in log-likelihood
#'   units. The default of 2 is the usual likelihood-ratio scale.
#' @param safety how far below the knee to sit, as a divisor. The default of
#'   10 is one decade.
#' @param cl.weight compute the Chandler-Bate criterion. It is much the
#'   slowest part, so set `FALSE` for a quick profile.
#' @details With `fit.rsf = FALSE` and an `OU.proj` carrying no low-rank
#'   availability, the profile dispatches to [OU.joint.mle()]'s base-R
#'   backend and needs no \pkg{torch} install, exactly as that function
#'   does.
#' @param blocks,subspace passed to [OU.RSF.cl.weight()].
#' @param total.steps,tol,device,soft.labels as for [OU.RSF.joint.mle()].
#' @param verbose print each grid point as it is fitted.
#'
#' @return A list with `ebird.df` (the weight to use), `c.cl`, `c.knee`,
#'   `c.guard`, `ll.floor`, `profile` (a data frame of `c`, `ll.telem`, `rss`
#'   and `converged`), `cl` (the [OU.RSF.cl.weight()] output, or `NULL`) and
#'   `fit.knee` (the fit at the knee, reusable as an `init.fit`).
#' @export
OU.select.ebird.df=function(imm.prep,OU.proj,OU.pop.fit=NULL,
                            c.grid=10^seq(-5,0,by=0.5),fit.rsf=TRUE,
                            lambda.s.eff=0,lambda.r.eff=0,
                            knee.tol=2,safety=10,cl.weight=fit.rsf,
                            blocks=c(1,2,4,8,12,16,26),subspace=c("mean","all"),
                            total.steps=3000,tol=1e-7,device=NULL,
                            soft.labels=TRUE,verbose=TRUE){
    subspace=match.arg(subspace)
    c.grid=sort(unique(c.grid))
    if(any(c.grid<=0)||any(c.grid>1)) stop("c.grid must lie in (0, 1]",call.=FALSE)
    if(cl.weight&&!fit.rsf)
        stop("the Chandler-Bate criterion needs selection coefficients to take ",
             "a score of; use fit.rsf = TRUE, or cl.weight = FALSE to rely on ",
             "the identification criterion alone",call.=FALSE)
    ##  Dispatch exactly as OU.joint.mle() does: without the low-rank
    ##  availability there is no torch path, and a no-selection profile can
    ##  run entirely in base R.  That keeps this usable from the OU vignette,
    ##  which advertises that it needs no torch install.
    use.torch=fit.rsf||!is.null(OU.proj$U)
    dev=NULL; td=NULL; qf=NULL
    if(!use.torch){
        ##  The base backend rebuilds the availability quadratic form on every
        ##  call unless it is handed one, and that form is much the most
        ##  expensive part of a no-selection fit.  It does not depend on c, so
        ##  it is built once here and reused across the profile -- the base-R
        ##  counterpart of sharing one torch.data below.
        qf=ou.quadform(OU.proj,imm.prep,verbose=FALSE)
    }
    if(use.torch){
        if(!requireNamespace("torch",quietly=TRUE))
            stop("profiling a model with selection needs the 'torch' package",call.=FALSE)
        dev=if(is.null(device)){
            if(torch::cuda_is_available()) torch::torch_device("cuda") else
                torch::torch_device("cpu")
        }else device
        ##  One torch.data for the whole profile: the availability factors,
        ##  the spline basis and the cell indexing do not depend on c, and
        ##  rebuilding them per grid point would dominate the cost.
        td=ou.rsf.torch.data(imm.prep,OU.proj,dev,soft.labels=soft.labels)
    }

    prof=data.frame(c=c.grid,ll.telem=NA_real_,rss=NA_real_,converged=NA)
    fits=vector("list",length(c.grid))
    for(i in seq_along(c.grid)){
        cv=c.grid[i]
        f=if(use.torch)
            OU.RSF.joint.mle(imm.prep,OU.proj,OU.pop.fit,fit.rsf=fit.rsf,
                             lambda.s=lambda.s.eff*cv,lambda.r=lambda.r.eff*cv,
                             ebird.df=cv,total.steps=total.steps,tol=tol,
                             torch.data=td)
          else
            OU.joint.mle.base(imm.prep,OU.proj,OU.pop.fit,ebird.df=cv,qf=qf)
        fits[[i]]=f
        prof$ll.telem[i]=f$ll.telem; prof$rss[i]=f$rss
        prof$converged[i]=isTRUE(f$converged)&&!isTRUE(f$diverged)
        if(verbose) cat(sprintf("  c = %-9.3g ll.telem %10.1f  rss %9.5g%s\n",
                                cv,f$ll.telem,f$rss,
                                if(prof$converged[i]) "" else "  (not converged)"))
    }
    ##  The floor is the telemetry term's own optimum, approached as c -> 0.
    ##  Taking the maximum over the grid rather than the smallest grid point
    ##  keeps this right if the profile is not perfectly monotone, which it
    ##  need not be when a fit stops on its step cap.
    ll.floor=max(prof$ll.telem,na.rm=TRUE)
    ok=which(prof$ll.telem>=ll.floor-knee.tol)
    c.knee=max(prof$c[ok])
    i.knee=which(prof$c==c.knee)[1]
    c.guard=c.knee/safety
    if(c.knee==max(c.grid))
        warning("the telemetry log-likelihood is flat across the whole grid, so ",
                "the knee is at its top end and the guard is not identified; ",
                "extend c.grid upwards",call.=FALSE)

    c.cl=NA_real_; cl=NULL
    if(cl.weight){
        ##  Evaluated at the fit AT the knee: the most eBird weight the
        ##  telemetry term still tolerates, and so the least extrapolated
        ##  point at which to ask how much information eBird really has.
        ##  One pass, not iterated to a fixed point -- see OU.RSF.cl.weight().
        cl=OU.RSF.cl.weight(imm.prep,OU.proj,fits[[i.knee]],blocks=blocks,
                            subspace=subspace,device=dev,soft.labels=soft.labels)
        c.cl=stats::median(cl$c.hat$c.hat)
    }
    ebird.df=min(c(c.cl,c.guard),na.rm=TRUE)
    if(verbose){
        cat(sprintf("\n  telemetry floor %.1f; knee at c = %.3g; guard = knee/%g = %.3g\n",
                    ll.floor,c.knee,safety,c.guard))
        if(cl.weight) cat(sprintf("  Chandler-Bate (median over bandwidths) = %.3g\n",c.cl))
        cat(sprintf("  chosen c = %.3g (%s)\n",ebird.df,
                    if(is.na(c.cl)||c.guard<=c.cl) "identification guard" else "Chandler-Bate"))
    }
    list(ebird.df=ebird.df,c.cl=c.cl,c.knee=c.knee,c.guard=c.guard,
         ll.floor=ll.floor,profile=prof,cl=cl,fit.knee=fits[[i.knee]],
         knee.tol=knee.tol,safety=safety)
}
