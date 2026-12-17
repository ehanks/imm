#' Evaluate a tensor-product 2-d basis
#'
#' Evaluates a 2-d basis that is the componentwise multiplication of two
#' 1-d bases.
#'
#' @param xy two-column matrix/data.frame of (x,y) locations to evaluate
#'   the basis at
#' @param basis.x,basis.y `fda` B-spline basis objects (e.g. from
#'   `fda::create.bspline.basis()`) for the x and y directions
#'
#' @return A matrix (`nrow(xy)` x `basis.x$nbasis * basis.y$nbasis`) of
#'   basis functions evaluated at `xy`, with columns named `"x<i>y<j>"`
#' @examples
#' basis.x <- fda::create.bspline.basis(c(0, 10), nbasis = 4)
#' basis.y <- fda::create.bspline.basis(c(0, 10), nbasis = 4)
#' xy <- cbind(x = c(1, 5, 9), y = c(2, 5, 8))
#' Psi <- eval.2d.basis(xy, basis.x, basis.y)
#' dim(Psi)
#' @export
eval.2d.basis=function(xy,basis.x,basis.y){
    x=xy[,1]
    y=xy[,2]
    xvals=eval.basis(x,basis.x)
    yvals=eval.basis(y,basis.y)
    ##
    n.x=basis.x$nbasis
    n.y=basis.y$nbasis
    ##
    Psi=matrix(NA,nrow(xy),n.x*n.y)
    colnames(Psi)=1:ncol(Psi)
    ## function for column index
    col.idx=function(i,j){
        n.x*(j-1)+i
    }
    ##
    for(i in 1:n.x){
        for(j in 1:n.y){
            colnames(Psi)[col.idx(i,j)]=paste("x",i,"y",j,sep="")
            Psi[,col.idx(i,j)]=xvals[,i]*yvals[,j]
        }
    }
    Psi
}



#' Project fitted individual movement models forward in time
#'
#' Projects fitted individual movement models forward in time, dispatching
#' to the appropriate method based on `move.model`.
#'
#' @param imm.combined output of [imm.fit.pop()] (the combined list,
#'   containing `"ani.list"` and `"NAME.pop.fit"`)
#' @param move.model (required) name of the movement model to project;
#'   current options are `"nimm"`, `"OU"` (see [ou.eq24.lowrank()]),
#'   `"OU-RSF"` (identical to `"OU"` at this stage; the result is then
#'   interpreted as an availability distribution, see
#'   [OU.RSF.joint.mle()]), and `"ssf"`
#' @param t.idx Julian days to project the distribution for (`"nimm"`; as
#'   in [imm.project.clust()])
#' @param n.basis.x,n.basis.y number of B-spline basis functions in the x
#'   and y directions (`"nimm"`; as in [imm.project.clust()])
#' @param b1.vec,b2.vec,t.vec,rast.template,idx.oob `"OU"`/`"OU-RSF"` only
#'   (`b1.vec`, `b2.vec`, `t.vec` required); see [ou.eq24.lowrank()]. If
#'   `rast.template` is `NULL` (the default), `imm.combined$weekly.crop.utm[[1]]`
#'   is trimmed to its valid-data extent (`raster::trim()`) and used, with
#'   its own `NA` cells (which, after trimming, are genuine gaps rather than
#'   reprojection padding) as `idx.oob` if `idx.oob` is not supplied.
#' @param delta.w `"OU"`/`"OU-RSF"` only: persistence of the winter
#'   attractor (see [ou.eq24.dist()]); if `NULL` (default), the estimate
#'   in `imm.combined$OU.pop.fit$delta.w` is used
#' @param lowrank.tol,device `"OU"`/`"OU-RSF"` only: as `tol` and `device`
#'   in [ou.eq24.lowrank()]
#'
#' @return If `move.model` is `"nimm"`, runs [imm.project.clust()] and
#'   returns the list it returns. If `"OU"`/`"OU-RSF"`, returns the
#'   low-rank availability from [ou.eq24.lowrank()].
#' @examples
#' \dontrun{
#' ## needs the full combined object from imm.combine() + imm.fit.pop();
#' ##  see vignette("OU-RSF-mallard") or vignette("nimm-example")
#' OU.proj <- imm.project.movement(combined, move.model = "OU",
#'                                  b1.vec = b1.vec, b2.vec = b2.vec, t.vec = t.vec)
#' }
#' @export
imm.project.movement=function(imm.combined,move.model,t.idx=seq(14,365,by=7),n.basis.x,n.basis.y,
                               b1.vec=NULL,b2.vec=NULL,t.vec=NULL,rast.template=NULL,
                               idx.oob=NULL,delta.w=NULL,lowrank.tol=1e-5,device=NULL){
    if(missing(move.model)) move.model=NULL
    check.move.model(move.model)
    ## "OU-RSF" shares everything up to and including this stage with
    ##  "OU" (its population fit is stored as OU.pop.fit); what is built
    ##  here is then read as an availability distribution
    if(move.model=="OU-RSF") move.model="OU"
    imm.clust=imm.combined[[paste0(move.model,".pop.fit")]]
    out=NULL
    if(move.model=="nimm"){
        out=imm.project.clust(imm.combined,imm.clust,n.basis.x=n.basis.x,n.basis.y=n.basis.y,t.idx=t.idx)
    }
    if(move.model=="OU"){
        if(is.null(imm.clust)) stop("no OU.pop.fit in imm.combined; run imm.fit.pop() first")
        if(is.null(b1.vec)||is.null(b2.vec)||is.null(t.vec))
            stop("b1.vec, b2.vec and t.vec are required for move.model='OU'/'OU-RSF'")
        if(is.null(rast.template)){
            rast.template=raster::trim(imm.combined$weekly.crop.utm[[1]])
            if(is.null(idx.oob)) idx.oob=which(is.na(raster::values(rast.template)))
        }
        if(is.null(idx.oob)) idx.oob=integer(0)
        if(is.null(delta.w)) delta.w=imm.clust$delta.w
        if(is.null(delta.w)) stop("no delta.w given, and none in OU.pop.fit")
        out=ou.eq24.lowrank(imm.clust$gmm.winter,imm.clust$gmm.summer,b1.vec,b2.vec,
                            imm.clust$theta.by.wcluster,imm.clust$sigma.by.wcluster,t.vec,
                            rast.template,idx.oob=idx.oob,delta.w=delta.w,tol=lowrank.tol,device=device)
    }
    if(move.model=="ssf"){
        cat("SSF models are not yet implemented\n")
    }
    out
}



#' Project movement clusters onto a raster grid via a spatial spline basis
#'
#' Builds 2-d B-spline bases over the study area, evaluates them at the
#' raster grid cells with nonzero week-1 eBird population (`xy.init`), and
#' combines them with the movement clusters (`imm.clust`, from
#' [nimm.cluster.movement()]) to build the projected weekly distributions
#' `HD` and `PHD`.
#'
#' @param imm.combined.data list output from [imm.combine()] (uses
#'   `weekly.crop.utm`)
#' @param imm.clust list output from [nimm.cluster.movement()] (uses
#'   `n.clust`, `mns`, `s2vals` - each a list of `n.clust` 2-row (X,Y)
#'   matrices)
#' @param n.basis.x number of B-spline basis functions in the x direction
#' @param n.basis.y number of B-spline basis functions in the y direction
#' @param t.idx Julian days (columns of `lat.clean`/`lon.clean`) to project
#'   the distribution for
#' @param return.HD if `TRUE`, also return the full `HD` array. It is not
#'   needed for fitting (only `PHD` is), and it is large (`n.init x n.clust x
#'   n.cell x length(t.idx)` doubles: about 1.7 GB for the mallard example),
#'   so by default it is not stored; any part of it can be recomputed later
#'   with [nimm.HD()].
#'
#' @return A list:
#'   * `HD` - (only if `return.HD = TRUE`, otherwise `NULL`)
#'     array`[n.init, n.clust, ncell(weekly.crop.utm), length(t.idx)]`:
#'     proportion of birds who started at the k-th nonzero raster grid cell
#'     and were in movement cluster a, located in raster cell r at week t
#'   * `PHD` - array`[n.basis, n.clust, ncell(weekly.crop.utm), length(t.idx)]`:
#'     `HD` projected onto the spline basis (`t(Psi) %*% HD[,a,,t]`)
#'   * `t.idx`, and `mns.t`, `s2.t`, `xy.init.utm`, `xy.target.utm`,
#'     `pop.init` - what [nimm.HD()] needs to recompute `HD`
#'   * `Psi` - basis functions evaluated at `xy.init` (`n.init x n.basis`)
#'   * `basis.x`, `basis.y` - `fda` B-spline basis objects
#'   * `xy.rast`, `pop.week1` - raster grid cell centers and the
#'     (renormalized) week-1 population distribution over those cells
#'   * `idx.nonzero`, `xy.init` - indices (into `xy.rast`) and locations of
#'     the raster cells with nonzero week-1 population (the starting
#'     locations used for `HD`/`PHD`/`Psi`)
#' @examples
#' \dontrun{
#' ## needs a real combined object and a nimm.cluster.movement() fit;
#' ##  see vignette("nimm-example")
#' nimm.proj <- imm.project.clust(combined, nimm.pop.fit, n.basis.x = 5, n.basis.y = 5)
#' }
#' @export
imm.project.clust=function(imm.combined.data,imm.clust,n.basis.x,n.basis.y,t.idx=seq(14,365,by=7),
                           return.HD=FALSE){
    weekly.crop.utm=imm.combined.data$weekly.crop.utm

    n.clust=imm.clust$n.clust
    mns=imm.clust$mns
    s2vals=imm.clust$s2vals

    ## centers of all raster grid cells
    xy.rast=xyFromCell(weekly.crop.utm,cell=1:ncell(weekly.crop.utm))

    ## making all NA values in raster =0
    values(weekly.crop.utm)[is.na(values(weekly.crop.utm))]=0

    ## making each week sum to 1
    V=values(weekly.crop.utm)
    week.sums=apply(V,2,sum)
    V=t(t(V)/week.sums)
    values(weekly.crop.utm)=V

    ## population distribution at week 1
    pop.week1=values(weekly.crop.utm)[,1]

    ## which cells have nonzero starting distributions
    idx.nonzero=which(pop.week1>0)

    ## starting locations
    xy.init=xy.rast[idx.nonzero,]

    ## making spatial splines, evaluated at the nonzero starting locations
    basis.x=create.bspline.basis(range(xy.init[,1]),nbasis=n.basis.x)
    plot(basis.x)
    basis.y=create.bspline.basis(range(xy.init[,2]),nbasis=n.basis.y)
    plot(basis.y)
    Psi=eval.2d.basis(xy.init,basis.x,basis.y)

    n.basis=ncol(Psi)
    n.init=nrow(Psi)
    n.cell=ncell(weekly.crop.utm)

    ## weekly.crop.utm is a regular raster grid, so each cell's x-coordinate
    ##  depends only on its column and its y-coordinate only on its row.
    ##  This lets the 2-d MVN density below (which has a diagonal covariance,
    ##  so it factors into a product of two 1-d normal densities) be built
    ##  from two small (n.init x n.col) and (n.init x n.row) pieces instead
    ##  of one huge (n.init x n.cell) one - computed once here since it only
    ##  depends on raster geometry and idx.nonzero, not on (a,t).
    n.col=ncol(weekly.crop.utm)
    n.row=nrow(weekly.crop.utm)
    x.grid=xFromCol(weekly.crop.utm,1:n.col)
    y.grid=yFromRow(weekly.crop.utm,1:n.row)
    col.idx.init=colFromCell(weekly.crop.utm,idx.nonzero)
    row.idx.init=rowFromCell(weekly.crop.utm,idx.nonzero)
    col.idx.cell=colFromCell(weekly.crop.utm,1:n.cell)
    row.idx.cell=rowFromCell(weekly.crop.utm,1:n.cell)

    ##
    ## making "HD" - called "Q" in the manuscript
    ##
    ## HD[k,a,r,t]=proportion of birds who
    ##                started at the k-th nonzero raster grid cell
    ##                and were in movement cluster "a"
    ##                who
    ##                are located in grid cell "r" at week "t"
    ##
    ## PHD[k,a,r,t]=proportion of birds who
    ##                come from the k-th spatial B-spline on week 1
    ##                and were in movement cluster "a"
    ##                who
    ##                are located in grid cell "r" at week "t"
    ##
    ##  Note that this is from Mclust, which has a different variance for each time
    ##  Also note that I'm doing this weekly
    ##
    HD=if(return.HD) array(NA,dim=c(n.init,n.clust,n.cell,length(t.idx))) else NULL
    PHD=array(NA,dim=c(n.basis,n.clust,n.cell,length(t.idx)))
    cat("Calculating movement probabilities for times:\n")
    for(t in 1:length(t.idx)){
        cat(t.idx[t]," ")
        for(a in 1:n.clust){
            ## find MVN density of raster grid cells for model
            ## N(raster xy , mean=initial xy+(mean of cluster a at time t),var=variance at time t)
            ## mn.disp/var.disp don't depend on the starting cell c, so this
            ## is computed once per (a,t) rather than inside a loop over c
            mn.disp=c(mns[[a]][1,t.idx[t]],mns[[a]][2,t.idx[t]])
            var.disp=c(s2vals[[a]][1,t.idx[t]],s2vals[[a]][2,t.idx[t]])
            sd.disp=sqrt(var.disp)

            ## Since sigma=diag(var.disp), the bivariate normal density
            ## factors into a product of two univariate normal densities
            ## (one per dimension):
            ##   dmvnorm(xy.rast[r,]; xy.init[c,]+mn.disp, diag(var.disp))
            ##     = dnorm(xy.rast[r,1]; xy.init[c,1]+mn.disp[1], sd.disp[1])
            ##     * dnorm(xy.rast[r,2]; xy.init[c,2]+mn.disp[2], sd.disp[2])
            ## and because the raster is a regular grid (x depends only on
            ## column, y only on row), fx/fy below need only be computed on
            ## the small (n.init x n.col)/(n.init x n.row) grids rather than
            ## the full (n.init x n.cell) one - fx[,col.idx.cell] then just
            ## replicates columns out to full raster-cell resolution. The
            ## normal densities' normalizing constants are dropped since
            ## they're identical across each row's sum below and so cancel;
            ## the exponent is always <=0, so exp() can't overflow and no
            ## row-max subtraction is needed for numerical stability.
            fx=exp(-0.5*(outer(x.grid[col.idx.init]+mn.disp[1],x.grid,"-")/sd.disp[1])^2)
            fy=exp(-0.5*(outer(y.grid[row.idx.init]+mn.disp[2],y.grid,"-")/sd.disp[2])^2)

            ## row-wise (per starting cell c) normalization of the
            ## discretized MVN; row sums factor the same way as the density
            ## itself, so they're obtained from fx/fy without ever forming
            ## the full-size matrix. Folding the population scaling in here
            ## (on the small fx) means the expansion to full raster
            ## resolution below is a single pass, not three.
            scale.vec=pop.week1[idx.nonzero]/(rowSums(fx)*rowSums(fy))
            fx.scaled=fx*scale.vec

            VV=fx.scaled[,col.idx.cell]*fy[,row.idx.cell]

            if(return.HD) HD[,a,,t]=VV
            PHD[,a,,t]=crossprod(Psi,VV)
        }
    }
    cat("\n")

    mom=nimm.moments(imm.clust,t.idx)
    list(HD=HD,PHD=PHD,Psi=Psi,basis.x=basis.x,basis.y=basis.y,xy.rast=xy.rast,pop.week1=pop.week1,
         idx.nonzero=idx.nonzero,xy.init=xy.init,t.idx=t.idx,
         mns.t=mom$mn,s2.t=mom$s2,xy.init.utm=xy.init,xy.target.utm=xy.rast,pop.init=pop.week1[idx.nonzero])
}



## Movement-cluster displacement means and variances at the projection
##  times: arrays [n.clust, 2 (x,y), length(t.idx)]
nimm.moments=function(imm.clust,t.idx){
    n.clust=imm.clust$n.clust
    mn=s2=array(0,c(n.clust,2,length(t.idx)))
    for(a in seq_len(n.clust)){
        mn[a,,]=imm.clust$mns[[a]][,t.idx,drop=FALSE]
        s2[a,,]=imm.clust$s2vals[[a]][,t.idx,drop=FALSE]
    }
    list(mn=mn,s2=s2)
}



## One (cluster, time) block of HD: rows = starting cells (UTM xy.init,
##  week-1 population pop.init), columns = target cells (UTM xy.target).
##  Each row is the discretized N(start + mn, diag(s2)) density, normalized
##  over the target cells (in log space) and scaled by the starting cell's
##  population.
nimm.hd.block=function(xy.init,xy.target,pop.init,mn,s2){
    sd=sqrt(s2)
    log.f=-0.5*(outer(xy.init[,1]+mn[1],xy.target[,1],"-")/sd[1])^2-
        0.5*(outer(xy.init[,2]+mn[2],xy.target[,2],"-")/sd[2])^2
    ff=exp(log.f-apply(log.f,1,max))
    ff/rowSums(ff)*pop.init
}



#' Recompute projected movement distributions (`HD`) on demand
#'
#' The full projected-movement array `HD` (proportion of birds that started
#' in each starting cell, in each movement cluster, located in each cell at
#' each time) is large and is not needed for fitting, so
#' [imm.project.clust()] and [imm.project.latlon()] do not store it by
#' default. `nimm.HD()` recomputes any part of it from the small pieces they
#' do store: for example one starting cell for a plot, or every starting cell
#' for one week.
#'
#' @param imm.proj output of [imm.project.movement()]/[imm.project.clust()]
#'   (UTM grid) or [imm.project.latlon()] (lat/lon grid)
#' @param k starting cells: indices into `imm.proj$idx.nonzero` (default:
#'   all)
#' @param clust movement clusters (default: all)
#' @param t time indices into `imm.proj$t.idx` (default: all)
#'
#' @return An array`[length(k), length(clust), n.cell, length(t)]`: the
#'   same values as `HD[k, clust, , t]` would have been (up to floating-point
#'   rounding)
#' @examples
#' \dontrun{
#' ## see vignette("nimm-example")
#' V <- nimm.HD(nimm.proj, k = 280, clust = 1)[1, 1, , ]   # n.cell x weeks
#' }
#' @export
nimm.HD=function(imm.proj,k=NULL,clust=NULL,t=NULL){
    if(is.null(imm.proj$mns.t))
        stop("imm.proj has no stored movement moments; rerun imm.project.movement()/imm.project.latlon()")
    if(is.null(k)) k=seq_len(nrow(imm.proj$xy.init.utm))
    if(is.null(clust)) clust=seq_len(dim(imm.proj$mns.t)[1])
    if(is.null(t)) t=seq_len(dim(imm.proj$mns.t)[3])
    xy.init=imm.proj$xy.init.utm[k,,drop=FALSE]
    pop.init=imm.proj$pop.init[k]
    n.cell=nrow(imm.proj$xy.target.utm)
    out=array(0,c(length(k),length(clust),n.cell,length(t)))
    for(it in seq_along(t)) for(ia in seq_along(clust)){
        out[,ia,,it]=nimm.hd.block(xy.init,imm.proj$xy.target.utm,pop.init,
                                   imm.proj$mns.t[clust[ia],,t[it]],imm.proj$s2.t[clust[ia],,t[it]])
    }
    out
}



#' Plot a projected movement distribution
#'
#' Illustrative plot of the output of [imm.project.movement()] (or
#' [imm.project.clust()]): for the given starting raster grid cell `k`,
#' plots the projected spatial probability surface (`HD[k,a,,t]`) for each
#' movement cluster `a` in `clust.idx`, at each time index in `t.idx.plot`.
#'
#' @param proj.out list output of [imm.project.movement()]/
#'   [imm.project.clust()] (uses `HD`, `Psi`)
#' @param R template raster to plot on (one layer; its values are
#'   overwritten for each plot)
#' @param t.idx.plot subset of time indices (into `HD`/`PHD`'s 4th
#'   dimension) to plot
#' @param k starting raster grid cell (index into `HD`'s 1st
#'   dimension/`idx.nonzero`) to plot projections from
#' @param clust.idx which movement cluster(s) (index into `HD`'s 2nd
#'   dimension) to plot; defaults to all clusters
#'
#' @return `NULL`; called for the plotting side effect
#' @examples
#' \dontrun{
#' ## needs the output of imm.project.movement()/imm.project.clust();
#' ##  see vignette("nimm-example")
#' plot_projected_move(nimm.proj, R = combined$weekly.crop.utm[[1]], k = 1)
#' }
#' @export
plot_projected_move=function(proj.out,R,t.idx.plot=seq(4,48,by=4),k,clust.idx=seq_len(dim(proj.out$PHD)[2])){
    HD=proj.out$HD

    plot.traj=function(k,a){
        ## HD is not stored by default; recompute just this slice
        V=if(is.null(HD)) nimm.HD(proj.out,k=k,clust=a)[1,1,,] else HD[k,a,,]
        par(mfrow=c(3,4))
        for(t in t.idx.plot){
            raster::values(R)=V[,t]
            raster::plot(R,main=t)
        }
    }

    ## visualize the probabilities of birds starting in grid cell k
    ##  if they moved using different cluster movement patterns
    ##  over the course of the year
    for(a in clust.idx){
        plot.traj(k,a)
    }
}



#' Project movement distributions onto the lat/lon eBird raster
#'
#' Lat/lon versions of the projected movement distributions from
#' [imm.project.movement()], for plotting and prediction on the lat/lon
#' eBird raster (`weekly.crop.ll`) instead of the UTM one.
#'
#' Each lat/lon raster cell center is projected to UTM (the animals'
#' `crs.utm`), and the same movement model (the movement clusters in
#' `imm.combined$nimm.pop.fit`) and the same UTM spline basis (`basis.x`,
#' `basis.y` in `imm.proj`) are used, so the lat/lon objects line up with
#' `beta.hat` from [imm.joint.mle()].
#'
#' @param imm.combined output of [imm.combine()], after [imm.fit.pop()]
#'   (uses `weekly.crop.ll`, `ani.list[[1]]$crs.utm`, and the movement
#'   clusters in `nimm.pop.fit`)
#' @param imm.proj output of [imm.project.movement()] (uses `basis.x`,
#'   `basis.y`)
#' @param move.model movement model (`"nimm"` only, for now)
#' @param t.idx Julian days to project to (use the same `t.idx` as in
#'   [imm.project.movement()])
#' @param beta.hat optional fitted cluster probabilities (`n.basis x
#'   n.clust`, from [imm.joint.mle()]). If given, the cluster mixture
#'   `HD.mix` is returned (see Value), built one (cluster, time) block at a
#'   time, so the full `HD` is never needed.
#' @param return.HD if `TRUE`, also return the full `HD` array. It is large
#'   (about 2.2 GB for the mallard example) and is not stored by default; any
#'   part of it can be recomputed with [nimm.HD()].
#'
#' @return A list:
#'   * `HD` - (only if `return.HD = TRUE`, otherwise `NULL`)
#'     array`[n.init, n.clust, ncell(weekly.crop.ll), length(t.idx)]`:
#'     proportion of birds who started at the k-th nonzero lat/lon raster
#'     cell (`idx.nonzero[k]`) and were in movement cluster a, located in
#'     lat/lon raster cell r at time t (as `HD` from [imm.project.movement()],
#'     on the lat/lon grid)
#'   * `HD.mix` - (only if `beta.hat` is given) array`[n.init,
#'     ncell(weekly.crop.ll), length(t.idx)]`: `HD` averaged over the
#'     clusters, weighted by each starting cell's fitted cluster
#'     probabilities `Psi %*% beta.hat` - the proportion of the population
#'     that started in cell `idx.nonzero[k]` and is in cell r at time t
#'   * `t.idx`, `mns.t`, `s2.t`, `xy.init.utm`, `xy.target.utm`, `pop.init` -
#'     what [nimm.HD()] needs to recompute `HD`
#'   * `Psi` - UTM spline basis evaluated at the UTM-projected lat/lon
#'     starting cells (`n.init x n.basis`), so `Psi %*% beta.hat` gives the
#'     cluster probabilities for each lat/lon starting cell. Cells outside
#'     the basis range are moved to its edge.
#'   * `xy.rast` - lat/lon raster cell centers (lon, lat)
#'   * `xy.rast.utm` - the same cell centers in UTM
#'   * `pop.week1` - week-1 population distribution over the lat/lon cells
#'     (`NA` set to 0, renormalized to sum to 1)
#'   * `idx.nonzero` - lat/lon cells with nonzero week-1 population (the
#'     starting cells used for `HD` and `Psi`)
#'   * `R` - one-layer lat/lon template raster (`weekly.crop.ll[[1]]`)
#'   * `t.idx` - Julian days of `HD`'s 4th dimension
#' @examples
#' \dontrun{
#' ## needs the full combined object and an imm.project.clust() fit;
#' ##  see vignette("nimm-example")
#' nimm.proj.ll <- imm.project.latlon(combined, nimm.proj)
#' }
#' @export
imm.project.latlon=function(imm.combined,imm.proj,move.model="nimm",t.idx=seq(14,365,by=7),
                            beta.hat=NULL,return.HD=FALSE){
    if(move.model!="nimm"){
        stop("imm.project.latlon is only implemented for move.model='nimm'")
    }
    weekly.crop.ll=imm.combined$weekly.crop.ll
    crs.utm=imm.combined$ani.list[[1]]$crs.utm
    imm.clust=imm.combined[[paste0(move.model,".pop.fit")]]
    n.clust=imm.clust$n.clust
    mns=imm.clust$mns
    s2vals=imm.clust$s2vals
    basis.x=imm.proj$basis.x
    basis.y=imm.proj$basis.y

    ## lat/lon cell centers, and the same points in UTM
    xy.rast=xyFromCell(weekly.crop.ll,cell=1:ncell(weekly.crop.ll))
    xy.rast.utm=st_coordinates(st_transform(st_as_sf(as.data.frame(xy.rast),coords=c("x","y"),crs=crs(weekly.crop.ll)),crs=crs.utm))

    ## week-1 population: NA to 0, each week sums to 1
    V=values(weekly.crop.ll)
    V[is.na(V)]=0
    V=t(t(V)/colSums(V))
    pop.week1=V[,1]
    idx.nonzero=which(pop.week1>0)
    xy.init.utm=xy.rast.utm[idx.nonzero,,drop=FALSE]

    ## UTM spline basis at the starting cells (clamped to the basis range)
    xx=pmin(pmax(xy.init.utm[,1],basis.x$rangeval[1]),basis.x$rangeval[2])
    yy=pmin(pmax(xy.init.utm[,2],basis.y$rangeval[1]),basis.y$rangeval[2])
    Psi=eval.2d.basis(cbind(xx,yy),basis.x,basis.y)

    ## projected distributions.  The lat/lon grid is not regular in UTM, so
    ##  (unlike imm.project.clust) the MVN density is computed on the full
    ##  (n.init x n.cell) grid; it still factors into x and y parts since
    ##  the covariance is diagonal.  Normalizing constants cancel in the
    ##  row normalization.
    n.init=length(idx.nonzero)
    n.cell=ncell(weekly.crop.ll)
    mom=nimm.moments(imm.clust,t.idx)
    pop.init=pop.week1[idx.nonzero]
    HD=if(return.HD) array(NA,dim=c(n.init,n.clust,n.cell,length(t.idx))) else NULL
    HD.mix=NULL
    if(!is.null(beta.hat)){
        if(!all(dim(beta.hat)==c(ncol(Psi),n.clust)))
            stop("beta.hat must be ",ncol(Psi)," x ",n.clust," (spline basis functions x clusters)")
        beta.cells=Psi%*%beta.hat
        HD.mix=array(0,dim=c(n.init,n.cell,length(t.idx)))
    }
    if(return.HD||!is.null(beta.hat)){
        cat("Calculating lat/lon movement probabilities for times:\n")
        for(t in seq_along(t.idx)){
            cat(t.idx[t]," ")
            for(a in seq_len(n.clust)){
                blk=nimm.hd.block(xy.init.utm,xy.rast.utm,pop.init,mom$mn[a,,t],mom$s2[a,,t])
                if(return.HD) HD[,a,,t]=blk
                if(!is.null(beta.hat)) HD.mix[,,t]=HD.mix[,,t]+blk*beta.cells[,a]
            }
        }
        cat("\n")
    }

    list(HD=HD,HD.mix=HD.mix,Psi=Psi,xy.rast=xy.rast,xy.rast.utm=xy.rast.utm,pop.week1=pop.week1,
         idx.nonzero=idx.nonzero,R=weekly.crop.ll[[1]],t.idx=t.idx,
         mns.t=mom$mn,s2.t=mom$s2,xy.init.utm=xy.init.utm,xy.target.utm=xy.rast.utm,pop.init=pop.init)
}
