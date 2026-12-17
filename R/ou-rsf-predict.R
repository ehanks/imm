## Projections of a fitted OU-RSF model (Shull et al., In Review, and the
##  "Projecting the fitted model" section of the OU-RSF manuscript).
##
## Everything in the model is Gaussian with closed-form conditionals, so the
##  fitted object answers forward- and backward-in-time questions without
##  refitting anything.  Each of these returns two surfaces:
##
##    availability  where the birds could be under movement alone, given
##                  whatever is conditioned on
##    used          the same surface reweighted by the fitted RSF and
##                  renormalized -- i.e. eq. 22 applied to a conditional
##                  availability instead of to the population one
##
## The difference between the two rows is the thing the RSF estimates, which
##  is why both are always returned rather than only the second.


## The fitted pieces every projection below needs, pulled out of the four
##  objects in one place so the row ordering of A and the grid geometry
##  cannot drift between functions.
ou.rsf.parts=function(imm.prep,OU.proj,OU.pop.fit,fit){
    if(is.null(fit$A.hat)) stop("fit has no A.hat; is it the output of OU.RSF.joint.mle()?")
    gmm.w=OU.pop.fit$gmm.winter; gmm.s=OU.pop.fit$gmm.summer
    if(is.null(gmm.w)||is.null(gmm.s)) stop("OU.pop.fit has no gmm.winter/gmm.summer; is it imm.combined$OU.pop.fit?")
    b1.vec=OU.proj$b1.vec; b2.vec=OU.proj$b2.vec
    if(is.null(b1.vec)||is.null(b2.vec)) stop("OU.proj has no b1.vec/b2.vec; is it the output of imm.project.movement()?")
    ri=ou.row.index(gmm.s$G,length(b1.vec),length(b2.vec))
    if(nrow(fit$A.hat)!=ri$n.rows||ncol(fit$A.hat)!=gmm.w$G)
        stop("A.hat is ",nrow(fit$A.hat)," x ",ncol(fit$A.hat),", but OU.pop.fit and OU.proj imply ",
             ri$n.rows," x ",gmm.w$G,": fit, OU.pop.fit and OU.proj are not from the same run")
    n.cell=raster::ncell(OU.proj$rast.template)
    idx.in=if(!is.null(OU.proj$idx.in)) OU.proj$idx.in else
               sort(setdiff(seq_len(n.cell),OU.proj$idx.oob))
    list(A=fit$A.hat,beta=fit$beta.hat,
         gmm.w=gmm.w,gmm.s=gmm.s,G.w=gmm.w$G,G.s=gmm.s$G,
         pro.w=gmm.w$parameters$pro,
         theta.w=OU.pop.fit$theta.by.wcluster,sigma.w=OU.pop.fit$sigma.by.wcluster,
         delta.w=if(!is.null(OU.proj$delta.w)) OU.proj$delta.w else OU.pop.fit$delta.w,
         b1.vec=b1.vec,b2.vec=b2.vec,row.index=ri$table,n.rows=ri$n.rows,
         t.vec=if(!is.null(imm.prep$t.vec)) imm.prep$t.vec else OU.proj$t.vec,
         L=imm.prep$L,idx.valid=imm.prep$idx.valid,
         grid.xy=raster::coordinates(OU.proj$rast.template),
         n.cell=n.cell,idx.in=idx.in,
         idx.oob=sort(setdiff(seq_len(n.cell),idx.in)))
}

mu.w.of=function(p,kw) p$gmm.w$parameters$mean[,kw]
S.w.of =function(p,kw) p$gmm.w$parameters$variance$sigma[,,kw]
mu.s.of=function(p,ks) p$gmm.s$parameters$mean[,ks]
S.s.of =function(p,ks) p$gmm.s$parameters$variance$sigma[,,ks]

## Availability -> use, exactly as ou.pop.combine() does it: rsf = exp(L beta)
##  with the maximum over the model cells divided out for numerical safety,
##  cells outside the model set to zero, then renormalized.  Cells with zero
##  availability stay at zero.
ou.rsf.reweight=function(availability,p,day){
    if(is.null(p$L)||is.null(p$beta)) stop("no landcover or beta.hat: cannot compute a use surface")
    w=which.min(abs(p$t.vec-day))
    log.rsf=drop(p$L%*%p$beta[w,])
    rsf=exp(log.rsf-max(log.rsf[p$idx.valid]))
    rsf[setdiff(seq_along(rsf),p$idx.valid)]=0
    used=availability*rsf
    if(sum(used)==0) used else used/sum(used)
}

## Which winter components a start location belongs to: the winter mixture's
##  own posterior, rather than a hard classification, so a start between two
##  components contributes to both.
ou.winter.weights=function(p,xy){
    w=vapply(seq_len(p$G.w),function(kw)
        p$pro.w[kw]*dmvnorm2(matrix(xy,1,2),mu.w.of(p,kw),S.w.of(p,kw)),numeric(1))
    if(sum(w)==0) rep(1/p$G.w,p$G.w) else w/sum(w)
}

## Rows of a (n.day x n.cell) surface matrix, normalized, with a use version.
ou.rsf.finish=function(avail,p,day,rsf.day=NULL){
    used=avail
    for(i in seq_along(day)){
        s=sum(avail[i,])
        if(s>0) avail[i,]=avail[i,]/s
        used[i,]=ou.rsf.reweight(avail[i,],p,if(is.null(rsf.day)) day[i] else rsf.day)
    }
    list(availability=avail,used=used)
}



#' Grid cells inside named regions
#'
#' Turns regions given as polygons or as lon/lat boxes into the vectors of
#' model grid cell indices that [OU.RSF.forecast()] and
#' [OU.RSF.connectivity()] take. A grid cell belongs to a region when its
#' **centre** falls inside it, which is the same rule for both kinds of
#' region and keeps the regions disjoint when the polygons are.
#'
#' Regions coarser than the model grid are the point: a 50 km grid cell is
#' the finest thing that can be reported, and a region only a cell or two
#' across is asking the fitted mixture to resolve something smaller than its
#' own components.
#'
#' @param rast.template the model grid (e.g. `OU.proj$rast.template`)
#' @param regions a named list, each element either an `sf`/`sfc` geometry
#'   (in any CRS) or a length-4 numeric `c(xmin, xmax, ymin, ymax)` box in
#'   `crs.box`
#' @param idx.keep optional cell indices to intersect every region with
#'   (e.g. `imm.prep$idx.valid`, to drop cells that are not in the model)
#' @param crs.box CRS the length-4 boxes are given in
#'
#' @return A named list of integer vectors of cell indices, in the same
#'   order as `regions`
#' @examples
#' rast.template <- raster::raster(nrows = 10, ncols = 10, xmn = 0, xmx = 10,
#'                                  ymn = 0, ymx = 10, crs = "EPSG:32615")
#' imm.region.cells(rast.template,
#'                  list(sw = c(0, 5, 0, 5)), crs.box = "EPSG:32615")
#' @export
imm.region.cells=function(rast.template,regions,idx.keep=NULL,crs.box="EPSG:4326"){
    if(!is.list(regions)) stop("regions must be a list")
    xy=raster::coordinates(rast.template)
    crs.grid=terra::crs(terra::rast(rast.template))
    if(is.na(crs.grid)||!nzchar(crs.grid)) stop("rast.template has no CRS")
    pts=NULL; box.xy=NULL
    out=lapply(seq_along(regions),function(i){
        g=regions[[i]]
        if(inherits(g,c("sf","sfc","sfg"))){
            if(is.null(pts)) pts<<-sf::st_as_sf(as.data.frame(xy),coords=1:2,crs=crs.grid)
            gg=sf::st_transform(sf::st_geometry(sf::st_as_sf(g)),crs.grid)
            idx=which(lengths(sf::st_intersects(pts,gg))>0)
        }else if(is.numeric(g)&&length(g)==4){
            if(is.null(box.xy)) box.xy<<-terra::project(xy,from=crs.grid,to=crs.box)
            b=if(all(c("xmin","xmax","ymin","ymax")%in%names(g)))
                  g[c("xmin","xmax","ymin","ymax")] else g
            idx=which(box.xy[,1]>=b[1]&box.xy[,1]<=b[2]&box.xy[,2]>=b[3]&box.xy[,2]<=b[4])
        }else stop("region ",i," is neither an sf/sfc geometry nor a length-4 lon/lat box")
        if(!is.null(idx.keep)) idx=intersect(idx,idx.keep)
        if(length(idx)==0) warning("region '",names(regions)[i],"' contains no model grid cell",
                                   call.=FALSE)
        as.integer(idx)
    })
    names(out)=names(regions)
    out
}



#' Where do birds that start here go over the year?
#'
#' Projects a fitted OU-RSF model forward from one or more known starting
#' locations. This is the conditional (known `x0`) form of [ou.eq24.dist()],
#' mixed over subpopulations with the fitted weights `A.hat`: a start is
#' assigned to winter components by the winter mixture's own posterior
#' rather than hard-classified, so a start between two components
#' contributes to both, and several starts (the cells of a wintering region,
#' say) are mixed with whatever weights the caller supplies.
#'
#' Nothing is refit. For a starting *region*, pass the region's cells as
#' `start.xy` and the share of the wintering population in each as
#' `start.weights` - `imm.prep$obs[1, ]` is the natural choice, the eBird
#' week-1 distribution.
#'
#' @param imm.prep output of [imm.joint.inf.prep()] (uses `L`, `idx.valid`,
#'   `t.vec`)
#' @param OU.proj output of [imm.project.movement()] (uses `rast.template`,
#'   `b1.vec`, `b2.vec`, `idx.in`, `delta.w`)
#' @param OU.pop.fit output of [imm.fit.pop()] (`imm.combined$OU.pop.fit`)
#' @param fit output of [OU.RSF.joint.mle()] (uses `A.hat`, `beta.hat`)
#' @param day day(s) of the year to project to; may be a vector
#' @param start.xy starting location(s): a length-2 vector or a two-column
#'   matrix of coordinates in the model CRS (e.g.
#'   `raster::coordinates(OU.proj$rast.template)[cells, ]`)
#' @param start.weights relative weight of each start (default: equal).
#'   `NA` is treated as 0.
#' @param min.weight skip (start, winter component, row of `A`) combinations
#'   whose product of weights is below this. It is a speed knob only: the
#'   skipped components contribute less than `min.weight` of the surface.
#'
#' @return A list:
#'   * `availability` - `length(day) x ncell(rast.template)` matrix, each row
#'     a distribution summing to 1: where the birds could be under movement
#'     alone
#'   * `used` - the same, reweighted by the fitted RSF at that day
#'   * `day`, `start.xy`, `start.weights` - what was asked for
#' @examples
#' \dontrun{
#' ## birds wintering in the Imperial Valley, through the year
#' xy <- terra::project(cbind(-115.5, 33.0), from = "EPSG:4326", to = CRS.AEA)
#' fc <- OU.RSF.forecast(prep, OU.proj, pf, fit, day = c(1, 100, 160, 220),
#'                       start.xy = xy)
#' }
#' @export
OU.RSF.forecast=function(imm.prep,OU.proj,OU.pop.fit,fit,day,start.xy,
                         start.weights=NULL,min.weight=1e-9){
    p=ou.rsf.parts(imm.prep,OU.proj,OU.pop.fit,fit)
    day=as.numeric(day)
    start.xy=if(is.matrix(start.xy)) start.xy else matrix(start.xy,ncol=2)
    if(ncol(start.xy)!=2) stop("start.xy must have two columns (x, y) in the model CRS")
    if(is.null(start.weights)) start.weights=rep(1,nrow(start.xy))
    start.weights=as.numeric(start.weights)
    start.weights[is.na(start.weights)]=0
    if(length(start.weights)!=nrow(start.xy))
        stop("start.weights must have one value per row of start.xy")
    if(sum(start.weights)<=0) stop("start.weights are all zero")
    start.weights=start.weights/sum(start.weights)

    avail=matrix(0,length(day),p$n.cell)
    for(i in seq_len(nrow(start.xy))){
        if(start.weights[i]<min.weight) next
        x0=as.numeric(start.xy[i,])
        cw=ou.winter.weights(p,x0)
        for(kw in which(cw*start.weights[i]>min.weight)){
            mu.w=mu.w.of(p,kw); S.w=S.w.of(p,kw)
            for(r in which(p$A[,kw]*cw[kw]*start.weights[i]>min.weight)){
                ks=p$row.index$ks[r]
                d=ou.eq24.dist(day,p$b1.vec[p$row.index$ib1[r]],p$b2.vec[p$row.index$ib2[r]],
                               p$theta.w[kw],p$sigma.w[kw],mu.w,S.w,
                               mu.s.of(p,ks),S.s.of(p,ks),delta.w=p$delta.w,x0=x0)
                wt=start.weights[i]*cw[kw]*p$A[r,kw]
                for(j in seq_along(day)){
                    comp=dmvnorm2(p$grid.xy,d$mean[j,],d$cov[,,j])
                    comp[p$idx.oob]=0
                    s=sum(comp)
                    if(s>0) avail[j,]=avail[j,]+wt*comp/s
                }
            }
        }
    }
    if(all(avail==0)) stop("every projected component was empty on the model grid: ",
                           "is start.xy in the model CRS and inside the study area?")
    c(ou.rsf.finish(avail,p,day),
      list(day=day,start.xy=start.xy,start.weights=start.weights))
}



#' Where did a bird seen here spend the winter?
#'
#' Posterior distribution of a bird's winter attractor `m1`, given that it
#' was at `site.xy` on `day`. The population surface mixes over
#' subpopulations but never carries `m1` as a quantity with its own
#' posterior, so this is Bayes' rule on the movement model itself, in three
#' steps: the posterior over subpopulations given the sighting; the
#' linear-Gaussian update of each component's winter prior
#' `N(mu.w, Sigma.w)` against it (conditional on a subpopulation the
#' sighting is `b * m1 + noise`, with `b` built from the same gamma weights
#' as [ou.eq24.dist()]); and the mixture of those updates on the grid.
#'
#' Because `m1` is the January attractor, the use surface reweights by
#' selection in `rsf.day`'s week - winter - rather than in the week the bird
#' was seen.
#'
#' The posterior is supported only where the winter mixture places
#' components, so a site away from the modelled wintering areas is
#' attributed to the nearest ones the mixture can express. A narrow
#' posterior is not by itself evidence that the site is well covered.
#'
#' @param imm.prep,OU.proj,OU.pop.fit,fit as in [OU.RSF.forecast()]
#' @param day day(s) of the year the bird was seen; may be a vector
#' @param site.xy length-2 location of the sighting, in the model CRS
#' @param rsf.day day whose fitted selection turns the posterior into a use
#'   surface (default: the first eBird week, i.e. winter)
#' @param min.post skip subpopulations with posterior weight below this
#'
#' @return A list:
#'   * `availability` - `length(day) x ncell(rast.template)` matrix: the
#'     posterior over winter attractor locations, from movement alone
#'   * `used` - the same, reweighted by selection at `rsf.day`
#'   * `post.k` - `n.rows x G.w x length(day)` array of subpopulation
#'     posterior probabilities
#'   * `day`, `site.xy`, `rsf.day`
#' @examples
#' \dontrun{
#' xy <- terra::project(cbind(-101.8, 34.5), from = "EPSG:4326", to = CRS.AEA)
#' bc <- OU.RSF.backcast(prep, OU.proj, pf, fit, day = c(60, 110, 200),
#'                       site.xy = as.numeric(xy))
#' }
#' @export
OU.RSF.backcast=function(imm.prep,OU.proj,OU.pop.fit,fit,day,site.xy,
                         rsf.day=NULL,min.post=1e-6){
    p=ou.rsf.parts(imm.prep,OU.proj,OU.pop.fit,fit)
    day=as.numeric(day)
    site.xy=as.numeric(site.xy)
    if(length(site.xy)!=2) stop("site.xy must be a single (x, y) location in the model CRS")
    if(is.null(rsf.day)) rsf.day=p$t.vec[1]
    n.d=length(day); n.r=p$n.rows; G.w=p$G.w
    rho=exp(-p$delta.w)

    like=array(0,c(n.r,G.w,n.d))
    post.mean=array(0,c(n.r,G.w,n.d,2))
    post.cov=array(0,c(2,2,n.r,G.w,n.d))
    for(kw in seq_len(G.w)){
        mu.w=mu.w.of(p,kw); S.w=S.w.of(p,kw); S.w.inv=solve(S.w)
        theta=p$theta.w[kw]; sigma=p$sigma.w[kw]
        s=sigma^2/(2*theta)
        for(r in seq_len(n.r)){
            ks=p$row.index$ks[r]
            b1=p$b1.vec[p$row.index$ib1[r]]; b2=p$b2.vec[p$row.index$ib2[r]]
            mu.s=mu.s.of(p,ks); S.s=S.s.of(p,ks)

            ## step 1: P(k | x_t), from the marginal availability of eq. 24
            ##  evaluated at the exact day rather than snapped to a week
            d=ou.eq24.dist(day,b1,b2,theta,sigma,mu.w,S.w,mu.s,S.s,delta.w=p$delta.w)
            for(j in seq_len(n.d))
                like[r,kw,j]=dmvnorm2(matrix(site.xy,1,2),d$mean[j,],d$cov[,,j])

            ## step 2: x_t | k = b * m1 + N, N independent of m1.  The
            ##  exp(-theta t) term belongs to the weight on m1 because the
            ##  starting location is itself m1 plus stationary noise.
            g=ou.gamma12(rep(0,n.d),day,theta,b1,b2)
            g1=g[,"g1"]; g2=g[,"g2"]; g3=(1-exp(-theta*day))-g1-g2
            b.coef=exp(-theta*day)+g1+g3*rho
            for(j in seq_len(n.d)){
                mean.N=g3[j]*(1-rho)*mu.w+g2[j]*mu.s
                var.N=g3[j]^2*(1-rho^2)*S.w+g2[j]^2*S.s+s*diag(2)
                cov.k=solve(S.w.inv+b.coef[j]^2*solve(var.N))
                post.cov[,,r,kw,j]=cov.k
                post.mean[r,kw,j,]=cov.k%*%(S.w.inv%*%mu.w+
                    b.coef[j]*solve(var.N,site.xy-mean.N))
            }
        }
    }

    prior=sweep(p$A,2,p$pro.w,"*")
    post.k=array(0,c(n.r,G.w,n.d))
    avail=matrix(0,n.d,p$n.cell)
    for(j in seq_len(n.d)){
        pk=prior*like[,,j]
        if(sum(pk)<=0)
            stop("the sighting has zero probability under every subpopulation on day ",day[j],
                 ": is site.xy in the model CRS?")
        pk=pk/sum(pk)
        post.k[,,j]=pk
        ## step 3: the mixture of the per-subpopulation posteriors for m1
        for(kw in seq_len(G.w)) for(r in seq_len(n.r)){
            if(pk[r,kw]<min.post) next
            avail[j,]=avail[j,]+pk[r,kw]*dmvnorm2(p$grid.xy,post.mean[r,kw,j,],post.cov[,,r,kw,j])
        }
        avail[j,p$idx.oob]=0
    }
    c(ou.rsf.finish(avail,p,day,rsf.day=rsf.day),
      list(day=day,site.xy=site.xy,rsf.day=rsf.day,post.k=post.k))
}



#' Migratory connectivity from a fitted OU-RSF model
#'
#' Applies [OU.RSF.forecast()] to several starting regions at once and
#' tabulates where each one's birds are on a given day. Rows are the
#' starting (wintering) regions, columns the target (breeding) regions, and
#' entries the share of that region's starting population projected into
#' each - so rows do not sum to one, and `elsewhere` is the remainder.
#'
#' Whether this is worth asking is a property of the species, not of the
#' code. It is informative when migration is close to meridional, so that a
#' wintering region maps onto a narrow band of breeding longitude; for a
#' species that mixes on migration the same matrix would be nearly uniform.
#' And regions have to be chosen at the scale the fitted mixture can
#' resolve: two regions whose centres are closer than about two component
#' widths cannot be told apart however the boundaries are drawn.
#'
#' @param imm.prep,OU.proj,OU.pop.fit,fit as in [OU.RSF.forecast()]
#' @param winter.cells,summer.cells named lists of model grid cell indices,
#'   from [imm.region.cells()]
#' @param day day of the year to project to (one day)
#' @param weights relative weight of each grid cell as a starting location
#'   (length `ncell(rast.template)`); default `imm.prep$obs[1, ]`, the eBird
#'   week-1 distribution
#' @param surface which surface to tabulate, `"used"` (reweighted by
#'   selection) or `"availability"` (movement alone)
#' @param ... passed to [OU.RSF.forecast()]
#'
#' @return A list:
#'   * `connectivity` - `length(winter.cells) x length(summer.cells)` matrix
#'     of shares
#'   * `elsewhere` - per row, the share outside every named target region
#'   * `breadth` - effective number of target regions used, `exp` of the
#'     entropy of each row renormalized over the named regions (1 = a single
#'     region)
#'   * `reverse` - the transpose question, one row per target region and one
#'     column per starting region, rows summing to 1: where each target
#'     region's birds come from, weighting each starting region by its share
#'     of the population
#'   * `share.winter` - share of `weights` in each starting region
#'   * `forecast` - the [OU.RSF.forecast()] output per starting region
#'   * `day`, `surface`
#' @examples
#' \dontrun{
#' winter <- imm.region.cells(OU.proj$rast.template,
#'                            list("Imperial" = c(-116.8, -114.2, 32.0, 34.2)),
#'                            idx.keep = prep$idx.valid)
#' summer <- imm.region.cells(OU.proj$rast.template,
#'                            list("Intermountain" = c(-121, -111, 38, 48)),
#'                            idx.keep = prep$idx.valid)
#' cn <- OU.RSF.connectivity(prep, OU.proj, pf, fit, winter, summer, day = 150)
#' round(cn$connectivity, 3)
#' }
#' @export
OU.RSF.connectivity=function(imm.prep,OU.proj,OU.pop.fit,fit,winter.cells,summer.cells,
                             day,weights=NULL,surface=c("used","availability"),...){
    surface=match.arg(surface)
    if(length(day)!=1) stop("day must be a single day of the year")
    p=ou.rsf.parts(imm.prep,OU.proj,OU.pop.fit,fit)
    if(is.null(weights)){
        if(is.null(imm.prep$obs)) stop("no weights given and imm.prep has no obs")
        weights=imm.prep$obs[1,]
    }
    weights[is.na(weights)]=0
    if(length(weights)!=p$n.cell) stop("weights must have one value per grid cell")
    n.cells=vapply(winter.cells,length,integer(1))
    if(any(n.cells==0)) stop("these starting regions contain no grid cell: ",
                             paste(names(winter.cells)[n.cells==0],collapse=", "))
    share.w=vapply(winter.cells,function(ci) sum(weights[ci]),numeric(1))
    if(any(share.w<=0)) stop("these starting regions hold none of the population: ",
                             paste(names(winter.cells)[share.w<=0],collapse=", "))

    fc=lapply(winter.cells,function(ci)
        OU.RSF.forecast(imm.prep,OU.proj,OU.pop.fit,fit,day=day,
                        start.xy=p$grid.xy[ci,,drop=FALSE],
                        start.weights=weights[ci],...))
    conn=t(vapply(fc,function(f)
        vapply(summer.cells,function(bi) sum(f[[surface]][1,bi]),numeric(1)),
        numeric(length(summer.cells))))
    dimnames(conn)=list(names(winter.cells),names(summer.cells))

    breadth=apply(conn,1,function(q){
        if(sum(q)<=0) return(NA_real_)
        q=q/sum(q); exp(-sum(q*log(q+1e-12)))
    })
    rev.mat=sweep(conn,1,share.w,"*")
    rev.mat=sweep(rev.mat,2,colSums(rev.mat),"/")

    list(connectivity=conn,elsewhere=1-rowSums(conn),breadth=breadth,
         reverse=t(rev.mat),share.winter=share.w,forecast=fc,day=day,surface=surface)
}
