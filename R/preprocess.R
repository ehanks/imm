#' Impute missing values in gridded animal tracks
#'
#' Fills in missing values in each animal's gridded track, and adds the
#' filled-in track to each element of `ani.list` as vectors `x.imp`,
#' `y.imp`.
#'
#' Each element of `ani.list` must have a data.frame `xyt.name` (e.g. from
#' [ll2utm()] with `grid.dt` and `interp.method = "NoInterp"`) with columns
#' `x`, `y`, on the same time grid for all animals (same number of rows),
#' with `NA` where there is no location.
#'
#' Imputation strategy:
#' 1. remove animals with `max.missing.vals` or more missing values (not
#'    counting the first and last `ignore.ends` grid times)
#' 2. linearly interpolate gaps within each animal's track
#' 3. use k-nearest-neighbor matrix completion across animals
#'    ([filling::fill.KNNimpute()], `k = k.impute`) for the rest (gaps at
#'    the start/end of the track), on the x and y matrices separately
#'    (rows = animals, columns = grid times)
#'
#' @param ani.list list of animals.  Each list should have a data.frame called "xyt" that has the lat/lon data as columns labeled "lat", "lon", and "t", and also a data.frame called "xyt.utm" with columns labeled "x","y","t"
#' @param max.missing.vals animals with this many or more missing values
#'   are removed
#' @param k.impute number of neighbors for `fill.KNNimpute`
#' @param xyt.name name of the gridded data.frame in each element
#' @param ignore.ends number of grid times at each end not counted as
#'   missing in step 1
#' @param plot if `TRUE`, plots the x and y tracks before and after
#'   imputation
#'
#' @return `ani.list`, without the removed animals, with `x.imp` and
#'   `y.imp` (vectors, one value per grid time) added to each element.
#' @examples
#' ## 3 animals on a 20-point common grid, with a few internal gaps
#' n.t <- 20
#' mk <- function(mu) list(xyt.utm = data.frame(x = mu[1] + cumsum(rnorm(n.t, 0, 1)),
#'                                               y = mu[2] + cumsum(rnorm(n.t, 0, 1))))
#' ani.list <- list(mk(c(0, 0)), mk(c(10, 10)), mk(c(20, -10)))
#' ani.list[[1]]$xyt.utm$x[c(5, 6, 12)] <- NA
#' ani.list[[2]]$xyt.utm$y[8] <- NA
#' out <- interp.data(ani.list, max.missing.vals = 5, k.impute = 2, plot = FALSE)
#' anyNA(out[[1]]$x.imp)
#' @export
interp.data=function(ani.list,max.missing.vals,k.impute=50,xyt.name="xyt.utm",ignore.ends=15,plot=TRUE){
    daily.x=do.call(rbind,lapply(ani.list,function(a) a[[xyt.name]]$x))
    daily.y=do.call(rbind,lapply(ani.list,function(a) a[[xyt.name]]$y))
    n.t=ncol(daily.y)

    ## 1. finding animals with few NAs
    idx.count=setdiff(1:n.t,c(1:ignore.ends,(n.t-ignore.ends+1):n.t))
    n.na=apply(daily.y[,idx.count,drop=FALSE],1,function(v) sum(is.na(v)))
    idx.ok=which(n.na<max.missing.vals)
    cat("N with less than ",max.missing.vals,"missing = ",length(idx.ok)," (of ",length(ani.list),")","\n")

    ## 2. linearly interpolate gaps within each track
    cat("linearly interpolate small gaps","\n")
    x.lin.int=daily.x[idx.ok,,drop=FALSE]
    y.lin.int=daily.y[idx.ok,,drop=FALSE]
    for(i in 1:length(idx.ok)){
        x.lin.int[i,]=approx(1:n.t,daily.x[idx.ok[i],],xout=1:n.t)$y
        y.lin.int[i,]=approx(1:n.t,daily.y[idx.ok[i],],xout=1:n.t)$y
    }

    ## 3. matrix completion for the rest
    cat("matrix completion for larger gaps","\n")
    x.imp=x.lin.int
    y.imp=y.lin.int
    if(any(is.na(x.lin.int))){
        ## (y first, as in the original version, so results with the same
        ##  random seed match)
        y.imp=filling::fill.KNNimpute(y.lin.int,k=k.impute)[[1]]
        x.imp=filling::fill.KNNimpute(x.lin.int,k=k.impute)[[1]]
    }

    if(plot){
        par(mfrow=c(2,2))
        matplot(t(daily.x[idx.ok,]),type="l",main="x",ylab="x")
        matplot(t(daily.y[idx.ok,]),type="l",main="y",ylab="y")
        matplot(t(x.imp),type="l",main="x (imputed)",ylab="x")
        matplot(t(y.imp),type="l",main="y (imputed)",ylab="y")
    }

    ## adding x.imp, y.imp to each kept animal
    ani.list=ani.list[idx.ok]
    for(i in 1:length(ani.list)){
        ani.list[[i]]$x.imp=x.imp[i,]
        ani.list[[i]]$y.imp=y.imp[i,]
    }
    ani.list
}



#' Convert telemetry lon/lat tracks to a UTM track
#'
#' Adds a UTM version of each animal's `xyt` data.frame to each element of
#' `ani.list` , as a plain data.frame called
#' `"xyt.utm"` (or `out.name`), along with the UTM crs used (`"crs.utm"`, a
#' proj4 string). Optionally subsets to a julian day window and/or
#' interpolates onto a regular time grid, filling in missing values.
#'
#' Time is handled as a continuous julian day (`"jday"`), computed from
#' `tname` (days since `origin`) and the element's `"yr"`, so that
#' `floor(jday) == julian.day`, i.e. `jday = 1.0` is midnight starting Jan 1
#' and `jday = 150.5` is noon on julian day 150.
#'
#' @param ani.list list; each element has `"yr"` and a data.frame `"xyt"`
#'   with columns `lonname`, `latname`, `tname`
#' @param start.jd if not `NA`, keep only times with `jday >= start.jd`
#' @param end.jd if not `NA`, keep only times with `jday <= end.jd` (note:
#'   to keep all of julian day 150, use `end.jd = 151`)
#' @param grid.dt if not `NA`, interpolate onto a regular grid with this
#'   spacing (in days, e.g. 1 for daily), running from `start.jd` to
#'   `end.jd` (if `NA`, the first/last fix of each animal for `"linear"`,
#'   or of all animals for `"linear.knn"`)
#' @param grid.times if not `NA`, a vector of jday values to interpolate to
#'   (overrides `grid.dt`; still trimmed to `start.jd`/`end.jd`)
#' @param interp.method how missing grid values are filled in:
#'   * `"linear.knn"` - the approach in [interp.data()]: all animals are
#'     put on the same grid, gaps within each animal's track are filled by
#'     linear interpolation ([interp.track()]), and the rest (before the
#'     first or after the last fix) are filled by k-nearest-neighbor
#'     imputation across animals ([filling::fill.KNNimpute()], on the x
#'     and y matrices separately; rows = animals, columns = grid times).
#'     This is slow (~8 ms per value filled), so use a coarse grid (e.g.
#'     `grid.dt = 1`).
#'   * `"linear"` - linear interpolation only; values outside each
#'     animal's observed fixes are `NA`
#'   * `"NoInterp"` - no interpolation: the fix closest in time to each
#'     grid time, if it is less than half the grid spacing away; `NA`
#'     otherwise
#'
#'   (`"linear"` and `"NoInterp"` use each animal's own first and last fix
#'   for the grid when `start.jd`/`end.jd` are `NA`)
#' @param knn.k number of neighbors for `"linear.knn"`
#' @param max.missing for `"linear.knn"`: animals with `max.missing` or
#'   more missing grid times (no fix between that grid time and the next)
#'   are removed from `ani.list`, as in [interp.data()] (`Inf` = keep all)
#' @param utm.zone if `NA`, one UTM zone is used for all animals: the zone
#'   containing the midpoint of the lon range of all animals' fixes; if a
#'   number, that zone is used for all animals; if `"each"`, each animal
#'   gets its own UTM zone based on its mean lon/lat (coordinates are then
#'   NOT comparable across animals, so not allowed with `"linear.knn"`)
#' @param lonname,latname,tname column names in `xyt`
#' @param origin date that `tname` counts days from
#' @param out.name name of the new data.frame in each element (e.g.
#'   `"xyt.daily"`, to keep both a raw and a gridded version)
#'
#' @return `ani.list` (without any removed animals), with two new items in
#'   each element:
#'   * `xyt.utm` (or `out.name`) - data.frame with columns `x`, `y` (UTM
#'     coordinates, m), `jday` (continuous julian day), `julian.day`
#'     (integer julian day, `floor(jday)`), `(tname)` (days since
#'     `origin`), and, for gridded `"linear.knn"` output, `knn.fill`
#'     (`TRUE` if `x`, `y` were filled by KNN imputation). Values that
#'     could not be filled are `NA`.
#'   * `crs.utm` - proj4 string of the UTM crs used for `xyt.utm`
#' @examples
#' ## two animals, regridded to a daily UTM track
#' ani.list <- list(
#'   list(yr = 2019, xyt = data.frame(lon = -77 + cumsum(rnorm(5, 0, 0.1)),
#'                                     lat = 40 + cumsum(rnorm(5, 0, 0.1)),
#'                                     days.since.2019 = c(1, 3, 5, 8, 10))),
#'   list(yr = 2019, xyt = data.frame(lon = -78 + cumsum(rnorm(5, 0, 0.1)),
#'                                     lat = 41 + cumsum(rnorm(5, 0, 0.1)),
#'                                     days.since.2019 = c(2, 4, 6, 8, 12))))
#' out <- ll2utm(ani.list, grid.dt = 1, interp.method = "linear")
#' head(out[[1]]$xyt.utm)
#' @export
ll2utm=function(ani.list,start.jd=NA,end.jd=NA,grid.dt=NA,grid.times=NA,interp.method="linear.knn",
                knn.k=50,max.missing=Inf,utm.zone=NA,lonname="lon",latname="lat",tname="days.since.2019",
                origin="2019-01-01",out.name="xyt.utm"){
    use.grid=!(length(grid.times)==1 && is.na(grid.times)) || !is.na(grid.dt)
    use.knn=use.grid && interp.method=="linear.knn"
    if(use.knn && !is.na(utm.zone) && utm.zone=="each"){
        stop("interp.method='linear.knn' needs all animals in the same UTM zone (not utm.zone='each')")
    }

    ## one UTM zone/hemisphere for all animals, centered on the full lon range
    hemisphere.all=NA
    if(is.na(utm.zone)){
        lon.all=unlist(lapply(ani.list,function(a) a$xyt[,lonname]))
        lat.all=unlist(lapply(ani.list,function(a) a$xyt[,latname]))
        utm.zone=floor((mean(range(lon.all,na.rm=TRUE))+180)/6)+1
        hemisphere.all=ifelse(mean(range(lat.all,na.rm=TRUE))>=0,"+north","+south")
        cat("using UTM zone ",utm.zone," (",hemisphere.all,") for all animals","\n")
    }

    ## converting each animal's fixes to UTM (all fixes, before subsetting,
    ##  so interpolation near start.jd/end.jd can use fixes just outside the
    ##  window)
    utm.list=list()
    for(i in 1:length(ani.list)){
        xyt=ani.list[[i]]$xyt
        lon=xyt[,lonname]
        lat=xyt[,latname]
        tt=xyt[,tname]

        ## continuous julian day
        yr.offset=as.numeric(as.Date(paste0(ani.list[[i]]$yr,"-01-01"))-as.Date(origin))
        jday=tt-yr.offset+1

        ## UTM zone/hemisphere
        if(utm.zone=="each"){
            zone=floor((mean(lon,na.rm=TRUE)+180)/6)+1
            hemisphere=ifelse(mean(lat,na.rm=TRUE)>=0,"+north","+south")
        }else{
            zone=utm.zone
            if(!is.na(hemisphere.all)){
                hemisphere=hemisphere.all
            }else{
                hemisphere=ifelse(mean(lat,na.rm=TRUE)>=0,"+north","+south")
            }
        }
        crs.utm=paste0("+proj=utm +zone=",zone," ",hemisphere," +datum=WGS84 +units=m +no_defs")

        idx.ok=which(!is.na(lon) & !is.na(lat) & !is.na(jday))
        xy.sf=st_as_sf(data.frame(x=lon[idx.ok],y=lat[idx.ok]),coords=c("x","y"),crs=4326)
        xy.utm=st_coordinates(st_transform(xy.sf,crs=crs.utm))
        utm.list[[i]]=list(x=xy.utm[,1],y=xy.utm[,2],jday=jday[idx.ok],yr.offset=yr.offset,crs.utm=crs.utm)
    }

    ## common grid for "linear.knn" (all animals on the same grid)
    if(use.knn){
        jday.all=unlist(lapply(utm.list,function(u) u$jday))
        t.min=ifelse(is.na(start.jd),min(jday.all),start.jd)
        t.max=ifelse(is.na(end.jd),max(jday.all),end.jd)
        if(!(length(grid.times)==1 && is.na(grid.times))){
            t.grid=grid.times[grid.times>=t.min & grid.times<=t.max]
        }else{
            t.grid=seq(t.min,t.max,by=grid.dt)
        }
        X=matrix(NA,length(ani.list),length(t.grid))
        Y=matrix(NA,length(ani.list),length(t.grid))
        n.missing=rep(NA,length(ani.list))
        ## grid times with a fix in [t.grid[j],t.grid[j+1]) are not missing
        ##  (the last grid cell is the same width as the one before it)
        last.width=ifelse(length(t.grid)>1,t.grid[length(t.grid)]-t.grid[length(t.grid)-1],1)
        cell.breaks=c(t.grid,t.grid[length(t.grid)]+last.width)
    }

    for(i in 1:length(ani.list)){
        u=utm.list[[i]]
        if(use.grid){
            if(use.knn){
                t.out=t.grid
            }else{
                ## time window for this animal
                t.min=ifelse(is.na(start.jd),min(u$jday),start.jd)
                t.max=ifelse(is.na(end.jd),max(u$jday),end.jd)
                if(!(length(grid.times)==1 && is.na(grid.times))){
                    t.out=grid.times[grid.times>=t.min & grid.times<=t.max]
                }else{
                    t.out=seq(t.min,t.max,by=grid.dt)
                }
            }
            ## linear interpolation within the animal's observed fixes (first
            ##  step of "linear.knn"), or the chosen per-animal method
            xy.out=interp.track(u$jday,u$x,u$y,t.out,method=ifelse(use.knn,"linear",interp.method))
            x.out=xy.out$x
            y.out=xy.out$y
            if(use.knn){
                X[i,]=x.out
                Y[i,]=y.out
                cell.fix=findInterval(u$jday,cell.breaks)
                n.missing[i]=length(t.grid)-length(unique(cell.fix[cell.fix>=1 & cell.fix<=length(t.grid)]))
            }
        }else{
            t.min=ifelse(is.na(start.jd),min(u$jday),start.jd)
            t.max=ifelse(is.na(end.jd),max(u$jday),end.jd)
            idx.keep=which(u$jday>=t.min & u$jday<=t.max)
            t.out=u$jday[idx.keep]
            x.out=u$x[idx.keep]
            y.out=u$y[idx.keep]
        }

        xyt.utm=data.frame(x=x.out,y=y.out,jday=t.out,julian.day=floor(t.out))
        xyt.utm[,tname]=t.out+u$yr.offset-1

        ani.list[[i]][[out.name]]=xyt.utm
        ani.list[[i]]$crs.utm=u$crs.utm
    }

    if(use.knn){
        ## removing animals with too many missing grid times
        idx.keep=which(n.missing<max.missing)
        if(length(idx.keep)<length(ani.list)){
            cat("removing ",length(ani.list)-length(idx.keep)," animals with ",max.missing,
                " or more missing grid times (of ",length(t.grid),")","\n")
        }
        ani.list=ani.list[idx.keep]
        X=X[idx.keep,,drop=FALSE]
        Y=Y[idx.keep,,drop=FALSE]

        ## KNN imputation across animals, using only grid times (columns)
        ##  and animals (rows) with at least one non-missing value
        X.fill=X
        Y.fill=Y
        col.ok=which(colSums(!is.na(X))>0)
        row.ok=which(rowSums(!is.na(X))>0)
        n.fill=sum(is.na(X[row.ok,col.ok]))
        if(n.fill>0 && length(row.ok)>1 && length(col.ok)>1){
            cat("KNN imputation of ",n.fill," missing grid values (x and y each)","\n")
            k=min(knn.k,length(row.ok)-1,length(col.ok)-1)
            X.fill[row.ok,col.ok]=filling::fill.KNNimpute(X[row.ok,col.ok,drop=FALSE],k=k)$X
            Y.fill[row.ok,col.ok]=filling::fill.KNNimpute(Y[row.ok,col.ok,drop=FALSE],k=k)$X
        }
        for(i in seq_along(ani.list)){
            ani.list[[i]][[out.name]]$x=X.fill[i,]
            ani.list[[i]][[out.name]]$y=Y.fill[i,]
            ani.list[[i]][[out.name]]$knn.fill=is.na(X[i,]) & !is.na(X.fill[i,])
        }
    }
    ani.list
}



#' Interpolate a 2-d track to new times
#'
#' Interpolates a 2-d track (x,y observed at times t) to times `t.out`.
#' Used by [ll2utm()]. To add a new method, add another case to the switch
#' below that returns `list(x = ..., y = ...)` of length `length(t.out)`.
#'
#' @param t observed times
#' @param x,y observed coordinates at times `t`
#' @param t.out times to interpolate to
#' @param method interpolation method:
#'   * `"linear"` - linear interpolation; values at `t.out` outside
#'     `range(t)` are `NA` (no extrapolation)
#'   * `"NoInterp"` - no interpolation: the observed fix closest in time to
#'     each `t.out`, if it is less than half the grid spacing away (half
#'     the gap to the nearer neighboring `t.out`, for irregular grids);
#'     `NA` otherwise. If two fixes are equally close, the earlier one is
#'     used
#'
#' @return `list(x = ..., y = ...)`, each of length `length(t.out)`
#' @examples
#' t <- c(1, 2, 4, 7); x <- c(0, 2, 6, 12); y <- c(0, 1, 3, 6)
#' interp.track(t, x, y, t.out = 1:7)
#' interp.track(t, x, y, t.out = 1:7, method = "NoInterp")
#' @export
interp.track=function(t,x,y,t.out,method="linear"){
    switch(method,
           linear={
               list(x=approx(t,x,xout=t.out,ties=mean)$y,
                    y=approx(t,y,xout=t.out,ties=mean)$y)
           },
           NoInterp={
               ord=order(t)
               t=t[ord]
               x=x[ord]
               y=y[ord]
               ## half the grid spacing at each t.out
               n.out=length(t.out)
               if(n.out>1){
                   gap=diff(t.out)
                   half.dt=pmin(c(gap[1],gap),c(gap,gap[n.out-1]))/2
               }else{
                   half.dt=Inf
               }
               ## closest fix: the last fix at or before t.out, or the next one
               idx.before=findInterval(t.out,t)
               idx.after=pmin(idx.before+1,length(t))
               d.before=ifelse(idx.before>=1,t.out-t[pmax(idx.before,1)],Inf)
               d.after=ifelse(idx.before<length(t),t[idx.after]-t.out,Inf)
               idx=ifelse(d.before<=d.after,idx.before,idx.after)
               idx[pmin(d.before,d.after)>=half.dt]=NA
               list(x=x[idx],y=y[idx])
           },
           stop("interp.method '",method,"' not implemented in interp.track")
           )
}
