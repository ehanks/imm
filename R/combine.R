#' Combine telemetry tracks with a raster abundance surface
#'
#' Gets an animal list and a lat/lon RasterBrick (e.g. weekly eBird
#' abundance) on the same UTM projection: crops the raster to the
#' telemetry data, reprojects it to the animals' UTM crs, and finds the
#' raster cell of each animal's starting location. Optionally takes a
#' boundary (an already-read-in sf object, with a crs already defined),
#' expands the cropped extent (if needed) to cover it, and finds which
#' raster cells fall outside it.
#'
#' The UTM locations used are, for each animal, `x.imp`/`y.imp` (from
#' [interp.data()]) if present, and otherwise `x`/`y` from `xyt.utm` (from
#' [ll2utm()]). If neither is present, [ll2utm()] is run on `ani.list`
#' first. All animals must be in the same UTM crs (`crs.utm`).
#'
#' @param ani.list list of animals.  Each list should have a data.frame called "xyt" that has the lat/lon data as columns labeled "lat", "lon", and "t", and also a data.frame called "xyt.utm" with columns labeled "x","y","t"
#' @param weekly.rast RasterBrick with an unprojected (lat/lon) crs
#' @param latlon.range if not `NA`, `c(lon.min, lon.max, lat.min, lat.max)`
#'   used to crop `weekly.rast` instead of the lon/lat range of the
#'   telemetry; if given, this range is used exactly (+ `buffer`) and is
#'   NOT expanded to cover `boundary`, even if `boundary` is bigger/smaller
#'   than it
#' @param utm.rast.res if not `NA`, square cell size (in UTM meters) that
#'   the cropped rasters are coarsened to
#' @param buffer buffer (in degrees) added around the lat/lon range used
#'   for cropping
#' @param boundary if not `NA`, an sf polygon object (already read in, with
#'   a crs already defined); the cropped extent is expanded (if needed) to
#'   include it, and it is used to find out-of-boundary raster cells
#'
#' @return A list:
#'   * `ani.list` - `ani.list`, with these added to each element:
#'     `x.strt`, `y.strt` (first UTM location: first value of `x.imp`,
#'     `y.imp`), `cell.strt` (`weekly.crop.utm` cell index of `(x.strt,
#'     y.strt)`), `cell.strt.ll` (`weekly.crop.ll` cell index of the same
#'     location, in lat/lon)
#'   * `weekly.crop.ll` - `weekly.rast` cropped to the lat/lon range
#'     (+ `buffer`, + `boundary`)
#'   * `weekly.crop.utm` - `weekly.crop.ll` reprojected to the animals'
#'     `crs.utm` (negative values from reprojection set to 0)
#'   * `idx.oob.ll` - indices of `weekly.crop.ll` cells outside `boundary`
#'     (`integer(0)` if `boundary` is `NA`)
#'   * `idx.oob.utm` - indices of `weekly.crop.utm` cells outside
#'     `boundary` (`integer(0)` if `boundary` is `NA`)
#' @examples
#' \dontrun{
#' ## needs a real telemetry ani.list and a weekly eBird RasterBrick;
#' ##  see vignette("imm-data-prep") and vignette("OU-fullyear")
#' combined <- imm.combine(ani.list, eagle.ll, buffer = 2)
#' }
#' @export
imm.combine=function(ani.list,weekly.rast,latlon.range=NA,utm.rast.res=NA,buffer=1,boundary=NA){
    crs.latlon=crs(weekly.rast)

    ## UTM locations for each animal: x.imp/y.imp, or xyt.utm, or run ll2utm
    has.imp=all(sapply(ani.list,function(a) !is.null(a$x.imp) && !is.null(a$y.imp)))
    if(!has.imp && !all(sapply(ani.list,function(a) !is.null(a$xyt.utm)))){
        cat("no x.imp/y.imp or xyt.utm found; running ll2utm","\n")
        ani.list=ll2utm(ani.list)
    }
    if(has.imp){
        x.list=lapply(ani.list,function(a) a$x.imp)
        y.list=lapply(ani.list,function(a) a$y.imp)
    }else{
        cat("no x.imp/y.imp found; using x/y from xyt.utm","\n")
        x.list=lapply(ani.list,function(a) a$xyt.utm$x)
        y.list=lapply(ani.list,function(a) a$xyt.utm$y)
    }
    crs.all=unique(sapply(ani.list,function(a) a$crs.utm))
    if(length(crs.all)>1){
        stop("all animals must have the same crs.utm (run ll2utm without utm.zone='each')")
    }
    crs.utm=crs.all

    ## all locations in lat/lon, for cropping
    xy.all=data.frame(x=unlist(x.list),y=unlist(y.list))
    xy.all=xy.all[!is.na(xy.all$x) & !is.na(xy.all$y),]
    ll.all=st_coordinates(st_transform(st_as_sf(xy.all,coords=c("x","y"),crs=crs.utm),crs=st_crs(crs.latlon)))

    have.boundary=inherits(boundary,"sf")
    have.custom.range=!(length(latlon.range)==1 && is.na(latlon.range))

    ## lat/lon range used for cropping
    if(!have.custom.range){
        lon.range=range(ll.all[,1])
        lat.range=range(ll.all[,2])
    }else{
        lon.range=latlon.range[1:2]
        lat.range=latlon.range[3:4]
    }

    if(have.boundary){
        boundary.ll=st_transform(boundary,crs.latlon)
    }

    ## expanding the range (if needed) so the crop covers the boundary shapefile -
    ##  only when the user hasn't specified their own latlon.range, since a
    ##  user-supplied latlon.range should be used exactly, regardless of
    ##  whether it's bigger or smaller than the data or the boundary
    if(have.boundary && !have.custom.range){
        bbox.ll=st_bbox(boundary.ll)
        lon.range=range(c(lon.range,bbox.ll["xmin"],bbox.ll["xmax"]))
        lat.range=range(c(lat.range,bbox.ll["ymin"],bbox.ll["ymax"]))
    }

    lon.range=lon.range+c(-buffer,buffer)
    lat.range=lat.range+c(-buffer,buffer)

    cat("cropping raster to lon = ",lon.range," lat = ",lat.range,"\n")
    weekly.crop.ll=crop(weekly.rast,c(lon.range[1],lon.range[2],lat.range[1],lat.range[2]))

    ## reprojecting cropped raster into the animals' UTM crs
    cat("projecting raster to ",crs.utm,"\n")
    if(is.na(utm.rast.res)){
        weekly.crop.utm=projectRaster(weekly.crop.ll,crs=crs.utm)
    }else{
        ## reproject straight to the target square resolution
        weekly.crop.utm=projectRaster(weekly.crop.ll,crs=crs.utm,res=utm.rast.res)
        ## coarsen the lat/lon raster to (roughly) match, so the two grids
        ##  have similar numbers of cells
        fact.col=max(1,round(ncol(weekly.crop.ll)/ncol(weekly.crop.utm)))
        fact.row=max(1,round(nrow(weekly.crop.ll)/nrow(weekly.crop.utm)))
        weekly.crop.ll=aggregate(weekly.crop.ll,fact=c(fact.col,fact.row))
    }
    ## bilinear reprojection can give small negative values; set them to 0
    vals.utm=values(weekly.crop.utm)
    vals.utm[!is.na(vals.utm) & vals.utm<0]=0
    values(weekly.crop.utm)=vals.utm

    ## finding raster cells that fall outside the boundary shapefile
    if(have.boundary){
        boundary.utm=st_transform(boundary,crs.utm)
        weekly.mask.ll=mask(weekly.crop.ll,boundary.ll)
        weekly.mask.utm=mask(weekly.crop.utm,boundary.utm)
        n.na.ll=rowSums(is.na(values(weekly.mask.ll)))
        idx.oob.ll=which(n.na.ll==nlayers(weekly.mask.ll))
        n.na.utm=rowSums(is.na(values(weekly.mask.utm)))
        idx.oob.utm=which(n.na.utm==nlayers(weekly.mask.utm))
    }else{
        idx.oob.ll=integer(0)
        idx.oob.utm=integer(0)
    }

    ## starting locations and their raster cells
    xy.strt=cbind(sapply(x.list,function(v) v[1]),sapply(y.list,function(v) v[1]))
    ll.strt=matrix(NA,nrow(xy.strt),2)
    idx.ok=which(!is.na(xy.strt[,1]) & !is.na(xy.strt[,2]))
    ll.strt[idx.ok,]=st_coordinates(st_transform(st_as_sf(data.frame(x=xy.strt[idx.ok,1],y=xy.strt[idx.ok,2]),
                                                          coords=c("x","y"),crs=crs.utm),crs=st_crs(crs.latlon)))
    cell.strt=cellFromXY(weekly.crop.utm,xy.strt)
    cell.strt.ll=cellFromXY(weekly.crop.ll,ll.strt)
    for(i in 1:length(ani.list)){
        ani.list[[i]]$x.strt=xy.strt[i,1]
        ani.list[[i]]$y.strt=xy.strt[i,2]
        ani.list[[i]]$cell.strt=cell.strt[i]
        ani.list[[i]]$cell.strt.ll=cell.strt.ll[i]
    }

    list(ani.list=ani.list,weekly.crop.ll=weekly.crop.ll,weekly.crop.utm=weekly.crop.utm,
         idx.oob.ll=idx.oob.ll,idx.oob.utm=idx.oob.utm)
}
