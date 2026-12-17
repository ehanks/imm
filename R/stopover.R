#' Find stopover sites from animal locations using modal clustering
#'
#' Clusters an animal's UTM locations (`xyt.utm`, from [ll2utm()]) using
#' modal (mean shift) clustering (`LPCM::ms`), then cleans up the cluster
#' labels.
#'
#' `ani` can be either a list (with an
#' `"xyt.utm"` data.frame), or a whole list of such elements, in which case
#' each animal is clustered separately.
#'
#' @param ani one animal (list with `xyt.utm`), or a list of animals
#' @param n.nb.for.bw neighbor used for the bandwidth: the distance from
#'   each point to its `n.nb.for.bw`-th nearest neighbor
#' @param min.stop.time visits to a cluster lasting less than this time
#'   (in the units of the `tname` column, e.g. days for `jday`) are
#'   relabeled (see Value). The time of a visit is the sum of the time
#'   weights of its locations, where each location gets half the time gap to
#'   the location before it plus half the gap to the location after it (at
#'   the first/last location of the track, the missing gap is taken to be
#'   the same as the gap on the other side). On a regular time grid with
#'   spacing `dt`, `min.stop.time = k * dt` drops visits with fewer than
#'   `k` locations
#' @param tname column of `xyt.utm` with the times of the locations (in
#'   increasing order, no `NA`s; a gap where the time goes backwards is
#'   counted as 0 time, with a warning)
#' @param min.clust.sep clusters whose centers (modes) are closer than this
#'   (m) are grouped into one cluster, including chains of clusters (A near
#'   B, B near C -> A,B,C grouped); 0 = no grouping
#' @param min.switches for `clust.grp`: two clusters are grouped if the
#'   bird switches between them at least this many times (counting only
#'   visits to those two clusters, so trips via other clusters count). 3
#'   (A B A B) is the smallest useful value: it is exactly when each
#'   cluster is visited during the other's time span (first to last
#'   visit). `Inf` = no grouping
#' @param max.grp.dist for `clust.grp`: only clusters whose centers (mean
#'   of their `clust.adj` points) are closer than this (m) can be grouped
#' @param h if not `NA`, mean shift bandwidth (m), used instead of the
#'   nearest-neighbor bandwidth
#' @param bw.quantile quantile of the nearest-neighbor distances used as
#'   the bandwidth (0.5 = median)
#' @param thr `LPCM::ms` threshold for merging mean shift endpoints into
#'   the same cluster (larger = fewer clusters)
#'
#' @return The animal (or list of animals), with three columns added to
#'   `xyt.utm`:
#'   * `clust.orig` - cluster labels from `LPCM::ms`
#'   * `clust.adj` - adjusted cluster labels: (0) clusters closer than
#'     `min.clust.sep` are grouped, and take the smallest label in their
#'     group; (1) clusters with only 1 point in them are set to `NA`; (2)
#'     each visit (run of consecutive locations) to a cluster lasting less
#'     than `min.stop.time` is set to the cluster visited just before and
#'     after it, if those are the same cluster, and `NA` otherwise
#'     (including at the start/end of the track, or next to an `NA`). The
#'     relabeled visit then joins the visits on either side, and its time
#'     is added to theirs. This is repeated until no visits shorter than
#'     `min.stop.time` remain.
#'   * `clust.grp` - `clust.adj`, with clusters the bird moves back and
#'     forth between grouped (see `min.switches`, `max.grp.dist`),
#'     including chains (A<->B, B<->C -> A,B,C grouped). Each group takes
#'     the smallest label in it. Then, any run of `NA`s with the same
#'     group just before and just after it is set to that group.
#'
#'   and `"clust.h"`, the bandwidth (m) used, added to the animal's
#'   element.
#' @examples
#' ## a track visiting two separated areas, with a quick transit between them
#' n1 <- 15; n2 <- 15; n3 <- 15
#' x <- c(rnorm(n1, 0, 50), seq(0, 5000, length.out = 5), rnorm(n2, 5000, 50),
#'        seq(5000, 0, length.out = 5), rnorm(n3, 0, 50))
#' y <- rep(0, length(x))
#' ani <- list(ID = "bird1", yr = 2019,
#'             xyt.utm = data.frame(x = x, y = y, jday = seq_along(x)))
#' ani <- stopover.cluster(ani, min.clust.sep = 500)
#' table(ani$xyt.utm$clust.adj, useNA = "ifany")
#' @export
stopover.cluster=function(ani,n.nb.for.bw=1,min.stop.time=2,tname="jday",min.clust.sep=0,min.switches=4,max.grp.dist=10000,
                         h=NA,bw.quantile=0.5,thr=0.01){
    ## list of animals: apply to each one
    if(is.null(ani$xyt.utm)){
        for(i in 1:length(ani)){
            cat("clustering ",i," of ",length(ani),"\n")
            ani[[i]]=stopover.cluster(ani[[i]],n.nb.for.bw=n.nb.for.bw,min.stop.time=min.stop.time,tname=tname,
                                      min.clust.sep=min.clust.sep,min.switches=min.switches,max.grp.dist=max.grp.dist,
                                      h=h,bw.quantile=bw.quantile,thr=thr)
        }
        return(ani)
    }

    if(is.null(ani$xyt.utm[[tname]])){
        stop("xyt.utm has no time column '",tname,"' (see the tname argument)")
    }
    xy=ani$xyt.utm[,c("x","y")]
    idx.ok=which(!is.na(xy$x) & !is.na(xy$y))

    ## bandwidth (in meters, so the data are not rescaled in LPCM::ms)
    if(is.na(h)){
        knn.dist=dbscan::kNNdist(x=xy[idx.ok,],k=n.nb.for.bw)
        h=as.numeric(quantile(knn.dist,bw.quantile))
    }

    ## modal clustering (a matrix is much faster than a data.frame in LPCM::ms)
    modal.clust=LPCM::ms(X=as.matrix(xy[idx.ok,]),h=h,thr=thr,scaled=0,plot=FALSE)
    clust.orig=rep(NA,nrow(xy))
    clust.orig[idx.ok]=modal.clust$cluster.label

    ## (0) grouping clusters whose centers are closer than min.clust.sep.
    ##  Each cluster repeatedly takes the smallest group label among the
    ##  clusters within min.clust.sep of it, until nothing changes
    clust.adj=clust.orig
    centers=modal.clust$cluster.center
    if(min.clust.sep>0 && nrow(centers)>1){
        close=as.matrix(dist(centers))<min.clust.sep
        clust.adj=link.groups(close)[clust.orig]
    }

    ## (1) clusters with only one point are set to NA
    n.per.clust=table(clust.adj)
    clust.single=as.numeric(names(n.per.clust)[n.per.clust==1])
    clust.adj[clust.adj %in% clust.single]=NA

    ## (2) short visits to a cluster
    clust.adj=relabel.short.visits(clust.adj,stop.time.weights(ani$xyt.utm[[tname]]),min.stop.time)

    ## (3) grouping clusters the bird moves back and forth between.
    ##  visits = sequence of clusters visited (NA dropped, repeats collapsed)
    clust.grp=clust.adj
    cl=sort(unique(na.omit(clust.adj)))
    if(length(cl)>1 && is.finite(min.switches)){
        visits=na.omit(clust.adj)
        visits=visits[c(TRUE,diff(visits)!=0)]
        centers.adj=t(sapply(cl,function(k) colMeans(xy[which(clust.adj==k),])))
        d.adj=as.matrix(dist(centers.adj))
        link=diag(length(cl))==1
        for(a in 1:(length(cl)-1)){
            for(b in (a+1):length(cl)){
                if(d.adj[a,b]<max.grp.dist){
                    ab=visits[visits %in% cl[c(a,b)]]
                    n.switches=sum(diff(ab)!=0)
                    if(n.switches>=min.switches){
                        link[a,b]=TRUE
                        link[b,a]=TRUE
                    }
                }
            }
        }
        grp=cl[link.groups(link)]
        clust.grp=grp[match(clust.adj,cl)]
    }

    ## (4) filling NA gaps that have the same group on both sides
    runs=rle(ifelse(is.na(clust.grp),-1,clust.grp))
    vals=runs$values
    n.runs=length(vals)
    before=c(-1,vals[-n.runs])
    after=c(vals[-1],-1)
    fill=vals==-1 & before!=-1 & before==after
    vals[fill]=before[fill]
    clust.grp=rep(vals,runs$lengths)
    clust.grp[clust.grp==-1]=NA

    ani$xyt.utm$clust.orig=clust.orig
    ani$xyt.utm$clust.adj=clust.adj
    ani$xyt.utm$clust.grp=clust.grp
    ani$clust.h=h
    ani
}



#' Time weights for each location (midpoint weights)
#'
#' Each location gets half the time gap to the location before it plus half
#' the gap to the location after it. At the first (last) location, the
#' missing gap is taken to be the same as the gap after (before) it, so on
#' a regular time grid with spacing `dt` every weight is `dt`. A negative
#' gap (time going backwards) is counted as 0, with a warning. Used by
#' [stopover.cluster()].
#'
#' @param t times of the locations, in time order (no `NA`s)
#' @return vector of weights, the same length as `t`
#' @noRd
stop.time.weights=function(t){
    if(any(is.na(t))){
        stop("the time column has NA values")
    }
    n=length(t)
    if(n<2){
        return(rep(0,n))
    }
    dt=diff(t)
    ## a time going backwards (e.g. a few seconds of clock jitter) counts as
    ##  no time
    if(any(dt<0)){
        warning(sum(dt<0)," time gap(s) are negative (times not in increasing order); these are counted as 0 time")
        dt=pmax(dt,0)
    }
    (c(dt[1],dt)+c(dt,dt[n-1]))/2
}



#' Relabel short visits to a cluster
#'
#' Step (2) of [stopover.cluster()]. The time of a visit (run of
#' consecutive locations with the same non-`NA` label) is the sum of `w`
#' over its locations. Each visit lasting less than `min.stop.time` is set
#' to the label just before and after it, if those are the same, and `NA`
#' otherwise. Runs are found once with `NA` as its own value (-1), and the
#' passes then work on the run values / lengths / durations directly. In
#' each pass, all short runs are relabeled based on their neighbors at the
#' start of that pass, and neighboring runs with the same value are merged
#' (adding their durations). Passes are repeated until no short runs remain
#' (each pass removes at least one non-`NA` run, so this always ends).
#'
#' @param lab cluster labels, one per location (`NA` = no cluster)
#' @param w time weight of each location (from `stop.time.weights()`)
#' @param min.stop.time minimum visit time
#' @return the new labels
#' @noRd
relabel.short.visits=function(lab,w,min.stop.time){
    runs=rle(ifelse(is.na(lab),-1,lab))
    vals=runs$values
    lens=runs$lengths
    dur=as.vector(rowsum(w,rep(seq_along(lens),lens)))
    ## relative tolerance, so that e.g. 3 hourly locations (3 x 1/24 days)
    ##  are not "shorter" than min.stop.time=3/24 because of rounding
    min.dur=min.stop.time*(1-1e-8)
    repeat{
        short=vals!=-1 & dur<min.dur
        if(!any(short)){
            break
        }
        n.runs=length(vals)
        before=c(-1,vals[-n.runs])
        after=c(vals[-1],-1)
        same=before!=-1 & before==after
        vals[short]=ifelse(same[short],before[short],-1)
        ## merging neighboring runs with the same value
        grp=cumsum(c(TRUE,vals[-1]!=vals[-n.runs]))
        vals=vals[!duplicated(grp)]
        lens=as.vector(rowsum(lens,grp))
        dur=as.vector(rowsum(dur,grp))
    }
    out=rep(vals,lens)
    out[out==-1]=NA
    out
}



#' Find groups of linked items
#'
#' Finds groups of linked items, including chains (1-2 and 2-3 linked ->
#' 1,2,3 in one group). Used by [stopover.cluster()].
#'
#' @param link square logical matrix, `TRUE` if items i and j are linked
#'   (diagonal must be `TRUE`)
#'
#' @return For each item, the smallest index in its group. Each item
#'   repeatedly takes the smallest group label among the items linked to
#'   it, until nothing changes.
#' @examples
#' ## items 1-2 and 2-3 linked -> one group; 4 on its own
#' link <- matrix(FALSE, 4, 4)
#' diag(link) <- TRUE
#' link[1,2] <- link[2,1] <- TRUE
#' link[2,3] <- link[3,2] <- TRUE
#' link.groups(link)
#' @export
link.groups=function(link){
    grp=1:nrow(link)
    repeat{
        grp.new=apply(link,1,function(l) min(grp[l]))
        if(all(grp.new==grp)){
            break
        }
        grp=grp.new
    }
    grp
}



#' Split a clustered track into stopover and migration segments
#'
#' Splits an animal's `xyt.utm` (from [stopover.cluster()]) into
#' `"stop.utm"` (fixes in a cluster) and `"mig.utm"` (fixes between
#' clusters).
#'
#' `ani` can be either one element of a list like `mallard.telem`, or a
#' whole list of such elements, in which case each animal is split
#' separately.
#'
#' A "run" is a maximal set of consecutive fixes with the same (non-NA)
#' cluster label. With K runs, numbered k=1..K in time:
#' * `stop.utm` - all fixes in runs, with `segment.id = 2k-1` for run k
#'   (odd)
#' * `mig.utm` - the fixes between runs, with `segment.id = 2k` for the
#'   section after run k (even); 0 = section before the first run. Each
#'   section also includes the last fix of the run before it and the
#'   first fix of the run after it (when those runs exist), flagged by
#'   `endpt = 1` (`endpt = 0` for all other fixes). Two runs with no fixes
#'   between them (e.g. `clust.orig`) still get a section, made up of just
#'   the two endpoints. If there are no runs, all fixes are in section 0.
#'
#' Both keep all columns of `xyt.utm`.
#'
#' Also makes `summary.mig.stop`, a data.frame with one row per segment
#' (stop and mig, in `segment.id` order), using all fixes in the segment
#' (including endpoints, for mig), ordered by time:
#' * `x.start`, `x.end`, `x.mean`, `y.start`, `y.end`, `y.mean` - first,
#'   last, and mean x and y (m)
#' * `jday.start`, `jday.end` - first and last jday
#' * `total.dist` - straight-line distance from start to end (m)
#' * `total.time` - `jday.end - jday.start` (days)
#' * `ID`, `yr` - from the animal's element
#' * `segment.id` - odd = stop, even = mig
#' * `type` - `"stop"` or `"mig"`
#'
#' @param ani one animal (list with `xyt.utm`), or a list of animals
#' @param clust.col column of `xyt.utm` with the cluster labels to use
#'   (`"clust.orig"`, `"clust.adj"`, or `"clust.grp"`); `NA` = not in a
#'   cluster
#'
#' @return The animal (or list of animals) with `stop.utm`, `mig.utm`, and
#'   `summary.mig.stop` added.
#' @examples
#' ## a track visiting two separated areas, with a quick transit between them
#' n1 <- 15; n2 <- 15; n3 <- 15
#' x <- c(rnorm(n1, 0, 50), seq(0, 5000, length.out = 5), rnorm(n2, 5000, 50),
#'        seq(5000, 0, length.out = 5), rnorm(n3, 0, 50))
#' y <- rep(0, length(x))
#' ani <- list(ID = "bird1", yr = 2019,
#'             xyt.utm = data.frame(x = x, y = y, jday = seq_along(x)))
#' ani <- stopover.cluster(ani, min.clust.sep = 500)
#' ani <- stop.mig.split(ani)
#' ani$summary.mig.stop
#' @export
stop.mig.split=function(ani,clust.col="clust.grp"){
    ## list of animals: apply to each one
    if(is.null(ani$xyt.utm)){
        for(i in 1:length(ani)){
            ani[[i]]=stop.mig.split(ani[[i]],clust.col=clust.col)
        }
        return(ani)
    }

    xyt=ani$xyt.utm
    lab=xyt[,clust.col]

    ## runs (NA as its own value, -1)
    runs=rle(ifelse(is.na(lab),-1,lab))
    run.end=cumsum(runs$lengths)
    run.start=run.end-runs$lengths+1
    idx.clust=which(runs$values!=-1)
    K=length(idx.clust)

    ## stops: fixes in runs, run k -> segment.id=2k-1
    stop.idx=integer()
    stop.seg=integer()
    for(k in seq_len(K)){
        r=idx.clust[k]
        stop.idx=c(stop.idx,run.start[r]:run.end[r])
        stop.seg=c(stop.seg,rep(2*k-1,runs$lengths[r]))
    }
    stop.utm=xyt[stop.idx,]
    stop.utm$segment.id=stop.seg

    ## mig: section j (between run j and run j+1) -> segment.id=2j
    mig.idx=integer()
    mig.seg=integer()
    mig.endpt=integer()
    if(K==0){
        mig.idx=1:nrow(xyt)
        mig.seg=rep(0,nrow(xyt))
        mig.endpt=rep(0,nrow(xyt))
    }else{
        for(j in 0:K){
            ## fixes between run j and run j+1
            from=ifelse(j==0,1,run.end[idx.clust[j]]+1)
            to=ifelse(j==K,nrow(xyt),run.start[idx.clust[j+1]]-1)
            between=if(from<=to) from:to else integer()
            ## sections before the first / after the last run only exist
            ##  if there are fixes there
            if((j==0 || j==K) && length(between)==0){
                next
            }
            start.pt=if(j>0) run.end[idx.clust[j]] else integer()
            end.pt=if(j<K) run.start[idx.clust[j+1]] else integer()
            idx=c(start.pt,between,end.pt)
            mig.idx=c(mig.idx,idx)
            mig.seg=c(mig.seg,rep(2*j,length(idx)))
            mig.endpt=c(mig.endpt,rep(1,length(start.pt)),rep(0,length(between)),rep(1,length(end.pt)))
        }
    }
    mig.utm=xyt[mig.idx,]
    mig.utm$segment.id=mig.seg
    mig.utm$endpt=mig.endpt

    rownames(stop.utm)=NULL
    rownames(mig.utm)=NULL

    ## one summary row per segment (stop and mig), in segment.id order
    seg.all=rbind(stop.utm[,c("x","y","jday","segment.id")],mig.utm[,c("x","y","jday","segment.id")])
    seg.ids=sort(unique(seg.all$segment.id))
    summary.mig.stop=data.frame()
    for(s in seg.ids){
        seg=seg.all[seg.all$segment.id==s,]
        seg=seg[order(seg$jday),]
        n=nrow(seg)
        summary.mig.stop=rbind(summary.mig.stop,
                               data.frame(x.start=seg$x[1],x.end=seg$x[n],x.mean=mean(seg$x),
                                          y.start=seg$y[1],y.end=seg$y[n],y.mean=mean(seg$y),
                                          jday.start=seg$jday[1],jday.end=seg$jday[n],
                                          total.dist=sqrt((seg$x[n]-seg$x[1])^2+(seg$y[n]-seg$y[1])^2),
                                          total.time=seg$jday[n]-seg$jday[1],
                                          ID=ani$ID,yr=ani$yr,segment.id=s,
                                          type=ifelse(s %% 2==1,"stop","mig")))
    }

    ani$stop.utm=stop.utm
    ani$mig.utm=mig.utm
    ani$summary.mig.stop=summary.mig.stop
    ani
}
