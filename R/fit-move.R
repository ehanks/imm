## Check a move.model argument: required, one of the models a function
##  supports, with an error listing them otherwise.
check.move.model=function(move.model,allowed=c("nimm","OU","OU-RSF","ssf")){
    if(is.null(move.model)||length(move.model)!=1||is.na(move.model)||!(move.model %in% allowed))
        stop("move.model must be one of ",paste0('"',allowed,'"',collapse=", "),call.=FALSE)
    invisible(move.model)
}



#' Fit a movement model to each animal
#'
#' Fits a movement model to each animal.
#'
#' @param ani.list either a list of animals, with each element in the list being a list itself that contains at least an object called 'xyt.utm', or this entry could be a
#'   list that contains `"ani.list"` as an object along with other objects (e.g.
#'   the output of [imm.combine()])
#' @param move.model (required) name of the movement model to fit (`"nimm"`, `"OU"`
#'   (see [OU.fit.animal()]), `"OU-RSF"` (identical to `"OU"` at this
#'   stage: the fit is stored as `OU.fit`), or `"ssf"` - with ssf coming
#'   soon)
#' @param ... extra arguments passed to the model-fitting function (e.g.
#'   `spring.mig.window`/`fall.mig.window`/`theta.max`/`sigma.min` for `"OU"`, see
#'   [OU.fit.animal()])
#'
#' @return The same kind of object as `ani.list`: the list of animals with
#'   the fit added to each animal (e.g. `nimm.fit`/`OU.fit`), or, if
#'   `ani.list` was a list containing `"ani.list"`, that list with its
#'   `ani.list` updated to include the fit and all other objects unchanged.
#' @examples
#' \dontrun{
#' ## needs the full combined object from imm.combine(); see
#' ##  vignette("OU-fullyear") or vignette("nimm-example")
#' combined <- imm.fit.move(combined, move.model = "OU")
#' }
#' @param progress report progress while fitting. Each bird-year is fitted
#'   independently, so a long run is otherwise silent. The bar is written to
#'   `stderr()`, which keeps it out of knitr output and out of a redirected
#'   stdout log. Defaults to on in an interactive session.
#' @param cores fit bird-years in parallel across this many cores, via
#'   [parallel::mclapply()]. Forking is POSIX-only, so values above 1 are
#'   ignored on Windows. The parallel path cannot report progress, so
#'   `cores > 1` and `progress` do not combine.
#' @export
imm.fit.move = function(ani.list,move.model,progress=interactive()||!is.null(getOption("imm.progress")),
                        cores=1,...){
    if(missing(move.model)) move.model=NULL
    check.move.model(move.model)
    if(!is.null(ani.list$ani.list)){
        combined=ani.list
        combined$ani.list=imm.fit.move(combined$ani.list,move.model=move.model,
                                       progress=progress,cores=cores,...)
        return(combined)
    }
    ##
    ## Nonparametric integrated movement model code
    ##
    if(move.model=="nimm"){
        cat("Nonparametric Model for Movement","\n",
            "Centers data by subtracting first locations","\n")
        if(is.null(ani.list[[1]]$x.imp)){
            cat("Imputing missing data as needed", "\n", "You should likely do this yourself to verify it","\n")
            ani.list=interp.data(ani.list,max.missing.vals=60,k.impute=50)
        }
        for(i in 1:length(ani.list)){
            ani.list[[i]]$nimm.fit = cbind(ani.list[[i]]$x.imp-ani.list[[i]]$x.strt,ani.list[[i]]$y.imp-ani.list[[i]]$y.strt)
        }
    }
    ##
    ## Time-varying OU model (Shull-InReview.pdf eqs 5-9): MLE of theta,
    ##  sigma, m1, m2, m3, b1, b2 for each bird-year
    ##
    ##  ("OU-RSF" shares the individual movement model with "OU" exactly,
    ##  and stores its fit under the same name, OU.fit)
    if(move.model %in% c("OU","OU-RSF")){
        cat("Time-varying OU model for movement","\n")
        if(is.null(ani.list[[1]]$x.imp)){
            cat("Imputing missing data as needed", "\n", "You should likely do this yourself to verify it","\n")
            ani.list=interp.data(ani.list,max.missing.vals=30,k.impute=50)
        }
        ##  Bird-years are independent, so this loop is the obvious place to
        ##  spend cores. mclapply() forks, which is POSIX-only; on Windows
        ##  cores > 1 is ignored rather than failing, and the sequential path
        ##  is the one that can report progress as it goes.
        N=length(ani.list)
        fit.one=function(i) tryCatch(
            OU.fit.animal(seq_along(ani.list[[i]]$x.imp),
                          ani.list[[i]]$x.imp,ani.list[[i]]$y.imp,...),
            error=function(e) NULL)
        if(cores>1&&.Platform$OS.type!="windows"&&requireNamespace("parallel",quietly=TRUE)){
            if(progress) cat("  fitting",N,"bird-years on",cores,"cores ...\n")
            fits=parallel::mclapply(seq_len(N),fit.one,mc.cores=cores)
            ##  A forked worker that dies returns a try-error rather than
            ##  throwing, and that must not be stored as if it were a fit.
            fits[vapply(fits,inherits,logical(1),"try-error")]=list(NULL)
            for(i in seq_len(N)) ani.list[[i]]$OU.fit=fits[[i]]
        }else{
            t0=Sys.time()
            for(i in seq_len(N)){
                ani.list[[i]]$OU.fit=fit.one(i)
                if(progress) ou.progress(i,N,t0)
            }
            if(progress) cat("\n",file=stderr())
        }
        if(progress){
            n.bad=sum(vapply(ani.list,function(a) is.null(a$OU.fit),logical(1)))
            if(n.bad) cat("  ",n.bad," of ",N," bird-year(s) failed to fit\n",sep="")
        }
    }
    ##
    ##
    ##
    if(move.model=="ssf"){
        cat("SSF models are not yet implemented")
    }
    ani.list
}



#' Fit a population movement model
#'
#' Fits a population model to model the variation in the individual movement model fits. Methods
#' may vary by movement model.
#'
#' @param ani.list a list of bird-years, or a list that contains one as
#'   `"ani.list"` along with other objects (e.g. the output of
#'   [imm.combine()]). `move.model="OU"` needs the latter form (the
#'   combined object, with `weekly.crop.utm`), not a bare `ani.list`.
#' @param move.model (required) name of the movement model to be fit (`"nimm"`,
#'   `"OU"` (see [OU.fit.pop()]), `"OU-RSF"` (identical to `"OU"` at this
#'   stage: the fit is stored as `OU.pop.fit`), or `"ssf"`)
#' @param ... extra arguments passed to the function fitting the
#'   population model (e.g. `max.clust` for `"nimm"`, see
#'   [nimm.cluster.movement()]; `G.max`/`n.sample`/`jan1.date`/`jul1.date`
#'   for `"OU"`, see [OU.fit.pop()])
#'
#' @return The population model fit, or, if `ani.list` was a list
#'   containing `"ani.list"`, that list with all objects unchanged and the
#'   fit added as `"NAME.pop.fit"` (i.e. `nimm.pop.fit`/`OU.pop.fit`)
#' @examples
#' \dontrun{
#' ## needs the full combined object from imm.combine() + imm.fit.move();
#' ##  see vignette("OU-fullyear") or vignette("nimm-example")
#' combined <- imm.fit.pop(combined, move.model = "OU")
#' }
#' @export
imm.fit.pop=function(ani.list,move.model,...){
    if(missing(move.model)) move.model=NULL
    check.move.model(move.model)
    if(!is.null(ani.list$ani.list)){
        combined=ani.list
        if(move.model %in% c("OU","OU-RSF")){
            ## "OU-RSF" shares the population model with "OU" exactly, and
            ##  stores it under the same name (OU.pop.fit)
            combined[["OU.pop.fit"]]=OU.fit.pop(combined,...)
        }else{
            combined[[paste0(move.model,".pop.fit")]]=imm.fit.pop(combined$ani.list,move.model=move.model,...)
        }
        return(combined)
    }
    pop.fit=NULL
    if(move.model=="nimm"){
        X=do.call(rbind,lapply(ani.list,function(b) b$nimm.fit[,1]))
        Y=do.call(rbind,lapply(ani.list,function(b) b$nimm.fit[,2]))
        pop.fit=nimm.cluster.movement(X,Y,...)
    }
    if(move.model %in% c("OU","OU-RSF")){
        stop("imm.fit.pop(move.model='OU'/'OU-RSF') needs the full combined object from imm.combine() ",
             "(with weekly.crop.utm), not a bare ani.list - call it on that instead")
    }
    if(move.model=="ssf"){
        cat("SSF models are not yet implemented")
    }
    pop.fit$move.model=move.model
    pop.fit
}



#' Cluster centered movement tracks into population-level movement patterns
#'
#' Centers each bird-year's UTM track to start at (0,0), then clusters the
#' centered tracks (by shape) using `Mclust`, fitting models with
#' `1:max.clust` clusters and selecting the number of clusters by BIC.
#'
#' @param X,Y matrices of UTM coordinates (rows = animals, cols = times)
#' @param max.clust maximum number of clusters to consider
#' @param plot if `TRUE`, plot the centered tracks and the BIC curve
#'
#' @return A list:
#'   * `clust.assign` - cluster assignment for each animal (length =
#'     `nrow(X)`)
#'   * `n.clust` - number of clusters selected by BIC
#'   * `mns` - list (length `n.clust`) of 2-row matrices of cluster means;
#'     row 1 = X, row 2 = Y
#'   * `s2vals` - list (length `n.clust`) of 2-row matrices of cluster
#'     variances; row 1 = X, row 2 = Y
#' @examples
#' ## 10 animals, two underlying movement patterns, 8 time points
#' n.time <- 8
#' trend.a <- seq(0, 20, length.out = n.time)    ## moves east
#' trend.b <- seq(0, -20, length.out = n.time)   ## moves west
#' X <- rbind(matrix(trend.a, 5, n.time, byrow = TRUE) + rnorm(5 * n.time, 0, 1),
#'            matrix(trend.b, 5, n.time, byrow = TRUE) + rnorm(5 * n.time, 0, 1))
#' Y <- matrix(rnorm(10 * n.time, 0, 1), 10, n.time)
#' res <- nimm.cluster.movement(X, Y, max.clust = 3)
#' res$n.clust
#' @export
nimm.cluster.movement=function(X,Y,max.clust=7,plot=FALSE){
    ## centering all bird-years to start at (0,0)
    Xc=X-X[,1]
    Yc=Y-Y[,1]

    if(plot){
        par(mfrow=c(1,1))
        plot(Xc[1,1],Yc[1,1],type="n",xlim=c(min(Xc),max(Xc)),ylim=c(min(Yc),max(Yc)),main="Centered Telemetry Data")
        for(i in 1:nrow(Xc)){
            points(Xc[i,],Yc[i,],col=i,lty=i,type="b")
        }
    }

    ## making data for clustering (dropping first, all-zero, column)
    XY=cbind(Xc[,-1],Yc[,-1])
    n.time=ncol(Xc)-1

    ## clustering (using Mclust), selecting the number of clusters by BIC
    xy.cl=mclustBIC(XY,G=1:max.clust)
    if(plot){
        plot(xy.cl)
    }
    cl.fit=Mclust(XY,x=xy.cl)
    summary(cl.fit)
    n.clust=cl.fit$G
    cat("number of clusters selected by BIC = ",n.clust,"\n")

    ## cluster each bird-year is assigned to
    clust.assign=cl.fit$class
    ## table(clust.assign)

    ## cluster means, reshaped from a long vector per cluster into a
    ##  2-row (X,Y) matrix per cluster
    mns.mat=cl.fit$par$mean
    mns=list()
    for(k in 1:n.clust){
        mns[[k]]=rbind(mns.mat[1:n.time,k],mns.mat[(n.time+1):(2*n.time),k])
    }
    ## matplot(mns.mat)

    ## cluster variances, reshaped the same way
    s2vals=list()
    for(k in 1:n.clust){
        s2.vec=diag(cl.fit$par$var$sigma[,,k])
        s2vals[[k]]=rbind(s2.vec[1:n.time],s2.vec[(n.time+1):(2*n.time)])
    }
    ## matplot(sapply(1:n.clust,function(k) diag(cl.fit$par$var$sigma[,,k])))

    list(clust.assign=clust.assign,n.clust=n.clust,mns=mns,s2vals=s2vals)
}


##  A one-line progress report that overwrites itself, with an estimate of
##  the time left from the rate so far.  Written to stderr so that it does
##  not land in knitr output or in a redirected stdout log: a progress bar
##  belongs on the terminal, not in a vignette's printed results.
ou.progress=function(i,n,t0){
    el=as.numeric(difftime(Sys.time(),t0,units="secs"))
    eta=if(i>0) el/i*(n-i) else NA_real_
    fmt=function(s) if(!is.finite(s)) "--" else
        if(s<90) sprintf("%.0fs",s) else sprintf("%.1fm",s/60)
    w=30; done=round(w*i/n)
    msg=sprintf("\r  [%s%s] %d/%d  %s elapsed, ~%s left   ",
                strrep("=",done),strrep(" ",w-done),i,n,fmt(el),fmt(eta))
    cat(msg,file=stderr())
    utils::flush.console()
}
