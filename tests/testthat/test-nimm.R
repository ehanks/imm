## nimm joint likelihood: Gram quantities, gradient, and fit

nimm.toy=function(seed=1,nb=6,M=3,n.obs=400,n.tel=40){
    set.seed(seed)
    Q=matrix(stats::runif(n.obs*nb*M),n.obs,nb*M)/50      ## full design, cluster-major columns
    G=matrix(stats::runif(n.tel*nb),n.tel,nb); G=G/rowSums(G)
    beta=matrix(stats::runif(nb*M),nb,M); beta=beta/rowSums(beta)
    s=drop(Q%*%as.vector(beta))+stats::rnorm(n.obs,0,1e-3)
    cl=apply(G%*%beta,1,function(p) sample(M,1,prob=p))
    ## baseline (last) cluster
    C=rbind(diag(nb*(M-1)),-do.call(cbind,replicate(M-1,diag(nb),simplify=FALSE)))
    c0=c(rep(0,nb*(M-1)),rep(1,nb))
    Qs=Q%*%C; y=s-drop(Q%*%c0)
    list(Qs=Qs,y=y,G=G,cl=cl,nb=nb,M=M,beta=beta,
         prep=list(QtQ=crossprod(Qs),Qts=drop(crossprod(Qs,y)),sts=sum(y^2),N=n.obs,
                   n.basis=nb,n.clust=M,G=G,idx.telem.ok=seq_len(n.tel)))
}

test_that("nimm likelihood from Gram quantities matches the direct computation", {
    d=nimm.toy()
    obj=nimm.objective(d$prep$QtQ,d$prep$Qts,d$prep$sts,d$prep$N,d$G,d$cl,d$nb,d$M)
    set.seed(2); a=stats::rnorm(d$nb*(d$M-1))
    p=obj$pieces(a,grad=FALSE)
    b=as.vector(p$B[,-d$M])
    expect_equal(p$rss,sum((d$y-d$Qs%*%b)^2),tolerance=1e-10)
    expect_equal(rowSums(p$B),rep(1,d$nb))
    expect_equal(p$ll.telem,sum(log((d$G%*%p$B)[cbind(seq_along(d$cl),d$cl)])))
})

test_that("nimm analytic gradient matches finite differences", {
    d=nimm.toy()
    obj=nimm.objective(d$prep$QtQ,d$prep$Qts,d$prep$sts,d$prep$N,d$G,d$cl,d$nb,d$M)
    set.seed(3); a=stats::rnorm(d$nb*(d$M-1))
    g.num=sapply(seq_along(a),function(j){
        e=replace(numeric(length(a)),j,1e-6)
        (obj$f(a+e)-obj$f(a-e))/2e-6
    })
    expect_equal(obj$g(a),g.num,tolerance=1e-5)
})

test_that("imm.joint.mle (nimm) fits without torch and returns valid probabilities", {
    d=nimm.toy()
    fit=imm.joint.mle(d$prep,clust.assign=d$cl,total.steps=500,se.fit=TRUE,print.every=0,move.model="nimm")
    expect_equal(dim(fit$beta.hat),c(d$nb,d$M))
    expect_equal(rowSums(fit$beta.hat),rep(1,d$nb))
    expect_true(all(fit$beta.hat>=0))
    expect_true(fit$tau2.hat>0)
    expect_equal(dim(fit$se.beta.hat),c(d$nb,d$M))
    expect_true(fit$nll<=min(fit$lost_history)+1e-8)
    ## no Adam steps: L-BFGS-B alone still runs
    fit0=imm.joint.mle(d$prep,clust.assign=d$cl,total.steps=0,print.every=0,move.model="nimm")
    expect_equal(fit0$n.steps.run,0)
    expect_true(is.finite(fit0$nll))
})
