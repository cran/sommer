## -----------------------------------------------------------------------------
library(sommer)
data(DT_example, package="enhancer")
DT <- DT_example
A <- A_example

ans1 <- mmes(Yield~1,
  random= ~ Name + Env + Env:Name + Env:Block,
  rcov= ~ units,
  data=DT,
  control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
summary(ans1)$varcomp
vcDelta(ans1, h2 ~ V1 / ( V1 + (V3/5) + (V5/10) ) )

## -----------------------------------------------------------------------------
data(DT_cpdata, package="enhancer")
DT <- DT_cpdata
GT <- GT_cpdata
MP <- MP_cpdata
DT$idd <-DT$id; DT$ide <-DT$id
### look at the data
A <- A.mat(GT) # additive relationship matrix
D <- D.mat(GT) # dominance relationship matrix
E <- E.mat(GT) # epistatic relationship matrix

Ai <- solve(A + diag(1e-5, nrow(A), nrow(A)))
Ai[lower.tri(Ai)] <- t(Ai)[lower.tri(Ai)] # fill the lower triangular
Ai <- as(as(as( Ai,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
attr(Ai, "inverse")=TRUE

Di <- solve(D+ diag(1e-5, nrow(A), nrow(A)))
Di <- as(as(as( Di,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
attr(Di, "inverse")=TRUE


# ans.ADE <- mmes(Yield~1, 
#                  random=~vsm(ism(id),Gu=Ai) + vsm(ism(idd),Gu=Di), 
#                  rcov=~units, data=DT,
#                  control=mmes_control(convergence=list(maxIters=10),
#                    diagnostics=list(verbose=FALSE)))
# (summary(ans.ADE)$varcomp)
# vcDelta(ans.ADE, h2 ~ (V1) / ( V1+V3) ) # narrow sense
# vcDelta(ans.ADE, h2 ~ (V1+V2) / ( V1+V2+V3) ) # broad-sense

## ----fig.show='hold'----------------------------------------------------------
data(DT_cornhybrids, package="enhancer")
DT <- DT_cornhybrids
DTi <- DTi_cornhybrids
GT <- GT_cornhybrids
### fit the model
modFD <- mmes(Yield~1,
  random=~ vsm(atm(Location,c("3","4")),ism(GCA2)),
  rcov= ~ vsm(dsm(Location),ism(units)),
  data=DT,
  control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
summary(modFD)

## -----------------------------------------------------------------------------
data(DT_cpdata, package="enhancer")
DT <- DT_cpdata
GT <- GT_cpdata
MP <- MP_cpdata
### look at the data
A <- A.mat(GT) # additive relationship matrix
Ai <- solve(A+ diag(1e-4, nrow(A),nrow(A))) 
Ai[lower.tri(Ai)] <- t(Ai)[lower.tri(Ai)] # fill the lower triangular
Ai <- as(as(as( Ai,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
attr(Ai, "inverse")=TRUE

ans <- mmes(color~1,
  random=~vsm(ism(id),Gu=Ai),
  rcov=~units,
  data=DT,
  control = mmes_control(convergence = list(maxIters = 10),
  diagnostics = list(verbose = FALSE)))
summary(ans)$varcomp
vcDelta(ans, h2 ~ (V1) / ( V1+V2) )


## -----------------------------------------------------------------------------
data(DT_cornhybrids, package="enhancer")
DT <- DT_cornhybrids
DTi <- DTi_cornhybrids
GT <- GT_cornhybrids

modFD <- mmes(Yield~Location,
  random=~GCA1+GCA2+SCA,
  rcov=~units,
  data=DT,
  control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
(suma <- summary(modFD)$varcomp)
Vgca <- sum(suma[1:2,"estimate"])
Vsca <- suma[3,"estimate"]
Ve <- suma[4,"estimate"]
Va = 4*Vgca
Vd = 4*Vsca
Vg <- Va + Vd
(H2 <- Vg / (Vg + (Ve)) )
(h2 <- Va / (Vg + (Ve)) )

## -----------------------------------------------------------------------------
data("DT_halfdiallel", package="enhancer")
DT <- DT_halfdiallel
head(DT)
DT$femalef <- as.factor(DT$female)
DT$malef <- as.factor(DT$male)
DT$genof <- as.factor(DT$geno)
#### model using overlay
modh <- mmes(sugar~1,
  random=~vsm(ism(overlay(femalef,malef)) )
             + genof,
  data=DT,
  control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
summary(modh)$varcomp

## -----------------------------------------------------------------------------

data(DT_wheat, package="enhancer")
DT <- DT_wheat[seq_len(min(250L, nrow(DT_wheat))), , drop=FALSE]
GT <- apply(GT_wheat[seq_len(nrow(DT)), seq_len(min(100L, ncol(GT_wheat))), drop=FALSE],
            2, as.numeric) - 1
rownames(GT) <- rownames(DT)

colnames(DT) <- paste0("X",1:ncol(DT))
DT <- as.data.frame(DT);DT$id <- as.factor(rownames(DT))
# select environment 1
K <- A.mat(GT) # additive relationship matrix
colnames(K) <- rownames(K) <- rownames(DT)
Ki <- solve(K+ diag(1e-4, nrow(K),nrow(K))) 
Ki[lower.tri(Ki)] <- t(Ki)[lower.tri(Ki)] # fill the lower triangular
Ki <- as(as(as( Ki,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
attr(Ki, "inverse")=TRUE


# GBLUP pedigree-based approach
set.seed(12345)
y.trn <- DT
vv <- sample(rownames(DT),round(nrow(DT)/5))
y.trn[vv,"X1"] <- NA
head(y.trn)
## GBLUP with mmes
ans <- mmes(X1~1,
  random=~vsm(ism(id),Gu=Ki),
  rcov=~units,
  data=y.trn,
  control = mmes_control(convergence = list(maxIters = 1L),
                         diagnostics = list(verbose = FALSE))) # kinship based
cor(ans$u[vv,] ,DT[vv,"X1"], use="complete")

## rrBLUP with mmer
ans2 <- mmer(X1~1,
             random=~vsr(list(GT)), 
             rcov=~units, getPEV = TRUE,
             nIters = 1,
             data=y.trn, verbose = FALSE) # kinship based

u <- GT %*% ans2$U$`u:GT`$X1 # BLUPs for individuals
rownames(u) <- rownames(GT)
cor(u[vv,],DT[vv,"X1"]) # same correlation
# the same can be applied in multi-response models in GBLUP or rrBLUP



## ----eval=FALSE---------------------------------------------------------------
# G <- A.mat(GT)
# Ki <- solve(0.99 * G + 0.01 * diag(nrow(G))); attr(Ki, "inverse") <- TRUE
# ans <- mmes(X1 ~ 1,
#   random = ~ vsm(ism(id), Gu = Ki),
#   data = y.trn,
#   control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
# markers <- meffects_mmes(ans,
#   1,
#   GT,
#   se = TRUE,
#   control = mmes_control(update = list(recovery = 0.01)))
# head(markers[order(markers$p.value), ])

## -----------------------------------------------------------------------------
data(DT_ige, package="enhancer")
DT <- DT_ige
Af <- A_ige
An <- A_ige

# Direct genetic effects model
modDGE <- mmes(trait ~ block,
  random = ~ focal,
  rcov = ~ units,
  data = DT,
  control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
summary(modDGE)$varcomp


## -----------------------------------------------------------------------------
data(DT_ige, package="enhancer")
DT <- DT_ige
A <- A_ige

## Indirect genetic effects model
modIGE <- mmes(trait ~ block,
  random = ~ focal + neighbour,
  rcov = ~ units,
  data = DT,
  control = mmes_control(diagnostics = list(dateWarning = FALSE, verbose = FALSE)))
summary(modIGE)$varcomp


## -----------------------------------------------------------------------------

modIGE <- mmes(trait ~ block,
  random = ~ strm(dge = vsm(ism(focal)), ige = vsm(ism(neighbour))),
  rcov = ~ units,
  data = DT,
  control = mmes_control(diagnostics = list(dateWarning = FALSE, verbose = FALSE)))
summary(modIGE)$varcomp


## -----------------------------------------------------------------------------

Ai <- solve(A_ige + diag(1e-5, nrow(A_ige),nrow(A_ige) ))
attr(Ai, "inverse") <- TRUE
modIGE <- mmes(trait ~ block,
  random = ~ strm(dge = vsm(ism(focal)), ige = vsm(ism(neighbour)), Gu = Ai),
  rcov = ~ units,
  data = DT,
  control = mmes_control(diagnostics = list(dateWarning = FALSE, verbose = FALSE)))
summary(modIGE)$varcomp


## -----------------------------------------------------------------------------
data(DT_technow, package="enhancer")
DT <- DT_technow

Md <- apply(Md_technow,2,as.numeric)
rownames(Md) <- rownames(Md_technow)
Mf <- apply(Mf_technow,2,as.numeric)
rownames(Mf) <- rownames(Mf_technow)

Md <- (Md*2) - 1
Mf <- (Mf*2) - 1
Ad <- A.mat(Md)
Af <- A.mat(Mf)
Adi <- solve(Ad + diag(1e-4,ncol(Ad),ncol(Ad)))
Adi[lower.tri(Adi)] <- t(Adi)[lower.tri(Adi)] # fill the lower triangular
Adi <- as(as(as( Adi,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
attr(Adi, 'inverse')=TRUE
Afi <- solve(Af + diag(1e-4,ncol(Af),ncol(Af)))
Afi[lower.tri(Afi)] <- t(Afi)[lower.tri(Afi)] # fill the lower triangular
Afi <- as(as(as( Afi,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
attr(Afi, 'inverse')=TRUE
# RUN THE PREDICTION MODEL
y.trn <- DT
vv1 <- which(!is.na(DT$GY))
vv2 <- sample(vv1, 100)
y.trn[vv2,"GY"] <- NA
anss2 <- mmes(GY~1,
  random=~vsm(ism(dent),Gu=Adi) + vsm(ism(flint),Gu=Afi),
  rcov=~units,
  data=y.trn,
  control = mmes_control(formulation = "henderson",
  convergence = list(maxIters = 15),
  diagnostics = list(verbose = FALSE)))
summary(anss2)$varcomp

# zu1 <- model.matrix(~dent-1,y.trn) %*% anss2$uList$`vsm(ism(dent), Gu = Adi)`
# zu2 <- model.matrix(~flint-1,y.trn) %*% anss2$uList$`vsm(ism(flint), Gu = Afi)`
# u <- zu1+zu2+as.vector(anss2$b)
# cor(u[vv2,], DT$GY[vv2])

## -----------------------------------------------------------------------------
# data(DT_cpdata, package="enhancer")
# DT <- DT_cpdata
# GT <- GT_cpdata
# MP <- MP_cpdata
# traits <- c("color","Yield")
# DT[,traits] <- apply(DT[,traits],2,scale)
# DTL <- reshape(DT[,c("id", traits)],
#                idvar = c("id"),
#                varying = traits,
#                v.names = "value", direction = "long",
#                timevar = "trait", times = traits )
# DTL <- DTL[with(DTL, order(trait)), ]
# head(DTL)
# 
# A <- A.mat(GT) # additive relationship matrix
# # if using mmes=TRUE you need to provide the inverse
# Ai <- solve(A + diag(1e-4,ncol(A),ncol(A)))
# Ai[lower.tri(Ai)] <- t(Ai)[lower.tri(Ai)] # fill the lower triangular
# Ai <- as(as(as( Ai,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
# attr(Ai, 'inverse')=TRUE
# #### be patient this model is heavier
# ansm <- mmes( value ~ trait,
#                random=~ vsm(usm(trait), ism(id), Gu=Ai), # Ai if henderson
#                rcov=~ vsm(dsm(trait), ism(units)),
#                data=DTL,
#                control=mmes_control(formulation="henderson"))
# cov2cor(ansm$theta[[1]])


## -----------------------------------------------------------------------------
# DTL <- stackTraits(DT, traits = c("color", "Yield"), keep = "id")
# ansm <- mmes(value ~ trait,
#              random = ~ vsm(usm(trait), ism(id), Gu = Ai),
#              rcov = ~ vsm(usm(trait), ism(record)), data = DTL)
# covmatrix_mmes(ansm, 1)$correlation  # genetic correlation
# covmatrix_mmes(ansm, 2)$correlation  # residual correlation

## ----qg-conditional-fa, eval=FALSE--------------------------------------------
# library(sommer)
# set.seed(2026)
# n.fa <- 20L
# p.fa <- 4L
# traits.fa <- paste0("T", seq_len(p.fa))
# ids.fa <- paste0("g", seq_len(n.fa))
# A.fa <- outer(seq_len(n.fa), seq_len(n.fa),
#               function(i, j) 0.3^abs(i - j))
# dimnames(A.fa) <- list(ids.fa, ids.fa)
# Ai.fa <- solve(A.fa)
# attr(Ai.fa, "inverse") <- TRUE
# 
# L.fa <- matrix(c(0.9, 0.6, -0.5, 0.8), p.fa, 1L)
# G.fa <- 0.7 * tcrossprod(L.fa) + diag(c(0.4, 0.5, 0.6, 0.4))
# R.fa <- 0.3 * tcrossprod(L.fa) + diag(c(0.7, 0.6, 0.8, 0.9))
# U.fa <- t(chol(A.fa)) %*% matrix(rnorm(n.fa * p.fa), n.fa, p.fa) %*%
#   chol(G.fa)
# wide.fa <- data.frame(id = factor(rep(ids.fa, each = 3L), levels = ids.fa))
# Y.fa <- U.fa[as.integer(wide.fa$id), , drop = FALSE] +
#   matrix(rnorm(nrow(wide.fa) * p.fa), nrow(wide.fa), p.fa) %*% chol(R.fa)
# wide.fa[traits.fa] <- as.data.frame(Y.fa)
# wide.fa$T2[c(2, 17)] <- NA
# wide.fa$T4[9] <- NA
# long.fa <- stackTraits(wide.fa, traits = traits.fa, keep = "id")
# 
# control.fa <- mmes_control(
#   representation = list(equations = "conditional"),
#   update = list(method = "ai"),
#   convergence = list(maxIters = 500L),
#   output = list(inverse = 0, covariance = "none",
#                 coefficientMatrix = FALSE, panelSize = 16L),
#   diagnostics = list(verbose = FALSE)
# )
# 
# fit.fa <- mmes(
#   value ~ trait,
#   random = ~ vsm(fam(trait, k = 1), ism(id), Gu = Ai.fa),
#   rcov = ~ vsm(fam(trait, k = 1), ism(record)),
#   data = long.fa, control = control.fa
# )
# fit.fa$convergence
# plot(fit.fa$conditionalFA$likelihood, type = "l",
#      xlab = "Covariance update (including initial state)", ylab = "Restricted log likelihood")
# fit.fa$conditionalFA$updates  # AI or EM recovery at each accepted update

## ----qg-shared-fa, eval=FALSE-------------------------------------------------
# fit.shared.fa <- mmes(
#   value ~ trait,
#   random = ~ vsm(fam(trait, k = 1, shared = "axes"), ism(id), Gu = Ai.fa),
#   rcov = ~ vsm(fam(trait, k = 1, shared = "axes"), ism(record)),
#   data = long.fa, control = control.fa
# )
# fit.shared.fa$convergence
# fit.shared.fa$conditionalFA$state$loading
# fit.shared.fa$conditionalFA$state$weightG
# fit.shared.fa$conditionalFA$state$weightE
# 
# if (fit.shared.fa$convergence) {
#   covmatrix_mmes(fit.shared.fa, term = 1, se = FALSE)$correlation
#   covmatrix_mmes(fit.shared.fa, term = 2, se = FALSE)$correlation
#   loadings_mmes(fit.shared.fa, term = names(fit.shared.fa$uList)[1L])
#   scores_mmes(fit.shared.fa, term = names(fit.shared.fa$uList)[1L])
# }

## ----qg-conditional-em-control, eval=FALSE------------------------------------
# control.em.fa <- mmes_control(
#   representation = list(equations = "conditional"),
#   update = list(method = "em"),
#   convergence = list(maxIters = 500L),
#   output = list(inverse = 0, covariance = "none",
#                 coefficientMatrix = FALSE, panelSize = 16L),
#   diagnostics = list(verbose = FALSE)
# )

## -----------------------------------------------------------------------------
data(DT_legendre)
DT <- DT_legendre
head(DT)
DT$SUBJECT <- paste("s",DT$SUBJECT,sep="_")
DT1 <- DT2 <- DT
DT1$TRAIT <- "T1"
DT2$TRAIT <- "T2"
DT2$Y <- sample(DT2$Y)
DTC <- rbind(DT1,DT2)

## -----------------------------------------------------------------------------
# 
# library(orthopolynom)
# 
# Z <- with(DTC, dsm(leg(X,1)) )$Z
# for(i in 1:ncol(Z)){DTC[,colnames(Z)[i]] <- Z[,i]}
# 
# X <- with(DTC, dsm(TRAIT) )$Z
# for(i in 1:ncol(X)){DTC[,colnames(X)[i]] <- X[,i]}
# 
# A <- diag(length(unique(DTC$SUBJECT)))
# rownames(A) <- colnames(A) <- unique(DTC$SUBJECT)
# Ai <- solve(A + diag(1e-4,ncol(A),ncol(A)))
# Ai[lower.tri(Ai)] <- t(Ai)[lower.tri(Ai)] # fill the lower triangular
# Ai <- as(as(as( Ai,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
# attr(Ai, 'inverse')=TRUE
# ##
# M <- model.matrix(~ T1:leg0 + T1:leg1 + T2:leg0 + T2:leg1 - 1 , data=DTC)
# mRR2b<-mmes(Y ~ Xf,
#             random=~ vsm( usm( M ) ,  ism(SUBJECT) , Gu = Ai),
#             rcov = ~ vsm( dsm(TRAIT), ism(units) ),
#             data=DTC,
#             control=mmes_control(convergence=list(maxIters=10),
#               diagnostics=list(verbose=FALSE)))
# summary(mRR2b)$varcomp

## ----partitioned-marker-pev, eval=FALSE, fig.width=6, fig.height=6------------
# library(sommer)
# data("DT_cpdata", package = "enhancer")
# DT <- DT_cpdata
# M <- GT_cpdata
# 
# ################
# # MARKER MODEL
# ################
# mix.marker <- mmes(
#   Yield ~ 1,
#   random = ~ Rowf + vsm(ism(M)),
#   rcov = ~ units,
#   data = DT,
#   control = mmes_control(
#     formulation = "direct",
#     convergence = list(maxIters = 30L),
#     diagnostics = list(verbose = TRUE)
#   )
# )
# mix.marker <- postPEV(mix.marker, mode = 2L)
# stopifnot(isTRUE(mix.marker$convergence))
# 
# km <- match("vsm(ism(M))", names(mix.marker$uList))
# stopifnot(!is.na(km))
# rr <- mix.marker$partitions[[km]][1, ]
# im <- seq.int(rr[1], rr[2])
# ord <- match(colnames(M), rownames(mix.marker$uList[[km]]))
# stopifnot(!anyNA(ord), !anyDuplicated(ord), length(im) == ncol(M))
# im <- im[ord]
# 
# me.marker <- drop(mix.marker$bu[im, , drop = FALSE])
# PEV.marker <- as.matrix(mix.marker$Ci[im, im, drop = FALSE])
# pev.marker <- diag(PEV.marker)
# se.marker <- sqrt(pev.marker)
# 
# ################
# # PARTITIONED GBLUP MODEL
# ################
# epsilon <- 1e-4
# MMT <- tcrossprod(M)
# K <- MMT + diag(epsilon, nrow(M))
# Kinv <- chol2inv(chol(K))
# dimnames(Kinv) <- dimnames(MMT)
# MTMMTinv <- t(M) %*% Kinv
# 
# MMTinv <- as(as(as(Kinv, "dMatrix"), "generalMatrix"), "CsparseMatrix")
# attr(MMTinv, "inverse") <- TRUE
# 
# mix.part <- mmes(
#   Yield ~ 1,
#   random = ~ Rowf + vsm(ism(id), Gu = MMTinv),
#   rcov = ~ units,
#   data = DT,
#   control = mmes_control(
#     convergence = list(maxIters = 30L),
#     diagnostics = list(verbose = TRUE)
#   )
# )
# mix.part <- postPEV(mix.part, mode = 2L)
# stopifnot(isTRUE(mix.part$convergence))
# 
# kp <- grep("ism(id)", names(mix.part$uList), fixed = TRUE)
# stopifnot(length(kp) == 1L)
# rr <- mix.part$partitions[[kp]][1, ]
# iu <- seq.int(rr[1], rr[2])
# ord <- match(rownames(M), rownames(mix.part$uList[[kp]]))
# stopifnot(!anyNA(ord), !anyDuplicated(ord), length(iu) == nrow(M))
# iu <- iu[ord]
# 
# uhat <- mix.part$bu[iu, , drop = FALSE]
# PEV.u <- as.matrix(mix.part$Ci[iu, iu, drop = FALSE])
# sigma2.a <- as.numeric(mix.part$theta[[kp]])
# stopifnot(length(sigma2.a) == 1L, sigma2.a >= 0)
# 
# A <- MTMMTinv
# me.part <- drop(A %*% uhat)
# 
# # Includes uncertainty in marker directions not identified by training data.
# Q <- sigma2.a * (diag(ncol(M)) - A %*% M)
# PEV.marker.part <- Q + A %*% PEV.u %*% t(A)
# PEV.marker.part <- (PEV.marker.part + t(PEV.marker.part)) / 2
# pev.marker.part <- diag(PEV.marker.part)
# se.marker.part <- sqrt(pev.marker.part)
# 
# ################
# # NEW INDIVIDUALS
# ################
# # Replace M with new marker profiles for genuinely new individuals.
# # Keep the training marker order, coding, centering and scaling.
# Mnew <- M
# stopifnot(identical(colnames(Mnew), colnames(M)))
# 
# g.marker <- drop(Mnew %*% me.marker)
# g.part <- drop(Mnew %*% me.part)
# 
# # Use FULL marker error covariance before extracting individual variances.
# PEV.g.marker <- Mnew %*% PEV.marker %*% t(Mnew)
# PEV.g.part <- Mnew %*% PEV.marker.part %*% t(Mnew)
# 
# predictions <- data.frame(
#   id = rownames(Mnew),
#   genetic.marker = g.marker,
#   genetic.SE.marker = sqrt(diag(PEV.g.marker)),
#   genetic.part = g.part,
#   genetic.SE.part = sqrt(diag(PEV.g.part))
# )
# 
# ################
# # INTERCEPT + GENETIC VALUE
# ################
# ib.marker <- match("Intercept", rownames(mix.marker$bu))
# ib.part <- match("Intercept", rownames(mix.part$bu))
# stopifnot(!is.na(ib.marker), !is.na(ib.part))
# 
# Cba.marker <- as.matrix(mix.marker$Ci[ib.marker, im, drop = FALSE])
# Cba.part <- as.matrix(mix.part$Ci[ib.part, iu, drop = FALSE]) %*% t(A)
# cross.marker <- drop(Mnew %*% t(Cba.marker))
# cross.part <- drop(Mnew %*% t(Cba.part))
# one <- rep(1, nrow(Mnew))
# 
# PEV.mean.marker <- PEV.g.marker +
#   as.numeric(mix.marker$Ci[ib.marker, ib.marker]) +
#   outer(one, cross.marker) + outer(cross.marker, one)
# PEV.mean.part <- PEV.g.part +
#   as.numeric(mix.part$Ci[ib.part, ib.part]) +
#   outer(one, cross.part) + outer(cross.part, one)
# 
# predictions$mean.marker <- as.numeric(mix.marker$bu[ib.marker]) + g.marker
# predictions$mean.SE.marker <- sqrt(diag(PEV.mean.marker))
# predictions$mean.part <- as.numeric(mix.part$bu[ib.part]) + g.part
# predictions$mean.SE.part <- sqrt(diag(PEV.mean.part))
# 
# ################
# # SMALLER-MATRIX EQUIVALENT
# ################
# # Avoids forming a p-by-p marker PEV matrix when only predictions are needed.
# S <- Mnew %*% t(M)
# B <- S %*% Kinv
# PEV.g.part.small <- sigma2.a * (tcrossprod(Mnew) - B %*% t(S)) +
#   B %*% PEV.u %*% t(B)
# 
# stopifnot(
#   max(abs(PEV.g.part - PEV.g.part.small)) < 1e-7,
#   all(is.finite(se.marker)),
#   all(is.finite(se.marker.part)),
#   all(is.finite(as.matrix(predictions[, -1])))
# )
# 
# print(head(predictions))
# print(c(
#   max.marker.effect.difference = max(abs(me.marker - me.part)),
#   max.marker.SE.difference = max(abs(se.marker - se.marker.part))
# ))
# plot(me.marker, me.part, xlab = "Direct marker BLUP", ylab = "Recovered marker BLUP")
# abline(0, 1, col = "red")

## ----eval=FALSE---------------------------------------------------------------
# 
# data("DT_wheat", package="enhancer")
# rownames(GT_wheat) <- rownames(DT_wheat)
# DT <- DT_wheat[seq_len(min(200L, nrow(DT_wheat))), , drop=FALSE]
# GT <- apply(GT_wheat[rownames(DT), seq_len(min(100L, ncol(GT_wheat))), drop=FALSE],
#             2, as.numeric) - 1
# rownames(GT) <- rownames(DT)
# A <- A.mat(GT)
# Ai <- solve(A + diag(1e-5, nrow(A)))
# Ai[lower.tri(Ai)] <- t(Ai)[lower.tri(Ai)] # fill the lower triangular
# Ai <- as(as(as(Ai, "dMatrix"), "generalMatrix"), "CsparseMatrix")
# attr(Ai, "inverse") <- TRUE
# isSymmetric(Ai)
# # One complete observation per relationship level gives a balanced example.
# DTn <- data.frame(
#   id=rownames(A),
#   y=as.numeric(DT[,1])
# )
# 
# model_regular <- mmes(y~1,
#   random=~vsm(ism(id), Gu=Ai),
#   rcov=~units,
#   data=DTn,
#   control = mmes_control(convergence = list(maxIters = 1L),
#                          diagnostics = list(verbose = FALSE)))
# 
# # Henderson MME formulation with eigenbasis random coefficients.
# model_rotation_h <- mmes(y~1,
#   random=~vsm(ism(id), Gu=Ai, rotation=TRUE),
#   rcov=~units,
#   data=DTn,
#   control = mmes_control(formulation = "henderson",
#   convergence = list(maxIters = 1L),
#   diagnostics = list(verbose = FALSE)))
# 
# # Lee--van der Werf direct observation-covariance formulation.
# model_rotation_d <- mmes(y~1,
#   random=~vsm(ism(id), Gu=Ai, rotation=TRUE),
#   rcov=~units,
#   data=DTn,
#   control = mmes_control(formulation = "direct",
#   convergence = list(maxIters = 1L),
#   diagnostics = list(verbose = FALSE)))
# 
# model_regular$covParNative
# model_rotation_h$covParNative
# model_rotation_d$covParNative
# 
# plot(model_rotation_h$bu[,1], model_regular$bu[,1])
# plot(model_rotation_d$bu[,1], model_regular$bu[,1])
# 

## ----eval=FALSE---------------------------------------------------------------
# 
# data("DT_wheat", package="enhancer")
# rownames(GT_wheat) <- rownames(DT_wheat)
# DT <- DT_wheat[seq_len(min(200L, nrow(DT_wheat))), , drop=FALSE]
# GT <- apply(GT_wheat[rownames(DT), seq_len(min(100L, ncol(GT_wheat))), drop=FALSE],
#             2, as.numeric) - 1
# rownames(GT) <- rownames(DT)
# A <- A.mat(GT)
# Ai <- solve(A + diag(1e-5, nrow(A)))
# Ai[lower.tri(Ai)] <- t(Ai)[lower.tri(Ai)] # fill the lower triangular
# Ai <- as(as(as(Ai, "dMatrix"), "generalMatrix"), "CsparseMatrix")
# attr(Ai, "inverse") <- TRUE
# isSymmetric(Ai)
# # One complete observation per relationship level gives a balanced example.
# data(DT_wheat)
# DT <- DT_wheat[rownames(A), , drop=FALSE]
# GT <- apply(GT_wheat[rownames(A), seq_len(min(100L, ncol(GT_wheat))), drop=FALSE],
#             2, as.numeric) - 1
# rownames(GT) <- rownames(DT)
# DT <- data.frame(pheno=as.vector(DT),
#                  env=as.factor(paste0("e", sort(rep(1:4,nrow(DT))))),
#                  id=rep(rownames(DT),4))
# 
# # Henderson MME formulation with eigenbasis random coefficients.
# model_rotation_h <- mmes(pheno~1,
#   random=~vsm(usm(env),ism(id), Gu=Ai, rotation=TRUE),
#   rcov=~vsm(dsm(env),ism(units)),
#   data=DT,
#   control = mmes_control(formulation = "henderson",
#   convergence = list(maxIters = 1L),
#   diagnostics = list(verbose = FALSE)))
# 
# # genetic correlation
# cov2cor(model_rotation_h$theta[[1]])
# 

## ----eval=FALSE---------------------------------------------------------------
# 
# data(DT_expdesigns, package="enhancer")
# DT <- DT_expdesigns$car1
# DT <- aggregate(yield~set+male+female+rep, data=DT, FUN = mean)
# DT$setf <- as.factor(DT$set)
# DT$repf <- as.factor(DT$rep)
# DT$malef <- as.factor(DT$male)
# DT$femalef <- as.factor(DT$female)
# # lattice::levelplot(yield~male * malef:femalef|set, data=DT, main="NC design I")
# ##############################
# ## Expected Mean Square method
# ##############################
# mix1 <- lm(yield~ setf + setf:repf + femalef:malef:setf + malef:setf, data=DT)
# MS <- anova(mix1); MS
# ms1 <- MS["setf:malef","Mean Sq"]
# ms2 <- MS["setf:femalef:malef","Mean Sq"]
# mse <- MS["Residuals","Mean Sq"]
# nrep=2
# nfem=2
# Vfm <- (ms2-mse)/nrep
# Vm <- (ms1-ms2)/(nrep*nfem)
# 
# ## Calculate Va and Vd
# Va=4*Vm # assuming no inbreeding (4/(1+F))
# Vd=4*(Vfm-Vm) # assuming no inbreeding(4/(1+F)^2)
# Vg=c(Va,Vd); names(Vg) <- c("Va","Vd"); Vg
# ##############################
# ## REML method
# ##############################
# mix2 <- mmes(yield~ setf + setf:repf,
#   random=~femalef:malef:setf + malef:setf,
#   data=DT,
#   control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
# vc <- summary(mix2)$varcomp; vc
# Vfm <- vc[1,"estimate"]
# Vm <- vc[2,"estimate"]
# 
# ## Calculate Va and Vd
# Va=4*Vm # assuming no inbreeding (4/(1+F))
# Vd=4*(Vfm-Vm) # assuming no inbreeding(4/(1+F)^2)
# Vg=c(Va,Vd); names(Vg) <- c("Va","Vd"); Vg
# 

## ----eval=FALSE---------------------------------------------------------------
# DT <- DT_expdesigns$car2
# DT <- aggregate(yield~set+male+female+rep, data=DT, FUN = mean)
# DT$setf <- as.factor(DT$set)
# DT$repf <- as.factor(DT$rep)
# DT$malef <- as.factor(DT$male)
# DT$femalef <- as.factor(DT$female)
# #levelplot(yield~male*female|set, data=DT, main="NC desing II")
# head(DT)
# 
# N=with(DT,table(female, male, set))
# nmale=length(which(N[1,,1] > 0))
# nfemale=length(which(N[,1,1] > 0))
# nrep=table(N[,,1])
# nrep=as.numeric(names(nrep[which(names(nrep) !=0)]))
# 
# ##############################
# ## Expected Mean Square method
# ##############################
# 
# mix1 <- lm(yield~ setf + setf:repf +
#              femalef:malef:setf + malef:setf + femalef:setf, data=DT)
# MS <- anova(mix1); MS
# ms1 <- MS["setf:malef","Mean Sq"]
# ms2 <- MS["setf:femalef","Mean Sq"]
# ms3 <- MS["setf:femalef:malef","Mean Sq"]
# mse <- MS["Residuals","Mean Sq"]
# nrep=length(unique(DT$rep))
# nfem=length(unique(DT$female))
# nmal=length(unique(DT$male))
# Vfm <- (ms3-mse)/nrep;
# Vf <- (ms2-ms3)/(nrep*nmale);
# Vm <- (ms1-ms3)/(nrep*nfemale);
# 
# Va=4*Vm; # assuming no inbreeding (4/(1+F))
# Va=4*Vf; # assuming no inbreeding (4/(1+F))
# Vd=4*(Vfm); # assuming no inbreeding(4/(1+F)^2)
# Vg=c(Va,Vd); names(Vg) <- c("Va","Vd"); Vg
# 
# ##############################
# ## REML method
# ##############################
# 
# mix2 <- mmes(yield~ setf + setf:repf,
#   random=~femalef:malef:setf + malef:setf + femalef:setf,
#   data=DT,
#   control = mmes_control(convergence = list(maxIters = 1L), diagnostics = list(verbose = FALSE)))
# vc <- summary(mix2)$varcomp; vc
# Vfm <- vc[1,"estimate"]
# Vm <- vc[2,"estimate"]
# Vf <- vc[3,"estimate"]
# 
# Va=4*Vm; # assuming no inbreeding (4/(1+F))
# Va=4*Vf; # assuming no inbreeding (4/(1+F))
# Vd=4*(Vfm); # assuming no inbreeding(4/(1+F)^2)
# Vg=c(Va,Vd); names(Vg) <- c("Va","Vd"); Vg
# 

## ----eval=FALSE---------------------------------------------------------------
# data(DT_cpdata, package="enhancer")
# DT <- DT_cpdata
# GT <- GT_cpdata[,1:200]
# MP <- MP_cpdata
# #### create the variance-covariance matrix
# A <- A.mat(GT) # additive relationship matrix
# n <- nrow(DT) # to be used for degrees of freedom
# k <- 1 # to be used for degrees of freedom (number of levels in fixed effects)

## ----eval=FALSE---------------------------------------------------------------
# ###########################
# #### Regular GWAS/EMMAX approach
# ###########################
# # mix2 <- GWAS(color~1,
# #              random=~vsm(ism(id), Gu=A) + Rowf + Colf,
# #              rcov=~units, M=GT, gTerm = "u:id",
# #              verbose = FALSE,
# #              data=DT)

## ----eval=FALSE---------------------------------------------------------------
# # ###########################
# # #### GWAS by RRBLUP approach
# # ###########################
# # Z <- GT[as.character(DT$id),]
# # mixRRBLUP <- mmer(Yield~1,
# #               random=~vsr(list(Z)) + Rowf + Colf,
# #               rcov=~units, nIters=10,
# #               verbose = FALSE,
# #               data=DT)
# #
# # a <- mixRRBLUP$U$`u:Z`$Yield
# # se.a <- sqrt( diag(kronecker(diag(ncol(Z)),mixRRBLUP$sigma$`u:Z`) - mixRRBLUP$PevU$`u:Z`$Yield ) ) # SE of marker effects
# # t.stat <- a/se.a # t-statistic
# # pvalRRBLUP <- dt(t.stat,df=n-k-1) # -log10(pval)

## ----eval=FALSE---------------------------------------------------------------
# # ###########################
# # #### GWAS by GBLUP approach
# # ###########################
# # M<- GT
# # MMT <-tcrossprod(M) ## MM' = additive relationship matrix
# # MMTinv<-solve(MMT + diag(1e-4, ncol(MMT), ncol(MMT))) ## inverse of MM'
# # MTMMTinv<-t(M)%*%MMTinv # M' %*% (M'M)-
# # MMTinv <- as(as(as( MMTinv,  "dMatrix"), "generalMatrix"), "CsparseMatrix")
# # attr(MMTinv, 'inverse')=TRUE
# #
# # mixGBLUP <- mmes(Yield~1,
# #              random=~vsm(ism(id), Gu=MMTinv) + Rowf + Colf,
# #              rcov=~units, data=DT,
# #              control=mmes_control(convergence=list(maxIters=25),
# #                diagnostics=list(verbose=TRUE), output=list(inverse=2)))
# # a.from.g <-MTMMTinv%*%matrix(mixGBLUP$uList$`vsm(ism(id), Gu = MMTinv`,ncol=1)
# # start=mixGBLUP$partitions[[1]][1]
# # end=mixGBLUP$partitions[[1]][2]
# # var.g <- kronecker(MMT,mixGBLUP$theta[[1]]) - mixGBLUP$Ci[start:end,start:end]
# # var.a.from.g <- t(M)%*%MMTinv%*% (var.g) %*% t(MMTinv)%*%M
# # se.a.from.g <- sqrt(diag(var.a.from.g))
# # t.stat.from.g <- a.from.g/se.a.from.g # t-statistic
# # pvalGBLUP <- dt(t.stat.from.g,df=n-k-1) # -log10(pval)

## ----eval=FALSE---------------------------------------------------------------
# ###########################
# #### Compare results
# ###########################
# # plot(mix2$scores[,1], main="GWAS")
# # plot(-log(pvalRRBLUP), main="GWAS by RRBLUP/SNP-BLUP")
# # plot(-log(pvalGBLUP), main="GWAS by GBLUP")
# 

