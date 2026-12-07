1###########################################
# FUNCTIONS TO MAXIMIZE SUM OF COVARIANCES 
# IN MCCA UNDER BLOCK CONSTRAINTS
###########################################



####################################
# Wrapper function for optimization
####################################



## Inputs
# v: initial solution for canonical tensor
# a:	 entire data tensor for quadratic term
# b:	 reduced data tensor (weighted average over individuals) for linear term

optim.block.cov <- function(v, a, b, ortho, maxit = 1000, tol = 1e-6)
{
if (length(v) == 1L) { return(optim1D.cov(a, b, ortho)) }
if (length(v) == 2L) { return(optim2D.cov(v, a, b, ortho, maxit, tol)) }
# if (length(v) == 3L) { return(optim3D.cov(v, a, b, ortho, maxit, tol)) }
return(optim.gen.cov(v, a, b, ortho, maxit, tol))
}




#####################################
# Maximize { v'AA'v + 2 v'b } 
# subject to v'v = 1 and C'v = 0
#####################################

## Inputs
# a: matrix of dimensions p-by-n
# b: vector of length p
# cc: matrix with p rows

optim1D.cov <- function(a, b, cc)
{
eps <- 1e-14
n <- NCOL(a)
p <- length(b)
dim(b) <- NULL

## Trivial case: v scalar
if (p == 1L) {
	test <- (is.null(cc) || all(abs(unlist(cc)) <= eps))
	v <- if (test && b >= 0) { 1
	} else if (test && b < 0) { -1
	} else { 0 }
	return(list(v))
}

## Handle orthogonality constraints by changing variables
if (!is.null(cc)) {
	if (is.list(cc)) 
		cc <- matrix(unlist(cc), p, length(cc))	
	qrc <- qr(cc)
	if (qrc$rank == p) return(list(numeric(p)))
	qq <- qr.Q(qrc, complete = TRUE)[, -(1:qrc$rank), drop = FALSE]
	if (is.matrix(a)) a <- crossprod(qq, a)
	b <- as.vector(crossprod(qq, b))
}

## Trivial case: A = 0
if (all(abs(a) <= eps)) {
	nrm <- sqrt(sum(b^2))
	v <- if (nrm > eps && is.null(cc)) { 
		b / nrm 
	} else if (nrm > eps && (!is.null(cc))) {
		as.vector(qq %*% b) / nrm	
	} else if (nrm <= eps && is.null(cc)) {
		rep(1/sqrt(p), p)
	} else if (nrm <= eps && (!is.null(cc))) {
		qq[,1]
	}
	return(list(v))
}

## SVD of A
svda <- svd(a, nv = 0)
# pos <- (svda$d >= 1e-8 * svda$d[1])
# P <- svda$u[, pos, drop = FALSE]
# delta <- (svda$d[pos])^2 
P <- svda$u
delta <- (svda$d)^2 

## Change variables
b <- as.vector(crossprod(P, b))

## Trivial case: no linear term in objective
if (all(abs(b) <= eps)) {
	v <- if (is.null(cc)) {
		P[,1] } else { as.vector(qq %*% P[,1]) }
	return(list(v))
} 

## Find Lagrange multiplier 
g <- function(lambda) sum( (b/(lambda-delta))^2 ) - 1
e1 <- which(delta == delta[1])
lb <- delta[1] + max(sqrt(sum(b[e1]^2)), eps)
if (g(lb) >= 0) { # easy case
	## Find root of rational function
	ub <- delta[1] + sqrt(sum(b^2))
	lambda <- if (lb < ub) uniroot(g, c(lb,ub), tol = 1e-8)$root else ub
	## Recover primal solution 
	v <- P %*% (b / (lambda - delta)) 
} else { # hard/boundary case
	lambda <- delta[1]
	v <- b / (lambda - delta)
	v[e1] <- 0
	v[1] <- sqrt( 1 - sum(v^2) ) 
	v <- P %*% v
}

if (!is.null(cc)) v <- qq %*% v
dim(v) <- NULL
list(v)
}




	

##########################################################
# Maximize sum_{t=1:n} (v1' A(t) v2)^2 + 2 v1' B v2  
# subject to || v1 ||^2 = || v2 ||^2 = 1 
# and v1' C(l) v2 = 0 for l = 1,2,... 
# with A(t), B, C(l) matrices and v1, v2 vectors
##########################################################

## Inputs: 
# v:	list of 2 vectors (initial solution)
# a:	3D array (quadratic component of objective)
# b:	matrix (linear component)
# cc:	list of matrices or NULL (orthogonality constraints)


# Note: optim2D.cov is about twice as fast as optim.gen.cov

optim2D.cov <- function(v, a, b, cc, maxit = 1000, tol = 1e-6)
{
## Data dimensions
p <- sapply(v, length)
dima <- dim(a)
if (length(dima) == 3) a <- aperm(a, c(1,3,2))
n <- if (length(dima) == 3) dima[3] else 1
azero <- all(a == 0) 


## Reshape orthogonality constraints if any
if (!is.null(cc)) {
	northo <- length(cc)
	cc <- array(unlist(cc), c(p, northo))
}

## Trivial case: A(t) = 0 for all t and C(l) = 0 for all l
if (azero && is.null(cc)) {
	if (all(b == 0)) 
		return(lapply(p, numeric))
	svdb <- NULL
	if (min(p) > 2) 
		svdb <- tryCatch(svds(b, 1), error = function(e) NULL) 
	if (is.null(svdb) || any(is.nan(c(svdb$u, svdb$v))))
		svdb <- svd(b, 1, 1)
	return(list(as.numeric(svdb$u), as.numeric(svdb$v)))
}

## Trivial case: A(t) = 0 for all t and B = 0
if (azero && !is.null(cc) && all(b == 0) && northo < max(p)) {
	if (northo < p[1]) {
		qrc <- qr(cc[,1,])
		return(list(qr.Q(qrc, complete = TRUE)[, qrc$rank + 1],
			rep(c(1,0), c(1,p[2]-1))))
	} else {
		qrc <- qr(cc[1,,])
		return(list(rep(c(1,0), c(1,p[1]-1),
			qr.Q(qrc, complete = TRUE)[, qrc$rank + 1])))
	}
}

## MAIN LOOP
objective <- numeric(maxit)
aa <- 0
if (!is.null(cc)) cc <- aperm(cc, c(1,3,2)) # new dims p1 x northo x p2
ccmat <- NULL

for (it in 1:maxit) {


	## Update canonical vector in dimension 1 
	if (p[2] == 1L) {
		if (!azero) aa <- matrix(a * v[[2]], p[1], n)
		bb <- as.vector(b * v[[2]])
	} else {
		if (!azero) {
			dim(a) <- c(p[1] * n, p[2])
			aa <- a %*% v[[2]]
			dim(aa) <- c(p[1], n)
			dim(a) <- dima }
		bb <- b %*% v[[2]]
	}
	if (!is.null(cc)) {
		dim(cc) <- c(p[1] * northo, p[2])
		ccmat <- cc %*% v[[2]]
		dim(ccmat) <- c(p[1], northo)
	}
	v[1] <- optim1D.cov(aa, bb, ccmat)
		
	## Update canonical vector in dimension 2
	if (p[1] == 1L) {
		if (!azero) aa <- matrix(a * v[[1]], p[2], n)
		bb <- as.vector(b) * v[[1]]
	} else {
		if (!azero) {
			dim(a) <- c(p[1], n * p[2])
			aa <- crossprod(v[[1]], a)
			dim(aa) <- c(n, p[2])
			aa <- t(aa)
			dim(a) <- dima 
		}
		bb <- crossprod(b, v[[1]])
	}
	if (!is.null(cc)) {
		dim(cc) <- c(p[1], northo * p[2])
		ccmat <- crossprod(v[[1]], cc)
		dim(ccmat) <- c(northo, p[2])
		ccmat <- t(ccmat)
	}
	v[2] <- optim1D.cov(aa, bb, ccmat)
	
	## Calculate objective
	objective[it] <- if (azero) {
		(2/n) * crossprod(bb, v[[2]])
	} else { mean(crossprod(aa, v[[2]])^2) + 
		(2/n) * crossprod(bb, v[[2]]) }
	
	## Check convergence 
	if (it > 1 && abs(objective[it] - objective[it-1]) <= 
	    	max(1e-15, tol * objective[it-1])) break
}

return(v)
}


	

######################################################
# max_v (1/n) sum_{t=1:n} < v,a(t) >^2 + 2 < v,b > 
# subject to < v,v > = 1  and < c(l),v > = 0, l=1,2,...
# with a(t), b, c(l), and v tensors of same dimensions
# (v of rank 1)
######################################################


## Inputs: 
# v:	list of d vectors
# a:	(d+1)-dimensional array  
# b:	d-dimensional array 
# cc:	list of d-dimensional arrays

optim.gen.cov <- function(v, a, b, cc, maxit = 1000, tol = 1e-6)
{
	
## Data dimensions
azero <- all(a == 0)
aa <- 0
d <- length(v)

## Trivial case
if (azero && is.null(cc))
	return(tnsr.rk1(x = b, scale = TRUE, maxit = maxit, tol = tol))

## MAIN LOOP
objective <- -Inf
ccmat <- NULL

for (it in 1:maxit) {

	objective.old <- objective
	
	## Update canonical vector in dimension k = 1,...,d
	for (k in 1:d) { 
		if (!azero) 
			aa <- tnsr.vec.prod(a, v[-k], (1:d)[-k])
		bb <- tnsr.vec.prod(b, v[-k], (1:d)[-k])
		if (!is.null(cc)) 
			ccmat <- sapply(cc, tnsr.vec.prod, 
				v = v[-k], modes = (1:d)[-k])
		v[k] <- optim1D.cov(aa, bb, ccmat)
	}

	## Calculate objective
	objective <- if (azero) {
		2 * crossprod(bb, v[[d]])
	} else { sum(crossprod(aa, v[[d]])^2) + 
		2 * crossprod(bb, v[[d]]) }
	
	## Check convergence 
	if (it > 1) {
		delta <- objective - objective.old 
		convergence_threshold <- tol * objective.old
		if (delta <= convergence_threshold) break
	}
}

v
}




####################################################





######################################################
# Maximize (1/n) sum_{t=1:n} < v,A(t) >^2 + 2 < v,B > 
# subject to < v,v > = 1 and < C(l),v > = 0 for l=1,2,...
# with A(t), B, C(l), v 3rd order tensor arrays, 
# v rank-1
######################################################


## Inputs: 
# v:	list of 3 vectors (initial solution)
# a:	4D array (quadratic component of objective)
# b:	3D array (linear component of objective)
# cc: 	list of 3D arrays (orthogonality constraints)

# This function is slower than optim.gen.cov so drop it
# optim3D.cov <- function(v, a, b, cc, maxit = 1000, tol = 1e-6)
# {
	
# ## Trivial case
# if (all(a == 0) && is.null(cc)) 
	# return(tnsr3d.rk1(x = b, scale = TRUE, init = v, 
		# maxit = maxit, tol = tol))

# ## Data dimensions
# p <- dim(b)
# anzero <- !all(a == 0)
# if (!anzero) {	
	# a <- 0
# } else {
	# n <- dim(a)[4]
# }

# ## Reshape orthogonality constraints
# if (!is.null(cc)) {
	# if (is.list(cc)) 
		# cc <- array(unlist(cc), c(p, length(cc)))
	# northo <- dim(cc)[4]
	# if (all(abs(cc) <= 1e-14)) cc <- NULL
# }
 
# ## MAIN LOOP
# objective <- numeric(maxit)
# ccmat <- NULL
# for (it in 1:maxit) {
	
	# ## Update canonical vector in dimension k = 1,2,3
	# for (k in 1:3) {
		# i1 <- if (k == 1L) 2L else 1L
		# i2 <- if (k == 3L) 2L else 3L		 
		# aa <- if (anzero) aperm(a, c(i1, k, 4, i2)) else 0
		# bb <- aperm(b, c(i1, k, i2))
		
		# if (p[i1] == 1 && p[i2] == 1) {
			# if (anzero) 
				# aa <- (v[[i1]] * v[[i2]]) * drop(aa)
			# bb <- (v[[i1]] * v[[i2]]) * drop(bb)
		# } else if (p[i1] == 1) {
			# if (anzero) {
				# dim(aa) <- c(p[k] * n, p[i2])
				# aa <- aa %*% (v[[i1]] * v[[i2]])
			# }
			# bb <- if (p[k] == 1) {
				# v[[i1]] * sum(bb * v[[i2]])
			# } else {
				# drop(bb) %*% (v[[i1]] * v[[i2]])
			# }
		# } else if (p[i2] == 1) {
			# if (anzero) {
				# dim(aa) <- c(p[i1], p[k] * n)
				# aa <- crossprod(v[[i1]] * v[[i2]], aa)
			# }
			# bb <- if (p[k] == 1) {
				# v[[i2]] * sum(bb * v[[i1]])
			# } else {
				# crossprod(v[[i1]] * v[[i2]], drop(bb)) 
			# }
		# } else {
			# if (anzero) {	
				# dim(aa) <- c(p[i1], p[k] * n * p[i2])
				# aa <- crossprod(v[[i1]], aa)
				# dim(aa) <- c(p[k] * n, p[i2])
				# aa <- aa %*% v[[i2]]
			# }
			# dim(bb) <- c(p[i1], p[k] * p[i2])
			# bb <- crossprod(v[[i1]], bb) 
			# dim(bb) <- c(p[k], p[i2])
			# bb <- bb %*% v[[i2]]
		# }
		# if (anzero) dim(aa) <- c(p[k], n)	
		# if (!is.null(cc)) {
			# ccmat <- aperm(cc, c(i1, k, 4, i2))
			# dim(ccmat) <- c(p[i1], p[k] * northo * p[i2])
			# ccmat <- crossprod(v[[i1]], ccmat)
			# dim(ccmat) <- c(p[k] * northo, p[i2])
			# ccmat <- ccmat %*% v[[i2]]
			# dim(ccmat) <- c(p[k], northo)
		# }
		# v[k] <- optim1D.cov(aa, bb, ccmat)
	# }
	
	# ## Calculate objective
	# objective[it] <- if (p[[3]] == 1) {
		# v[[3]]^2 * mean(aa^2) + 2  * v[[3]] * bb
	# } else if (anzero) { 
		# mean(crossprod(v[[3]], aa)^2) + 2 * sum(bb * v[[3]]) 
	# } else { 
		# 2 * sum(bb * v[[3]]) 
	# }
	
	# ## Check convergence 
	# if (it > 1 && abs(objective[it] - objective[it-1]) <= 
	    	# max(1e-15, tol * objective[it-1])) break
# }

# return(v)
# }
