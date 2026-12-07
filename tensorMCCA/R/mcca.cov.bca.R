## INTERNAL FUNCTIONS

####################################################
# Maximize sum of covariances 
# under scaling constraints on canonical weights
# and orthogonality constraints on canonical scores 
# All constraints are at the block level
####################################################

	
mcca.cov.bca.block <- function(x, v, w, ortho, sweep, 
	maxit, tol, verbose)
{
	
## Determine data dimensions
dimx <- lapply(x, dim)
d <- sapply(dimx, length) - 1L
m <- length(x)
n <- tail(dimx[[1]], 1)
p <- mapply(head, dimx, d, SIMPLIFY = FALSE)

## Set up objective values
objective <- numeric(maxit + 1L)
objective[1] <- objective.internal(x, v, w)
if (verbose) 
	cat("\nIteration", 0, "Objective", objective[1])
# The two lines below assume that the starting point is feasible
# vbest <- v
# objective.best <- objective[1]

score <- matrix(0, n, m) # canonical scores <X_it, v_i>
s <- diag(w) # scaling term 
s[s == 0] <- 1
if (sweep == "cyclical") idxi <- 1:m
if (!is.null(ortho) && !is.matrix(ortho)) 
	dim(ortho) <- c(m, 1)


# obj <- objective[1] # DEBUG
	
## Block coordinate ascent 
for (it in 1:maxit) {
	if (sweep == "random") idxi <- sample(m)
	for (ii in 1:m) { 	
		i <- idxi[ii]	
		## Calculate the scores <X_jt, v_j> 
		## After the first algorithm iteration (it = 1), in each 
		## iteration of the i loop, only the inner products associated 
		## with the previous value of i need being updated
		idxj <- if (it == 1 && ii == 1) { idxi[-1]  
			} else if (ii == 1) { lastidx } else idxi[ii-1]
		for (j in idxj) 
			score[, j] <- tnsr.vec.prod(x[[j]], v[[j]], 1:d[j]) 
		
		## Set up quadratic program 
		a <- if (w[i,i] == 0) 0 else x[[i]] # quadratic component
		b <- if (m == 1) { # linear component
			array(0, p[[i]])
		} else {
			tnsr.vec.prod(x = x[[i]], modes = d[i] + 1L,
				v = score[, -i, drop=FALSE] %*% (w[-i, i] / s[i]))
		} 
		
		## Update canonical vectors
		v[[i]] <- optim.block.cov(v[[i]], a, b, ortho[i,], maxit, tol)
	}								
	lastidx <- idxi[m]
	
	## Calculate objective value 
	objective[it + 1L] <- objective.internal(x, v, w)
	if (verbose) 
		cat("\nIteration", it, "Objective", objective[it + 1L])
	
	## Check convergence 
	if (it > 1) {
		delta <- abs(objective[it + 1] - objective[it])
		convergence_threshold <- tol * abs(objective[it])
		if (delta <= convergence_threshold) break
	}
}

list(v = v, objective = objective[it+1], iters = it, 
	trace = objective[1:(it+1)])
}







#####################################################
# Maximize sum of covariances under global scaling
# and orthogonality constraints on canonical weights
#####################################################

		
# Note to self: for a given v(i,k) to optimize, 
# cannot rescale the other v(i,kk) to all have norm 1 
# because this will likely break orthogonality constraints :-(
 
	
mcca.cov.bca.global <- function(x, v, w, ortho, sweep, 
	maxit, tol, verbose)
{
	
## Data dimensions
dimx <- lapply(x, dimfun)
d <- sapply(dimx, length) - 1L
m <- length(x) # number of datasets
n <- tail(dimx[[1]], 1) # number of cases/subjects
p <- mapply(head, dimx, d, SIMPLIFY = FALSE)

## Set up objective values
objective <- numeric(maxit+1)
objective[1] <- objective.internal(x, v, w)
if (verbose) 
	cat("\nIteration", 0, "Objective", objective[1])
# Starting value typically not feasible so don't show its objective value


## Identify type of orthogonality constraints
ortho.type <- if (is.numeric(ortho[[1]])) { "score" 
	} else if (is.list(ortho[[1]])) { "weight"
	} else { "none" }

## Define the blocks of optimization variables 
ngroups <- prod(d)
## Dataset/mode combinations to include in each group
# group <- matrix(0, m, ngroups) 
if (sweep == "cyclical") {
	modes <- mapply(seq.int, 1, d, SIMPLIFY = FALSE)
	group <- expand.grid(modes, KEEP.OUT.ATTRS = FALSE)
	group <- matrix(unlist(group), m, ngroups, byrow = TRUE)
}

## Vector norms
nrm2v <- vector("list", m) 
nrmt.mk <- numeric(m) # products of norms of canonical vectors
# except for the one being optimized

## Test if the objective weights are separable
separable.w <- (qr(w)$rank == 1)

## Ensure that orthogonality constraints are in matrix format
if (!is.null(ortho)) {
	if (!is.matrix(ortho)) dim(ortho) <- c(m,1)
	northo <- ncol(ortho)
	cpfun <- function(x, y) sum(x * y)
}

for (it in 1:maxit) {
	## Determine blocks of variables to update in each dataset
	## in case of a random sweeping pattern
	if (sweep == "random") {
		group <- replicate(ngroups, sapply(d, sample.int, size = 1))
	}	

	## Calculate squared norms of canonical vectors
	for (i in 1:m) 
		nrm2v[[i]] <- sapply(v[[i]], function(x) sum(x^2))

	for (g in 1:ngroups) {		

		## Create block matrix of tensor-vector products
		## between X_it and vectors v_il in all modes 
		## l = 1, ..., d(i) except mode k(i,g) 
		## Each block corresponds to one dataset and the 
		## blocks are stacked vertically
		pg <- mapply("[", p, group[, g])
		start <- cumsum(c(0, pg[-m])) + 1
		end <- cumsum(pg)
		xv <- matrix(0, sum(pg), n)
		if (!is.null(ortho)) 
			vortho <- matrix(0, sum(pg), northo)	
		for (i in 1:m) {
			k <- group[i,g] # selected mode for optimization
			tvprod <- tnsr.vec.prod(x[[i]], v[[i]][-k], 
				(1:d[i])[-k]) # tensor-vector products	
			nrmt.mk[i] <- sqrt(prod(nrm2v[[i]][-k]))
			scale.i <- ifelse(separable.w, w[i], 1) / nrmt.mk[i]
			tvprod <- scale.i * tvprod
			rows <- start[i]:end[i]	
			xv[rows,] <- tvprod

			## Set up orthogonality constraints
			if (ortho.type == "weight") {
				for (l in 1:northo) {
					if (d[i] == 1L) {
						vortho[rows, l] <- ortho[[i,l]][[k]]	
					} else {
					iprod <- prod(mapply(cpfun, v[[i]][-k], 
						ortho[[i,l]][-k]))
					vortho[rows, l] <- ortho[[i,l]][[k]] * 
						(iprod / nrmt.mk[i])
					}
				}
			} else if (ortho.type == "score") {
				for (l in 1:northo) {
					tvprod <- tnsr.vec.prod(ortho[[i,l]], 
						v[[i]][-k], (1:d[i])[-k])
					vortho[rows, l] <- tvprod / nrmt.mk[i]
				}				
			}	
		}

		## Find basis of solution space 
		if (!is.null(ortho)) { 
			qr.ortho <- qr(vortho)
			ortho.rank <- qr.ortho$rank
			if (ortho.rank == nrow(vortho)) next # degenerate case			
			qq <- qr.Q(qr.ortho, 
				complete = TRUE)[,-(1:ortho.rank), drop = FALSE]
		}

		## Update canonical vectors and objective value
		if (separable.w) { 
			# Case: objective weight matrix separable (SVD)
			if (!is.null(ortho)) # orthogonality constraints
				xv <- crossprod(qq, xv) 
			vg <- NULL
			if (all(dim(xv) > 2)) {
				svdxv <- svds(xv, k = 1, nu = 1, nv = 0)
				if (all(!is.nan(svdxv$u))) vg <- svdxv$u		
			} 
			if (is.null(vg)) { 
				svdxv <- svd(xv, nu = 1, nv = 0) 
				vg <- svdxv$u
			}
		} else {
			# Case: objective weight matrix nonseparable (EVD)
			xv <- tcrossprod(xv)
			for (i in 1:m) {
				rows <- start[i]:end[i] 
				for (j in 1:m) {
					cols <- start[j]:end[j]
					xv[rows, cols] <- w[i,j] * xv[rows, cols]
				}
			}
			
			# Project on orthogonality constraints
			if (!is.null(ortho))
				xv <- crossprod(qq, xv %*% qq)
			
			# EVD	
			vg <- NULL
			if (all(dim(xv) > 2)) {
				eigxv <- eigs_sym(xv, k = 1, which = "LA")
				if (all(!is.nan(eigxv$vectors)))
					vg <- eigxv$vectors
			} 
			if (is.null(vg)) { 
				eigxv <- eigen(xv, TRUE) 
				vg <- eigxv$vectors[,1]
			}
		}
				
		## Update canonical weight vectors
		if (!is.null(ortho)) vg <- qq %*% vg
		for (i in 1:m) {
			k <- group[i,g]
			idx <- start[i]:end[i]
			v[[i]][[k]] <- vg[idx] * (sqrt(m) / nrmt.mk[i])
			nrm2v[[i]][k] <- sum((v[[i]][[k]])^2)
		}
		
		## Check scaling and orthogonality constraints
		## Lines below can be commented out when not debugging
		# nrm.avg <- tnsr.rk1.nrm(v, "global")
		# if (abs(nrm.avg - 1) > 1e-14) 
			# stop("Current solution does not satisfy scaling constraints.")
		# if (!is.null(ortho)) {
			# for (l in 1:northo) {
				# if (ortho.type == "weight")	{
					# cp <- sum(tnsr.rk1.cp(v, ortho[,l]))
				# } else {
					# iprod <- mapply(tnsr.vec.prod, x = ortho[,l], v = v)
					# cp <- sum(iprod)
				# }
				# if (abs(cp) > 1e-14)
					# stop("Current solution does not satisfy",
						# "orthogonality constraints.")
			# }
		# }
	} # end loop over groups
								
	## Balance canonical weight vectors  
	v <- scale.v(v, type = "norm", scope = "global", 
		check.args = FALSE)
	objective[it+1] <- objective.internal(x, v, w)
	if (verbose) 
		cat("\nIteration", it, "Objective", objective[it+1])
	
	## Check convergence 
	if (it > 1) {
		delta <- abs(objective[it + 1] - objective[it])
		convergence_threshold <- tol * abs(objective[it])
		if (delta <= convergence_threshold) break
	}
}

#@@@@ ADD AN ORTHOGONALITY CHECK BEFORE RETURNING v

list(v = v, objective = objective[it+1], 
	iters = it, trace = objective[1:(it+1)])

}




