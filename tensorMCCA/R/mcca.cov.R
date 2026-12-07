mcca.cov <- function(x, r = 1L, w = NULL, scope = c("block", "global"), 
	ortho = c("score", "weight"), optim = c("bca", "grad.scale", 
	"grad.rotate"), init = c("cca", "svd", "random"), maxit = 1000, 
	tol = 1e-6, sweep = c("cyclical", "random"), control = list(), 
	verbose = FALSE)
{

## Match arguments
scope <- match.arg(scope)
ortho <- match.arg(ortho)
optim <- match.arg(optim)
sweep <- match.arg(sweep)
if (is.character(init)) 
	init <- match.arg(init)

## Check arguments
r <- as.integer(r)
check.arguments(x = x, r = r, w = w, scope = scope, ortho = ortho,
	optim = optim, init = init, v = if (is.list(init)) init else NULL,
	objective = "cov")

## Matricize any vector dataset
for (i in seq_along(x)) { 
	if (is.vector(x[[i]])) 
		dim(x[[i]]) <- c(1, length(x[[i]]))
}

## Data dimensions
m <- length(x)
dimx <- lapply(x, dim)
d <- sapply(dimx, length) - 1L 
p <- mapply(head, dimx, d, SIMPLIFY = FALSE)
n <- tail(dimx[[1]], 1) 

## Objective weights
w <- if (is.null(w)) {
	(1 - diag(m)) 
} else if (length(w) == 1) {
	matrix(w, m, m)
} else {
	(w + t(w)) / 2 
}
separable.w <- (qr(w)$rank == 1)


## PUT THE LINES BELOW INSIDE OF 'check.arguments'
# if (optim %in% c("grad.scale", "grad.rotate") && r > 1 &&
	# (ortho == "score" || scope == "global"))
	# stop("The gradient-based methods do not support orthogonality ",
	# "constraints on canonical scores nor do they support global ",
	# "orthogonality constraints. If 'optim' is set to 'grad.scale' ",
	# "or 'grad.rotate', please either set 'r = 1' or set ",
	# "'ortho = weight' and 'scope = block'.")

## Set initialization method
if (is.character(init)) 
	mcca.init <- switch(init, cca = mcca.init.cca, 
		svd = mcca.init.svd, random = mcca.init.random)


## Center data if needed
for(i in 1:m) {
    xbar <- rowMeans(x[[i]], dims = d[i])
	if (any(abs(xbar) > 1e-16)) 
		x[[i]] <- sweep(x[[i]], 1:d[i], xbar, "-")
}

## Adjust number of canonical components 
pp <- sapply(p, prod)
r <- if (ortho == "score" && scope == "block") { 
	min(n - 1, max(pp), r)
} else if (ortho == "score" && scope == "global") {
	min(n - 1, sum(pp), r)
} else if (ortho == "weight" && scope == "block") {
	min(max(pp), r)
} else {
	min(sum(pp), r)
}

## Set orthogonality constraints
if (r > 1) {
	if (ortho == "weight" && scope == "block") {
		ortho.mode <- set.ortho.mode(x, r, 
			cnstr = control$ortho$cnstr, 
			method = control$ortho$method)
	} else if (ortho == "score") {
		ortho.cnstr <- vector("list", m * (r-1))
		dim(ortho.cnstr) <- c(m, r-1)
	} 
}

## Set up initialization parameters
test <- (is.list(control) && !is.null(control$init))
init.args <- NULL
if (identical(init, "cca")) {
	init.args <- list(k = NULL, w = w, objective = "cov", 
		scope = scope, optim = NULL)
	if (test) {
		names. <- intersect(names(control$init), 
			c("k", "optim", "maxit", "tol"))
		init.args[names.] <- control$init[names.]
	}
} else if (identical(init, "svd")) {
	init.args <- list(objective = "cov", scope = scope)
	if (test) {
		names. <- intersect(names(control$init), 
			c("k", "optim", "maxit", "tol"))
		init.args[names.] <- control$init[names.]
	}
} else if (identical(init, "random")) {
	init.args <- list(objective = "cov", scope = scope)
}

## Create output objects 
v <- vector("list", m * r) # canonical weights
dim(v) <- c(m, r)
block.score <- array(0, c(n, m, r)) # canonical scores
global.score <- matrix(0, n, r) 
objective <- rep(NA, r)
iters <- numeric(r)
call.args <- list(objective.type = "cov", r = NULL, w = w, 
	scope = scope, ortho.type = ortho, ortho.cnstr = NULL, 
	optim = optim, init.method = NULL, init.args = init.args, 
	init.val = NULL, maxit = maxit, tol = tol, sweep = sweep, 
	control = control) 
if (ortho == "weight" && scope == "block" && r > 1)
	call.args$ortho.cnstr <- ortho.mode
if (is.character(init)) { 
	call.args$init.method <- init
} else {
	call.args$init.val <- as.matrix(init)
}

## MAIN LOOP
for (l in 1:r) {	
	
	if (verbose) cat("\n\nMCCA: Component", l, "\n")
	
	## Create copy of original data for centering and deflating 
	xl <- x
	
	## Prepare orthogonality constraints and deflate data
	if (l > 1) {
		if (ortho == "score" && scope == "block") {
			for (i in 1:m)
				ortho.cnstr[[i,l-1]] <- tnsr.vec.prod(xl[[i]], 
					block.score[,i,l-1], d[i]+1)
			xl <- deflate.x(xl, ortho.cnstr[,1:(l-1)])
		} else if (ortho == "score" && scope == "global") { 
			for (i in 1:m)
				ortho.cnstr[[i,l-1]] <- tnsr.vec.prod(xl[[i]], 
					global.score[,l-1], d[i]+1)
			# can't deflate with global orthogonality constraints
			# unless all coefficients in 'w' are positive... a bit 
			# cumbersome to check and implement
		} else if (ortho == "weight" && scope == "block") {
			ortho.cnstr <- set.ortho.mat(v = v[,1:(l-1), drop=FALSE], 
				modes = matrix(ortho.mode[, 1:(l-1), l], m, l-1))
			for (i in 1:m)
				xl[[i]] <- tnsr.mat.prod(xl[[i]], ortho.cnstr$mat[[i]],
					ortho.cnstr$modes[[i]])	
		} 
	}
	


	## Specify orthogonality constraints in optimization
	cnstr <- if (l == 1) {
		NULL
	} else if (scope == "block" && ortho == "weight") { 
		NULL 
	} else if (scope == "global" && ortho == "weight") {
		v[,1:(l-1)]
	} else if (ortho == "score") {
		ortho.cnstr[,1:(l-1)] 
  }
	
	## Initialize canonical weights
	if (is.character(init)) {
		init.args$x <- xl
		if (init %in% c("cca", "svd")) 
			init.args$w <- w	
		v0 <- do.call(mcca.init, init.args)
	} else if (is.list(init)) {
		v0 <- if (is.vector(init)) {
			init 
		} else { 
			init[, min(l, ncol(init))] 
		}
		if (l > 1 && ortho == "weight" && scope == "block") 
			v0 <- tnsr.rk1.mat.prod(v0, mat = ortho.cnstr$mat, 
				modes = ortho.cnstr$modes, transpose.mat = FALSE)
	}
	
	## Enforce scaling and orthogonality constraints
	## @@@@ FINISH FUNCTION 'make.feasible' so that it handle 
	## ALL combination of 'ortho' and 'scope' (= 'scale')
	# if (l > 1) {
	  # v0 <- tnsr.rk1.ortho(v0, cnstr, maxit = 100L, tol = 1e-6)
	# }
	v0 <- scale.v(v0, type = "norm", scope = scope, check.args = FALSE)

	## Run TMCCA
	out <- if (optim == "bca" && scope == "block") {
		mcca.cov.bca.block(x = xl, v = v0, w = w, 
			ortho = cnstr, sweep = sweep, maxit = maxit, 
			tol = tol, verbose = verbose)
	} else if (optim == "bca" && scope == "global") { 
		mcca.cov.bca.global(x = xl, v = v0, w = w, 
			ortho = cnstr, sweep = sweep, maxit = maxit, 
			tol = tol, verbose = verbose)
	} else if (optim == "grad.scale") {
		mcca.gradient.scale(x = xl, v = v0, w = w, 
			scope = scope, type = "norm", maxit = maxit, 
			tol = tol, verbose = verbose)
	} else if (optim == "grad.rotate") {
		mcca.gradient.rotate(x = xl, v = v0, w = w, 
			maxit = maxit, tol = tol, verbose = verbose)
	}
	
	## Transform back canonical weights to original search space 
	if (l > 1 && ortho == "weight" && scope == "block") {
		out$v <- tnsr.rk1.mat.prod(v = out$v, 
			mat = ortho.cnstr$mat, 
			modes = ortho.cnstr$modes, 
			transpose.mat = TRUE)
	}
	
	
	## Record solution (if feasible)  
	v[,l] <- scale.v(out$v, scope = scope, x = x, check.args = FALSE)
	score <- canon.scores(x, v[,l])[,,1]
	block.score[,,l] <- score
	global.score[,l] <- rowMeans(score) 
	objective[l] <- sum(crossprod(score) * w) / n
	iters[l] <- out$iters
	
	## Check orientation of canonical weights (can the objective be
	## increased by flipping the orientation of some canonical tensors?)
	# test <- reorient(out$score, w)
	# if (any(test$flip)) {
		# objective[l] <- test$objective
		# for (i in which(test$flip)) {
			# v[[i,l]][[1]] <- (-v[[i,l]][[1]])
			# block.score[,i,l] <- -block.score[,i,l]
		# }
		# global.score[,l] <- rowMeans(block.score[,,l])
	# }
	
} 

## Retain feasible solutions
feasible <- !is.na(objective)
if (!all(feasible)) {
	objective <- objective[feasible]
	v <- v[, feasible, drop = FALSE]
	block.score <- block.score[,, feasible, drop = FALSE]
	global.score <- global.score[, feasible, drop = FALSE]
	iters <- iters[feasible]
	r <- sum(feasible)
}

## Re-order results according to objective values
o <- order(objective, decreasing = TRUE)
if (!identical(o, 1:r)) {
	v <- v[,o, drop = FALSE]
	block.score <- block.score[,,o, drop = FALSE]
	global.score <- global.score[,o, drop = FALSE]
	objective <- objective[o]
	iters <- iters[o]
}

call.args$r <- r
if (ortho == "score" && r > 1) 
	call.args$ortho.cnstr <- ortho.cnstr

list(v = v, block.score = block.score, global.score = global.score,
	objective = objective, iters = iters, call.args = call.args)
}


