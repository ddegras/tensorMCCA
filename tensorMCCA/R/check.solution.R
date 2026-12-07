
## Internal function to check solution 

# 'v' is a single canonical component (list of m lists)
# 'score' contains the canonical scores associated to 'v'.
# This argument must be provided if scope = 'cor' and/or 
# if 'ortho' is an array
# 'ortho' contains the orthogonality constraints: 
# list of lists vectors for constraints on weights 
# and array/matrix of block/global scores for constraints on scores
# 'scope' must be either 'block' or 'global'
# 'objective' must be either 'cov' or 'cor' 

check.solution <- function(v, score = NULL, ortho = NULL, 
	scope, objective, tol = 1e-12) {
		
	## Check that solution satisfies scaling constraints
	if (objective == "cov") {
		nrm2v <- tnsr.rk1.nrm(v)
		scale.cnstr <- all(abs(nrm2v - 1) <= tol)
	} else {
		canon.var <- colMeans(score^2)
		scale.cnstr <- all(abs(canon.var - 1) <= tol)
	}

	## Check that solution satisfies orthogonality constraints	
	ortho.cnstr <- TRUE
	if (!is.null(ortho)) {
		if (is.list(ortho)) {
			cp <- apply(ortho, 2, tnsr.rk1.cp, v2 = v)
			if (scope == "global") 
				cp <- colMeans(cp)
		} else {
			if (scope == "block") {
				cp <- rowMeans(as.vector(score) * ortho) 
			} else {
				global.score <- rowMeans(score)
				cp <- rowMeans(ortho * global.score) 
			}			
		}
		ortho.cnstr <- all(abs(cp) <= tol)
	}
	
	c(scale = scale.cnstr, ortho = ortho.cnstr)
}