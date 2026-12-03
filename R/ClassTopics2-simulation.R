# =============================================================================
# Count data generative model - Softmax function
# =============================================================================

#' @param vec numerical vector for softmax function application

.softmax <- function(vec){
  e <- exp(vec - max(vec))
  return(e / sum(e))
}

# =============================================================================
# Count data generative model - Test for scalars
# =============================================================================

#' @param x evaluated object

.is.integer.scalar <- function(x){
  is.numeric(x) && length(x) == 1 && x == round(x)
}

# =============================================================================
# Count data generative model - NMF-based algorithm
# =============================================================================

#' Generates a class-balanced synthetic count dataset following a supervised
#' Poisson non-negative matrix factorization approach
#' 
#' @param D_per_class integer, number of observations to draw per class
#'                    (default = 50)
#' @param V integer, number of synthetic variables (default = 100)
#' @param eta numeric or matrix with the topic-response coefficients.
#'            If `NULL` (default), it gets defined as
#'            `eta <- matrix(rnorm(15), 3, 5)`
#' @param alpha_w numeric, controls data sparsity (default = 0.05)
#' @param lambda numeric, corresponds to the magnitude of the dataset
#'               (default = 1e6)
#' @param class_spread numeric that controls level of class separation
#'                     (small `class_spread` favors class overlapping,
#'                     large `class_spread` favors class separation).
#'                     Default = 2
#' @param seed numeric seed for reproducibility (default = 123)
#' 
#' @return an object of class SummarizedExperiment
#' 
#' @details When 'eta' is given as a 'matrix' object, its rows correspond
#'          to classes and columns to topics. If 'eta' is a 'numeric' array,
#'          the function assumes the symmetric binary class construction and
#'          executes `eta <- rbind(eta, -eta)` before simulation so that
#'          softmax is applied smoothly.
#'          
#' @importFrom stats rnorm
#' @importFrom stats rpois
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom S4Vectors DataFrame
#' @importFrom withr with_seed
#' @importFrom methods is
#' 
#' @examples
#' 
#' ## Generate with the default parameters
#' 
#' df <- generate_CTdata()
#' 
#' ## Specific multinomial case with 3 classes
#' 
#' eta <- matrix(c( 0.4,  0.4,  0.0,  2.0, -1.1, -0.7,
#'                 -0.1,  0.5, -0.3, -1.3,  2.2, -0.1,
#'                 -0.3, -0.9,  0.3, -0.7, -1.1,  0.8),
#'                 nrow = 3, byrow = TRUE)
#' 
#' D_per_class <- 200
#' V <- 105
#' alpha_w <- 0.05
#' lambda <- 1e6
#' class_spread <- 2
#' seed <- 123
#' 
#' df <- generate_CTdata(D_per_class = D_per_class,
#'                       V = V,
#'                       eta = eta,
#'                       alpha_w = alpha_w,
#'                       lambda = lambda, 
#'                       class_spread = class_spread,
#'                       seed = seed)
#'                       
#' ## Symmetric binary case, reusing all parameters except for 'eta'
#' 
#' eta <- c(-1.1, 0.0, 0.5, -0.9, 0.8)
#' 
#' # Also an option that produces the same result:
#' # eta <- matrix(c(-1.1, 0.0, 0.5, -0.9, 0.8), nrow = 1)
#'                 
#' df <- generate_CTdata(D_per_class = D_per_class,
#'                       V = V,
#'                       eta = eta,
#'                       alpha_w = alpha_w,
#'                       lambda = lambda, 
#'                       class_spread = class_spread,
#'                       seed = seed)
#'                       
#' ## Asymmetric binary case, reusing all parameters except for 'eta'
#' 
#' eta <- matrix(c( 0.4,  0.4,  0.0,  2.0, -1.1, -0.7,
#'                 -0.3, -0.9,  0.3, -0.7, -1.1,  0.8),
#'                 nrow = 2, byrow = TRUE)
#'                 
#' df <- generate_CTdata(D_per_class = D_per_class,
#'                       V = V,
#'                       eta = eta,
#'                       alpha_w = alpha_w,
#'                       lambda = lambda, 
#'                       class_spread = class_spread,
#'                       seed = seed)
#' 
#' @export
generate_CTdata <- function(D_per_class = 50,
                            V = 100,
                            eta = NULL,
                            alpha_w = 0.05,
                            lambda = 1e6,
                            class_spread = 2,
                            seed = 123){
  
  if(is.null(eta)){
    withr::with_seed(
      seed,
      eta <- matrix(rnorm(15), 3, 5)
    )
  }
  
  
  stopifnot(
    .is.integer.scalar(D_per_class), D_per_class > 0,
    .is.integer.scalar(V), V > 0,
    is.numeric(eta),
    ((methods::is(eta, "matrix") && nrow(eta) >= 1 && ncol(eta) > 1) ||
       (!(methods::is(eta, "matrix")) && length(eta) > 1)),
    is.numeric(alpha_w), alpha_w > 0, length(alpha_w) == 1,
    .is.integer.scalar(lambda), lambda > 0,
    is.numeric(class_spread), class_spread > 0, length(class_spread) == 1
  )
  
  eta_input <- eta
  
  if(!methods::is(eta, "matrix")){
    eta <- rbind(eta, -eta)
    dimnames(eta) <- NULL
  }
  else{
    if(nrow(eta) == 1){
      eta <- rbind(eta, -eta)
      dimnames(eta) <- NULL
    }
  }
  
  C <- nrow(eta)
  K <- ncol(eta)
  D <- C * D_per_class
  Y <- rep(seq_len(C), each = D_per_class)
  
  eta_theta <- t(vapply(seq_len(C), function(r) .softmax(eta[r, ]),
                        numeric(K)))
  
  alpha_theta <- class_spread * eta_theta[Y, ]
  
  withr::with_seed(
    seed, {
      W <- matrix(rgamma(K * V, shape = alpha_w,
                         rate = 1/sqrt(lambda)),
                  nrow = K, ncol = V)
      H <- matrix(rgamma(D * K, shape = as.numeric(alpha_theta),
                         rate = class_spread/sqrt(lambda)),
                  nrow = D, ncol = K)
    })
  
  mu <- H %*% W
  
  X <- matrix(rpois(D * V, as.numeric(mu)),
              nrow = D, ncol = V)
  
  counts <- t(X)
  
  rownames(counts) <- colnames(mu) <- paste0("feature", seq_len(V))
  colnames(counts) <- rownames(mu) <- paste0("sample", seq_len(D))
  
  rownames(H) <- colnames(counts)
  colnames(H) <- paste0("topic", seq_len(K))
  
  rownames(W) <- colnames(H)
  colnames(W) <- rownames(counts)
  
  assay_list <- list(
    counts = counts,
    mu = t(mu)
  )
  
  col_data <- S4Vectors::DataFrame(
    Y = as.factor(Y),
    topics_samples = I(H),
    row.names = colnames(counts)
  )
  
  row_data <- S4Vectors::DataFrame(
    topics_features = I(t(W)),
    row.names = rownames(counts)
  )
  
  meta <- list(
    eta = eta_input,
    eta_theta = eta_theta,
    alpha_w = alpha_w,
    lambda = lambda,
    class_spread = class_spread,
    seed = seed
  )
  
  return(SummarizedExperiment::SummarizedExperiment(
    assays = assay_list,
    colData = col_data,
    rowData = row_data,
    metadata = meta
  ))
}