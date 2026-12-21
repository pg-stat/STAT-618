rm(list=ls())
set.seed(34)
# Packages to be installed
#=========================

#install.packages("loon.data")  
#install.packages("factoextra")

# Calling packages
#=================

library(loon.data)
library(factoextra)


# Data
#=====

data(frey)
#names(frey)  
#str(frey)    
#View(frey)

avg_face <- apply(frey, 1, mean)
sd_face  <- apply(frey, 1, sd)

plot_face <- function(vec, main = "",zlim = range(vec, finite = TRUE)) {
  img <- matrix(vec, nrow = 28, ncol = 20, byrow = TRUE)
  img <- t(img[28:1, , drop = FALSE])
  
  image(img, col = gray(0:255 / 255), axes = FALSE,
        asp = 28 / 20, main = main, zlim = zlim)
}
rand_cols <- sample(1:ncol(frey), 4)

par(mfrow = c(1, 4), mar = c(22, 4.5, 3, 1))
for (i in rand_cols) {
  plot_face(frey[, i], main = paste("img", i))
}
par(mfrow = c(1, 1))

graphics.off()
par(mfrow=c(1,2))
plot_face(avg_face,main="Mean face")
plot_face(sd_face,main="Pixelwise standard deviation")
par(mfrow=c(1,1))

# Normality check on PC scores
#=============================

X_norm <- t(frey) / 255
pca_all <- prcomp(X_norm, center = TRUE)
k_all   <- min(which(cumsum(pca_all$sdev^2) / sum(pca_all$sdev^2) > 0.8))
sc_all  <- pca_all$x[, 1:k_all]

n <- nrow(sc_all); p <- ncol(sc_all)
d2 <- mahalanobis(sc_all, colMeans(sc_all), cov(sc_all))

u <- n * d2 / (n - 1)^2
u_sorted <- sort(u)

a     <- p / 2
b     <- (n - p - 1) / 2
alpha <- (p - 2) / (2 * p)
beta  <- (n - p - 3) / (2 * (n - p - 1))
i     <- 1:n
prob  <- (i - alpha) / (n - alpha - beta + 1)
v     <- qbeta(prob, shape1 = a, shape2 = b)

plot(v, u_sorted, pch = 19, cex = 0.5, col = "blue",
     xlab = "Beta quantiles v(i)",
     ylab = "u(i)",
     main = "Gnanadesikan-Kettenring QQ plot")
abline(0, 1, col = "red", lwd = 2)


# Outlier check 
#==============

d   <- sqrt(d2)
q   <- quantile(d, c(0.25, 0.75))
out <- d > q[2] + 1.5 * (q[2] - q[1])
sum(out)

plot(sc_all[, 1], sc_all[, 2], pch = 16, cex = 0.5,
     col = ifelse(out, "red", "grey40"),
     xlab = "PC1", ylab = "PC2", main = "PC1 vs PC2 scores")

#  PCA
#========

n_train=0.8 * nrow(X_norm)
train_idx <- sample(1:nrow(X_norm), n_train)
test_idx <- (1:nrow(X_norm))[-train_idx]

X_train <- X_norm[train_idx, ]
X_test  <- X_norm[-train_idx, ]

pca_fit <- prcomp(X_train, center = TRUE)
pca_per <- pca_fit$sdev^2 / sum(pca_fit$sdev^2)
cum_per <- cumsum(pca_per)
n_pcs <- min(which(cum_per > 0.8))

par(mfrow = c(1, 2),mar = c(4.5, 4.5, 3, 1))
plot.new()  
plot(cum_per, type = "l", xlab = "Number of PCs", 
     ylab = "Cumulative proportion of variance", 
     main="Cumulative explained variance ratio")
abline(h=.8,v=n_pcs,col=c("red","blue"))
axis(1, at = n_pcs, labels = n_pcs, col.axis = "blue", 
     col.ticks = "blue",font.axis = 2, cex.axis = 0.8)
print(fviz_eig(pca_fit, addlabels = TRUE),newpage = FALSE,
      vp = grid::viewport(x = 0.25, width = 0.5))
par(mfrow = c(1, 1))

loadings <- pca_fit$rotation

par(mfrow = c(1, 3),mar = c(8, 0.2, 2, 0.2))
plot_face(loadings[, 1], main = "PC1")
plot_face(loadings[, 2], main = "PC2")
plot_face(loadings[, 3], main = "PC3")
par(mfrow = c(1, 1))


scores   <- predict(pca_fit, newdata = X_test)
X_recon_c <- scores[, 1:n_pcs, drop = FALSE] %*%
  t(loadings[, 1:n_pcs, drop = FALSE])

X_recon_c <- sweep(X_recon_c, 2, pca_fit$center, FUN = "+")

indices <- sample(1:nrow(X_test), 2)

# par(mfrow = c(2,2))
# 
# for (i in indices) {
#   # original
#   plot_face(X_test[i, ])
#   title(main = paste("Original frame", test_idx[i]))
#   
#   # reconstructed
#   plot_face(X_recon_c[i, ])
#   title(main = paste("PCA Reconstruction of frame ",test_idx[i], sep = ""))
# }
# par(mfrow = c(1, 1))

mse_pca <- mean((X_test - X_recon_c)^2)

# Sparse PCA
# ==========

X_train <- as.matrix(X_train)
X_test  <- as.matrix(X_test)
K <- n_pcs

soft_th <- function(x, lambda) {
  sign(x) * pmax(abs(x) - lambda, 0)
}

sparse_pc <- function(X, lambda = 0.2, tol = 1e-6, maxiter = 300) {
  # Initial v via dense PCA
  v <- tryCatch(svd(X, nu = 0, nv = 1)$v[, 1],
                error = function(e) NULL)
  if (is.null(v)) {
    v <- eigen(crossprod(X), symmetric = TRUE)$vectors[, 1]
  }
  diff <- Inf
  iter <- 0
  
  while (diff > tol && iter < maxiter) {
    v_old <- v
    
    # Update u
    u_temp <- X %*% v
    u_norm <- sqrt(sum(u_temp^2))
    if (u_norm <= .Machine$double.eps) return(NULL)
    u <- u_temp / u_norm
    
    # Update v
    v_temp <- t(X) %*% u
    v <- soft_th(v_temp, lambda)
    v_norm <- sqrt(sum(v^2))
    if (v_norm <= .Machine$double.eps) return(NULL)
    v <- v / v_norm
    
    # convergence
    diff <- sqrt(sum((v - v_old)^2))
    iter <- iter + 1
  }
  
  list(u = u, v = v)
}

fit_sparse_loadings <- function(X, K, lambda) {
  X_k <- X
  V_list <- vector("list", K)
  
  for (k in seq_len(K)) {
    fit <- sparse_pc(X_k, lambda = lambda)
    if (is.null(fit)) return(NULL)
    
    v_k <- drop(fit$v)
    V_list[[k]] <- v_k
    
    score_k <- X_k %*% v_k
    X_k <- X_k - score_k %*% t(v_k)
  }
  
  do.call(cbind, V_list)
}

X_c <- sweep(X_train, 2, colMeans(X_train), "-")
v0 <- svd(X_c, nu = 0, nv = 1)$v[, 1]
u0 <- X_c %*% v0; u0 <- u0 / sqrt(sum(u0^2))
a  <- abs(t(X_c) %*% u0)
summary(a); max(a)

n_folds <- 5
fold_id <- sample(rep(seq_len(n_folds), length.out = nrow(X_train)))

lambda_grid <- c(0, 0.05, 0.1, 0.2, 0.4, 0.6, 1, 1.5, 2, 3)
cv_mse <- matrix(Inf, nrow = n_folds, ncol = length(lambda_grid))

for (f in seq_len(n_folds)) {
  X_fit <- X_train[fold_id != f, , drop = FALSE]
  X_val <- X_train[fold_id == f, , drop = FALSE]
  
  fold_mean <- colMeans(X_fit)
  X_fit_c <- sweep(X_fit, 2, fold_mean, "-")
  X_val_c <- sweep(X_val, 2, fold_mean, "-")
  
  for (g in seq_along(lambda_grid)) {
    V <- fit_sparse_loadings(X_fit_c, K, lambda_grid[g])
    if (is.null(V)) next
    
    qV <- qr(V)
    if (qV$rank < K) next
    
    X_val_recon_c <- t(qr.fitted(qV, t(X_val_c)))
    cv_mse[f, g] <- mean((X_val_c - X_val_recon_c)^2)
  }
}

mean_cv_mse <- colMeans(cv_mse)
print(data.frame(lambda = lambda_grid, validation_MSE = round(mean_cv_mse,5)))

eligible <- which(lambda_grid > 0 & is.finite(mean_cv_mse))
if (!length(eligible)) {
  stop("No positive lambda fitted all components in every fold. Try smaller positive values.")
}

best_lambda <- lambda_grid[eligible[which.min(mean_cv_mse[eligible])]]
cat("Selected soft threshold:", best_lambda, "\n")

train_mean <- colMeans(X_train)
X_train_sparse_c <- sweep(X_train, 2, train_mean, "-")
X_test_sparse_c  <- sweep(X_test, 2, train_mean, "-")

V_sparse <- fit_sparse_loadings(X_train_sparse_c, K, best_lambda)
if (is.null(V_sparse) || qr(V_sparse)$rank < K) {
  stop("The selected lambda did not produce all components in the final fit.")
}

X_test_spca_c <- t(qr.fitted(qr(V_sparse), t(X_test_sparse_c)))
X_test_spca_recon <- sweep(X_test_spca_c, 2, train_mean, "+")

mse_spca <- mean((X_test - X_test_spca_recon)^2)
cat("Sparse PCA test MSE:", sprintf("%.17g", mse_spca), "\n")
cat("Fraction of zero sparse loading weights:", mean(V_sparse == 0), "\n")

print(c(PCA = mse_pca, Sparse_PCA = mse_spca), digits = 4)



plot_labels <- paste("frame", test_idx[indices])
X_test_pca_recon <- X_recon_c

par(mfrow = c(2, 3))

for (j in seq_along(indices)) {
  i <- indices[j]
  zl <- range(X_test[i, ], X_test_pca_recon[i, ], X_test_spca_recon[i, ])
  plot_face(X_test[i, ], paste("Original:", plot_labels[j]),zlim = zl)
  plot_face(X_test_pca_recon[i, ], paste("PCA:", plot_labels[j]),zlim = zl)
  plot_face(X_test_spca_recon[i, ], paste("Sparse PCA:", plot_labels[j]),zlim = zl)
}

# sensitivity analysis
#=====================

lams <- c(0.03, 0.05, 0.2, 0.6, 1)
sens <- data.frame(lambda = lams, frac_zero = NA, test_MSE = NA)
recons <- list()

for (j in seq_along(lams)) {
  V <- fit_sparse_loadings(X_train_sparse_c, K, lams[j])
  if (is.null(V) || qr(V)$rank < K) next
  Xc  <- t(qr.fitted(qr(V), t(X_test_sparse_c)))
  Xr  <- sweep(Xc, 2, train_mean, "+")
  recons[[as.character(lams[j])]] <- Xr
  sens$frac_zero[j] <- mean(V == 0)
  sens$test_MSE[j]  <- mean((X_test - Xr)^2)
}
sens$pct_vs_PCA <- 100 * (sens$test_MSE - mse_pca) / mse_pca
print(sens, digits = 4)

i <- indices[1]
cols <- c("Original", paste("PCA"), paste("lambda =", names(recons)))
imgs <- c(list(X_test[i, ], X_test_pca_recon[i, ]),
          lapply(recons, function(m) m[i, ]))
zl <- range(unlist(imgs))
par(mfrow = c(1, length(imgs)), mar = c(25, 0.5, 2, 0.5))
for (k in seq_along(imgs)) plot_face(imgs[[k]], cols[k], zlim = zl)
par(mfrow = c(1, 1))