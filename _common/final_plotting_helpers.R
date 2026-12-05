# Final plotting helpers retained from the original figure workflow.

mat_to_heatmap = function(mat, count_max = -1, bin_range = NULL) {
    mat = as.matrix(mat)
    mat[is.na(mat)] = 0
    if (!is.null(bin_range)) 
        mat = mat[bin_range, bin_range]
    mat_long = expand.grid(bin1 = 1:nrow(mat), bin2 = 1:ncol(mat))
    if (count_max < 0) 
        count_max = max(mat)
    mat_long$count = pmin(as.vector(mat), count_max)
    plt <- ggplot(mat_long, aes(bin1, bin2, fill = count))
    plt <- plt + geom_tile()
    plt <- plt + theme_minimal()
    plt <- plt + scale_fill_viridis_c(limits = c(0, count_max), option = "plasma")
    plt <- plt + xlab("") + ylab("") + theme(legend.position = "none")
    plt
} 

matrix_long_to_matrix2D = function(mtx_long) {
    filllower <- function(lower_vals) {
        n <- (-1 + sqrt(1 + 8 * length(lower_vals)))/2
        if (floor(n) != n) {
            stop("Invalid number of lower triangular values!")
        }
        mat <- matrix(0, n, n)
        mat[lower.tri(mat, diag = T)] <- lower_vals
        return(mat)
    }
    lower_mat <- filllower(mtx_long)
    full_mat <- lower_mat + t(lower_mat) - diag(diag(lower_mat))
    return(full_mat)
} 

matrix_long_to_matrix2D = function(mtx_long, triangle = "lower") {
    filllower <- function(lower_vals) {
        n <- (-1 + sqrt(1 + 8 * length(lower_vals)))/2
        if (floor(n) != n) {
            stop("Invalid number of lower triangular values!")
        }
        mat <- matrix(0, n, n)
        if (triangle == "upper") 
            mat[upper.tri(mat, diag = T)] <- lower_vals
        else mat[lower.tri(mat, diag = T)] <- lower_vals
        return(mat)
    }
    lower_mat <- filllower(mtx_long)
    full_mat <- lower_mat + t(lower_mat)
    return(full_mat)
} 

matrix_long_to_matrix2D_offdiag = function(mtx_long, triangle = "lower") {
    filllower <- function(lower_vals) {
        n <- (1 + sqrt(1 + 8 * length(lower_vals)))/2
        if (floor(n) != n) {
            stop("Invalid number of lower triangular values!")
        }
        mat <- matrix(0, n, n)
        if (triangle == "upper") 
            mat[upper.tri(mat, diag = F)] <- lower_vals
        else mat[lower.tri(mat, diag = F)] <- lower_vals
        return(mat)
    }
    lower_mat <- filllower(mtx_long)
    full_mat <- lower_mat + t(lower_mat)
    return(full_mat)
} 

calculate_insulation_score <- function(contact_matrix, window_size = 5, bin_size = 50 * 10000) {
    n_bins <- nrow(contact_matrix)
    IS <- numeric(n_bins)
    IS_prime <- numeric(n_bins)
    n_exclude <- window_size
    for (i in (n_exclude + 1):(n_bins - n_exclude)) {
        J_bins <- (i - window_size):(i - 1)
        K_bins <- (i + 1):(i + window_size)
        contact_sum <- 0
        for (j in J_bins) {
            for (k in K_bins) {
                contact_sum <- contact_sum + contact_matrix[j, k]
            }
        }
        IS[i] <- contact_sum/(window_size * window_size)
    }
    valid_IS <- IS[IS != 0]
    IS_avg <- mean(valid_IS, na.rm = TRUE)
    for (i in 1:n_bins) {
        if (IS[i] != 0) {
            IS_prime[i] <- log2((IS[i]/IS_avg) + 1)
        }
        else {
            IS_prime[i] <- NA
        }
    }
    results <- data.frame(bin_index = 1:n_bins, position = (1:n_bins) * bin_size, IS = IS, IS_prime = IS_prime)
    return(results)
} 

get_IS_cor = function(true, impute, n_cell, win_size, resolution) {
    sapply(1:n_cell, function(k) {
        IS_true = true[, k] %>% matrix_long_to_matrix2D_offdiag() %>% calculate_insulation_score(., window_size = win_size, 
            bin_size = resolution)
        IS_impute = impute[, k] %>% matrix_long_to_matrix2D_offdiag() %>% calculate_insulation_score(., 
            window_size = win_size, bin_size = resolution)
        if (sum(!is.na(IS_impute$IS_prime)) == 0) 
            return(NA)
        else return(cor(IS_true$IS_prime, IS_impute$IS_prime, use = "complete.obs"))
    })
}
