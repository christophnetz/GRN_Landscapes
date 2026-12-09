#########################################################################################################
###   Script for Figure 3: Evolutionary simulations with GRNs and nonlinear Genotype-Phenotype maps   ###
#########################################################################################################

# The same data are used to generate figures S1 and S2

library(tidyverse)
library(deSolve)
library(Rlab)
library(gtools)
library(ambient)
library(future)
library(future.apply)
library(rootSolve)
library(viridis)
library(ggnewscale)
library(e1071)


### Gene regulatory motifs
motif_1 <- function(a1, a2, g = 1, th = 5) {
  x1 <- a1 / g
  x2 <- a2 * (x1 / (th + x1)) / g
  
  return(c(x1, x2))
}

motif_2 <- function(a1, a2, g = 1, th = 5) {
  x1 <- a1 / g
  x2 <- (a2 * (1 - ((a1 / g) / (th + ((a1) / (g)
  ))))) / (g)
  
  return(c(x1, x2))
}

motif_3 <- function(a1, a2, g = 1, th = 5) {
  x1 <- (2 * th * a1 * sqrt(g)) / ((-a1 + th * g) * sqrt(g) + sqrt(4 * a1 *
                                                                     a2 * g + ((a1 + th * g)^2) * g))
  x2 <- (-(a1 + th * g) * sqrt(g) + sqrt(4 * a1 * a2 * g + ((a1 + th * g)^2) *
                                           g)) / (2 * g * sqrt(g))
  
  return(c(x1, x2))
}

motif_4 <- function(a1, a2, g = 1, th = 5) {
  x1 <- (a1 - a2 - g * th + sqrt(4 * a1 * g * th + (a1 - a2 - g * th)^2)) /
    (2 * g)
  x2 <- (-a1 + a2 - g * th + sqrt(4 * a1 * g * th + (a1 - a2 - g * th)^2)) /
    (2 * g)
  
  return(c(x1, x2))
}

motif_5 <- function(a1, a2, g = 1, th = 5) {
  x1 <- (a1 * a2 - (g^2) * (th^2)) / (g * (a2 + g * th))
  x2 <- (a1 * a2 - (g^2) * (th^2)) / (g * (a1 + g * th))
  
  return(c(x1, x2))
}

motif_6 <- function(a1, a2, g = 1, th = 5) {
  x1 <- a1 / g
  x2 <- a2 / g
  
  return(c(x1, x2))
}

motifsGtoP <- list(
  motif_1  = motif_1,
  motif_2  = motif_2,
  motif_3  = motif_3,
  motif_4  = motif_4,
  motif_5  = motif_5,
  motif_6  = motif_6
)


motifPG_1 <- function(x1, x2, g = 1, th = 5) {
  a1 <- g * x1
  a2 <- (g * x2 * (th + x1)) / (x1)
  return(c(a1, a2))
}

motifPG_2 <- function(x1, x2, g = 1, th = 5) {
  a1 <- g * x1
  a2 <- (g * x2) / (1 - (x1 / (th + x1)))
  return(c(a1, a2))
}

motifPG_3 <- function(x1, x2, g = 1, th = 5) {
  a1 <- (g * x1) / (1 - ((x2) / (th + x2)))
  a2 <- (g * x2 * (th + x1)) / (x1)
  
  return(c(a1, a2))
}

motifPG_4 <- function(x1, x2, g = 1, th = 5) {
  a1 <- (g * x1 * (th + x2)) / (th)
  a2 <- (g * x2 * (th + x1)) / (th)
  return(c(a1, a2))
}

motifPG_5 <- function(x1, x2, g = 1, th = 5) {
  a1 <- (g * x1 * (th + x2)) / (x2)
  a2 <- (g * x2 * (th + x1)) / (x1)
  return(c(a1, a2))
}

motifPG_6 <- function(x1, x2, g = 1, th = 5) {
  a1 <- x1 * g
  a2 <- x2 * g
  return(c(a1, a2))
}

motifsPtoG <- list(
  motifPG_1  = motifPG_1,
  motifPG_2  = motifPG_2,
  motifPG_3  = motifPG_3,
  motifPG_4  = motifPG_4,
  motifPG_5  = motifPG_5,
  motifPG_6  = motifPG_6
)

### Determine local maxima of an adaptive landscape
count_local_maxima <- function(z, x, y) {
  nrow_z <- nrow(z)
  ncol_z <- ncol(z)
  
  z_pad <- matrix(-Inf, nrow = nrow_z + 2, ncol = ncol_z + 2)
  z_pad[2:(nrow_z + 1), 2:(ncol_z + 1)] <- z
  
  maxima <- matrix(FALSE, nrow = nrow_z, ncol = ncol_z)
  
  for (i in 2:(nrow_z + 1)) {
    for (j in 2:(ncol_z + 1)) {
      neighborhood <- z_pad[(i - 1):(i + 1), (j - 1):(j + 1)]
      maxima[i - 1, j - 1] <- z_pad[i, j] == max(neighborhood)
    }
  }
  
  idx <- which(maxima, arr.ind = TRUE)
  
  data.frame(
    row = idx[, 1],
    col = idx[, 2],
    x   = x[idx[, 1]],
    y   = y[idx[, 2]],
    value = z[idx]
  )
  
}


### Simulation parameters
pop_size = 1000  # Population size
G <- 10000       # Number of generations
mut_rate <- 0.05 # Mutation rate
mut_dist <- 0.05 # Mutations standard deviation
threshold <- 500 # Stopping threshold

# Simulation function
run_rep <- function(rep_id, m, x1, x2, my_freq, my_seed, maxima_) {
  # Determine genotype from phenotypic origin, evenly split across two alleles per locus
  genotype <- rep(motifsPtoG[[m]](x1, x2), each = 2) / 2
  
  #Initialize population of diploid individuals, phenotypes
  pop <- matrix(rep(genotype, pop_size), nrow = pop_size, byrow = TRUE)
  phenotypes <- replicate(pop_size, c(x1, x2), simplify = FALSE)
  
  # Read out intial fitness from adaptive landscape
  fitness <-   rep((gen_perlin(
    x = x1,
    y = x2,
    frequency = my_freq,
    seed = my_seed
  ) + 1) / 2, pop_size)
  
  
  results <- data.frame(
    motif  = numeric(),
    rep     = numeric(),
    x1 = numeric(),
    x2 = numeric(),
    peak_reached = numeric(),
    time    = numeric(),
    mean_X1 = numeric(),
    mean_X2 = numeric(),
    freq = numeric()
    
  )
  
  
  # Generation loop
  for (g in 1:G) {
    # Sample parents in a weighted lottery, first half of the population is male, second half is female
    m_inds <- sample(
      1:(pop_size / 2),
      size = pop_size,
      replace = TRUE,
      prob = (fitness[1:(pop_size / 2)] - min(fitness) + 0.001)
    )
    
    f_inds <- sample((pop_size / 2):pop_size,
                     size = pop_size,
                     replace = TRUE,
                     prob = (fitness[(pop_size / 2):pop_size] - min(fitness) + 0.001)
    )
    
    
    parents <- cbind(m_inds, f_inds)
    
    
    pop <- cbind(pop[cbind(parents[, 1], sample(1:2, nrow(pop), TRUE))], pop[cbind(parents[, 2], sample(1:2, nrow(pop), TRUE))], pop[cbind(parents[, 1], sample(3:4, nrow(pop), TRUE))], pop[cbind(parents[, 2], sample(3:4, nrow(pop), TRUE))])
    
    # Mutation
    mutations <- rbern(pop_size * 4, mut_rate / 2) # Number of mutations across population
    mut_indices <- which(as.logical(mutations)) - 1
    
    ind <- floor(mut_indices / 4) + 1 # Ind. that is targeted
    loc <- (mut_indices %% 4) + 1     # Allele that is targeted
    pop[cbind(ind, loc)] <- pmax(0.0, pop[cbind(ind, loc)] + rnorm(length(ind), mean = 0, sd = mut_dist))  #Add mutations
    
    # Map regulatory parameters through GRN to phenotypes
    phenotypes <- Map(motifsGtoP[[m]], pop[, 1] + pop[, 2], pop[, 3] + pop[, 4])
    P <- do.call(rbind, phenotypes)
    
    trait1 <- P[, 1]
    trait2 <- P[, 2]
    
    # Determine fitness
    fitness <- ((
      gen_perlin(trait1, trait2, frequency = my_freq, seed = my_seed) + 1
    ) / 2)
    
    
    if (g %% 10 == 0) {
      df <- as.data.frame(do.call(rbind, phenotypes))
      names(df) <- c("x1", "x2")
      
      # Stopping condition
      condition <-   sapply(seq_len(nrow(maxima_)), function(i) {
        sum(
          dplyr::between(df$x1, maxima_$xmin[i], maxima_$xmax[i]) &
            dplyr::between(df$x2, maxima_$ymin[i], maxima_$ymax[i])
        ) >= threshold
      })
      
      if (any(condition)) {
        results <- bind_rows(
          results,
          tibble(
            motif  = m,
            rep     = rep_id,
            x1 = x1,
            x2 = x2,
            peak_reached = which(condition),
            time    = g,
            mean_X1 = mean(df$x1),
            mean_X2 = mean(df$x2),
            freq = my_freq
          )
        )
        break
      }
    }
    
    if (g == G) {
      df <- as.data.frame(do.call(rbind, phenotypes))
      names(df) <- c("x1", "x2")
      
      results <- bind_rows(
        results,
        tibble(
          motif  = m,
          rep     = rep_id,
          x1 = x1,
          x2 = x2,
          peak_reached = 0,
          time    = g,
          mean_X1 = mean(df$x1),
          mean_X2 = mean(df$x2),
          freq = my_freq
          
        )
      )
    }
  }
  results
}



# Simulation loop


# Populations initialized in a grid of phenotype
targets1 <- rep(seq(2, 10, length.out = 41), each = 41)
targets2 <- rep(seq(2, 10, length.out = 41), 41)
targets1 <- rep(seq(2, 10, length.out = 21), each = 21)
targets2 <- rep(seq(2, 10, length.out = 21), 21)

freqs <- c(0.1, 0.5)
seeds <- c(1241, 1245)

res <- 500 # Resolution (100x100)

x_coords <- seq(0, 15, length.out = res)
y_coords <- seq(0, 15, length.out = res)
noise_matrix <- outer(x_coords, y_coords, function(x, y) {
  gen_perlin(x, y, frequency = my_freq, seed = my_seed)
})

maxima <- count_local_maxima(noise_matrix, x_coords, y_coords)

maxima <- filter(maxima, row > 1, row < 500, col > 1, col < 500)


maxima_ <- data.frame(
  xmin = maxima$x - 0.1,
  xmax = maxima$x + 0.1,
  ymin = maxima$y - 0.1,
  ymax = maxima$y + 0.1
)


all_results <- list()
k <- 1

plan(multisession)   # works on Windows/Mac/Linux
options(future.rng.onMisuse = "error")
for (lan in 1:2) {
  my_freq <- freqs[lan]
  my_seed <- seeds[lan]
  noise_matrix <- outer(x_coords, y_coords, function(x, y) {
    gen_perlin(x, y, frequency = my_freq, seed = my_seed)
  })
  
  maxima <- count_local_maxima(noise_matrix, x_coords, y_coords)
  
  maxima <- filter(maxima, row > 1, row < 500, col > 1, col < 500)
  
  
  maxima_ <- data.frame(
    xmin = maxima$x - 0.1,
    xmax = maxima$x + 0.1,
    ymin = maxima$y - 0.1,
    ymax = maxima$y + 0.1
  )
  for (m in c(1, 2, 3, 4, 5, 6)) {
    print(paste0("motif: ", m))
    
    for (repl_ in 1:1) {
      df_list <- future_lapply(seq_along(targets1), function(i_)
        run_rep(repl_, m, targets1[i_], targets2[i_], my_freq, my_seed, maxima_), future.seed = TRUE)
      results_ <- do.call(rbind, df_list)
      
      all_results[[k]] <- results_
      k <- k + 1
    }
  }
}


Sys.time()


final_results <- do.call(rbind, all_results)

# Convert matrix to data frame
noise_matrix <- outer(x_coords, y_coords, function(x, y) {
  gen_perlin(x, y, frequency = freqs[1], seed = seeds[1])
})

maxima_simple <- count_local_maxima(noise_matrix, x_coords, y_coords)
maxima_simple <- filter(maxima_simple, row > 1, row < 500, col > 1, col < 500)
maxima_simple$freq <- freqs[1]

noise_df_simple <- expand.grid(x = x_coords, y = y_coords)
noise_df_simple$z <- as.vector(noise_matrix)
noise_df_simple$freq <- freqs[1]

noise_matrix <- outer(x_coords, y_coords, function(x, y) {
  gen_perlin(x, y, frequency = freqs[2], seed = seeds[2])
})

maxima_complex <- count_local_maxima(noise_matrix, x_coords, y_coords)
maxima_complex <- filter(maxima_complex, row > 1, row < 500, col > 1, col < 500)
maxima_complex$freq <- freqs[2]

noise_df_complex <- expand.grid(x = x_coords, y = y_coords)
noise_df_complex$z <- as.vector(noise_matrix)
noise_df_complex$freq <- freqs[2]

maxima <- rbind(maxima_simple, maxima_complex)
noise_df_all <- rbind(noise_df_simple, noise_df_complex)



# Add columns for the closest maxima
final_results$x1_final <- NA
final_results$x2_final <- NA
final_results$peak_reached2 <- NA

for (i in seq_len(nrow(final_results))) {
  f <- final_results$freq[i]
  maxima_filtered <- filter(maxima, freq == f)
  # Calculate Euclidean distances to all maxima
  distances <- sqrt((maxima_filtered$x - final_results$mean_X1[i])^2 +
                      (maxima_filtered$y - final_results$mean_X2[i])^2)
  
  # Find the index of the closest maxima
  closest <- which.min(distances)
  
  # Assign the corresponding maxima values
  final_results$x1_final[i] <- maxima_filtered$x[closest]
  final_results$x2_final[i] <- maxima_filtered$y[closest]
  final_results$peak_reached2[i] <- closest
}

# which haven't reached?
dplyr::filter(final_results, time == 10000) %>% View()

# distances from optimum assigned
final_results %>% mutate(distance = sqrt((mean_X1 - x1_final)^2 + (mean_X2 - x2_final)^2)) %>%
  arrange(desc(distance)) %>% View()


# determine frequency of most common outcome
processed_results <- final_results %>%
  dplyr::count(motif, freq, x1, x2, peak_reached2) %>%
  group_by(motif, freq, x1, x2) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup()

processed_results$n <- processed_results$n / 10


### SVM border inference
data <- dplyr::select(final_results, motif, rep, x1, x2, peak_reached2, freq)

extract_pixel_borders <- function(landscape_data, res = 200) {
  # Fit SVM
  landscape_data$peak_reached <- as.factor(landscape_data$peak_reached)
  svm_model <- svm(
    peak_reached ~ x1 + x2,
    data = landscape_data,
    kernel = "radial",
    cost = 10,
    gamma = 0.5,
    cross = 10
  )
  print(svm_model$tot.accuracy)
  pred <- predict(svm_model, landscape_data)
  print(mean(pred == landscape_data$peak_reached))
  
  # Create high-res grid
  x1_range <- seq(min(landscape_data$x1),
                  max(landscape_data$x1),
                  length.out = res)
  x2_range <- seq(min(landscape_data$x2),
                  max(landscape_data$x2),
                  length.out = res)
  grid_points <- expand.grid(x1 = x1_range, x2 = x2_range)
  
  # Predict and reshape to matrix
  grid_points$peak_num <- as.numeric(predict(svm_model, grid_points))
  grid_mat <- matrix(grid_points$peak_num, nrow = res, ncol = res)
  
  # Shift-and-Compare Logic (Edge Detection)
  # Check horizontal differences
  diff_h <- grid_mat[-1, ] != grid_mat[-res, ]
  # Check vertical differences
  diff_v <- grid_mat[, -1] != grid_mat[, -res]
  
  # Combine into a logical matrix
  borders <- matrix(FALSE, nrow = res, ncol = res)
  borders[-res, ] <- borders[-res, ] | diff_h
  borders[, -res] <- borders[, -res] | diff_v
  
  # Extract coordinates of the 'TRUE' border pixels
  border_indices <- which(borders, arr.ind = TRUE)
  
  if (nrow(border_indices) == 0)
    return(data.frame())
  
  data.frame(x1 = x1_range[border_indices[, 1]], x2 = x2_range[border_indices[, 2]])
}


# List to store results
all_borders_list <- list()
landscape_ids <- unique(data$motif) 
landscape_freqs <- unique(data$freq) 

for (id in landscape_ids) {
  for (fr in landscape_freqs) {
    message("Processing Landscape: ", id)
    
    # Subset and run function
    sub_data <- data[data$motif == id & data$freq == fr, ]
    borders <- extract_pixel_borders(sub_data, res = 200)
    
    if (nrow(borders) > 0) {
      borders$motif <- id
      borders$freq <- fr
      
      all_borders_list[[as.character(id)]][[as.character(fr)]] <- borders
    }
  }
}
# Combine into the final dataframe
master_border_df <- dplyr::bind_rows(unlist(all_borders_list, recursive = FALSE))


ggplot(noise_df_all, aes(x = x, y = y)) +
  
  # --- Background: Perlin noise (continuous fill)
  geom_raster(aes(fill = (z + 1) / 2)) +
  scale_fill_viridis(name = "Fitness",
                     option = "viridis",
                     direction = 1) +
  geom_segment(
    data = filter(final_results, motif %in% c(1, 2)),
    aes(
      x = x1,
      y = x2,
      xend = x1_final,
      yend = x2_final
    ),
    arrow = arrow(length = unit(0.05, "cm")),
    color = "orange",
    linewidth = 0.1,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = filter(final_results, motif %in% c(1, 2)),
    aes(x = x1_final, y = x2_final),
    size = 1,
    shape = 4,
    color = "red",
    inherit.aes = FALSE
  ) +
  
  geom_point(
    data = filter(processed_results, motif %in% c(1, 2)),
    aes(x = x1, y = x2, color = n),
    size = 0.2,
    inherit.aes = FALSE
  ) +  geom_tile(
    data = dplyr::select(dplyr::filter(master_border_df, motif == 6), -motif),
    aes(x = x1, y = x2),
    fill = "red",
    color = "red"
  ) +
  new_scale_fill() +
  scale_colour_gradient(low = "white", high = "black") +
  geom_tile(
    data = filter(master_border_df, motif %in% c(1, 2)),
    aes(x = x1, y = x2),
    fill = "white",
    color = "white"
  ) +
  
  coord_equal(xlim = c(0, 11.5),
              ylim = c(0, 11.5),
              clip = "on") +
  facet_grid(freq ~ motif,
             labeller = labeller(
               motif = function(x)
                 paste("Motif", x),
               freq = function(x)
                 paste("Landscape complexity", x)
             )) +
  
  theme_minimal() +
  labs(
    title = "",
    color = "Max freq.",
    x = expression("Phenotype" ~ x[1]),
    y = expression("Phenotype" ~ x[2])
  )

ggsave("fig3.png", height = 8, width = 13)


###
# Supplementary figures: trace out analytical separatrices



determine_manifolds <- function(j) {
  Sigma <- matrix(c(5, 0, 0, 5), nrow = 2)
  J_fun <- J_matrix[[j]]
  
  
  G_fun <- function(x, y) {
    J_fun(x, y, th = 5) %*% Sigma %*% t(J_fun(x, y, th = 5))
  }
  
  
  # Bilinear Interpolation
  bilinear_interp <- function(x, y, mat) {
    # Normalize to grid indices
    ix <- (x - domain_min) / (domain_max - domain_min) * (length(x_coords) - 1) + 1
    iy <- (y - domain_min) / (domain_max - domain_min) * (length(y_coords) - 1) + 1
    
    # Clamp indices to be within the valid grid range
    i1 <- pmax(pmin(floor(ix), res - 1), 1)
    j1 <- pmax(pmin(floor(iy), res - 1), 1)
    
    # Prevent i2 and j2 from exceeding res by checking if i1 and j1 are at max index
    i2 <- pmin(i1 + 1, res - 1)
    j2 <- pmin(j1 + 1, res - 1)
    
    # Calculate interpolation weights
    wx <- ix - i1
    wy <- iy - j1
    
    # Safely index the matrix using the clamped indices
    #print(c(i1, j1, i2, j2))
    f11 <- mat[cbind(i1, j1)]
    f21 <- mat[cbind(i2, j1)]
    f12 <- mat[cbind(i1, j2)]
    f22 <- mat[cbind(i2, j2)]
    
    # Return interpolated value
    return((1 - wx) * (1 - wy) * f11 +
             wx * (1 - wy) * f21 +
             (1 - wx) * wy * f12 +
             wx * wy * f22)
  }
  interp_grad <- function(x, y) {
    c(bilinear_interp(x, y, grad_x),
      bilinear_interp(x, y, grad_y))
  }
  
  interp_hessian <- function(x, y) {
    hxx <- bilinear_interp(x, y, dxx)
    hyy <- bilinear_interp(x, y, dyy)
    hxy <- bilinear_interp(x, y, dxy)
    matrix(c(hxx, hxy, hxy, hyy), 2)
  }
  
  
  # Newton Critical Point Finder
  find_critical <- function(x0,
                            y0,
                            max_iter = 50,
                            tol = 1e-6) {
    x <- x0
    y <- y0
    
    for (i in 1:max_iter) {
      g <- interp_grad(x, y)
      if (sqrt(sum(g^2)) < tol)
        break
      
      H <- interp_hessian(x, y)
      det_H <- det(H)
      
      if (abs(det_H) < 1e-6) {
        # Skip poorly conditioned Hessians (potential saddle failures)
        return(NULL)
      }
      
      step <- tryCatch(
        solve(H, g),
        error = function(e)
          return(NULL)
      )
      if (is.null(step))
        return(NULL)
      
      # Update the positions
      x <- x - step[1]
      y <- y - step[2]
      
      # Prevent going out of bounds
      if (x < domain_min ||
          x > domain_max || y < domain_min || y > domain_max)
        return(NULL)
    }
    
    return(c(x, y))
  }
  # Seed random initial guesses
  set.seed(1)
  seed_spacing <- 0.5   # adjust
  seed_x <- seq(domain_min, domain_max, by = seed_spacing)
  seed_y <- seq(domain_min, domain_max, by = seed_spacing)
  
  seed_grid <- expand.grid(seed_x, seed_y)
  
  candidates <- lapply(1:nrow(seed_grid), function(i) {
    find_critical(seed_grid[i, 1], seed_grid[i, 2])
  })
  
  crit_pts <- unique(do.call(rbind, candidates))
  crit_pts <- crit_pts[complete.cases(crit_pts), ]
  
  
  # Classify critical points
  classify_point <- function(pt) {
    H <- interp_hessian(pt[1], pt[2])
    H <- H + 1e-8 * diag(2)
    
    if (any(!is.finite(H)))
      return(NA)
    
    Gmat <- G_fun(pt[1], pt[2])
    J <- Gmat %*% H
    
    if (any(!is.finite(J)))
      return(NA)
    
    eig <- tryCatch(
      eigen(J),
      error = function(e)
        return(NA)
    )
    if (is.na(eig)[1])
      return(NA)
    
    sum(Re(eig$values) > 0)
  }
  
  types <- apply(crit_pts, 1, classify_point)
  saddles <- crit_pts[types == 1, , drop = FALSE]
  
  cat("Number of saddles detected:", nrow(saddles), "\n")
  
  # Flow Field + RK4 Integrator
  flow_field_unit <- function(z, eps = 1e-10) {
    g <- interp_grad(z[1], z[2])
    Gmat <- G_fun(z[1], z[2])
    v <- as.numeric(Gmat %*% g)
    
    norm_v <- sqrt(sum(v^2))
    v / (norm_v + eps)
  }
  
  rk4_step_unit <- function(z, ds) {
    k1 <- flow_field_unit(z)
    k2 <- flow_field_unit(z + 0.5 * ds * k1)
    k3 <- flow_field_unit(z + 0.5 * ds * k2)
    k4 <- flow_field_unit(z + ds * k3)
    
    z + ds * (k1 + 2 * k2 + 2 * k3 + k4) / 6
  }
  
  
  trace_branch <- function(z0,
                           dir,
                           ds = 0.01,
                           max_steps = 4000) {
    z <- z0 + 1e-6 * dir
    path <- matrix(NA, max_steps, 2)
    
    for (i in 1:max_steps) {
      path[i, ] <- z
      z <- rk4_step_unit(z, ds)
      
      if (any(z < domain_min | z > domain_max))
        break
    }
    
    na.omit(path)
  }
  
  
  # Compute stable manifolds and store in dataframe
  manifold_df_list <- list()
  row_counter <- 1
  
  for (i in 1:nrow(saddles)) {
    z <- saddles[i, ]
    H <- interp_hessian(z[1], z[2])
    Gmat <- G_fun(z[1], z[2])
    J <- Gmat %*% H
    
    
    if (any(!is.finite(J)))
      next
    
    eig <- tryCatch(
      eigen(J),
      error = function(e)
        NULL
    )
    
    if (is.null(eig))
      next
    
    vals <- Re(eig$values)
    vecs <- Re(eig$vectors)
    
    stable_idx <- which(vals < 0)
    if (length(stable_idx) != 1)
      next
    
    stable_vec <- vecs[, stable_idx]
    stable_vec <- stable_vec / sqrt(sum(stable_vec^2))
    
    branch1 <- trace_branch(z, stable_vec, ds = -0.01)
    branch2 <- trace_branch(z, -stable_vec, ds = -0.01)
    
    for (b in list(branch1, branch2)) {
      if (is.null(b) || nrow(b) == 0)
        next
      
      df_branch <- data.frame(
        x = b[, 1],
        y = b[, 2],
        motif = j,
        saddle_id = i,
        branch_id = row_counter,
        step = seq_len(nrow(b))
      )
      
      manifold_df_list[[length(manifold_df_list) + 1]] <- df_branch
      row_counter <- row_counter + 1
    }
  }
  motif_df <- do.call(rbind, manifold_df_list)
  motif_df
}





domain_min <- 0
domain_max <- 12

dx_target <- 0.01
res <- ceiling((domain_max - domain_min) / dx_target)

x_coords <- seq(0, 12, length.out = res)
y_coords <- seq(0, 12, length.out = res)

dx <- x_coords[2] - x_coords[1]
dy <- y_coords[2] - y_coords[1]


all_manifolds <- list()
manifolds_df <- data.frame()

for (fr in 1:2){
  
  # complex
  noise_matrix <- outer(x_coords, y_coords, function(x, y) {
    gen_perlin(x, y, frequency = freqs[fr], seed = seeds[fr])
  })
  
  
  # Gradient (central difference)
  grad_x <- rbind(
    (noise_matrix[2, ] - noise_matrix[1, ]) / dx,
    (noise_matrix[3:res, ] - noise_matrix[1:(res - 2), ]) / (2 * dx),
    (noise_matrix[res, ] - noise_matrix[res - 1, ]) / dx
  )
  
  grad_y <- cbind(
    (noise_matrix[, 2] - noise_matrix[, 1]) / dy,
    (noise_matrix[, 3:res] - noise_matrix[, 1:(res - 2)]) / (2 * dy),
    (noise_matrix[, res] - noise_matrix[, res - 1]) / dy
  )
  
  # Hessian components
  dxx <- rbind((grad_x[2, ] - grad_x[1, ]) / dx,
               (grad_x[3:res, ] - grad_x[1:(res - 2), ]) / (2 * dx),
               (grad_x[res, ] - grad_x[res - 1, ]) / dx)
  
  dyy <- cbind((grad_y[, 2] - grad_y[, 1]) / dy,
               (grad_y[, 3:res] - grad_y[, 1:(res - 2)]) / (2 * dy),
               (grad_y[, res] - grad_y[, res - 1]) / dy)
  
  dxy <- (rbind(grad_y[3:res, ], grad_y[res, ]) -
            rbind(grad_y[1, ], grad_y[1:(res - 2), ])) / (2 * dx)
  
  
  plan(multisession)
  
  all_manifolds <- future_lapply(1:6, function(j)
    determine_manifolds(j), future.seed = TRUE)
  
  manifolds_df_temp <- do.call(rbind, all_manifolds)
  manifolds_df_temp$freq <- freqs[fr]
  
  manifolds_df <- rbind(manifolds_df, manifolds_df_temp)
}


restricted_df <- subset(manifolds_df, x >= 2 & x <= 10 &
                          y >= 2 & y <= 10)

restricted_df <- filter(manifolds_df, x >= 2 & x <= 10 &
                          y >= 2 & y <= 10)


freq_plotted <- 0.1

ggplot(filter(noise_df_all, freq == freq_plotted), aes(x = x, y = y)) +
  
  # Background: Perlin noise (continuous fill)
  geom_raster(aes(fill = (z + 1) / 2)) +
  scale_fill_viridis(
    name = "Fitness",
    option = "viridis",
    direction = 1,
  ) +
  
  geom_segment(
    data = filter(final_results, freq == freq_plotted),
    aes(
      x = x1,
      y = x2,
      xend = x1_final,
      yend = x2_final
    ),
    arrow = arrow(length = unit(0.05, "cm")),
    color = "orange",
    linewidth = 0.1,
    inherit.aes = FALSE
    
  ) +
  
  geom_point(
    data = filter(final_results, freq == freq_plotted),
    aes(x = x1_final, y = x2_final),
    size = 1,
    shape = 4,
    color = "red",
    inherit.aes = FALSE
  ) +
  
  new_scale_fill() +
  geom_point(
    data = filter(processed_results, freq == freq_plotted),
    aes(x = x1, y = x2, color = n),
    size = 0.2,
    inherit.aes = FALSE
  ) +
  scale_colour_gradient(low = "white", high = "black") +
  geom_tile(data = filter(master_border_df, freq == freq_plotted), aes(x = x1, y = x2), fill = "white") +
  geom_path(
    data = filter(restricted_df, freq == freq_plotted),
    aes(x, y, group = branch_id),
    color = "black",
    linewidth = 0.2
  ) +
  coord_equal(xlim = c(0, 11.5),
              ylim = c(0, 11.5),
              clip = "on") +
  
  facet_wrap( ~ motif, labeller = labeller(
    motif = function(x)
      paste("Motif", x)
  )) +
  theme_minimal() +
  labs(
    title = "",
    color = "Max freq.",
    x = expression(x[1]),
    y = expression(x[2])
  )

ggsave("figS1.png", width = 10, height = 7)

freq_plotted <- 0.5

ggplot(filter(noise_df_all, freq == freq_plotted), aes(x = x, y = y)) +
  
  # Background: Perlin noise (continuous fill)
  geom_raster(aes(fill = (z + 1) / 2)) +
  scale_fill_viridis(
    name = "Fitness",
    option = "viridis",
    direction = 1,
  ) +
  
  geom_segment(
    data = filter(final_results, freq == freq_plotted),
    aes(
      x = x1,
      y = x2,
      xend = x1_final,
      yend = x2_final
    ),
    arrow = arrow(length = unit(0.05, "cm")),
    color = "orange",
    linewidth = 0.1,
    inherit.aes = FALSE
    
  ) +
  
  geom_point(
    data = filter(final_results, freq == freq_plotted),
    aes(x = x1_final, y = x2_final),
    size = 1,
    shape = 4,
    color = "red",
    inherit.aes = FALSE
  ) +
  
  new_scale_fill() +
  geom_point(
    data = filter(processed_results, freq == freq_plotted),
    aes(x = x1, y = x2, color = n),
    size = 0.2,
    inherit.aes = FALSE
  ) +
  scale_colour_gradient(low = "white", high = "black") +
  geom_tile(data = filter(master_border_df, freq == freq_plotted), aes(x = x1, y = x2), fill = "white") +
  geom_path(
    data = filter(restricted_df, freq == freq_plotted),
    aes(x, y, group = branch_id),
    color = "black",
    linewidth = 0.2
  ) +
  coord_equal(xlim = c(0, 11.5),
              ylim = c(0, 11.5),
              clip = "on") +
  
  facet_wrap( ~ motif, labeller = labeller(
    motif = function(x)
      paste("Motif", x)
  )) +
  theme_minimal() +
  labs(
    title = "",
    color = "Max freq.",
    x = expression(x[1]),
    y = expression(x[2])
  )

ggsave("figS2.png", width = 10, height = 7)



