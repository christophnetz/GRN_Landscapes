################################################################################################
###   Script for Figure 6: Populations with similar M-matrices diverge to different optima   ###
################################################################################################

'# 
We here show how the change in the genotype-phenotype map during evolution 
 can lead populations to diverge to different optima, even if the M-matrices
 at the origin are nearly identical. For this purpose, we initialize two populations 
 with motifs 1 and and 5 at the top left of phenotype space. 
 Because we want evolution to span a considerable range of phenotype space 
 over which the M-matrix can change, and still want adjacent local optima that 
 allow for evolutionary divergence, we create an adaptive landscape that 
 combines two layers of perlin noise. Along the trajectory, we calculate G-matrices using 
 parent-offspring regression
'#

library(tidyverse)
library(deSolve)
library(Rlab)
library(gtools)
library(ambient)
library(future)
library(future.apply)
library(rootSolve)
library(ellipse)
library(grid)
library(gtable)
library(cowplot)
library(patchwork)


### Equilibrium states of gene regulatory motifs 1-6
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
  x1 <- (2 * th * a1 * sqrt(g)) / ((-a1 + th * g) * sqrt(g) + sqrt(4 * a1 * a2 * g + ((a1 + th * g)^2) * g))
  x2 <- (-(a1 + th * g) * sqrt(g) + sqrt(4 * a1 * a2 * g + ((a1 + th * g)^2) * g)) / (2 * g * sqrt(g))
  
  return(c(x1, x2))
}

motif_4 <- function(a1, a2, g = 1, th = 5) {
  x1 <- ( a1 - a2 - g * th + sqrt(4 * a1 * g * th + (a1 - a2 - g * th)^2)) / (2 * g)
  x2 <- (-a1 + a2 - g * th + sqrt(4 * a1 * g * th + (a1 - a2 - g * th)^2)) / (2 * g)
  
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

### Genotypes for equilibrium states of gene regulatory motifs 1-6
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


### Jacobians

J1 <- function(x1, x2, g = 1, th = 5) {
  a1 <- g * x1
  a2 <- (g * x2 * (th + x1)) / (x1)
  
  return(matrix(c(1 / g, a2 * th / (g * (
    a1 + th
  )^2), 0, a1 / (g * (
    th + a1
  ))), nrow = 2))
}

J2 <- function(x1, x2, g = 1, th = 5) {
  a1 <- g * x1
  a2 <- (g * x2) / (1 - (x1 / (th + x1)))
  
  x1 <- a1 / g
  x2 <- (a2 * (1 - ((a1 / g) / (th + ((a1) / (g)
  ))))) / (g)
  
  
  return(matrix(c(1 / g, -a2 * th / (a1 + g * th)^2, 0, (1 - ((a1 / g) /
                                                                (th + ((a1) / (g)))
  )) / (g)), nrow = 2))
}

J3 <- function(x1, x2, g = 1, th = 5) {
  a1 <- (g * x1) / (1 - ((x2) / (th + x2)))
  a2 <- (g * x2 * (th + x1)) / (x1)
  
  return(matrix(c((th * (a1 + 2 * a2 + g * th + sqrt(
    4 * a1 * a2 + (a1 + g * th)^2
  ))) / (2 * (a2 + g * th) * sqrt(4 * a1 * a2 + (a1 + g * th)^2)),
  ((a1 + 2 * a2 + g * th) / sqrt(4 * a1 * a2 + (a1 + g * th)^2) -
     1) / (2 * g),-(4 * a1^2 * th) / (sqrt(4 * a1 * a2 + (a1 + g * th)^2) * (-a1 +
                                                                               g * th + sqrt(
                                                                                 4 * a1 * a2 + (a1 + g * th)^2
                                                                               ))^2),
  a1 / (g * sqrt(4 * a1 * a2 + (a1 + g * th)^2))
  ), nrow = 2))
}

J4 <- function(x1, x2, g = 1, th = 5) {
  a1 <- (g * x1 * (th + x2)) / (th)
  a2 <- (g * x2 * (th + x1)) / (th)
  
  return(matrix(c(
    (1 + (a1 - a2 + g * th) / (sqrt(
      4 * a1 * g * th + (-a1 + a2 + g * th)^2
    ))) / (2 * g),
    (-1 + (a1 - a2 + g * th) / (sqrt(
      4 * a1 * g * th + (-a1 + a2 + g * th)^2
    ))) / (2 * g),
    (-1 + (-a1 + a2 + g * th) / (sqrt(
      4 * a1 * g * th + (-a1 + a2 + g * th)^2
    ))) / (2 * g),
    (1 + (-a1 + a2 + g * th) / (sqrt(
      4 * a1 * g * th + (-a1 + a2 + g * th)^2
    ))) / (2 * g)
  ), nrow = 2))
}

J5 <- function(x1, x2, g = 1, th = 5) {
  a1 <- (g * x1 * (th + x2)) / (x2)
  a2 <- (g * x2 * (th + x1)) / (x1)
  
  return(matrix(c(
    a2 / (g * (a2 + th)), (th * (a2 + th)) / (g * (a1 + th)^2), (th * (a1 + th)) /
      (g * (a2 + th)^2), a1 / (g * (a1 + th))
  ), nrow = 2))
}

J6 <- function(x1, x2, g = 1, th = 5) {
  a1 <- x1 * g
  a2 <- x2 * g
  
  return(matrix(c(1 / g, 0, 0, 1 / g), nrow = 2))
}

J_matrix <- list(
  J1  = J1,
  J2  = J2,
  J3  = J3,
  J4  = J4,
  J5  = J5,
  J6  = J6
)

### Determine local maxima of an adaptive landscape
find_local_maxima <- function(z, x, y) {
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
pop_size = 10000  # Population size, increased from default for more stable G-matrices
G <- 2000         # Number of generations
mut_rate <- 0.05  # Mutation rate
mut_dist <- 0.05  # Mutations standard deviation

Sigma <- mut_rate * matrix(c(2 * mut_dist, 0, 0, 2 * mut_dist), nrow = 2)

motifs <- c(1, 5)
nr_motifs <- length(motifs)

replicates <- 1
interval <- 10
samples_per_run <- G / interval
length_df1 <- G * replicates * nr_motifs
length_df2 <- samples_per_run * replicates * nr_motifs
results <- data.frame(
  motif   = numeric(length_df1),
  rep     = numeric(length_df1),
  time    = numeric(length_df1),
  mean_x1 = numeric(length_df1),
  mean_x2 = numeric(length_df1)
)

results2 <- data.frame(
  motif   = numeric(length_df2),
  rep     = numeric(length_df2),
  time    = numeric(length_df2),
  mean_x1 = numeric(length_df2),
  mean_x2 = numeric(length_df2),
  Gvar1   = numeric(length_df2),
  Gvar2   = numeric(length_df2),
  Gcov    = numeric(length_df2)
)



### Fitness function 
fitness_fun <- function(a, b, beta = 100) {
  ea <- exp(beta * a)
  eb <- exp(beta * b)
  
  (ea * a + eb * b) / (ea + eb)
}


# Loop over gene regulatory motifs
for (m in motifs) {
  print(m)
  
  for (rep in 1:replicates) {
    print(rep)
    
    # Determine genotype from phenotypic origin, evenly split across two alleles per locus
    genotype <- rep(motifsPtoG[[m]](1, 4), each = 2) / 2
    
    #Initialize population of diploid individuals, phenotypes
    pop <- matrix(rep(genotype, pop_size),
                  nrow = pop_size,
                  byrow = TRUE)
    phenotypes <- replicate(pop_size, c(1, 4), simplify = FALSE)
    
    # Read out initial fitness from adaptive landscape
    fitness <-   rep(fitness_fun(((
      gen_perlin(
        x = 1 - 0,
        y = 4 + 1,
        frequency = 0.05,
        seed = 44
      ) + 1
    ) / 2)^2, ((
      gen_perlin(
        x = 1 -1,
        y = 4 + 0,
        frequency = 0.05,
        seed = 44
      ) + 1
    ) / 2)^2), pop_size)
    
    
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
      pop[cbind(ind, loc)] <- pmax(0.0, pop[cbind(ind, loc)] + rnorm(length(ind), mean = 0, sd = mut_dist)) #Add mutations
      
      # Map regulatory parameters through GRN to phenotypes
      phenotypes <- Map(motifsGtoP[[m]], pop[, 1] + pop[, 2], pop[, 3] + pop[, 4])
      P <- do.call(rbind, phenotypes)
      
      # Determine fitness
      a <- ((gen_perlin(
        P[, 1] - 0, P[, 2] + 1, frequency = 0.05, seed = 44
      ) + 1) / 2)^2
      b <- ((gen_perlin(
        P[, 1] -1, P[, 2] - 0, frequency = 0.05, seed = 44
      ) + 1) / 2)^2
      fitness <- fitness_fun(a, b)
      
      output_data <- as.data.frame(do.call(rbind, phenotypes))
      names(output_data) <- c("x1", "x2")
      
      results[(G) * (rep - 1) + (G) * (replicates) * (which(motifs==m) - 1) + g, ] <- c(
        m,
        rep,
        g,
        mean(output_data$x1),
        mean(output_data$x2)
      )
      
      if (g %% interval == 0) {
        # Parent-offspring regression to determine G-matrix
        # random mating, no mutation 
        #sample parents in a lottery
        m_inds <- sample(
          1:(pop_size / 2),
          size = pop_size,
          replace = TRUE
        )
        
        f_inds <- sample((pop_size / 2):pop_size,
                         size = pop_size,
                         replace = TRUE
        )
        
        
        parents <- cbind(m_inds, f_inds)
        
        mean_parent <- (do.call(rbind, phenotypes[m_inds]) +  do.call(rbind, phenotypes[f_inds]))/2
        
        pop_test <- cbind(pop[cbind(parents[, 1], sample(1:2, nrow(pop), TRUE))], pop[cbind(parents[, 2], sample(1:2, nrow(pop), TRUE))], pop[cbind(parents[, 1], sample(3:4, nrow(pop), TRUE))], pop[cbind(parents[, 2], sample(3:4, nrow(pop), TRUE))])
        
        offspring_phenotypes <- do.call(rbind, Map(motifsGtoP[[m]], pop_test[, 1] + pop_test[, 2], pop_test[, 3] + pop_test[, 4]))
        
        df <- as.data.frame(cbind(mean_parent, offspring_phenotypes))
        colnames(df) <- c("mp_trait1", "mp_trait2", "off_trait1", "off_trait2")
        
        fit <- lm(cbind(off_trait1, off_trait2) ~ mp_trait1  + mp_trait2,
                  data = df)
        
        B <- t(coef(fit)[-1, ])
        
        P <- cov(mean_parent)
        G_m <- 2 * B %*% P
        
        results2[samples_per_run * (rep - 1) + samples_per_run * (replicates) * (which(motifs==m) - 1) + floor(g/interval), ] <- c(
          m,
          rep,
          g,
          mean(output_data$x1),
          mean(output_data$x2),
          G_m[1,1],
          G_m[2,2],
          G_m[1,2]
        )
      }
    }
  }
}


###
# Plot trajectories and G-matrices

# Plot A
res <- 500
x_coords <- seq(0, 15, length.out = res)
y_coords <- seq(0, 15, length.out = res)


noise_matrix <- fitness_fun(
  ((outer(x_coords, y_coords, function(x, y) {
    gen_perlin(x - 0, y + 1.0, frequency = 0.05, seed = 44)
  }) + 1) / 2)^2, 
  ((outer(x_coords, y_coords, function(x, y) {
    gen_perlin(x - 1, y + 0.0, frequency = 0.05, seed = 44)
  }) + 1) / 2)^2)

noise_df <- expand.grid(x = x_coords, y = y_coords)
noise_df$z <- as.vector(noise_matrix)

maxima <- find_local_maxima(noise_matrix, x_coords, y_coords)

dx <- diff(x_coords)[1]
dy <- diff(y_coords)[1]

# Gradient components
dz_dx <- (noise_matrix[, c(2:res, res)] - noise_matrix[, c(1, 1:(res - 1))]) / (2 * dx)
dz_dy <- (noise_matrix[c(2:res, res), ] - noise_matrix[c(1, 1:(res - 1)), ]) / (2 * dy)


coord_to_index <- function(x, y) {
  ix <- which.min(abs(x_coords - x))
  iy <- which.min(abs(y_coords - y))
  c(ix, iy)
}

# Function to calculate path of steepest ascent
steepest_ascent <- function(x0,
                            y0,
                            step_size = 0.01,
                            n_steps = 2000) {
  path <- matrix(NA, n_steps, 2)
  path[1, ] <- c(x0, y0)
  
  for (i in 2:n_steps) {
    idx <- coord_to_index(path[i - 1, 1], path[i - 1, 2])
    ix <- idx[1]
    iy <- idx[2]
    
    gx <- dz_dx[iy, ix]
    gy <- dz_dy[iy, ix]
    
    grad_norm <- sqrt(gx^2 + gy^2)
    if (grad_norm == 0)
      break
    
    # Move uphill
    path[i, 1] <- path[i - 1, 1] + step_size * gx / grad_norm
    path[i, 2] <- path[i - 1, 2] + step_size * gy / grad_norm
  }
  
  path_df <- as.data.frame(path)
  colnames(path_df) <- c("x", "y")
  path_df
}

# Calculate path of steepest ascent
ascent_path <- steepest_ascent(4, 1)

### Plotting settings
xlims <- c(0, 10)
ylims <- c(3, 11)

common_theme <- theme_minimal() +
  theme(
    strip.text = element_text(),
    strip.background = element_blank(),
    legend.position = "none",
    panel.spacing.x = unit(3, "mm"),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5)
  )

# Plot A
p_A <- ggplot(noise_df, aes(x = x, y = y, fill = z)) +
  geom_raster() +
  geom_point(
    data = results, 
    aes(x = mean_x1, y = mean_x2, colour = time),
    size = 0.5,
    inherit.aes = FALSE
  ) +
  geom_path(
    data = ascent_path,
    aes(x = y, y = x),
    color = "red",
    linewidth = 1,
    inherit.aes = FALSE
  ) +
  annotate(
    "point",
    x = maxima$x[1:2],
    y = maxima$y[1:2],
    shape = 4,
    size = 0.75,
    stroke = 0.75,
    colour = "red"
  ) +
  scale_fill_viridis_c() +
  scale_x_continuous(limits = xlims, expand = c(0, 0), labels = scales::label_number(accuracy = 1)) +
  scale_y_continuous(limits = ylims, expand = c(0, 0)) +
  facet_wrap(~ motif,
             labeller = labeller(
               motif = function(x)
                 paste("Motif", x)
             ),
             scales = "fixed") +
  coord_equal() +
  labs(x = expression("Phenotype" ~ x[1]), y = expression("Phenotype" ~ x[2])) +
  common_theme + labs(tag = "A")


# Plot B
cov_ellipse <- function(mu, Sigma, level = 0.95, n = 100) {
  r <- sqrt(qchisq(level, df = 2))
  theta <- seq(0, 2 * pi, length.out = n)
  circle <- cbind(cos(theta), sin(theta))
  
  ell <- r * circle %*% chol(Sigma)
  tibble(x = ell[, 1] + mu[1], y = ell[, 2] + mu[2])
}


G_matrices <- results2 %>%
  rowwise() %>%
  mutate(ellipse = list({
    G_matrix <- matrix(c(Gvar1, Gcov, Gcov, Gvar2),
                       nrow = 2,
                       byrow = TRUE)
    
    if (any(eigen(G_matrix, symmetric = TRUE)$values <= 0)) {
      return(NULL)
    }
    
    cov_ellipse(mu = c(mean_x1, mean_x2), Sigma = 2*G_matrix)
  })) %>%
  unnest(ellipse)



data_for_M <- results %>%
  filter(time %% interval == 0 | time == 1) %>%
  group_by(motif, rep, time) %>%
  summarise(x1 = first(mean_x1),
            x2 = first(mean_x2),
            .groups = "drop")

mat_to_ellipse <- function(M, centre, level = 0.95) {
  e <- as.data.frame(ellipse(M, centre = centre, level = level))
  colnames(e) <- c("ex", "ey")
  e
}

calculate_M_ellipses_df <- function(data, Sigma, level = 0.95) {
  data %>%
    mutate(ellipse = pmap(list(motif, x1, x2), function(j, x, y) {
      J_fun <- J_matrix[[j]]
      M <- J_fun(x, y, th = 5) %*% (Sigma) %*% t(J_fun(x, y, th = 5))
      
      if (any(is.na(M)) ||
          any(eigen(M, symmetric = TRUE)$values <= 0)) {
        return(NULL)
      }
      
      mat_to_ellipse(M, centre = c(x, y), level)
    })) %>%
    unnest(ellipse, keep_empty = TRUE)
}

M_matrices <- calculate_M_ellipses_df(data_for_M, 2*Sigma)

p_B <- ggplot(results,
              aes(mean_x1, mean_x2, group = rep)) +
  geom_path(linewidth = 0.3) +
  geom_path(
    data = filter(M_matrices, time %% 50 == 0 | time == 1),
    aes(ex, ey, group = interaction(rep, time)),
    colour = "#00BFC4",
    alpha = 0.5,
    inherit.aes = FALSE
  ) +
  geom_path(
    data = filter(G_matrices, time %% 50 == 0 | time == 1),
    aes(x, y, group = interaction(rep, time)),
    colour = "#F8766D",
    alpha = 0.5,
    inherit.aes = FALSE
  ) +
  annotate(
    "point",
    x = maxima$x[1:2],
    y = maxima$y[1:2],
    shape = 4,
    size = 0.75,
    stroke = 0.75,
    colour = "red"
  ) +
  scale_x_continuous(limits = xlims, expand = c(0, 0), labels = scales::label_number(accuracy = 1)) +
  scale_y_continuous(limits = ylims, expand = c(0, 0)) +
  facet_wrap(~ motif,
             labeller = labeller(
               motif = function(x)
                 ""
             ),
             scales = "fixed") +
  coord_equal() +
  labs(x = expression("Phenotype" ~ x[1]), y = expression("Phenotype" ~ x[2])) +
  common_theme + labs(tag = "B")


### M and G-matrix statistics

matrix_results <- results2  %>%
  rowwise() %>%
  mutate(
    # M-matrix
    Mvar1 = (J_matrix[[motif]](mean_x1, mean_x2, th = 5) %*% (Sigma) %*% t(J_matrix[[motif]](
      mean_x1, mean_x2, th = 5
    )))[1, 1],
    Mvar2 = (J_matrix[[motif]](mean_x1, mean_x2, th = 5) %*% (Sigma) %*% t(J_matrix[[motif]](
      mean_x1, mean_x2, th = 5
    )))[2, 2],
    Mcov = (J_matrix[[motif]](mean_x1, mean_x2, th = 5) %*% (Sigma) %*% t(J_matrix[[motif]](
      mean_x1, mean_x2, th = 5
    )))[1, 2],
    
    # Eccentricities
    M_ecc = sqrt(1 - ((
      Mvar1 + Mvar2 - sqrt((Mvar1 - Mvar2)^2 + 4 * Mcov^2)
    ) / 2) /
      ((
        Mvar1 + Mvar2 + sqrt((Mvar1 - Mvar2)^2 + 4 * Mcov^2)
      ) / 2)),
    
    G_ecc = sqrt(1 - ((
      Gvar1 + Gvar2 - sqrt((Gvar1 - Gvar2)^2 + 4 * Gcov^2)
    ) / 2) /
      ((
        Gvar1 + Gvar2 + sqrt((Gvar1 - Gvar2)^2 + 4 * Gcov^2)
      ) / 2)),
    
    # Major axis angle
    M_angle = ((0.5 * atan2(2 * Mcov, Mvar1 - Mvar2) * 180 / pi) + 180) %% 180,
    G_angle = (0.5 * atan2(2 * Gcov, Gvar1 - Gvar2) * 180 / pi) + 180 %% 180,
    
    # Angle difference (degrees)
    angle_diff = abs(M_angle - G_angle) * 180 / pi,
    
    # Generalized variance = determinant
    G_gen_var = Gvar1 * Gvar2 - Gcov^2,
    M_gen_var = (Mvar1 * Mvar2 - Mcov^2)
  ) %>%
  ungroup()

my_scale <- scale_color_discrete(name = NULL, labels = c("G-matrix", "M-matrix"))

p_C1 <- ggplot(matrix_results) +
  geom_line(aes(time, G_ecc, colour = "G-matrix")) +
  geom_line(aes(time, M_ecc, colour = "M-matrix")) +
  my_scale +
  facet_wrap(~ motif, labeller = labeller(
    motif = function(x)
      paste("Motif", x)
  )) + ylab("Eccentricity") + theme_minimal() + theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  )


p_C2 <- ggplot(matrix_results) +
  geom_line(aes(time, G_angle, colour = "G-matrix")) +
  geom_line(aes(time, M_angle, colour = "M-matrix")) +
  facet_wrap(~ motif) + labs(y = "Angle", colour = "") +  scale_color_discrete(guide = "none") +
  scale_y_continuous(breaks = c(25, 50, 75),
                     labels = c("25°", "50°", "75°"), limits = c(25, 75)) +
  theme_minimal() + theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  ) + theme(strip.text = element_blank())

p_C3 <- ggplot(matrix_results) +
  geom_line(aes(time, G_gen_var, colour = "G-matrix")) +
  geom_line(aes(time, M_gen_var, colour = "M-matrix")) +
  facet_wrap(~ motif) + labs(x = "Time", y = "Determinant", colour = "") +  scale_color_discrete(guide = "none") +
  theme_minimal() + theme(strip.text = element_blank()) + scale_y_continuous(labels = scales::label_scientific())


### Combining plots
g1 <- ggplotGrob(p_A)
g2 <- ggplotGrob(p_B)

g1$widths  <- unit.pmax(g1$widths, g2$widths)
g2$widths  <- unit.pmax(g1$widths, g2$widths)

g1$heights <- unit.pmax(g1$heights, g2$heights)
g2$heights <- unit.pmax(g1$heights, g2$heights)

combined <- rbind(g1, g2)
left_column <- wrap_elements(full = combined)

p_C1 <- p_C1 + labs(tag = "C")

right_column <- (p_C1 / p_C2 / p_C3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")


combined_patchwork <- (left_column | right_column) +
  plot_layout(widths = c(1.5, 1))

combined_patchwork

ggsave("fig6.png", width = 8.3, height = 4.65, dpi=300)
