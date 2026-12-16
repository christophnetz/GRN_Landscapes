#####################################################################################################
###   Script for Figure 4&5: Developmental bias and adaptive landscapes of different complexity   ###
#####################################################################################################

'# 
We here systematically determine the frequency, with which developmental bias induced by 
gene regulatory motifs affects evolutionary outcomes in dependence of ruggedness.
For this purpose, we let populations with different motifs evolve on a sample of randomly 
generated adaptive landscapes of different ruggedness (fig. 4). For each simulation,
we further determine the alignment of evolutionary divergene and the leading eigenvector
of the M-matrix (fig. 5).
'#

library(tidyverse)
library(deSolve)
library(Rlab)
library(gtools)
library(ambient)
library(future)
library(future.apply)
library(rootSolve)
library(ggpubr)
library(igraph)
library(ggraph)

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

### Determine local maxima of an adaptive landscape
find_local_maxima <- function(z, x, y) {
  nrow_z <- nrow(z)
  ncol_z <- ncol(z)
  
  z_pad <- matrix(-Inf, nrow = nrow_z + 2, ncol = ncol_z + 2)
  z_pad[2:(nrow_z + 1), 2:(ncol_z + 1)] <- z
  
  maxima <- matrix(FALSE, nrow = nrow_z, ncol = ncol_z)
  
  for (i in 2:(nrow_z + 1)) {
    for (j in 2:(ncol_z + 1)) {
      neighborhood <- z_pad[(i-1):(i+1), (j-1):(j+1)]
      maxima[i-1, j-1] <- z_pad[i, j] == max(neighborhood)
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
mut_dist <- 0.2  # Mutations standard deviation; increased from default to highlight the divergence effect
threshold <- 500 # Stopping threshold


# Simulation function
run_rep <- function(m, x1, x2, my_freq, my_seed, maxima_) {
  
  # Determine genotype from phenotypic origin, evenly split across two alleles per locus
  genotype <- rep(motifsPtoG[[m]](x1, x2), each=2)/2
  
  #Initialize population of diploid individuals, phenotypes
  pop <- matrix(rep(genotype, pop_size), nrow = pop_size, byrow = TRUE)
  phenotypes <- replicate(pop_size, c(x1, x2), simplify = FALSE)
  
  # Read out intial fitness from adaptive landscape
  # Offsets 0.5 serve to avoid edge effects on randomly sampled landscapes
  fitness <-   rep((gen_perlin(
    x = x1 + 0.5,
    y = x2 + 0.5,
    frequency = my_freq,
    seed = my_seed
  ) + 1) / 2, pop_size)
  
  
  results <- data.frame(
    x1 = numeric(),
    x2 = numeric(),
    peak_reached = numeric(),
    time    = numeric(),
    mean_X1 = numeric(),
    mean_X2 = numeric()
    
  )
  
  prev_mean_equil <- F
  
  # Generation loop
  for (g in 1:G) {
    
    # Sample parents in a weighted lottery, first half of the population is male, second half is female
    m_inds <- sample(1:(pop_size/2),
                     size = pop_size,
                     replace = TRUE,
                     prob = (fitness[1:(pop_size/2)] - min(fitness) + 0.001))
    
    f_inds <- sample((pop_size/2):pop_size,
                     size = pop_size,
                     replace = TRUE,
                     prob = (fitness[(pop_size/2):pop_size] - min(fitness) + 0.001))
    
    
    parents <- cbind(m_inds, f_inds)
    
    # Create new population
    pop <- cbind(
      pop[cbind(parents[,1], sample(1:2, nrow(pop), TRUE))],
      pop[cbind(parents[,2], sample(1:2, nrow(pop), TRUE))],
      pop[cbind(parents[,1], sample(3:4, nrow(pop), TRUE))],
      pop[cbind(parents[,2], sample(3:4, nrow(pop), TRUE))]
    )
    
    # Mutation
    mutations <- rbern(pop_size * 4, mut_rate/2) # Number of mutations across population
    mut_indices <- which(as.logical(mutations)) - 1
    
    ind <- floor(mut_indices / 4) + 1 # Ind. that is targeted
    loc <- (mut_indices %% 4) + 1     # Allele that is targeted
    
    temp_pop <- pop # Temporary pop to prevent negative phenotypes
    
    pop[cbind(ind, loc)] <- pmax(0.0, pop[cbind(ind, loc)] + rnorm(length(ind), mean = 0, sd = mut_dist)) # Add mutations
    
    # Calculate phenotypes
    phenotypes <- Map(motifsGtoP[[m]], pop[,1] + pop[,2], pop[,3] + pop[,4])
    
    # For motif 5, check if any individuals have negative phenotypes, undo mutations for these
    if(m==5){
      neg_inds <- which(sapply(phenotypes, function(x) any(x < 0)))
      pop[neg_inds, ] <- temp_pop[neg_inds, ]
      phenotypes <- Map(motifsGtoP[[m]], pop[,1] + pop[,2], pop[,3] + pop[,4])
    }
    
    P <- do.call(rbind, phenotypes)
    
    # Determine fitness
    fitness <- ((gen_perlin(P[,1], P[,2], frequency = my_freq, seed = my_seed) + 1) / 2)
    
    
    
    # Check if equilibrium has been reached
    if (g %% 10 == 0) {
      df <- as.data.frame(do.call(rbind, phenotypes))
      names(df) <- c("x1", "x2")
      
      
      condition <-   sapply(seq_len(nrow(maxima_)), function(i) {
        
        dplyr::between(mean(df$x1), maxima_$xmin[i], maxima_$xmax[i]) &
          dplyr::between(mean(df$x2), maxima_$ymin[i], maxima_$ymax[i])
        
      })
      
      mean_equil <- F
      
      if (any(condition)) {
        mean_equil <- T
      }
      
      if(mean_equil & prev_mean_equil){
        results <- bind_rows(results,
                             tibble(
                               x1 = x1, 
                               x2 = x2,
                               peak_reached = first(which(condition)),
                               time    = g,
                               mean_X1 = mean(df$x1),
                               mean_X2 = mean(df$x2)
                             ))
        break
      }
      
      prev_mean_equil <- mean_equil
      
    }
    # Generate output at the end of the simulation
    if (g == G) {
      df <- as.data.frame(do.call(rbind, phenotypes))
      names(df) <- c("x1", "x2")
      
      results <- bind_rows(results,
                           tibble(
                             x1 = x1,
                             x2 = x2,
                             peak_reached = 0,
                             time    = g,
                             mean_X1 = mean(df$x1),
                             mean_X2 = mean(df$x2)
                             
                           ))
    }
  }
  results
}


# Simulation screen
all_results <- list() # Results storage
k <- 1                # Counter
my_frequencies <- c(0.3, 0.6, 1.2, 1.8) # Frequencies to be explored
my_frequencies <- c(0.3, 0.6) # Frequencies to be explored

# Parallel-threaded loop
# (this may take a couple of min., 
#  in case process is interrupted, a session restart may be required to refresh threads)
plan(multisession)  
options(future.rng.onMisuse = "error")

for (freq in my_frequencies) {
  for (lan in 1:20) {
    print(lan)
    
    # Perlin noise generation
    my_seed <- sample(1:10000, 1) # random landscape / seed
    print(my_seed)
    res <- 1000 
    x_coords <- seq(0.5, 30.5, length.out = res) # Shifted grid to avoid lattice effects from perlin noise
    y_coords <- seq(0.5, 30.5, length.out = res)
    noise_matrix <- outer(x_coords, y_coords, function(x, y) {
      gen_perlin(x, y, frequency = freq, seed = my_seed)
    })
    
    # Determine local maxima
    maxima <- find_local_maxima(noise_matrix, x_coords, y_coords)
    
    # Boxes around maxima for stopping condition
    maxima_ <- data.frame(
      xmin = maxima$x - 0.1,
      xmax = maxima$x + 0.1,
      ymin = maxima$y - 0.1,
      ymax = maxima$y + 0.1
    )
    
    # Grid screen
    targets1 <- rep(seq(2, 10, length.out= 9), 9) #41
    targets2 <- rep(seq(2, 10, length.out= 9), each = 9) #41
    
    # Loop over gene regulatory motifs
    for (m in 1:length(motifsPtoG)) {
      
      df_list <- future_lapply(seq_along(targets1), function(i_)
        run_rep(m, targets1[i_], targets2[i_], freq, my_seed, maxima_), future.seed = TRUE)
      
      results_ <- do.call(rbind, df_list)
      
      results_$motif <- m
      results_$landscape <- lan
      results_$frequency <- freq
      all_results[[k]] <- results_
      k <- k + 1
    }
  }
}
Sys.time()

final_results <- do.call(rbind, all_results)


# Switch from long to wide for motif column
final_results_wide <- final_results %>%
  distinct(frequency, landscape, motif, x1, x2, peak_reached) %>%
  pivot_wider(
    names_from = motif,
    values_from = peak_reached,
    names_prefix = "motif"
  )


# Extract motif col names
motif_cols <- grep("^motif", names(final_results_wide), value = TRUE)

# Calculate proportion of same outcomes per frequency, landscape and pairwise motif comparison
pairwise_by_landscape <- final_results_wide %>%
  group_by(frequency, landscape) %>%
  group_modify(~ {
    map_dfr(
      combn(motif_cols, 2, simplify = FALSE),
      function(cols) {
        m1 <- cols[1]
        m2 <- cols[2]
        
        .x %>%
          filter(!is.na(.data[[m1]]),  .data[[m1]] != 0,
                 !is.na(.data[[m2]]),  .data[[m2]] != 0) %>%
          summarise(
            motif_1 = m1,
            motif_2 = m2,
            n_same  = sum(.data[[m1]] == .data[[m2]]),
            n_total = n(),
            prop_same = n_same / n_total
          )
      }
    )
  }) %>%
  ungroup()

# Plot proportion of identical outcomes of the 5 GRNs compared to motif 6
p1 <- ggplot(filter(pairwise_by_landscape, motif_2 == "motif6" ), aes(x = as.factor(frequency),
                                                                      y = 1 - prop_same,
                                                                      color = motif_1)) +
  geom_point(position = position_dodge(width = 0.5)) +scale_color_discrete(
    name = "",
    labels = c("Motif 1", "Motif 2", "Motif 3", "Motif 4", "Motif 5")
  )+
  labs(x = "Landscape complexity",
       y = "Outcome mismatch with motif 6")+theme_bw()

### Network comparison, star

# Average over frequencies and landscapes
pairwise_results <- pairwise_by_landscape %>%
  group_by(motif_1, motif_2)%>%
  summarise(
    n_same_sum = sum(n_same),
    n_total_sum = sum(n_total),
    prop_same = n_same_sum / n_total_sum
  )


graph <- graph_from_data_frame(
  pairwise_results,
  directed = FALSE,
  vertices = unique(c(pairwise_results$motif_1, pairwise_results$motif_2))
)


layout <- create_layout(graph, layout = "fr")
layout <- layout %>%
  mutate(
    r = sqrt(x^2 + y^2),          # distance from center
    dx = x / r,                   # outward direction (unit vector)
    dy = y / r,
    offset = 0.1,                 # how far to shift outward
    x_label = x + offset * dx,    # node position + outward shift
    y_label = y + offset * dy
  )

# Adjust labels as appropriate
layout$x_label[1] <- layout$x_label[1] + 0.15
layout$y_label[1] <- layout$y_label[1] + 0.1

layout$x_label[2] <- layout$x_label[2] - 0.15
layout$y_label[2] <- layout$y_label[2] - 0.15

layout$x_label[3] <- layout$x_label[3] + 0.05
layout$y_label[3] <- layout$y_label[3] + 0.05

layout$x_label[4] <- layout$x_label[4] - 0.2
layout$y_label[4] <- layout$y_label[4] + 0.3

layout$x_label[5] <- layout$x_label[5] - 0.2
layout$y_label[5] <- layout$y_label[5] + 0.05

layout$x_label[6] <- layout$x_label[6] - 0.05
layout$y_label[6] <- layout$y_label[6] - 0.05


p2 <- ggraph(layout) +
  geom_edge_link(aes(width = prop_same, alpha = prop_same)) +
  geom_node_point(size = 5) +
  geom_text(aes(x = x_label, y = y_label, label = recode(name,
                                                         "motif1" = "Motif 1",
                                                         "motif2" = "Motif 2",
                                                         "motif3" = "Motif 3",
                                                         "motif4" = "Motif 4",
                                                         "motif5" = "Motif 5",
                                                         "motif6" = "Motif 6")),
            size = 4) +
  scale_edge_width(range = c(0.5, 3), name = "Same outcomes") +
  scale_edge_alpha(range = c(0.3, 1),
                   name = "Same outcomes") +
  theme_void() +coord_equal()+
  labs(title = "")+coord_cartesian(clip = "off")+
  theme(
    plot.margin = margin(20, 40, 20, 40)
  )

ggarrange(p1, p2, labels = c("A", "B"), widths = c(1.2,1))

ggsave("fig4.png", width = 11, height = 5, bg = "white", dpi = 600)


### Figure 5

# Jacobians
J1 <- function(x1, x2, g = 1, th = 5) {
  
  a1 <- g*x1
  a2 <- (g*x2*(th+x1))/(x1)
  
  return(matrix(c(
    1/g,
    a2 * th / (g * (a1 + th)^2), 
    0, 
    a1/(g*(th + a1))
  ), nrow = 2))
}

J2 <- function(x1, x2, g = 1, th = 5) {
  
  a1 <- g*x1
  a2 <- (g*x2)/(1-(x1/(th+x1)))
  
  x1 <- a1/g
  x2 <- (a2*(1-((a1/g)/(th+((a1)/(g))))))/(g)
  
  
  return(matrix(c(
    1/g, 
    - a2 * th/(a1 + g * th)^2, 
    0, 
    (1-((a1/g)/(th+((a1)/(g)))))/(g)
  ), nrow = 2))
}

J3 <- function(x1, x2, g = 1, th = 5) {
  
  a1 <- (g*x1)/(1-((x2)/(th+x2)))
  a2 <- (g*x2*(th+x1))/(x1)
  
  return(matrix(c((th*(a1 + 2*a2+g*th + sqrt(4 * a1 * a2 +(a1+g*th)^2)))/(2*(a2 + g * th)*sqrt(4 * a1 * a2 + (a1 + g * th)^2)), 
                  ((a1 + 2 * a2 + g * th)/sqrt(4 * a1 * a2 + (a1 + g * th)^2) -1)/(2*g), 
                  -(4 * a1^2 * th)/(sqrt(4 * a1 * a2 + (a1 + g * th)^2)*(-a1+g * th + sqrt(4 * a1 * a2 + (a1 + g * th)^2))^2), 
                  a1/(g * sqrt(4 * a1 * a2 + (a1 + g * th)^2))), nrow = 2))
}

J4 <- function(x1, x2, g = 1, th = 5) {
  
  a1 <- (g*x1*(th+x2))/(th)
  a2 <- (g*x2*(th+x1))/(th)
  
  return(matrix(c(
    (1+(a1 - a2 + g * th)/(sqrt(4 * a1 * g * th + (-a1 + a2 + g * th)^2)))/(2*g), 
    (-1+(a1 - a2 + g * th)/(sqrt(4 * a1 * g * th + (-a1 + a2 + g * th)^2)))/(2*g), 
    (-1+(-a1 + a2 + g * th)/(sqrt(4 * a1 * g * th + (-a1 + a2 + g * th)^2)))/(2*g), 
    (1+(-a1 + a2 + g * th)/(sqrt(4 * a1 * g * th + (-a1 + a2 + g * th)^2)))/(2*g)
  ), nrow = 2))
}

J5 <- function(x1, x2, g = 1, th = 5) {
  
  a1 <- (g*x1*(th+x2))/(x2)
  a2 <- (g*x2*(th+x1))/(x1)
  
  return(matrix(c(
    a2/(g*(a2 + th)), 
    (th*(a2 + th))/(g*(a1 + th)^2), 
    (th*(a1 + th))/(g*(a2 + th)^2), 
    a1/(g * (a1 + th))
  ), nrow = 2))
}

J6 <- function(x1, x2, g = 1, th = 5) {
  
  a1 <- x1*g
  a2 <- x2*g
  
  return(matrix(c(1/g, 0, 0, 1/g), nrow = 2))
}


J_matrix <- list(
  J1  = J1,
  J2  = J2,
  J3  = J3,
  J4  = J4,
  J5  = J5,
  J6  = J6
)


# M-matrix calculation
Sigma <- matrix(c(2 * mut_dist, 0, 0, 2 * mut_dist), nrow = 2)

M_fun <- function(motif, x1, x2){
  
  J_matrix[[motif]](x1,x2) %*% Sigma %*% t(J_matrix[[motif]](x1,x2))
  
}

final_results <- final_results %>%
  mutate(
    div_x1= (mean_X1 - x1),
    div_x2= (mean_X2 - x2)
  )

# Angles
df_angle <- final_results %>%
  rowwise() %>%
  mutate(
    angle = {
      eig = eigen(M_fun(motif, mean_X1, mean_X2))
      vec1 = eig$vectors[, which.max(abs(eig$values))]
      
      v2 = c(div_x1, div_x2)
      
      cos_theta = sum(vec1 * v2) / (sqrt(sum(vec1^2)) * sqrt(sum(v2^2)))
      
      acos(abs(cos_theta))
    },
    angle_norm = (angle / (pi / 2) ) * 90
  ) %>%
  ungroup() %>%
  dplyr::select(motif, x1, x2, angle, angle_norm, frequency, landscape)


ggplot(df_angle, aes(x = as.factor(frequency),
                     y = angle_norm,
                     fill = as.factor(motif))) +
  geom_boxplot(aes(group = interaction(frequency, motif)),
               position = position_dodge(width = 0.8)) +
  scale_y_continuous(
    breaks = c(0, 15, 30, 45, 60, 75, 90),
    labels = c("0°", "15°","30°","45°", "60°","75°", "90°")
  )+geom_hline(yintercept = 45, colour="red",linetype = "dashed")+
  labs(x = "Landscape complexity",
       y = expression("Angle between divergence and" ~ M[max]),
       fill = "Motif") +
  ggtitle("")+theme_bw()



ggsave("fig5.png", width = 8, height = 5,  bg = "white", dpi = 600)


