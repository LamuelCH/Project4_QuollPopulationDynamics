##############################
### Command Line Arguments ###
##############################

#TODO
# You'll need to modift this bit to suit how you control parameters
# on the UQ supercomputer
#TODO

message("\n\n### Command Line Arguments ###\n\n")

args <- commandArgs(trailingOnly = TRUE)

climate_id <- as.numeric(args[1])

harvest_id <- as.numeric(args[2])

replicate_id <- as.numeric(args[3])

init_pop_size_id <- as.numeric(args[4])

survival_transition_id <- as.numeric(args[5])

fecundity_transition_id <- as.numeric(args[6])

carrying_capacity_mult_id <- as.numeric(args[7])

set.seed(28041948 + climate_id + harvest_id + replicate_id + init_pop_size_id + survival_transition_id +
           fecundity_transition_id + carrying_capacity_mult_id)

#####################
### Load Packages ###
#####################

library(tidyverse)
library(terra)
library(raster)
library(steps)

#######################
### Build Scenarios ###
#######################

#TODO
# Change this to suit your scenario parameters
#TODO

## Params

project <- "punim0995"

region <- "CH"

climate_options <- c("access_1_r1_45",
                     "access_1_r1_85",
                     "access_1_r2_45",
                     "access_1_r2_85",
                     "access_3_r1_45",
                     "access_3_r1_85",
                     "access_3_r2_45",
                     "access_3_r2_85")

climate <- climate_options[climate_id]

harvest_options <- c("TH00",
                     "TH19",
                     "TH30")

harvest <- harvest_options[harvest_id]

replicate_options <- sprintf("%0.2d",
                             1:10)

replicate <- replicate_options[replicate_id]

init_pop_size_options <- c(10000, # best estimate via experts
                           5000,  # lower bound (previous project)
                           15000) # upper bound (symmetry pick)

init_pop_size <- init_pop_size_options[init_pop_size_id]

survival_transition_options <- c(1.0,  # Default transition matrix, derived from literature
                                 0.95, # Lower survival/fecundity rates
                                 1.05) # Higher survival/fecundity rates (have checked this does not lead to rates > 1)

survival_transition <- survival_transition_options[survival_transition_id]

fecundity_transition_options <- c(1.0,  # Default transition matrix, derived from literature
                                  0.95, # Lower survival/fecundity rates
                                  1.05) # Higher survival/fecundity rates (have checked this does not lead to rates > 1)

fecundity_transition <- fecundity_transition_options[fecundity_transition_id]

carrying_capacity_mult_options <- c(1.0, # Default
                                    0.8, # Reduce expert estimates 20%
                                    1.2) # Increase expert estimates 20%

carrying_capacity_mult <- carrying_capacity_mult_options[carrying_capacity_mult_id]


#######################
### Load PVA Inputs ###
#######################

#TODO
# For the time being I think your only required input is the occupancy/suitability
# prediction rasters. Maybe others later if we hadd external disturbances?
#TODO

## Occupancy predictions ----

occupancy_stack <- rast(sprintf("/data/gpfs/projects/%s/rfst_2025/output/occupancy_predictions/glider_expert_occupancy_%s_%s_%s_%s.tif",
                                project,
                                region,
                                climate,
                                harvest,
                                replicate))

#----

################################
### Generate Mortality Layer ###
################################

#TODO
# For now I don't think you'll have this to start with. Only if we add external mortality
#TODO

###############################
### Aggregate Spatial Scale ###
###############################

#TODO
# You'll need to pick an aggregation factor that makes sense for the quolls
#TODO

occupancy_agg <- terra::aggregate(occupancy_stack,
                                  fact = 5,
                                  fun = "mean",
                                  na.rm = TRUE)

######################
### PVA Parameters ###
######################

## Year Zero carrying capacity layer

#TODO
# Even though we're going to use a functional relationship between carrying
# capacity and occupancy for the PVAs and it gets defined in steps itself,
# you need to create a layer to seed the initial population. You can use the
# same functional relationship and just apply that function to the yearo zero
# occupancy raster
#TODO

carrying_capacity_agg

#TODO
# Update this to values for the quoll
#TODO

## Glider transition matrix ----

tm_pevo <- matrix(data = c(0.00, 0.00, 0.48,
                           0.50, 0.00, 0.00,
                           0.00, 0.79, 0.81),
                  nrow = 3,
                  ncol = 3,
                  byrow = TRUE,
                  dimnames = list(c('Newborn','Juvenile','Adult'),
                                  c('Newborn','Juvenile','Adult')))

## Modify transition matrix by scenario multiplier ----

tm_pevo[1, ] <- tm_pevo[1, ] * fecundity_transition

tm_pevo[2:3, ] <- tm_pevo[2:3, ] * survival_transition

## Population stable life stage proportions ----

get_stable_states <- function(tm){
  
  result <- abs(
    eigen(tm)$vectors[,1] / base::sum(eigen(tm)$vectors[,1])
  )
  
  return(result)
}

life_stage_proportions <- get_stable_states(tm_pevo)

## Create initial population layers ----

#TODO
# Decide if you want to use a minimum occupancy value for seeding the initial
# population and if so what teh value should be. The 0.2 isn't an arbitrary choice
# in my script, it was a calculated value
#TODO

threshold_occupancy <- ifel(occupancy_agg[[1]] > 0.2, # value taken from previous project
                            occupancy_agg[[1]],
                            0)

threshold_occupancy <- subst(threshold_occupancy,
                             from = 0,
                             to = NA)

threshold_carrying_capacity <- mask(carrying_capacity_agg,
                                    threshold_occupancy)

val_stack <- c(threshold_carrying_capacity,
               threshold_occupancy)

names(val_stack) <- c("carrying_capacity",
                      "suitability")

cells_all <- terra::as.data.frame(val_stack,
                                  row.names = FALSE,
                                  cells = TRUE,
                                  na.rm = TRUE) %>%
  as_tibble() %>%
  filter(carrying_capacity > 0) %>%
  slice_sample(n = nrow(.)) %>%
  rowwise() %>%
  mutate(inclusion_binary = rbinom(1, 1, suitability),
         #TODO
         # Consider if you want to change this proportions
         #TODO
         random_proportion = sample(x = c(0.3, 0.4, 0.5, 0.6),
                                    size = 1)) %>%
  ungroup() %>%
  mutate(counts = ceiling(carrying_capacity * random_proportion * inclusion_binary),
         cumsum = cumsum(counts)) %>%
  filter(cumsum < init_pop_size) %>%
  dplyr::select(cell,
                counts)

values_all <- terra::as.data.frame(threshold_occupancy,
                                   row.names = FALSE,
                                   cells = TRUE,
                                   na.rm = FALSE) %>%
  left_join(cells_all,
            by = "cell") %>%
  mutate(counts = if_else(is.na(counts),
                          0,
                          counts))

ip_all <- setValues(threshold_occupancy,
                    values = values_all$counts)

ip_newborn <- round(ip_all * life_stage_proportions[1])

ip_juvenile <- round(ip_all * life_stage_proportions[2])

ip_adult <- round(ip_all * life_stage_proportions[3])

# sum_test <- sum(ip_newborn,
#                 ip_juvenile,
#                 ip_adult)
# 
# sum(values(sum_test), na.rm = TRUE)

ip_stack <- c(ip_newborn,
              ip_juvenile,
              ip_adult)

ip_stack <- mask(ip_stack,
                 mortality_agg[[1]])

#############################################
### Convert SpatRasters to Rasters/Stacks ###
#############################################

## STEPS hasn't been updated to work with `terra` yet

ip_stack <- stack(ip_stack)

names(ip_stack) <- c("Newborn",
                     "Juvenile",
                     "Adult")

occupancy_agg <- stack(occupancy_agg[[2:51]]) # Don't want year zero layer

names(occupancy_agg) <- sprintf("Year - %s",
                                1:50)

carrying_capacity_agg <- stack(carrying_capacity_agg[[2:51]]) # Don't want year zero layer

names(carrying_capacity_agg) <- sprintf("Year - %s",
                                        1:50)

mortality_agg <- stack(mortality_agg)

names(mortality_agg) <- sprintf("Year - %s",
                                1:50)

#########################################
### Run Population Viability Analysis ###
#########################################

## Carrying capacity function ----

#TODO
# This will need to change to a function based on suitability.
# Look at the steps vignette
#TODO

cc_fun <- function(landscape,
                   timestep){
  
  landscape$carrying_capacity_predictions[[timestep]]
  
}

## Set landscape ----

#TODO
# Modify this to suit your inputs
#TODO

pva_landscape <- landscape(population = ip_stack,
                           suitability = occupancy_agg,
                           carrying_capacity = cc_fun,
                           "carrying_capacity_predictions" = carrying_capacity_agg,
                           "mortality" = mortality_agg)

## Dispersal kernel ----

#TODO
# Identify quoll dispersal limit
# Identify your proportions of life stages dispersing
#TODO

max_dispersal <- 4000 # Taken from previous project

pva_dispersal <- kernel_dispersal(dispersal_kernel = exponential_dispersal_kernel(distance_decay = max_dispersal / 2),
                                  max_distance = max_dispersal,
                                  arrival_probability = "both",
                                  dispersal_proportion = set_proportion_dispersing(proportions = c(1, 0.2, 0.0)))

## Growth ----

#TODO
# For now you should probably leave this as is, but you could modify the 
# amount of stochasticity if you wanted to
#TODO

pva_growth <- growth(transition_matrix = tm_pevo,
                     global_stochasticity = 0.05) #TODO Could add function to modify TM by suitability

## Population dynamics ----

#TODO
# Should only need to remove the modification part of this since we don't have external
# mortality events
#TODO

pva_population_dynamics <- population_dynamics(change = pva_growth,
                                               dispersal = pva_dispersal,
                                               modification = mortality(mortality_layer = "mortality"))

## Simulation ----

#TODO
# For now I think you'll only need to increase the number of timesteps
# Can increase the amount of replicates later if they don't take too long to run
#TODO

pva_simulation <- simulation(landscape = pva_landscape,
                             population_dynamics = pva_population_dynamics,
                             demo_stochasticity = "full",
                             timesteps = 50,
                             replicates = 100,
                             verbose = TRUE)

#####################
### Write To File ###
#####################

#TODO
# Change your filepaths
#TODO

saveRDS(pva_simulation,
        sprintf("/data/gpfs/projects/%s/rfst_2025/output/PVA/glider_pva_%s_%s_%s_%s_IP%s_ST%s_FT%s_CCM_%s.rds",
                project,
                region,
                climate,
                harvest,
                replicate,
                init_pop_size,
                gsub(x = survival_transition,
                     pattern = "\\.",
                     replacement = ""),
                gsub(x = fecundity_transition,
                     pattern = "\\.",
                     replacement = ""),
                gsub(x = carrying_capacity_mult,
                     pattern = "\\.",
                     replacement = "")))

saveRDS(steps:::get_pop_simulation(pva_simulation),
        sprintf("/data/gpfs/projects/%s/rfst_2025/output/PVA/glider_pva_%s_%s_%s_%s_IP%s_ST%s_FT%s_CCM_%s_population_simulation.rds",
                project,
                region,
                climate,
                harvest,
                replicate,
                init_pop_size,
                gsub(x = survival_transition,
                     pattern = "\\.",
                     replacement = ""),
                gsub(x = fecundity_transition,
                     pattern = "\\.",
                     replacement = ""),
                gsub(x = carrying_capacity_mult,
                     pattern = "\\.",
                     replacement = "")))
