##############################
### Command Line Arguments ###
##############################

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

.libPaths("/home/davidpw/R/lib/4.5")

library(tidyverse)
library(terra)
library(raster)
library(steps)

#######################
### Build Scenarios ###
#######################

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

ref_layer <- rast(sprintf("processed_inputs/mapcode_%s.tif",
                          region))

ref_layer <- subst(ref_layer,
                   from = 0,
                   to = NA)

## Fire history ----

fire_stack <- rast(sprintf("/data/gpfs/projects/%s/rfst_2025/output/burn_severity/burn_severity_%s_%s_%s_%s.tif",
                           project,
                           region,
                           climate,
                           harvest,
                           replicate))

## Harvest history ----

harvest_stack <- rast(sprintf("/data/gpfs/projects/%s/rfst_2025/output/harvests/harvests_%s_%s_%s_%s.tif",
                              project,
                              region,
                              climate,
                              harvest,
                              replicate))

## Carrying capacity predictions ----

carrying_capacity_stack <- rast(sprintf("/data/gpfs/projects/%s/rfst_2025/output/carrying_capacity_predictions/glider_carrying_capacity_%s_%s_%s_%s.tif",
                                        project,
                                        region,
                                        climate,
                                        harvest,
                                        replicate))

## Occupancy predictions ----

occupancy_stack <- rast(sprintf("/data/gpfs/projects/%s/rfst_2025/output/occupancy_predictions/glider_expert_occupancy_%s_%s_%s_%s.tif",
                                project,
                                region,
                                climate,
                                harvest,
                                replicate))

## Dynamic hollows ----

hollow_stack <- rast(sprintf("/data/gpfs/projects/%s/rfst_2025/output/dynamic_hollows/dynamic_hollows_%s_%s_%s_%s.tif",
                                project,
                                region,
                                climate,
                                harvest,
                                replicate))

#----

################################
### Generate Mortality Layer ###
################################

## Ecoregion wet/dry classification ----

### Dry = 1
### Wet = 0

wet_dry <- rast(sprintf("processed_inputs/wet_dry_ecogregion_%s.tif",
                        region))

wet_dry <- subst(wet_dry,
                 from = c(0, 1),
                 to = c("wet",
                        "dry"))

## Fire severity to proportion loss ----

### No loss in Severity 1-2
### Severity 3 loss = half Severity 4 loss
### Severity 3/4 loss dependant on wet/dry status
### Severity 5 = total loss

fire_loss <- ifel(wet_dry == "wet",
                  ## Mortality in wet pixels
                  subst(fire_stack,
                        from = c(NA, 1:5),
                        to = c(0, 0, 0, 0.4, 0.8, 1)),
                  ## Mortality in dry pixels
                  subst(fire_stack,
                        from = c(NA, 1:5),
                        to = c(0, 0, 0, 0.25, 0.5, 1)))

## Harvest to proportion loss ----

### 0 = NA
### 1 = No disturbance
### Max (2 or 6) = planned burn
### Everything between 1-Max (non-inclusive) is a harvest

### TH00 and TH19 scenarios have been reversed in LANDIS
### TH00 has become no harvest, TH19 ongoing harvest

### Assumptions: Harvests are clear fell
### Assumptions: Planned burns have no canopy damage so no hollow loss

harvest_loss <- switch(harvest,
                       "TH00" = {
                         
                         subst(harvest_stack,
                               from = c(0, 1, 2),
                               to = c(0, 0, 1))
                         
                       },
                       "TH19" = {
                         
                         subst(harvest_stack,
                               from = c(0, 1, 2, 3, 4, 5, 6),
                               to = c(0, 0, 1, 1, 1, 1, 0))
                         
                       },
                       "TH30" = {
                         
                         subst(harvest_stack,
                               from = c(0, 1, 2, 3, 4, 5, 6),
                               to = c(0, 0, 1, 1, 1, 1, 0))
                         
                       })

## Mortality calculation ----

mortality <- fire_loss + harvest_loss

mortality[mortality > 1] <- 1

mortality <- mask(mortality,
                  ref_layer)

## Cumulative catastrophic disturbance tracker ----

catastrophic_fire <- subst(fire_stack,
                           from = c(NA, 1:5),
                           to = c(rep(0, 5), 1))

catastrophic_harvest <- switch(harvest,
                               "TH00" = {
                                 
                                 subst(harvest_stack,
                                       from = c(0, 1, 2),
                                       to = c(0, 0, 1))
                                 
                               },
                               "TH19" = {
                                 
                                 subst(harvest_stack,
                                       from = c(0, 1, 2, 3, 4, 5, 6),
                                       to = c(0, 0, 1, 1, 1, 1, 0))
                                 
                               },
                               "TH30" = {
                                 
                                 subst(harvest_stack,
                                       from = c(0, 1, 2, 3, 4, 5, 6),
                                       to = c(0, 0, 1, 1, 1, 1, 0))
                                 
                               })

catastrophic_total <- max(catastrophic_fire,
                          catastrophic_harvest)

catastrophic_total_tracker <- app(catastrophic_total,
                                  fun = cummax)

catastrophic_total_modifier <- 1 - catastrophic_total_tracker

## Enforce catastrophic clearance history reduction ----

### Year 0 layers are unaffected
### Year 1-50 layers for predicted suitability and carrying capacity can be reduced
### Reduce to zero any pixels that have been wiped out by disturbance in any preceding year
### Assumption: Pixels that have been wiped out assumed to not recover within 50 years
### Apply this reduction at the 100*100m pixel scale

# occupancy_stack[[2:51]] <- occupancy_stack[[2:51]] * catastrophic_total_modifier
# 
# carrying_capacity_stack[[2:51]] <- carrying_capacity_stack[[2:51]] * catastrophic_total_modifier

## Do this calculation in a loop with garbage control while Spartan memory is acting up

for(i in 1:50){
  
  occupancy_stack[[i + 1]] <- occupancy_stack[[i + 1]] * catastrophic_total_modifier[[i]]
  
  gc()
  
}

for(i in 1:50){
  
  carrying_capacity_stack[[i + 1]] <- carrying_capacity_stack[[i + 1]] * catastrophic_total_modifier[[i]]
  
  gc()
  
}

#----

###############################
### Aggregate Spatial Scale ###
###############################

## Also ensure consistent NA masking

### Hollows ----

hollow_agg <- terra::aggregate(hollow_stack,
                               fact = 5, 
                               fun = "sum",
                               na.rm = TRUE)

hollow_disagg <- terra::disagg(hollow_agg,
                               fact = 5,
                               method = "near")

hollow_disagg <- terra::crop(hollow_disagg,
                             hollow_stack)

## Mortality ----

### Aggregate mortality with a weighted mean calculation based on 
### the proportion of hollows lost rather than pure area loss.
### Calculate the proportion of 500*500m pixel's hollows that occur in
### each 100*100m pixel to create a normalised weight. Then multiply
### fire+harvest mortality by normalised weight, and aggregate by "sum"
### to calculate a weighted mean at the 500*500m scale.

cell_hollow_proportion <- hollow_stack / hollow_disagg

cell_hollow_proportion <- subst(cell_hollow_proportion,
                                from = NA,
                                to = 0)

cell_hollow_proportion <- mask(cell_hollow_proportion,
                               ref_layer)[[1:50]]

mortality_agg <- terra::aggregate(mortality * cell_hollow_proportion, 
                                  fact = 5, #500*500m resolution for PVAs 
                                  fun = "sum", 
                                  na.rm = TRUE)

mortality_agg <- 1 - mortality_agg # despite name this works as survivability in steps

## Occupancy ----

occupancy_stack <- mask(occupancy_stack,
                        ref_layer)

occupancy_stack <- ifel(occupancy_stack >= 0.2,
                        occupancy_stack,
                        0)

occupancy_agg <- terra::aggregate(occupancy_stack,
                                  fact = 5,
                                  fun = "mean",
                                  na.rm = TRUE)

occ_mask <- occupancy_stack >= 0.2

## Carrying Capacity ----

### Mask carrying capacity by occupancy

for(i in 1:50){
  
  carrying_capacity_stack[[i]] <- carrying_capacity_stack[[i]] * occ_mask[[i]]
  
  gc()
  
}

### Multiplier

carrying_capacity_stack <- round(carrying_capacity_stack * carrying_capacity_mult)

### Add zero capacity cells back into layer 

carrying_capacity_stack <- subst(carrying_capacity_stack,
                                 from = NA,
                                 to = 0)

carrying_capacity_stack <- mask(carrying_capacity_stack,
                                ref_layer)

carrying_capacity_stack <- round(carrying_capacity_stack)

carrying_capacity_agg <- terra::aggregate(carrying_capacity_stack,
                                          fact = 5,
                                          fun = "sum", 
                                          na.rm = TRUE)

carrying_capacity_agg <- carrying_capacity_agg / 2 # Halve the capacity to run female-only PVA

#----

######################
### PVA Parameters ###
######################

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

threshold_occupancy <- ifel(occupancy_agg[[1]] > 0.2, # value taken from previous project
                            occupancy_agg[[1]],
                            0)

threshold_occupancy <- subst(threshold_occupancy,
                             from = 0,
                             to = NA)

threshold_carrying_capacity <- mask(carrying_capacity_agg[[1]],
                                    threshold_occupancy)

# cells_all <- spatSample(x = threshold_carrying_capacity,
#                         size = init_pop_size,
#                         method = "weights",
#                         cells = TRUE,
#                         values = TRUE,
#                         replace = TRUE,
#                         as.df = TRUE) %>%
#   as_tibble() %>%
#   group_by(cell) %>%
#   summarise(n = n())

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

cc_fun <- function(landscape,
                   timestep){
  
  landscape$carrying_capacity_predictions[[timestep]]
  
}

## Set landscape ----

pva_landscape <- landscape(population = ip_stack,
                           suitability = occupancy_agg,
                           carrying_capacity = cc_fun,
                           "carrying_capacity_predictions" = carrying_capacity_agg,
                           "mortality" = mortality_agg)

## Dispersal kernel ----

max_dispersal <- 4000 # Taken from previous project

pva_dispersal <- kernel_dispersal(dispersal_kernel = exponential_dispersal_kernel(distance_decay = max_dispersal / 2),
                                  max_distance = max_dispersal,
                                  arrival_probability = "both",
                                  dispersal_proportion = set_proportion_dispersing(proportions = c(1, 0.2, 0.0)))

## Growth ----

pva_growth <- growth(transition_matrix = tm_pevo,
                     global_stochasticity = 0.05) #TODO Could add function to modify TM by suitability

## Population dynamics ----

pva_population_dynamics <- population_dynamics(change = pva_growth,
                                               dispersal = pva_dispersal,
                                               modification = mortality(mortality_layer = "mortality"))

## Simulation ----

pva_simulation <- simulation(landscape = pva_landscape,
                             population_dynamics = pva_population_dynamics,
                             demo_stochasticity = "full",
                             timesteps = 50,
                             replicates = 100,
                             verbose = TRUE)

#####################
### Write To File ###
#####################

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
