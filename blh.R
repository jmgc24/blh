install.packages('rinat')
install.packages('dplyr')
install.packages('sf')
install.packages('tigris')
install.packages('tidyverse')
install.packages('mapview')
install.packages('readxl')
install.packages('ggspatial')
install.packages('lubridate')
install.packages("modEvA")
install.packages("fuzzySim")
install.packages("ggplot2")
install.packages("patchwork")

library(rinat)
library(dplyr)
library(sf)
library(tigris)
library(tidyverse)
library(mapview)
library(readxl)
library(ggspatial)
library(lubridate)
library(modEvA)
library(fuzzySim)
library(ggplot2)
library(patchwork)

#-------------------------------------------------------------- #
#------------------------- 0. Load data -------------------------
#-------------------------------------------------------------- # 

data <- readRDS(data, file = "data.rds")


#-------------------------------------------------------------- #
#------------------------- 1. BLH data -------------------------
#-------------------------------------------------------------- #  

# data for blh count (number of insect per traps)

blh <- read.csv('GPS_BLH_pathogen_2021_2025_CG_clean.csv') %>% # load csv with data
  st_as_sf(coords = c('Longitude', 'Latitude'), crs = 4326) %>% # WGS84
  st_transform(5070) # to Conus Albert, better for the US

blh <- blh %>%
  group_by(Year, LocationName, Region) %>% # each tramp has a specific LocationName (coords) and Region
  summarise(
    n_samples = n(), # number of week sampled
    blh = sum(BLH, na.rm = TRUE), # total of insects in that trap
    .groups = 'drop') %>%
  mutate(blh_per_sample = blh /n_samples) # insects per weekly sampling


#-------------------------------------------------------------- #
#----------------------- 2. Pathogen data ----------------------
#-------------------------------------------------------------- #  

# we load the pathogen counts (number of insects analyzed and how many are positive for each pathogen)
# only working on BLTVA & BCTV (S.citri is not very prevalent)

patho <- read.csv('CWBLH Pathogen Counts 2021-2025.csv')
table(patho$BCTV, useNA = "ifany") # check
# important!! one insect has was tested for BCTV and the value was anotated as 11 (it should be 0 or 1)
patho <- patho %>%
  mutate(BCTV = if_else(BCTV == 11, 1L, BCTV)) # I fix it here
table(patho$BCTV, useNA = "ifany") # check

patho <- patho %>%
  group_by(Year, Region, LocationName) %>%
  summarise(n_tested = n(),  # number of insects analyzed each year, at each trap
            bltva_pos = sum(BLTVA), # number of positive for bltva
            bctv_pos = sum(BCTV), # number of positive for bctv
            co_inf_pos = sum(BLTVA == 1 & BCTV == 1, na.rm = TRUE), # number of coinfected
            .groups = 'drop') %>%
  mutate(bltva_inc = bltva_pos / n_tested, # incidence for bltva
         bctv_inc = bctv_pos / n_tested,
         co_inf_inc = co_inf_pos / n_tested)

# merge blh and patho databases into a single one
blh_patho <- left_join(blh, patho, by = c('Year', 'Region', 'LocationName')) %>% 
  relocate(Year, Region, LocationName, n_samples, blh, blh_per_sample, n_tested, bltva_pos, 
           bctv_pos, co_inf_pos, bltva_inc, bctv_inc, co_inf_inc, geometry) # sort columns

# plot
blh_patho %>%
  mapview(zcol = "blh_per_sample", # number of insects by color 
          cex = "bctv_inc") # incidence of BLTVA by size

mapview(blh_patho, zcol = 'bltva_inc',
        cex = 'bltva_inc',
        col.regions = hcl.colors(n= 100, palette = "inferno"))

mapview(filter(blh_patho, Year == 2025), zcol = 'bltva_inc',
        cex = 'bltva_inc',
        col.regions = hcl.colors(n= 100, palette = "inferno"))

mapview(filter(blh_patho, Year == 2021), zcol = 'bctv_inc',
        cex = 'bctv_inc',
        col.regions = hcl.colors(n= 100, palette = "inferno"))

#-------------------------------------------------------------- #
#-------------------- 3. Columbia Basin Area -------------------
#-------------------------------------------------------------- #        

# The study area in the Columbia Basin
# Working in the entire WA or WA+OR (some fields are in the border with OR)
# would mean modeling a wide surface where no data are available
# Data of insects and pathogens are only available in the surveyed fields
# We'll model the areas with traps and adjacent areas which may influence the number of insects
# and the spread of pathogens
# I create an area of influence (buffer) of 20km around the trap sites

buffer <- st_buffer(blh_patho, dist = 20000) %>% # buffer 20km
  st_union() %>% # dissolve buffers into 1 single polygon
  st_sf()

# plot
mapview(buffer)
# the buffer cover WA and part of the OR


#-------------------------------------------------------------- #
#---------------------- 4. iNaturalist -------------------------
#-------------------------------------------------------------- #


# genus according to Camille list (>1% of detections)
hosts <- c('Solanum', 'Bassia', 'Salsola', 'Kali', 'Sisymbrium', 
           'Amaranthus', 'Lactuca', 'Chenopodium', 'Brassica','Descurainia', 
           'Raphanus', 'Erigeron', 'Bromus', 'Cannabis','Medicago', 
           'Tilia', 'Vigna', 'Erodium')

buffer # buffer
# create boundary from the buffer to use in rinat
# rinat requires a specific order of the box limit
boundary <- c((bb <- st_bbox(st_transform(buffer, 
                                          crs = 4326)))["ymin"], bb["xmin"], bb["ymax"], bb["xmax"]) 

solanum <- get_inat_obs(
  taxon_id = 50641, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

bassia <- get_inat_obs(
  taxon_id = 58126, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

salsola <- get_inat_obs(
  taxon_id = 57900, # check on the webpage (salsola and kali genus are the same)
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

sisymbrium <- get_inat_obs(
  taxon_id = 53267, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

amaranthus <- get_inat_obs(
  taxon_id = 52326, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

lactuca <- get_inat_obs(
  taxon_id = 53106, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

chenopodium <- get_inat_obs(
  taxon_id = 48439, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

brassica <- get_inat_obs(
  taxon_id = 53113, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

descurainia <- get_inat_obs(
  taxon_id = 58073, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)
# no data for raphanus (in the study area)
raphanus <- get_inat_obs(
  taxon_id = 55412, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
) 

erigeron <- get_inat_obs(
  taxon_id = 50879, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

bromus <- get_inat_obs(
  taxon_id = 52701, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

cannabis <- get_inat_obs(
  taxon_id = 72032, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

medicago <- get_inat_obs(
  taxon_id = 53152, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)
# no data
tilia <- get_inat_obs(
  taxon_id = 54856, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)
# no data
vigna <- get_inat_obs( 
  taxon_id = 122888, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

erodium <- get_inat_obs( 
  taxon_id = 47688, # check on the webpage
  bounds = boundary, 
  quality = 'research', # research grade excludes only genus identification and there are no many rg ids
  geo = TRUE,
  maxresults = 10000
)

hosts <- list(solanum = solanum, bassia = bassia, salsola = salsola,
              sisymbrium = sisymbrium, amaranthus = amaranthus, lactuca = lactuca,
              chenopodium = chenopodium, brassica = brassica, descurainia = descurainia,
              erigeron = erigeron, bromus = bromus,
              cannabis = cannabis, medicago = medicago, erodium = erodium)

hosts_sf <- hosts %>%
  bind_rows(.id = 'host_genus') %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

ggplot() +
  geom_sf(data = wa, fill = "grey95", color = "grey70", linewidth = 0.2) +
  geom_sf(data = hosts_sf, size = 0.4, alpha = 0.5, color = "darkgreen") +
  facet_wrap(~ host_genus) +
  theme_minimal() +
  labs(title = "Host plant observations in Washington (iNaturalist)")


#-------------------------------------------------------------- #
#------------------- 5. Hexagonal grid -------------------------
#-------------------------------------------------------------- #

# washington shp
wa <- counties(state = 'WA',
               cb = T) %>%
  st_transform(5070) # Conus Albert projection (in meters)
# oregon shp
or <- counties(state = 'OR',
               cb = T) %>%
  st_transform(5070) # Conus Albert projection (in meters)
# join wa and or
wa_or <- st_union(wa, or)

plot(wa_or) # check

# hexagons

# create grid
# to have hexagons similar, distance between opposite edges = 5km
grid = st_make_grid(wa_or, cellsize = 5000, # meters, for hexagonal cells the distance between opposite edges (edge length is cellsize/sqrt(3)).
                    what = "polygons", 
                    square = F) #hexagons

# To sf and add grid ID
hex_grid = st_sf(geometry = grid) %>%
  mutate(grid_id = row_number()) # add grid ID


# ------ add COORDINATES
centroids <- st_centroid(hex_grid) # create centroids
centroids <- st_coordinates(centroids) # extract long and lat 
hex_grid$longitude <- centroids[, "X"] # add to the data
hex_grid$latitude <- centroids[, "Y"] # add to the data
head(hex_grid) # verify

# crop hexagons using the wa_or outline
hex_grid <- hex_grid %>%
  st_intersection(st_union(wa_or)) %>% # merge all counties
  mutate(grid_id = row_number())

# plot
mapview(hex_grid, cex = 3,  alpha = .3, popup = NULL) # check

#-------------------------------------------------------------- #
#-------------- 6. Hexagonal grid + hosts ----------------------
#-------------------------------------------------------------- #

hosts_sf # host points
hex_grid # hexagonal grid
st_crs(hex_grid) == st_crs(hosts_sf) # check crs
hosts_sf <- st_transform(hosts_sf, st_crs(hex_grid)) # same crs

# assign an hex to each point
point_hex <- st_join(hosts_sf, hex_grid['grid_id']) %>% # assign a hex to each point
  st_drop_geometry() %>%
  filter(!is.na(grid_id)) %>%
  distinct(grid_id, host_genus) %>%
  mutate(present = 1) %>%
  # transform to wide format
  pivot_wider(names_from = host_genus,
              values_from = present,
              values_fill = 0)

# join 'point_hex' to the grid
hex_host <- hex_grid %>%
  left_join(point_hex, by = 'grid_id') %>%
  mutate(across(-c(grid_id, longitude, latitude), ~ replace_na(.x, 0))) # fill with 0


# transform to long format to plot all genus in facetwrap
host_cols <- unique(hosts_sf$host_genus) # name of genus
# long format
hex_host_long <- hex_host %>%
  pivot_longer(cols = all_of(host_cols),
               names_to = 'host_genus',
               values_to = 'present')

ggplot() +
  geom_sf(data = wa, fill = 'grey78', color = 'grey92') +
  geom_sf(data = filter(hex_host_long, present == 1), fill = 'darkgreen', color = NA) +
  facet_wrap(~ host_genus) +
  theme_classic()



#-------------------------------------------------------------- #
#------------- 7. Host, BLH & Pathogens (grid) -----------------
#-------------------------------------------------------------- # 

hex_host # host database
blh_patho # insects + pathogens

st_crs(blh_patho) # check same crs

# assign each trap to its hex
hex_blh_patho <- st_join(blh_patho, hex_host['grid_id'])

# by hex and year
hex_blh_patho_2 <- hex_blh_patho %>%
  st_drop_geometry() %>%
  group_by(grid_id) %>%
  summarise(
    n_traps    = n(),
    n_years    = n_distinct(Year),
    n_samples  = sum(n_samples), # number of week sampled
    blh_mean   = mean(blh_per_sample), # average insect per hexagon
    n_tested   = sum(n_tested,  na.rm = TRUE),
    bltva_pos  = sum(bltva_pos, na.rm = TRUE),
    bctv_pos   = sum(bctv_pos,  na.rm = TRUE),
    co_inf_pos = sum(co_inf_pos, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(bltva_inc = if_else(n_tested > 0, bltva_pos / n_tested, NA_real_), # incidence 
         bctv_inc  = if_else(n_tested > 0, bctv_pos  / n_tested, NA_real_), # incidence
         co_inf_inc = if_else(n_tested >0, co_inf_pos / n_tested, NA_real_))
# join hexagonal database (with host plants) and blh + pathogens
hex_all <- hex_host %>%
  left_join(hex_blh_patho_2, by = "grid_id")

# crop to the buffer
hex_all_bf <- hex_all %>% st_filter(buffer)


mapview(hex_all_bf, zcol = 'bctv_pos') +
  mapview(hosts_sf, zcol = 'host_genus' )


######### export gpkg to do zonal in hard drive
st_write(select(hex_all_bf, grid_id), 'hex_zonal.gpkg', delete_dsn = TRUE)
st_write(select(hex_all_bf, grid_id), 'hex_zonal.shp', delete_dsn = TRUE)

######## upon doing zonal of environmental variables in hard drive
# we load the output hex_zonal object
hex_zonal <- readRDS('hex_zonal_2.rds') %>%
  select(-c(nat_veg_21, nat_veg_22, nat_veg_23, nat_veg_24, nat_veg_25)) 

# join databases
hex_pre <- hex_zonal %>%
  left_join(hex_all_bf %>% st_drop_geometry(), 
            by = "grid_id"
  )


## falta hacer corotipos y unirlo a la base de datos.
# mientras tanto modelos de prueba

# to use chorotypes, install R version R 3.5.1
# and Rstudio version 1.1.463

install.packages('RMacoqui')
install.packages('dplyr')

library(RMacoqui)
library(dplyr)

names(hex_pre)
# select column with species
data <- hex_pre[c(20:33)]

# chorotype
corores <- macoqui(data)

ver.matRmacoqui(corores)

corores$nvar
corores$nval
corores$extremos
corores$mprox
corores$mproxOrdc
corores$msignosC
corores$dend
corores$macres
corores$ncor
corores$CorElementos
corores$desCorotipos
corores$mcardinales
corores$mentropia

# locations of chorotypes. Chorotypes in a map
locs <- locCorot(corores)
# save Chorotypes_in_Localities as corotipos.txt
ver.matRmacoqui(locs)

head(locs)

# as result of chorotype analysis
# there is a chorotype (group of species in the study area [buffer] 
# and the rest of species follow a gradual pattern of distribution)
# chorotype 1:
locs$CorElementos
# solanum, bassia, salsola, sisymbrium, lactuca,erigeron, bromus, medicago, erodium

# form the chorotype (manually because the updated the Rversion and I can no longer use the chorotype function)
hex_final <- hex_pre %>%
  mutate(chorotype1 = rowSums(across(c(solanum, bassia, salsola, sisymbrium, 
                                       lactuca, erigeron, bromus, medicago, erodium)), 
                              na.rm = TRUE)) %>%
  select(grid_id, chorotype1, amaranthus, chenopodium, 
         brassica, descurainia, cannabis, 
         ndvi_mean, ndvi_max, ndvi_min, ndvi_diff,
         everything())

names(hex_final)

ggplot() +
  geom_sf(data = hex_final, aes(fill = cannabis), color = NA)


#---------------------------------------------- #
#------------------ 8. MODELS ------------------
#---------------------------------------------- # 

#---------------------------------------------- #
#----------- 8.1 Spatial models ----------------
#---------------------------------------------- # 

hex_final

# latitude and incidence of different pathogens
ggplot(hex_final, aes(x = latitude)) +
  geom_point(aes(y = bctv_inc, color = "BCTV"), alpha = 0.6) +
  geom_point(aes(y = bltva_inc, color = "BLTVA"), alpha = 0.6) +
  geom_smooth(aes(y = bctv_inc, color = "BCTV"), method = "lm") +
  geom_smooth(aes(y = bltva_inc, color = "BLTVA"), method = "lm") +
  labs(x = "Latitude", y = "Incidence", title = "Gradient North-South") +
  theme_minimal()
# longitude and incidence of different pathogens
ggplot(hex_final, aes(x = longitude)) +
  geom_point(aes(y = bctv_inc, color = "BCTV"), alpha = 0.6) +
  geom_point(aes(y = bltva_inc, color = "BLTVA"), alpha = 0.6) +
  geom_smooth(aes(y = bctv_inc, color = "BCTV"), method = "lm") +
  geom_smooth(aes(y = bltva_inc, color = "BLTVA"), method = "lm") +
  labs(x = "Latitude", y = "Incidence", title = "Gradient West-East") +
  theme_minimal()


# BLTVA
p1 <- ggplot(hex_final, aes(x = longitude, y = latitude)) +  
  geom_point(aes(size = bltva_inc, color = bltva_inc), alpha = 0.7) +  
  scale_size_continuous(range = c(2, 8), name = "BLTVA Incidence") +  
  scale_color_viridis_c(option = "magma", name = "BLTVA Incidence", guide = 'legend') +  
  theme_classic() +  
  labs(title = "BLTVA Incidence", x = "Longitude", y = "Latitude") +
  theme(
    legend.position = "right",       # Ubicar las leyendas a la derecha
    legend.box = "vertical"          # Apilar la leyenda de tamaño y color verticalmente
  )
# BCTV
p2 <- ggplot(hex_final, aes(x = longitude, y = latitude)) +  
  geom_point(aes(size = bctv_inc, color = bctv_inc), alpha = 0.7) +  
  scale_size_continuous(range = c(2, 8), name = "BCTV Incidence") +  
  scale_color_viridis_c(option = "magma", name = "BCTV Incidence", guide = 'legend') +  
  theme_classic() +  
  labs(title = "BCTV Incidence", x = "Longitude", y = "Latitude") +
  theme(
    legend.position = "right",
    legend.box = "vertical"
  )
# coinfection
p3 <- ggplot(hex_final, aes(x = longitude, y = latitude)) +  
  geom_point(aes(size = co_inf_inc, color = co_inf_inc), alpha = 0.7) +  
  scale_size_continuous(range = c(2, 8), name = "Coinfection Incidence") +  
  scale_color_viridis_c(option = "magma", name = "Coinfection Incidence", guide = 'legend') +  
  theme_classic() +  
  labs(title = "Coinfection Incidence", x = "Longitude", y = "Latitude") +
  theme(
    legend.position = "right",
    legend.box = "vertical"
  )

# all graphs
p1 + p2 + p3


names(hex_final)

## spatial models
# bltva
# model using the hexagons with traps
bltva_sp.1 <- lm(bltva_inc ~ poly(longitude, latitude, degree = 1), 
               data = hex_final)
bltva_sp.2 <- lm(bltva_inc ~ poly(longitude, latitude, degree = 2), 
                 data = hex_final)
bltva_sp.3 <- lm(bltva_inc ~ poly(longitude, latitude, degree = 3), 
                 data = hex_final)
bltva_sp.4 <- lm(bltva_inc ~ poly(longitude, latitude, degree = 4), 
                 data = hex_final)
# choose which degree of polynomial function
AIC(bltva_sp.1, bltva_sp.2, bltva_sp.3, bltva_sp.4) # 4 is better
# extrapolate the model to whole grid
hex_final$bltva_inc_ts <- predict(bltva_sp.4, newdata = hex_final)

# bctv
# model using the hexagons with traps
bctv_sp.1 <- lm(bctv_inc ~ poly(longitude, latitude, degree = 1), 
               data = hex_final)
bctv_sp.2 <- lm(bctv_inc ~ poly(longitude, latitude, degree = 2), 
                data = hex_final)
bctv_sp.3 <- lm(bctv_inc ~ poly(longitude, latitude, degree = 3), 
                data = hex_final)
bctv_sp.4 <- lm(bctv_inc ~ poly(longitude, latitude, degree = 4), 
                data = hex_final)
# choose which degree of polynomial function
AIC(bctv_sp.1, bctv_sp.2, bctv_sp.3, bctv_sp.4) # 2 is better
# extrapolate the model to whole grid
hex_final$bctv_inc_ts <- predict(bctv_sp.2, newdata = hex_final)

# coinfection
# model using the hexagons with traps
coinf_sp.1 <- lm(co_inf_inc ~ poly(longitude, latitude, degree = 1), 
                data = hex_final)
coinf_sp.2 <- lm(co_inf_inc ~ poly(longitude, latitude, degree = 2), 
                data = hex_final)
coinf_sp.3 <- lm(co_inf_inc ~ poly(longitude, latitude, degree = 3), 
                data = hex_final)
coinf_sp.4 <- lm(co_inf_inc ~ poly(longitude, latitude, degree = 4), 
                data = hex_final)
# choose which degree of polynomial function
AIC(coinf_sp.1, coinf_sp.2, coinf_sp.3, coinf_sp.4) # 2 is better
# extrapolate the model to whole grid
hex_final$coinf_inc_ts <- predict(coinf_sp.2, newdata = hex_final)


# bltva
ggplot() + 
  geom_sf(data = hex_final, aes(fill = bltva_inc_ts), color = NA) +
  scale_fill_viridis_c() +
  geom_sf(data = blh_patho, aes(fill = bltva_inc, color = bltva_inc)) +
  scale_fill_viridis_c() 
# bctv
ggplot() + 
  geom_sf(data = hex_final, aes(fill = bctv_inc_ts), color = NA) +
  scale_fill_viridis_c() +
  geom_sf(data = blh_patho, aes(fill = bctv_inc, color = bctv_inc)) +
  scale_fill_viridis_c() 
# coinfection
ggplot() + 
  geom_sf(data = hex_final, aes(fill = coinf_inc_ts), color = NA) +
  scale_fill_viridis_c() +
  geom_sf(data = blh_patho, aes(fill = co_inf_inc, color = co_inf_inc)) +
  scale_fill_viridis_c() 






#---------------------------------------------- #
#--------- 8.2 Environmental models -----------
#---------------------------------------------- # 

# binomial model
# we have data for each hexagon of number of insect tested (n_tested) and number of positive
# so we got number of positive and number of negative
# e.g. Hexagon A, we got 10 tested, 2 positive. Then, 8 are negative
# we got eight 0, and two 1.
# we model the probability of having a positive insect in a hexagon


names(hex_final)
head(hex_final)
# variables
vars <- names(hex_final)[c(8:22)] # we exclude hosts genus and natural vegetation

############## bltva

# MULTICOLLINEARITY 
# we control multicolinearity and exclude variable with Spearman correlation >0.7
cor <- corSelect(hex_final, sp.cols = 'bltva_inc',
                     var.cols = vars,
                     coeff = T,
                     cor.thresh = 0.7,
                     select = "p.value",
                     family = "gaussian", # gaussian family (continuous values) incidence
                     use = "pairwise.complete.obs", # por defecto
                     method = "spearman",
                     verbosity = 3)
cor <- cor$selected.vars
cor <- paste(cor, collapse = ' + ')
length(cor)

# environmental model
m_env_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                   ~ ndvi_mean + ndvi_diff + slope + alt + river + clay + silt + orgC + bio18, # our variables
                   family = binomial,
                   data = hex_final)
step(m_env_bltva, direction = "both") # by steps does not elimiante any variable
summary(m_env_bltva)
# in a binomial model, ideally 'Residual deviance' is similar to 'degrees of freedom'
# here is 906.73  on 139, so there is overdispersion, data are no trully independent, tramps, years, etc
# p value are misleadingly small
# better use quasibinomial
m_env_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                   ~ ndvi_mean + ndvi_diff + slope + alt + river + clay + silt + orgC + bio18, # our variables
                   family = quasibinomial,
                   data = hex_final)
summary(m_env_bltva)


# host model (we delete brassica & cannabis, no data for traps
m_host_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                   ~ chorotype1 + amaranthus + descurainia + chenopodium + nat_veg, # host variables
                   family = quasibinomial,
                   data = hex_final)
summary(m_host_bltva)

# total model 
m_total_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                     ~ ndvi_mean + ndvi_diff + slope + alt + river + clay + silt + orgC + bio18 # environmental
                     + chorotype1 + amaranthus + descurainia + chenopodium + nat_veg, # host variables
                     family = quasibinomial,
                     data = hex_final)
summary(m_total_bltva)


# once the different models are done, we compare if the model significantly improves when incorporating host information
anova(m_env_bltva, m_total_bltva, test = "F")
# host information does not improve the prediction of positive insects significantly

############## bctv


# MULTICOLLINEARITY 
# we control multicolinearity and exclude variable with Spearman correlation >0.7
cor <- corSelect(hex_final, sp.cols = 'bctv_inc',
                 var.cols = vars,
                 coeff = T,
                 cor.thresh = 0.7,
                 select = "p.value",
                 family = "gaussian", # gaussian family (continuous values) incidence
                 use = "pairwise.complete.obs", # por defecto
                 method = "spearman",
                 verbosity = 3)
cor <- cor$selected.vars
cor <- paste(cor, collapse = ' + ')
cor

# environmental model
m_env_bctv <- glm(cbind(bctv_pos, n_tested - bctv_pos) # number of positive & number of negative
                   ~ ndvi_mean + ndvi_min + ndvi_diff + slope + river + clay + silt + orgC + bio18, # our variables
                   family = quasibinomial,
                   data = hex_final)
summary(m_env_bctv)

# host model (we delete brassica & cannabis, no data for traps
m_host_bctv <- glm(cbind(bctv_pos, n_tested - bctv_pos) # number of positive & number of negative
                    ~ chorotype1 + amaranthus + descurainia + chenopodium + nat_veg, # host variables
                    family = quasibinomial,
                    data = hex_final)
summary(m_host_bctv)

# total model 
m_total_bctv <- glm(cbind(bctv_pos, n_tested - bctv_pos) # number of positive & number of negative
                     ~ ndvi_mean + ndvi_min + ndvi_diff + slope + river + clay + silt + orgC + bio18 # environmental
                     + chorotype1 + amaranthus + descurainia + chenopodium + nat_veg, # host variables
                     family = quasibinomial,
                     data = hex_final)
summary(m_total_bctv)


# once the different models are done, we compare if the model significantly improves when incorporating host information
anova(m_env_bctv, m_total_bctv, test = "F")
# host information does not improve the prediction of positive insects significantly

## CONCLUSION
# host information is scarce. There are only a few points of those genus and it was difficult that some of those points (records) 
# were inside any of the hexagons with traps
# an option would be create a continuous variable from the host distribution
# using distance to hosts. 
# we conserve the chorotype analysis and calculate distance to chortoype 1 + distance to the other host plants

head(hex_final)

# create function to calculate distance
calculate_distance <- function(data_sf, col_variable) {
  # get centroids
  total_centroids <- st_centroid(data_sf)
  # filter centroids of plants
  centroid_plants <- total_centroids %>%
    filter(.data[[col_variable]] > 0)
  # validation in case there are not positive records of that plant
  if (nrow(centroid_plants) == 0) {
    warning(paste('No detected presences for variable:', col_variable))
    return(rep(NA, nrow(data_sf)))
  }
  # calculate matrix of distance (in meters) between all hex and hex with plants
  matrix_dist <- st_distance(total_centroids, centroid_plants)
  # extract distance to each row and transform to km
  dist_min_km <- as.numeric(apply(matrix_dist, 1, min)) / 1000 # in km
  return(dist_min_km)
}

hex_final <- hex_final %>%
  mutate(
    chorotype1_dist = calculate_distance(., 'chorotype1'),
    amaranthus_dist = calculate_distance(., 'amaranthus'),
    chenopodium_dist = calculate_distance(., 'chenopodium'),
    brassica_dist = calculate_distance(., 'brassica'),
    descurainia_dist = calculate_distance(., 'descurainia'),
    cannabis_dist = calculate_distance(., 'cannabis')
  )

names(hex_final)

# check visually
ggplot(hex_final) +
  geom_sf(aes(fill = amaranthus_dist ), color = NA) +
  geom_sf(data = filter(hex_final, descurainia>0), color = 'black', fill  = NA, linewidth = 0.3)

# we exclude cannabis and brassica because of the one single presence

##### MODELS WITH DISTANCE

## bltva
m_env_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                   ~ ndvi_mean + ndvi_diff + slope + alt + river + clay + silt + orgC + bio18, # our variables
                   family = quasibinomial,
                   data = hex_final)
summary(m_env_bltva)


# host model (we delete brassica & cannabis, no data for traps
m_host_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                    ~ chorotype1_dist + amaranthus_dist + descurainia_dist + chenopodium_dist + nat_veg, # host variables
                    family = quasibinomial,
                    data = hex_final)
summary(m_host_bltva)

# total model 
m_total_bltva <- glm(cbind(bltva_pos, n_tested - bltva_pos) # number of positive & number of negative
                     ~ ndvi_mean + ndvi_diff + slope + alt + river + clay + silt + orgC + bio18 # environmental
                     + chorotype1_dist + amaranthus_dist + descurainia_dist + chenopodium_dist + nat_veg, # host variables
                     family = quasibinomial,
                     data = hex_final)
summary(m_total_bltva)


# once the different models are done, we compare if the model significantly improves when incorporating host information
anova(m_env_bltva, m_total_bltva, test = "F")
# host information does not improve the prediction of positive insects significantly




## bctv
# environmental model
m_env_bctv <- glm(cbind(bctv_pos, n_tested - bctv_pos) # number of positive & number of negative
                  ~ ndvi_mean + ndvi_min + ndvi_diff + slope + river + clay + silt + orgC + bio18, # our variables
                  family = quasibinomial,
                  data = hex_final)
summary(m_env_bctv)


# host model (we delete brassica & cannabis, no data for traps
m_host_bctv <- glm(cbind(bctv_pos, n_tested - bctv_pos) # number of positive & number of negative
                    ~ chorotype1_dist + amaranthus_dist + descurainia_dist + chenopodium_dist + nat_veg, # host variables
                    family = quasibinomial,
                    data = hex_final)
summary(m_host_bctv)

# total model 
m_total_bctv <- glm(cbind(bctv_pos, n_tested - bctv_pos) # number of positive & number of negative
                     ~ ndvi_mean + ndvi_diff + slope + alt + river + clay + silt + orgC + bio18 # environmental
                     + chorotype1_dist + amaranthus_dist + descurainia_dist + chenopodium_dist + nat_veg, # host variables
                     family = quasibinomial,
                     data = hex_final)
summary(m_total_bctv)


# once the different models are done, we compare if the model significantly improves when incorporating host information
anova(m_env_bctv, m_total_bctv, test = "F")
# host information does not improve the prediction of positive insects significantly



## coinfection

# MULTICOLLINEARITY 
vars <- names(hex_final)[c(8:22)] # we exclude hosts genus and natural vegetation
# we control multicolinearity and exclude variable with Spearman correlation >0.7
cor <- corSelect(hex_final, sp.cols = 'co_inf_inc',
                 var.cols = vars,
                 coeff = T,
                 cor.thresh = 0.7,
                 select = "p.value",
                 family = "gaussian", # gaussian family (continuous values) incidence
                 use = "pairwise.complete.obs", # por defecto
                 method = "spearman",
                 verbosity = 3)
cor <- cor$selected.vars
cor <- paste(cor, collapse = ' + ')
cor


# environmental model
m_env_coinf <- glm(cbind(co_inf_pos, n_tested - co_inf_pos) # number of positive & number of negative
                  ~ ndvi_mean + ndvi_diff + slope + river + clay + sand + orgC + bio10 + bio18, # our variables
                  family = quasibinomial,
                  data = hex_final)
summary(m_env_coinf)


# host model (we delete brassica & cannabis, no data for traps
m_host_coinf <- glm(cbind(co_inf_pos, n_tested - co_inf_pos) # number of positive & number of negative
                   ~ chorotype1_dist + amaranthus_dist + descurainia_dist + chenopodium_dist + nat_veg, # host variables
                   family = quasibinomial,
                   data = hex_final)
summary(m_host_coinf)

# total model 
m_total_coinf <- glm(cbind(co_inf_pos, n_tested - co_inf_pos) # number of positive & number of negative
                    ~ ndvi_mean + ndvi_diff + slope + river + clay + sand + orgC + bio10 + bio18 # environmental
                    + chorotype1_dist + amaranthus_dist + descurainia_dist + chenopodium_dist + nat_veg, # host variables
                    family = quasibinomial,
                    data = hex_final)
summary(m_total_coinf)


# once the different models are done, we compare if the model significantly improves when incorporating host information
anova(m_env_coinf, m_total_coinf, test = "F")
# host information does not improve the prediction of positive insects significantly


# extrapolation of the models
hex_final$pred_bltva <- predict(m_total_bltva, newdata = hex_final, type = "response")
hex_final$pred_bctv  <- predict(m_total_bctv, newdata = hex_final, type = "response")
hex_final$pred_coinf <- predict(m_total_coinf, newdata = hex_final, type = "response")
# when models are extrapolated, some variables may have values out of the range of the training area
# in the hexagons with traps, altitude may go from 200-800
# but in the hexagons extrapolated (without traps) altitude may go from 120 to 1200

### bltva
variables  <- attr(terms(m_total_bltva), "term.labels")   # variables of the model
train <- model.frame(m_total_bltva)                  # 149 hexagons of the training model
below <- sapply(variables, \(v) hex_final[[v]] < min(train[[v]]))   # below the minimum
above <- sapply(variables, \(v) hex_final[[v]] > max(train[[v]]))   # above the maximum
hex_final$extrap_bltva <- rowSums(below | above, na.rm = TRUE) > 0   # TRUE = at least one variable out of the range
colSums(below, na.rm = TRUE)  
colSums(above, na.rm = TRUE)
sum(hex_final$extrap_bltva == TRUE)
### bctv
variables  <- attr(terms(m_total_bctv), "term.labels")   # variables of the model
train <- model.frame(m_total_bctv)                  # 149 hexagons of the training model
below <- sapply(variables, \(v) hex_final[[v]] < min(train[[v]]))   # below the minimum
above <- sapply(variables, \(v) hex_final[[v]] > max(train[[v]]))   # above the maximum
hex_final$extrap_bctv <- rowSums(below | above, na.rm = TRUE) > 0   # TRUE = at least one variable out of the range
colSums(below, na.rm = TRUE)  
colSums(above, na.rm = TRUE)
sum(hex_final$extrap_bctv == TRUE)
### coinfection
variables  <- attr(terms(m_total_coinf), "term.labels")   # variables of the model
train <- model.frame(m_total_coinf)                  # 149 hexagons of the training model
below <- sapply(variables, \(v) hex_final[[v]] < min(train[[v]]))   # below the minimum
above <- sapply(variables, \(v) hex_final[[v]] > max(train[[v]]))   # above the maximum
hex_final$extrap_coinf <- rowSums(below | above, na.rm = TRUE) > 0   # TRUE = at least one variable out of the range
colSums(below, na.rm = TRUE)  
colSums(above, na.rm = TRUE)
sum(hex_final$extrap_coinf == TRUE)



# plot (models)
pa <- ggplot() + 
  geom_sf(data = filter(hex_final, n_tested >0), aes(fill = pred_bltva), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'BLTVA Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pb <- ggplot() + 
  geom_sf(data = filter(hex_final, n_tested >0), aes(fill = pred_bctv), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'BCTV Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pc <- ggplot() + 
  geom_sf(data = filter(hex_final, n_tested >0), aes(fill = pred_coinf), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'Coinfection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pa+pb+pc


# plot (no controlling variables range)
pa1 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_bltva), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'BLTVA Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pb1 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_bctv), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'BCTV Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pc1 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_coinf), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'Coinfection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pa1+pb1+pc1


# plot (controlling variables range)
pa2 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_bltva), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'BLTVA Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  geom_sf(data = filter(hex_final, extrap_bltva == TRUE), fill = 'white', alpha = 0.15, color = NA) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pb2 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_bctv), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'BCTV Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  geom_sf(data = filter(hex_final, extrap_bctv == TRUE), fill = 'white', alpha = 0.15, color = NA) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')  
pc2 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_coinf), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       name = 'Coinfection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  geom_sf(data = filter(hex_final, extrap_coinf == TRUE), fill = 'white', alpha = 0.15, color = NA) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pa2+pb2+pc2

# plot (controlling variables range) same scale of color
pa3 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_bltva), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       limits = c(0, 0.93),
                       name = 'BLTVA Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  geom_sf(data = filter(hex_final, extrap_bltva == TRUE), fill = 'white', alpha = 0.15, color = NA) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pb3 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_bctv), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       limits = c(0, 0.93),
                       name = 'BCTV Infection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  geom_sf(data = filter(hex_final, extrap_bctv == TRUE), fill = 'white', alpha = 0.15, color = NA) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')  
pc3 <- ggplot() + 
  geom_sf(data = hex_final, aes(fill = pred_coinf), color = NA) +
  scale_fill_viridis_c(option = 'inferno',
                       limits = c(0, 0.93),
                       name = 'Coinfection Risk',
                       guide = guide_colorbar(
                         direction = 'horizontal',
                         title.position = 'top')) +
  geom_sf(data = filter(hex_final, extrap_coinf == TRUE), fill = 'white', alpha = 0.15, color = NA) +
  theme_void() +
  theme(
    legend.position = 'bottom',
    legend.box = 'horizontal')
pa3+pb3+pc3

mapview(hex_final, zcol = 'pred_bltva',
        alpha = 0.15)
