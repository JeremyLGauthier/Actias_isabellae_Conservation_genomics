#################################################################################################
############################# ALL LIBRARIES NEEDED ##############################################
#################################################################################################

# list of packages
packages <- c("viridisLite","ggplot2","gridExtra","viridis","spam","fields","knitr", "spThin","maptools","sp",
              "rgdal","rgeos","rworldmap", "maps", "mapdata", "stats","raster", "biomod2", "terra", "classInt",
              "tidyterra","maxnet","randomForest", "xgboost","gam","gbm","fda","ggplot2","dplyr","dismo","FactorMineR",
              "factoextra","RColorBrewer","stringr")

# install packages
new_pkgs <- packages[!(packages %in% installed.packages()[,"Package"])]
if(length(new_pkgs)) {
  install.packages(new_pkgs)
}

# load packages
lapply(packages, function(p) {
  suppressMessages(library(p, character.only = TRUE))
})

# conflicts between functions
conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr") 
conflict_prefer("annotate", "ggplot2")


##################################################################################################
############################### Occurrences filters ##############################################
##################################################################################################

#load data 
dat <- read.csv("./Graell_alldata_avril_24_alps_v2.csv", sep=",", h=T)

#filter data unique 
dat_un <- unique(dat)

write.csv(dat_un, "Graellsia_unique_Alps.csv", row.names = F )

#####thinning######
#load data  
dat_un <- read.csv("./Graellsia_unique_Alps_niche_modeling.csv", sep=";", h=T)

#thinning 
thinned <- thin( loc.data = dat_un, lat.col = "Lat",
                 long.col = "Long",
                 spec.col = "Species", thin.par = 1, reps = 10,
                 locs.thinned.list.return = TRUE, write.files =
                   FALSE,
                 max.files = 1, 
                 out.base = "thined", write.log.file = FALSE )

###
write.csv(thinned, "./Graellsia_unique_Alps_unique_thin_niche_modeling.csv", row.names = F )

plot(thinned$Long, thinned$Lat)

##################################################################################################
##################################### Formatting current layers ##################################
##################################################################################################

# Load all CHELSA bioclimatic raster files from the directory
files <- list.files(
  "./CHELSA_bio",
  pattern = "CHELSA_bio_\\d+\\.tif$",
  full.names = TRUE
)

# Check file names to ensure that all expected rasters are present
print(basename(files))

# Define the spatial extent of the study area (Spain + France)
xmin <- -10
xmax <- 10
ymin <- 35
ymax <- 47
study_extent <- extent(xmin, xmax, ymin, ymax)

# Create output directory for cropped rasters
output_dir <- "Path/to/output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Loop through each CHELSA raster file
for (file in files) {
  
  # Print current file being processed (debugging purpose)
  print(paste("Processing file:", file))
  
  # Load raster layer
  raster_layer <- raster(file)
  
  # Apply gain factor (CHELSA values are stored multiplied by 10)
  gain(raster_layer) <- 0.1
  
  # Apply temperature offset (Kelvin to Celsius) for temperature-related BIO variables
  # BIO1 - Annual Mean Temperature
  # BIO5 -  Max Temperature of Warmest Month
  # BIO6 - Min Temperature of Coldest Month
  # BIO10 - Mean Temperature of Warmest Quarter
  # BIO11 - Mean Temperature of Coldest Quarter
  if (grepl("bio_(1|5|6|10|11)\\.tif$", file)) {
    offs(raster_layer) <- -273.15
  } else {
    offs(raster_layer) <- 0
  }
  
  # Crop raster to the study area extent
  raster_crop <- crop(raster_layer, study_extent)
  
  # Define output file path
  output_path <- file.path(output_dir, basename(file))
  
  # Save cropped raster as GeoTIFF
  writeRaster(
    raster_crop,
    filename = output_path,
    format = "GTiff",
    overwrite = TRUE
  )
  
  # Confirm file export
  print(paste("File saved:", output_path))
}

##################################################################################################
############################# Formatting pinus sylvestris futur layer ############################
##################################################################################################

# Load raster layers representing current and future Pinus distribution
pin_present <- raster("./pin_p.asc")
pin_future  <- raster("./pin_futur.asc")

# Create an empty matrix to store the deduction results
deduction_matrix <- matrix(
  NA,
  nrow = nrow(pin_present),
  ncol = ncol(pin_present)
)

# Convert raster layers to matrices for cell-by-cell comparison
present_matrix <- as.matrix(pin_present)
future_matrix  <- as.matrix(pin_future)

# Apply logical conditions to each raster cell using nested loops
for (i in 1:nrow(deduction_matrix)) {
  for (j in 1:ncol(deduction_matrix)) {
    
    # If the species is absent in the future, set cell to absence
    if (future_matrix[i, j] == 0) {
      deduction_matrix[i, j] <- 0
      
      # If the species is absent in the present, set cell to absence
    } else if (present_matrix[i, j] == 0) {
      deduction_matrix[i, j] <- 0
      
      # If the species is present both in the present and the future, keep presence
    } else if (present_matrix[i, j] == 1 & future_matrix[i, j] == 1) {
      deduction_matrix[i, j] <- 1
      
      # Preserve nodata values (e.g. 32768)
    } else if (present_matrix[i, j] == 32768) {
      deduction_matrix[i, j] <- 32768
      
      # Preserve continuous suitability values between 0 and 1
    } else if (present_matrix[i, j] > 0 & present_matrix[i, j] < 1) {
      deduction_matrix[i, j] <- present_matrix[i, j]
    }
  }
}

# Convert the deduction matrix back to a raster
deduction_raster <- raster(
  deduction_matrix,
  xmn = extent(pin_present)[1],
  xmx = extent(pin_present)[2],
  ymn = extent(pin_present)[3],
  ymx = extent(pin_present)[4]
)

# Display the resulting raster
print(deduction_raster)

# Export the deduction raster to an ASCII file
writeRaster(
  deduction_raster,
  "~/Desktop/deduction.asc",
  overwrite = TRUE
)

##################################################################################################
################################ Variables correlation Pearson dendogramm ########################
##################################################################################################

# Stack raster files
variables <- stack(list.files(
  path = "./CHELSA_bio",
  pattern = '\\.tif$', 
  full.names = TRUE
))  

# Check variable names in the raster stack
print(names(variables))

# Define the spatial extent used to crop the rasters
ext <- extent(4.960, 7.186, 43, 47.575)

# Apply the extent to the raster stack (crop rasters to the study area)
variables <- crop(variables, ext)

# Convert raster stack to a data frame
var.df <- as.data.frame(variables)

# Rename bioclimatic variables for clarity and standardization
var.df <- var.df %>%
  rename(
    BIO1  = CHELSA_bio_1,
    BIO2  = CHELSA_bio_2,
    BIO3  = CHELSA_bio_3,
    BIO4  = CHELSA_bio_4,
    BIO5  = CHELSA_bio_5,
    BIO6  = CHELSA_bio_6,
    BIO7  = CHELSA_bio_7,
    BIO10 = CHELSA_bio_10,
    BIO11 = CHELSA_bio_11,
    BIO12 = CHELSA_bio_12,
    BIO13 = CHELSA_bio_13,
    BIO14 = CHELSA_bio_14,
    BIO15 = CHELSA_bio_15,
    BIO16 = CHELSA_bio_16,
    BIO17 = CHELSA_bio_17
  )

# Remove missing values (pixels outside the study area)
var.df <- na.omit(var.df)

# Compute the Pearson correlation matrix
correlacion <- cor(var.df)

# Display the correlation matrix for inspection
print(correlacion)

# Correlation values can be positive or negative;
# transform correlations into distances by squaring them
distancia <- (as.dist(correlacion))^2

# Retrieve original magnitudes by taking the square root
distancia2 <- sqrt(distancia)

# Create a hierarchical clustering tree based on inverse correlation
cluster <- hclust(1 - distancia2)

# Plot the dendrogram
plot(cluster)

# Repeat the analysis using squared correlation (R²)
cluster2 <- hclust(1 - distancia)
plot(cluster2)

# Add a threshold line at 0.7 to indicate variables with correlation below 0.7
abline(h = 0.7, lty = 2, lwd = 2)

# Display the first bioclimatic raster layer
show(variables$CHELSA_bio_1)

#################################################################################################
#################################### Principal Component Analysis ###############################
#################################################################################################

######load data#######
coords <- read.csv(
  "./data_thin_spain_france.csv",
  sep = ";"
)

# Convert coordinates to numeric format
coords$Lat  <- as.numeric(str_replace(coords$Lat, ",", "."))
coords$Long <- as.numeric(str_replace(coords$Long, ",", "."))

# Load bioclimatic raster layers
ras.bio <- stack(
  list.files(
    "./CHELSA_bio/",
    pattern = ".tif$",
    full.names = TRUE
  )
)

# Extract raster values at sampling locations
Env_bio <- data.frame(
  raster::extract(ras.bio, coords[, c("Long", "Lat")])
)

# Add spatial and grouping information
Env_bio$Latitude  <- coords$Lat
Env_bio$Longitude <- coords$Long
Env_bio$Country   <- coords$Countrie

# Remove rows containing missing values
Env_bio_clean <- na.omit(Env_bio)

# Rename bioclimatic variables for clarity and standardization
Env_bio_clean <- Env_bio %>%
  rename(
    BIO1  = CHELSA_bio_1,
    BIO2  = CHELSA_bio_2,
    BIO3  = CHELSA_bio_3,
    BIO4  = CHELSA_bio_4,
    BIO5  = CHELSA_bio_5,
    BIO6  = CHELSA_bio_6,
    BIO7  = CHELSA_bio_7,
    BIO10 = CHELSA_bio_10,
    BIO11 = CHELSA_bio_11,
    BIO12 = CHELSA_bio_12,
    BIO13 = CHELSA_bio_13,
    BIO14 = CHELSA_bio_14,
    BIO15 = CHELSA_bio_15,
    BIO16 = CHELSA_bio_16,
    BIO17 = CHELSA_bio_17
  )

######Data preparation for PCA###########
# Selection of bioclimatic variables
climate_vars <- Env_bio_clean[, c("BIO1", "BIO3", "BIO15")]# for only the PCA with BIO1, BIO3 and BIO15

climate_vars <- subset(Env_bio_clean, select = 1:15)

# Convert all variables to numeric
climate_vars <- as.data.frame(
  sapply(Env_bio_clean, as.numeric)
)

#PCA
res_pca <- PCA(climate_vars, scale.unit = TRUE, graph = FALSE)

# Factor and color palette preparation
Env_bio_clean$Country <- as.factor(Env_bio_clean$Country)

# Color palette adapted to the number of groups
my_colors <- c("#990000", "#0066CC")# #990000 for Spain and #0066CC for France 

######Visualization#######
# Retrieve the percentage of explained variance
eig_vals <- res_pca$eig
eig_vals

var_PC1 <- round(eig_vals[1, 2], 1)  # variance explained by PC1
var_PC2 <- round(eig_vals[2, 2], 1)  # variance explained by PC2
var_PC3 <- round(eig_vals[3, 2], 1)  # variance explained by PC3

# PCA biplot with explained variance
fviz_pca_biplot(
  res_pca,
  repel = TRUE,
  col.var = "black",                  # variable vectors in black
  geom.ind = "point",                 # points for individuals
  pointsize = 3,                      # point size
  label = "var",                      # display variable labels
  habillage = Env_bio_clean$Country,  # color individuals by country
  addEllipses = TRUE,                 # confidence ellipses
  ellipse.level = 0.95,
  ellipse.linetype = 1,               # solid lines
  axes = c(1, 2),                     # PC1 on x-axis and PC2 on y-axis
  xlab = paste0("PC1 (", var_PC1, "%)"),
  ylab = paste0("PC2 (", var_PC2, "%)")
) +
  scale_color_manual(
    values = c("France" = "#2364AA", "Spain" = "#C73E1D")
  ) +
  scale_shape_manual(values = c(16, 16)) +  # circular points for all groups
  theme_minimal() +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.text = element_blank(),   # remove axis numeric labels
    axis.ticks = element_blank(),  # remove axis ticks
    legend.position = "none"       # remove legend
  ) +
  ggtitle("")


##################################################################################################
################################ Ecological Niche Modeling #######################################
##################################################################################################

###############################################
#########       Data loading       ############
###############################################

#Load data occurrences 
myResp<-"Graellsiaisabellae"
input_occ <- "path/to/occurrences"
input_occ <- read.csv(input_occ)
xy<-data.frame(x=input_occ[,'Longitude'], y=input_occ[,'Latitude'])
xy
OCC<-rep(1, nrow(xy))
table(OCC, useNA = "ifany")
OCC
summary(OCC)

#Current layers
#Load environmental variables current extracted from CHELSA (bio_1, bio_3, & bio_15)
project_dir_current <- "path/to/environmental/variables/current"
Current <- list.files(project_dir_current, pattern = "\\.tif$", full.names = TRUE)

nlyr(Current) #number of layers

Current <- rast(Current) # creates a SpatRaster object

emprise <- ext(Current)
emprise

#Study extent 
ext<-ext(4.960,7.186,43,47.575)# xmin, xmax, ymin, ymaX

#Calibration and projection layers 
Current_c<-crop(Current, ext) #calibration layers
plot(Current_c)
show(Current_c)
summary(Current_c)

Current_p<-crop(Current, ext) #projection layers 
plot(Current_p)
show(Current_p)
summary(Current_p)

# Rename bioclimatic variables for clarity and standardization
names<-c("CHELSA_bio_1","CHELSA_bio_15","CHELSA_bio_3")

names(Current_p)<-names
names(Current_c)<-names

#Futur layers
#Load environmental variables futur extracted from CHELSA (bio_1, bio_3, & bio_15)
project_dir_futur <- "path/to/environmental/variables/futur"
Futur <- list.files(project_dir_futur, pattern = "\\.tif$", full.names = TRUE)

Futur <- rast(Futur) # creates a SpatRaster object
plot(Futur)
show(Futur)
summary(Futur)

#Projection layers 
Futur<- crop(Futur, ext(Current_p))

#layer names
names(Futur)<-names
show(Futur)
plot(Futur)

####### Modeling parameters
nrep_pa<-10
nrep<-5
nbcpu=20

###############################################
#########       Formating Data     ############
###############################################

#Format input data, and select pseudo-absences
bm.form <- BIOMOD_FormatingData(resp.var = OCC,
                                resp.xy = xy,
                                expl.var = Current_c, 
                                resp.name = myResp,
                                na.rm = TRUE,
                                PA.strategy='random', 
                                PA.nb.rep = nrep_pa,
                                PA.nb.absences = 750, # 750 pseudo-absences
                                filter.raster = TRUE)


bm.form
plot(bm.form)

# object saving 
save(bm.form, file = file.path("./RData", "bm_form.RData"))

# RData loading 
load("./RData/bm_form.RData")


###############################################
#########       Single models      ############
###############################################

#Biomod modeling 
bm.mod <- BIOMOD_Modeling(bm.format = bm.form,
                          models = c('GLM','GBM','GAM','RF', 'RFd','FDA', 'MAXNET', 'XGBOOST'),
                          OPT.strategy='bigboss',  
                          CV.strategy='random',
                          CV.nb.rep = nrep, 
                          CV.perc = 0.8, 
                          prevalence = 0.5, 
                          var.import = 10,
                          metric.eval = c('TSS','BOYCE','ROC'), 
                          CV.do.full.models = TRUE,
                          nb.cpu=nbcpu,
                          do.progress=FALSE)

bm.mod

# object saving 
save(bm.mod, file = file.path("./RData", "bm_mod.RData"))

# RData loading 
load("./RData/bm_mod.RData")

# Get evaluation scores 
eval_single<-get_evaluations(bm.mod)
eval_single

boyce_df <- eval_single %>%
  select(algo, PA, run, BOYCE = calibration)
boyce_df

# Boxplot BOYCE 
ggplot(boyce_df, aes(x = algo, y = BOYCE, fill = algo)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +  
  ylim(0, 1) +
  labs(
    x = "Algorithm",
    y = "Boyce index",
    title = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5)
  )

#Get evaluation score mean for Boyce Index
boyce <- subset(eval_single, metric.eval == "BOYCE")
boyce

boyce_mean <- aggregate(
  cbind(calibration, validation) ~ algo,
  data = boyce,
  FUN = mean,
  na.rm = TRUE
)
boyce_mean


# Get variables importance
var_import_single<-get_variables_importance(bm.mod)
var_import_single


# Represent evaluation scores & variables importance
plt <- bm_PlotEvalMean(bm.mod, dataset="calibration")
plt <- bm_PlotEvalMean(bm.mod, dataset="validation")


bm_PlotEvalMean(bm.out = bm.mod)

bm_PlotEvalBoxplot(bm.out = bm.mod, group.by = c('algo', 'algo'))
bm_PlotEvalBoxplot(bm.out = bm.mod, group.by = c('algo', 'run'))
bm_PlotEvalBoxplot(bm.out = bm.mod, dataset = "validation", group.by = c('algo', 'algo'))
bm_PlotEvalBoxplot(bm.out = bm.mod, dataset ="validation",group.by = c('algo', 'run'))

bm_PlotVarImpBoxplot(bm.out = bm.mod, group.by = c('expl.var', 'algo', 'algo'))
bm_PlotVarImpBoxplot(bm.out = bm.mod, group.by = c('expl.var', 'algo', 'run'))
bm_PlotVarImpBoxplot(bm.out = bm.mod, group.by = c('algo', 'expl.var', 'run'))


# Represent response curves
bm_PlotResponseCurves(bm.out = bm.mod, 
                      models.chosen = get_built_models(bm.mod),
                      fixed.var = 'median')

plt <- bm_PlotResponseCurves(bm.mod, models.chosen = get_built_models(bm.mod, PA = "PA1", run= "allRun"), fixed.var = 'median')

get_built_models(bm.mod)
str(bm.mod)

write.table(eval_single,"./_eval_single.txt", sep="\t", row.names=F)
write.table(var_import_single, "./_var_import_single.txt", sep="\t", row.names=F)

###############################################
#########    Ensemble modelling   ############
###############################################

#Biomod ensemble modelling 
bm.em <- BIOMOD_EnsembleModeling(bm.mod = bm.mod,
                                 models.chosen = "all",
                                 em.by = "all",
                                 metric.select = c('BOYCE'),
                                 metric.select.thresh = 0.7,
                                 metric.eval = c('BOYCE'),
                                 var.import = 10,
                                 em.algo = c('EMwmean','EMcv', 'EMca'),
                                 EMwmean.decay = 'proportional',
                                 nb.cpu=nbcpu)

bm.em

# object saving 
save(bm.em, file = file.path("./RData", "bm_em.RData"))


#################################

# Get evaluation scores 
eval_single<-get_evaluations(bm.em)
eval_single

#Get evaluation score mean for Boyce Index
boyce <- subset(eval_single, metric.eval == "BOYCE")
boyce

##############################
# Represent evaluation scores & variables importance
bm_PlotEvalMean(bm.out = bm.em, group.by = 'full.name')
bm_PlotEvalBoxplot(bm.out = bm.em, group.by = c('full.name', 'full.name'))
bm_PlotVarImpBoxplot(bm.out = bm.em, group.by = c('expl.var', 'full.name', 'full.name'))
bm_PlotVarImpBoxplot(bm.out = bm.em, group.by = c('expl.var', 'algo', 'merged.by.run'))
bm_PlotVarImpBoxplot(bm.out = bm.em, group.by = c('algo', 'expl.var', 'merged.by.run'))

get_built_models(bm.em)

# Represent response curves
bm_PlotResponseCurves(bm.out = bm.em, 
                      models.chosen = get_built_models(bm.em)[c(2)],
                      fixed.var = 'median')

eval_ensemble<-get_evaluations(bm.em)
eval_ensemble
var_import_ensemble<-get_variables_importance(bm.em)
var_import_ensemble


var_import_mean_algo <- var_import_ensemble %>%
  group_by(algo, expl.var) %>%
  summarise(
    mean.var.imp = mean(var.imp, na.rm = TRUE),
    .groups = "drop"
  )
var_import_mean_algo

write.table(eval_ensemble, "_eval_ensemble.txt", sep="\t", row.names=F)
write.table(var_import_ensemble, "_var_import_ensemble.txt", sep="\t", row.names=F)

theme_set(theme_bw())
plt <- bm_PlotEvalBoxplot(bm.em, group.by = c('algo', 'algo'))
plt <- bm_PlotVarImpBoxplot(bm.em, group.by = c('expl.var', 'algo', 'algo'))
plt <- bm_PlotResponseCurves(bm.em, fixed.var = 'median')

###############################################
#########    Ensemble Forecasting  ############
###############################################

#Project ensemble species distribution models - Current 
Forecasting_current<- BIOMOD_EnsembleForecasting(bm.em=bm.em,
                                                proj.name="_Current",
                                                new.env=Current_p,
                                                new.env.xy = xy,  
                                                output.format=c(".tif"),
                                                metric.binary = c('BOYCE'),
                                                build.clamping.mask = TRUE,
                                                nb.cpu=nbcpu)

save(Forecasting_current, file = file.path("./RData", "bm_ensembleForescasting.RData"))

#load forecasting current project 
load("./RData/bm_ensembleForescasting.RData")

#plot
proj_Current <- rast("./proj__Current_Graellsiaisabellae_ensemble.tif")[[1]]
proj_Current <- proj_Current / 1000
plot(proj_Current, main = "Suitability map current", col = rev(terrain.colors(100)))

##############################################################

#Project ensemble species distribution models - futur 

#ssp126 - 2050 
Forecasting_ssp126_2050 <- BIOMOD_EnsembleForecasting(bm.em=bm.em,
                                               proj.name="_futur_ssp126_2050",
                                               new.env=Futur,
                                               new.env.xy = xy,  
                                               output.format=c(".tif"),
                                               metric.binary = c('BOYCE'),
                                               build.clamping.mask = TRUE,
                                               nb.cpu=nbcpu)

save(Forecasting_ssp126_2050, file = file.path("./RData", "bm_ensembleForescasting_ssp126_2050.RData"))

#plot
proj_ssp126_2050 <- rast("./proj__futur_ssp126_2050_Graellsiaisabellae_ensemble.tif")[[1]]
proj_ssp126_2050 <- proj_ssp126_2050 / 1000
plot(proj_ssp126_2050, main = "Suitability map futur ssp126 2050", col = rev(terrain.colors(100)))

#ssp370 - 2050 
Forecasting_ssp370_2050<- BIOMOD_EnsembleForecasting(bm.em=bm.em,
                                               proj.name="_futur_ssp370_2050",
                                               new.env=Futur,
                                               new.env.xy = xy,  
                                               output.format=c(".tif"),
                                               metric.binary = c('BOYCE'),
                                               build.clamping.mask = TRUE,
                                               nb.cpu=nbcpu)

save(Forecasting_ssp370_2050, file = file.path("./RData", "bm_ensembleForescasting_ssp370_2050.RData"))

#plot
proj_ssp370_2050 <- rast("./proj__futur_ssp370_2050_Graellsiaisabellae_ensemble.tif")[[1]]
proj_ssp370_2050 <- proj_ssp370_2050 / 1000
plot(proj_ssp370_2050, main = "Suitability map futur ssp370 2050", col = rev(terrain.colors(100)))

#ssp585 - 2050 
Forecasting_ssp585_2050<- BIOMOD_EnsembleForecasting(bm.em=bm.em,
                                               proj.name="_futur_ssp585_2050",
                                               new.env=Futur,
                                               new.env.xy = xy,  
                                               output.format=c(".tif"),
                                               metric.binary = c('BOYCE'),
                                               build.clamping.mask = TRUE,
                                               nb.cpu=nbcpu)

save(Forecasting_ssp370_2050, file = file.path("./RData", "bm_ensembleForescasting_ssp370_2050.RData"))

#plot
proj_ssp585_2050 <- rast("./proj__futur_ssp585_2050_Graellsiaisabellae_ensemble.tif")[[1]]
proj_ssp585_2050 <- proj_ssp585_2050 / 1000
plot(proj_ssp585_2050, main = "Suitability map futur ssp585 2050", col = rev(terrain.colors(100)))


##########################################################################################
###############Ecological Niche Modeling Pinus Sylvestris#################################
##########################################################################################

###############################################
#########       Data loading       ############
###############################################

#Load data occurrences 
myResp<-"Graellsiaisabellae"
input_occ <- "path/to/occurrences"
input_occ <- read.csv(input_occ)
xy<-data.frame(x=input_occ[,'Longitude'], y=input_occ[,'Latitude'])
xy
OCC<-rep(1, nrow(xy))
table(OCC, useNA = "ifany")
OCC
summary(OCC)

#########Current layers###########
#Load environmental variables current extracted from CHELSA (bio_1, bio_3, & bio_15) and Pinus sylvestris 
project_dir_current_pinus <- "path/to/environmental/variables/current"
Current_pinus <- list.files(project_dir_current_pinus, pattern = "\\.tif$", full.names = TRUE)

nlyr(Current_pinus) #number of layers

Current_pinus <- rast(Current_pinus) # creates a SpatRaster object

emprise <- ext(Current_pinus)
emprise

#Study extent 
ext<-ext(4.960,7.186,43,47.575)# xmin, xmax, ymin, ymaX

#Calibration and projection layers 
Current_pinus_c<-crop(Current_pinus, ext) #calibration layers
plot(Current_pinus_c)
show(Current_pinus_c)
summary(Current_pinus_c)

Current_pinus_p<-crop(Current_pinus, ext) #projection layers 
plot(Current_pinus_p)
show(Current_pinus_p)
summary(Current_pinus_p)

# Rename bioclimatic variables for clarity and standardization
names<-c("CHELSA_bio_1","CHELSA_bio_15","CHELSA_bio_3","Pinus_sylvestris")

names(Current_pinus_p)<-names
names(Current_pinus_c)<-names

############Futur layers############
#Load environmental variables futur extracted from CHELSA (bio_1, bio_3, & bio_15) and Pinus sylvestris 
project_dir_futur_pinus <- "path/to/environmental/variables/futur"
Futur_pinus <- list.files(project_dir_futur_pinus, pattern = "\\.tif$", full.names = TRUE)

Futur_pinus <- rast(Futur_pinus) # creates a SpatRaster object
plot(Futur_pinus)
show(Futur_pinus)
summary(Futur_pinus)

#Projection layers 
Futur_pinus<- crop(Futur_pinus, ext(Current_pinus_p))

#layer names
names(Futur_pinus)<-names
show(Futur_pinus)
plot(Futur_pinus)

##### Modeling parameters
nrep_pa<-10
nrep<-5
nbcpu=20

###############################################
#########       Formating Data     ############
###############################################

#Biomod formating data 
bm.form.pinus <- BIOMOD_FormatingData(resp.var = OCC,
                                resp.xy = xy,
                                expl.var = Current_Pinus_c, 
                                resp.name = myResp,
                                na.rm = TRUE,
                                PA.strategy='random', 
                                PA.nb.rep = nrep_pa,
                                PA.nb.absences = 750,
                                filter.raster = TRUE)


bm.form.pinus
plot(bm.form.pinus)

# object saving 
save(bm.form.pinus, file = file.path("C:/Users/lambflor/Desktop/SDM_Graellsia_new/RData", "bm_form_current_pinus.RData"))

# RData loading 
load("./RData/bm_form_current_pinus.RData")


###############################################
#########       Single models      ############
###############################################

#Biomod modeling 
bm.mod.pinus <- BIOMOD_Modeling(bm.format = bm.form.pinus,
                          models = c('GLM','GBM','GAM','RF', 'RFd','FDA', 'MAXNET', 'XGBOOST'),
                          OPT.strategy='bigboss',  
                          CV.strategy='random',
                          CV.nb.rep = nrep, 
                          CV.perc = 0.8, 
                          prevalence = 0.5, 
                          var.import = 10,
                          metric.eval = c('TSS','BOYCE','ROC'), 
                          CV.do.full.models = TRUE,
                          nb.cpu=nbcpu,
                          do.progress=FALSE)

bm.mod.pinus

# object saving 
save(bm.mod.pinus, file = file.path("./RData", "bm_mod_current.RData"))

# RData loading 
load("C:/Users/lambflor/Desktop/SDM_Graellsia_new/RData/bm_mod_Current_pinus.RData")

# Get evaluation scores 
eval_single_pinus<-get_evaluations(bm.mod.pinus)
eval_single_pinus

boyce_df <- eval_single_pinus %>%
  select(algo, PA, run, BOYCE = calibration)
boyce_df

# Boxplot BOYCE 
ggplot(boyce_df, aes(x = algo, y = BOYCE, fill = algo)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +  
  ylim(0, 1) +
  labs(
    x = "Algorithm",
    y = "Boyce index",
    title = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5)
  )
#Get evaluation score mean for Boyce Index
boyce <- subset(eval_single_pinus, metric.eval == "BOYCE")
boyce

boyce_mean <- aggregate(
  cbind(calibration, validation) ~ algo,
  data = boyce,
  FUN = mean,
  na.rm = TRUE
)
boyce_mean

# Get variables importance
var_import_single_pinus<-get_variables_importance(bm.mod.pinus)
var_import_single_pinus

# Represent evaluation scores & variables importance
plt <- bm_PlotEvalMean(bm.mod.pinus, dataset="calibration")
plt <- bm_PlotEvalMean(bm.mod.pinus, dataset="validation")

bm_PlotEvalMean(bm.out = bm.mod.pinus)

bm_PlotEvalBoxplot(bm.out = bm.mod.pinus, group.by = c('algo', 'algo'))
bm_PlotEvalBoxplot(bm.out = bm.mod.pinus, group.by = c('algo', 'run'))
bm_PlotEvalBoxplot(bm.out = bm.mod.pinus, dataset = "validation", group.by = c('algo', 'algo'))
bm_PlotEvalBoxplot(bm.out = bm.mod.pinus, dataset ="validation",group.by = c('algo', 'run'))

bm_PlotVarImpBoxplot(bm.out = bm.mod.pinus, group.by = c('expl.var', 'algo', 'algo'))
bm_PlotVarImpBoxplot(bm.out = bm.mod.pinus, group.by = c('expl.var', 'algo', 'run'))
bm_PlotVarImpBoxplot(bm.out = bm.mod.pinus, group.by = c('algo', 'expl.var', 'run'))

# Represent response curves
bm_PlotResponseCurves(bm.out = bm.mod.pinus, 
                      models.chosen = get_built_models(bm.mod.pinus),
                      fixed.var = 'median')
plt <- bm_PlotResponseCurves(bm.mod.pinus, models.chosen = get_built_models(bm.mod.pinus, PA = "PA1", run= "allRun"), fixed.var = 'median')

get_built_models(bm.mod.pinus)
str(bm.mod.pinus)

write.table(eval_single_pinus,"./_eval_single_pinus.txt", sep="\t", row.names=F)
write.table(var_import_single_pinus, "./_var_import_single_pinus.txt", sep="\t", row.names=F)

###############################################
#########    Ensemble modelling   ############
###############################################

bm.em.pinus <- BIOMOD_EnsembleModeling(bm.mod = bm.mod.pinus,
                                 models.chosen = "all",
                                 em.by = "all",
                                 metric.select = c('BOYCE'),
                                 metric.select.thresh = 0.7,
                                 metric.eval = c('BOYCE'),
                                 var.import = 10,
                                 em.algo = c('EMwmean','EMcv', 'EMca'),
                                 EMwmean.decay = 'proportional',
                                 nb.cpu=nbcpu)

bm.em

# objects saving
save(bm.em.pinus, file = file.path("./RData", "bm_em_current_pinus.RData"))


#################################

# Get evaluation scores 
eval_single_pinus<-get_evaluations(bm.em.pinus)
eval_single_pinus

#Get evaluation score mean for Boyce Index
boyce <- subset(eval_single_pinus, metric.eval == "BOYCE")
boyce

##############################
# Represent evaluation scores & variables importance
bm_PlotEvalMean(bm.out = bm.em.pinus, group.by = 'full.name')
bm_PlotEvalBoxplot(bm.out = bm.em.pinus, group.by = c('full.name', 'full.name'))
bm_PlotVarImpBoxplot(bm.out = bm.em.pinus, group.by = c('expl.var', 'full.name', 'full.name'))
bm_PlotVarImpBoxplot(bm.out = bm.em.pinus, group.by = c('expl.var', 'algo', 'merged.by.run'))
bm_PlotVarImpBoxplot(bm.out = bm.em.pinus, group.by = c('algo', 'expl.var', 'merged.by.run'))

get_built_models(bm.em.pinus)

# Represent response curves
bm_PlotResponseCurves(bm.out = bm.em.pinus, 
                      models.chosen = get_built_models(bm.em.pinus)[c(2)],
                      fixed.var = 'median')

eval_ensemble_pinus<-get_evaluations(bm.em.pinus)
eval_ensemble_pinus
var_import_ensemble_pinus<-get_variables_importance(bm.em.pinus)
var_import_ensemble_pinus


var_import_mean_algo <- var_import_ensemble_pinus %>%
  group_by(algo, expl.var) %>%
  summarise(
    mean.var.imp = mean(var.imp, na.rm = TRUE),
    .groups = "drop"
  )
var_import_mean_algo

write.table(eval_ensemble_pinus, "_eval_ensemble.txt", sep="\t", row.names=F)
write.table(var_import_ensemble_pinus, "_var_import_ensemble.txt", sep="\t", row.names=F)

theme_set(theme_bw())
plt <- bm_PlotEvalBoxplot(bm.em.pinus, group.by = c('algo', 'algo'))
plt <- bm_PlotVarImpBoxplot(bm.em.pinus, group.by = c('expl.var', 'algo', 'algo'))
plt <- bm_PlotResponseCurves(bm.em.pinus, fixed.var = 'median')

###############################################
#########    Ensemble Forecasting  ############
###############################################

#Project ensemble species distribution models - Current 

Forecasting_current_pinus<- BIOMOD_EnsembleForecasting(bm.em=bm.em.pinus,
                                                 proj.name="_Current",
                                                 new.env=Current_p,
                                                 new.env.xy = xy,  
                                                 output.format=c(".tif"),
                                                 metric.binary = c('BOYCE'),
                                                 build.clamping.mask = TRUE,
                                                 nb.cpu=nbcpu)

save(Forecasting_current_pinus, file = file.path("./RData", "bm_ensembleForescasting_Current_pinus.RData"))

##load forecasting current project 
load("./RData/bm_ensembleForescasting_Current_pinus.RData")

#plot
proj_pinus_curent <- rast("./proj__futur_pinus_sylvestris_ssp585_2050_Graellsiaisabellae_ensemble.tif")[[1]]
proj_pinus_current <- proj_pinus_current / 1000
plot(proj_pinus_current, main = "Suitability map current with Pinus sylvestris", col = rev(terrain.colors(100)))

##############################################################

#Project ensemble species distribution models - Futur 

# ssp585 - 2050 - pinus sylvestris
Forecasting_ssp585_2050 <- BIOMOD_EnsembleForecasting(bm.em=bm.em,
                                               proj.name="_futur_pinus_sylvestris_ssp585_2050",
                                               new.env=Futur,
                                               new.env.xy = xy,  
                                               output.format=c(".tif"),
                                               metric.binary = c('BOYCE'),
                                               build.clamping.mask = TRUE,
                                               nb.cpu=nbcpu)

save(Forecasting_ssp370_2050, file = file.path("./RData", "bm_ensembleForescasting__futur_pinus_sylvestris_ssp585_2050.RData"))

#plot
proj_pinus_ssp585_2050 <- rast("./proj__futur_pinus_sylvestris_ssp585_2050_Graellsiaisabellae_ensemble.tif")[[1]]
proj_pinus_ssp585_2050 <- proj_pinus_ssp585_2050 / 1000
plot(proj_pinus_ssp585_2050, main = "Suitability map futur ssp585 2050 with Pinus sylvestris", col = rev(terrain.colors(100)))

##################################################################################################
####################################### Niche overlap ############################################
##################################################################################################

#rasters loading
r1 <- raster("./proj__current_Graellsiaisabellae_ensemble.tif")[[1]]

r2 <- raster("./proj__futur_ssp585_2050_Graellsiaisabellae_ensemble.tif")[[1]]

#Schoener’s D 
nicheOverlap(r1, r2, stat='I', mask=TRUE, checkNegatives=TRUE)
#Warren’s I 
nicheOverlap(r1, r2, stat='D', mask=TRUE, checkNegatives=TRUE)


##################################################################################################
####################################### Niche suitability ########################################
##################################################################################################

#packages loading 
library(terra)

##########################################################
# CURRENT SUITABILITY 
##########################################################

# Load the current ensemble suitability raster
raster_file_current <- rast(
  "./proj__Current_pinus_Graellsiaisabellae_ensemble.tif"
)[[1]]

# Count the total number of non-NA pixels (study area)
nb_pixels_total_current <- sum(!is.na(values(raster_file_current)))
nb_pixels_total_current

# Count NA pixels (outside the modeled area)
sum(is.na(values(raster_file_current)))

# Summary statistics of raster values
summary(values(raster_file_current))

# Plot the suitability map
plot(raster_file_current)

# Replace zero values with NA
# (specific to models combining climatic suitability and Pinus distribution)
raster_file_current[raster_file_current == 0] <- NA
# Count the number of suitable pixels (values > 0)
nb_pixels_favorables_current <- sum(values(raster_file_current) > 0, na.rm = TRUE)
nb_pixels_favorables_current

# Scale suitability values (divide by 1000)
raster_scaled_current <- raster_file_current / 1000

# Summary of scaled suitability values
summary(values(raster_scaled_current))

# Count pixels with suitability greater than 0.6
nb_pixels_sup_current <- sum(values(raster_scaled_current) > 0.6, na.rm = TRUE)
nb_pixels_sup_current

# Total number of valid pixels (excluding NA)
total_pixels_current <- sum(!is.na(values(raster_file_current)))
total_pixels_current

# Compute the percentage of highly suitable pixels
pourcentage_current <- (nb_pixels_sup_current / total_pixels_current) * 100

# Display the result
pourcentage_current


##########################################################
# FUTURE SUITABILITY 
##########################################################

# Load the future ensemble suitability raster (SSP585, 2050)
raster_file_futur <- rast(
  "./proj__futur_ssp585_2050_pinus_Graellsiaisabellae_ensemble.tif"
)[[1]]

# Count total non-NA pixels
nb_pixels_total_futur <- sum(!is.na(values(raster_file_futur)))
nb_pixels_total_futur

# Count NA pixels
sum(is.na(values(raster_file_futur)))

# Summary statistics of raster values
summary(values(raster_file_futur))

# Plot the future suitability map
plot(raster_file_futur)

# Replace zero values with NA
# (specific to climatic + host plant distribution models)
raster_file_futur[raster_file_futur == 0] <- NA

# Count suitable pixels (values > 0)
nb_pixels_favorables_futur <- sum(values(raster_file_futur) > 0, na.rm = TRUE)
nb_pixels_favorables_futur

# Scale suitability values
raster_scaled_futur <- raster_file_futur / 1000

# Summary of scaled values
summary(values(raster_scaled_futur))

# Count pixels with suitability greater than 0.6
nb_pixels_sup_futur <- sum(values(raster_scaled_futur) > 0.6, na.rm = TRUE)
nb_pixels_sup_futur

# Total number of valid pixels
total_pixels_futur <- sum(!is.na(values(raster_file_futur)))
total_pixels_futur

# Compute the percentage of highly suitable pixels
pourcentage_futur <- (nb_pixels_sup_futur / total_pixels_futur) * 100

# Display the result
pourcentage_futur

##########################################################
# LOSS OF SUITABLE AREA BETWEEN CURRENT AND FUTURE
##########################################################

# Absolute loss of highly suitable pixels
loss_area_futur <- nb_pixels_sup_current - nb_pixels_sup_futur

# Percentage loss relative to current suitable area
loss_percent_futur <- (loss_area_futur / nb_pixels_sup_current) * 100

loss_area_futur
loss_percent_futur

##########################################################
# HOST PLANT DISTRIBUTION – Pinus sylvestris
##########################################################

# Load the current distribution raster of Pinus sylvestris
raster_file_current <- rast(
  "./ps_present.asc"
)

# Define the spatial extent of the study area
ext <- ext(4.960, 7.186, 43, 47.575)
# xmin, xmax, ymin, ymax

ext

# Crop the raster to the study area
raster_file_current <- crop(raster_file_current, ext)

# Count total non-NA pixels
nb_pixels_total_current <- sum(!is.na(values(raster_file_current)))
nb_pixels_total_current

# Count NA pixels
sum(is.na(values(raster_file_current)))

# Summary statistics
summary(values(raster_file_current))

# Plot the host plant distribution
plot(raster_file_current)

# Count presence pixels (value = 1)
nb_pixel_presence <- sum(values(raster_file_current) == 1, na.rm = TRUE)
nb_pixel_presence

# Count absence pixels (value = 0)
nb_pixel_absence <- sum(values(raster_file_current) == 0, na.rm = TRUE)
nb_pixel_absence

# Total number of valid pixels
total_pixels_current <- sum(!is.na(values(raster_file_current)))
total_pixels_current

# Compute the percentage of presence pixels
pourcentage_current <- (nb_pixel_presence / total_pixels_current) * 100

# Display the result
pourcentage_current












