## Create and compare different models for volume, biomass and ba
## from germanywide modeled heights.


data_location <- "C:/Users/miesner/Documents/lidar_metrics_with_bwi/big_table_dtl_261202.csv"
# data location can be changed to local directory as necessary. 
# The csv file is available for download on the thuenen cloud 
# at /ForestPulse_Projektordner/data/modeling_foreststructure

helper_functions_path <- "C:/Users/miesner/repositories/ForestStructure/germanywide_modeling/helper_functions.R"

source(helper_functions_path)

## what do we want to try?
outlier_removal <- TRUE
outlier_removal <- FALSE



### read data
d <- read.csv2(data_location)


### outlier removal (optional)
d$outliers <- d$biom_t_ha > d$h.v4*50+50 | (d$biom_t_ha < d$h.v4-10) | 
  is.na(d$biom_t_ha) | is.na(d$h.v4)
plot(d$v_ha ~ d$h.v4, pch = 20, cex = 0.2,
     col  = rgb(as.numeric(d$outliers),0,0,alpha=0.2))
if(outlier_removal){d <- d[!d$outliers,]} 

### create subsets of data 
names(d)
selected_cols <- names(d)[c(3,56,5,62,63,64,6:19,21,61,55,65:74,77)]
train <- d[d$split_by_tnr == "train", selected_cols]
test <- d[d$split_by_tnr == "test", selected_cols]
valid <- d[d$split_by_tnr == "valid", selected_cols]

# There are two different train-test-splits: $split is a spatially blocked split,
# while $split_by_tnr is distributed equally over the entire area. 
# I do not know which is better: There is a (small) spatial autocorrelation of 
# target variables beyond the plot (Trakt) level, which suggests a spatially 
# blocked data preparation. But there, the variable distributions differ between
# train, test and valid set; they are more similar in the split by tnr.
# And since the geographical coordinates are not included as predictors, and the
# model will only be applied within the area of data availablility, spatial 
# blocking may not be necessary.

# # alternative data:
# a bloated data set that takes into account the differences in sampling density
b <- d[rep(row.names(d), times =  4/d$raster_dens),]
selected_cols <- names(d)[c(3,56,5,62,63,64,6:19,21,61,55,65:74,77)]
train <- b[b$split_by_tnr == "train", selected_cols]
test <- b[b$split_by_tnr == "test", selected_cols]
valid <- b[b$split_by_tnr == "valid", selected_cols]


#### Model 1: Baseline power law model ####
# vol
m1.v.all <- nls(v_ha ~ a1 * h.v4^a2*mean_dens^a3, data = d, start = c(a1=3,a2=1.4,a3=0))
evaluate(m1.v.all, on_data = d)
evaluate(m1.v.all, on_data = test)

m1.v.train <- nls(v_ha ~ a1 * h.v4^a2*mean_dens^a3, data = train, start = c(a1=3,a2=1.4,a3=0))
evaluate(m1.v.train, on_data = test)

# this is only relevant if the data is based on d, and not on b:
m1.v.weighted <- nls(v_ha ~ a1 * h.v4^a2*mean_dens^a3, data = train, start = c(a1=3,a2=1.4,a3=0),
                     weights = raster_weight)
evaluate(m1.v.weighted, on_data = test)



# biom
m1.b.all <- nls(biom_t_ha ~ a1 * h.v4^a2*mean_dens^a3, data = d, start = c(a1=3,a2=1.4,a3=0))
evaluate(m1.b.all, on_data = d)
evaluate(m1.b.all, on_data = test)

m1.b.train <- nls(biom_t_ha ~ a1 * h.v4^a2*mean_dens^a3, data = train, start = c(a1=3,a2=1.4,a3=0))
evaluate(m1.b.train, on_data = test)



#### Model 2: Random Forest ####
require(ranger)
# vol 
train.rf.v <- train[,c(1, 7:32)]
train.rf.v[is.na(train.rf.v)] <- 0 # ranger can handle NAs, but is ca. 100 times faster if they are removed

m2.v <- ranger(v_ha ~ ., 
               data = train.rf.v, 
               num.trees = 500,
               case.weights = train$raster_weight,
               importance= "impurity") # use this line if training with d, and not with b data

evaluate(m2.v, on_data = test)

# biom
train.rf.b <- train[,c(2, 7:32)]
train.rf.b[is.na(train.rf.b)] <- 0 # ranger can handle NAs, but is ca. 100 times faster if they are removed

m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 500,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data

evaluate(m2.b, on_data = test)

## Try dropping different variables
# baseline
train.rf.b <- train[,c(2, 7:32)]
train.rf.b[is.na(train.rf.b)] <- 0 
m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 50,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data
evaluate(m2.b, on_data = test)
# drop soil
train.rf.b <- train[,c(2, 7:26,30:32)]
train.rf.b[is.na(train.rf.b)] <- 0 
m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 50,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data
evaluate(m2.b, on_data = test)
# drop topography
train.rf.b <- train[,c(2, 7:29)]
train.rf.b[is.na(train.rf.b)] <- 0 
m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 50,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data
evaluate(m2.b, on_data = test)
# drop climate
train.rf.b <- train[,c(2, 7:23,27:32)]
train.rf.b[is.na(train.rf.b)] <- 0 
m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 50,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data
evaluate(m2.b, on_data = test)
# drop detailed species
train.rf.b <- train[,c(2, 21:32)]
train.rf.b[is.na(train.rf.b)] <- 0 
m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 50,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data
evaluate(m2.b, on_data = test)

# Result:
# all of the variable groups help, in this order of importance:
# soc > detailed species > topo > climate 
# gain in r^2 between 1 and 2 %

# drop all of the above
train.rf.b <- train[,c(2, 21:23)]
train.rf.b[is.na(train.rf.b)] <- 0 
m2.b <- ranger(biom_t_ha ~ ., 
               data = train.rf.b, 
               num.trees = 50,
               case.weights = train$raster_weight,
               importance = "impurity") # use this line if training with d, and not with b data
evaluate(m2.b, on_data = test)



