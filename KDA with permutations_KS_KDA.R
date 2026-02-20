##ASSEL AKHMETOVA
# R code for Kernel discriminant analysis [https://cran.r-project.org/web/packages/ks/ks.pdf]
# Added permutation for random assignment of species labels

## Install required packages
install.packages("ks")
library(ks)

#set working directory
setwd("~/for TVR spatial analysis")

## Read ".csv" file with data
TVRdata <- read.csv("TVR_data.csv", header=TRUE, sep=",",
                     stringsAsFactors=FALSE, na.strings = c("","NA"))


## Subset data table with only badger isolates [use only one isolate per animal]; select genotypes, X and Y coordinates 
UniqueBadgers <- subset(TVRdata, DVO == 'B' & !duplicated(Tno), 
                        select = c("species", "Genotype" , "X.coord", "y.coord"))

## Subset data table with only cattle isolates select species, genotypes, X and Y coordinates 
UniqueCattle <- subset(TVRdata, DVO == "C", # & animal.per.herd == 1, 
                       select=c("species", "Genotype" , "X.coord", "y.coord"))

## Jitter cattle spatial coordinates
UniqueCattle$X.coord <- jitter(UniqueCattle$X.coord)
UniqueCattle$y.coord <- jitter(UniqueCattle$y.coord)

## Create data frame with subset badger cattle data
obsdata <- data.frame(rbind(UniqueBadgers, UniqueCattle))

#############################################################
# Function to perform spatial genotype distribution analysis#
#############################################################
calc_spatial_genotype <- function(badgerdata, cattledata){
  #exclude genotypes with less than 3 samples per genotype 
  #in badgers
  gg <- table(badgerdata$Genotype)
  badgerdata <- badgerdata[badgerdata$Genotype %in% names(gg[gg > 2]), ]
  
  #in cattle
  tt <- table(cattledata$Genotype)
  cattledata <- cattledata[cattledata$Genotype %in% names(tt[tt > 2]), ]
  
  #create data frame with badger cattle data
  alldata <- data.frame(rbind(badgerdata, cattledata))
  
  #************************************************************************************#
  ## Create badger and cattle density models, using locations and genotypes 
  badger.EN <- subset(alldata, species=='B', select = c("X.coord", "y.coord")) # input your badger easting/northing data here
  badger.genotype <- alldata$Genotype[alldata$species == 'B'] # input your badger genotype groups (labels) here
  
  cattle.EN <- subset(alldata, species=='C', select = c("X.coord", "y.coord")) # input your cattle easting/northing data here
  cattle.genotype <- alldata$Genotype[alldata$species == 'C'] # input your cattle genotype groups (labels) here
  

  #~~~~~~~~~~~~use badger model to predict cattle genotypes and positions~~~~~~~~~~~~~~~#
  kda.out1 <- ks::kda(x = badger.EN, x.group = badger.genotype, eval.points = cattle.EN)
  
  # Get predicted genotypes according to model
  pred.genotype1 <- kda.out1$x.group.estimate
  
  # Misclassification error rate for badger -> cattle (between 0 and 1, lower is better)
  badger.cattle.rate <- sum(cattle.genotype != pred.genotype1) / length(cattle.genotype)
  
  #~~~~~~~~~~~~use cattle model to predict badgers genotypes and positions~~~~~~~~~~~~~~#
  kda.out2 <- ks::kda(x=cattle.EN, x.group = cattle.genotype, eval.points = badger.EN)
  
  # Get predicted genotypes according to model
  pred.genotype2 <- kda.out2$x.group.estimate
  
  # Misclassification error rate for cattle -> badger (between 0 and 1, lower is better)
  cattle.badger.rate <- sum(badger.genotype != pred.genotype2) / length(badger.genotype)
  
  return(c(badger.cattle.rate, cattle.badger.rate))
}

################################################################
#Function to calculate two-sided p-value from null distribution#
################################################################
calc_pvalue <- function(stat, nulldist){
  n <- length(nulldist)
  #count1 <- sum(nulldist <= stat)
  #count2 <- n - count1
  #return((min(count1, count2) * 2) / n)
  return(mean(nulldist <= stat)) # left one-sided p-value
}

#***************************************************************************************#

## Spatial-genotype analysis for observed data
obs.out <- calc_spatial_genotype(badgerdata = UniqueBadgers, cattledata = UniqueCattle)
obs.badger.cattle.rate <- obs.out[1]
obs.cattle.badger.rate <- obs.out[2]
rm(obs.out)

## Spatial-genotype analysis for permutation samples
reps <- 1000 
n <- nrow(obsdata)
perm.badger.cattle.rate <- rep(NA, times = reps)
perm.cattle.badger.rate <- rep(NA, times = reps)
i <- 1
while(i <= reps){
  print(i)
  permdata <- obsdata # obsdata is original data frame, with column indicating species
  # Permute spacies labels
  permdata$species <- permdata$species[sample(1:n, size = n, replace = F)]
  # Separate permuted badger and cattle data
  permbadger <- subset(permdata, species == 'B')
  permcattle <- subset(permdata, species == 'C')
  maxbadger <- max(table(permbadger$Genotype))
  maxcattle <- max(table(permcattle$Genotype))
  if(maxbadger >= 3 & maxcattle >= 3){
    # Perform spatial-genotype analysis on permuted data
    func.out <- calc_spatial_genotype(badgerdata = permbadger, cattledata = permcattle)
    # Assign results to permutation results vector
    perm.badger.cattle.rate[i] <- func.out[1]
    perm.cattle.badger.rate[i] <- func.out[2]
    # Increase counter
    i <- i + 1
  }
}

plot(density(perm.badger.cattle.rate), xlim = c(0, 1)) # density plot
#hist(perm.badger.cattle.rate, xlim = c(0, 1)) # histogram
abline(v = obs.badger.cattle.rate, col = 'red') # add the observed rate
calc_pvalue(stat = obs.badger.cattle.rate, nulldist = perm.badger.cattle.rate)

plot(density(perm.cattle.badger.rate), xlim = c(0, 1)) # density plot
#hist(perm.cattle.badger.rate, xlim = c(0, 1)) # histogram
abline(v = obs.cattle.badger.rate, col = 'red') # add the observed rate
calc_pvalue(stat = obs.cattle.badger.rate, nulldist = perm.cattle.badger.rate)

