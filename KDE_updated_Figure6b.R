library(MASS)

#set working directory
setwd("~/Kernel density estimates")

#read .csv file with data
TVRdata <- read.csv("MLVA_data.csv", header=TRUE, sep=",", 
                    stringsAsFactors=FALSE, na.strings = c("","NA"))

#create data frames with only shared genotypes data (4,6,122,297), select only coordinates
genotypes <- subset(TVRNew, Genotype %in% c(4, 6, 297),
                    select = c(Genotype, X.coord, y.coord))

colnames(genotypes) <- c("Genotype", "x", "y")

#95% probability contour
prob <- 0.95

getLevel <- function(x,y,prob=0.95) {
  kk <- MASS::kde2d(x,y)
  dx <- diff(kk$x[1:2])
  dy <- diff(kk$y[1:2])
  sz <- sort(kk$z)
  c1 <- cumsum(sz) * dx * dy
  approx(c1, sz, xout = 1 - prob)$y
}

#create x and y lims for plotting
head(obsdata$X.coord)
x <- c(305000, 330000)
y <- c(328000, 350000)
# Calculate kernel densities and 95% contour for Genotype 4 isolates
kk1 <- kde2d(genotypes[genotypes$Genotype==4, 2], 
             genotypes[genotypes$Genotype==4, 3],
             lims = c(x, y))
level1 <- getLevel(genotypes[genotypes$Genotype==4, 2], 
                   genotypes[genotypes$Genotype==4, 3])

#Calculate kernel densities and 95% contour for Genotype 6 isolates
kk2 <- kde2d(genotypes[genotypes$Genotype==6, 2], 
             genotypes[genotypes$Genotype==6, 3],
             #lims = c(range(genotypes$x), range(genotypes$y))
             lims = c(x, y))
level2 <- getLevel(genotypes[genotypes$Genotype==6, 2], 
                   genotypes[genotypes$Genotype==6, 3])

#Calculate kernel densities and 95% contour for Genotype 297 isolates
#bandwidth.nrd(genotypes[genotypes$Genotype==297, 2]) #identify bandwith for contour
kk3 <- kde2d(genotypes[genotypes$Genotype==297, 2], 
             genotypes[genotypes$Genotype==297, 3], h=4000, 
             #lims = c(range(genotypes$x), range(genotypes$y))
             lims = c(x, y))
level3 <- getLevel(genotypes[genotypes$Genotype==297, 2], 
                   genotypes[genotypes$Genotype==297, 3])

#Plot all spatial points
MASS::eqscplot(x = x,
               y = y, 
               type = 'n', xlab="Eastings", ylab="", 
               cex.lab=1.3, las=1, cex.axis=1)
mtext("Northings", side = 2, line = 5, las = 0)

points(UniqueBadgers$X.coord, UniqueBadgers$y.coord, 
       col="black", pch=19)
points(UniqueCattle$X.coord, UniqueCattle$y.coord, 
       col="darkgrey", pch=19)

# Create new column filled with default colour
genotypes$Colour="black"
# Set new column values to appropriate colours
genotypes$Colour[genotypes$Genotype==4]="red"
genotypes$Colour[genotypes$Genotype==297]="blue"
# Plot all points at once, using newly generated colours
points(genotypes$x, genotypes$y, pch=20,
       col=genotypes$Colour)


#plot contour lines for genotypes 4, 6, 297
contour(kk1, levels = level1, labels = prob, add = T, col = "red", lwd=2)
contour(kk2, levels = level2, labels = prob, add = T, col="green", lwd=2)
contour(kk3, levels = level2, labels = prob, add = T, col="blue", lwd=2)

pdf("outputFigure5_23082024_1.pdf", width=10, height=8)
layout(matrix(c(
  5, 1, 1, 6, 4, 4, 4, 4,
  5, 1, 1, 6, 4, 4, 4, 4,
  2, 2, 3, 3, 4, 4, 4, 4,
  2, 2, 3, 3, 4, 4, 4, 4), 
  ncol = 8, byrow = TRUE))
par(cex.axis = 1, mar = c(4, 4, 5, 2))
#Plot first 3 plots (heatmaps)
image(kk1)
title('MLVA4')
legend(x="right", legend=c("min", "med", "max"),fill=heat.colors(3))

image(kk2)
title('MLVA6')

image(kk3)
title('MLVA297')

#Plot last plot
MASS::eqscplot(x = x,
               y = y, 
               type = 'n', xlab="Eastings", ylab="Northings", 
               xaxt= 'n', yaxt = 'n',
               cex.lab=1.3, las=1, cex.axis=1)

points(UniqueCattle$X.coord, UniqueCattle$y.coord, 
       col="black", pch=19)
points(UniqueBadgers$X.coord, UniqueBadgers$y.coord, 
       col="darkgrey", pch=19)

#plot contour lines for genotypes 4, 6, 297
contour(kk1, levels = level1, labels = prob, add = T, col = "red", lwd=2)
contour(kk2, levels = level2, labels = prob, add = T, col="blue", lwd=2)
contour(kk3, levels = level2, labels = prob, add = T, col="orange", lwd=2)

#add legend
legend("topright", c("MLVA4", "MLVA6", "MLVA297"),
       #pch = 20, 
       lty = 1,
       col = c("red", "blue", "orange"), #bty = "n", 
       cex = 1)
legend("topleft", c("Cattle", "Badgers"),
       pch = 19, 
       #lty = 1,
       col = c("black", "grey"), #bty = "n", 
       cex = 1)

dev.off()
