#Kissling and Carl 2007 supplement1
#Appendix S1: How to construct SAR models in R

#---------------------------------------------------------------------------------------------------------------------#
# SIMULTANEOUS AUTOREGRESSIVE (SAR) MODELS IN R
#
# Code written by W. Daniel Kissling (danielkissling@web.de), for contact
# and further information see also: www.danielkissling.de
#
# This document provides annotated code for performing three different SAR model
# types (SARerr, SARlag, SARmix) with normally distributed data using the
# free software R (http://www.r-project.org/). To run the codes, copy and paste
# them into the R console ("script window"). Instructions and comments start
# with a number sign (#), and everything to the end of the line is recognized by R
# as a comment, not as a command. When setting the paths (see "Set the paths")
# one needs to specify where the data are located on your computer.
# The example is illustrated with the "error data" used by Kissling & Carl (2007)
# ("Appendix_S3_ErrorData.txt", see Appendix S3). In this dataset, 10
# realisations of the distribution of a virtual organism (organism1-10)
# are given, with the same mean, variance, and normally distributed errors.
# In the script below, we only use organism 1. The plotted correlograms
# correspond to Figure 2a of Kissling & Carl (2007)
#
# The following model specifications are considered:
# OLS:			ordinary least squares regression for comparison
# SAR types:		SARerr (= spatial error model)
#			SARlag (= lagged-response model)
#			SARmix (= mixed model)
# Neighbourhoods:   	distance 1.5
# Spatial weights:  	here illustrated with the row- standardised coding scheme
#                   		("W"), but other coding schemes such as binary ("B")
#                   		or variance-stabilizing ("S") can also be used.
#---------------------------------------------------------------------------------------------------------------------#

#Load packages necessary for analyses below
library(spdep)             #http://cran.r-project.org/src/contrib/PACKAGES.html
library(ncf)                # http://onb.ent.psu.edu/onb1/
library(here)
library(spatialreg)
# NOTE: R might require to install other packages on your computer,
# e.g. "spdep", "tripack", "maptools", "foreign", "sp", "SparseM", "boot",
# available at http://cran.r-project.org/src/contrib/PACKAGES.html




#Clean workspace
rm(list=ls())

#Set the paths (adjust the path as necessary for your computer)
path <-   here()
out.path<- here("outputs")
#plotpath<-paste(out.path, sep="")


#Read in data (see Appendix S3)
data <- read.table(here("data/Appendix_S3_ErrorData.txt"), header=T, sep="\t")



#------------------   Define coordinates, neighbourhoods, and spatial weights ----------------------------#


#Make a matrix of coordinates (X and Y coordinates)
coords<-cbind(data$X,data$Y)
coords<-as.matrix(coords)


#Define neighbourhood (here distance 1.5)
nb1.5<-dnearneigh(coords,0,1.5)

#######################
#Spatial weights, illustrated with coding style "W" (row standardized)
nb1.5.w<-nb2listw(nb1.5, glist=NULL, style="W", zero.policy=FALSE)


#-------------------------------------------  OLS model ----------------------------------------------------------#


#OLS model for organism 1
ols<-lm(data$organism1~data$rain+data$jungle)
summary(ols)
res.ols <- residuals(ols)

#######################
#Correlogram for OLS model residuals
cor.ols.res<-correlog(data$X, data$Y, z=residuals(ols), na.rm=T, increment=1, resamp=1)

#Set plotting options to plot correlogram
par(mar=c(5,5,2,0.1), mfrow=c(1,1))

#Plot correlogram
plot(cor.ols.res$correlation[1:20], type="b", pch=1, cex=1.2, lwd=1.5,
     ylim=c(-0.5, 1), xlab="distance", ylab="Moran's I", cex.lab=1.5, cex.axis=1.2)
abline(h=0)
title(main="OLS residuals", cex=1.5)

# annotate
legend(x=11, y=1, legend=c("Residuals OLS"), pch=c(1), bty="n", cex=1.2)


#----------------------------------------   SARerr model ---------------------------------------------------------#

#######################
#SARerr model with neighbourhood distance 1.5 and coding style "W"

#Specify SARerr model
sem.nb1.5.w<-errorsarlm(ols, listw=nb1.5.w)
summary(sem.nb1.5.w)
res.sem.nb1.5.w <- residuals(sem.nb1.5.w)

#######################
#Correlograms
cor.sem.nb1.5.w<-correlog(data$X, data$Y, z=residuals(sem.nb1.5.w), na.rm=T, increment=1, resamp=1)

#Set plotting options to plot correlogram
par(mar=c(5,5,2,0.1), mfrow=c(1,1))

#Plot correlogram
plot(cor.sem.nb1.5.w$correlation[1:20], type="b", pch=4, cex=1.2, lwd=1.5,
     ylim=c(-0.5, 1), xlab="distance", ylab="Moran's I", cex.lab=1.5, cex.axis=1.2)
abline(h=0)
title(main="Correlogram SARerr", cex=1.5)

#Annotate
legend(x=11, y=1, legend=c("Residuals SARerr"), pch=c(4), bty="n", cex=1.2)


#---------------------------------------   SARlag model ---------------------------------------------------------#

#######################
#SAR lag model with neighbourhood distance 1.5 and coding weight "W"

#Specify lag model
slm.nb1.5.w<-lagsarlm(ols, listw=nb1.5.w, type="lag")
summary(slm.nb1.5.w)
res.slm.nb1.5.w <- residuals(slm.nb1.5.w)

#######################
#Correlogram
cor.slm.nb1.5.w<-correlog(data$X, data$Y, z=residuals(slm.nb1.5.w), na.rm=T, increment=1, resamp=1)

# Set plotting options to plot correlogram
par(mar=c(5,5,2,0.1), mfrow=c(1,1))

#Plot correlogram
plot(cor.slm.nb1.5.w$correlation[1:20], type="b", pch=2, cex=1.2, lwd=1.5,
     ylim=c(-0.5, 1), xlab="distance", ylab="Moran's I", cex.lab=1.5, cex.axis=1.2)
abline(h=0)
title(main="Correlogram SAR lag", cex=1.5)

#Annotate
legend(x=11, y=1, legend=c("Residuals SAR lag"), pch=c(2), bty="n", cex=1.2)


#----------------------------------------------   SARmix model -------------------------------------------------#

#######################
#SARmix model with neighbourhood distance 1.5 and coding style "W"

#Specify SARmix model
smm.nb1.5.w<-lagsarlm(ols, listw=nb1.5.w, type="mixed")
summary(smm.nb1.5.w)
res.smm.nb1.5.w <- residuals(smm.nb1.5.w)

#######################
#Correlogram
cor.smm.nb1.5.w<-correlog(data$X, data$Y, z=residuals(smm.nb1.5.w), na.rm=T, increment=1, resamp=1)

# Set plotting options to plot correlogram
par(mar=c(5,5,2,0.1), mfrow=c(1,1))

#Plot correlogram
plot(cor.smm.nb1.5.w$correlation[1:20], type="b", pch=3, cex=1.2, lwd=1.5,
     ylim=c(-0.5, 1), xlab="distance", ylab="Moran's I", cex.lab=1.5, cex.axis=1.2)
abline(h=0)
title(main="Correlogram SARmix", cex=1.5)

#Annotate
legend(x=11, y=1, legend=c("Residuals SAR mix"), pch=c(3), bty="n", cex=1.2)





#---------------------------------------   Plot all examples together -------------------------------------------#

#######################
#Correlogram of all model residuals (corresponds to Figure 2a from Kissling & Carl 2007)

# first OLS residuals
plot(cor.ols.res$correlation[1:20], type="b", pch=1, cex=1.5, lwd=1.5,
     ylim=c(-0.3, 1), xlab="Distance class", ylab="Moran's I", cex.lab=1.5, cex.axis=1.5)
abline(h=0)

# then SARlag model residuals
points(cor.slm.nb1.5.w$correlation[1:20], pch=2, cex=1.2)
lines(cor.slm.nb1.5.w$correlation[1:20], lwd=1.5)

# then SARmix model residuals
points(cor.smm.nb1.5.w$correlation[1:20], pch=3, cex=1.2)
lines(cor.smm.nb1.5.w$correlation[1:20], lwd=1.5)

# then SARerr model residuals
points(cor.sem.nb1.5.w$correlation[1:20], pch=4, cex=1.2)
lines(cor.sem.nb1.5.w$correlation[1:20], lwd=1.5)

# annotate legend
legend(x=11, y=1.0, legend=c("OLS residuals", "SAR lag residuals",
                             "SAR mix residuals", "SAR err residuals"), pch=c(1, 2, 3, 4),
       bty="n", cex=1.1)


#---------------------   Other SAR models with different spatial weights ----------------------------------#
# Instead of using the row standardised coding style "W" as above, the three SAR models (SARlag,
# SARerr, SARmix) can also be calculated with coding styles "B" (= binary) or "S"
# (= variance-stabilizing). Use the code as above and replace in row standardised neighbourhood
# structure (nb1.5.w) style="W" with style="B" or style="S". You can also include different
# neighbourhood distances in your spatial weights matrices by replacing 1.5 with e.g. 1 or 2 when
# defining the neighbourhood.
# See "listw" in function lagsarlm() or errorsarlm() for more details.
#---------------------------------------------------------------------------------------------------------------------

