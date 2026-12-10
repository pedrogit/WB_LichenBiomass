### R code for manuscript "Statistical prediction of patterns of terrestrial lichen biomass recovery following boreal wildfires"

# Authors: Geneviève É Degré-Timmons, Ruth J Greuel , Geneviève É Degré-Timmons , Jennifer L Baltzer, Jill F Johnstone, Eliot JB McIntire, Nicola J Day 2,5 , Sarah J Hart 1,6 , Philip D McLoughlin 1 , Fiona KA Schmiegelow 7 , Merritt R Turetsky, Alexandre Truchon-Savard, Mario D van Telgen and Steven G Cumming

# Script produced with R version 3.5.2 (2016)

library(psych)
citation("psych")

library(ggplot2)
citation("ggplot2")

library(lmtest)
citation("lmtest")

library(ggsci)
citation("ggsci")

library(ggpubr)
citation("ggpubr")

#################################################################################################################################
##                                                     Allometric equations                                                    ##
#################################################################################################################################

#Load data from Dryad data repository and save as .csv
setwd('C:/Users/ANCAG6/OneDrive - Université Laval/LICHEN_project/CIMP/Genevieve_paper/lichen_dataset')
SKall <- read.csv("Destructive_biomass_sample_SK.csv", header = TRUE, sep = ";")
NTall <- read.csv("Destructive_biomass_sample_NT.csv", header = TRUE, sep = ";")
allspp <- rbind(SKall, NTall)

#################################################################################################################################
##                              Determine ratio total to live ratio for SK descructive samples                                 ##
#################################################################################################################################

plot((SKall$weight.L/SKall$weight.total)~SKall$weight.L, xlab = "Live biomass", ylab = "live biomass/total biomass")
summary(lm((SKall$weight.L/SKall$weight.total)~SKall$weight.L))
abline(lm((SKall$weight.L/SKall$weight.total)~SKall$weight.L))

#################################################################################################################################
##      Linear allometric equation for area-based and volume-based estimation of pooled lichen species biomass (figure 2)      ##
#################################################################################################################################

allspp$acronym1 <- ordered(allspp$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))

### Include prefered caribou forage (i.e. C.mitis, C.stellaris, C.rangiferina and C.uncialis)

Cladinaspp <- subset(allspp, species == "C.mitis"|
                             species == "C.rangiferina"|
                             species == "C.stellaris"|
                             species == "C.uncialis")

# Pool lichen species
Cladinasppsum <- Cladinaspp
Cladinasppsum$ecoprovince <- as.character(Cladinasppsum$ecoprovince)
Cladinasppsum$acronym <- as.character(Cladinasppsum$acronym)
Cladinasppsum$areacmsq <- as.numeric(Cladinasppsum$areacmsq)
Cladinasppsum <- Cladinasppsum[,c("plot.bag", "ecoprovince", "acronym","acronym1","cover", "pcdec", "areacmsq", "depth.L", "vol.L",  "weight.L", "areaperaream2", "volperaream2.L", "bmperaream2.L")] #Select commun column for both ecozones
Cladinaspp_aggregate <- aggregate(.~plot.bag+ecoprovince+acronym+acronym1, FUN = sum, data = Cladinasppsum)

# Descriptive statistics
describeBy(Cladinaspp_aggregate$bmperaream2.L, group = Cladinaspp_aggregate$ecoprovince) 

## Area-based allometric equation
dec1bmm2 <- lm(bmperaream2.L ~areaperaream2+0, data = Cladinaspp_aggregate) #Coerce these to a zero-intercept as if there is no percent cover there should be no biomass.. 
summary(dec1bmm2) 

# Check model
plot(dec1bmm2)
bptest(dec1bmm2, ~areaperaream2, data = Cladinaspp_aggregate, studentize = TRUE) #Breuch Pagan test
anova (dec1bmm2, test="Chi")
resp.res <- residuals(dec1bmm2, type = "response")
resp.res2 <- Cladinaspp_aggregate$bmperaream2.L- dec1bmm2$fitted
all.equal(resp.res, resp.res2)

# Function to calculate 95% confidence interval
predConf <- function(dat, mod) {
  pred <- predict(mod, interval = "confidence")
  df <- cbind(dat, pred)
  return(df)
}

df <- predConf(Cladinaspp_aggregate, dec1bmm2) # Calculate 95% condifence interval

## Volume-based allometric equation
vol1bmm2 <- lm(bmperaream2.L ~volperaream2.L+0, data = Cladinaspp_aggregate)
summary(vol1bmm2)

# Check model
plot(vol1bmm2)
bptest(vol1bmm2, ~volperaream2.L, data = Cladinaspp_aggregate, studentize = TRUE) #Breuch Pagan test
anova (vol1bmm2, test="Chi")

dfV <- predConf(Cladinaspp_aggregate, vol1bmm2) #Calculate 95% condifence interval

cor(Cladinaspp_aggregate$areaperaream2, Cladinaspp_aggregate$volperaream2.L)^2 #Correlation

#Interaction between ecoprovince and area or volume
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = Cladinaspp_aggregate)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince,  data = Cladinaspp_aggregate)
anova(a) 
anova(v) 
summary(a)
summary(v)


## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of pooled lichen species biomass

#Function to extract text label in graph
textlab <- function(mod,dat){
  a <- signif(coef(mod)[1], digits = 2) #equation
  r <- summary(mod)$r.squared #Calculate R.squared
  r <- format(round(r, 2), nsmall = 2) #Adjust decimals
  n <- nrow(dat)
  textL <- paste("y = ",a, "x", " ; ", "R?: ", r," \n", "n = ", n ,  sep="")
  return(textL)
}

textlaba <- textlab(dec1bmm2, Cladinaspp_aggregate)

area <- ggplot(data=df, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,1500)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,10500)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = acronym1), size = 1.2) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.6) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 1200, x =1000, hjust =0, label = textlaba), color="black", size=6) +
   geom_text(aes(y= 1400, x =1000, hjust =0, label = "a"), color="black", size=12) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14,face="bold"))+
  theme(legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2,Cladinaspp_aggregate)

volume <-ggplot(data=dfV, aes(x=volperaream2.L, y=bmperaream2.L )) + 
          scale_y_continuous(expand = c(0, 0), limits = c(0,1500)) +
          scale_x_continuous(expand = c(0, 0), limits = c(0,90000)) +
          geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
          geom_point(aes(colour = factor(acronym1)), size = 1.2) +
          labs(colour = "Ecoprovince")+
          geom_line(aes(y = fit), color = "black", size = 0.6) +
          xlab(paste("Lichen volume per area (cm?/m?)")) +
          ylab("none")+
          geom_text(aes(y= 1200, x =10000, hjust =0, label = textlabv), color="black", size=6) +
          geom_text(aes(y= 1400, x =10000, hjust =0, label = "b"), color="black", size=12) +
          theme_classic()+
          theme(axis.text=element_text(size=12),
                axis.title.x=element_text(size=14,face="bold"))+
          theme(axis.title.y=element_blank())+
          theme(legend.title = element_text(size = 12), 
                legend.text = element_text(size = 14))+ 
          scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))  

ggpubr::ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right") # Create panel
ggsave("Figure3_allom_panel.tiff", units = "in", width = 14, height = 7, dpi = 600)

#################################################################################################################################
##     Linear allometric equations for area-based and volume based estimation of for each morphological group (Appendix S6)    ##
#################################################################################################################################

### Subset to create equations for individual morphological groups

C.mitis <- allspp[(allspp$species == "C.mitis"),]
C.stellaris <- allspp[(allspp$species == "C.stellaris"),]
C.rangiferina <- allspp[(allspp$species == "C.rangiferina"),]
C.uncialis <- allspp[(allspp$species == "C.uncialis"),]
Cladonia <- allspp[(allspp$species == "Cladonia"),] # Cup form only
Stereocaulon <- allspp[(allspp$species == "Stereocaulon"),]
Cetraria <- allspp[(allspp$species == "Cetraria"),]
Flavocetraria <- allspp[(allspp$species == "Flavocetraria"),]

## Cladonia mitis (grouped with Cladonia arbuscula)

# Area-based allometric equation
dec1bmm2CM <- lm(bmperaream2.L ~areaperaream2+0, data = C.mitis) 
summary(dec1bmm2CM) 

# Check model plot(dec1bmm2CM)
bptest(dec1bmm2CM, ~areaperaream2, data = C.mitis, studentize = TRUE) #Breuch Pagan test

dfCMa <- predConf(C.mitis, dec1bmm2CM) #Calculate 95% confidence interval

## Volume-based allometric equation
vol1bmm2CM <- lm(bmperaream2.L ~volperaream2.L+0, data = C.mitis)

# Check model
summary(vol1bmm2CM)
plot(vol1bmm2CM)
bptest(vol1bmm2CM, ~volperaream2.L, data = C.mitis, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCMv <- predConf(C.mitis, vol1bmm2CM)

## Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = C.mitis)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = C.mitis)
anova(a) 
anova(v)
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of C.mitis biomass (Figure S1)

textlaba <- textlab(dec1bmm2CM, dfCMa)

area <- ggplot(data= dfCMa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,700)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,10000)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = acronym1), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 575, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 650, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=3),
        axis.title=element_text(size=7,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2CM, dfCMv)

volume <- ggplot(data= dfCMv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,1000)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,75000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 820, x =10000, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 928, x =10000, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=3),
        axis.title.x=element_text(size=7,face="bold"))+
  theme(axis.title.y=element_blank())+
  theme(legend.title = element_text(size = 8), 
                legend.text = element_text(size = 6))+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_C_mitis.tiff", units = "in", width = 14, height = 7, dpi = 600)
## Cladonia stellaris

# Area-based allometric equations
dec1bmm2CS <- lm(bmperaream2.L ~areaperaream2+0, data = C.stellaris) 

#Check model
summary(dec1bmm2CS)
plot(dec1bmm2CS)
bptest(dec1bmm2CS, ~areaperaream2, data = C.stellaris, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCSa <- predConf(C.stellaris, dec1bmm2CS) 

# Volume-based allometric equations
vol1bmm2CS <- lm(bmperaream2.L ~volperaream2.L+0, data = C.stellaris)
summary(vol1bmm2CS) 

# Check model
plot(vol1bmm2CS)
bptest(vol1bmm2CS, ~volperaream2.L, data = C.stellaris, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCSv <- predConf(C.stellaris, vol1bmm2CS) 

## Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = C.stellaris)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = C.stellaris)
anova(a) 
anova(v) 
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of C.Stellaris biomass (Figure S2)
textlaba <- textlab(dec1bmm2CS, dfCSa)

area <- ggplot(data=dfCSa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,700)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,10000)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = acronym1), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 575, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 650, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
                legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2CS, dfCSv)

volume <- ggplot(data=dfCSv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,1000)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,75000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 820, x =10000, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 928, x =10000, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title.x=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(axis.title.y=element_blank())+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_C_stellaris.tiff", units = "in", width = 14, height = 7, dpi = 600)

## Cladonia uncialis

# Area-based allometric equation

dec1bmm2CU <- lm(bmperaream2.L ~areaperaream2+0, data = C.uncialis) 
summary(dec1bmm2CU)

# Check model 
plot(dec1bmm2CU)
bptest(dec1bmm2CU, ~areaperaream2, data = C.uncialis, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCUa <- predConf(C.uncialis, dec1bmm2CU)

## Volume-based allometric equation
vol1bmm2CU <- lm(bmperaream2.L ~volperaream2.L+0, data = C.uncialis)
summary(vol1bmm2CU)

# Check model
plot(vol1bmm2CU)
bptest(vol1bmm2CU, ~volperaream2.L, data = C.uncialis, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCUv <- predConf(C.uncialis, vol1bmm2CU)

# Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = C.uncialis)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = C.uncialis)
anova(a) 
anova(v)
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of C.uncialis biomass (Figure S3)
textlaba <- textlab(dec1bmm2CU, dfCUa)

area <- ggplot(data=dfCUa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,500)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,8000)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = acronym1), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 375, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 450, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
   theme(legend.title = element_text(size = 8), 
         legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2CU, dfCUv)

volume <- ggplot(data=dfCUv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,500)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,20000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 375, x =2500, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 450, x =2500, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title.x=element_text(size=8,face="bold"))+
  theme(axis.title.y=element_blank())+
   theme(legend.title = element_text(size = 8), 
         legend.text = element_text(size = 6))+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_C_uncialis.tiff", units = "in", width = 14, height = 7, dpi = 600)

### Cladonia rangiferina (grouped with Cladonia stygia)

## Area-based allometric equation
dec1bmm2CR <- lm(bmperaream2.L ~areaperaream2+0, data = C.rangiferina) 
summary(dec1bmm2CR) 

# Check model
plot(dec1bmm2CR)
bptest(dec1bmm2CR, ~areaperaream2, data = C.rangiferina, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCRa <- predConf(C.rangiferina, dec1bmm2CR)

## Volume-based allometric equation
vol1bmm2CR <- lm(bmperaream2.L ~volperaream2.L+0, data = C.rangiferina)
summary(vol1bmm2CR) 

# Check model
plot(vol1bmm2CR)
bptest(vol1bmm2CR, ~volperaream2.L, data = C.rangiferina, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCRv <- predConf(C.rangiferina, vol1bmm2CR)

## Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = C.rangiferina)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = C.rangiferina)
anova(a) 
anova(v) 
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of C.rangiferina biomass (Figure S4)

textlaba <- textlab(dec1bmm2CR, dfCRa)

area <- ggplot(data=dfCRa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,1000)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,8500)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 820, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 928, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
   theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2CR, dfCRv)

volume <- ggplot(data=dfCRv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,1000)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,50000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 820, x =10000, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 928, x =10000, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title.x=element_text(size=8,face="bold"))+
  theme(axis.title.y=element_blank())+
   theme(legend.title = element_text(size = 8), 
         legend.text = element_text(size = 6))+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_C_rangiferina.tiff", units = "in", width = 14, height = 7, dpi = 600)

### Flavocetraria spp.

## Area-based allometric equation
dec1bmm2F <- lm(bmperaream2.L ~areaperaream2+0, data = Flavocetraria) 
summary(dec1bmm2F)

# Check model
plot(dec1bmm2F)
bptest(dec1bmm2F, ~areaperaream2, data = Flavocetraria, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfFa <- predConf(Flavocetraria, dec1bmm2F)

## Volume-based allometric equation
vol1bmm2F <- lm(bmperaream2.L ~volperaream2.L+0, data = Flavocetraria)
summary(vol1bmm2F)

# Check model
plot(vol1bmm2F)
bptest(vol1bmm2F, ~volperaream2.L, data = Flavocetraria, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfFv <- predConf(Flavocetraria, vol1bmm2F)

# Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~  areaperaream2+ ecoprovince + areaperaream2*ecoprovince, data = Flavocetraria)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = Flavocetraria)
anova(a) 
anova(v) 
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of Flavocetraria biomass (Figure S5)
textlaba <- textlab(dec1bmm2F, dfFa)

area <- ggplot(data=dfFa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,500)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,8500)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 400, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 450, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
         legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2F, dfFv)

volume <- ggplot(data=dfFv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,500)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,30000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 400, x = 5000, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 450, x = 5000, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title.x=element_text(size=8,face="bold"))+
  theme(axis.title.y=element_blank())+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_Flavocetraria.tiff", units = "in", width = 14, height = 7, dpi = 600)

### Cetraria spp.

## Area-based allometric equation

dec1bmm2C <- lm(bmperaream2.L ~areaperaream2+0, data = Cetraria) 
summary(dec1bmm2C)

# Check model
plot(dec1bmm2C)
bptest(dec1bmm2C, ~areaperaream2, data = Cetraria, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCa <- predConf(Cetraria, dec1bmm2C)

## Volume-based allometric equation
vol1bmm2C <- lm(bmperaream2.L ~volperaream2.L+0, data = Cetraria)
summary(vol1bmm2C) 

# Check model 
plot(vol1bmm2C)
bptest(vol1bmm2C, ~volperaream2.L, data = Cetraria, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfCv <- predConf(Cetraria, vol1bmm2C)

## Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = Cetraria)
v <- lm(bmperaream2.L ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = Cetraria)
anova(a) 
anova(v) 
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of Cetraria biomass (Figure S6)
textlaba <- textlab(dec1bmm2C, dfCa)

area <- ggplot(data=dfCa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,150)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,4500)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 120, x =500, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 140, x =500, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2C, dfCv)

volume <- ggplot(data=dfCv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,75)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,5000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 60, x =500, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 70, x =500, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title.x=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(axis.title.y=element_blank())+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_Cetraria.tiff", units = "in", width = 14, height = 7, dpi = 600)

### Stereocaulon spp.

## Area-based allometric equation

dec1bmm2S <- lm(bmperaream2.L ~areaperaream2+0, data = Stereocaulon) 
summary(dec1bmm2S)

# Check model
plot(dec1bmm2S)
bptest(dec1bmm2S, ~areaperaream2, data = Stereocaulon, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfSa <- predConf(Stereocaulon, dec1bmm2S)

## Volume-based allometric equation 
vol1bmm2S <- lm(bmperaream2.L ~volperaream2.L+0, data = Stereocaulon)
summary(vol1bmm2S) 

# Check model
plot(vol1bmm2S)
bptest(vol1bmm2S, ~volperaream2.L, data = Stereocaulon, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfSv <- predConf(Stereocaulon, vol1bmm2S)

## Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~  areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = Stereocaulon)
v <- lm(bmperaream2.L  ~ volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = Stereocaulon)
anova(a) 
anova(v) 
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of Stereocaulon biomass (Figure D7)

textlaba <- textlab(dec1bmm2S, dfSa)

area <- ggplot(data=dfSa, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,700)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,7500)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 550, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 650, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2S, dfSv)

volume <- ggplot(data=dfSv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,700)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,25000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 550, x =2500, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 650, x =2500, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(axis.title.y=element_blank())+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_Stereocaulon.tiff", units = "in", width = 14, height = 7, dpi = 600)

### Cladonia spp. (cup form)

## Area-based allometric equation
dec1bmm2Cl <- lm(bmperaream2.L ~areaperaream2+0, data = Cladonia) 
summary(dec1bmm2Cl) 

# Check model
plot(dec1bmm2Cl)
bptest(dec1bmm2Cl, ~areaperaream2, data = Cladonia, studentize = TRUE) #Breuch Pagan test

# Calculate 95% conficence interval
dfCla <- predConf(Cladonia, dec1bmm2Cl)

## Volume-based allometric equation
vol1bmm2Cl <- lm(bmperaream2.L ~volperaream2.L+0, data = Cladonia)
summary(vol1bmm2Cl) 

# Check model
plot(vol1bmm2Cl)
bptest(vol1bmm2Cl, ~volperaream2.L, data = Cladonia, studentize = TRUE) #Breuch Pagan test

# Calculate 95% confidence interval
dfClv <- predConf(Cladonia, vol1bmm2Cl)

## Test for interaction between biomass and ecoprovince
a <- lm(bmperaream2.L ~ areaperaream2 + ecoprovince + areaperaream2*ecoprovince, data = Cladonia)
v <- lm(bmperaream2.L ~  volperaream2.L + ecoprovince + volperaream2.L*ecoprovince, data = Cladonia)
anova(a) 
anova(v) 
summary(a)
summary(v)

## Graph of linear allometric equation for (1) area-based and (2) volume-based estimation of Cladonia biomass (Figure S8)

textlaba <- textlab(dec1bmm2Cl, dfCla)

area <- ggplot(data=dfCla, aes(x=areaperaream2, y=bmperaream2.L))+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0,600)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,7500)) +
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen cover per area (cm?/m?)")) +
  ylab(paste("Measured lichen biomass (g/m?)",sep=" ")) +
  geom_text(aes(y= 500, x =1000, hjust =0, label = textlaba), color="black", size=3) +
   geom_text(aes(y= 575, x =1000, hjust =0, label = "a"), color="black", size=6) +
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(legend.position = "none")

textlabv <- textlab(vol1bmm2Cl, dfClv)

volume <- ggplot(data=dfClv, aes(x=volperaream2.L, y=bmperaream2.L )) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0,600)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,40000)) + 
  geom_ribbon(aes(ymin = lwr, ymax =upr), fill = "grey70", alpha = 0.5)+
  geom_point(aes(colour = factor(acronym1)), size = 1) +
  labs(colour = "Ecoprovince")+
  geom_line(aes(y = fit), color = "black", size = 0.5) +
  xlab(paste("Lichen volume per area (cm?/m?)")) +
  ylab("none")+
  geom_text(aes(y= 500, x =5000, hjust =0, label = textlabv), color="black", size=3) +
  geom_text(aes(y= 575, x =5000, hjust =0, label = "b"), color="black", size=6) +
  theme_classic()+
  theme(axis.text=element_text(size=6),
        axis.title.x=element_text(size=8,face="bold"))+
  theme(legend.title = element_text(size = 8), 
        legend.text = element_text(size = 6))+
  theme(axis.title.y=element_blank())+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) 

ggarrange(area, volume, ncol=2, nrow=1, common.legend = TRUE, legend="right")
ggsave("AppendixS6_allom_Cladonia.tiff", units = "in", width = 14, height = 7, dpi = 600)

##################################################################################################################################
##                              Descriptive statistics (i.e. zero vs non-zeroes mean; Table 4)                                  ##
##################################################################################################################################

library(psych)
citation("psych")

dat <- read.csv("Lichen_data_NT.csv", header = TRUE, sep = ";")

### Including zeroes
describe(dat$kgha.volperm2)
describeBy(dat$kgha.volperm2, list(dat$ecoprovince), mat = TRUE)
describeBy(dat$kgha.volperm2, list(dat$standtype), mat = TRUE)

### Excluding zeroes
dat.non_zero <- subset(dat, non_zero == 1)

describe(dat.non_zero$kgha.volperm2)
describeBy(dat.non_zero$kgha.volperm2, list(dat.non_zero$ecoprovince), mat = TRUE)
describeBy(dat.non_zero$kgha.volperm2, list(dat.non_zero$standtype), mat = TRUE)

##################################################################################################################################
##                                               Age distribution (Appendix S3)                                                 ##
##################################################################################################################################

library(dplyr)
citation("dplyr")

library(ggplot2)
citation("ggplot2")

library(ggsci)
citation("ggsci")

site <- subset(dat, !duplicated(plot)) 
site <- select(site, c("acronym1", "TSSRF"))
site$acronym1 <- ordered(site$acronym1, levels=c("NTps", "NTs", "NTpn"))

number <- site %>% 
  as_tibble() %>% 
  group_by(acronym1, TSSRF) %>% 
  dplyr::summarize(sum = n())
n <-as.data.frame(number)
names(n)[names(n)=="acronym1"]  <- "Ecoprovince"    
levels(n$Ecoprovince) <- c("NT[PS]", "NT[S]", "NT[PN]")

ggplot(n, aes(x = TSSRF, y=sum, fill = Ecoprovince)) +
  geom_bar(stat = 'identity')+
  scale_fill_jco(labels = c((bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN]))) +
  facet_wrap(~Ecoprovince, ncol =  2, nrow = 2,scales = "free", labeller= label_parsed)+
  scale_y_continuous(expand = c(0, 0), limits = c(0,20)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,250)) +
  xlab(paste("Stand age")) +
  ylab(paste("Number of sites",sep=" ")) +
  labs(colour = "Ecoprovince")+
  theme(panel.background = element_blank(), panel.border = element_blank(), panel.grid.major = element_blank(),  panel.grid.minor = element_blank(), axis.line = element_line(colour = "grey")) +
  theme(legend.position = "bottom")
ggsave("AppendixS3_Age_distribution.tiff", units = "in", width = 14, height = 7, dpi = 600)

##################################################################################################################################
##                                                 Two-stage hurdle model                                                       ##
##################################################################################################################################

library(ggplot2)
citation("ggplot2")

library(nlme)
citation("nlme")

library(dplyr)
citation("dplyr")

library(gridExtra)
citation("gridExtra")

library(ggsci)
citation("ggsci")

library(ggpubr)
citation("ggpubr")

library(AICcmodavg)
citation("AICcmodavg")

library(lemon)
citation("lemon")

library(forcats)
citation("forcats")

library(DHARMa)
citation("DHARMa")

library(jtools)
citation("jtools")

library(lattice)
citation("lattice")

###First component of the hurdle mode: Generalized linear model (GLM)

## Create mean centered latitude (xLat) and normalized latitude divided be standard deviation
dat$xLat <- dat$latitude - mean(dat$latitude)
dat$xLatN <- dat$xLat/sqrt(var(dat$xLat))

## Candidate models 

g1 <- glm(non_zero ~ 1, data = dat, family = binomial(link = logit))
g2 <- glm(non_zero ~ ecoprovince*standtype + TSSRF, data = dat, binomial(link = logit))
g3 <- glm(non_zero ~ ecoprovince + standtype + TSSRF, data = dat, binomial(link = logit))
g4 <- glm(non_zero ~ standtype + TSSRF + xLatN, data = dat, binomial(link = logit))
g5 <- glm(non_zero ~ standtype*xLatN + TSSRF , data = dat, binomial(link = logit))
g6<- glm(non_zero ~ standtype + xLatN*TSSRF , data = dat, binomial(link = logit))
g7 <- glm(non_zero ~ standtype*TSSRF + xLatN, data = dat, binomial(link = logit))
g8 <- glm(non_zero ~ standtype*TSSRF+ecoprovince, data = dat, binomial(link = logit))
g9 <- glm(non_zero ~ standtype*TSSRF, data = dat, binomial(link = logit))

AIC(g1,g2,g3,g4,g5,g6,g7,g8,g9)

# Selected candidate models (i.e. Discrete variable models only)
Liv_mod <- list()
Liv_mod[[1]] <- glm(non_zero ~ 1, data = dat, family = binomial(link = logit))
Liv_mod[[2]] <- glm(non_zero ~ ecoprovince*standtype + TSSRF, data = dat, binomial(link = logit))
Liv_mod[[3]] <- glm(non_zero ~ ecoprovince + standtype + TSSRF, data = dat, binomial(link = logit))
Liv_mod[[4]] <- glm(non_zero ~ standtype*TSSRF+ecoprovince, data = dat, binomial(link = logit))
Liv_mod[[5]] <- glm(non_zero ~ standtype*TSSRF, data = dat, binomial(link = logit))

Model_names <- c("Base","ecoprovince~standtype + standage","ecoprovince + standtype + standage","standtype~standage + ecoprovince","standtype~standage")

aictable <- aictab(cand.set = Liv_mod, modnames = Model_names)

(bin_coef <- plogis(coef(g1)[[1]])) 
(gamma_coef <- exp(coef(g2)[[1]]))
plogis(confint(g1))
exp(confint(g2))

anova(g2, test = 'Chisq')
summ(g2)

# Check model
hist(resid(g2))
plot(g2)
simOutput.g2 <- simulateResiduals(fittedModel = g2)
plot(simOutput.g2)
testResiduals(simOutput.g2)
testDispersion(simOutput.g2)
countOnes <- function(x) sum(x ==1)
testGeneric(simOutput.g2, summary = countOnes, alternative = "greater")
testUniformity(simulationOutput = simOutput.g2)

## Graph of probalilites of lichen presence through time (Figure 3)
dat$standtype <- as.factor(dat$standtype)
dat$ecoprovince <- as.factor(dat$ecoprovince)

predstand <- expand.grid(TSSRF = c(0:241), standtype = levels(dat$standtype), ecoprovince = levels(dat$ecoprovince))
predstand$Ppred <- predict(g2, newdata = predstand)
predstand$Pprob <- exp(predstand$Ppred)/(1+exp(predstand$Ppred))

predstand$acronym1 <- dat$acronym1[match(predstand$ecoprovince,dat$ecoprovince)]
predstand$acronym1 <- ordered(predstand$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))
predstand$standtype <- ordered(predstand$standtype, levels=c("Conifer mix", "Jack pine", "Poorly-drained spruce", "Well-drained spruce", "Deciduous", "Deciduous-conifer mix", "Larch"))
dat$standtype <- ordered(dat$standtype, levels=c("Conifer mix", "Jack pine", "Poorly-drained spruce", "Well-drained spruce", "Deciduous", "Deciduous-conifer mix", "Larch"))

# Subset to remove NTpn from Deciduous-conifer mix and Larch 
predsforplotglm <- predstand %>% 
  filter(!(acronym1 == "NTpn" & (standtype == "Deciduous"| standtype =="Deciduous-conifer mix"|standtype =="Larch"))&!(acronym1 == "NTs"& standtype == "Larch")&!(acronym1 == "SKs"& standtype == "Larch"))

ggplot(predsforplotglm, aes(x= TSSRF, y = Pprob, col = acronym1)) +
  geom_line(size =0.8) + 
  geom_point(data = dat, size = 0.8, aes(x= TSSRF, y = non_zero, colour = acronym1))+#Add observation value
  xlab(paste("Stand age")) +
  ylab(paste("Probability of lichen presence",sep=" ")) +
  scale_y_continuous(limits = c(0,1),breaks = c(0,0.2,0.4,0.6,0.8,1.0))+
  scale_x_continuous(expand = c(0, 0), limits = c(0,255)) +
  theme(strip.background = element_rect(fill = 'grey', colour = NA, size = NA))+ 
  theme(strip.text.x = element_text(size=12))+
  theme(axis.text = element_text(size = 12),
        axis.title=element_text(size=14,face="bold"))+
  theme(panel.background = element_blank(), 
        panel.border = element_blank(), 
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"))+# Change axis line
  theme(legend.position = "bottom")+ 
  theme(legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12))+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+
  labs(colour = "Ecoprovince")+
  coord_capped_cart(bottom='both', left='both')+
  facet_wrap(~ standtype,ncol = 4, scales='free') 
ggsave("Figure4_glm.tiff", units = "in", width = 14, height = 7, dpi = 600)

###Second component of the hurdle mode: Logistic growth model

## Restrict analysis to lichen-bearing stand types and conditional on lichen presence
Conifer <- dat[!(dat$standtype=="Larch" | dat$standtype == "Deciduous" | dat$standtype == "Deciduous-conifer mix"),]
Conifer <- droplevels(Conifer)
levels(Conifer$standtype)
Conifer.non_zero <- subset(Conifer, non_zero == 1)

## Create function for logistic growth model
# @dat: data to use
# @par: list parameters (e.g. par = list(alpha~standtype*ecoprovince, xmid~standtype, scal~1))
# @svec: Starting values (1st: estimated from descriptive statistics; 2nd (fitted): output values 'summary(mX)')
# nlme: Logistic growth function
# random: Nested random factors (i.e. plot within stand type)
# weights: Account for heterogeneous sampling variance among study designs

fitNLME <- function(dat, par, svec) {
  nlme(kgha.volperm2 ~ (alpha/(1 + exp((xmid - TSSRF)/scal))),
       data =  dat,
       fixed = par,
       random = alpha~1|plot,
       method = "REML",
       weights = varIdent(form = ~ 1 | design),
       start =  list(fixed = with(svec, c(alpha, xmid, scal))),
       verbose = TRUE,
       control=list(tolerance=100, opt = "nlm"))
} 

## Discrete variable models
# alpha~standtype + ecoprovince, xmid~standtype, scal~1 (m1)

temp<-length(coef(lm(kgha.volperm2~ ecoprovince + standtype,Conifer.non_zero))) #Starting values lenght

svec.1 <- list(
  alpha = mean(dat.non_zero$kgha.volperm2),
  xmid = median(dat.non_zero$TSSRF),
  scal = sd(dat.non_zero$kgha.volperm2)
)

start_values <- with(svec.1, c(alpha, xmid, scal))

m1 <- fitNLME(dat = Conifer.non_zero, 
              par = list(alpha~ecoprovince + standtype, xmid~standtype, scal~1), 
              svec = svec.1)
summary(m1)

svec.1.fit <-  list(alpha = c(1324,-747,-548,-829,#Starting values based on output values from the previous model (m1)
                               32,826,156),
                     xmid=c(47,-19,10,-8),
                     scal=c(3))

m1.fit <- fitNLME(dat = Conifer.non_zero, 
                  par = list(alpha~ecoprovince + standtype, xmid~standtype, scal~1), 
                  svec = svec.1.fit)

summary(m1.fit) 
anova(m1.fit, test = 'Chisq')

# alpha~standtype + ecoprovince, xmid~ecoprovince, scal~1 (m2)

svec.2 <-  list(alpha = c(1324,-747,750,700,
                           650,800,1500),
                xmid= c(45,25,30,40),
                scal= 3 )

m2 <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~ecoprovince + standtype, xmid~ecoprovince, scal~1), 
               svec = svec.2)
summary(m2)

svec.2.fit <-  list(alpha = c(1060,-562,334,-406,
                               420,800,139),
                    xmid=c(28,16,44,42),
                    scal=c(3))

m2.fit <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~ecoprovince + standtype, xmid~ecoprovince, scal~1), 
               svec = svec.2.fit)

summary(m2.fit) 
anova(m2.fit, test = 'Chisq')

# alpha~standtype*ecoprovince, xmid ~ standtype, scal~1

svec.3 <-  list(alpha = c(1000,1500,2000,1000,
                           950,300,700,0,
                           0,700,350,0,
                           1300,500,0,800),
                xmid=c(45,25,30,40),
                scal=c(3))

m3 <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype*ecoprovince, xmid~standtype, scal~1), 
               svec = svec.3)

summary(m3)

svec.3.fit <-  list(alpha = c(1423,295,1217,-195,
                              -405,-896,-1009,-552,
                              -1342,-132,-479,240,800,
                              -169,-447,574),
                    xmid=c(54,-22,2,-13),
                    scal=c(6))

m3.fit <- fitNLME(dat = Conifer.non_zero, 
                   par = list(alpha~standtype*ecoprovince, xmid~standtype, scal~1), 
                   svec = svec.3.fit) 
summary(m3.fit) 
anova(m3.fit, test = 'Chisq')

# alpha~standtype*ecoprovince, xmid~ecoprovince, scal~1

svec.4 <-  list(alpha = c(1000,1500,2000,1000,
                           950,300,700,0,
                           0,700,350,0,
                           1300,500,0,800),
                xmid=c(45,25,30,40),
                scal=c(3))
                
m4 <- fitNLME(dat = Conifer.non_zero, 
              par = list(alpha~standtype*ecoprovince, xmid~ecoprovince, scal~1), 
              svec = svec.4)
summary(m4)

svec.4.fit <-  list(alpha = c(912,518,1379,179,
                              73,-382,-393,-483,
                              -1532,-462,2203,694,
                              639,-119,-542,234),
                    xmid=c(28,17,45,42),
                    scal=c(3))

m4.fit <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype*ecoprovince, xmid~ecoprovince, scal~1), 
               svec = svec.4.fit)

m4.graph <- nlme(kgha.volperm2 ~ (alpha/(1 + exp((xmid - TSSRF)/scal))),
              data =  Conifer.non_zero,
              fixed = list(alpha~standtype*ecoprovince, xmid~ecoprovince, scal~1),
              random = alpha~1|plot,
              method = "REML",
              weights = varIdent(form = ~ 1 | design),
              start =  list(fixed = with(svec.4.fit, c(alpha, xmid, scal))),
              verbose = TRUE,
              control=list(tolerance=100, opt = "nlm"))

summary(m4.fit) 
anova(m4.fit, test = 'Chisq')

AIC(m1.fit, m2.fit, m3.fit, m4.fit) 

## Continues variable models
# alpha~standtype + xLatN, xmid~standtype, scal~1 (m5)

svec.5 <-  list(alpha = c(800,900,1500,800, #Maximum lichen biomass estimates
                           0),#Intercept
                xmid= c(50, 27, 40, 45), 
                scal= c(20))

m5 <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype + xLatN, xmid~standtype, scal~1), 
               svec = svec.5)
summary(m5)

svec.5.fit <-  list(alpha = c(676,129,964,214,
                              -153), 
                    xmid= c(46,-20,-12,-8),
                    scal= c(3))

m5.fit <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype + xLatN, xmid~standtype, scal~1), 
               svec = svec.5.fit) 
summary(m5.fit) 
anova(m5.fit, test = 'Chisq')

# alpha~standtype + xLatN, xmid~xLatN, scal~1 (m6)

svec.6 <-  list(alpha = c(600,1000,1500,800,
                           0),
                xmid= c(30, 0),
                scal= 3)

m6 <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype + xLatN, xmid~xLatN, scal~1), 
               svec = svec.6)
summary(m6)

svec.6.fit <-  list(alpha = c(582,480,923,309,
                              -92),
                    xmid= c(39, 7),
                    scal= 4)

m6.fit <- fitNLME(dat = Conifer.non_zero, 
                  par = list(alpha~standtype + xLatN, xmid~xLatN, scal~1), 
                  svec = svec.6.fit)

summary(m6.fit) 
anova(m6.fit, test = 'Chisq')

# alpha~standtype*xLatN, xmid~xLatN, scal~1 (m7)

svec.7 <-  list(alpha = c(900, 1500, 2000, 1000, 
                           0,0,0,0), #value for the intercept
                xmid= c(30, 0),
                scal= c(3))

m7 <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype*xLatN, xmid~xLatN, scal~1), 
               svec = svec.7)
summary(m7)

svec.7.fit <-  list(alpha = c(616,474,881,302, 
                              -13,-151,-106,101), 
                    xmid= c(41, 7),
                    scal= c(2))

m7.fit <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype*xLatN, xmid~xLatN, scal~1), 
               svec = svec.7.fit)

summary(m7.fit) 
anova(m7.fit, test = 'Chisq')

# alpha~standtype*xLatN, xmid~standtype, scal~1 (m8)

svec.8 <-  list(alpha = c(900, 1500, 2000, 1000, 
                           0,0,0,0),
                xmid= c(30, 27, 20, 30),
                scal= c(3))

m8 <- fitNLME(dat = Conifer.non_zero, 
              par = list(alpha~standtype*xLatN, xmid~standtype, scal~1), 
              svec = svec.8)
summary(m8) 

svec.8.fit <-  list(alpha = c(688,117,938,186, 
                              -102,-252,-39,199),
                    xmid= c(47,-18,12,-8),
                    scal= c(3))

m8.fit <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype*xLatN, xmid~standtype, scal~1), 
               svec = svec.8.fit)

summary(m8.fit) 
anova(m8.fit, test = 'Chisq')

AIC(m5.fit, m6.fit, m7.fit, m8.fit)

# Additional models

# alpha~standtype + poly(xLatN,3, raw = TRUE), xmid~standtype, scal~1 (m9)
svec.9 <-  list(alpha = c(800,900,1500,800,
                           0,0,0), 
                xmid= c(50, 27, 40, 45),
                scal= c(3))

m9 <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype + poly(xLatN,3, raw = TRUE), xmid~standtype, scal~1), 
               svec = svec.9)
summary(m9)

svec.9.fit <-  list(alpha = c(633,236,554,178,
                              -710,295,291), 
                    xmid= c(45,-13,15,-4),
                    scal= c(2))

m9.fit <- fitNLME(dat = Conifer.non_zero, 
               par = list(alpha~standtype + poly(xLatN,3, raw = TRUE), xmid~standtype, scal~1), 
               svec = svec.9.fit)

summary(m9.fit) 
anova(m9.fit, test = 'Chisq')

##Selecting best model 

# Comparing continuous or discrete models
AIC(m1.fit, m2.fit, m3.fit, m4.fit, m5.fit, m6.fit, m7.fit, m8.fit) 

Liv_mod <- list()
Liv_mod[[1]] <- fitNLME(dat = Conifer.non_zero, 
                        par = list(alpha~ecoprovince + standtype, xmid~standtype, scal~1), 
                        svec = svec.1.fit)
Liv_mod[[2]] <- fitNLME(dat = Conifer.non_zero, 
                        par = list(alpha~ecoprovince + standtype, xmid~ecoprovince, scal~1), 
                        svec = svec.2.fit)
Liv_mod[[3]] <- fitNLME(dat = Conifer.non_zero, 
                        par = list(alpha~standtype*ecoprovince, xmid~standtype, scal~1), 
                        svec = svec.3.fit)
Liv_mod[[4]]<- fitNLME(dat = Conifer.non_zero, 
                       par = list(alpha~standtype*ecoprovince, xmid~ecoprovince, scal~1), 
                       svec = svec.4.fit)
Liv_mod[[5]] <- fitNLME(dat = Conifer.non_zero, 
                        par = list(alpha~standtype + xLatN, xmid~standtype, scal~1), 
                        svec = svec.5.fit) 
Liv_mod[[6]]<- fitNLME(dat = Conifer.non_zero, 
                       par = list(alpha~standtype + xLatN, xmid~xLatN, scal~1), 
                       svec = svec.6.fit)
Liv_mod[[7]] <- fitNLME(dat = Conifer.non_zero, 
                        par = list(alpha~standtype*xLatN, xmid~xLatN, scal~1), 
                        svec = svec.7.fit)
Liv_mod[[8]] <- fitNLME(dat = Conifer.non_zero, 
                        par = list(alpha~standtype*xLatN, xmid~standtype, scal~1), 
                        svec = svec.8.fit)

Model_names <- c("alpha~standtype + ecoprovince, xmid ~ standtype, scal ~1",
                 "alpha~standtype + ecoprovince, xmid ~ ecoprovince, scal ~1 ",  
                 "alpha~standtype*ecoprovince, xmid ~ standtype, scal~1", 
                 "alpha~standtype*ecoprovince, xmid~ecoprovince, scal~1", 
                 "alpha~standtype + xlatN, xmid ~ standtype, scal ~1", 
                 "alpha~standtype + xlatN, xmid ~ xlatN, scal ~1", 
                 "alpha~standtype*xlatN, xmid~xlatN, scal~1",
                 "alpha~standtype*xlatN, xmid ~ standtype, scal~1")

# Model selection table based on AICc
aictab(cand.set = Liv_mod, modnames = Model_names)

#Check best model
plot(m4.fit, resid(., type = "response") ~ fitted(.))
bwplot(resid(m4.fit) ~ standtype, pch = "|", data = Conifer.non_zero) 
bwplot(resid(m4.fit) ~ acronym, pch = "|", data = Conifer.non_zero) 
plot(m4.fit, resid(., type = "pearson") ~ fitted(.))
bwplot(resid(m4.fit, type = "pearson") ~ standtype, pch = "|", data = Conifer.non_zero) 
bwplot(resid(m4.fit, type = "pearson") ~ acronym, pch = "|", data = Conifer.non_zero) 
plot(m4.fit, sqrt(abs(resid(., type = "response")))~ fitted(.), type = c("p", "smooth"))
plot(m4.fit, sqrt(abs(resid(., type = "pearson")))~ fitted(.), type = c("p", "smooth"))
plot(m4.fit, resid(., type = "pearson")~ fitted(.), abline = 0)
rand.eff <- ranef(m4.fit)$alpha
qqnorm(rand.eff)
plot.lme(m4.fit)
hist(resid(m4.fit))

## Graph of logistic growth model (Appendix S8)
Conifer.non_zero$ecoprovince <- as.factor(Conifer.non_zero$ecoprovince)
Conifer.non_zero$standtype <- as.factor(Conifer.non_zero$standtype)
Conifer.non_zero$acronym <- as.factor(Conifer.non_zero$acronym)

predstand <- expand.grid(TSSRF = c(0:241), 
                         standtype = levels(Conifer.non_zero$standtype), 
                         ecoprovince = levels(Conifer.non_zero$ecoprovince))
predstand$Ppred <- predict(m4.graph, level = 0, newdata = predstand) #use m4.graph instead of m4.fit
predstand$Pprob <- exp(predstand$Ppred)/(1+exp(predstand$Ppred))
predstand$acronym1 <- Conifer.non_zero$acronym1[match(predstand$ecoprovince,Conifer.non_zero$ecoprovince)]
predstand$acronym1 <- ordered(predstand$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))
Conifer.non_zero$acronym1 <- ordered(Conifer.non_zero$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))

ggplot(predstand, aes(x= TSSRF, y = Ppred, colour = acronym1)) + #Use data.frame generated by expand.grid function
  geom_point(data = Conifer.non_zero, position = "jitter", size = 0.8, aes(x= TSSRF, y = kgha.volperm2, colour = acronym1))+#Add observation value
  geom_line(aes(x = TSSRF, y = Ppred), size = 0.8)+ #Add predictive curve
  facet_wrap(~standtype, ncol =  4, scales = "free")+
  scale_y_continuous(expand = c(0, 0), limits = c(0,8000)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0,255)) +
  xlab(paste("Stand age")) +
  ylab(paste("Estimated lichen biomass (kg/ha)",sep=" ")) +
  theme(strip.text.x = element_text(size=12))+
  theme(panel.background = element_blank(), panel.border = element_blank(), panel.grid.major = element_blank(),  panel.grid.minor = element_blank(), axis.line = element_line(colour = "grey"))+# Change axis line
  theme(axis.text = element_text(size = 12), axis.title=element_text(size=14,face="bold"))+
  theme(legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12))+
  scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))+#bquotes create subscripts :D
  labs(colour = "Ecoprovince")+
  theme(legend.position = "bottom")
ggsave("Figure5_nlme.tiff", units = "in", width = 14, height = 7, dpi = 600)

  ##################################################################################################################################
  ##                                                    Combined model                                                            ##
  ##################################################################################################################################
  
  library(ggplot2)
  citation("ggplot2")
  
  library(dplyr)
  citation("dplyr")
  
  library(gridExtra)
  citation("gridExtra")
  
  library(ggsci)
  citation("ggsci")
  
  library(ggpubr)
  citation("ggpubr")
  
  library(data.table)
  citation("data.table")

## Create new data.frame with fitted values from GLM and logistic growth model
  setDT(dat)
  setDT(Conifer.non_zero)
  Conifer.non_zero$fittedNLME <- fitted(m4.graph, level = 0)
  dat$fittedBinom <- fitted(g2)
  datNew <- dat[Conifer.non_zero, on = "plot.quadrat"]
  
# Combine fitted values from nlme and logistic growth model
  datNew$fittedNLME.Binom <- datNew$fittedNLME* datNew$fittedBinom
  datNew <- datNew %>% select(-starts_with("i."))
  
# Generate binomial predictions
  predbinom <- expand.grid(TSSRF = c(0:241), 
                           standtype = levels(datNew$standtype), 
                           ecoprovince = levels(datNew$ecoprovince))
  predbinom$acronym1 <- datNew$acronym1[match(predbinom$ecoprovince, datNew$ecoprovince)]
  predbinom$acronym <- datNew$acronym[match(predbinom$ecoprovince, datNew$ecoprovince)]
  
  predbinom$design <- ifelse(predbinom$acronym == 'APCRU', 'SK','NT')
  predbinom$Ppred.binom <- predict(g2, newdata = predbinom)
  predbinom$Pprob.binom <- exp(predbinom$Ppred.binom)/(1+exp(predbinom$Ppred.binom))
  
# Generate logistic growth predictions
  predNLME <- expand.grid(TSSRF = c(0:241), 
                          standtype = levels(Conifer.non_zero$standtype), 
                          acronym = levels(Conifer.non_zero$acronym))
  predNLME$ecoprovince <- Conifer.non_zero$ecoprovince[match(predNLME$acronym,Conifer.non_zero$acronym)]
  predNLME$design <- ifelse(predNLME$acronym == 'APCRU', 'SK','NT')
  predNLME$Ppred.nlme <- predict(m4.graph, newdata = predNLME, level = 0) #level = 0 means it ignores the random effects in plotting
  predNLME$acronym1 <- datNew$acronym1[match(predNLME$ecoprovince, datNew$ecoprovince)]
  predNLME$acronym <- datNew$acronym[match(predNLME$ecoprovince, datNew$ecoprovince)]
  predBinom.NLME <- left_join(predNLME, predbinom, by = c('TSSRF','standtype','ecoprovince','acronym','acronym1','design'))
  levels(predbinom$standtype)
  levels(predNLME$standtype)
  
# Generate combined mobel estimated biomass
  predBinom.NLME$pred.biomass <- predBinom.NLME$Pprob.binom*predBinom.NLME$Ppred.nlme
  predBinom.NLME$acronym1 <- as.factor(predBinom.NLME$acronym1)
  predBinom.NLME$acronym1 <- ordered(predBinom.NLME$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))
  datNew$acronym1 <- ordered(datNew$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))

## Graph of combined predicted values of lichen biomass from the hurdle model (Figure 4)  
  ggplot(predBinom.NLME, aes(x= TSSRF, y = pred.biomass, colour = acronym1)) +
    geom_line(aes(x = TSSRF, y = pred.biomass), size = 0.8)+
    geom_point(data = datNew, size = 0.8, aes(x= TSSRF, y = kgha.volperm2, colour = acronym1))+#Add observation value
    facet_wrap(~standtype, ncol =  4, scales = "free")+
    scale_y_continuous(expand = c(0, 0), limits = c(0,8000)) +
    scale_x_continuous(expand = c(0, 0), limits = c(0,255)) +
    theme(strip.text.x = element_text(size=12))+
    xlab(paste("Stand age")) +
    ylab(paste("Estimated lichen biomass (kg/ha)",sep=" ")) +
    theme(axis.text = element_text(size = 12), 
          axis.title=element_text(size=14,face="bold"))+
    theme(panel.background = element_blank(), 
          panel.border = element_blank(),    
          panel.grid.major = element_blank(),  
          panel.grid.minor = element_blank(), 
          axis.line = element_line(colour = "black"))+# Change axis line
    theme(legend.title = element_text(size = 14), 
          legend.text = element_text(size = 12))+
    labs(colour = "Ecoprovince")+
    theme(panel.background = element_blank()) +
    theme(legend.position = "bottom")+
    scale_color_jco(labels = c((bquote(SK[S])), (bquote(NT[PS])), (bquote(NT[S])),bquote(NT[PN])))
ggsave("Figure_6_combined.tiff", units = "in", width = 14, height = 7, dpi = 600)
  
### Parameter estimates of the combined model for lichen biomass (Table 6). 
## Estimate x'mid (age at 50% of lichen biomass recovery)
  
  ExtTb <- function(dat, eco, st, alpha){
    tmp <- subset(dat, acronym1 == eco &
                    standtype == st)
    x <- cbind(tmp$TSSRF,
               tmp$pred.biomass)
    y <- x[,2]
    y <- abs(y/alpha - 0.5)
    oy <- order(y)
    res <- x[oy[1],1]
    res
  }
  
  predBinom.NLME %>% 
    as_tibble() %>% 
    group_by(acronym1, standtype) %>% 
    dplyr::summarize(max = max(pred.biomass)) # alpha (i.e. maximum predicted value (T = 241))

  SKcon <- ExtTb(predBinom.NLME,"SKs","Conifer mix",856.7550) 
  SKjp <- ExtTb(predBinom.NLME,"SKs","Jack pine",1395.7733) 
  SKpds <- ExtTb(predBinom.NLME,"SKs","Poorly-drained spruce",2199.5939) 
  SKwds <- ExtTb(predBinom.NLME,"SKs","Well-drained spruce",979.5331)
  
  NTpscon <- ExtTb(predBinom.NLME,"NTps","Conifer mix",462.0823) 
  NTpsjp <- ExtTb(predBinom.NLME,"NTps","Jack pine",844.8317) 
  NTpspds <- ExtTb(predBinom.NLME,"NTps","Poorly-drained spruce",1216.0484) 
  NTpswds <- ExtTb(predBinom.NLME,"NTps","Well-drained spruce",831.1397) 
  
  NTscon <- ExtTb(predBinom.NLME,"NTs","Conifer mix",899.8511) 
  NTsjp <- ExtTb(predBinom.NLME,"NTs","Jack pine",1012.2748) 
  NTspds <- ExtTb(predBinom.NLME,"NTs","Poorly-drained spruce",752.1852) 
  NTswds <- ExtTb(predBinom.NLME,"NTs","Well-drained spruce",658.0352) 
  
  NTpncon <- ExtTb(predBinom.NLME,"NTpn","Conifer mix",474.3570) 
  NTpnjp <- ExtTb(predBinom.NLME,"NTpn","Jack pine",3095.7531) 
  NTpnpds <- ExtTb(predBinom.NLME,"NTpn","Poorly-drained spruce",2457.0283) 
  NTpnwds <- ExtTb(predBinom.NLME,"NTpn","Well-drained spruce",1282.3763)  
  
  com.xmid <- rbind(SKcon,SKjp,SKpds, SKwds,
                    NTpscon,NTpsjp,NTpspds,NTpswds,
                    NTscon,NTsjp,NTspds, NTswds,
                    NTpncon,NTpnjp,NTpnpds,NTpnwds) 

  ## Estimate lichen biomass accumulation at x'mid y(x'mid) or ‘recovery time’.
  
  LBxmid <- function(dat, eco, st, sa) {
    x <- dat %>% 
      as_tibble() %>% 
      filter(acronym1 == eco & standtype == st & TSSRF== sa) %>% 
      group_by(ecoprovince, standtype)
    x
  }
  
  SKconLB <- LBxmid(predBinom.NLME,"SKs", "Conifer mix",36) 
  SKjpLB <- LBxmid(predBinom.NLME,"SKs","Jack pine",30) 
  SKpdsLB <- LBxmid(predBinom.NLME,"SKs","Poorly-drained spruce",32) 
  SKwdsLB <- LBxmid(predBinom.NLME,"SKs","Well-drained spruce",59) 
  
  NTpsconLB <- LBxmid(predBinom.NLME,"NTps","Conifer mix",78) 
  NTpsjpLB <- LBxmid(predBinom.NLME,"NTps","Jack pine",75) 
  NTpspdsLB <- LBxmid(predBinom.NLME,"NTps","Poorly-drained spruce",77) 
  NTpswdsLB <- LBxmid(predBinom.NLME,"NTps","Well-drained spruce",77) 
  
  NTsconLB <- LBxmid(predBinom.NLME,"NTs","Conifer mix",54) 
  NTsjpLB <- LBxmid(predBinom.NLME,"NTs","Jack pine",46) 
  NTspdsLB <- LBxmid(predBinom.NLME,"NTs","Poorly-drained spruce",58) 
  NTswdsLB <- LBxmid(predBinom.NLME,"NTs","Well-drained spruce",50) 
  
  NTpnconLB <- LBxmid(predBinom.NLME,"NTpn","Conifer mix",79) 
  NTpnjpLB <- LBxmid(predBinom.NLME,"NTpn","Jack pine",75) 
  NTpnpdsLB <- LBxmid(predBinom.NLME,"NTpn","Poorly-drained spruce",76) 
  NTpnwdsLB <- LBxmid(predBinom.NLME,"NTpn","Well-drained spruce",75) 
  
  all.LBxmid <- rbind(SKconLB,SKjpLB,SKpdsLB, SKwdsLB,
                      NTpsconLB,NTpsjpLB,NTpspdsLB,NTpswdsLB,
                      NTsconLB,NTsjpLB,NTspdsLB, NTswdsLB,
                      NTpnconLB,NTpnjpLB,NTpnpdsLB,NTpnwdsLB)
  
  plot(datNew$kgha.volperm2, datNew$fittedNLME.Binom , xlab =  ~ paste("Estimated lichen biomass (kg/ha)"), ylab = ~ paste("Fitted values"), yaxs = "i",xaxs = 'i', cex.lab = 1.5,pch = 19)
  fit.lm <- lm(fittedNLME.Binom ~ kgha.volperm2, data=datNew)  
  abline(fit.lm, col = "red", lwd = 2)
  plot(fit.lm)
  anova(fit.lm)
  summary(fit.lm) 
  cor(datNew$kgha.volperm2, datNew$fittedNLME.Binom) 
  scatter.smooth(x=datNew$kgha.volperm2, y=datNew$fittedNLME.Binom, main="fitted ~ biomass") 
  cor(datNew$kgha.volperm2, datNew$fittedNLME.Binom) 

  ##################################################################################################################################
  ##                      Predicted values for age classes for hurdle model and combined model (Appendix S7)                      ##
  ##################################################################################################################################

  library(tidyverse)
  citation("tidyvers")
  
  library(plotrix)
  citation("plotrix")
  
  library(ggplot2)
  citation("ggplot2")
  
  library(dplyr)
  citation("dplyr")
  
  library(gridExtra)
  citation("gridExtra")
  
  library(ggsci)
  citation("ggsci")
  
  #Define age class based on quantile of NT 
  NT <- subset(dat, design == "NT")
  quantile(NT$TSSRF) 
  
  predbinom[predbinom$TSSRF < 29 , "Class"] <- "< 29"
  predbinom[predbinom$TSSRF >= 29 & predbinom$TSSRF < 41, "Class"] <- "[29-41["
  predbinom[predbinom$TSSRF >= 41 & predbinom$TSSRF < 71, "Class"] <- "[41-71["
  predbinom[predbinom$TSSRF >= 71 & predbinom$TSSRF < 99, "Class"] <- "[71-99["
  predbinom[predbinom$TSSRF >= 99, "Class"] <- "> 99"
  
  g.class28 <- predbinom %>% 
    as_tibble() %>% 
    filter(TSSRF < 29) %>% 
    group_by(ecoprovince, standtype) %>% 
    dplyr::summarize(mean = mean(Pprob.binom), stderr = std.error(Pprob.binom),stdev = sd(Pprob.binom))
  
  g.class29_40<- predbinom %>% 
    as_tibble() %>% 
    filter(TSSRF >=29 & TSSRF < 41) %>% 
    group_by(acronym1, standtype) %>% 
    dplyr::summarize(mean = mean(Pprob.binom), stderr = std.error(Pprob.binom),stdev = sd(Pprob.binom))
  
  g.class41_70<- predbinom %>% 
    as_tibble() %>% 
    filter(TSSRF >=41 & TSSRF < 71) %>% 
    group_by(acronym1, standtype) %>% 
    dplyr::summarize(mean = mean(Pprob.binom), stderr = std.error(Pprob.binom),stdev = sd(Pprob.binom))
  
  g.class71_98 <- predbinom %>% 
    as_tibble() %>% 
    filter(TSSRF >=71 & TSSRF < 99) %>% 
    group_by(acronym1, standtype) %>% 
    dplyr::summarize(mean = mean(Pprob.binom), stderr = std.error(Pprob.binom),stdev = sd(Pprob.binom))
  
  g.class99 <- predbinom %>% 
    as_tibble() %>% 
    filter(TSSRF > 99) %>% 
    group_by(acronym1, standtype) %>% 
    dplyr::summarize(mean = mean(Pprob.binom), stderr = std.error(Pprob.binom),stdev = sd(Pprob.binom))
  
  glm.classes <- predbinom %>% 
    as_tibble() %>% 
    group_by(acronym1, standtype, Class) %>% 
    dplyr::summarize(mean = mean(Pprob.binom), stderr = std.error(Pprob.binom),stdev = sd(Pprob.binom))

  design.young.probs <- predbinom %>% 
    as_tibble() %>% 
    filter(TSSRF < 29) %>% 
    group_by(standtype) %>% 
    dplyr::summarize(mean = mean(Pprob.binom))

