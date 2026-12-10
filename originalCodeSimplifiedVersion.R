##################################################################################################################################
##                              Descriptive statistics (i.e. zero vs non-zeroes mean; Table 4)                                  ##
##################################################################################################################################
library(nlme)

#setwd('G:/Home/working/projects/base_withSimInit/modules/WB_LichenBiomass/data/lichen_field_data')

files <- list.files(
  path = 'G:/Home/working/projects/base_withSimInit/modules/WB_LichenBiomass/data/lichen_field_data',
  pattern = "\\.csv$",
  full.names = TRUE
)

cols_keep <- c("plot", "kgha.volperm2", "TSSRF", "non_zero", "standtype", "ecoprovince", "acronym1", "design")

# read each file and only keep the  
list_df <- lapply(files, function(f) {
  df <- read.csv(f, header = TRUE, stringsAsFactors = FALSE)
  
  # keep only columns that exist in file
  keep <- intersect(cols_keep, names(df))
  df[keep]
})

# merge them all together
dat <- do.call(rbind, list_df)
# View(dat)

#adjust variable classes
dat$kgha.volperm2 <- as.numeric(dat$kgha.volperm2)
dat$TSSRF <- as.integer(dat$TSSRF)
dat$non_zero <- as.integer(dat$non_zero)
dat$standtype <- as.factor(dat$standtype)
dat$ecoprovince <- as.factor(dat$ecoprovince)

##################################################################################################################################
##                                                 Two-stage hurdle model                                                       ##
##################################################################################################################################


###First component of the hurdle mode: Generalized linear model (GLM)

## Candidate models 

g2 <- glm(non_zero ~ ecoprovince*standtype + TSSRF, data = dat, binomial(link = logit))

## Graph of probabilities of lichen presence through time (Figure 3)

predstand <- expand.grid(TSSRF = c(0:241), standtype = levels(dat$standtype), ecoprovince = levels(dat$ecoprovince))
predstand$Ppred <- predict(g2, newdata = predstand)
predstand$Pprob <- exp(predstand$Ppred)/(1+exp(predstand$Ppred))

predstand$acronym1 <- dat$acronym1[match(predstand$ecoprovince,dat$ecoprovince)]
predstand$acronym1 <- ordered(predstand$acronym1, levels=c("SKs", "NTps", "NTs", "NTpn"))
predstand$standtype <- ordered(predstand$standtype, levels=c("Conifer mix", "Jack pine", "Poorly-drained spruce", "Well-drained spruce", "Deciduous", "Deciduous-conifer mix", "Larch"))
dat$standtype <- ordered(dat$standtype, levels=c("Conifer mix", "Jack pine", "Poorly-drained spruce", "Well-drained spruce", "Deciduous", "Deciduous-conifer mix", "Larch"))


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
       control = list(tolerance=100, opt = "nlm"))
}

## Discrete variable models
# alpha~standtype + ecoprovince, xmid~standtype, scal~1 (m1)

temp <- length(coef(lm(kgha.volperm2~ ecoprovince + standtype,Conifer.non_zero))) #Starting values lenght

# svec.1 <- list(
#   alpha = mean(dat.non_zero$kgha.volperm2),
#   xmid = median(dat.non_zero$TSSRF),
#   scal = sd(dat.non_zero$kgha.volperm2)
# )

svec.1 <-  list(alpha = c(1200,900,750,700,650,800,1500), #Starting values based on descriptive statistics 
                xmid = c(45,25,30,40),
                scal = 3 )

start_values <- with(svec.1, c(alpha, xmid, scal))

#convert to factor again
Conifer.non_zero$standtype <- factor(as.character(Conifer.non_zero$standtype))

m1 <- fitNLME(dat = Conifer.non_zero, 
              par = list(alpha~ecoprovince + standtype, xmid~standtype, scal~1), 
              svec = svec.1)
summary(m1)

svec.1.fit <-  list(alpha = c(1324,-747,-548,-829,#Starting values based on output values from the previous model (m1)
                              32,826,156),
                    xmid = c(47,-19,10,-8),
                    scal = c(3))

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