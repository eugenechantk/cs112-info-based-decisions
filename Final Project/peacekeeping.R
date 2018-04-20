library(foreign)
library(rgenoud)
library(rbounds)
library(MASS)
library(Matching)
library(ebal)

peaceData <- read.dta("peace.dta")
#Removing observations with incomplete information
peaceData <- peaceData[!is.na(peaceData$logcost), ]
peaceData <- peaceData[!is.na(peaceData$trnsfcap), ]
#peaceData <- peaceData[!is.na(peaceData$area), ]
#peaceData <- peaceData[!is.na(peaceData$garm), ]

#Blocking the different UN interventions
peaceData$untypenum <- as.integer(peaceData$un2cint)
peaceData$untypenum <- peaceData$untypenum-1
peaceData$un2int1[peaceData$untypenum==1] <- 1
peaceData$un2int1[peaceData$untypenum!=1] <- 0
peaceData$un2int2[peaceData$untypenum==2] <- 1
peaceData$un2int2[peaceData$untypenum!=2] <- 0
peaceData$un2int3[peaceData$untypenum==3] <- 1
peaceData$un2int3[peaceData$untypenum!=3] <- 0
peaceData$un2int4[peaceData$untypenum==4] <- 1
peaceData$un2int4[peaceData$untypenum!=4] <- 0
peaceData$un2int5[peaceData$untypenum==5] <- 1
peaceData$un2int5[peaceData$untypenum!=5] <- 0

attach(peaceData)

"
============================================
1.1 Replication of UN peacekeeping analysis
============================================
"
#Replicating the logistic regression model from the Peacekeeping Paper
Y = pbs2s3
Tr = un2int
modela8.glm.fit=glm(Y~Tr+wartype+logcost+wardur+factnum+factnum2+trnsfcap+treaty+develop+exp+decade,family=binomial,data=peaceData)
modela8.logit.coeff <- modela8.glm.fit$coefficients
summary(modela8.glm.fit)

"
==============================================
2.1 Simple GenMatch with no interacting factor
==============================================
"

#Converting the UN intervention factor (unintrvn) to logical variable to parse into GenMatch
unintrvn <- as.integer(unintrvn)
unintrvn <- unintrvn-1
unintrvn <- as.logical(unintrvn)


genmatch.Tr = unintrvn
genmatch.Y = pbs2s3 
sim.genmatch.covariate <- cbind(wartype,logcost,wardur,factnum,factnum2,trnsfcap,treaty,develop,exp,decade)

sim.genmatch.weights = GenMatch(genmatch.Tr,sim.genmatch.covariate,M=1,pop.size = 100,print.level = 0)
sim.genmatch.match = Match(genmatch.Y,genmatch.Tr,sim.genmatch.covariate,M=1,Weight.matrix = sim.genmatch.weights)
summary(sim.genmatch.match)

sim.genmatch.mb = MatchBalance(genmatch.Tr~wartype+logcost+wardur+factnum+factnum2+trnsfcap+treaty+develop+exp+decade,match.out = sim.genmatch.match)

"
Results:
ATE (est): 0.22
SE: 0.1137
p-value: 0.0506 (marginally statical significance)

KS-value of covariates:
          (wartype)   logcost   wardur    factnum   factnum2    trnscap   treaty    develop   exp      decade
Before:   0.990       0.010     0.740     0.042     0.042       <0.001    <0.001    0.334     0.238    0.108
After:    0.310       0.416     0.752     0.354     0.354       0.164     1.000     0.410     0.446    0.524

* (variable): variable that has a decreased KS-value after matching
"

"
==============================================
2.2 Improvement to the simple genetic matching
==============================================
"
sim.genmatch2.weights = GenMatch(genmatch.Tr,sim.genmatch.covariate,M=1,pop.size = 10000,print.level = 1,wait.generations = 15)
sim.genmatch2.match = Match(genmatch.Y,genmatch.Tr,sim.genmatch.covariate,M=1,Weight.matrix = sim.genmatch.weights)

sim.genmatch2.mb = MatchBalance(genmatch.Tr~wartype+logcost+wardur+factnum+factnum2+trnsfcap+treaty+develop+exp+decade,match.out = sim.genmatch2.match)

"
Results:
Parameters used for GenMatch: Population size = 10000, Wait-generation = 15

KS-value of covariates:
          (wartype)   logcost   wardur    factnum   factnum2    trnscap   treaty    develop   exp      decade
Before:   0.995       0.016     0.734     0.038     0.038       0.002     <0.001    0.302     0.280    0.146
After:    0.317       0.404     0.754     0.338     0.338       0.198     1.000     0.480     0.444    0.520

Generally, the increased population size and wait generation does not yield an improvement in p-value of matched variables

* (variable): variable that has a decreased KS-value after matching
"

"
============================================
2.3 Genetic Matching with Interaction Terms
============================================
"

#
inter.genmatch.covariates = cbind(wartype,I(wartype*factnum),I(wartype*factnum2),I(wartype*treaty),
                                  logcost,I(logcost*wartype),I(logcost*factnum),I(logcost*factnum2),I(logcost*decade),
                                  wardur,
                                  factnum,I(factnum*factnum2),I(factnum*develop),I(factnum*exp),
                                  factnum2,I(factnum2*develop),I(factnum2*exp),I(factnum2*treaty),I(factnum2*wardur),
                                  trnsfcap,I(trnsfcap*develop),I(trnsfcap*exp),
                                  treaty,develop,exp,decade)
inter.genmatch.weights = GenMatch(genmatch.Tr,inter.genmatch.covariates,pop.size = 1000,print.level = 1,wait.generations = 8)
inter.genmatch.match = Match(genmatch.Y,genmatch.Tr,inter.genmatch.covariates,M=1,Weight.matrix = inter.genmatch.weights)
summary(inter.genmatch.match)
inter.genmatch.mb = MatchBalance(genmatch.Tr~
                                   wartype+I(wartype*factnum)+I(wartype*factnum2)+I(wartype*treaty)+
                                   logcost+I(logcost*wartype)+I(logcost*factnum)+I(logcost*factnum2)+I(logcost*decade)+
                                   wardur+
                                   factnum+I(factnum*factnum2)+I(factnum*develop)+I(factnum*exp)+
                                   factnum2+I(factnum2*develop)+I(factnum2*exp)+I(factnum2*treaty)+I(factnum2*wardur)+
                                   trnsfcap+I(trnsfcap*develop)+I(trnsfcap*exp)+
                                   treaty+develop+exp+decade,match.out = inter.genmatch.match)

"
==============================================
3.1 Individual evaluation of UN interventions
==============================================
"

"
********************************************************************************************
UN Intervention 1: Mediation - smallest KS-value = 0.558 (wardur); No significant difference
********************************************************************************************
"
peaceData.genmatch1.control <- subset(peaceData,peaceData$untypenum==0)
peaceData.genmatch1.treat <- subset(peaceData,peaceData$un2int1==1)
peaceData.genmatch1.subset <- rbind(peaceData.genmatch1.control,peaceData.genmatch1.treat)
block.genmatch1.Tr = as.logical(peaceData.genmatch1.subset$un2int1)
block.genmatch1.Y = peaceData.genmatch1.subset$pbs2s3

block.genmatch1.covariates = cbind(peaceData.genmatch1.subset$wartype,I(peaceData.genmatch1.subset$wartype*peaceData.genmatch1.subset$wardur),
                                   peaceData.genmatch1.subset$logcost,I(peaceData.genmatch1.subset$logcost*peaceData.genmatch1.subset$garm),I(peaceData.genmatch1.subset$logcost*peaceData.genmatch1.subset$area),
                                   peaceData.genmatch1.subset$wardur,I(peaceData.genmatch1.subset$wardur*peaceData.genmatch1.subset$area),
                                   peaceData.genmatch1.subset$factnum, 
                                   peaceData.genmatch1.subset$factnum2,
                                   peaceData.genmatch1.subset$trnsfcap,
                                   peaceData.genmatch1.subset$treaty,
                                   peaceData.genmatch1.subset$develop,
                                   peaceData.genmatch1.subset$exp,
                                   peaceData.genmatch1.subset$decade)
block.genmatch1.weights = GenMatch(block.genmatch1.Tr,block.genmatch1.covariates,pop.size = 1000,print.level = 0,wait.generations = 8)
block.genmatch1.match = Match(block.genmatch1.Y,block.genmatch1.Tr,block.genmatch1.covariates,M=1,Weight.matrix = block.genmatch1.weights)
block.genmatch1.mb = MatchBalance(block.genmatch1.Tr~
                                    peaceData.genmatch1.subset$wartype+I(peaceData.genmatch1.subset$wartype*peaceData.genmatch1.subset$wardur)+
                                    peaceData.genmatch1.subset$logcost+I(peaceData.genmatch1.subset$logcost*peaceData.genmatch1.subset$garm)+I(peaceData.genmatch1.subset$logcost*peaceData.genmatch1.subset$area)+
                                    peaceData.genmatch1.subset$wardur+I(peaceData.genmatch1.subset$wardur*peaceData.genmatch1.subset$area)+
                                    peaceData.genmatch1.subset$factnum+
                                    peaceData.genmatch1.subset$factnum2+
                                    peaceData.genmatch1.subset$trnsfcap+
                                    peaceData.genmatch1.subset$treaty+
                                    peaceData.genmatch1.subset$develop+
                                    peaceData.genmatch1.subset$exp+
                                    peaceData.genmatch1.subset$decade,match.out = block.genmatch1.match,print.level = 1)

#Finding the model dependency of the models
summary(block.genmatch1.match)
block.genmatch1.psens = psens(block.genmatch1.match,Gamma = 1.5,GammaInc = 0.1)
block.genmatch1.hsens = hlsens(block.genmatch1.match,Gamma = 1.5,GammaInc = 0.1)
print(block.genmatch1.psens)
print(block.genmatch1.hsens)

"
***************************************************************************************************************
UN Intervention 2: Observers - smallest KS-value = 0.64 (factnum,factnum2); Significant Difference: p = 0.0074
***************************************************************************************************************
"
peaceData.genmatch2.control <- subset(peaceData,peaceData$untypenum==0)
peaceData.genmatch2.treat <- subset(peaceData,peaceData$un2int2==1)
peaceData.genmatch2.subset <- rbind(peaceData.genmatch2.control,peaceData.genmatch2.treat)
block.genmatch2.Tr = as.logical(peaceData.genmatch2.subset$un2int2)
block.genmatch2.Y = peaceData.genmatch2.subset$pbs2s3

block.genmatch2.covariates = cbind(peaceData.genmatch2.subset$wartype,
                                   peaceData.genmatch2.subset$logcost,
                                   peaceData.genmatch2.subset$wardur,
                                   peaceData.genmatch2.subset$factnum, peaceData.genmatch2.subset$factnum2,peaceData.genmatch2.subset$trnsfcap,peaceData.genmatch2.subset$treaty,peaceData.genmatch2.subset$develop,peaceData.genmatch2.subset$exp,peaceData.genmatch2.subset$decade)
block.genmatch2.weights = GenMatch(block.genmatch2.Tr,block.genmatch2.covariates,pop.size = 1000,print.level = 0,wait.generations = 8)
block.genmatch2.match = Match(block.genmatch2.Y,block.genmatch2.Tr,block.genmatch2.covariates,M=1,Weight.matrix = block.genmatch2.weights)
block.genmatch2.mb = MatchBalance(block.genmatch2.Tr~
                                    peaceData.genmatch2.subset$wartype+
                                    peaceData.genmatch2.subset$logcost+
                                    peaceData.genmatch2.subset$wardur+
                                    peaceData.genmatch2.subset$factnum+peaceData.genmatch2.subset$factnum2+peaceData.genmatch2.subset$trnsfcap+peaceData.genmatch2.subset$treaty+peaceData.genmatch2.subset$develop+peaceData.genmatch2.subset$exp+peaceData.genmatch2.subset$decade,match.out = block.genmatch2.match,print.level = 1)

#Finding the model dependency of the models
summary(block.genmatch2.match)
block.genmatch2.psens = psens(block.genmatch2.match,Gamma = 1.5,GammaInc = 0.1)
block.genmatch2.hsens = hlsens(block.genmatch2.match,Gamma = 1.5,GammaInc = 0.1)
print(block.genmatch2.psens)
print(block.genmatch2.hsens)

"
*************************************************************************************************************************************************
UN Intervention 3: Traditional PKO - smallest KS-value = 0.3183 (treaty); all other variables has KS-value > 0.5; Significant Result: p = 0.0054
*************************************************************************************************************************************************
"
peaceData.genmatch3.control <- subset(peaceData,peaceData$untypenum==0)
peaceData.genmatch3.treat <- subset(peaceData,peaceData$un2int3==1)
peaceData.genmatch3.subset <- rbind(peaceData.genmatch3.control,peaceData.genmatch3.treat)
block.genmatch3.Tr = as.logical(peaceData.genmatch3.subset$un2int3)
block.genmatch3.Y = peaceData.genmatch3.subset$pbs2s3


block.genmatch3.covariates = cbind(peaceData.genmatch3.subset$wartype,I(peaceData.genmatch3.subset$wartype*peaceData.genmatch3.subset$wardur),
                                   peaceData.genmatch3.subset$logcost,I(peaceData.genmatch3.subset$logcost*peaceData.genmatch3.subset$garm),I(peaceData.genmatch3.subset$logcost*peaceData.genmatch3.subset$area),
                                   peaceData.genmatch3.subset$wardur,peaceData.genmatch3.subset$factnum,peaceData.genmatch3.subset$factnum2,
                                   peaceData.genmatch3.subset$trnsfcap,I(peaceData.genmatch3.subset$trnsfcap*peaceData.genmatch3.subset$factnum),
                                   peaceData.genmatch3.subset$treaty,I(peaceData.genmatch3.subset$treaty*peaceData.genmatch3.subset$factnum),
                                   peaceData.genmatch3.subset$develop,peaceData.genmatch3.subset$exp,peaceData.genmatch3.subset$decade)
block.genmatch3.weights = GenMatch(block.genmatch3.Tr,block.genmatch3.covariates,pop.size = 1000,print.level = 0,wait.generations = 10)
block.genmatch3.match = Match(block.genmatch3.Y,block.genmatch3.Tr,block.genmatch3.covariates,M=1,Weight.matrix = block.genmatch3.weights)
block.genmatch3.mb = MatchBalance(block.genmatch3.Tr~
                                    peaceData.genmatch3.subset$wartype+I(peaceData.genmatch3.subset$wartype*peaceData.genmatch3.subset$wardur)+
                                    peaceData.genmatch3.subset$logcost+I(peaceData.genmatch3.subset$logcost*peaceData.genmatch3.subset$garm)+I(peaceData.genmatch3.subset$logcost*peaceData.genmatch3.subset$area)+
                                    peaceData.genmatch3.subset$wardur+peaceData.genmatch3.subset$factnum+peaceData.genmatch3.subset$factnum2+
                                    peaceData.genmatch3.subset$trnsfcap+I(peaceData.genmatch3.subset$trnsfcap*peaceData.genmatch3.subset$factnum)+
                                    peaceData.genmatch3.subset$treaty+I(peaceData.genmatch3.subset$treaty*peaceData.genmatch3.subset$factnum)+
                                    peaceData.genmatch3.subset$develop+peaceData.genmatch3.subset$exp+peaceData.genmatch3.subset$decade,match.out = block.genmatch3.match,print.level = 1)




#Finding the model dependency of the models
summary(block.genmatch3.match)
block.genmatch3.psens = psens(block.genmatch3.match,Gamma = 1.5,GammaInc = 0.1)
block.genmatch3.hsens = hlsens(block.genmatch3.match,Gamma = 1.5,GammaInc = 0.1)
print(block.genmatch3.psens)
print(block.genmatch3.hsens)

"
****************************************************************************************************
UN Intervention 4: Multidimensional PKO - smallest KS-value = 0.538 (wardur); No significant result
****************************************************************************************************
"
peaceData.genmatch4.control <- subset(peaceData,peaceData$untypenum==0)
peaceData.genmatch4.treat <- subset(peaceData,peaceData$un2int4==1)
peaceData.genmatch4.subset <- rbind(peaceData.genmatch4.control,peaceData.genmatch4.treat)
block.genmatch4.Tr = as.logical(peaceData.genmatch4.subset$un2int4)
block.genmatch4.Y = peaceData.genmatch4.subset$pbs2s3
block.genmatch4.covariates = cbind(peaceData.genmatch4.subset$wartype,peaceData.genmatch4.subset$logcost,peaceData.genmatch4.subset$wardur,
                                   peaceData.genmatch4.subset$factnum,peaceData.genmatch4.subset$factnum2,
                                   peaceData.genmatch4.subset$trnsfcap,I(peaceData.genmatch4.subset$trnsfcap*peaceData.genmatch4.subset$factnum),I(peaceData.genmatch4.subset$trnsfcap*peaceData.genmatch4.subset$wartype),
                                   peaceData.genmatch4.subset$treaty,peaceData.genmatch4.subset$develop,peaceData.genmatch4.subset$exp,peaceData.genmatch4.subset$decade)
block.genmatch4.weights = GenMatch(block.genmatch4.Tr,block.genmatch4.covariates,pop.size = 1000,print.level = 0,wait.generations = 8)
block.genmatch4.match = Match(block.genmatch4.Y,block.genmatch4.Tr,block.genmatch4.covariates,M=1,Weight.matrix = block.genmatch4.weights)
block.genmatch4.mb = MatchBalance(block.genmatch4.Tr~peaceData.genmatch4.subset$wartype+peaceData.genmatch4.subset$logcost+peaceData.genmatch4.subset$wardur+peaceData.genmatch4.subset$factnum+
                                    peaceData.genmatch4.subset$factnum2+peaceData.genmatch4.subset$trnsfcap+
                                    peaceData.genmatch4.subset$treaty+I(peaceData.genmatch4.subset$trnsfcap*peaceData.genmatch4.subset$factnum)+I(peaceData.genmatch4.subset$trnsfcap*peaceData.genmatch4.subset$wartype)+
                                    peaceData.genmatch4.subset$develop+peaceData.genmatch4.subset$exp+
                                    peaceData.genmatch4.subset$decade,match.out = block.genmatch4.match, print.level = 1)

#Finding the model dependency of the models
summary(block.genmatch4.match)
block.genmatch4.psens = psens(block.genmatch4.match,Gamma = 1.5,GammaInc = 0.1)
block.genmatch4.hsens = hlsens(block.genmatch4.match,Gamma = 1.5,GammaInc = 0.1)
print(block.genmatch4.psens)
print(block.genmatch4.hsens)