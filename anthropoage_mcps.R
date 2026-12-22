# Anthropometric age acceleration, mortality prediction, and
# sociodemographic and cardiometabolic aging determinants in
# Mexican adults: A prospective analysis of 146,000 participants

# Latest version of Analysis November, 2026
# Data Analysis: Carlos Alberto Fermin-Martinez
# For any question regarding analysis contact:
# Omar Yaxmehen Bello-Chavolla at oyaxbell@yahoo.com.mx

#### Preparation---------- ####
##-------------------------- LOADING PACKAGES ----------------------------##
#remotes::install_github("oyaxbell/AnthropoAgeR")
#devtools::install_github("ricardo-bion/ggradar")
#devtools::install_github("kunhuo/plotRCS")
pacman::p_load(
  AnthropoAgeR, tidyverse, ggpubr, haven, lmtest, nortest, data.table,
  gtools, caret, glmnet, survival, flextable, blandr, BlandAltmanLeh,
  lme4, lmerTest, emmeans, bestNormalize, flexsurv, pROC, timeROC,
  forestplot, corrplot, parallel, meifly, ggstats, geepack, fmsb,
  gmodels, rms, wesanderson, forestmodel, ggedit, dummy,
  mice, doParallel, riskRegression, ggimage, ggsci,
  survminer, cluster, ggplotify, UpSetR, viridis,
  officer, nricens, magrittr, dcurves, patchwork,
  StepReg, forcats, plotly, GGally, ggrastr,
  ggradar, plotRCS, glmmTMB, gtsummary,
  WDI, priceR, gridExtra, ggh4x, glue)


##-------------------------- LOADING DATASETS ----------------------------##
### Working directory function ###
#Evaluates multiple working directories and sets the first existing one
set_existing_wd <- function(wds) {
  for (wd in wds) {
    if (file.exists(wd) && file.info(wd)$isdir) {
      setwd(wd); cat("Working directory set to:", wd, "\n")
      return(invisible())}}
  stop("None of the provided directories exist or are accessible.\n")}

### Working directory for datasets ###
set_existing_wd(paste0(c(
  "~/Google Drive/My Drive/", "~/Google Drive/Mi unidad/",
  "~/nantonio@facmed.unam.mx - Google Drive/My Drive/",
  "~/nantonio@facmed.unam.mx - Google Drive/Mi unidad/"),
  "Datasets/MCPS"))
mcps_r0 <- read.csv("2022-012 MCPS RESURVEY.csv")
mcps_fin0 <- read.csv("2021-004 MCPS BASELINE.csv") %>%
  left_join(read.csv("2022-012 MCPS MORTALITY_2022.csv"), by="PATID") %>%
  left_join(read.csv("2022-012 MCPS BASELINE_EDUGP.csv"), by="PATID") %>%
  left_join(read.csv("2022-012 MCPS BASELINE_IDS.csv"), by="PATID")

#Metabolomic data
#metabol_file <- "2022-012_OmarBelloChavolla_NMR_Second_Release-Corrected"
#mcps_mb <- read.csv(paste0(
#  metabol_file, "/2022-012 MCPS BASE_NMR_DATA_RECALIB-corrected.csv"))
#mcps_mr <- read.csv(paste0(
#  metabol_file, "/2022-012 MCPS RESURVEY_NMR_DATA_RECALIB-corrected.csv"))

### Working directory for project ###
set_existing_wd(paste0(c(
  "~/Google Drive/My Drive/", "~/Google Drive/Mi unidad/",
  "~/nantonio@facmed.unam.mx - Google Drive/My Drive/",
  "~/nantonio@facmed.unam.mx - Google Drive/Mi unidad/"),
  "Mexico City Cohort Study/Proyectos/AnthropoAge"))


#### Methods: AA formulas- ####
#FORMULA IN FEMALES
model8<-load("Models/8_SAnthropo_F.rda") #Anthropometry model (women)
model10<-load("Models/10_SAge_F.rda") #Age model (women)

beta_0F <- round(get(model8)$coefficients[2], 4) #B0
beta_1F <- round(get(model8)$coefficients[3], 4) #Age
beta_2F <- round(get(model8)$coefficients[4], 4) #log(BMI)
beta_3F <- round(get(model8)$coefficients[5], 4) #log(BMI)^2
beta_4F <- round(get(model8)$coefficients[6], 4) #WHTR^(1/3)
beta0F <- round(get(model10)$coefficients[2], 4) #B0
beta1F <- round(get(model10)$coefficients[3], 4) #Age
gamma_F <- round(get(model8)$coefficients[8], 4) #Shape Hispanics
gamma0F <- round(get(model10)$coefficients[1],4) #Shape

#Formula A
formulaAF <- paste0(
  "AnthropoAge_{Female} = ",
  "\\frac{\\ln \\left( -\\frac{\\ln(1 - M)}{", 
  "(", gamma0F, ")^{-1}( exp(", gamma0F, " \\times 120) - 1 )} \\right) + ",
  (-beta0F), "}{", beta1F, "}")

#Formula B
options(scipen=1000)
formulaBF <- paste0("\\gamma_j = ", gamma_F)

#Formula C
formulaCF <- paste0(
  "xb = ", beta_0F,
  " \\+ ", beta_1F, " \\times ", "CA",
  " \\- ", -beta_2F, " \\times " , "P_{1}(\\ln(BMI))",
  " \\+ ", beta_3F, " \\times " , "P_{2}(\\ln(BMI))",
  " \\+ ", beta_4F, " \\times ", "\\mathrm{WHtR}^{\\sfrac{1}{3}}")


#FORMULA IN MALES
model7<-load("Models/7_SAnthropo_M.rda") #Anthropometry model (men)
model9<-load("Models/9_SAge_M.rda") #Age model (men)

beta_0M <- round(get(model7)$coefficients[2],4) #B0
beta_1M <- round(get(model7)$coefficients[3],4) #Age
beta_2M <- round(get(model7)$coefficients[4],4) #log(BMI)
beta_3M <- round(get(model7)$coefficients[5],4) #log(BMI)^2
beta_4M <- round(get(model7)$coefficients[6],4) #WHTR^(1/3)
beta0M <- round(get(model9)$coefficients[2], 4) #B0
beta1M <- round(get(model9)$coefficients[3], 4) #Age
gamma_M <- round(get(model7)$coefficients[8],4) #Shape Hispanics
gamma0M <- round(get(model9)$coefficients[1],4) #Shape

#Formula A
formulaAM <- paste0(
  "AnthropoAge_{Male} = ",
  "\\frac{\\ln \\left( -\\frac{\\ln(1 - M)}{", 
  "(", gamma0M, ")^{-1}( exp(", gamma0M, " \\times 120) - 1 )} \\right) + ",
  (-beta0M), "}{", beta1M, "}")

#Formula B
options(scipen=1000)
formulaBM <- paste0("\\gamma_j = ", gamma_M)

#Formula C
formulaCM <- paste0(
  "xb = ", beta_0M,
  " \\+ ", beta_1M, " \\times ", "CA",
  " \\- ", -beta_2M, " \\times " , "P_{1}(\\ln(BMI))",
  " \\+ ", beta_3M, " \\times " , "P_{2}(\\ln(BMI))",
  " \\+ ", beta_4M, " \\times ", "\\mathrm{WHtR}^{\\sfrac{1}{3}}")


cat(formulaAF)
cat(formulaAM)

cat(formulaBF)
cat(formulaCF)

cat(formulaBM)
cat(formulaCM)




#### --------------------------------------------------------------DATABASES--## -####
####  Baseline: Filters------------------------------- ####
#Function to filter by quantiles
q1=0.001; q2=0.999
qfilt <- function(x, y=q1, z=q2) between(x, quantile(x,y), quantile(x,z))

#1: Missing anthropometric data
mcps_fin1 <- mcps_fin0 %>%
  filter(!is.na(HEIGHT), !is.na(WEIGHT), !is.na(WAISTC), !is.na(HIPC))

#2: Anthropometry outside ranges
mcps_fin2 <- mcps_fin1 %>%
  group_by(MALE) %>%
  mutate(
    BMI=WEIGHT/(HEIGHT/100)^2, WHtR=WAISTC/HEIGHT, WHR=WAISTC/HIPC) %>%
  filter(
    qfilt(HEIGHT), qfilt(WEIGHT), qfilt(WAISTC),
    qfilt(BMI), qfilt(WHtR), qfilt(WHR)) %>% ungroup()

#3: Age >99 years old
mcps_fin3 <- mcps_fin2 %>% filter(AGE<100)
mcps_b <- mcps_fin3

#4: Missing mortality and follow-up
mcps_fin4 <- mcps_fin3 %>%
  filter(!is.na(D000), !is.na(PERSON_YEARS))

#5: Missing SES
mcps_fin5 <- mcps_fin4 %>% filter(!is.na(COYOACAN), !is.na(EDU_LEVEL))

#6: Missing lifestyle
mcps_fin6 <- mcps_fin5 %>% filter(
  !is.na(SMOKEGP), !is.na(ALCGP), !is.na(PHYSGP), !is.na(HRS_PER_NIGHT))

#7: Missing SDI
mcps_fin7 <- mcps_fin6 %>% filter(!is.na(IDS), IDS!=0)

ids0 <- mcps_fin0$PATID; nb0 <- nrow(mcps_fin0); remove(mcps_fin0)
ids1 <- mcps_fin1$PATID; nb1 <- nrow(mcps_fin1); remove(mcps_fin1)
ids2 <- mcps_fin2$PATID; nb2 <- nrow(mcps_fin2); remove(mcps_fin2)
ids3 <- mcps_fin3$PATID; nb3 <- nrow(mcps_fin3); remove(mcps_fin3)
nb4 <- nrow(mcps_fin4); remove(mcps_fin4)
nb5 <- nrow(mcps_fin5); remove(mcps_fin5)
nb6 <- nrow(mcps_fin6); remove(mcps_fin6)
nb7 <- nrow(mcps_fin7)


####  Baseline: AnthropoAge calculation--------------- ####
## Age ##
mcps_b$Age<-mcps_b$AGE
mcps_b$agecat <- with(mcps_b, factor(
  cut(AGE, c(-Inf,59,74, Inf)), labels=c("35-59", "60-74", "75-99")))

## Sex and race/ethnicity ##
mcps_b$Sex<-factor(ifelse(mcps_b$MALE==1,0,1), labels=c("Men","Women"))
mcps_b$Ethnicity <- "Mexican-American"

## Anthropometric measures ##
mcps_b$Weight<-mcps_b$WEIGHT
mcps_b$Height<-mcps_b$HEIGHT
mcps_b$Waist<-mcps_b$WAISTC
mcps_b$Hip<-mcps_b$HIPC 
mcps_b$BMI<-mcps_b$WEIGHT/((mcps_b$HEIGHT/100)^2)
mcps_b$ICE<-mcps_b$WAISTC/mcps_b$HEIGHT
mcps_b$ICC<-mcps_b$WAISTC/mcps_b$HIPC

## S-AnthropoAge ##
st1 <- Sys.time(); mcps_b$AnthropoAge <- with(mcps_b, s_anthropoage_fast(
  Age, Sex, Height=Height/100, Weight, Waist, Ethnicity)); ed1 <- Sys.time()
ed1-st1

## S-AnthropoAgeAccel ##
#Linear models
AAA_women <- lm(AnthropoAge~Age, data=mcps_b %>% filter(Sex=="Women"))
AAA_men <- lm(AnthropoAge~Age, data=mcps_b %>% filter(Sex=="Men"))

#Assign sex-specific values
mcps_b$AnthropoAgeAccel <- NA
mcps_b$AnthropoAgeAccel[mcps_b$Sex=="Women"] <- mcps_b %>%
  filter(Sex=="Women") %>% with(AnthropoAge - predict(AAA_women))
mcps_b$AnthropoAgeAccel[mcps_b$Sex=="Men"] <- mcps_b %>%
  filter(Sex=="Men") %>% with(AnthropoAge - predict(AAA_men))

#Scaled and per year
AAA_scale <- sd(mcps_b$AnthropoAgeAccel)
mcps_b$AAA_sd <- as.numeric(scale(mcps_b$AnthropoAgeAccel)) #Per 1-SD
mcps_b$AAA_1y <- (mcps_b$AnthropoAgeAccel) #Per 1-year

#Accelerated aging
mcps_b$accel <- factor(ifelse(mcps_b$AnthropoAgeAccel>0,1,0), levels = 0:1,
                       labels = c("Non-Accelerated", "Accelerated"))



####  Baseline: Data management----------------------- ####

##------------------------ Sociodemographic variables ------------------------##
#Age and sex
mcps_b$age <- mcps_b$Age
mcps_b$sex <- fct_rev(mcps_b$Sex)

#District of residence
mcps_b$district <- factor(mcps_b$COYOACAN, 1:0, c("Coyoacán", "Iztapalapa"))

#Education level
mcps_b$education <- factor(mcps_b$EDU_LEVEL, 4:1, labels = c(
  "No formal education", "Primary", "Secondary", "Tertiary"))

#Qualification (skill) level
#1=Professional.......................................................      [H]
#2=Labourer (e.g. factory worker) or Craftsman/Artisan................[L]
#3=Mason/bricklayer (abañiles)........................................   [M]
#4=Technical worker (e.g. mechanic, equipment maintenance)............      [H]
#5=Helper or similar (e.g. community nurse)...........................      [H]
#6=Transport vehicle operator/driver..................................   [M]
#7=Teacher or employed in the Education sector........................      [H]
#8=Public sector worker...............................................      [H]
#9=Student
#10=Employed in the Arts industries...................................      [H]
#11=Private sector worker.............................................      [H]
#12=Housework.........................................................[L]
#13=Businessman/manager (in a position of authority)..................      [H]
#14=Worker in personal services (except domestic workers).............   [M]
#15=Retired
#16=Merchant/shopkeeper...............................................   [M]
#17=Domestic worker...................................................   [M]
#18=Landlord..........................................................      [H]
#19=Pedlar/street vendor..............................................[L]
#20=Policeman/security guard..........................................   [M]
#21=Unemployed
mcps_b$skill_level <- with(mcps_b, case_when(
  OCCUPATION %in% c(1,4,5,7,8,10,11,13,18) ~ 1, #High qualification level
  OCCUPATION %in% c(3,6,14,16,17,20) ~ 2, #Medium qualification level
  OCCUPATION %in% c(2,12,19) ~ 3, #Low qualification level
  OCCUPATION == 9 ~ 4,
  OCCUPATION == 21 ~ 5,
  OCCUPATION == 15 ~ 6)) %>%
  factor(levels=1:6, labels = c(
    "High","Medium","Low","Student","Unemployed","Retired"))

#Employed / Unemployed
mcps_b$job <- fct_recode(
  mcps_b$skill_level,
  "Employed"="High", "Employed"="Medium", "Employed"="Low",
  "Unemployed"="Student", "Unemployed"="Unemployed", "Retired"="Retired") %>%
  fct_relevel(c("Employed", "Unemployed", "Retired"))

#Social Development Index
mcps_b$sdi_fin <- ifelse(mcps_b$ESTRATO==0, NA, mcps_b$ESTRATO) %>%
  factor(1:4, labels = c("Very low", "Low", "Medium", "High"))

# Monthly income
# Note: The data dictionary mentions that INCOME is expressed in pesos/week
# (i.e., WEEKLY income). However, the Oxford data browse website mentions
# that the same variable reflects MONTHLY income, which makes more sense
# when looking at average Mexico City salaries for 1998
# https://datashare.ndph.ox.ac.uk/mexico/field.cgi?id=8
mcps_b$INCOME

##---------------------------- Lifestyle variables ---------------------------##
## SMOKING ##
mcps_b$smoking_full <- mcps_b$SMOKEGP %>%
  factor(1:5, c("Never", "Former", "<Daily", "<10/day", "≥10/day"))
mcps_b$smoking <- mcps_b$smoking_full %>% fct_recode(
  "Current"="<Daily", "Current"="<10/day", "Current"="≥10/day")

## DRINKING ##
mcps_b$drinking_full <- mcps_b$ALCGP %>% factor(1:5, c(
  "Never", "Former", "<Weekly", "1-2 times/week", "3+ times/week"))
mcps_b$drinking <- mcps_b$drinking_full %>% fct_recode(
  "Current"="<Weekly", "Current"="1-2 times/week", "Current"="3+ times/week")

## Physical activity ##
mcps_b$phys_act <- factor(mcps_b$PHYSGP, 1:3, labels = c(
  "None", "<3/week", "+3/week"))

## Sleep ##
mcps_b$sleep <- mcps_b$HRS_PER_NIGHT %>% cut(
  c(0,8,Inf), labels = c("Up to 8 hours", ">8 hours"))
mcps_b$sleep2 <- mcps_b$HRS_PER_NIGHT %>% cut(
  c(0,5,8,Inf), labels = c("<6 h", "6-8 h", ">8 h")) %>% fct_relevel("6-8 h")
mcps_b$sleep3 <- mcps_b$sleep2 %>% fct_relevel("<6 h")

##------------------------ Diseases (T2D, HTN, others) -----------------------##
## DIABETES STATUS ##
#Baseline diabetes treatment
mcps_b$diab_tx <- mcps_b %>%
  select(DRUG_D1, DRUG_D2, DRUG_D3, DRUG_D4) %>%
  apply(1, sum) %>% (\(x) ifelse(x>0, 1, 0))
#Baseline diabetes
mcps_b$diabetes <- with(
  mcps_b, ifelse(BASE_DIABETES==1 | BASE_HBA1C>=6.5, 1, 0))
#Baseline status: normal, prediabetes, treated diabetes, untreated diabetes
mcps_b$pred_dm <- with(mcps_b, case_when(
  diabetes==1 & diab_tx==0 ~ 4,
  diabetes==1 & diab_tx==1 ~ 3,
  BASE_HBA1C>=6.0 & BASE_HBA1C<6.5 ~ 2,
  !is.na(BASE_HBA1C) ~ 1)) %>% factor(1:4, c(
    "Normal", "Prediabetes (IEC)", "Treated diabetes", "Untreated diabetes"))

## HYPERTENSION STATUS ##
#Blood pressure
mcps_b$SBP <- with(mcps_b, (SBP1+SBP2+SBP3)/3)
mcps_b$DBP <- with(mcps_b, (DBP1+DBP2+DBP3)/3) 
#Baseline drug use
mcps_b$hta_tx <- mcps_b %>%
  select(all_of(starts_with("DRUG_A"))) %>%
  apply(1, sum) %>% (\(x) ifelse(x>0, 1, 0))
#Baseline hypertension
mcps_b$hypertension <- with(
  mcps_b, BASE_HYPERTENSION==1|SBP>=140|DBP>=90) %>%
  (\(x) ifelse(x>0, 1, 0))
#Baseline status: Normal, treated hypertension, untreated hypertension
mcps_b$hta_group <- with(mcps_b, case_when(
  hypertension==1 & hta_tx==0 ~ 3,
  hypertension==1 & hta_tx==1 ~ 2,
  !is.na(hypertension) ~ 1)) %>% factor(1:3, c(
    "Normal", "Treated hypertension", "Untreated hypertension"))

## OTHER DISEASES ##
## Baseline disease count (including diabetes and hypertension, count)
mcps_b$n_comorb <- with(
  mcps_b, BASE_EMPHYSEMA + BASE_HEARTATTACK + BASE_ANGINA + BASE_ASTHMA +
    BASE_STROKE + BASE_CKD + BASE_PEP + BASE_CIRR + BASE_HYPERTENSION +
    BASE_DIABETES + BASE_LUNGCANCER + BASE_OTHCANCER + BASE_PROSTATECANCER +
    BASE_CERVCANCER + BASE_BREASTCANCER + BASE_STOMCANCER +
    BASE_ORALCANCER + BASE_PAD)

#Baseline disease count (without diabetes and hypertension, categorical)
mcps_b$disease_count <- (
  mcps_b$n_comorb - mcps_b$BASE_DIABETES - mcps_b$BASE_HYPERTENSION) %>% 
  (\(x) ifelse(x>0, 1, 0)) %>% factor(0:1, c("None", "One or more"))



##------------------------ Merge with filtered dataset -----------------------##
## Add new variables to dataset with additional filters ##
base_vars <- c(
  "PATID", "Age", "age", "agecat", "Sex", "sex", "Ethnicity",
  "Height", "Weight", "Waist", "Hip", "ICE", "ICC",
  "AnthropoAge", "AnthropoAgeAccel", "AAA_sd", "AAA_1y", "accel",
  "district", "education", "skill_level", "job", "sdi_fin",
  "smoking_full", "drinking_full", "smoking", "drinking",
  "sleep", "sleep2", "sleep3", "phys_act", "diab_tx", "diabetes", "pred_dm",
  "SBP", "DBP", "hta_tx", "hypertension", "hta_group",
  "n_comorb", "disease_count")

mcps_fin <- left_join(
  mcps_fin7, mcps_b %>% select(all_of(base_vars)),
  by = "PATID", keep = F); remove(mcps_fin7)



####  Resurvey: Filters------------------------------- ####
#0. Full resurvey
mcps_r0_ <- left_join(mcps_r0, mcps_b, by = "PATID", keep = F)

#1. Missing baseline anthropometry
mcps_r1 <- mcps_r0_ %>% filter(PATID%in%ids1)

#2. Baseline anthropometry outside ranges
mcps_r2 <- mcps_r1 %>% filter(PATID%in%ids2)

#3. Missing resurvey anthropometry
mcps_r3 <- mcps_r2 %>% filter(
  !is.na(R_HEIGHT), !is.na(R_WAISTC), !is.na(R_HIPC))

#4. Missing resurvey bioimpedance
mcps_r4 <- mcps_r3 %>% filter(
  !is.na(R_WEIGHT_TANITA), !is.na(R_FAT_MASS), !is.na(R_VISC_FAT_IDX),
  !is.na(R_FREE_FAT_MASS), !is.na(R_MUSCLE_MASS), !is.na(R_BONE_MASS),
  !is.na(R_BODY_WATER)) %>% filter(R_FREE_FAT_MASS>R_MUSCLE_MASS) %>%
  slice_min(R_VISC_FAT_IDX, n=-1) %>%
  filter(MALE==R_MALE)

#5. Resurvey anthropometry outside of ranges
mcps_r5 <- mcps_r4 %>%
  mutate(
    "R_WEIGHT"=R_WEIGHT_TANITA, "R_BMI"=R_WEIGHT/(R_HEIGHT/100)^2,
    "R_WHtR"=R_WAISTC/R_HEIGHT, "R_WHR"=R_WAISTC/R_HIPC) %>%
  group_by(MALE) %>% filter(
    qfilt(R_HEIGHT), qfilt(R_WEIGHT), qfilt(R_WAISTC),
    qfilt(R_BMI), qfilt(R_WHtR), qfilt(R_WHR),
    R_WEIGHT>=30, R_HEIGHT>=120) %>% ungroup()
mcps_r <- mcps_r5


nr0 <- nrow(mcps_r0); remove(mcps_b, mcps_r0, mcps_r0_)
nr1 <- nrow(mcps_r1); remove(mcps_r1)
nr2 <- nrow(mcps_r2); remove(mcps_r2)
nr3 <- nrow(mcps_r3); remove(mcps_r3)
nr4 <- nrow(mcps_r4); remove(mcps_r4)
nr5 <- nrow(mcps_r5); remove(mcps_r5)


####  Resurvey: AnthropoAge calculation--------------- ####
## Age ##
mcps_r$DBIW <- mcps_r %>% with(make_date(YEAR_RECRUITED, MONTH_RECRUITED, 15))
mcps_r$DRIW <- mcps_r %>% with(make_date(YEAR_RESURVEY, MONTH_RESURVEY, 15))
mcps_r$R_Age <- mcps_r %>% with(
    Age + time_length(interval(DBIW, DRIW), "years")) %>% floor

## Sex and race/ethnicity
mcps_r$R_Sex<-factor(ifelse(mcps_r$R_MALE==1,0,1), labels=c("Men","Women"))
mcps_r$R_Ethnicity <- "Mexican-American"

## Anthropometric measures ##
mcps_r$R_Weight<-mcps_r$R_WEIGHT_TANITA
mcps_r$R_Height<-mcps_r$R_HEIGHT
mcps_r$R_Waist<-mcps_r$R_WAISTC
mcps_r$R_Hip<-mcps_r$R_HIPC 
mcps_r$R_BMI<-mcps_r$R_Weight/((mcps_r$R_Height/100)^2)
mcps_r$R_ICE<-mcps_r$R_Waist/mcps_r$R_Height
mcps_r$R_ICC<-mcps_r$R_Waist/mcps_r$R_Hip

## S-AnthropoAge at resurvey ##
st2 <- Sys.time(); mcps_r$R_AnthropoAge <- with(mcps_r, s_anthropoage_fast(
  Age=R_Age, Sex=R_Sex, Height=R_Height/100, Weight=R_Weight,
  Waist=R_Waist, Ethnicity=R_Ethnicity)); ed2 <- Sys.time()


## S-AnthropoAgeAccel at resurvey ##
#Approach 1 (assessment-specific)
AAA_women_r <- lm(R_AnthropoAge~R_Age, data=mcps_r %>% filter(Sex=="Women"))
AAA_men_r <- lm(R_AnthropoAge~R_Age, data=mcps_r %>% filter(Sex=="Men"))
mcps_r$R_AnthropoAgeAccel <- NA
mcps_r$R_AnthropoAgeAccel[mcps_r$Sex=="Women"] <- mcps_r %>%
  filter(Sex=="Women") %>% with(R_AnthropoAge - predict(AAA_women_r))
mcps_r$R_AnthropoAgeAccel[mcps_r$Sex=="Men"] <- mcps_r %>%
  filter(Sex=="Men") %>% with(R_AnthropoAge - predict(AAA_men_r))


#Approach 2 (mixed model)
#Long-format data
mcps_br <- mcps_r %>%
  mutate("B_Time"=0, "R_Time"=YEARS_BASELINE_RESURVEY) %>%
  select(ID=PATID, B_Sex=Sex, R_Sex, B_Time, R_Time,
         B_Age=Age, R_Age, B_AnthropoAge=AnthropoAge, R_AnthropoAge) %>%
  pivot_longer(
    cols = -ID, names_to = c("Interview", ".value"),
    names_pattern = "([BR])\\_(.+)")
#Mixed-models
newdata_long_women <- mcps_br %>% filter(Sex=="Women")
newdata_long_men <- mcps_br %>% filter(Sex=="Men")
AAA_women_long <- lmer(AnthropoAge ~ Age + (1|ID), data=newdata_long_women)
AAA_men_long <- lmer(AnthropoAge ~ Age + (1|ID), data=newdata_long_men)
#Assign sex-specific residuals
mcps_br$AnthropoAgeAccel <- NA
mcps_br$AnthropoAgeAccel[mcps_br$Sex=="Women"] <- (
  newdata_long_women$AnthropoAge - predict(
    AAA_women_long, newdata = newdata_long_women))
mcps_br$AnthropoAgeAccel[mcps_br$Sex=="Men"] <- (
  newdata_long_men$AnthropoAge - predict(
    AAA_men_long, newdata = newdata_long_men))
#Go back to wide-format data
mcps_r <- mcps_r %>%
  left_join(
    filter(mcps_br, Interview=="B") %>% select(
      PATID=ID, AnthropoAgeAccel_2=AnthropoAgeAccel), by="PATID") %>% 
  left_join(filter(mcps_br, Interview=="R") %>% select(
    PATID=ID, R_AnthropoAgeAccel_2=AnthropoAgeAccel), by = "PATID")
#Remove
remove(newdata_long_women, newdata_long_men, mcps_br)


#Approach 3 (fixed-coefficients from baseline)
newdata_women <- mcps_r %>% filter(Sex=="Women") %>% 
  transmute(AnthropoAge=R_AnthropoAge, Age=R_Age)
newdata_men <- mcps_r %>% filter(Sex=="Men") %>% 
  transmute(AnthropoAge=R_AnthropoAge, Age=R_Age)
mcps_r$R_AnthropoAgeAccel_3 <- NA
mcps_r$R_AnthropoAgeAccel_3[mcps_r$Sex=="Women"] <- (
  newdata_women$AnthropoAge - predict(AAA_women, newdata = newdata_women))
mcps_r$R_AnthropoAgeAccel_3[mcps_r$Sex=="Men"] <- (
  newdata_men$AnthropoAge - predict(AAA_men, newdata = newdata_men))
#Remove
remove(newdata_women, newdata_men)

#Scaled and per year
R_AAA_scale <- sd(mcps_r$R_AnthropoAgeAccel)
mcps_r$R_AAA_sd <- as.numeric(scale(mcps_r$R_AnthropoAgeAccel)) #Per 1-SD
mcps_r$R_AAA_1y <- (mcps_r$R_AnthropoAgeAccel) #Per 1-year

mcps_r$AAA_sd_2 <- as.numeric(scale(mcps_r$AnthropoAgeAccel_2)) #Per 1-SD
mcps_r$AAA_1y_2 <- (mcps_r$AnthropoAgeAccel_2) #Per 1-year
mcps_r$R_AAA_sd_2 <- as.numeric(scale(mcps_r$R_AnthropoAgeAccel_2)) #Per 1-SD
mcps_r$R_AAA_1y_2 <- (mcps_r$R_AnthropoAgeAccel_2) #Per 1-year

#Accelerated aging
mcps_r$R_accel <- factor(ifelse(mcps_r$R_AnthropoAgeAccel>0,1,0),
                         0:1, c("Non-Accelerated", "Accelerated"))

mcps_r$accel_2 <- factor(ifelse(mcps_r$AnthropoAgeAccel_2>0, 1, 0),
                           0:1, c("Non-Accelerated", "Accelerated"))
mcps_r$R_accel_2 <- factor(ifelse(mcps_r$R_AnthropoAgeAccel_2>0, 1, 0),
                           0:1, c("Non-Accelerated", "Accelerated"))

#Compare AnthropoAgeAccel calculated using different approaches
mcps_r$R_AnthropoAgeAccel %>% summary #Independent coefficients
(mcps_r$R_AnthropoAgeAccel>0) %>% table %>% prop.table
mcps_r$R_AnthropoAgeAccel_3 %>% summary #Fixed coefficients
(mcps_r$R_AnthropoAgeAccel_3>0) %>% table %>% prop.table

#Correlation with each other
cor(mcps_r$R_AnthropoAgeAccel, mcps_r$R_AnthropoAgeAccel_3) #Both methods
#Correlation with baseline AnthropoAgeAccel
cor(mcps_r$AnthropoAgeAccel, mcps_r$R_AnthropoAgeAccel)
cor(mcps_r$AnthropoAgeAccel, mcps_r$R_AnthropoAgeAccel_3)

#...   ...   ...   ...   ...   ...
#Keep current approach (1):
#Easier to define accelerated aging as AAA>0, accounts for secular trends
#Responds to a different question: relative rather than absolute deviations
#(approaches 2 & 3 would require reframing how we define accelerated aging)

#AnthropoAge computing times
ed1 - st1 #Baseline
ed2 - st2 #Resurvey


####  Resurvey: Data management----------------------- ####

#Corrected follow-up time (starting AFTER resurvey)
mcps_r$PERSON_YEARS_2 <- mcps_r$PERSON_YEARS - mcps_r$YEARS_BASELINE_RESURVEY

##------------------------ Sociodemographic variables ------------------------##
#Age and sex
mcps_r$R_age <- mcps_r$R_Age
mcps_r$R_sex <- fct_rev(mcps_r$R_Sex)

#District of residence
mcps_r$R_district <- factor(
  mcps_r$R_COYOACAN, 1:0, c("Coyoacán", "Iztapalapa"))

#Education level
mcps_r$R_education <- with(mcps_r, case_when(
  (R_SCHOOLING==13|R_READ_WRITE%in%1:2) ~ 1,
  R_SCHOOLING%in%1:3 ~ 2,
  R_SCHOOLING%in%4:9 ~ 3,
  R_SCHOOLING%in%10:12 ~ 4)) %>% factor(1:4, labels = c(
    "No formal education", "Primary", "Secondary", "Tertiary"))

#Qualification (skill) level
#1=Professional.......................................................      [H]
#2=Labourer (e.g. factory worker) or Craftsman/Artisan................[L]
#3=Mason/bricklayer (abañiles)........................................   [M]
#4=Technical worker (e.g. mechanic, equipment maintenance)............      [H]
#5=Helper or similar (e.g. community nurse)...........................      [H]
#6=Transport vehicle operator/driver..................................   [M]
#7=Teacher or employed in the Education sector........................      [H]
#8=Public sector worker...............................................      [H]
#9=Student
#10=Employed in the Arts industries...................................      [H]
#11=Private sector worker.............................................      [H]
#12=Housework.........................................................[L]
#13=Businessman/manager (in a position of authority)..................      [H]
#14=Worker in personal services (except domestic workers).............   [M]
#15=Business person or dependent......................................      [H]
#16=Domestic worker...................................................   [M]
#17=Pedlar/contractor.................................................[L]
#18=Mobile (street) vendor............................................[L]
#19=Policeman/security guard..........................................   [M]
#20=Landlord..........................................................      [H]
#21=Unemployed
mcps_r$R_RET <- mcps_r$R_RETIRED
mcps_r$R_skill_level <- with(mcps_r, case_when(
  (R_RET==0 | is.na(R_RET)) & R_JOB %in% c(1,4,5,7,8,10,11,13,15,20) ~ 1, #High
  (R_RET==0 | is.na(R_RET)) & R_JOB%in%c(3,6,14,16,19) ~ 2, #Medium
  (R_RET==0 | is.na(R_RET)) & R_JOB%in%c(2,12,17,18) ~ 3, #Low
  (R_RET==0 | is.na(R_RET)) & R_JOB==9 ~ 4, #Student
  (R_RET==0 | is.na(R_RET)) & R_JOB==21 ~ 5, #Unemployed
  R_RET==1 ~ 6)) %>% #Retired
  factor(levels=1:6, labels = c(
    "High","Medium","Low", "Student","Unemployed","Retired"))

#Employed / Unemployed
mcps_r$R_job <- fct_recode(
  mcps_r$R_skill_level,
  "Employed"="High", "Employed"="Medium", "Employed"="Low",
  "Unemployed"="Student", "Unemployed"="Unemployed", "Retired"="Retired") %>%
  fct_relevel(c("Employed", "Unemployed", "Retired"))

#Social Development Index
mcps_r$R_sdi_fin <- mcps_r$sdi_fin

##---------------------------- Lifestyle variables ---------------------------##
# Smoking
mcps_r$R_smoking_full <- mcps_r %>% with(case_when(
  R_EVERSMOK==0 & SMOKEGP==1 ~ 1,
  R_EVERSMOK==0 & SMOKEGP!=1 ~ 2,
  R_EVERSMOK==1 & R_CURRSMOK==0 & R_HISTSMOK>=3 ~ 2,
  (R_CURRSMOK==1|R_HISTSMOK<3) & R_FREQSMOK<7 ~ 3,
  (R_CURRSMOK==1|R_HISTSMOK<3) & R_FREQSMOK==7 & R_QUANTSMOK<10 ~ 4,
  (R_CURRSMOK==1|R_HISTSMOK<3) & R_FREQSMOK==7 & R_QUANTSMOK>=10 ~ 5)) %>%
  factor(1:5, c("Never", "Former", "<Daily", "<10/day", "≥10/day"))
mcps_r$R_smoking <- mcps_r$R_smoking_full %>% fct_recode(
  "Current"="<Daily", "Current"="<10/day", "Current"="≥10/day")

# Drinking
mcps_r$R_drinking_full <- mcps_r %>% with(case_when(
  R_FREQDRINK==10 & ALCGP==1 ~ 1,
  R_FREQDRINK==10 & ALCGP!=1 ~ 2,
  R_FREQDRINK==9 ~ 2,
  R_FREQDRINK%in%8 ~ 3,
  R_FREQDRINK==7:6 ~ 4,
  R_FREQDRINK%in%5:1 ~ 5)) %>% factor(1:5, c(
    "Never", "Former", "<Weekly", "1-2 times/week", "3+ times/week"))
mcps_r$R_drinking <- mcps_r$R_drinking_full %>% fct_recode(
  "Current"="<Weekly", "Current"="1-2 times/week", "Current"="3+ times/week")

#Physical activity
mcps_r$R_phys_act <- with(mcps_r, case_when(
  R_EXERCISE==0 ~ 1, (R_EXERCISE==1 & R_FREQ_EXERCISE<3) ~ 2,
  (R_EXERCISE==1 & R_FREQ_EXERCISE>=3) ~ 3)) %>%
  factor(1:3, c("None", "<3/week", "+3/week"))

#Hours of sleep
mcps_r$R_sleep <- mcps_r$R_SLEEP_H %>% cut(
  c(0,8,Inf), labels = c("Up to 8 hours", ">8 hours"))
mcps_r$R_sleep2 <- mcps_r$R_SLEEP_H %>% cut(
  c(0,5,8,Inf), labels = c("<6 h", "6-8 h", ">8 h")) %>% fct_relevel("6-8 h")
mcps_r$R_sleep3 <- mcps_r$R_sleep2 %>% fct_relevel("<6 h")

##------------------------ Diseases (T2D, HTN, others) -----------------------##
## DIABETES STATUS ##
#Resurvey diabetes treatment
mcps_r$R_diab_tx <- mcps_r %>%
  select(R_DRUG_D0, R_DRUG_D1, R_DRUG_D2, R_DRUG_D3, R_DRUG_D1) %>%
  apply(1, sum) %>% (\(x) ifelse(x>0, 1, 0))
#Resurvey diabetes
mcps_r$R_HXDIAB2 <- ifelse(!is.na(mcps_r$R_HXDIAB), 1, 0)
mcps_r$R_diabetes <- with(mcps_r, ifelse(
  BASE_DIABETES==1 | BASE_HBA1C>=6.5 | R_HXDIAB2==1 | R_HBA1C>=6.5, 1, 0))
#Resurvey status: normal, prediabetes, treated diabetes, untreated diabetes
mcps_r$R_pred_dm <- with(mcps_r, case_when(
  R_diabetes==1 & R_diab_tx==0 ~ 4,
  R_diabetes==1 & R_diab_tx==1 ~ 3,
  R_HBA1C>=6.0 & R_HBA1C<6.5 ~ 2,
  !is.na(BASE_HBA1C)&!is.na(R_HBA1C) ~ 1)) %>% factor(1:4, c(
    "Normal", "Prediabetes (IEC)", "Treated diabetes", "Untreated diabetes"))

## HYPERTENSION STATUS ##
#Resurvey blood pressure
mcps_r$R_SBP <- with(mcps_r, (R_SBP1+R_SBP2+R_SBP3)/3)
mcps_r$R_DBP <- with(mcps_r, (R_DBP1+R_DBP2+R_DBP3)/3)
#Resurvey drug use
mcps_r$R_hta_tx <- mcps_r %>%
  select(all_of(starts_with("R_DRUG_A"))) %>%
  apply(1, sum) %>% (\(x) ifelse(x>0, 1, 0))
#Resurvey hypertension
mcps_r$R_HXHYPT2 <- ifelse(!is.na(mcps_r$R_HXHYPT), 1, 0)
mcps_r$R_hypertension <- with(
  mcps_r, R_HXHYPT2==1|R_SBP>=140|R_DBP>=90) %>%
  (\(x) ifelse(x>0, 1, 0))
mcps_r$R_hypertension[mcps_r$hypertension==1] <- 1
#Baseline status: Normal, treated hypertension, untreated hypertension
mcps_r$R_hta_group <- with(mcps_r, case_when(
  R_hypertension==1 & R_hta_tx==0 ~ 3,
  R_hypertension==1 & R_hta_tx==1 ~ 2,
  !is.na(R_hypertension) ~ 1)) %>% factor(1:3, c(
    "Normal", "Treated hypertension", "Untreated hypertension"))

## OTHER DISEASES ##
#Resurvey disease count (count, capped at 3 for comparison with baseline)
R_n_comorb <- mcps_r %>% select(
  R_HXBPOC, R_HXCHBC, R_HXTB, R_HXEMPH, R_HXMI, R_HXANG, R_HXDIAB, R_HXASTH,
  R_HXSTR, R_HXCKD, R_HXPEPU, R_HXCIRR, R_HXHYPT, R_HXPARK, R_HXDEM, R_HXOSTP,
  R_HXCANC) %>% apply(1,sum,na.rm=T); mcps_r$R_n_comorb <- ifelse(
    R_n_comorb>3, 3, R_n_comorb)

#Resurvey diseases (categorical, excluding diabetes and hypertension)
mcps_r$R_disease_count <- (
  mcps_r$R_n_comorb - mcps_r$R_HXDIAB2 - mcps_r$R_HXHYPT2) %>%
  (\(x) ifelse(x>0, 1, 0)) %>% factor(0:1, c("None", "One or more"))



####  Inflation-adjusted income----------------------- ####

#--------------------------- CPI by year in Mexico ---------------------------#
#cpi_mex <- WDI(
#  country = "MEX", indicator = "FP.CPI.TOTL", start =1980, end = 2025) %>%
#  select(year, cpi_baseline = FP.CPI.TOTL, cpi_resurvey = FP.CPI.TOTL)
#saveRDS(cpi_mex, "Env/cpi_mex.rds")

#Run only if the previous chunk doesn't work (requires access to the internet)
cpi_mex <- readRDS("Env/cpi_mex.rds")

#Set CPI at different times of interest
cpi98 <- cpi_mex$cpi_baseline[cpi_mex$year == 1998]
cpi19 <- cpi_mex$cpi_baseline[cpi_mex$year == 2019]
cpi24 <- cpi_mex$cpi_baseline[cpi_mex$year == 2024]

cpi98 #Scale 2015-2019 salaries DOWN to 1998-equivalent values
cpi19 #Scale 1998-2004 salaries UP to 2019-equivalent values
cpi24 #Scale 1998-2019 salaries UP to 2024-equivalent values


#--------------------------- Adjustment for mcps_fin -------------------------#
#Merge data
mcps_fin_inc <- mcps_fin %>%
  left_join(select(cpi_mex, -3), by = c("YEAR_RECRUITED" = "year"))

#Adjusted monthly income
mcps_fin$INCOME_2024 <- with(mcps_fin_inc, INCOME*(cpi24/cpi_baseline))


#--------------------------- Adjustment for mcps_r ---------------------------#
#Merge data
mcps_r_inc <- mcps_r %>%
  left_join(select(cpi_mex, -3), by = c("YEAR_RECRUITED" = "year")) %>%
  left_join(select(cpi_mex, -2), by = c("YEAR_RESURVEY" = "year"))

#Adjusted monthly income
mcps_r$INCOME_2024 <- with(mcps_r_inc, INCOME*(cpi24/cpi_baseline))
mcps_r$R_INCOME_2024 <- with(mcps_r_inc, R_INCOME*(cpi24/cpi_resurvey))


#----------------------------- Income categories -----------------------------#
# Cut-offs for 1998
incomes98 <- c(-Inf, 0, 1500, 3000, 4500, Inf)

# Roughly equivalent cutoffs for 2024
# (rounded to the nearest multiple of 25)
incomes24 <- 25*round(incomes98*(cpi24/cpi98)/25)

#Adjusted categories: mcps_fin
mcps_fin$income_adj <- cut(mcps_fin$INCOME_2024, incomes24, 1:5) %>%
  factor(1:5, c("No income", "< 5575", "5575-11150",
                "11150-16725", "≥ 16725")) %>% fct_rev()

#Adjusted categories: mcps_r
mcps_r$income_adj <- cut(mcps_r$INCOME_2024, incomes24, 1:5) %>%
  factor(1:5, c("No income", "< 5575", "5575-11150",
                "11150-16725", "≥ 16725")) %>% fct_rev()
mcps_r$R_income_adj <- cut(mcps_r$R_INCOME_2024, incomes24, 1:5) %>%
  factor(1:5, c("No income", "< 5575", "5575-11150",
                "11150-16725", "≥ 16725")) %>% fct_rev()


#----------------------------- Adjustment table -----------------------------#
#Supplementary methods
INCOME_1998 <- mean(mcps_fin$INCOME[mcps_fin$YEAR_RECRUITED==1998])

#Adjustment for baseline
mcps_r_inc %>% group_by(YR=YEAR_RECRUITED) %>%
  summarise(
  "CPI"=round(mean(cpi_baseline, na.rm=T),2),
  "CF"=round(cpi24/CPI, 2),
  "INC"=round(mean(INCOME, na.rm=T),2),
  "INC_ADJ"=round(CF*INC,2)) -> up

#Adjustment for resurvey
mcps_r_inc %>% group_by(YR=YEAR_RESURVEY) %>%
  summarise(
    "CPI"=round(mean(cpi_resurvey, na.rm=T),2),
    "CF"=round(cpi24/CPI, 2),
    "INC"=round(mean(R_INCOME, na.rm=T),2),
    "INC_ADJ"=round(CF*INC,2)) -> down

bind_rows(up, down) %>% mutate(YR=as.character(YR)) %>% `colnames<-`(c(
  "Resurvey year", "CPI", glue('Correction factor\n({round(cpi98, 2)}/CPI)'),
  "Mean income", "Mean adjusted income")) %>% select(-1) %>% 
  flextable() -> tab_supp_cpi; tab_supp_cpi

remove(mcps_fin_inc, mcps_r_inc)


#### Mortality: ICD-10 death causes ----------ST1----- ####

##-------------------------- INFECTIVE CAUSES OF DEATH -----------------------##
icd10 <- mcps_fin$ICD10_UNDERLYING

#A00-B99: Certain infectious and parasitic diseases
inf1 <- icd10[str_detect(icd10, pattern = "[AB]{1}(\\d)*")]

#G00-G09: Inflammatory diseases of the central nervous system
#Meningitis, encephalitis, myelitis, encephalomyelitis,
#intracraneal/intrasespinal abscess or granulomas
inf2 <- icd10[str_detect(icd10, pattern = "G0[0-9][0-9]")]

#H440-H441: Endophthalmitis
#H66: Suppurative otitis media
#L00-L08: Infections of the skin and subcutaneous tissue
#L89[0-9X], L984: Pressure ulcers
#M00-M03: Infectious arthropathies
#M60.0: Infective myositis
#M72.5, M72.6: Necrotizing fasciitis
#M798: Other specified soft tissue disorders
#M86: Osteomyelitis
inf3 <- icd10[str_detect(icd10, pattern = paste0(
  "H44[0-1]|H66[0-9]|L0[0-8][0-9]|L89[0-9X]|L984|",
  "M0[0-3][0-9]|M600|M72[56]|M86[0-9]|M798"))]

#N41: Inflammatory diseases of prostate
#N49: Inflammatory disorders of male genital organs, not elsewhere classified
#N70-N77: Inflammatory diseases of female pelvic organs
inf4 <- icd10[str_detect(icd10, pattern = "N41[0-9]|N49[0-9]|N7[0-7][0-9]")]

#K05: Gingivitis and periodontal diseases
#K223-K228: Esophagus perforation and other esophagus diseases
#K25-K29: Peptic ulcer, gastritis and duodenitis
#K318: Other specified diseases of stomach and duodenum
#K35-K37: Appendicitis (acute, chronic, recurrent)
#K57: Diverticular disease of intestine
#K61: Abscess of anal and rectal regions
#K65: Peritonitis
#K92: Other digestive diseases (haematemesis, melaena, unspecified haemorrhage)
inf5 <- icd10[str_detect(icd10, pattern = paste0(
  "K05[0-9X]|K22[38]|K2[5-9X][0-9X]|K318|K3[5-7][0-9X]|",
  "K57[0-9X]|K61[0-9X]|K65[0-9X]|K92[0-9X]"))]

#R57.2: Septic shock
inf6 <- icd10[str_detect(icd10, pattern = "R572")] 

#Sum all causes
infective_ <- c(inf1, inf2, inf3, inf4, inf5, inf6)

#Overlap with respiratory infections
#A15-A16: Pulmonary tuberculosis
#A20.6: HIV disease resulting in Pneumocystis jirovecii pneumonia
#B44.0-B44.1: Pulmonary aspergillosis
#B90.9: Sequelae of respiratory tuberculosis
overlap1 <- icd10[(mcps_fin$D044==1) & icd10%in%infective_]

#Overlap with liver infections
#B15-B19: Viral hepatitis
overlap2 <- icd10[(mcps_fin$D022==1) & icd10%in%infective_]

#Exclude respiratory and liver infections
infective <- infective_[!infective_ %in% c(overlap1, overlap2)]

#Define infective causes of death
mcps_fin$D0in <- ifelse(mcps_fin$ICD10_UNDERLYING %in% infective, 1, 0)

#Double check for overlap (should not be higher than 1)
with(mcps_fin, D015 + D019 + D023 + D022 + D044 + D040 + D0in) %>% table



##-------------------------- DEFINE OUTCOMES ---------------------------------##
## Define new outcomes ##
#External, ill-defined, others
mcps_fin$D0ex <- with(mcps_fin, D000 + D015 + D019 + D023 + D022 +
                        D044 + D0in + D040) %>% (\(x) ifelse(x==1, 1, 0)) 

#Others (excluding external and ill-defined)
mcps_fin$D0ot <- with(mcps_fin, D0ex+D054+D055) %>% (\(x) ifelse(x==1,1,0))

#Others and ill-defined (excluding external)
mcps_fin$D0oi <- with(mcps_fin, D0ex+D054) %>% (\(x) ifelse(x==1,1,0))

#Thrombosis and other vascular
mcps_fin$D0vt <- with(mcps_fin, D009 + D011)


## Define primary outcomes (main analysis) ##
causes0 <- c(
  "All-cause" = "D000",
  "Cardiovascular" = "D015",
  "Renal" = "D019",
  "Acute diabetic crisis" = "D023",
  "Hepatobiliary" = "D022",
  "Respiratory" = "D044",
  "Infective" = "D0in",
  "Neoplastic" = "D040",
  "Ill-defined or other"= "D0oi",
  "External" = "D054")

## Define secondary outcomes (supplementary analysis) ##
#Cardiovascular
causes1 <- c(
  "Ischemic heart disease" = "D001",
  "Other cardiac" = "D002",
  "ANY CARDIAC" = "D003",
  "Cerebrovascular" = "D008",
  "Peripheral artery disease" = "D010",
  "Thromboembolism and other" = "D0vt",
  "ALL CARDIOVASCULAR" = "D015")

#Hepatic/Respiratory
causes2 <- c(
  "Liver disease" = "D020",
  "Gallstone, biliary or pancreatic" = "D021",
  "ANY HEPATOBILIARY" = "D022",
  "COPD" = "D041",
  "Pneumonia" = "D042",
  "Other respiratory" = "D043",
  "ANY RESPIRATORY" = "D044")

#Neoplastic
causes3 <- c(
  "Upper aerodigestive" = "D025",
  "Lung" = "D026",
  "Oesophageal/stomach" = "D027",
  "Pancreatic" = "D028",
  "Hepatobiliary" = "D029",
  "Other gastrointestinal" = "D030",
  "Breast" = "D031",
  "Uterine" = "D032",
  "Cervical" = "D033",
  "Other gynaecological (not uterus/cervix)" = "D034",
  "Prostate" = "D036",
  "Urinary tract" = "D035",
  "Haematological" = "D037",
  "Ill-defined" = "D038",
  "Other defined" = "D039",
  "ANY NEOPLASTIC" = "D040")


##-------------------------- CREATE ICD-10 TABLE -----------------------------##
ICD10_ <- function(data, causes, names=NULL){
  #Data frame containing columns with ICD-10 codes and mortality groups
  data_ <- data
  
  #Character vector with the name of desired ICD-10 counts to generate
  causes_ <- causes
  
  #Create empty list
  icd10_ <- list()
  
  #Loop to generate the ICD-10 counts for each cause
  for(i in seq_along(causes_)){
    group_ <- data_[[ causes_[i] ]]
    
    icd10_df <- data_[group_==1,] %>%
      select(ICD10_UNDERLYING) %>% table %>% data.frame %>%
      transmute("counts"=paste0(ICD10_UNDERLYING, " (", Freq, ")"))
    
    icd10_fin <- icd10_df$counts %>% paste(collapse=", ")
    icd10_[[i]] <- icd10_fin
  }
  #Unlist and assign names
  icd10 <- unlist(icd10_) %>% `names<-`(names)
  return(icd10)
}

#Set causes
death_cause <- c("D003", "D008", "D014", "D019", "D023", "D022",
                 "D044", "D0in", "D040", "D055", "D0ot", "D054")

#Set names
death_name <- c(
  "Cardiac", "Cerebrovascular", "Other vascular", "Renal",
  "Acute diabetic crisis", "Hepatobiliary",
  "Respiratory\n(including\nrespiratory\ninfections)",
  "Infective\n(excluding\nrespiratory\ninfections)",
  "Neoplastic", "Ill-defined", "Other medical\ndeaths",
  "External (accidents,\nviolence)")

#Get data frame
ICD10 <- data.frame(
  "Codes"=ICD10_(mcps_fin, death_cause, death_name)) %>%
  rownames_to_column(var = "Cause") %>%
  mutate(Cause = paste0(
    Cause, "\n (n=", mcps_fin %>%
      select(all_of(death_cause)) %>% summarise(
        across(starts_with("D"),  ~sum(.x ))) %>% as.numeric, ")"))

#Set flextable parameters
set_flextable_defaults(font.size = 8.5, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

#Create flextable
ICD10 %>% `colnames<-`(c(
  "Underlying cause of death", "ICD-10 codes (and number of deaths)")) %>%
  flextable() %>% align(align="center", part="all") %>%
  align(align="justify", j=2) %>% italic(part="all") %>%
  bold(part="header") %>% autofit() -> st1

#Save table
read_docx() %>% body_add_flextable(value=st1) %>%
  print(target = "Tables/TableS1.docx")



#### --------------------------------------------------------------POPULATION-## -####
####  Baseline: Flowchart --------------------SF1----- ####

#8: Missing Diabetes category
mcps_fin8 <- mcps_fin %>% filter(!is.na(pred_dm))
nb8 <- nrow(mcps_fin8); remove(mcps_fin8)

#9: Missing Hypertension category
mcps_fin9 <- mcps_fin %>% filter(!is.na(pred_dm), !is.na(hta_group))
nb9 <- nrow(mcps_fin9); remove(mcps_fin9)

#Flowchart
flowchart_steps <- c(
  "MCPS BASELINE",
  "",
  "",
  "",
  "",
  "Data to estimate AA",
  "",
  "",
  "",
  "",
  "",
  "Mortality risk prediction",
  "",
  "",
  "",
  "Aging drivers at baseline")

flowchart_filters <- c(
  "",
  "Anthropometry",
  "Missing",
  "Outside ranges",
  "Age >99 years old",
  "",
  "Missing data 1",
  "Mortality",
  "SES",
  "Lifestyle",
  "SDI",
  "",
  "Missing data 2",
  "Diabetes category",
  "Hypertension category",
  "")

flowchart_n <- c(
  nb0,
  nb0-nb3, #Excluded for AnthropoAge
  nb0-nb1, #Missing anthropometry
  nb1-nb2, #Outside ranges
  nb2-nb3, #Age >99
  nb3,
  nb3-nb7, #Excluded for missingness 1
  nb3-nb4, #Mortality
  nb4-nb5, #SES
  nb5-nb6, #Lifestyle
  nb6-nb7, #SDI
  nb7,
  nb7-nb9,
  nb7-nb8,
  nb8-nb9,
  nb9) %>% format(big.mark=",")

flowchart <- data.frame(
  flowchart_steps, flowchart_filters, flowchart_n)

flowchart


#Anthropometry minimum and maximum values
B_minmax <- mcps_fin %>% select(
  MALE, Height, Weight, Waist, Hip, BMI, WHtR, WHR) %>%
  mutate(across(everything(),  \(x) round(x, 1) )) %>%
  reframe(
    Height = paste0(min(Height), "-", max(Height), " cm"),
    Weight = paste0(min(Weight), "-", max(Weight), " kg"),
    Waist = paste0(min(Waist), "-", max(Waist), " cm"),
    BMI = paste0(min(BMI), "-", max(BMI), " kg/m^2"),
    WHtR = paste0(min(WHtR), "-", max(WHtR)),
    WHR = paste0(min(WHR), "-", max(WHR)),
    .by="MALE") %>% select(-1) %>% t %>% data.frame %>%
  rownames_to_column() %>% `colnames<-`(LETTERS[1:3]) %>%
  transmute("Women" = paste0(A, " ", B),
            "Men" = paste0(A, " ", C))

paste0(
  "Men p0.1-p99.9: " %>% paste0(paste(B_minmax$Men, collapse=", ")), ". ",
  "Women p0.1-p99.9: " %>% paste0(paste(B_minmax$Women, collapse=", "))
  )


####  Resurvey: Flowchart --------------------SF2----- ####

#5.5: Missing sociodemographics
mcps_r5.5 <- mcps_r %>% filter(
  !is.na(D000), !is.na(PERSON_YEARS))

#6: Missing sociodemographics
mcps_r6 <- mcps_r5.5 %>% filter(
  !is.na(district) | !is.na(R_district),
  !is.na(education) | !is.na(R_education),
  !is.na(sdi_fin) | !is.na(R_sdi_fin)) %>%
  filter(!is.na(education))

#7: Missing lifestyle
mcps_r7 <- mcps_r6 %>% filter(
  !is.na(smoking) | !is.na(R_smoking),
  !is.na(drinking) | !is.na(R_drinking),
  !is.na(phys_act) | !is.na(R_phys_act),
  !is.na(sleep) | !is.na(R_sleep)) %>%
  filter(!is.na(R_drinking) | !is.na(pred_dm)) %>%
  filter(!is.na(smoking))

#8: Missing diabetes category
mcps_r8 <- mcps_r7 %>%
  filter(!is.na(pred_dm) | !is.na(R_pred_dm)) %>%
  filter(!is.na(R_pred_dm) | !is.na(sleep),
         !is.na(pred_dm) | !is.na(R_sleep))

#9: Missing hypertension category
mcps_r9 <- mcps_r8 %>%
  filter(!is.na(hta_group) | !is.na(R_hta_group))
mcps_r <- mcps_r9

nr5.5 <- nrow(mcps_r5.5); remove(mcps_r5.5); remove(mcps_r_)
nr6 <- nrow(mcps_r6); remove(mcps_r6)
nr7 <- nrow(mcps_r7); remove(mcps_r7)
nr8 <- nrow(mcps_r8); remove(mcps_r8)
nr9 <- nrow(mcps_r9); remove(mcps_r9)

#Flowchart
r_flowchart_steps <- c(
  "MCPS RESURVEY",
  "",
  "",
  "",
  "",
  "",
  "",
  "Complete data for AnthropoAgeAccel",
  "",
  "",
  "",
  "",
  "",
  "",
  "Longitudinal drivers of aging")

r_flowchart_filters <- c(
  "",
  "Anthropometry exclusions",
  "Baseline missing",
  "Baseline outside ranges",
  "Resurvey missing anthr.",
  "Resurvey missing BIA",
  "Resurvey outside ranges",
  "",
  "Missing data exclusions",
  "Mortality follow-up",
  "Sociodemographics",
  "Lifestyle",
  "Diabetes category",
  "Blood pressure status",
  "")

r_flowchart_n <- c(
  nr0,
  nr0-nr5, #All anthropometry
  nr0-nr1, #Missing baseline 
  nr1-nr2, #Extreme baseline
  nr2-nr3, #Missing resurvey (A)
  nr3-nr4, #Missing resurvey (B)
  nr4-nr5, #Extreme resurvey
  nr5,
  nr5-nr9, #All missing
  nr5-nr5.5,
  nr5.5-nr6, #SES
  nr6-nr7, #Lifestyle
  nr7-nr8, #Diabetes category
  nr8-nr9, #Hypertension category
  nr9) %>% format(big.mark=",")

r_flowchart <- data.frame(
  r_flowchart_steps, r_flowchart_filters, r_flowchart_n)
r_flowchart


#Anthropometry minimum and maximum values
R_minmax <- mcps_r %>% select(
  MALE, R_Height, R_Weight, R_Waist, R_Hip, R_BMI, R_WHtR, R_WHR) %>%
  mutate(across(everything(),  \(x) round(x, 1) )) %>%
  reframe(
    Height = paste0(min(R_Height), "-", max(R_Height), " cm"),
    Weight = paste0(min(R_Weight), "-", max(R_Weight), " kg"),
    Waist = paste0(min(R_Waist), "-", max(R_Waist), " cm"),
    BMI = paste0(min(R_BMI), "-", max(R_BMI), " kg/m^2"),
    WHtR = paste0(min(R_WHtR), "-", max(R_WHtR)),
    WHR = paste0(min(R_WHR), "-", max(R_WHR)),
    .by="MALE") %>% select(-1) %>% t %>% data.frame %>%
  rownames_to_column() %>% `colnames<-`(LETTERS[1:3]) %>%
  transmute("Women" = paste0(A, " ", B),
            "Men" = paste0(A, " ", C))

paste0(
  "Men p0.1-p99.9: " %>% paste0(paste(R_minmax$Men, collapse=", ")), ". ",
  "Women p0.1-p99.9: " %>% paste0(paste(R_minmax$Women, collapse=", "))
)




####  Baseline: Population table--------------T1****** ####

# Variables
t1_vars <- c(
  "age", "sex", "district", "education", "job", "sdi_fin", 
  "smoking", "drinking", "phys_act", "sleep3",
  "Height", "Weight", "Waist", "Hip", "BMI", "ICE", "ICC",
  "AnthropoAge", "AnthropoAgeAccel", "accel",
  "pred_dm", "hta_group", "disease_count", "PERSON_YEARS", "D000")

# Labels
t1_labs <- c(
  "Age (years)", "Sex", "District of residence", "Education level",
  "Job status", "Social Development Index",
  "Smoking status", "Alcohol consumption", "Physical activity",
  "Hours slept per night", "Height (cm)", "Weight (kg)",
  "Waist circumference (cm)", "Hip circumference (cm)",
  "Body Mass Index (kg/m^2)", "Waist-to-Height Ratio", "Waist-Hip Ratio",
  "AnthropoAge (years)", "AnthropoAgeAccel (years)", "Accelerated aging",
  "Diabetes category", "Blood pressure status",
  "Other chronic disease", "Follow-up (years)", "Mortality")

# Data frame to use
t1_data <- mcps_fin %>% select(all_of(t1_vars))

# Set labels
for(i in seq_along(t1_data)){
  attr(t1_data[[ t1_vars[i] ]], "label") <- t1_labs[i]}

# Set table parameters
set_flextable_defaults(font.size = 10, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

# Create table
t1_data %>%
  tbl_summary(
    by = accel, missing = "no", statistic = list(
      all_continuous() ~ "{p50} ({p25}, {p75})",
      all_categorical() ~ "{p}%", D000 ~ "{n} ({p}%)"),
    digits = list(all_categorical() ~ 1)) %>%
  bold_labels() %>% add_overall() %>%
  as_flex_table() %>% align(align = "center",part = "all") %>% 
  autofit() -> t1

# Export table
doc <- read_docx() %>% body_add_flextable(value = t1, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/Table1.docx")

paste0(
  "The sex-specific income distributions ",
  "for men and women, respectively, are: ",
  table(mcps_fin$income_adj, mcps_fin$sex) %>%
    (\(x) (prop.table(x, 2)*100) %>% round(1)) %>%
    (\(x) paste0(x[,"Men"], "% and ", x[,"Women"], "% (",
                 rownames(x), ")")) %>% paste0(collapse="; "))



####  Resurvey: Population table--------------ST2----- ####

# Variables
st2_vars <- c(
  "YEARS_BASELINE_RESURVEY", "age", "AnthropoAge", "AnthropoAgeAccel",
  "Height", "Weight", "Waist", "Hip", "BMI", "ICE", "ICC",
  "sex", "district", "education", "sdi_fin",
  "smoking", "drinking", "phys_act", "sleep3",
  "pred_dm", "hta_group", "disease_count", "accel")
new_vars <- c("PERSON_YEARS_2", "D000")

# Labels
st2_labs <- c(
  "Years since baseline", "Chronological Age (years)",
  "AnthropoAge (years)", "AnthropoAgeAccel (years)",
  "Height (cm)", "Weight (kg)", "WC (cm)", "HC (cm)",
  "BMI (kg/m^2)", "WHtR", "WHR",
  "Women", "Iztapalapa residents", "Education level", "SDI",
  "Smoking status", "Alcohol consumption",
  "Physical activity", ">8 hrs slept per night",
  "Diabetes category", "Hypertension category", "Other diseases",
  "Accelerated aging", "Follow-up time (years)", "Mortality")

# Data frame to use
mcps_r$R_YEARS_BASELINE_RESURVEY <- mcps_r$YEARS_BASELINE_RESURVEY
tB_data <- mcps_r %>% select(all_of(c(st2_vars, new_vars)))
tR_data <- mcps_r %>% select(all_of(c(paste0("R_", st2_vars), new_vars)))
tB_data$YEARS_BASELINE_RESURVEY <- 0
nrow(tB_data %>% na.omit); nrow(tR_data %>% na.omit)

# Change names resurvey
names(tR_data) <- names(tB_data)

# Set labels baseline
for(i in seq_along(tB_data)){
  attr(tB_data[[ c(st2_vars, new_vars)[i] ]], "label") <- st2_labs[i]}

# Set labels resurvey
for(i in seq_along(tR_data)){
  attr(tR_data[[ c(st2_vars, new_vars)[i] ]], "label") <- st2_labs[i]}

# Set table parameters
set_flextable_defaults(font.size = 9, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

# Create table baseline
tB_data %>% na.omit %>%
  tbl_summary(
    by = accel, statistic = list(
      all_continuous() ~ "{p50} ({p25}, {p75})",
      all_categorical() ~ "{p}%"),
    type = list(YEARS_BASELINE_RESURVEY ~ "continuous"),
    digits = list(all_categorical() ~ 1,
                  YEARS_BASELINE_RESURVEY ~ 0,
                  PERSON_YEARS_2 ~ 0, BMI ~ 1)) %>%
  bold_labels() %>% add_overall() %>%
  modify_spanning_header(
    all_stat_cols() ~ "**Baseline (1998-2004)**") -> st2B

# Create table resurvey
tR_data %>% na.omit %>% 
  tbl_summary(
    by = accel, missing = "no", statistic = list(
      all_continuous() ~ "{p50} ({p25}, {p75})",
      all_categorical() ~ "{p}%"),
    digits = list(all_categorical() ~ 1,
                  YEARS_BASELINE_RESURVEY ~ 1,
                  PERSON_YEARS_2 ~ 1, BMI ~ 1)) %>%
  bold_labels() %>% add_overall() %>%
  modify_spanning_header(
    all_stat_cols() ~ "**Resurvey (2015-2019)**") -> st2R

# Merge table
gtsummary::tbl_merge(
  tbls = list(st2B, st2R), 
  tab_spanner = c("**Baseline characteristics (1998-2004)**",
                  "**Resurvey characteristics (2015-2019)**")) %>%
  as_flex_table() %>% autofit() %>%
  align(align = "center",part = "all") %>% vline(j=c(1,4)) -> st2; st2

# Export table
doc <- read_docx() %>% body_add_flextable(value = st2, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS2.docx")



#### S-AnthropoAge in MCPS--------------------F1****** ####
#----------------------------- PREPARE DATA -----------------------------------#
# Add random dispersion to smooth curves
set.seed(123); smooth.wh <- rnorm(nrow(mcps_fin), 0, 1)
mcps_fin$Weight2 <- mcps_fin$Weight + smooth.wh
mcps_fin$Height2 <- mcps_fin$Height + smooth.wh

# Randomly sample 50K subjects to make scatterplots feasible
set.seed(123); mcps_samp <- mcps_fin[sample(1:nrow(mcps_fin), 50000),]

# Dataset to create faceted density and scatter plots
data_dens <- rbind(
  transmute(mcps_fin, PATID, Sex, "Ant"=Weight2, "Metric"=1, AAA_1y),
  transmute(mcps_fin, PATID, Sex, "Ant"=Height2, "Metric"=2, AAA_1y),
  transmute(mcps_fin, PATID, Sex, "Ant"=BMI, "Metric"=3, AAA_1y),
  transmute(mcps_fin, PATID, Sex, "Ant"=ICE, "Metric"=4, AAA_1y),
  transmute(mcps_fin, PATID, Sex, "Ant"=ICC, "Metric"=5, AAA_1y)) %>%
  mutate("Metric"=factor(Metric, 1:5, c(
    "Weight (kg)", "Height (cm)", "BMI (kg/m^2)", "WHtR", "WHR")))
data_scatt <- data_dens %>% filter(PATID%in%mcps_samp$PATID)


#----------------------------- AGE X ANTHROPOAGE PLOT -------------------------#
# AnthropoAge vs Age scatter plots faceted by sex
mcps_samp %>%
  ggplot(aes(x=Age, y=AnthropoAge)) +
  # Rasterise jitter layer to reduce file size
  rasterise(geom_jitter(aes(color=Sex), alpha=0.75, size=2), dpi=600) +
  geom_smooth(color="black", method="lm", fullrange=F) +
  facet_wrap(~Sex, scales="fixed", ncol=2, nrow=1) +
  scale_color_manual(values = c("#6F9EBB", "#E06A79")) + theme_bw() +
  labs(y="AnthropoAge (years)", x="Chronological Age (years)") +
  theme(axis.text = element_text(size=10),
        axis.title = element_text(size=12, face = "bold"),
        strip.text = element_text(size=12, face = "bold"),
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=10),
        legend.key.size = unit(0.5,"cm"),
        legend.position = "none")  -> f1a; f1a


#----------------------------- ANTHROPOAGEACCEL PLOT --------------------------#
# Obtain max density by sex to normalize density plot to [0,1]
div <- mcps_fin %>% group_by(Sex) %>% summarise(
  max = max(density(AnthropoAgeAccel)$y)) %>% pull(max) %>% max

# Obtain median (IQR) labels for AnthropoAgeAccel
labels_sex <- with(mcps_fin, tapply(
  X = AnthropoAgeAccel, INDEX = Sex, FUN = function(x){
    a <- quantile(x, c(0.5, 0.25, 0.75)) %>% round(2)
    paste0(a[1], " (", a[2], ", ", a[3], ")")}))

# Create a false faceting variable to align plots
mcps_fin$facet_dummy <- " "

# Density plot faceted by sex
mcps_fin %>%
  ggplot(aes(x=AnthropoAgeAccel, fill=Sex)) + 
  # Normalize to [0,1] by dividing by the max density
  geom_density(aes(y=after_stat(density/div)), alpha=0.6) + theme_bw() +
  geom_vline(xintercept=0, linetype=2, color="black", linewidth=0.75) +
  facet_grid(~facet_dummy) +
  annotate("text", x=16, y=c(0.78, 0.72), label=labels_sex, size=4,
           color=c("#255f85", "#c5283d"), fontface="bold.italic") +
  scale_fill_manual(values = c("#255f85", "#c5283d")) +
  labs(y="Scaled density", x="AnthropoAgeAccel (years)") +
  theme(axis.title.x = element_text(size=12, face = "bold"),
        axis.title.y = element_text(size=12, face = "bold"),
        strip.text = element_text(size=12, face = "bold"),
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(size=10),
        legend.title = element_blank(),
        legend.text = element_text(size=10),
        legend.key.size = unit(0.5,"cm"),
        legend.position = "inside",
        legend.background = element_blank(),
        legend.position.inside = c(0.7,0.9)) -> f1b; f1b


#----------------------------- AAA X ANTHROPOMETRY PLOTS ----------------------#
# Obtain mean values for each measure to add vertical lines
means_sa <- data_scatt %>% group_by(Sex, Metric) %>%
  summarise(mean_x = mean(Ant, na.rm = TRUE))

data_scatt %>%
  ggplot(aes(x=Ant, y=AAA_1y, color=Sex)) +
  facet_grid(Sex ~ Metric, scales = "free_x", switch = "x") +
  # Rasterise point layer to reduce file size
  rasterise(geom_point(alpha=0.75, size=2), dpi=600) +
  geom_hline(yintercept=0, linetype=2, linewidth=.7) +
  geom_vline(data=means_sa, aes(xintercept=mean_x),
             linetype=2, linewidth=.7) +
  geom_smooth(color="black", fullrange=F) + theme_bw() +
  scale_color_manual(values = c("Men"="#6F9EBB", "Women"="#E06A79")) +
  labs(x=NULL, y="AnthropoAgeAccel (years)") +
  theme(axis.title.y = element_text(size=12, face = "bold"),
        axis.text.y = element_text(size=10),
        strip.text.y = element_text(size=12, face = "bold"),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        strip.text.x = element_blank(),
        axis.ticks.x = element_blank(), 
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=10),
        legend.key.size = unit(0.5,"cm"),
        legend.position = "none") -> f1d; f1d


#----------------------------- ANTHROPOMETRY DENSITIES ------------------------#
# Filter dataset by metric
levs_ <- data_dens$Metric %>% levels
dens1 <- filter(data_dens, Metric==levs_[1])
dens2 <- filter(data_dens, Metric==levs_[2])
dens3 <- filter(data_dens, Metric==levs_[3])
dens4 <- filter(data_dens, Metric==levs_[4])
dens5 <- filter(data_dens, Metric==levs_[5])

# Obtain max density by metric and sex to normalize density plots to [0,1]
max1 <- dens1 %>% group_by(Sex) %>%
  summarise(max = max(density(Ant)$y)) %>% pull(max) %>% max
max2 <- dens2 %>% group_by(Sex) %>%
  summarise(max = max(density(Ant)$y)) %>% pull(max) %>% max
max3 <- dens3 %>% group_by(Sex) %>%
  summarise(max = max(density(Ant)$y)) %>% pull(max) %>% max
max4 <- dens4 %>% group_by(Sex) %>%
  summarise(max = max(density(Ant)$y)) %>% pull(max) %>% max
max5 <- dens5 %>% group_by(Sex) %>%
  summarise(max = max(density(Ant)$y)) %>% pull(max) %>% max

# Custom function to obtain normalized density per metric
normdens_fn <- function(x, y){data.frame(
  "Ant"=density(dens_[[x]]$Ant[dens_[[x]]$Sex==y])$x,
  "dens"=density(dens_[[x]]$Ant[dens_[[x]]$Sex==y])$y) %>%
    mutate("normdens"=dens/max_[[x]], "Sex"=y, "Metric"=levs_[x])}

# Obtain new data with normalized density
dens_ <- list(dens1, dens2, dens3, dens4, dens5)
max_ <- list(max1, max2, max3, max4, max5)
levs_ <- data_dens$Metric %>% levels

data_norm <- rbind(normdens_fn(1, "Men"), normdens_fn(1, "Women"),
                   normdens_fn(2, "Men"), normdens_fn(2, "Women"),
                   normdens_fn(3, "Men"), normdens_fn(3, "Women"),
                   normdens_fn(4, "Men"), normdens_fn(4, "Women"),
                   normdens_fn(5, "Men"), normdens_fn(5, "Women"))

# Create a false faceting variable to align plots
data_norm$facet_dummy <- " "

# Set lower and upper limits per measure based on original data
l_ <- data_dens %>% group_by(Metric) %>% summarise(a=min(Ant)) %>% pull(a)
u_ <- data_dens %>% group_by(Metric) %>% summarise(b=max(Ant)) %>% pull(b)

# Density plot faceted by sex and metric
data_norm %>% mutate(
  "Metric"=factor(Metric, levels=levs_)) %>%
  filter(Metric!=levs_[1] | Metric==levs_[1] & between(Ant, l_[1], u_[1]),
         Metric!=levs_[2] | Metric==levs_[2] & between(Ant, l_[2], u_[2]),
         Metric!=levs_[3] | Metric==levs_[3] & between(Ant, l_[3], u_[3]),
         Metric!=levs_[4] | Metric==levs_[4] & between(Ant, l_[4], u_[4]),
         Metric!=levs_[5] | Metric==levs_[5] & between(Ant, l_[5], u_[5])) %>%
  ggplot(aes(x=Ant, y=normdens, fill=Sex)) +
  geom_line() + geom_area(alpha=.6, position="identity") +
  scale_fill_manual(values = c("#255f85","#c5283d")) +
  facet_grid(facet_dummy ~ Metric, scales = "free_x", switch = "x") +
  labs(x=NULL, y="Density") + theme_bw() +
  scale_y_continuous(breaks = c(0,.5,1)) +
  theme(axis.text = element_text(size=10),
        axis.title = element_text(size=12, face = "bold"),
        strip.text = element_text(size=12, face = "bold"),
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = margin(t=0),
        legend.title = element_blank(),
        legend.text = element_text(size=10),
        legend.key.size = unit(0.5,"cm"),
        legend.position = "none") -> f1c; f1c


#----------------------------- ARRANGE AND SAVE -------------------------------#
p1 <- ggarrange(f1a, f1b, ncol=2, nrow=1, labels=LETTERS[1:2],
                widths=c(1, 0.5), align="h")
p2 <- ggarrange(f1d, f1c, ncol=1, nrow=2, labels=c("C",""),
                heights=c(.75, .25), align="v")
fig1 <- ggarrange(p1, p2, ncol=1, nrow=2, labels=NULL, heights=c(1, 1))


# Save
#R in my computer (Mac Intel) often fails to save plots in PDF due to an issue
#in grDevices::dev.off(), thus I implemented a loop to make sure it's saved

{
  #1) Pathway of the file (from wd)
  remove(OUT_DIR)
  OUT_DIR <- "Figures/Figure1.pdf"
  
  #2) Remove the previous version of the file
  system(glue("rm -rf '{OUT_DIR}'"))
  
  #3) Check if the file exists
  CONDITION <- system(glue("ls '{OUT_DIR}'"), intern = T) %>%
    (\(x) length(x)==0) #If length == 0, the file does NOT exist
  
  #4) Try saving until the condition (length == 0) is no longer met
  while(CONDITION){
    ggsave(
      fig1, file="Figures/Figure1.pdf",
      width=25, height=25, units="cm", dpi=600)
    
    CONDITION <- system(glue("ls '{OUT_DIR}'"), intern = T) %>%
      (\(x) length(x)==0) #If length == 0, the file does NOT exist
  }
}



#### --------------------------------------------------------------MORTALITY--## -####
#### Custom functions 1 ------------------------------ ####

# Function to filter mcps by sex
flsx <- function(x,y) filter(x, MALE==y)

# Custom function for cause-specific mortality Cox w/ different adjustments
cox_fn <- function(x=mcps_fin, y="D000", z="AnthropoAgeAccel", a=4){
  #x: Database
  #y: Outcome (cause of death)
  #z: "AnthropoAgeAccel" to include and "1" to omit AAA
  #a: Level of adjustment (1 to 5)

    adj_ <-  paste0(c(
    " + Age + strata(Sex)", #a1: age + strata(sex)
    "+ COYOACAN + education + IDS", #a2: a1 + SES
    "+ drinking + smoking + phys_act", #a3: a2 + lifestyle
    "+ n_comorb", #a4 (default): a3 + comorbidities
    "+ WHR")[1:a], collapse = "") #a5: a4 + WHR
  
  formula_ <- as.formula(paste0(
    "Surv(PERSON_YEARS,", y, ") ~", z, adj_))
  
  m1 <- coxph(formula=formula_, data=x, x=T, y=T)
  
  return(m1)
}

# Custom function to get HRs with 95%CIs
hr_get <- function(a){
  a_ <- a
  b_ <- c("Adj: CA", "+ SES", "+ Lifestyle",
          "+ Comorb.")[as.numeric(deparse(substitute(a)) %>% substr(6,6))]
  c_ <- c(a="AAA 1-SD", B="AAA 1-year",
          C="AAA > 0")[deparse(substitute(a)) %>% substr(9,9)]
  d_ <- paste0("Hazard Ratio (95% Confidence Interval).", c_,".", b_)
  e_ <- c(a="Overall", m="Males", f="Females")[deparse(
    substitute(a)) %>% substr(5,5)]
  
  do.call(rbind, lapply(
    a_, function(x) summary(x)$conf.int[1,c(1,3:4)])) %>%
    as.data.frame() %>% `colnames<-`(c("mean", "lower", "upper")) %>% transmute(
      paste0(sprintf("%#.2f", mean), " (", sprintf("%#.2f", lower), "–",
             sprintf("%#.2f", upper), ")")) %>%
    `colnames<-`(d_) %>% mutate("Sex"=e_) %>% select(2:1)
}


#### Main Cox models --------------------------------- ####

#----------------------------- MODEL "DICTIONARY" -----------------------------#
#Lists of cox models for 10 mortality causes (including all-cause)

#cox.a10._ = All, age+sex** adjustment, CA alone
#cox.a11._ = All, age+sex** adjustment, CA + AAA
#cox.a30._ = All, SE + lifestyle adj. , CA alone
#cox.a31._ = All, SE + lifestyle adj. , CA + AAA
#cox.a40._ = All, diseases adjustment , CA alone
#cox.a41._ = All, diseases adjustment , CA + AAA
#cox.a50._ = All, anthropometry adj.  , CA alone
#cox.a51._ = All, anthropometry adj.  , CA + AAA

#** Sex stratified: strata(MALE)
#cox.m10._ = Males, age+sex** adjustment, CA alone
#cox.m11._ = Males, age+sex** adjustment, CA + AAA
#cox.m30._ = Males, SE + lifestyle adj. , CA alone
#cox.m31._ = Males, SE + lifestyle adj. , CA + AAA
#cox.m40._ = Males, diseases adjustment , CA alone
#cox.m41._ = Males, diseases adjustment , CA + AAA
#cox.m50._ = Males, anthropometry adj.  , CA alone
#cox.m51._ = Males, anthropometry adj.  , CA + AAA

#cox.f10._ = Females, age       adjustment, CA alone
#cox.f11._ = Females, age+sex** adjustment, CA + AAA
#cox.f30._ = Females, SE + lifestyle adj. , CA alone
#cox.f31._ = Females, SE + lifestyle adj. , CA + AAA
#cox.f40._ = Females, #diseases adjustment, CA alone
#cox.f41._ = Females, #diseases adjustment, CA + AAA
#cox.f50._ = Females, anthropometry adj.  , CA alone
#cox.f51._ = Females, anthropometry adj.  , CA + AAA

#model.A = AAA PER 1-SD
#model.B = AAA PER 1-year
#model.C = AAA > 0


#------------------------- MODELS WITH AAA PER 1-SD ---------------------------#
cause_code <- as.list(causes0)
cause_code

#All participants
cox.a10.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="1", a=1)
cox.a11.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=1)
cox.a30.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="1", a=3)
cox.a31.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=3)
cox.a40.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="1", a=4)
cox.a41.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=4)
cox.a50.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="1", a=5)
cox.a51.A <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=5)
#Male participants
cox.m10.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="1", a=1)
cox.m11.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_sd", a=1)
cox.m30.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="1", a=3)
cox.m31.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_sd", a=3)
cox.m40.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="1", a=4)
cox.m41.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_sd", a=4)
cox.m50.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="1", a=5)
cox.m51.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_sd", a=5)
#Female participants
cox.f10.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="1", a=1)
cox.f11.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_sd", a=1)
cox.f30.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="1", a=3)
cox.f31.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_sd", a=3)
cox.f40.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="1", a=4)
cox.f41.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_sd", a=4)
cox.f50.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="1", a=5)
cox.f51.A <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_sd", a=5)


#-------------------------- MODELS WITH AAA PER 1-year ------------------------#
#All participants
cox.a41.B <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="AAA_1y", a=4)
#Male participants
cox.m41.B <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_1y", a=4)
#Female participants
cox.f41.B <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_1y", a=4)


#----------------------------- MODELS WITH AAA > 0 ----------------------------#
#All participants
cox.a41.C <- cause_code %>% lapply(cox_fn, x=mcps_fin, z="accel", a=4)
#Male participants
cox.m41.C <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="accel", a=4)
#Female participants
cox.f41.C <- cause_code %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="accel", a=4)



#### Main HR forest plot ---------------------F2****** ####
## HRs for all-cause and cause-specific mortality ##
forest_xlab <- paste0("HR per 1-SD increase in AnthropoAgeAccel (~",
                      round(AAA_scale, 1), " years)")

#Number of deaths by sex
deaths <- mcps_fin %>% group_by(Sex) %>%
  select(Sex, all_of(unname(causes0))) %>%
  summarise(across(starts_with("D"),  ~sum(.x ))) %>%
  ungroup %>% select(-1) %>% t %>% data.frame %>%
  `colnames<-`(c("Men", "Women")) %>% mutate("Overall"=Men+Women)

#Men
hr1 <- do.call(rbind, lapply(
  cox.m41.A, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,1]) %>% mutate("sex"=1, "cause"=names(causes0)) %>%
  `rownames<-`(NULL)

#Women
hr2 <- do.call(rbind, lapply(
  cox.f41.A, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,2]) %>% mutate("sex"=2, "cause"=names(causes0)) %>%
  `rownames<-`(NULL)

#Overall
hr3 <- do.call(rbind, lapply(
  cox.a41.A, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,3]) %>% mutate("sex"=3, "cause"=names(causes0)) %>%
  `rownames<-`(NULL)

#Merge data
hr_data <- rbind(hr1, hr2, hr3) %>% mutate(
  "sex" = factor(sex, 1:3, c("Men", "Women", "Overall")),
  "lab" = ifelse(sex=="Men", cause, NA),
  "cause" = factor(cause, levels=names(causes0)),
  "hr" = paste0(sprintf("%#.2f", mean), " (",
                sprintf("%#.2f", lower), "–",
                sprintf("%#.2f", upper), ")")) %>%
  arrange(cause, sex) %>% select(c(7, 5:4, 8, 1:3))


## Set forest plot parameters ##
#Box shapes
nc <- length(causes0)
gp1 <- gpar(col = "#0B2E4A", fill = "#255F85")
gp2 <- gpar(col = "#4A0B0B", fill = "#C5283D")
gp3 <- gpar(col = "black", fill = "gray70")
ln1 <- gpar(lwd = 1.5, col="#0B2E4A")
ln2 <- gpar(lwd = 1.5, col="#4A0B0B")
ln3 <- gpar(lwd = 1.5, col="black")

#Horizontal lines
hrzl_lines <- list(
  "1" = gpar(col = "gray70", lwd = 1),
  "2" = gpar(col = "gray70", lwd = 1),
  "5" = gpar(col = "gray70", lwd = 1),
  "8" = gpar(col = "gray70", lwd = 1),
  "11" = gpar(col = "gray70", lwd = 1),
  "14" = gpar(col = "gray70", lwd = 1),
  "17" = gpar(col = "gray70", lwd = 1),
  "20" = gpar(col = "gray70", lwd = 1),
  "23" = gpar(col = "gray70", lwd = 1),
  "26" = gpar(col = "gray70", lwd = 1),
  "29" = gpar(col = "gray70", lwd = 1),
  "32" = gpar(col = "gray70", lwd = 1))

#Fonts
col_styles <- fpTxtGp(
  label = list(
    gpar(fontface = "bold", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975)),
  ticks = gpar(cex = 0.9),
  summary = gpar(fontface = "bold", cex = 1),
  xlab = gpar(fontface = "bold.italic", cex = 1.1))

## Create forest plot ##
hr_data %>% 
  forestplot::forestplot(
    labeltext = c(lab, sex, deaths, hr),
    is.summary = rep(c(F, F, T), nc),
    xlab = forest_xlab,
    graph.pos = 4, xlog = T,
    graphwidth = unit(9, "cm"),
    xticks = c(.85, 1, 1.15, 1.3, 1.45),
    hrzl_lines = hrzl_lines,
    shapes_gp = fpShapesGp(
      box = append(list(gp1), rep(list(gp1, gp2, gp3), nc)),
      lines = append(list(ln1), rep(list(ln1, ln2, ln3), nc)),
      summary = gp3,
      zero = gpar(col="black", lwd=1.25, lty=1))) %>% 
  fp_add_header(
    lab = "Cause of death", sex = "Sex",
    deaths = "No. deaths", hr = "HR (95% CI)") %>%
  fp_set_style(
    align = c("l","c","c","c"),
    txt_gp = col_styles) %>%
  fp_decorate_graph(
    box = gpar(col = "gray70")) -> forest1


## Save and adjust grid parameters ##
#HRs for the overall population (diamond box)
hrs_all <- hr_data$mean[hr_data$sex=="Overall"]
#Graphic parameters for all dotted lines
gp5 <- gpar(lty = 2, col = "black", lwd = 1.15, alpha=0.8)

#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#This stuff is VERY hit and miss, the dotted lines need to be readjusted
#after any tiny change (sometimes even without changing anything).
#I CANNOT guarantee that this will result in AESTHETICALLY identical plots
#(F2, SF3-SF6), but the risk estimates should stay the same regardless
#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#Save the plot as a PDF and measure the following distances in pixels (px):

#(NO ZOOM OUT, iMac 27-inch)
# .... dx1 = Distance from the left edge of the plot to the HR=1 line
# .... dx2 = Distance from the left edge of the plot to the top vertex of
#            the leftmost diamond (HR for external deaths)
# .... dx3 = Distance from the left edge to the right edge of the plot
#            (total width of the plot)
dx1 <- 544; dx2 <- 570.6; dx3 <- 954
lx <- dx2 - dx1 #Distance from the HR=1 line to the leftmost HR

#(ZOOM OUT X1, iMac 27-inch)
# .... dy1 = Distance from the top edge of the plot to second horizontal line
#            (beginning of the first cause of death segment)
# .... dy1 = Distance from the top edge of the plot to third horizontal line
#            (ending of the first cause of death segment)
# .... dy3 = Distance from the top edge to the bottom edge of the plot
#            (total height of the plot)
dy1 <- 37; dy2 <- 108.9; dy3 <- 812
ly <- dy2 - dy1 #Total distance of the first cause of death segment
ey <- dy1+ly*length(hrs_all) #Total height for the HR plotting area

#Predict the x-axis normalized parent coordinates for dotted lines
xc <- (dx1+(lx*(log10(hrs_all)/log10( hrs_all %>% min ))))/dx3
#Predict the y-axis normalized parent coordinates for dotted lines
yc <- (dy3-seq(dy1, ey, ly))/dy3

#Draw and save plot
#No while-loop needed because a different function is being used
grDevices::pdf(file="Figures/Figure2.pdf", width=(28)/2.54, height=(31.8)/2.54,
               family = "Helvetica", useDingbats = FALSE)
forest1
grid.lines(x = unit(xc[1], "npc"), y = unit(yc[1:2], "npc"), gp = gp5)
grid.lines(x = unit(xc[2], "npc"), y = unit(yc[2:3], "npc"), gp = gp5)
grid.lines(x = unit(xc[3], "npc"), y = unit(yc[3:4], "npc"), gp = gp5)
grid.lines(x = unit(xc[4], "npc"), y = unit(yc[4:5], "npc"), gp = gp5)
grid.lines(x = unit(xc[5], "npc"), y = unit(yc[5:6], "npc"), gp = gp5)
grid.lines(x = unit(xc[6], "npc"), y = unit(yc[6:7], "npc"), gp = gp5)
grid.lines(x = unit(xc[7], "npc"), y = unit(yc[7:8], "npc"), gp = gp5)
grid.lines(x = unit(xc[8], "npc"), y = unit(yc[8:9], "npc"), gp = gp5)
grid.lines(x = unit(xc[9], "npc"), y = unit(yc[9:10], "npc"), gp = gp5)
grid.lines(x = unit(xc[10], "npc"), y = unit(yc[10:11], "npc"), gp = gp5)
forest1
dev.off()



#### Supp. HR plot: Cardiovascular -----------SF3----- ####
forest_xlab <- paste0("HR per 1-SD increase in AnthropoAgeAccel (~",
                      round(AAA_scale, 1), " years)")

## Cox models ##
cause_code1 <- as.list(unname(causes1))
cs1a <- cause_code1 %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=4)
cs1m <- cause_code1 %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_sd", a=4)
cs1f <- cause_code1 %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_sd", a=4)


## HRs for all-cause and cause-specific mortality ##
#Number of deaths by sex
deaths <- mcps_fin %>% group_by(Sex) %>%
  select(Sex, all_of(unname(causes1))) %>%
  summarise(across(starts_with("D"),  ~sum(.x ))) %>%
  ungroup %>% select(-1) %>% t %>% data.frame %>%
  `colnames<-`(c("Men", "Women")) %>% mutate("Overall"=Men+Women)

#Men
s1.1 <- do.call(rbind, lapply(
  cs1m, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,1]) %>% mutate("sex"=1, "cause"=names(causes1))

#Women
s1.2 <- do.call(rbind, lapply(
  cs1f, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,2]) %>% mutate("sex"=2, "cause"=names(causes1))

#Overall
s1.3 <- do.call(rbind, lapply(
  cs1a, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,3]) %>% mutate("sex"=3, "cause"=names(causes1))

#Merge data
hrs1 <- rbind(s1.1, s1.2, s1.3) %>% mutate(
  "sex" = factor(sex, 1:3, c("Men", "Women", "Overall")),
  "lab" = ifelse(sex=="Men", cause, NA),
  "cause" = factor(cause, levels=names(causes1)),
  "hr" = paste0(sprintf("%#.2f", mean), " (",
                sprintf("%#.2f", lower), "–",
                sprintf("%#.2f", upper), ")")) %>%
  arrange(cause, sex) %>% select(c(7, 5:4, 8, 1:3))


## Set forest plot parameters ##
#Box shapes
nc <- length(causes1)
gp1 <- gpar(col = "#0B2E4A", fill = "#255F85")
gp2 <- gpar(col = "#4A0B0B", fill = "#C5283D")
gp3 <- gpar(col = "black", fill = "gray70")
ln1 <- gpar(lwd = 1.5, col="#0B2E4A")
ln2 <- gpar(lwd = 1.5, col="#4A0B0B")
ln3 <- gpar(lwd = 1.5, col="black")

#Horizontal lines
hrzl_lines <- list(
  "1" = gpar(col = "gray70", lwd = 1),
  "2" = gpar(col = "gray70", lwd = 1),
  "5" = gpar(col = "gray70", lwd = 1),
  "8" = gpar(col = "gray70", lwd = 1),
  "11" = gpar(col = "black", lwd = 1),
  "14" = gpar(col = "gray70", lwd = 1),
  "17" = gpar(col = "gray70", lwd = 1),
  "20" = gpar(col = "black", lwd = 1),
  "23" = gpar(col = "gray70", lwd = 1))

#Fonts
col_styles <- fpTxtGp(
  label = list(
    gpar(fontface = "bold", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975)),
  ticks = gpar(cex = 0.9),
  summary = gpar(fontface = "bold", cex = 1),
  xlab = gpar(fontface = "bold.italic", cex = 1.1))


## Create forest plot ##
hrs1$lower %>% min
hrs1$upper %>% max
hrs1 %>% 
  forestplot::forestplot(
    labeltext = c(lab, sex, deaths, hr),
    is.summary = rep(c(F, F, T), nc),
    xlab = forest_xlab,
    graph.pos = 4, xlog = T,
    graphwidth = unit(11, "cm"),
    xticks = c(0.75, 1, 1.25, 1.5),
    hrzl_lines = hrzl_lines,
    shapes_gp = fpShapesGp(
      box = append(list(gp1), rep(list(gp1, gp2, gp3), nc)),
      lines = append(list(ln1), rep(list(ln1, ln2, ln3), nc)),
      summary = gp3,
      zero = gpar(col="black", lwd=1.25, lty=1))) %>% 
  fp_add_header(
    lab = "Cause of death", sex = "Sex",
    deaths = "No. deaths", hr = "HR (95% CI)") %>%
  fp_set_style(
    align = c("l","c","c","c"),
    txt_gp = col_styles) %>%
  fp_decorate_graph(
    box = gpar(col = "gray70")) -> suppforrest1


#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#This stuff is VERY hit and miss, the dotted lines need to be readjusted
#after any tiny change (sometimes even without changing anything).
#I CANNOT guarantee that this will result in AESTHETICALLY identical plots
#(F2, SF3-SF6), but the risk estimates should stay the same regardless
#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

## Save and adjust grid parameters ##
hrs <- hrs1$mean[hrs1$sex=="Overall"]
gp5 <- gpar(lty = 2, col = "black", lwd = 1.15, alpha=0.8)

#Grid parameters
#Lowest HR (dx2): Peripheral artery disease
dx1 <- 477; dx2 <- 487.85; dx3 <- 780; lx <- dx2 - dx1
dy1 <- 51; dy2 <- 165.075; dy3 <- 907; ly <- dy2-dy1; ey<-dy1+ly*length(hrs)
xc <- (dx1+(lx*(log10(hrs)/log10(hrs %>% min ))))/dx3
yc <- (dy3-seq(dy1, ey, ly))/dy3

#Draw and save plot
grDevices::png(file="Figures/FigureS3.png",
               width=31, height=35, units = "cm", pointsize = 12.75,
               res = 600, type = "cairo", family = "Helvetica")
suppforrest1
grid.lines(x = unit(xc[1], "npc"), y = unit(yc[1:2], "npc"), gp = gp5)
grid.lines(x = unit(xc[2], "npc"), y = unit(yc[2:3], "npc"), gp = gp5)
grid.lines(x = unit(xc[3], "npc"), y = unit(yc[3:4], "npc"), gp = gp5)
grid.lines(x = unit(xc[4], "npc"), y = unit(yc[4:5], "npc"), gp = gp5)
grid.lines(x = unit(xc[5], "npc"), y = unit(yc[5:6], "npc"), gp = gp5)
grid.lines(x = unit(xc[6], "npc"), y = unit(yc[6:7], "npc"), gp = gp5)
grid.lines(x = unit(xc[7], "npc"), y = unit(yc[7:8], "npc"), gp = gp5)
suppforrest1
dev.off()



#### Supp. HR plot: HB + Pulmonary -----------SF4----- ####
forest_xlab <- paste0("HR per 1-SD increase in AnthropoAgeAccel (~",
                      round(AAA_scale, 1), " years)")

## Cox models ##
cause_code2 <- as.list(unname(causes2))
cs2a <- cause_code2 %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=4)
cs2m <- cause_code2 %>% lapply(cox_fn, x=flsx(mcps_fin,1), z="AAA_sd", a=4)
cs2f <- cause_code2 %>% lapply(cox_fn, x=flsx(mcps_fin,0), z="AAA_sd", a=4)


## HRs for all-cause and cause-specific mortality ##
#Number of deaths by sex
deaths <- mcps_fin %>% group_by(Sex) %>%
  select(Sex, all_of(unname(causes2))) %>%
  summarise(across(starts_with("D"),  ~sum(.x ))) %>%
  ungroup %>% select(-1) %>% t %>% data.frame %>%
  `colnames<-`(c("Men", "Women")) %>% mutate("Overall"=Men+Women)

#Men
s2.1 <- do.call(rbind, lapply(
  cs2m, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,1]) %>% mutate("sex"=1, "cause"=names(causes2))

#Women
s2.2 <- do.call(rbind, lapply(
  cs2f, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,2]) %>% mutate("sex"=2, "cause"=names(causes2))

#Overall
s2.3 <- do.call(rbind, lapply(
  cs2a, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,3]) %>% mutate("sex"=3, "cause"=names(causes2))

#Merge data
hrs2 <- rbind(s2.1, s2.2, s2.3) %>% mutate(
  "sex" = factor(sex, 1:3, c("Men", "Women", "Overall")),
  "lab" = ifelse(sex=="Men", cause, NA),
  "cause" = factor(cause, levels=names(causes2)),
  "hr" = paste0(sprintf("%#.2f", mean), " (",
                sprintf("%#.2f", lower), "–",
                sprintf("%#.2f", upper), ")")) %>%
  arrange(cause, sex) %>% select(c(7, 5:4, 8, 1:3))


## Set forest plot parameters ##
#Box shapes
nc <- length(causes2)
gp1 <- gpar(col = "#0B2E4A", fill = "#255F85")
gp2 <- gpar(col = "#4A0B0B", fill = "#C5283D")
gp3 <- gpar(col = "black", fill = "gray70")
ln1 <- gpar(lwd = 1.5, col="#0B2E4A")
ln2 <- gpar(lwd = 1.5, col="#4A0B0B")
ln3 <- gpar(lwd = 1.5, col="black")

#Horizontal lines
hrzl_lines <- list(
  "1" = gpar(col = "gray70", lwd = 1),
  "2" = gpar(col = "gray70", lwd = 1),
  "5" = gpar(col = "gray70", lwd = 1),
  "8" = gpar(col = "gray70", lwd = 1),
  "11" = gpar(col = "black", lwd = 1),
  "14" = gpar(col = "gray70", lwd = 1),
  "17" = gpar(col = "gray70", lwd = 1),
  "20" = gpar(col = "gray70", lwd = 1),
  "23" = gpar(col = "gray70", lwd = 1))

#Fonts
col_styles <- fpTxtGp(
  label = list(
    gpar(fontface = "bold", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975)),
  ticks = gpar(cex = 0.9),
  summary = gpar(fontface = "bold", cex = 1),
  xlab = gpar(fontface = "bold.italic", cex = 1.1))


## Create forest plot ##
hrs2$lower %>% min
hrs2$upper %>% max
hrs2 %>% 
  forestplot::forestplot(
    labeltext = c(lab, sex, deaths, hr),
    is.summary = rep(c(F, F, T), nc),
    xlab = forest_xlab,
    graph.pos = 4, xlog = T,
    graphwidth = unit(11, "cm"),
    xticks = c(0.8, 1, 1.2, 1.4, 1.6),
    hrzl_lines = hrzl_lines,
    shapes_gp = fpShapesGp(
      box = append(list(gp1), rep(list(gp1, gp2, gp3), nc)),
      lines = append(list(ln1), rep(list(ln1, ln2, ln3), nc)),
      summary = gp3,
      zero = gpar(col="black", lwd=1.25, lty=1))) %>% 
  fp_add_header(
    lab = "Cause of death", sex = "Sex",
    deaths = "No. deaths", hr = "HR (95% CI)") %>%
  fp_set_style(
    align = c("l","c","c","c"),
    txt_gp = col_styles) %>%
  fp_decorate_graph(
    box = gpar(col = "gray70")) -> suppforrest2


#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#This stuff is VERY hit and miss, the dotted lines need to be readjusted
#after any tiny change (sometimes even without changing anything).
#I CANNOT guarantee that this will result in AESTHETICALLY identical plots
#(F2, SF3-SF6), but the risk estimates should stay the same regardless
#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

## Save and adjust grid parameters ##
hrs <- hrs2$mean[hrs2$sex=="Overall"]
gp5 <- gpar(lty = 2, col = "black", lwd = 1.15, alpha=0.8)

#Grid parameters
#Lowest HR (dx2): Gallstone, biliary or pancreatic
dx1 <- 458; dx2 <- 517; dx3 <- 780; lx <- dx2 - dx1
dy1 <- 51; dy2 <- 165.075; dy3 <- 907; ly <- dy2-dy1; ey<-dy1+ly*length(hrs)
xc <- (dx1+(lx*(log10(hrs)/log10(hrs %>% min))))/dx3
yc <- (dy3-seq(dy1, ey, ly))/dy3

#Draw and save plot
grDevices::png(file="Figures/FigureS4.png",
               width=31, height=35, units = "cm", pointsize = 12.75,
               res = 600, type = "cairo", family = "Helvetica")
suppforrest2
grid.lines(x = unit(xc[1], "npc"), y = unit(yc[1:2], "npc"), gp = gp5)
grid.lines(x = unit(xc[2], "npc"), y = unit(yc[2:3], "npc"), gp = gp5)
grid.lines(x = unit(xc[3], "npc"), y = unit(yc[3:4], "npc"), gp = gp5)
grid.lines(x = unit(xc[4], "npc"), y = unit(yc[4:5], "npc"), gp = gp5)
grid.lines(x = unit(xc[5], "npc"), y = unit(yc[5:6], "npc"), gp = gp5)
grid.lines(x = unit(xc[6], "npc"), y = unit(yc[6:7], "npc"), gp = gp5)
grid.lines(x = unit(xc[7], "npc"), y = unit(yc[7:8], "npc"), gp = gp5)
suppforrest2
dev.off()




#### Supp. HR plot: Neoplastic ---------------SF5----- ####
forest_xlab <- paste0("HR per 1-SD increase in AnthropoAgeAccel (~",
                      round(AAA_scale, 1), " years)")

## Exclude sex-specific cancers ##
sex_cancers <- c("Breast","Uterine","Cervical",
                 "Other gynaecological (not uterus/cervix)","Prostate")
causes_sex <- causes3[names(causes3) %in% sex_cancers]
causes_cancer <- causes3[!names(causes3) %in% sex_cancers]

## Cox models ##
cause_code3 <- as.list(unname(causes_cancer))
cs3a <- cause_code3 %>% lapply(cox_fn, x=mcps_fin, z="AAA_sd", a=4)

## Sex-specific cancers ##
#Breast
cox_D031 <- cox_fn(x=mcps_fin %>% filter(MALE==0), y="D031",
                   z="AnthropoAgeAccel", a=4)
#Uterine
cox_D032 <- cox_fn(x=mcps_fin %>% filter(MALE==0), y="D032",
                   z="AnthropoAgeAccel", a=4)
#Cervical
cox_D033 <- cox_fn(x=mcps_fin %>% filter(MALE==0), y="D033",
                   z="AnthropoAgeAccel", a=4)
#Other GY
cox_D034 <- cox_fn(x=mcps_fin %>% filter(MALE==0), y="D034",
                   z="AnthropoAgeAccel", a=4)
#Prostate
cox_D036 <- cox_fn(x=mcps_fin %>% filter(MALE==1), y="D036",
                   z="AnthropoAgeAccel", a=4)

#Append sex-specific Cox models
cs3a[[12]] <- cox_D031
cs3a[[13]] <- cox_D032
cs3a[[14]] <- cox_D033
cs3a[[15]] <- cox_D034
cs3a[[16]] <- cox_D036

#Arrange into the original order
cs3a_fin <- (`names<-`(cs3a, c(causes_cancer, causes_sex)))[causes3]


## HRs for all-cause and cause-specific mortality ##
#Number of deaths by sex
remove_string <- paste0("/", format(cs3a_fin[[1]]$n, big.mark=","))
deaths <- cs3a_fin %>% sapply(
  function(x){paste0(x$nevent, "/", format(x$n, big.mark=","))}) %>%
  str_remove(remove_string) %>% as.data.frame()

#Dataset
hrs3 <- do.call(rbind, lapply(
  cs3a_fin, function(x)summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,1]) %>% mutate("sex"=3, "cause"=names(causes3)) %>%
  mutate(
    "lab" = cause,
    "cause" = factor(cause, levels=names(causes3)),
    "hr" = paste0(sprintf("%#.2f", mean), " (",
                  sprintf("%#.2f", lower), "–",
                  sprintf("%#.2f", upper), ")")) %>%
  arrange(cause) %>% select(c(7, 4, 8, 1:3))


## Set forest plot parameters ##
#Box shapes
nc <- length(causes3)
gp0 <- gpar(col = "black", fill = "gray90")
gp3 <- gpar(col = "black", fill = "gray70")
ln0 <- gpar(lwd = 1.5, col="black")
ln3 <- gpar(lwd = 1.5, col="black")

hrzl_lines <- list("1" = gpar(col = "gray70", lwd = 1),
                   "2" = gpar(col = "gray70", lwd = 1),
                   "18" = gpar(col = "gray70", lwd = 1))

#Fonts
col_styles <- fpTxtGp(
  label = list(
    gpar(fontface = "bold", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975)),
  ticks = gpar(cex = 0.9),
  summary = gpar(fontface = "bold", cex = 1),
  xlab = gpar(fontface = "bold.italic", cex = 1.1))


## Create forest plot ##
hrs3 %>% 
  forestplot::forestplot(
    labeltext = c(lab, deaths, hr),
    is.summary = as.logical(c(rep(F, nc-1),16)),
    xlab = forest_xlab,
    graph.pos = 3, xlog = T,
    graphwidth = unit(11, "cm"),
    xticks = c(0.75, 1, 1.25, 1.5),
    hrzl_lines = hrzl_lines,
    shapes_gp = fpShapesGp(
      box = append(list(gp0), rep(list(gp0), nc)),
      lines = append(list(ln0), rep(list(ln0), nc)),
      summary = gp3,
      zero = gpar(col="black", lwd=1.5, lty=1))) %>% 
  fp_add_header(
    lab = "Cause of death", deaths = "No. deaths", hr = "HR (95% CI)") %>%
  fp_set_style(
    align = c("l","c","c"),
    txt_gp = col_styles) %>%
  fp_decorate_graph(
    box = gpar(col = "gray70")) -> suppforrest3


#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#This stuff is VERY hit and miss, the dotted lines need to be readjusted
#after any tiny change (sometimes even without changing anything).
#I CANNOT guarantee that this will result in AESTHETICALLY identical plots
#(F2, SF3-SF6), but the risk estimates should stay the same regardless
#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

## Save and adjust grid parameters ##
hrs <- hrs3$mean[hrs3$lab=="ANY NEOPLASTIC"]
gp5 <- gpar(lty = 2, col = "black", lwd = 1.15, alpha=0.8)

#Grid parameters
dx1 <- 472; dx2 <- 491; dx3 <- 780; lx <- dx2 - dx1
dy1 <- 63; dy2 <- 849; dy3 <- 907; ly <- dy2-dy1; ey<-dy1+ly*length(hrs)
xc <- (dx1+(lx*(log10(hrs)/log10(hrs %>% min))))/dx3
yc <- (dy3-seq(dy1, ey, ly))/dy3

#Draw and save plot
grDevices::png(file="Figures/FigureS5.png",
               width=31, height=35, units = "cm", pointsize = 12.75,
               res = 600, type = "cairo", family = "Helvetica")
suppforrest3
grid.lines(x = unit(xc[1], "npc"), y = unit(yc[1:2], "npc"), gp = gp5)
suppforrest3
dev.off()


#### Supp. HR plot: Age categories -----------SF6----- ####
forest_xlab <- paste0("HR per 1-SD increase in AnthropoAgeAccel (~",
                      round(AAA_scale, 1), " years)")

## Custom functions ##
# Function to run Cox models in sex-age subpopulations
cox_int <- function(x=mcps_fin, y="D000", z="AAA_sd", a=4){
  adj_ <-  paste0(c(
    " + Age + strata(agecat) + strata(Sex)",
    "+ COYOACAN + education + IDS",
    "+ drinking + smoking + phys_act", "+ n_comorb")[1:a], collapse = "")
  
  formula_ <- as.formula(paste0(
    "Surv(PERSON_YEARS,", y, ") ~", z, adj_))
  m1 <- coxph(formula=formula_, data=x, x=T, y=T)
  return(m1)
}

# Function to filter mcps by sex and age group
flsxag <- function(x, y, sex=T, z=mcps_fin) {
  if(sex){data <- filter(z, MALE==x, agecat2==y)}
  else{data <- filter(z, agecat2==y)}
  return(data)}

## Cox models by MCPS subpopulations ##
cause_code <- as.list(unname(causes0))
mcps_fin$agecat2 <- as.numeric(mcps_fin$agecat)

#Overall
age1.o <- cause_code %>% lapply(cox_int, x=flsxag(0,1,F))
age2.o <- cause_code %>% lapply(cox_int, x=flsxag(0,2,F))
age3.o <- cause_code %>% lapply(cox_int, x=flsxag(0,3,F))


## HRs for all-cause and cause-specific mortality ##
#Number of deaths by sex
deaths <- mcps_fin %>%
  mutate(agecat = str_replace(agecat, "-", "_")) %>% 
  select(agecat, all_of(unname(causes0))) %>%
  summarise(across(starts_with("D"),  ~sum(.x )), .by=c(agecat)) %>%
  column_to_rownames(var = "agecat") %>% t %>% as.data.frame() %>%
  mutate("Overall" = `35_59` + `60_74` + `75_99`)

#35-59
age1 <- do.call(rbind, lapply(
  age1.o, function(x) summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,1]) %>% mutate("age"=1, "cause"=names(causes0))

#60-74
age2 <- do.call(rbind, lapply(
  age2.o, function(x) summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,2]) %>% mutate("age"=2, "cause"=names(causes0))

#75-99
age3 <- do.call(rbind, lapply(
  age3.o, function(x) summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,3]) %>% mutate("age"=3, "cause"=names(causes0))

#Overall
age4 <- do.call(rbind, lapply(
  cox.a41.A, function(x) summary(x)$conf.int[1,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>%
  cbind("deaths"=deaths[,4]) %>% mutate("age"=4, "cause"=names(causes0))

#Merge data
hr_ages <- rbind(age1, age2, age3, age4) %>% mutate(
  "age" = factor(age, 1:4, c("35-59 y", "60-74 y", "75-99 y", "Overall")),
  "lab" = ifelse(age=="35-59 y", cause, NA),
  "cause" = factor(cause, levels=names(causes0)),
  "hr" = paste0(sprintf("%#.2f", mean), " (",
                sprintf("%#.2f", lower), "–",
                sprintf("%#.2f", upper), ")")) %>%
  arrange(cause, age) %>% select(c(7, 5:4, 8, 1:3))

## Set forest plot parameters ##
#Box shapes
nc <- length(causes0)
gp1 <- gpar(col = "black", fill = "gray95")
gp2 <- gpar(col = "black", fill = "gray65")
gp3 <- gpar(col = "black", fill = "gray35")
gp4 <- gpar(col = "black", fill = "black")
ln1 <- gpar(lwd = 1.5, col="black")
ln2 <- gpar(lwd = 1.5, col="black")
ln3 <- gpar(lwd = 1.5, col="black")
ln4 <- gpar(lwd = 1.5, col="black")

#Horizontal lines
hrzl_lines <- list(
  "1" = gpar(col = "gray70", lwd = 1),
  "2" = gpar(col = "gray70", lwd = 1),
  "6" = gpar(col = "gray70", lwd = 1),
  "10" = gpar(col = "gray70", lwd = 1),
  "14" = gpar(col = "gray70", lwd = 1),
  "18" = gpar(col = "gray70", lwd = 1),
  "22" = gpar(col = "gray70", lwd = 1),
  "26" = gpar(col = "gray70", lwd = 1),
  "30" = gpar(col = "gray70", lwd = 1),
  "34" = gpar(col = "gray70", lwd = 1),
  "38" = gpar(col = "gray70", lwd = 1),
  "42" = gpar(col = "gray70", lwd = 1))

#Fonts
col_styles <- fpTxtGp(
  label = list(
    gpar(fontface = "bold", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975),
    gpar(fontface = "plain", cex = 0.975)),
  ticks = gpar(cex = 0.9),
  summary = gpar(fontface = "bold", cex = 1),
  xlab = gpar(fontface = "bold.italic", cex = 1.1))

## Create forest plot ##
hr_ages %>% 
  forestplot::forestplot(
    labeltext = c(lab, age, deaths, hr),
    is.summary = rep(c(F, F, F, T), nc),
    xlab = forest_xlab,
    graph.pos = 4, xlog = T,
    xticks = c(.85, 1, 1.15, 1.3, 1.45),
    hrzl_lines = hrzl_lines,
    shapes_gp = fpShapesGp(
      box = append(list(gp1), rep(list(gp1, gp2, gp3, gp4), nc)),
      lines = append(list(ln1), rep(list(ln1, ln2, ln3, ln4), nc)),
      summary = gp4,
      zero = gpar(col="black", lwd=1.25, lty=1))) %>% 
  fp_add_header(
    lab = "Cause of death", age = "Baseline age",
    deaths = "No. deaths", hr = "HR (95% CI)") %>%
  fp_set_style(
    align = c("l","c","c","c"),
    txt_gp = col_styles) %>%
  fp_decorate_graph(
    box = gpar(col = "gray70")) -> suppforest4


#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#This stuff is VERY hit and miss, the dotted lines need to be readjusted
#after any tiny change (sometimes even without changing anything).
#I CANNOT guarantee that this will result in AESTHETICALLY identical plots
#(F2, SF3-SF6), but the risk estimates should stay the same regardless
#!!!!!!!!!!!!!!!!!!!!!!!!!! ____ DISCLAIMER ____ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

## Save and adjust grid parameters ##
hrs <- hr_ages$mean[hr_ages$age=="Overall"]
gp5 <- gpar(lty = 2, col = "black", lwd = 1.15, alpha=0.8)

#Grid parameters
#Lowest HR (dx2): External
dx1 <- 435; dx2 <- 462.6; dx3 <- 780; lx <- dx2 - dx1
dy1 <- 34; dy2 <- 115.5; dy3 <- 907; ly <- dy2-dy1; ey<-dy1+ly*length(hrs)
xc <- (dx1+(lx*(log10(hrs)/log10(hrs %>% min))))/dx3
yc <- (dy3-seq(dy1, ey, ly))/dy3

#Draw and save plot
grDevices::png(file="Figures/FigureS6.png",
               width=31, height=35, units = "cm", pointsize = 12.75,
               res = 600, type = "cairo", family = "Helvetica")
suppforest4
grid.lines(x = unit(xc[1], "npc"), y = unit(yc[1:2], "npc"), gp = gp5)
grid.lines(x = unit(xc[2], "npc"), y = unit(yc[2:3], "npc"), gp = gp5)
grid.lines(x = unit(xc[3], "npc"), y = unit(yc[3:4], "npc"), gp = gp5)
grid.lines(x = unit(xc[4], "npc"), y = unit(yc[4:5], "npc"), gp = gp5)
grid.lines(x = unit(xc[5], "npc"), y = unit(yc[5:6], "npc"), gp = gp5)
grid.lines(x = unit(xc[6], "npc"), y = unit(yc[6:7], "npc"), gp = gp5)
grid.lines(x = unit(xc[7], "npc"), y = unit(yc[7:8], "npc"), gp = gp5)
grid.lines(x = unit(xc[8], "npc"), y = unit(yc[8:9], "npc"), gp = gp5)
grid.lines(x = unit(xc[9], "npc"), y = unit(yc[9:10], "npc"), gp = gp5)
grid.lines(x = unit(xc[10], "npc"), y = unit(yc[10:11], "npc"), gp = gp5)
suppforest4
dev.off()


#### Supp. HR plot: Non-linearity ------------SF7----- ####

vars <- c(
  "AnthropoAgeAccel", "Sex", "Age", "COYOACAN", "education", "IDS",
  "drinking", "smoking", "phys_act", "n_comorb")

rcs_data <- mcps_fin %>% select(all_of(c(
  vars, unname(unlist(causes0)), "PERSON_YEARS")))

plots1 <- list(); for(i in seq_along(causes0)){
  var_ <- "AnthropoAgeAccel"
  rcs_data$var <- rcs_data[[var_]]
  plot <- plotRCS::rcsplot(
    data=rcs_data, outcome=causes0[[i]], time="PERSON_YEARS",
    ref.value=0, knots = knot(4), knots.line = F,
    exposure=var_, covariates = vars[-(1)], linesize = .75,
    fontsize=13.5, ybreaks = seq(0,8,2), pvalue.position = c(.02, .8),
    pvalue.label.overall="P overall", pvalue.label.nonlinear="P nonlinear") +
    geom_vline(xintercept=0, linewidth=.75, linetype=2) +
    #scale_color_manual(values=c("#6F9EBB", "#E06A79")) +
    #scale_fill_manual(values=c("gray60", "gray60")) +
    theme_bw() + labs(
      x=paste0(var_, " (years)"),
      title=paste0(names(causes0)[i]," deaths")) +
    theme(axis.title = element_text(face="plain", size=15),
          axis.text = element_text(face="plain", size=12),
          plot.title = element_text(face="bold.italic", size=20, hjust=0.5),
          legend.title = element_blank(),
          panel.grid.minor = element_blank(),
          legend.key.size = unit(1.75, "cm"),
          legend.text = element_text(size=15))
  plots1[[i]] <- plot
}

plots1[[1]]

# y |_1_||_2_||_3_|
# y |_4_||_5_||_6_|
# y |_7_||_8_||_9_|
#     x    x    x

#1: x=element_blank()
#2: x=element_blank(); labs(y=" ")
#3: x=element_blank(); labs(y=" ")
#4: x=element_blank()
#5: x=element_blank(); labs(y=" ")
#6: x=element_blank(); labs(y=" ")
#7: Normal
#8: labs(y=" ")
#9: labs(y=" ")

#1
plots1[[1]] + ylim(0,7) +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank()) -> rcs1_
#2
plots1[[2]] + ylim(0,7) + labs(y = " ") +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank()) -> rcs2_
#3
plots1[[3]] + ylim(0,7) + labs(y = " ") +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank()) -> rcs3_
#4
plots1[[4]] + ylim(0,7) +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank()) -> rcs4_
#5
plots1[[5]] + ylim(0,7) + labs(y = " ") +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank()) -> rcs5_
#6
plots1[[6]] + ylim(0,7) + labs(y = " ") +
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank()) -> rcs6_
#7
plots1[[7]] + ylim(0,7) -> rcs7_
#8
plots1[[8]] + ylim(0,7) + labs(y = " ") -> rcs8_
#9
plots1[[9]] + ylim(0,7) + labs(y = " ") -> rcs9_


ggarrange(rcs1_, rcs2_, rcs3_,
          rcs4_, rcs5_, rcs6_,
          rcs7_, rcs8_, rcs9_, ncol=3, nrow=3) -> rcs_plot_; rcs_plot_


ggsave(rcs_plot_, file="Figures/FigureS7.png",
       width=35, height=37.5, units="cm", dpi=600)




#### HR table by sex/adjustment --------------ST3----- ####

## Get HRs from Cox models ##
#Dataset column names
tab_colnames <- paste0(
  "Hazard Ratio (95% Confidence Interval)", ".AnthropoAgeAccel",
  c(rep(" per 1-SD", 4), "Per 1-year", "AAA > 0"), ".", c(
    "Adjusted by: CA", "+ SES & lifestyle", "+ Comorbidities",
    "+ Anthropometry", rep("+ Comorbidities", 2))) %>%
  (\(x) c(x[1:4], str_replace(x[5:6], "AnthropoAgeAccel", "")))

#HRs for men
men_hrs <- paste0("cox.", "m", c(1,3:5,4,4), "1.", c(rep("A",4),"B","C")) %>%
  as.list() %>% lapply(get) %>% lapply(function(x) hr_get(x)[2]) %>%
  do.call(what=cbind) %>% `rownames<-`(names(causes0)) %>% `colnames<-`(
    tab_colnames) %>% rownames_to_column(var="Cause") %>% mutate("Sex"=1)

#HRs for women
women_hrs <- paste0("cox.", "f", c(1,3:5,4,4), "1.", c(rep("A",4),"B","C")) %>%
  as.list() %>% lapply(get) %>% lapply(function(x) hr_get(x)[2]) %>%
  do.call(what=cbind) %>% `rownames<-`(names(causes0)) %>% `colnames<-`(
    tab_colnames) %>% rownames_to_column(var="Cause") %>% mutate("Sex"=2)

#HRs for all participants (overall)
all_hrs <- paste0("cox.", "a", c(1,3:5,4,4), "1.", c(rep("A",4),"B","C")) %>%
  as.list() %>% lapply(get) %>% lapply(function(x) hr_get(x)[2]) %>%
  do.call(what=cbind) %>% `rownames<-`(names(causes0)) %>% `colnames<-`(
    tab_colnames) %>% rownames_to_column(var="Cause") %>% mutate("Sex"=3)

#VIF for AAA and WHR for all models
sapply(cox.m51.A, vif)[c("AAA_sd", "WHR"),] #Men
sapply(cox.f51.A, vif)[c("AAA_sd", "WHR"),] #Women
sapply(cox.a51.A, vif)[c("AAA_sd", "WHR"),] #All



## Set table parameters ##
sq3 <- seq(3, length(causes0)*3, 3); sq2 <- sq3 - 1; sq1 <- sq3 - 2
set_flextable_defaults(font.size = 9, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
rbind(men_hrs, women_hrs, all_hrs) %>% mutate(
  "Cause"=factor(Cause, levels=names(causes0)),
  "Sex"=factor(Sex, c(3,1,2), c("Overall","Men", "Women"))) %>%
  arrange(Cause, Sex) %>% select(-Sex) %>% 
  flextable() %>%
  align(align="center", part="all") %>% bold(part="header") %>% autofit() %>% 
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  hline(sq3) %>% vline_right() %>% vline_left() %>% vline(j=c(1,5)) %>%
  merge_at(j=1, i=sq1[1]:sq3[1]) %>% merge_at(j=1, i=sq1[2]:sq3[2]) %>%
  merge_at(j=1, i=sq1[3]:sq3[3]) %>% merge_at(j=1, i=sq1[4]:sq3[4]) %>%
  merge_at(j=1, i=sq1[5]:sq3[5]) %>% merge_at(j=1, i=sq1[6]:sq3[6]) %>%
  merge_at(j=1, i=sq1[7]:sq3[7]) %>% merge_at(j=1, i=sq1[8]:sq3[8]) %>%
  merge_at(j=1, i=sq1[9]:sq3[9]) %>% merge_at(j=1, i=sq1[10]:sq3[10]) %>%
  bold(part="body", j=1) %>% italic(part="body", j=1) %>%
  bg(j=2:7, i=sq1+1, bg="#D8E6EF") %>% bg(j=2:7, i=sq2+1, bg="#F8DADF") -> st3

doc <- read_docx() %>% body_add_flextable(value = st3, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS3.docx")



#### --------------------------------------------------------------PREDICTION-## -####
#### Custom functions 2 ------------------------------ ####

# 1) Custom function to get delta BIC from 2 different nested models
get_dBICs <- function(x, y){
  len <- length(x)
  dBICs <- c()
  for(i in 1:len){
    dBIC <- BIC(x[[i]]) - BIC(y[[i]])
    dBICs <- c(dBICs, dBIC) %>% round(2)}
  return(dBICs)}

# 2) Custom function to get LRT's chi-square and p-value from 2 models
get_LRTs <- function(x, y){
  len <- length(x)
  LRTs <- data.frame("Chisq"=rep(NA,len), "p"=rep(NA,len))
  for(i in 1:len){
    LRT <- anova(x[[i]], y[[i]], test="LRT")
    Chisq <- LRT$Chisq[2]
    p <- ifelse(LRT[2,4]>=0.001, format.pval(LRT[2,4], digits=3),
                format(LRT[2,4], scientific=T, digits=2) %>% toupper())
    LRTs[i,1] <- Chisq %>% round(2)
    LRTs[i,2] <- p}
  return(LRTs)}

# 3) Custom function to get Uno's c statistics for 2 different models
get_Unos <- function(x, y){
  len <- length(x)
  Unos <- data.frame("CA"=rep(NA,len), "AAA"=rep(NA,len))
  for(i in 1:len){
    Uno0 <- concordance(x[[i]], timewt = "n/G2")
    mean <- Uno0$concordance
    lower <- mean - qnorm(.975)*sqrt(Uno0$var)
    upper <- mean + qnorm(.975)*sqrt(Uno0$var)
    Uno0_ <- paste0(sprintf("%#.3f", mean), " (",
                    sprintf("%#.3f", lower), "–",
                    sprintf("%#.3f", upper), ")")
    
    Uno1 <- concordance(y[[i]], timewt = "n/G2")
    mean <- Uno1$concordance
    lower <- mean - qnorm(.975)*sqrt(Uno1$var)
    upper <- mean + qnorm(.975)*sqrt(Uno1$var)
    Uno1_ <- paste0(sprintf("%#.3f", mean), " (",
                    sprintf("%#.3f", lower), "–",
                    sprintf("%#.3f", upper), ")")
    
    Unos[i,1] <- Uno0_
    Unos[i,2] <- Uno1_}
  return(Unos)}

# 4) Custom function to estimate NRI with predicted risks + preset parameters
# This saves a lot of time because it uses predicted risks from
# preexisting Cox models instead of re-running the whole model!!!
nri.pr.diff <- function(mdl.std, mdl.new, t0, niter, updown = "diff",
                        cut = 0, point.method = "ipw"){
  time = mdl.std$y[,1]
  event = mdl.std$y[,2]
  p.std = get.risk.coxph(mdl.std, t0)
  p.new = get.risk.coxph(mdl.new, t0)
  
  #This follows nricens template for estimating NRI from predicted risks
  #See the Examples section in the help page: ?nricens
  nri <- nricens(
    time = time, event = event, p.std = p.std, p.new = p.new, t0 = t0,
    niter = niter, updown = updown, cut = cut, point.method = point.method)
  return(nri)
}

# 5) Custom function to sequentially calculate NRI in multiple cox models
# Simple for loop to iterate function #4 (NRI from predicted risks)
# applied to multiple causes of death / outcomes
nri_causes <- function(std, new, t0=10, niter=0, c=causes0){
  
  #std = standard model (CA)
  #new = new model (CA + AAA)
  #t0 = time of censoring, default = 10 years
  #c = string with causes of death to be iterated over
  
  len <- length(c)
  c_ <- names(c)
  
  nri.list <- as.list(rep(NA, length(std) ))
  names(nri.list) <- str_replace(c_, " |/|-", "_")
  
  for(i in seq_along(nri.list)){
    cause <- c_[i]
    nri <- nri.pr.diff(
      mdl.std=std[[i]], mdl.new=new[[i]], t0=t0, niter=niter)
    nri.list[[i]] <- nri$nri
  }
  return(nri.list)
}

# 6) Round NRI with its corresponding 95% CI
# Uses the output from #5 and returns manuscripy-ready NRIs
nri_round <- function(x){
  transmute(x, paste0(sprintf("%#.2f", Estimate), " (",
                      sprintf("%#.2f", Lower), ", ",
                      sprintf("%#.2f", Upper), ")"))}

# 7) Custom function to get Uno's c-statistic stratified by subgroups
concplot <- function(dt=mcps_fin, st, qt=F, md=1){
  #dt = dataset
  #st = stratifying variable
  #qt = whether to stratify by quartiles
  #md = model to apply: 1 (Baseline); 2 (+ CA); 3 (+ AAA)

  # Set baseline predictors
  baseline_ <- paste0("strata(Sex) + COYOACAN + education + IDS")
  
  ##Sub-function to calculate C-statistic in adjusted models
  adjusted_uno <- function(x, m){
    adj_ <-  paste(c(baseline_, "Age", "AAA_1y")[1:m], collapse = " + ")
    formula_ <- as.formula(paste0("Surv(PERSON_YEARS, D000) ~", adj_))
    model_ <- coxph(formula=formula_, data=x)
    c_ <- concordance(model_, timewt = "n/G2")
    c_
  }
  
  #Set the stratifying variable as a standard column "st"
  dt$st <- dt[[st]]
  
  #If qt=T, stratify by quartiles
  #If qt=F, stratify by factor levels
  if(qt) {dt_ <- dt %>% mutate("group"= quantcut(st, q = 4))}
  else {dt_ <- dt %>% mutate("group" = st)}
  
  dt_ %>% group_by(group) %>% summarise(
    #Use the sub-function to obtain C-index + variance
    "roc"=adjusted_uno(pick(everything()), m=md)$concordance,
    "var"=adjusted_uno(pick(everything()), m=md)$var) %>%
    #Calculate 95% CI
    transmute(
      group, roc,
      "roc_l"=roc-qnorm(0.975)*sqrt(var),
      "roc_u"=roc+qnorm(0.975)*sqrt(var)) %>%
    #Specify the model and stratifying levels to construct the plot
    mutate(
      "model"=md, "strata"=st)
}


#### Uno's c-statistic, LRT, NRI--------------T2****** ####

# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# Run the Custom functions 1/2 and Main Cox models sections first !!!!!!!!!!!!!!
# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#Likelihood ratio tests
LRT.a1 <- get_LRTs(cox.a10.A, cox.a11.A)
LRT.a3 <- get_LRTs(cox.a30.A, cox.a31.A)
LRT.a4 <- get_LRTs(cox.a40.A, cox.a41.A)
LRT.a5 <- get_LRTs(cox.a50.A, cox.a51.A)

LRT.m1 <- get_LRTs(cox.m10.A, cox.m11.A)
LRT.m3 <- get_LRTs(cox.m30.A, cox.m31.A)
LRT.m4 <- get_LRTs(cox.m40.A, cox.m41.A)
LRT.m5 <- get_LRTs(cox.m50.A, cox.m51.A)

LRT.f1 <- get_LRTs(cox.f10.A, cox.f11.A)
LRT.f3 <- get_LRTs(cox.f30.A, cox.f31.A)
LRT.f4 <- get_LRTs(cox.f40.A, cox.f41.A)
LRT.f5 <- get_LRTs(cox.f50.A, cox.f51.A)

#Uno's c statistics (CA and CA+AAA)
#IMPORTANT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#Just run ONCE and save as RDS (re-run only after significant data changes)
Uno.a4 <- get_Unos(cox.a40.A, cox.a41.A)
#saveRDS(Uno.a4, file="Env/Uno.a4.rds")
#Uno.a4 <- readRDS("Env/Uno.a4.rds")

#With no adjustments
cox.a10.A[[1]]$concordance["concordance"] %>% round(3) #Harrel's
cox.a11.A[[1]]$concordance["concordance"] %>% round(3) #Harrel's
get_Unos(cox.a10.A, cox.a11.A) #Uno's

coxph(Surv(PERSON_YEARS, D000) ~ Age + strata(Sex),
      data=mcps_fin, x=T, y=T)$concordance["concordance"] %>% round(2)

coxph(Surv(PERSON_YEARS, D000) ~ Age + AnthropoAgeAccel + strata(Sex),
      data=mcps_fin, x=T, y=T)$concordance["concordance"] %>% round(2)



#Net Reclassification Improvement
#------------------ WARNING: It takes a lot of time to run!! ------------------#
#IMPORTANT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#Just run ONCE and save as RDS (re-run only after significant data changes)

#start <- Sys.time(); nri.a4 <- nri_causes(
#  cox.a40.A, cox.a41.A, t0=10, niter=200); end <- Sys.time(); end-start
#end-start
#saveRDS(nri.a4, file="Env/nri.a4.rds")
nri.a4 <- readRDS("Env/nri.a4.rds")

#Table 2: Uno's c, LRT and NRI by cause
nri1.a4 <- do.call(rbind, lapply(
  nri.a4, function(x) subset(x, 1:nrow(x)==1))) %>% nri_round
nri2.a4 <- do.call(rbind, lapply(
  nri.a4, function(x) subset(x, 1:nrow(x)==2))) %>% nri_round
nri3.a4 <- do.call(rbind, lapply(
  nri.a4, function(x) subset(x, 1:nrow(x)==3))) %>% nri_round

## Set table parameters ##
nm <- names(causes0); nc <- length(causes0)
set_flextable_defaults(font.size = 11, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
cbind(nm, Uno.a4, LRT.a4, nri1.a4, nri2.a4, nri3.a4) %>%
  apply(2, str_replace, " \\(", "\\\n\\(") %>% `colnames<-`(c(
    "Cause", paste0("Uno's C-statistic.", c("CA alone", "CA + AAA")),
    "LRT.Log-likelihood\nratio", "LRT.p-value", paste0("Continuous NRI.", c(
      "Overall", "Events", "Non-events")))) %>% as.data.frame() %>%
  flextable() %>%
  align(align="center", part="all") %>% bold(part="header") %>% autofit() %>% 
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  hline(i=seq(1,nc,1)) %>% vline_right %>% vline_left %>% vline(j=c(1,3,5)) %>%
  bold(part="body", j=1) %>% italic(part="body", j=1) -> t2

doc <- read_docx() %>% body_add_flextable(value = t2, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/Table2.docx")




#### Stratified c-statistic ------------------SF8----- ####

# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# Run the Custom functions 1/2, Main Cox models and Uno/LRT/NRI sections first
# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#----------------------------- Stratified c-statistic -------------------------#
cstr_lev <- c("age", "sex", "education", "district",
              "sdi_fin", "fact_comorb", "BMI", "IC2")
cstr_lab <- c("CA quartiles (years)", "Sex",
              "Education level", "District of residence",
              "SDI categories", "Number of comorbidities",
              "BMI quartiles (kg/m^2)", "WHtR quartiles")

# Prepare data
mcps_fin$IC2 <- round(mcps_fin$ICE, 2)
mcps_fin$fact_comorb <- factor(mcps_fin$n_comorb)

data_cs <- rbind(
  concplot(st = "age", qt = T, md = 1),
  concplot(st = "age", qt = T, md = 2),
  concplot(st = "age", qt = T, md = 3),
  
  concplot(st = "sex", qt = F, md = 1),
  concplot(st = "sex", qt = F, md = 2),
  concplot(st = "sex", qt = F, md = 3),
  
  concplot(st = "education", qt = F, md = 1),
  concplot(st = "education", qt = F, md = 2),
  concplot(st = "education", qt = F, md = 3),
  
  concplot(st = "district", qt = F, md = 1),
  concplot(st = "district", qt = F, md = 2),
  concplot(st = "district", qt = F, md = 3),
  
  concplot(st = "sdi_fin", qt = F, md = 1),
  concplot(st = "sdi_fin", qt = F, md = 2),
  concplot(st = "sdi_fin", qt = F, md = 3),
  
  concplot(st = "BMI", qt = T, md = 1),
  concplot(st = "BMI", qt = T, md = 2),
  concplot(st = "BMI", qt = T, md = 3),
  
  concplot(st = "IC2", qt = T, md = 1),
  concplot(st = "IC2", qt = T, md = 2),
  concplot(st = "IC2", qt = T, md = 3),
  
  concplot(st = "fact_comorb", qt = F, md = 1),
  concplot(st = "fact_comorb", qt = F, md = 2),
  concplot(st = "fact_comorb", qt = F, md = 3)) -> data_cs

data_cs %>%
  mutate(
    "formula" = factor(model, levels = c(1:3), labels = c(
      "SES", "SES + CA", "SES + CA + AnthropoAgeAccel")),
    "strata" = factor(strata, levels = cstr_lev, labels = cstr_lab)) %>%
  filter(model!=1) %>% group_by(group, strata) %>%
  mutate("roc_d"=(max(roc)-min(roc))) %>% ungroup() %>%
  mutate("lab" = ifelse(model==2, NA, paste0("+", round(roc_d, 3)))) %>% 
  ggplot(
    aes(x=group, y=roc, group=formula, fill=formula, color=formula)) +
  geom_col(
    color="black", linewidth = 0.5, 
    position=position_dodge2(width = 0.275)) +
  geom_errorbar(
    aes(ymin=roc_l, ymax=roc_u), color="black", linewidth=0.5, width=0.3,
    position=position_dodge(width = 0.9)) +
  geom_text(aes(y=roc_u+0.03, label=lab), color="black", size=5,
            position = position_dodge(width = 0.9))+
  scale_fill_manual(values = c("SES"="white",
                               "SES + CA"="#F99393",
                               "SES + CA + AnthropoAgeAccel"="#D2143A")) +
  scale_color_manual(values= c("SES"="black",
                               "SES + CA"="#F99393",
                               "SES + CA + AnthropoAgeAccel"="#D2143A")) +
  theme_bw() + coord_cartesian(ylim=c(0.5, 0.825)) +
  facet_wrap(~strata, ncol=2, nrow=4, scales="free_x",
             strip.position="top") +
  labs(x=NULL, y="c-statistic (95% CI)", fill=NULL, color=NULL,
       title="Uno's c-statistic by subgroups") +
  theme(plot.title = element_text(size=20, hjust=.5, face="bold"),
        strip.text = element_text(size=17, face="bold"),
        axis.title = element_text(size=17),
        axis.text = element_text(size=15),
        strip.placement = "outside",
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text=element_text(size=15),
        legend.key.spacing.x = unit(0.75, "cm"),
        legend.key.size = unit(0.65,"cm"),
        legend.position = "top") -> sf8; sf8

ggsave(sf8, file="Figures/FigureS8.png", width=33, height=36,
       units="cm", dpi=600)


tapply(mcps_fin$AnthropoAgeAccel, mcps_fin$Age, range) %>%
  sapply(function(x){x[2] - x[1]}) %>%
  (\(x) plot(as.numeric(names(x)), x))

tapply(mcps_fin$AnthropoAgeAccel, mcps_fin$Age, sd) %>% 
  (\(x) plot(as.numeric(names(x)), x))

tapply(mcps_fin$AnthropoAgeAccel, mcps_fin$Age, mean) %>% 
  (\(x) plot(as.numeric(names(x)), x))

tapply(mcps_fin$AnthropoAgeAccel, mcps_fin$Age, IQR) %>% 
  (\(x) plot(as.numeric(names(x)), x))

tapply(mcps_fin$AnthropoAgeAccel, mcps_fin$Age, median) %>% 
  (\(x) plot(as.numeric(names(x)), x))



#### Time-dependent AUC-----------------------SF9----- ####
#----------------------------- Time-dependent AUC -----------------------------#
# Time-dependent AUC - No adjustments
ct1.1 <- coxph(formula=Surv(PERSON_YEARS, D000) ~ age +
                 strata(sex), data=mcps_fin, x=T, y=T)
ct1.2 <- coxph(formula=Surv(PERSON_YEARS, D000) ~ age + BMI + WHtR + WHR +
                 strata(sex), data=mcps_fin, x=T, y=T)
ct1.3 <- coxph(formula=Surv(PERSON_YEARS, D000) ~ age + BMI + WHtR + WHR +
                 AAA_1y + strata(sex), data=mcps_fin, x=T, y=T)

models1 <- list(
  "CA"=ct1.1,
  "CA + BMI + WHtR + WHR"=ct1.2,
  "CA + BMI + WHtR + WHR + AAA"=ct1.3)

# Create predictions
mt <- max(mcps_fin$PERSON_YEARS)
ROC.df.1 <- Score(
  object = models1, formula = Hist(PERSON_YEARS, D000) ~ 1,
  cens.method = "ipcw", times = seq(1, mt, 1), conf.int = T, conservative = T,
  metrics=c("auc","brier"), summary = c("IPA", "ibs"),
  plots = "calibration", data = mcps_fin)

# Table with estimates
tab_times <- c(10, 15, 20); AUCs <- list()
for(i in seq_along(tab_times)){
  ROC.df.1$AUC$score %>% filter(times==tab_times[i], model!="Null model") %>%
    select(model, times, AUC, lower, upper) %>% transmute(
      "lab10" = paste0(sprintf(100*AUC,fmt="%#.1f"), " [",
                       sprintf(100*lower,fmt="%#.1f"), ", ",
                       sprintf(100*upper,fmt="%#.1f"), "]")) %>%
    as.data.frame() -> AUC_new
  AUCs[i] <- AUC_new}

do.call(cbind, AUCs) %>% as.data.frame() %>%
  `rownames<-`(names(models1)) %>%
  `colnames<-`(paste0(tab_times, "y AUC")) -> table1

# Set color codes
col5 <- c("CA"="#f99393",
          "CA + BMI + WHtR + WHR"="#a66262",
          "CA + BMI + WHtR + WHR + AAA"="#533131")
lin5 <- c("CA"=1,
          "CA + BMI + WHtR + WHR"=2,
          "CA + BMI + WHtR + WHR + AAA"=1)

# t-AUC plot - No adjustments
title_ <- "Time-dependent AUC"; ROC.df.1$AUC$score %>%
  mutate(model=factor(model, levels=c("CA",
                                      "CA + BMI + WHtR + WHR",
                                      "CA + BMI + WHtR + WHR + AAA"))) %>%
  ggplot(aes(x=times, y=AUC, linetype=model, color=model, fill=model)) +
  geom_line(size=1) +
  geom_ribbon(aes(ymin=lower, ymax=upper),alpha=0.1, linetype=0) +
  scale_color_manual(values=col5) + scale_fill_manual(values=col5) +
  scale_linetype_manual(values=lin5) + theme_bw() + 
  labs(fill=NULL, col=NULL, linetype=NULL, x="Years of follow-up",
       y="tAUC (95%CI)", title=title_)+
  scale_x_continuous(breaks=seq(2,24,2)) +
  scale_y_continuous(limits = c(.7, .9)) +
  theme(plot.title = element_text(size=20, hjust=.5, face="bold"),
        axis.text = element_text(size=15),
        axis.title = element_text(size=17),
        panel.grid.minor = element_blank(),
        legend.text = element_text(size=15),
        legend.background = element_rect(fill = "transparent"),
        legend.key.size = unit(0.65,"cm"),
        legend.position = c(.325,.15)) +
  annotation_custom(tableGrob(table1, theme=ttheme_default(
    base_size = 11, padding = unit(c(2.5,5),"mm") )),
    xmin=8.5, xmax=16.5, ymin=0.85, ymax=0.9) -> sf9; sf9

ggsave(sf9, file="Figures/FigureS9.png", bg="transparent",
       width=20, height=20, units="cm", dpi=600)



#### Prediction by sex/adjustment ------------ST4----- ####

## Set column and row names ##
adj_ <- c("Adjusted by: CA", "+ SES", "+ SES & lifestyle",
          "+ Comorbidities", "+ Waist-Hip Ratio")
sta_ <- c("Chisq", "p-value")
cau_ <- names(causes0)
n_ <- length(causes0)


## LRT summaries ##
lrt_m <- cbind(
  LRT.m1 %>% `colnames<-`(paste0(adj_[1], ".", sta_)),
  LRT.m3 %>% `colnames<-`(paste0(adj_[3], ".", sta_)),
  LRT.m4 %>% `colnames<-`(paste0(adj_[4], ".", sta_)),
  LRT.m5 %>% `colnames<-`(paste0(adj_[5], ".", sta_))) %>%
  mutate(Sex=1, Cau=1:n_)

lrt_f <- cbind(
  LRT.f1 %>% `colnames<-`(paste0(adj_[1], ".", sta_)),
  LRT.f3 %>% `colnames<-`(paste0(adj_[3], ".", sta_)),
  LRT.f4 %>% `colnames<-`(paste0(adj_[4], ".", sta_)),
  LRT.f5 %>% `colnames<-`(paste0(adj_[5], ".", sta_))) %>%
  mutate(Sex=2, Cau=1:n_)

lrt_a <- cbind(
  LRT.a1 %>% `colnames<-`(paste0(adj_[1], ".", sta_)),
  LRT.a3 %>% `colnames<-`(paste0(adj_[3], ".", sta_)),
  LRT.a4 %>% `colnames<-`(paste0(adj_[4], ".", sta_)),
  LRT.a5 %>% `colnames<-`(paste0(adj_[5], ".", sta_))) %>%
  mutate(Sex=3, Cau=1:n_)


## Set table parameters ##
sq3 <- seq(3, length(causes0)*3, 3); sq2 <- sq3 - 1; sq1 <- sq3 - 2
set_flextable_defaults(font.size = 9, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
rbind(lrt_m, lrt_f, lrt_a) %>%
  mutate(Sex=factor(Sex, c(3,1,2), c("Overall", "Men", "Women")),
         Cau=factor(Cau, 1:10, cau_)) %>% arrange(Cau, Sex) %>%
  select(10, 1:8) %>% flextable() %>%
  align(align="center", part="all") %>% bold(part="header") %>% autofit() %>% 
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  hline(sq3) %>% vline(j=c(1,3,5,7)) %>%
  merge_at(j=1, i=sq1[1]:sq3[1]) %>% merge_at(j=1, i=sq1[2]:sq3[2]) %>%
  merge_at(j=1, i=sq1[3]:sq3[3]) %>% merge_at(j=1, i=sq1[4]:sq3[4]) %>%
  merge_at(j=1, i=sq1[5]:sq3[5]) %>% merge_at(j=1, i=sq1[6]:sq3[6]) %>%
  merge_at(j=1, i=sq1[7]:sq3[7]) %>% merge_at(j=1, i=sq1[8]:sq3[8]) %>%
  merge_at(j=1, i=sq1[9]:sq3[9]) %>% merge_at(j=1, i=sq1[10]:sq3[10]) %>%
  bold(part="body", j=1) %>% italic(part="body", j=1) %>%
  bg(j=2:9, i=sq1+1, bg="#D8E6EF") %>% bg(j=2:9, i=sq2+1, bg="#F8DADF") -> st4

doc <- read_docx() %>% body_add_flextable(value = st4, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS4.docx")




#### --------------------------------------------------------------HEALTH OUT-## -####
#### Prepare data------------------------------------- ####

#----------------------------- DISEASE DEFINITIONS ----------------------------#
#Chronic respiratory disease definition
mcps_r$BASE_ANYRESP <- mcps_r %>% select(all_of(
  c("BASE_EMPHYSEMA","BASE_ASTHMA"))) %>%
  apply(1, sum, na.rm=T) %>% (\(x) ifelse(x>0, 1, 0))
mcps_r$R_ANYRESP <- mcps_r %>% select(all_of(
  c("R_HXEMPH", "R_HXCHBC", "R_HXBPOC", "R_HXASTH"))) %>%
  apply(1, sum, na.rm=T) %>% (\(x) ifelse(x>0, 1, 0)) 

#Cardiovascular event definition
mcps_r$BASE_ANYCV <- mcps_r %>% select(all_of(
  c("BASE_HEARTATTACK", "BASE_STROKE"))) %>%
  apply(1, sum, na.rm=T) %>% (\(x) ifelse(x>0, 1, 0))
mcps_r$R_ANYCV <- mcps_r %>% select(all_of(
  c("R_HXMI", "R_HXSTR"))) %>%
  apply(1, sum, na.rm=T) %>% (\(x) ifelse(x>0, 1, 0)) 

#Cancer definition
mcps_r$BASE_ANYCANCER <- mcps_r %>% select(all_of(
  c("BASE_LUNGCANCER", "BASE_OTHCANCER", "BASE_PROSTATECANCER",
    "BASE_CERVCANCER", "BASE_BREASTCANCER", "BASE_STOMCANCER",
    "BASE_ORALCANCER"))) %>% apply(1, sum, na.rm=T) %>%
  (\(x) ifelse(x>0, 1, 0))
mcps_r$R_ANYCANCER <- mcps_r %>% select(all_of(
  c("R_HXLUNGC", "R_HXOTHC", "R_HXPTC", "R_HXCERVC", "R_HXBREASTC",
    "R_HXGIC", "R_HXURC"))) %>% apply(1, sum, na.rm=T) %>%
  (\(x) ifelse(x>0, 1, 0))


#----------------------------- MODEL VARIABLES --------------------------------#
N_diseases <- c(
  "Hypertension", "Diabetes", "Cardiovascular\nDisease",
  "Chronic Kidney\nDisease", "Cirrhosis", 
  "Chronic Respiratory\nDisease", "Cancer")

B_diseases1 <- c(
  "BASE_HYPERTENSION", "BASE_DIABETES", "BASE_ANYCV",
  "BASE_CKD", "BASE_CIRR", "BASE_ANYRESP", "BASE_ANYCANCER")

R_diseases1  <- c(
  "R_HXHYPT", "R_HXDIAB", "R_ANYCV",
  "R_HXCKD", "R_HXCIRR", "R_ANYRESP", "R_ANYCANCER")

B_names <- paste0("B_", c("HYP", "T2D", "CVD", "CKD", "CIR", "RES", "CAN"))
R_names <- paste0("R_", c("HYP", "T2D", "CVD", "CKD", "CIR", "RES", "CAN"))

covars <- c(
  "AAA_sd", "age_sd", "sex", "district", "education",
  "IDS", "drinking", "smoking", "phys_act")

mcps_r$age_sd <- scale(mcps_r$age)
mcps_r %>% select(all_of( c(covars, B_diseases1, R_diseases1) ) ) %>%
  mutate(across(starts_with("R_"),  (\(x) ifelse(is.na(x),0,x)))) %>%
  `colnames<-`(c(covars, B_names, R_names)) -> mcps_ons

mcps_ons %>% apply(2, is.na) %>% apply(2, sum)


#MMSE data management
base_mmse0 <- mcps_r %>% filter(
  R_MMSE_DURATION>1, R_MMSE_DURATION<30, R_Age>=50, R_Age<100, R_MMSE!=0) %>%
  select(all_of(c("R_MMSE", covars, "R_education"))) %>%
  mutate("outcome"= as.numeric(R_MMSE<=24))
base_mmse <- base_mmse0 %>% select(-R_MMSE, -education)

base_mmse0$R_MMSE %>% summary
tapply(base_mmse0$R_MMSE, base_mmse0$sex, summary)



#### New-onset of disease at resurvey --------ST5----- ####
#Loop to model a logistic regression for each outcome
incident_models <- list(); for(i in seq_along(B_names)){
  #Set variables
  data <- mcps_ons #Data
  filter <- B_names[i] #Baseline disease status to filter out
  outcome <- R_names[i] #Resurvey disease status (outcome)
  
  #Restructure data
  data$filter <- mcps_ons[[filter]]
  data$outcome <- mcps_ons[[outcome]]
  data_ <- data %>% filter(filter==0) %>%
    select(all_of(c(covars, "outcome")))
  
  #Logistic model
  model <- glm(formula=outcome ~ ., family=binomial(), data=data_)
  
  #Assign as an element of the list (and name it)
  incident_models[[i]] <- model
  names(incident_models)[i] <- N_diseases[i]
}


#Logistic regression table
incident_tab <- incident_models %>% lapply(
  function(x){
    #N free of disease at baseline
    disease_free <- x$model %>% nrow
    #N who develop the outcome at resurvey (new-onset)
    new_onset <- (x$model$outcome %>% table)[2]
    
    #Beta, SE and p-value
    b <- summary(x)$coef[2:3,1]
    se <- summary(x)$coef[2:3,2]
    p <- summary(x)$coef[2:3,4]
    
    #OR with 95% CI
    or_ci <- data.frame(b, se, p) %>%
      transmute(
        n_df = disease_free, n_e = new_onset,
        or = exp(b), low = exp(b-qnorm(.975)*se),
        upp = exp(b+qnorm(.975)*se), p)
    
    #Final output
    output <- or_ci %>% `names<-`(c(
      "n_df", "n_e", "or", "low", "upp", "p"))
    
    return(output)}) %>% do.call(what=rbind) %>%
  rownames_to_column("d_m") %>%
  separate(col = "d_m", into=c("d", "m"), sep = "\\.") %>%
  select(d, n_df, n_e, m, or, low, upp, p) %>%
  mutate(m=factor(m, labels=c("AnthropoAgeAccel", "Age"))) %>%
  filter(m=="AnthropoAgeAccel") %>% select(-m)



## Set table parameters ##
sq <- split(seq(1, 14), ceiling(seq_along(seq(1, 14))/2))
set_flextable_defaults(font.size = 10.5, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
incident_tab %>% 
  mutate(
    p=ifelse(p>0.001, format.pval(p, digits=3),
             format(p, scientific=T, digits=2) %>% toupper),
    or=round(or,2), low=round(low,2), upp=round(upp,2)) %>%
  `colnames<-`(c(
    "Disease", "N free\nat baseline", "N cases\nat resurvey", paste0(
      "AnthropoAgeAccel 1-SD increase.",
      c("OR", "Lower-95%CI", "Upper-95%CI", "p-value"))
        )) %>%
  flextable %>%
  align(part = "all", align="center") %>% autofit() %>% 
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>% 
  bold(part="header") %>% bold(part="body", j=1) -> st5; st5

## Export ##
doc <- read_docx() %>% body_add_flextable(value = st5, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS5.docx")

## Text 1 ##
incident_tab %>%
  transmute(
    d=str_replace(d, "\n", " ") %>% tolower,
    n1=format(n_df, big.mark=","),
    n2=format(n_e, big.mark=","),
    or=round(or,2),
    p2=format.pval(p, digits=4, eps=0.0001),
    plab=ifelse(p<0.0001, "p", "p=")) %>%
  transmute(
    lab=paste0(
    d, " (", n2, "/", n1, ", OR=", or, ", ", plab, p2, ")")) %>%
  (\(x) paste0(x$lab, collapse=", "))


#### Prevalent disease at resurvey -----------ST6----- ####

#----------------------------- PREVALENT DISEASE ------------------------------#
#Loop to model a logistic regression for each outcome
prevalent_models <- list(); for(i in seq_along(R_names)){
  #Set variables
  data <- mcps_ons #Data
  outcome <- R_names[i] #Resurvey disease status (outcome)
  
  #Restructure data
  data$outcome <- mcps_ons[[outcome]]
  data_ <- data %>% select(all_of(c(covars, "outcome")))
  
  #Logistic model
  model <- glm(formula=outcome ~ ., family=binomial(), data=data_)
  
  #Assign as an element of the list (and name it)
  prevalent_models[[i]] <- model
  names(prevalent_models)[i] <- N_diseases[i]
}


#----------------------------- MMSE MODELS ------------------------------------#
#Main model: adjusted for R_education, including "no education" group
mmse1 <- base_mmse %>%
  glm(formula=outcome ~ ., family=binomial())

#Sex-stratified models (adjusted for R_education, including "no education")
mmse2 <- base_mmse %>% filter(sex=="Women") %>% select(-sex) %>%
  glm(formula=outcome ~ ., family=binomial())
mmse3 <- base_mmse %>% filter(sex=="Men") %>% select(-sex) %>%
  glm(formula=outcome ~ ., family=binomial())

#Sensitivity: excluding participants with no formal education
mmse4 <- base_mmse %>% filter(R_education!="No formal education") %>%
  glm(formula=outcome ~ ., family=binomial())
base_mmse %>% filter(R_education!="No formal education") %>%
  apply(2, is.na) %>% colSums()
#Add MMSE models to model list
prevalent_models[[length(R_names)+1]] <- mmse1
prevalent_models[[length(R_names)+2]] <- mmse2
prevalent_models[[length(R_names)+3]] <- mmse3
prevalent_models[[length(R_names)+4]] <- mmse4


#----------------------------- FALL MODELS ------------------------------------#
#FALLS
mcps_r %>% select(all_of(c(covars, "R_HXFALL_1YR"))) %>%
  glm(formula=R_HXFALL_1YR ~ ., family=binomial()) %>% summary


#----------------------------- CREATE TABLE -----------------------------------#
#Set model names
names(prevalent_models) <- c(
  names(prevalent_models)[seq_along(R_names)],
  paste0("MMSE ≤24 ", c("overall", "women", "men", "sensitivity")))

#Logistic regression table
prevalent_tab <- prevalent_models %>% sapply(
  function(x){
    #N free of disease at baseline
    disease_free <- x$model %>% nrow
    #N who develop the outcome at resurvey (new-onset)
    new_onset <- (x$model$outcome %>% table)[2]
    
    #Beta, SE and p-value
    b <- summary(x)$coef[2,1]
    se <- summary(x)$coef[2,2]
    p <- summary(x)$coef[2,4]
    
    #OR with 95% CI
    or_ci <- c(exp(b), exp(b-qnorm(.975)*se), exp(b+qnorm(.975)*se))
    
    #Final output
    output <- c(disease_free, new_onset, or_ci, p) %>%
      `names<-`(c("n_df", "n_e", "or", "low", "upp", "p"))
    return(output)}) %>%
  t %>% as.data.frame %>% rownames_to_column("d")


## Set table parameters ##
set_flextable_defaults(font.size = 10.5, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
prevalent_tab %>% mutate(
    "p"=ifelse(p>0.001, format.pval(p, digits=3),
             format(p, scientific=T, digits=2) %>% toupper),
    "or"=round(or,2), "low"=round(low,2), "upp"=round(upp,2)) %>%
  `colnames<-`(c("Disease", "N", "N cases\nat resurvey", paste0(
    "AnthropoAgeAccel 1-SD increase.", c(
      "OR", "Lower-95%CI", "Upper-95%CI", "p-value")))) %>%
  flextable %>%
  align(part = "all", align="center") %>% autofit() %>% 
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  bold(part="header") %>% bold(part="body", j=1) -> st6; st6

## Export ##
doc <- read_docx() %>% body_add_flextable(value = st6, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS6.docx")


## Text 1 ##
prevalent_tab[8:10,] %>%
  transmute(
    d2=str_replace(d, "MMSE ≤24 ", "") %>% tolower,
    d=ifelse(d2=="overall", "the overall population", d2),
    or=round(or,2), low=round(low,2), upp=round(upp,2),
    p2=format.pval(p, digits=4, eps=0.0001),
    plab=ifelse(p<0.0001, "p", "p=")) %>%
  transmute(
    lab=paste0(
      or, " (", low, "-", upp, ", ", plab, p2, ") for ", d)) %>%
  (\(x) paste0(x$lab, collapse=", "))



#### MMSE by aging metric---------------------SF10---- ####

#MMSE data management
base_mmse2 <- mcps_r %>% filter(
  R_MMSE_DURATION>1, R_MMSE_DURATION<30, R_Age>=50, R_Age<100, R_MMSE!=0) %>%
  select(all_of(c(
    "R_MMSE", "Sex", "R_education", "COYOACAN",
    "R_AnthropoAgeAccel", "R_Age", "R_AnthropoAge", "R_accel",
    "AnthropoAgeAccel", "Age", "AnthropoAge", "accel",
    "R_BMI", "R_ICE", "R_ICC", "R_FAT_MASS"))) %>%
  mutate("outcome"= as.numeric(R_MMSE<=24)) %>%
  filter(R_education!="No formal education") %>% na.omit
nrow(base_mmse2); base_mmse2$Sex %>% table


standard.pm <- function(x, g="Sex", what){
  
  base_mmse2$g <- base_mmse2[[g]] #Grouping variable
  base_mmse2$x <- base_mmse2[[x]] #Variable to split into quintiles
  base_mmse2$q <- quantcut(base_mmse2[[x]], q=5) #Quintiles
  
  if(what=="p"){
    base <- base_mmse2 %>% summarise(
      "n"=n(), "x"=mean(x), "p"=mean(outcome),
      "var"=p*(1-p)/n, .by=c(g, q, Sex, COYOACAN)) %>%
      summarise(
        "n"=sum(n), "x"=mean(x), "p"=mean(p), "var"=(1/n()^2)*sum(var),
        .by=c(g, q)) %>% arrange(g, q) %>%
        mutate(
          "low" = p - qnorm(0.975)*sqrt(var),
          "upp" = p + qnorm(0.975)*sqrt(var)) %>%
          `colnames<-`(c("g","q","n","x","est","var","low","upp"))}
  
  else if(what=="mean"){
    base <- base_mmse2 %>% 
      summarise(
        "n"=n(), "x"=mean(x), "mean"=mean(R_MMSE), "var"=var(R_MMSE),
        "var_mean"=var/n, .by=c(g, q, Sex, COYOACAN)) %>%
      summarise(
        "n"=sum(n), "x"=mean(x), "mean_ds"=mean(mean),
        "var_ds" = (1/n()^2) * sum(var_mean),
        .by=c(g, q)) %>% arrange(g, q) %>%
      mutate(
        "low" = mean_ds - qnorm(0.975)*sqrt(var_ds),
        "upp" = mean_ds + qnorm(0.975)*sqrt(var_ds)) %>%
      `colnames<-`(c("g","q","n","x","est","var","low","upp"))}

  return(base)}


rbind(
  standard.pm(x="R_Age", what="mean") %>% mutate(m=1, o=1),
  standard.pm(x="R_AnthropoAge", what="mean")  %>% mutate(m=2, o=1),
  standard.pm(x="R_AnthropoAgeAccel", what="mean")  %>% mutate(m=3, o=1)) %>%
  mutate(
    m=factor(m, 1:3, paste0(c(
      "Age", "AnthropoAge", "AnthropoAgeAccel"), " at resurvey")),
    o=factor(o, 1:2, c("Mini-mental State Examination score",
                       "Cognitive impairment (%, MMSE ≤ 24)"))) %>% 
  ggplot(aes(x=x, y=est, color=g)) +
  geom_line(aes(group=g)) +
  geom_pointrange(aes(ymin=low, ymax=upp, shape=g), fill="white") + 
  facet_grid2(o ~ m, scales = "free", axes="all", independent="x") +
  labs(x=NULL, y="Mean (95% CI)") + theme_bw() +
  scale_color_manual(values = c("#6F9EBB", "#c5283d")) +
  scale_shape_manual(values = c(23,19)) +
  theme(
    plot.title = element_text(size=20, hjust=.5, face="bold"),
    strip.text = element_text(size=17, hjust=.5, face="bold"),
    strip.background = element_rect(fill="transparent",
                                    color="transparent"),
    strip.placement = "outside",
    axis.text = element_text(size=15),
    axis.title = element_text(size=17),
    panel.grid.minor = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size=17),
    legend.key.size = unit(0.8,"cm"),
    legend.position = "bottom") -> fs10a; fs10a

rbind(
  standard.pm(x="R_Age", what="p") %>% mutate(m=1, o=2),
  standard.pm(x="R_AnthropoAge", what="p")  %>% mutate(m=2, o=2),
  standard.pm(x="R_AnthropoAgeAccel", what="p")  %>% mutate(m=3, o=2)) %>%
  mutate(
    m=factor(m, 1:3, paste0(c(
      "Age", "AnthropoAge", "AnthropoAgeAccel"), " at resurvey")),
    o=factor(o, 1:2, c("Mini-mental State Examination score",
                       "Cognitive impairment (%, MMSE ≤ 24)"))) %>% 
  ggplot(aes(x=x, y=est, color=g)) +
  geom_line(aes(group=g)) +
  geom_pointrange(aes(ymin=low, ymax=upp, shape=g), fill="white") + 
  facet_grid2(o ~ m, scales = "free", axes="all", independent="x") +
  labs(x=NULL, y="Proportion (95% CI)") + theme_bw() +
  scale_color_manual(values = c("#6F9EBB", "#c5283d")) +
  scale_shape_manual(values = c(23,19)) +
  theme(
    plot.title = element_text(size=20, hjust=.5, face="bold"),
    strip.text = element_text(size=17, hjust=.5, face="bold"),
    strip.background = element_rect(fill="transparent",
                                    color="transparent"),
    strip.placement = "outside",
    axis.text = element_text(size=15),
    axis.title = element_text(size=17),
    panel.grid.minor = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size=17),
    legend.key.size = unit(0.8,"cm"),
    legend.position = "bottom")  -> fs10b; fs10b

fs10 <- ggarrange(fs10a, fs10b, labels=LETTERS[1:2], ncol=1,
          font.label = list(size=18), common.legend = T, legend="bottom")

ggsave(fs10, file="Figures/FigureS10.png", width=31, height=31,
       units="cm", dpi=600)



#### MMSE by adiposity metric-----------------SF11---- ####
base_mmse2 <- base_mmse2 %>%
  group_by(Sex) %>%
  mutate(
    R_accel2 = factor(R_AnthropoAgeAccel>0, 0:1, c("≤ 0", "> 0")),
    R_FAT_cat = factor(R_FAT_MASS>=median(R_FAT_MASS), 0:1, c(
      "Men < 18.8\nWomen < 24.1", "Men ≥ 18.8\nWomen ≥ 24.1")),
    R_BMI_cat = factor(R_BMI>=30, 0:1, c("<30", "≥30")),
    R_ICE_cat = factor(R_ICE>=median(R_ICE), 0:1, c(
      "Men < 0.60\nWomen < 0.65", "Men ≥ 0.60\nWomen ≥ 0.65"))) %>%
  ungroup()

standard.pm(x="R_Age", g="R_accel2", what="mean") %>%
  ggplot(aes(x=x, y=est, color=g)) +
  geom_line(aes(group=g)) +
  geom_pointrange(aes(ymin=low, ymax=upp, shape=g), fill="white") +
  theme_bw() +
  labs(x="Chronological age (years)", y="Mean (95% CI)",
       color="AnthropoAgeAccel\n(years)",
       shape="AnthropoAgeAccel\n(years)") +
  scale_color_manual(values = c("#7EDC8A", "#A50021")) +
  scale_shape_manual(values = c(23,19)) + ylim(22, 28) +
  theme(
    plot.title = element_text(size=20, hjust=.5, face="bold"),
    strip.text = element_text(size=17, hjust=.5, face="bold"),
    strip.background = element_rect(fill="transparent",
                                    color="transparent"),
    strip.placement = "outside",
    axis.text = element_text(size=15),
    axis.title = element_text(size=17),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size=17, hjust=0.5, face="bold"),
    legend.text = element_text(size=17),
    legend.key.size = unit(0.8,"cm"),
    legend.position = "bottom") -> fs11a

standard.pm(x="R_Age", g="R_BMI_cat", what="mean") %>%
  ggplot(aes(x=x, y=est, color=g)) +
  geom_line(aes(group=g)) +
  geom_pointrange(aes(ymin=low, ymax=upp, shape=g), fill="white") +
  theme_bw() +
  labs(x="Chronological age (years)", y="Mean (95% CI)",
       color="BMI", shape="BMI") + 
  scale_color_manual(values = c("#7EDC8A", "#A50021")) +
  scale_shape_manual(values = c(23,19)) + ylim(22, 28) +
  theme(
    plot.title = element_text(size=20, hjust=.5, face="bold"),
    strip.text = element_text(size=17, hjust=.5, face="bold"),
    strip.background = element_rect(fill="transparent",
                                    color="transparent"),
    strip.placement = "outside",
    axis.text = element_text(size=15),
    axis.title = element_text(size=17),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size=17, hjust=0.5, face="bold"),
    legend.text = element_text(size=17),
    legend.key.size = unit(0.8,"cm"),
    legend.position = "bottom") -> fs11b

standard.pm(x="R_Age", g="R_ICE_cat", what="mean") %>%
  ggplot(aes(x=x, y=est, color=g)) +
  geom_line(aes(group=g)) +
  geom_pointrange(aes(ymin=low, ymax=upp, shape=g), fill="white") +
  theme_bw() +
  labs(x="Chronological age (years)", y="Mean (95% CI)",
       color="WHtR", shape="WHtR") + 
  scale_color_manual(values = c("#7EDC8A", "#A50021")) +
  scale_shape_manual(values = c(23,19)) + ylim(22, 28) +
  theme(
    plot.title = element_text(size=20, hjust=.5, face="bold"),
    strip.text = element_text(size=17, hjust=.5, face="bold"),
    strip.background = element_rect(fill="transparent",
                                    color="transparent"),
    strip.placement = "outside",
    axis.text = element_text(size=15),
    axis.title = element_text(size=17),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size=17, hjust=0.5, face="bold"),
    legend.text = element_text(size=17),
    legend.key.size = unit(0.8,"cm"),
    legend.position = "bottom") -> fs11c

standard.pm(x="R_Age", g="R_FAT_cat", what="mean") %>%
  ggplot(aes(x=x, y=est, color=g)) +
  geom_line(aes(group=g)) +
  geom_pointrange(aes(ymin=low, ymax=upp, shape=g), fill="white") +
  theme_bw() +
  labs(x="Chronological age (years)", y="Mean (95% CI)",
       color="Fat mass\n(kg)", shape="Fat mass\n(kg)") + 
  scale_color_manual(values = c("#7EDC8A", "#A50021")) +
  scale_shape_manual(values = c(23,19)) + ylim(22, 28) +
  theme(
    plot.title = element_text(size=20, hjust=.5, face="bold"),
    strip.text = element_text(size=17, hjust=.5, face="bold"),
    strip.background = element_rect(fill="transparent",
                                    color="transparent"),
    strip.placement = "outside",
    axis.text = element_text(size=15),
    axis.title = element_text(size=17),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size=17, hjust=0.5, face="bold"),
    legend.text = element_text(size=17),
    legend.key.size = unit(0.8,"cm"),
    legend.position = "bottom") -> fs11d

ggarrange(fs11b, fs11d, fs11c, fs11a, ncol=2, nrow=2, align = "h",
          labels=LETTERS[1:4], font.label = list(size=17)) %>% 
  annotate_figure(top = text_grob(
    "Mini-Mental State Examination (MMSE) score",
    face = "bold", size = 20)) -> fs11

ggsave(fs11, file="Figures/FigureS11.png", width=31, height=31,
       units="cm", dpi=600)




roc_m1 <- base_mmse2 %>%
  glm(formula=outcome ~ R_Age + R_AnthropoAgeAccel, family=binomial())
roc_m2 <- base_mmse2 %>%
  glm(formula=outcome ~ R_Age + R_BMI, family=binomial())
roc_m3 <- base_mmse2 %>%
  glm(formula=outcome ~ R_Age + R_ICE, family=binomial())
roc_m4 <- base_mmse2 %>%
  glm(formula=outcome ~ R_Age + R_FAT_MASS, family=binomial())



list(roc_m1, roc_m2, roc_m3, roc_m4) %>%
  sapply(function(x){
    fitted <- x$fitted.values
    auc <- pROC::ci.auc(base_mmse2$outcome ~ fitted)
    c(auc[2], auc[1], auc[3])
    }) %>% t %>% round(3)

pROC::ci.auc(base_mmse2$outcome ~ roc_m4$fitted.values)

pROC::auc(base_mmse2$outcome ~ roc_m2$fitted.values) %>% round(3)
pROC::auc(base_mmse2$outcome ~ roc_m3$fitted.values) %>% round(3)
pROC::auc(base_mmse2$outcome ~ roc_m4$fitted.values) %>% round(3)



#### --------------------------------------------------------------AA DRIVERS-## -####
#### Prepare data------------------------------------- ####
vars_b <- c(
  "AnthropoAgeAccel", "accel", "time", "age", "sex",
  "district", "education", "sdi_fin",
  "smoking", "smoking_full", "drinking", "drinking_full",
  "sleep","sleep2", "phys_act",
  "pred_dm", "hta_group", "disease_count", "WHR", "HIPC")
vars_r <- c(
  "R_AnthropoAgeAccel", "R_accel", "R_time", "R_age", "R_sex",
  "R_district", "R_education", "R_sdi_fin",
  "R_smoking", "R_smoking_full", "R_drinking", "R_drinking_full",
  "R_sleep","R_sleep2", "R_phys_act",
  "R_pred_dm", "R_hta_group", "R_disease_count", "R_WHR", "R_HIPC")

long_data <- mcps_r %>%
  filter(sex==R_sex) %>%
  mutate("time"=0, "R_time"=YEARS_BASELINE_RESURVEY) %>%
  select(all_of(c("PATID", vars_b, vars_r))) %>%
  `colnames<-`(c("ID", paste0("B_", vars_b), vars_r)) %>% 
  pivot_longer(
    cols = -ID, names_to = c("interview", ".value"),
    names_pattern = "([BR])\\_(.+)") %>% 
  na.omit

nrow(filter(long_data, !duplicated(ID))) #N
nrow(long_data)
long_data$interview %>% table(long_data$accel)
summary(long_data$time[long_data$time>0]) #Years from baseline

## Labels for mixed regression models ##
attr(long_data$AnthropoAgeAccel, "label") <- "AnthropoAgeAccel (years)"
attr(long_data$accel, "label") <- "Accelerated aging (AnthropoAgeAccel >0)"
attr(long_data$time, "label") <- "Years from baseline"
attr(long_data$age, "label") <- "Age (years)"
attr(long_data$sex, "label") <- "Sex"
attr(long_data$district, "label") <- "District of residence"
attr(long_data$education, "label") <- "Education level"
attr(long_data$sdi_fin, "label") <- "SDI category"
attr(long_data$smoking_full, "label") <- "Smoking"
attr(long_data$drinking_full, "label") <- "Alcohol consumption"
attr(long_data$smoking, "label") <- "Smoking"
attr(long_data$drinking, "label") <- "Alcohol consumption"
attr(long_data$sleep, "label") <- "Hours slept per night"
attr(long_data$sleep2, "label") <- "Hours slept per night"
attr(long_data$phys_act, "label") <- "Physical activity"
attr(long_data$pred_dm, "label") <- "Diabetes category"
attr(long_data$hta_group, "label") <- "Hypertension category"
attr(long_data$disease_count, "label") <- "Other diseases"
attr(long_data$WHR, "label") <- "Waist-Hip Ratio"
attr(long_data$HIPC, "label") <- "Hip circumference (cm)"

## Labels for cross-sectional regressions ##
attr(mcps_fin$AnthropoAgeAccel, "label") <- "AnthropoAgeAccel (years)"
attr(mcps_fin$accel, "label") <- "Accelerated aging (AnthropoAgeAccel >0)"
attr(mcps_fin$age, "label") <- "Age (years)"
attr(mcps_fin$sex, "label") <- "Sex"
attr(mcps_fin$district, "label") <- "District of residence"
attr(mcps_fin$education, "label") <- "Education level"
attr(mcps_fin$sdi_fin, "label") <- "SDI category"
attr(mcps_fin$smoking, "label") <- "Smoking"
attr(mcps_fin$drinking, "label") <- "Alcohol consumption"
attr(mcps_fin$sleep, "label") <- "Hours slept per night"
attr(mcps_fin$sleep2, "label") <- "Hours slept per night"
attr(mcps_fin$phys_act, "label") <- "Physical activity"
attr(mcps_fin$pred_dm, "label") <- "Diabetes category"
attr(mcps_fin$hta_group, "label") <- "Hypertension category"
attr(mcps_fin$disease_count, "label") <- "Other diseases"
attr(mcps_fin$WHR, "label") <- "Waist-Hip Ratio"
attr(mcps_fin$HIPC, "label") <- "Hip circumference (cm)"

## Labels for longitudinal plots ##
attr(mcps_r$AnthropoAgeAccel, "label") <- "AnthropoAgeAccel (years)"
attr(mcps_r$accel, "label") <- "Accelerated aging (AnthropoAgeAccel >0)"
attr(mcps_r$age, "label") <- "Age (years)"
attr(mcps_r$sex, "label") <- "Sex"
attr(mcps_r$district, "label") <- "District of residence"
attr(mcps_r$education, "label") <- "Education level"
attr(mcps_r$sdi_fin, "label") <- "SDI category"
attr(mcps_r$smoking, "label") <- "Smoking"
attr(mcps_r$drinking, "label") <- "Alcohol consumption"
attr(mcps_r$sleep, "label") <- "Baseline sleep"
attr(mcps_r$sleep2, "label") <- "Baseline sleep"
attr(mcps_r$phys_act, "label") <- "Baseline physical activity"
attr(mcps_r$pred_dm, "label") <- "Baseline diabetes category"
attr(mcps_r$hta_group, "label") <- "Baseline hypertension category"
attr(mcps_r$disease_count, "label") <- "Other diseases"
attr(mcps_r$WHR, "label") <- "Waist-Hip Ratio"
attr(mcps_r$HIPC, "label") <- "Hip circumference (cm)"


#### Model: mixed linear [BA ~ X + (1|ID)]----T3****** ####
#Select sleep vs sleep2
sleep_fin <- "sleep2"

## Model variables ##
vars_model <- c(
  "AnthropoAgeAccel", "accel", "time", "age", "sex", "district",
  "education", "sdi_fin", "smoking", "drinking", sleep_fin,
  "phys_act", "pred_dm", "hta_group", "disease_count")

vars_sen <- c( #Sensitivity analysis including smoking and alcohol freq.
  "AnthropoAgeAccel", "accel", "time", "age", "sex", "district",
  "education", "sdi_fin", "smoking_full", "drinking_full", sleep_fin,
  "phys_act", "pred_dm", "hta_group", "disease_count")

## Mixed-effects linear model ##
lmer(as.formula(paste0("AnthropoAgeAccel ~ ", paste0(
  vars_model[-c(1:2)], collapse=" + "), " + (1|ID)")),
  data = long_data) -> mr1
summary(mr1)
c(mr1@Gp[2], mr1@frame %>% nrow) %>% format(big.mark=",")

#Sensitivity analysis with smoking and alcohol frequencies
lmer(as.formula(paste0("AnthropoAgeAccel ~ ", paste0(
  vars_sen[-c(1:2)], collapse=" + "), " + (1|ID)")),
  data = long_data) %>% summary

## Linear model summary table ##
#Get relevant info using gtsummary
mr1_tab <- tbl_regression(mr1)$table_body

#Manage table format
mr1_tab2 <- mr1_tab %>%
  transmute(
    var_label, var_type, term, label, estimate, std.error, "p"=p.value) %>%
  mutate(
    "label" = ifelse(var_type=="continuous", "-", label),
    "mean" = estimate %>% sprintf(fmt="%#.2f"),
    "low" = (estimate - qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "upp" = (estimate + qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "p.adj" = p.adjust(p, method="BH")) %>%
  filter(!is.na(term)) %>%
  transmute(
    var_label, label, term, mean = ifelse(mean!="NA", mean, "Ref."),
    ci = paste0(low, ", ", upp) %>% (\(x) ifelse(x=="NA, NA", "-", x)),
    p = ifelse(p<0.001, format(p, digits=2, scientific=T),
                   format.pval(p, digits=3)) %>% toupper,
    p.adj = ifelse(p.adj<0.001, format(p.adj, digits=2, scientific=T),
               format.pval(p.adj, digits=3)) %>% toupper) %>%
  `colnames<-`(c("Predictor", "Category", "term", paste0(
    "AnthropoAgeAccel.", c("Beta","95% CI","p-value","FDR"))))


#Select whether to use FDR or pvalues
p_switch <- c("p-value"=0, "FDR"=1)[1] #[1] for pvalues; [2] for FDR
ps <- p_switch

#Set significance and beta/OR thresholds
sign1 <- which(as.numeric(mr1_tab2[[6+ps]])<0.05)
pos1 <- which(as.numeric(mr1_tab2[[4]])>0 & as.numeric(mr1_tab2[[6+ps]])<0.05)
neg1 <- which(as.numeric(mr1_tab2[[4]])<0 & as.numeric(mr1_tab2[[6+ps]])<0.05)

#Rows for inserting lines and merging
t3_lines <- (which(!duplicated(mr1_tab2$Predictor))-1)[-1]
t3_merge <- paste0(
  which(!duplicated(mr1_tab2$Predictor)), ":",
  c(t3_lines, nrow(mr1_tab2))) %>% lapply(\(x) eval(parse(text=x)))


## Set table parameters ##
set_flextable_defaults(font.size = 11, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
mr1_tab2[-7+p_switch] %>%
  select(-term) %>% flextable %>%
  autofit() %>% align(part="all", align = "center") %>%
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  bold(part="header") %>% bold(part="body", j=1) %>% vline(j=c(1:2,5)) %>% 
  vline_left() %>% vline_right() %>% hline(i=t3_lines) %>%
  bold(i=sign1, j=3:5) %>%
  bg(i=pos1, j=3:5, bg="#F9D6D6") %>% bg(i=neg1, j=3:5, bg="#C8F0D8") -> t3
for(i in seq_along(t3_merge)){t3 <- t3 %>% merge_at(i=t3_merge[[i]], j=1)}; t3

doc <- read_docx() %>% body_add_flextable(value = t3, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/Table3.docx")




#### Model: mixed logist [>0 ~ X + (1|ID)]----ST7----- ####

## Mixed-effects logistic model ##
glmmTMB(as.formula(paste0("accel ~ ", paste0(
  vars_model[-c(1:2)], collapse=" + "), " + (1|ID)")),
  data = long_data, family = binomial(link = "logit")) -> mr2
summary(mr2)

## Logistic model summary table ##
#Get relevant info using gtsummary
mr2_tab <- tbl_regression(mr2)$table_body

#Manage table format
mr2_tab2 <- mr2_tab %>%
  transmute(
    var_label, var_type, term, label, estimate, std.error, "p"=p.value) %>%
  mutate(
    "or" = exp(estimate) %>% sprintf(fmt="%#.2f"),
    "low" = exp(estimate - qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "upp" = exp(estimate + qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "p.adj" = p.adjust(p, method="BH")) %>%
  filter(!is.na(term)) %>%
  transmute(
    var_label, label, term, or = ifelse(or!="NA", or, "Ref."),
    ci = paste0(low, ", ", upp) %>% (\(x) ifelse(x=="NA, NA", "-", x)),
    p = ifelse(p<0.001, format(p, digits=2, scientific=T),
               format.pval(p, digits=3)) %>% toupper,
    p.adj = ifelse(p.adj<0.001, format(p.adj, digits=2, scientific=T),
                   format.pval(p.adj, digits=3)) %>% toupper) %>%
  `colnames<-`(c("Predictor", "Category", "term", paste0(
    "Accelerated aging.", c("OR","95% CI","p-value","FDR"))))

#Set significance and beta/OR thresholds
sign2 <- which(as.numeric(mr2_tab2[[6+ps]])<0.05)
pos2 <- which(as.numeric(mr2_tab2[[4]])>1 & as.numeric(mr2_tab2[[6+ps]])<0.05)
neg2 <- which(as.numeric(mr2_tab2[[4]])<1 & as.numeric(mr2_tab2[[6+ps]])<0.05)


## Set table parameters ##
set_flextable_defaults(font.size = 11, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
mr2_tab2[-7+p_switch] %>%
  select(-term) %>% flextable %>%
  autofit() %>% align(part="all", align = "center") %>%
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  bold(part="header") %>% bold(part="body", j=1) %>% vline(j=c(1:2,5)) %>% 
  vline_left() %>% vline_right() %>% hline(i=t3_lines) %>%
  bold(i=sign2, j=3:5) %>%
  bg(i=pos2, j=3:5, bg="#F9D6D6") %>% bg(i=neg2, j=3:5, bg="#C8F0D8") -> ts7
for(i in seq_along(t3_merge)){ts7 <- ts7 %>% merge_at(i=t3_merge[[i]], j=1)}

doc <- read_docx() %>% body_add_flextable(value = ts7, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS7.docx")


#### Model: prospective  [BA2 ~ BA1 + X1 ]----ST8----- ####

attr(mcps_r$YEARS_BASELINE_RESURVEY, "label") <- "Years since baseline"
lm(as.formula(paste0(
  "R_AnthropoAgeAccel ~ AnthropoAgeAccel + YEARS_BASELINE_RESURVEY + ",
  paste0(vars_model[-c(1:3)], collapse=" + "))), data = mcps_r) -> smba
summary(smba)
smba$model %>% nrow %>% format(big.mark = ",")

## Linear model all summary table ##
#Get relevant info using gtsummary
smba_tab <- tbl_regression(smba)$table_body
#Manage table format
smba_tab2 <- smba_tab %>%
  transmute(
    var_label, var_type, term, label, estimate, std.error, "p"=p.value) %>%
  mutate(
    "label" = ifelse(var_type=="continuous", "-", label),
    "mean" = estimate %>% sprintf(fmt="%#.2f"),
    "low" = (estimate - qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "upp" = (estimate + qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "p.adj" = p.adjust(p, method="BH")) %>%
  filter(!is.na(term)) %>%
  transmute(
    var_label, label, term, mean = ifelse(mean!="NA", mean, "Ref."),
    ci = paste0(low, ", ", upp) %>% (\(x) ifelse(x=="NA, NA", "-", x)),
    p = ifelse(p<0.001, format(p, digits=2, scientific=T),
               format.pval(p, digits=3)) %>% toupper,
    p.adj = ifelse(p.adj<0.001, format(p.adj, digits=2, scientific=T),
                   format.pval(p.adj, digits=3)) %>% toupper) %>%
  `colnames<-`(c("Predictor", "Category", "term", paste0(
    "AnthropoAgeAccel (linear).",
    c("Beta", "95% CI", "p-value_", "p-value"))))

#Set significance and beta thresholds
sign1 <- which(as.numeric(smba_tab2[[6+ps]])<0.05)
pos1 <- which(as.numeric(smba_tab2[[4]])>0 & as.numeric(smba_tab2[[6+ps]])<0.05)
neg1 <- which(as.numeric(smba_tab2[[4]])<0 & as.numeric(smba_tab2[[6+ps]])<0.05)

#Rows for inserting lines and merging
st7_l <- (which(!duplicated(smba_tab2$Predictor))-1)[-1]
st7_m <- paste0(
  which(!duplicated(smba_tab2$Predictor)), ":",
  c(st7_l, nrow(smba_tab2))) %>% lapply(\(x) eval(parse(text=x)))

## Set table parameters ##
set_flextable_defaults(font.size = 10, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
smba_tab2[-7+p_switch] %>%
  select(-term) %>% flextable %>%
  autofit() %>% align(part="all", align = "center") %>%
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  bold(part="header") %>% bold(part="body", j=1) %>% vline(j=c(1:2,5)) %>% 
  vline_left() %>% vline_right() %>% hline(i=st7_l) %>%
  bg(i=pos1, j=3:5, bg="#F9D6D6") %>% bg(i=neg1, j=3:5, bg="#C8F0D8") %>%
  bold(i=sign1,j=3:5) -> st8
for(i in seq_along(st7_m)){st8 <- st8 %>% merge_at(i=st7_m[[i]], j=1)}

doc <- read_docx() %>% body_add_flextable(value = st8, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS8.docx")



#### Model: baseline lm  [BA1 ~ X1]-----------ST9----- ####
## Model variables ##
vars_model[-c(1:3)]

## Linear model all ##
lm(as.formula(paste0("AnthropoAgeAccel ~ ", paste0(
  vars_model[-c(1:3)], collapse=" + "))), data=mcps_fin) -> supp.m1

summary(supp.m1)
supp.m1$model %>% nrow %>% format(big.mark = ",")

## Linear model all summary table ##
#Get relevant info using gtsummary
sm1_tab <- tbl_regression(supp.m1)$table_body
#Manage table format
sm1_tab2 <- sm1_tab %>%
  transmute(
    var_label, var_type, term, label, estimate, std.error, "p"=p.value) %>%
  mutate(
    "label" = ifelse(var_type=="continuous", "-", label),
    "mean" = estimate %>% sprintf(fmt="%#.2f"),
    "low" = (estimate - qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "upp" = (estimate + qnorm(.975)*std.error) %>% sprintf(fmt="%#.2f"),
    "p.adj" = p.adjust(p, method="BH")) %>%
  filter(!is.na(term)) %>%
  transmute(
    var_label, label, term, mean = ifelse(mean!="NA", mean, "Ref."),
    ci = paste0(low, ", ", upp) %>% (\(x) ifelse(x=="NA, NA", "-", x)),
    p = ifelse(p<0.001, format(p, digits=2, scientific=T),
               format.pval(p, digits=3)) %>% toupper,
    p.adj = ifelse(p.adj<0.001, format(p.adj, digits=2, scientific=T),
                   format.pval(p.adj, digits=3)) %>% toupper) %>%
  `colnames<-`(c("Predictor", "Category", "term", paste0(
    "AnthropoAgeAccel (linear).",
    c("Beta", "95% CI", "p-value_", "p-value"))))

#Select whether to use FDR or pvalues
p_switch <- c("p-value"=0, "FDR"=1)[1] #[1] for pvalues; [2] for FDR
ps <- p_switch

#Set significance and beta thresholds
sign1 <- which(as.numeric(sm1_tab2[[6+ps]])<0.05)
pos1 <- which(as.numeric(sm1_tab2[[4]])>0 & as.numeric(sm1_tab2[[6+ps]])<0.05)
neg1 <- which(as.numeric(sm1_tab2[[4]])<0 & as.numeric(sm1_tab2[[6+ps]])<0.05)

#Rows for inserting lines and merging
st7_l <- (which(!duplicated(sm1_tab2$Predictor))-1)[-1]
st7_m <- paste0(
  which(!duplicated(sm1_tab2$Predictor)), ":",
  c(st7_l, nrow(sm1_tab2))) %>% lapply(\(x) eval(parse(text=x)))

## Set table parameters ##
set_flextable_defaults(font.size = 10, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

## Generate table ##
sm1_tab2[-7+p_switch] %>%
  select(-term) %>% flextable %>%
  autofit() %>% align(part="all", align = "center") %>%
  separate_header(opts = c("span-top", "bottom-vspan", "center-hspan")) %>%
  bold(part="header") %>% bold(part="body", j=1) %>% vline(j=c(1:2,5)) %>% 
  vline_left() %>% vline_right() %>% hline(i=st7_l) %>%
  bg(i=pos1, j=3:5, bg="#F9D6D6") %>% bg(i=neg1, j=3:5, bg="#C8F0D8") %>%
  bold(i=sign1,j=3:5) -> st9
for(i in seq_along(st7_m)){st9 <- st9 %>% merge_at(i=st7_m[[i]], j=1)}

doc <- read_docx() %>% body_add_flextable(value = st9, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS9.docx")






#### Time-interactions (linear mixed model)----------- ####

#Full list of predictors to be included
vars_full <- c(
  "age", "sex", "district", "education",
  "job", "sdi_fin", "smoking", "drinking", sleep_fin,
  "phys_act", "pred_dm", "hta_group", "disease_count")

#Select significant predictors from the linear mixed model
#(The 'Models (longitudinal)' chunk needs to have been run first)
mr1_tab2 %>% select(1, 7) %>% `colnames<-`(c("Pred", "p")) %>%
  filter(as.numeric(p) < 0.05) %>% filter(!duplicated(Pred)) %>%
  (\(x) names(x$Pred)) -> vars_int; vars_int

#Loop to run one model for each interaction tested
interactions <- list() #Empty list
for(i in seq_along(vars_int)){
  
  #Predictors (including interaction to be tested)
  pred_ <- paste0(c(paste0(vars_int[i], " * time"),
                    vars_int[which(vars_int != vars_int[i])],
                    "(1|ID)"), collapse = " + ")
  
  #Formula
  form_ <- as.formula(paste0("AnthropoAgeAccel ~ ", pred_))
  
  #Mixed model
  new_model <- lmer(formula = form_, data = long_data)
  
  #Append to empty list
  interactions <- append(interactions, list(new_model)) 
}

#Testing interactions one at a time yields better BICs that altogether
lmer(formula = as.formula(
  paste0("AnthropoAgeAccel ~ ", paste0(
    c(paste0(vars_int, " * time"), "(1|ID)"), collapse = " + "))),
  data = long_data) -> interactions_all

BIC(interactions_all) < sapply(interactions, BIC)



## Get summaries ##
#Loop to get summaries
int_summ <- list() #Empty list
for(i in seq_along(interactions)){
  
  new_data <- (summary(interactions[[i]])$coef) %>% as.data.frame %>%
    rownames_to_column %>% mutate(var = str_extract(
      rowname, pattern=paste0(c("time",vars_int), collapse="|"))) %>%
    (\(x) x %>% filter(
      var %in% c("time", vars_int[i], paste0(vars_int[i],":time")))) %>%
    select(1, 2, 3, 6) %>% `colnames<-`(c("name", "est", "se", "p")) %>%
    transmute(name, est, "l"=est-qnorm(.975)*se, "u"=est+qnorm(.975)*se, p) %>%
    #mutate(p = p.adjust(p, method="BH")) %>% #Uncomment to use FDR
    filter(p<0.01, str_detect(name, pattern=":")) %>%
    mutate(est=round(est, 3), l=round(l, 3), u=round(u,3),
           p=ifelse(p>=0.001, format.pval(p, digits=3),
                    format(p, digits=2, scientific=T) %>% toupper))
  
  int_summ <- append(int_summ, list(new_data))
}

# Ready to copy and paste into a text
do.call(rbind, int_summ) %>%
  mutate(name=str_remove(name, paste0(paste(vars_int[-1], collapse="|"))) %>%
           str_remove(pattern=" \\(IEC\\)") %>% tolower %>%
           str_replace(pattern=":", replacement=" × ") %>%
           str_replace(pattern="medium", replacement="medium SDI")) %>%
  transmute("label"=paste0(name, " (β = ", est, ", p = ", p, ")")) %>%
  (\(x) paste0(x$label, collapse=", "))


#Diabetes example
lmer(as.formula(paste0("AnthropoAgeAccel ~ ", paste0(c(
  "age", "sex", "district", "education", "sdi_fin", "smoking", "drinking",
  sleep_fin, "phys_act", "hta_group", "disease_count", "time*pred_dm"),
  collapse=" + "), " + (1|ID)")), data = long_data) %>% summary

(0.803604 + (-0.035329*c(0, 15))) %>% round(3) #Prediabetes
(0.803604 + (-0.035329*c(0:15))) %>% mean %>% round(2)



#### Figures: longitudinal--------------------F3****** ####

## Preparation ##
#New variables
mcps_r$pred_dm2 <- mcps_r$pred_dm %>%
  fct_recode("Prediabetes"="Prediabetes (IEC)",
             "Treated T2D"="Treated diabetes",
             "Untreated T2D"="Untreated diabetes")
mcps_r$hta_group2 <- mcps_r$hta_group %>%
  fct_recode("Treated HBP"="Treated hypertension",
             "Untreated HBP"="Untreated hypertension")


#Select variables to plot
plot_vars <- c("sex", "district", "education",
               "sdi_fin", "sleep3", "phys_act", "pred_dm2", "hta_group2")


#Obtain a list of summarized data to plot
f3_data <- list()
for(i in seq_along(plot_vars)){
  mcps_r %>% filter(PATID %in% long_data$ID) %>%
    select(all_of(c(
      "AnthropoAgeAccel", "R_AnthropoAgeAccel", plot_vars[i]))) %>%
    `colnames<-`(c("B_aaa", "R_aaa", "group")) %>% na.omit %>% 
    pivot_longer(
      cols = -group, names_to = c("time", ".value"),
      names_pattern = "([BR])\\_(.+)") %>%
    mutate("time" = factor(
      time, c("B","R"), c("Baseline", "Resurvey"))) %>% 
    group_by(group, time) %>% 
    summarise(
      "mean" = mean(aaa), "se" = sd(aaa)/sqrt(n()),
      "low" = mean - qnorm(.975)*se,
      "upp" = mean + qnorm(.975)*se,
      .groups = "drop_last") -> newdata
  
  f3_data[[i]] <- newdata
}


#Obtain the upper and lower limits of the figure
lows <- c(); upps <- c()
for(i in seq_along(f3_data)){
  lows <- c(lows, min(f3_data[[i]]$low))
  upps <- c(upps, max(f3_data[[i]]$upp))
}
f3_min <- floor(min(lows)*100)/100
f3_max <- ceiling(max(upps)*100)/100

#Set color codes for every plot
f3_colors <- list(
  c("Men"="#BFEFE0", "Women"="#3A1218"),
  
  c("Coyoacán"="#BFEFE0", "Iztapalapa"="#3A1218"),
  
  c("Tertiary"="#BFEFE0", "Secondary"="#E06A79",
    "Primary"="#B3122F",  "No formal education"="#3A1218"),
  
  c("High"="#BFEFE0", "Medium"="#E06A79",
    "Low"="#B3122F", "Very low"="#3A1218"),
  
  c(">8 h"="#3A1218", "<6 h"="#E06A79", "6-8 h"="#BFEFE0"),
  
  c("None"="#3A1218", "<3/week"="#E06A79", "+3/week"="#BFEFE0"),
  
  c("Normal"="#BFEFE0", "Prediabetes"="#E06A79",
    "Treated T2D"="#B3122F", "Untreated T2D"="#3A1218"),
  
  c("Normal"="#BFEFE0", "Treated HBP"="#E06A79",
    "Untreated HBP"="#3A1218"))


## Plots ##
#Plot loop
f3_plots <- list(); for(i in seq_along(f3_data)){
  f3_data[[i]] %>%
    ggplot(
      aes(x=time, y=mean, group=group, color=group, fill=group)) +
    geom_hline(yintercept = 0, linetype=2) +
    geom_line(
      linewidth=2.25, position = position_dodge(width=0.5), color="black") +
    geom_line(
      linewidth=1, position = position_dodge(width=0.5)) +
    geom_linerange(
      aes(ymin=low, ymax=upp), position = position_dodge(width=0.5),
      width=0.15, linewidth=2.25, color="black") +
    geom_point(
      aes(ymin=low, ymax=upp), position = position_dodge(width=0.5),
      stroke=1, shape=22, size=4, color="black") +
    geom_linerange(
      aes(ymin=low, ymax=upp), position = position_dodge(width=0.5),
      width=0.15, linewidth=1) +
    scale_fill_manual(values=f3_colors[[i]]) +
    scale_color_manual(values=f3_colors[[i]]) +
    theme_bw() + ylim(f3_min, f3_max) +
    labs(fill=NULL, color=NULL, x="Interview",
         y="Mean AnthropoAgeAccel (95% CI)",
         title=paste0("\n", attr(f3_data[[i]]$group, "label"))) +
    guides(color = guide_legend(ncol = 2, direction = "vertical",
                                theme = theme(legend.byrow = TRUE)),
           fill = guide_legend(ncol = 2, direction = "vertical",
                               theme = theme(legend.byrow = TRUE))) +
    theme(
      plot.title = element_text(size=20, hjust=0.5, face="bold"),
      axis.text.y = element_text(size=15),
      axis.text.x = element_text(size=15),
      axis.title = element_text(size=17),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size=15),
      legend.key.size = unit(0.65,"cm"),
      legend.position = "bottom") -> new_plot
  f3_plots[[i]] <- new_plot
}


#Custom function to remove y-axis from middle plots
middle_plot <- function(p){
  p + theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank())}
cat3_plot <- function(x){
  x + guides(color = guide_legend(ncol = 3, direction = "vertical",
                                  theme = theme(legend.byrow = TRUE)),
             fill = guide_legend(ncol = 3, direction = "vertical",
                                 theme = theme(legend.byrow = TRUE)))}

#Arrange and save
ggarrange(
  f3_plots[[1]],
  f3_plots[[2]] %>% middle_plot,
  f3_plots[[3]] %>% middle_plot,
  f3_plots[[4]] %>% middle_plot,
  f3_plots[[5]] %>% cat3_plot,
  f3_plots[[6]] %>% middle_plot %>% cat3_plot,
  f3_plots[[7]] %>% middle_plot,
  f3_plots[[8]] %>% middle_plot %>% cat3_plot,
  ncol=4, nrow=2, align = "h") -> F3; F3


#R in my computer (Mac Intel) often fails to save plots in PDF due to an issue
#in grDevices::dev.off(), thus I implemented a loop to make sure it's saved

{
  #1) Pathway of the file (from wd)
  remove(OUT_DIR)
  OUT_DIR <- "Figures/Figure3.pdf"
  
  #2) Remove the previous version of the file
  system(glue("rm -rf '{OUT_DIR}'"))
  
  #3) Check if the file exists
  CONDITION <- system(glue("ls '{OUT_DIR}'"), intern = T) %>%
    (\(x) length(x)==0) #If length == 0, the file does NOT exist
  
  #4) Try saving until the condition (length == 0) is no longer met
  while(CONDITION){
    ggsave(F3, file="Figures/Figure3.pdf", dpi=600,
           width=47.5, height=26.38, units="cm", device=cairo_pdf)
    
    CONDITION <- system(glue("ls '{OUT_DIR}'"), intern = T) %>%
      (\(x) length(x)==0) #If length == 0, the file does NOT exist
  }
}


#### Figures: cross-sectional-----------------SF12---- ####

## Preparation ##
#New variables
mcps_fin$pred_dm2 <- mcps_fin$pred_dm %>%
  fct_recode("Prediabetes"="Prediabetes (IEC)",
             "Treated T2D"="Treated diabetes",
             "Untreated T2D"="Untreated diabetes")
mcps_fin$hta_group2 <- mcps_fin$hta_group %>%
  fct_recode("Treated HBP"="Treated hypertension",
             "Untreated HBP"="Untreated hypertension")

#Select variables to plot
plot_vars <- c("sex", "district", "education", "sdi_fin",
               "sleep3", "phys_act", "pred_dm2", "hta_group2")

#Obtain a list of summarized data to plot
sf11_data <- list()
for(i in seq_along(plot_vars)){
  mcps_fin %>%
    select(all_of(c(
      "AnthropoAgeAccel", plot_vars[i]))) %>%
    `colnames<-`(c("aaa", "group")) %>% na.omit %>% 
    group_by(group) %>% 
    summarise(
      "mean" = mean(aaa), "se" = sd(aaa)/sqrt(n()),
      "low" = mean - qnorm(.975)*se,
      "upp" = mean + qnorm(.975)*se,
      .groups = "drop_last") -> newdata
  
  sf11_data[[i]] <- newdata
}


#Obtain the upper and lower limits of the figure
lows <- c(); upps <- c()
for(i in seq_along(sf11_data)){
  lows <- c(lows, min(sf11_data[[i]]$low))
  upps <- c(upps, max(sf11_data[[i]]$upp))
}
sf11_min <- floor(min(lows)*100)/100
sf11_max <- ceiling(max(upps)*100)/100

#Set color codes for every plot
sf11_colors <- list(
  c("Men"="#BFEFE0", "Women"="#3A1218"),
  
  c("Coyoacán"="#BFEFE0", "Iztapalapa"="#3A1218"),
  
  c("Tertiary"="#BFEFE0", "Secondary"="#E06A79",
    "Primary"="#B3122F",  "No formal education"="#3A1218"),
  
  c("High"="#BFEFE0", "Medium"="#E06A79",
    "Low"="#B3122F", "Very low"="#3A1218"),
  
  c(">8 h"="#3A1218", "<6 h"="#E06A79", "6-8 h"="#BFEFE0"),
  
  c("None"="#3A1218", "<3/week"="#E06A79", "+3/week"="#BFEFE0"),
  
  c("Normal"="#BFEFE0", "Prediabetes"="#E06A79",
    "Treated T2D"="#B3122F", "Untreated T2D"="#3A1218"),
  
  c("Normal"="#BFEFE0", "Treated HBP"="#E06A79",
    "Untreated HBP"="#3A1218"))



## Plots ##
#Plot loop
sf11_plots <- list(); for(i in seq_along(sf11_data)){
  sf11_data[[i]] %>%
    ggplot(
      aes(x=group, y=mean, color=group, fill=group)) +
    geom_col(color="black", linewidth=0.75) +
    geom_errorbar(aes(ymin=low, ymax=upp), width=0.2,
                  linewidth=0.75, color="black") +
    geom_hline(yintercept = 0, linetype=2) +
    scale_fill_manual(values=sf11_colors[[i]]) +
    scale_color_manual(values=sf11_colors[[i]]) +
    theme_bw() + ylim(sf11_min, sf11_max) +
    labs(fill=NULL, color=NULL, x=NULL,
         y="Mean AnthropoAgeAccel\n(95% CI)",
         title=paste0(attr(sf11_data[[i]]$group, "label"))) +
    guides(color = guide_legend(ncol = 2, direction = "vertical",
                                theme = theme(legend.byrow = TRUE)),
           fill = guide_legend(ncol = 2, direction = "vertical",
                               theme = theme(legend.byrow = TRUE))) +
    theme(
      plot.title = element_text(size=20, hjust=0.5, face="bold"),
      axis.text.y = element_text(size=15),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title = element_text(size=17),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size=15),
      legend.key.size = unit(0.65,"cm"),
      legend.position = "bottom") -> new_plot
    sf11_plots[[i]] <- new_plot
}

#Custom function to remove y-axis from middle plots
middle_plot <- function(p){
  p + theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank())}
cat3_plot <- function(x){
  x + guides(color = guide_legend(ncol = 3, direction = "vertical",
                                  theme = theme(legend.byrow = TRUE)),
             fill = guide_legend(ncol = 3, direction = "vertical",
                                 theme = theme(legend.byrow = TRUE)))}

#Arrange and save
ggarrange(
  sf11_plots[[1]],
  sf11_plots[[2]] %>% middle_plot,
  sf11_plots[[3]],
  sf11_plots[[4]] %>% middle_plot,
  sf11_plots[[5]] %>% cat3_plot,
  sf11_plots[[6]] %>% middle_plot %>% cat3_plot,
  sf11_plots[[7]],
  sf11_plots[[8]] %>% middle_plot %>% cat3_plot,
  ncol=2, nrow=4, align="h") -> SF12; SF12

ggsave(SF12, file="Figures/FigureS12.png", dpi=600,
       width=35, height=40, units="cm")

#Footnote of supp. figure 12
tapply(mcps_fin$AnthropoAgeAccel, mcps_fin$Sex,
       (\(x) quantile(x, c(.5, .25, .75)) %>%
          round(2) ))



## Horizontal arrangement for pptx's
#Arrange and save
ggarrange(
  sf11_plots[[1]],
  sf11_plots[[2]] %>% middle_plot,
  sf11_plots[[3]] %>% middle_plot,
  sf11_plots[[4]] %>% middle_plot,
  sf11_plots[[5]] %>% middle_plot %>% cat3_plot,
  sf11_plots[[6]] %>% middle_plot %>% cat3_plot,
  sf11_plots[[7]] %>% middle_plot,
  sf11_plots[[8]] %>% middle_plot %>% cat3_plot,
  ncol=4, nrow=2, align = "h") -> SF12_; SF12_

ggsave(SF12_, file="Figures/FigureS99.png", dpi=600,
       width=50, height=25, units="cm")


#### Income and healthcare provider-----------SF13---- ####

##----------------------------- Data preparation ----------------------------##
## Health service provider ##
mcps_fin$insurance <- with(mcps_fin, case_when(
  HEALTH_PROVIDER %in% c(8) ~ 1, #Private physician
  HEALTH_PROVIDER %in% c(2:6) ~ 2, #IMSS, ISSSTE, SEDENA, SEMAR, PEMEX
  HEALTH_PROVIDER %in% c(1,7) ~ 3)) %>% factor( #SSA, INPI
    1:3, c("Private", "Public contributory", "Public non-contributory")) %>%
  relevel("Public contributory")

mcps_r$insurance <- with(mcps_r, case_when(
  HEALTH_PROVIDER %in% c(8) ~ 1, #Private physician
  HEALTH_PROVIDER %in% c(2:6) ~ 2, #IMSS, ISSSTE, SEDENA, SEMAR, PEMEX
  HEALTH_PROVIDER %in% c(1,7) ~ 3)) %>% factor( #SSA, INPI
    1:3, c("Private", "Public contributory", "Public non-contributory")) %>%
  relevel("Public contributory")
mcps_r$insurance %>% table(useNA = "always")

mcps_r$R_insurance <- with(mcps_r, case_when(
  R_HEALTH_INSURANCE %in% c(9) ~ 1, #Private physician
  R_HEALTH_INSURANCE %in% c(2:6) ~ 2, #IMSS, ISSSTE, SEDENA, SEMAR, PEMEX
  R_HEALTH_INSURANCE %in% c(1,7:8) ~ 3)) %>% factor( #SSA, INPI, Seguro Popular
    1:3, c("Private", "Public contributory", "Public non-contributory")) %>%
  relevel("Public contributory")
mcps_r$R_insurance %>% table(useNA = "always")


## Adjusted income (excluding 'No income') ##
mcps_fin$income_adj[mcps_fin$income_adj=="No income"] <- NA
mcps_fin$income_adj <- fct_drop(mcps_fin$income_adj)

mcps_r$income_adj[mcps_r$income_adj=="No income"] <- NA
mcps_r$income_adj <- fct_drop(mcps_r$income_adj)

mcps_r$R_income_adj[mcps_r$R_income_adj=="No income"] <- NA
mcps_r$R_income_adj <- fct_drop(mcps_r$R_income_adj)


## Longitudinal data structures ##
supp_long <- mcps_r %>%
  transmute(
    "ID"=PATID,
    "B_AnthropoAgeAccel"=AnthropoAgeAccel, R_AnthropoAgeAccel,
    "B_income_adj"=income_adj, "R_income_adj"=R_income_adj,
    "B_insurance"=insurance, "R_insurance"=R_insurance) %>%
  pivot_longer(
    cols = -ID, names_to = c("time", ".value"),
    names_pattern = "([BR])\\_(.+)") %>%
  mutate(
    "time" = factor(time, c("B","R"), c("Baseline", "Resurvey")))



##----------------------------- Plots preparation ----------------------------##
#Plots titles
sf13_titles1 <- list(
  paste0(
    "Monthly income (MXN, 2024-equivalent)",
    "\nn=", sum(!is.na(mcps_fin$income_adj2)) %>% format(big.mark=",")),
  paste0(
    "Health service provider",
    "\nn=", sum(!is.na(mcps_fin$insurance)) %>% format(big.mark=",")))

sf13_titles2 <- list(
  paste0(
    "Monthly income (MXN, 2024-equivalent)", "\nn=",
    nrow(filter(supp_long, !duplicated(ID), !is.na(income_adj))) %>% 
      format(big.mark=",")),
  paste0(
    "Health service provider", "\nn=",
    nrow(filter(supp_long, !duplicated(ID), !is.na(insurance))) %>%
      format(big.mark=",")))

#Select variables to plot
plot_vars2 <- c("income_adj", "insurance")

#Obtain a list of summarized data to plot (cross-sectional)
sf13_data1 <- list()
for(i in seq_along(plot_vars2)){
  mcps_fin %>%
    select(all_of(c(
      "AnthropoAgeAccel", plot_vars2[i]))) %>%
    `colnames<-`(c("aaa", "group")) %>% na.omit %>% 
    group_by(group) %>% 
    summarise(
      "mean" = mean(aaa), "se" = sd(aaa)/sqrt(n()),
      "low" = mean - qnorm(.975)*se,
      "upp" = mean + qnorm(.975)*se,
      .groups = "drop_last") -> newdata
  
  sf13_data1[[i]] <- newdata
}

#Obtain a list of summarized data to plot (longitudinal)
sf13_data2 <- list()
for(i in seq_along(plot_vars2)){
  mcps_r %>% filter(PATID %in% long_data$ID) %>%
    select(all_of(c(
      "AnthropoAgeAccel", "R_AnthropoAgeAccel", plot_vars2[i]))) %>%
    `colnames<-`(c("B_aaa", "R_aaa", "group")) %>% na.omit %>% 
    pivot_longer(
      cols = -group, names_to = c("time", ".value"),
      names_pattern = "([BR])\\_(.+)") %>%
    mutate("time" = factor(
      time, c("B","R"), c("Baseline", "Resurvey"))) %>% 
    group_by(group, time) %>% 
    summarise(
      "mean" = mean(aaa), "se" = sd(aaa)/sqrt(n()),
      "low" = mean - qnorm(.975)*se,
      "upp" = mean + qnorm(.975)*se,
      .groups = "drop_last") -> newdata
  
  sf13_data2[[i]] <- newdata
}

#Obtain the upper and lower limits of the figure
lows <- c(); upps <- c()
for(i in seq_along(append(sf13_data1, sf13_data2))){
  lows <- c(lows, min(append(sf13_data1, sf13_data2)[[i]]$low))
  upps <- c(upps, max(append(sf13_data1, sf13_data2)[[i]]$upp))
}
sf13_min <- floor(min(lows)*100)/100
sf13_max <- ceiling(max(upps)*100)/100

#Set color codes for every plot
sf13_colors <- list(
  c("≥ 16725"="#BFEFE0", "11150-16725"="#E06A79",
    "5575-11150"="#B3122F", "< 5575"="#3A1218"),
  
  c("Public contributory"="#BFEFE0", "Private"="#E06A79",
    "Public non-contributory"="#3A1218"))




##----------------------------------- Plots ----------------------------------##
sf13_plots1 <- list(); for(i in seq_along(sf13_data1)){
  sf13_data1[[i]] %>%
    ggplot(
      aes(x=group, y=mean, color=group, fill=group)) +
    geom_col(color="black", linewidth=0.75) +
    geom_errorbar(aes(ymin=low, ymax=upp), width=0.2,
                  linewidth=0.75, color="black") +
    geom_hline(yintercept = 0, linetype=2) +
    scale_fill_manual(values=sf13_colors[[i]]) +
    scale_color_manual(values=sf13_colors[[i]]) +
    theme_bw() + ylim(sf13_min, sf13_max) +
    labs(fill=NULL, color=NULL, x="Baseline interview",
         y="Mean AnthropoAgeAccel (95% CI)",
         title=sf13_titles1[[i]]) +
    guides(color = guide_legend(nrow = 1, direction = "vertical",
                                theme = theme(legend.byrow = TRUE)),
           fill = guide_legend(nrow = 1, direction = "vertical",
                               theme = theme(legend.byrow = TRUE))) +
    theme(
      plot.title = element_text(size=20, hjust=0.5, face="bold"),
      axis.text.y = element_text(size=15),
      axis.text.x = element_blank(),
      axis.title = element_text(size=17),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size=15),
      legend.key.size = unit(0.65,"cm"),
      legend.position = "bottom") -> new_plot
  sf13_plots1[[i]] <- new_plot
}


sf13_plots2 <- list(); for(i in seq_along(sf13_data2)){
  sf13_data2[[i]] %>%
    ggplot(
      aes(x=time, y=mean, group=group, color=group, fill=group)) +
    geom_hline(yintercept = 0, linetype=2) +
    geom_line(
      linewidth=2.25, position = position_dodge(width=0.5), color="black") +
    geom_line(
      linewidth=1, position = position_dodge(width=0.5)) +
    geom_linerange(
      aes(ymin=low, ymax=upp), position = position_dodge(width=0.5),
      width=0.15, linewidth=2.25, color="black") +
    geom_point(
      aes(ymin=low, ymax=upp), position = position_dodge(width=0.5),
      stroke=1, shape=22, size=4, color="black") +
    geom_linerange(
      aes(ymin=low, ymax=upp), position = position_dodge(width=0.5),
      width=0.15, linewidth=1) +
    scale_fill_manual(values=sf13_colors[[i]]) +
    scale_color_manual(values=sf13_colors[[i]]) +
    theme_bw() + ylim(sf13_min, sf13_max) +
    labs(fill=NULL, color=NULL, x="Interview",
         y="Mean AnthropoAgeAccel (95% CI)",
         title=sf13_titles2[[i]]) +
    guides(color = guide_legend(nrow = 1, direction = "horizontal",
                                theme = theme(legend.byrow = TRUE)),
           fill = guide_legend(nrow = 1, direction = "vertical",
                               theme = theme(legend.byrow = TRUE))) +
    theme(
      plot.title = element_text(size=20, hjust=0.5, face="bold"),
      axis.text.y = element_text(size=15),
      axis.text.x = element_text(size=15),
      axis.title = element_text(size=17),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size=15),
      legend.key.size = unit(0.65,"cm"),
      legend.position = "bottom") -> new_plot
  sf13_plots2[[i]] <- new_plot
}

#Custom function to remove y-axis from middle plots
middle_plot <- function(p){
  p + theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank())}

#Arrange and save
ggarrange(
  ggarrange(sf13_plots1[[1]], middle_plot(sf13_plots2[[1]]), ncol=2, nrow=1,
            align="h", common.legend = T, legend="bottom",
            labels=c("A","B"), font.label = list(size=20)),
  " ",
  ggarrange(sf13_plots1[[2]], middle_plot(sf13_plots2[[2]]), ncol=2, nrow=1,
            align="h", common.legend = T, legend="bottom",
            labels=c("C","D"), font.label = list(size=20)),
  ncol=1, nrow=3, align="v", heights = c(1,.1,1)) -> SF13; SF13

ggsave(SF13, file="Figures/FigureS13.png", dpi=600,
       width=40, height=30, units="cm")

#### --------------------------------------------------------------BODY COMP--## -####
#### Prepare data------------------------------------- ####

#----------------------------- PREPARE DATA -----------------------------------#

# Create new variables: Fat mass index (FMI) and lean mass index (LMI)
mcps_r$R_FMI <- with(mcps_r, R_FAT_MASS/(R_Height/100)^2)
mcps_r$R_LMI <- with(mcps_r, R_FREE_FAT_MASS/(R_Height/100)^2)
mcps_r$R_FMR <- with(mcps_r, R_FAT_MASS/R_MUSCLE_MASS)

# Select body composition variables to be included in scatter plots
vars <- names(select(
  mcps_r, AnthropoAgeAccel, R_AnthropoAgeAccel, Sex,
  R_HEIGHT, R_WEIGHT_TANITA, R_WAISTC,
  R_BMI, R_ICE, R_ICC,
  R_FMI, R_FAT_MASS, R_FAT_PC,
  R_LMI, R_FREE_FAT_MASS, R_MUSCLE_MASS,
  R_FMR, R_VISC_FAT_IDX, R_BONE_MASS))

# Set labels for each body composition variable
name <- c(
  paste0(c("Baseline", "Resurvey"), " AnthropoAgeAccel (years)"), "Sex",
  paste0("", c(
    "Height (cm)","Weight (kg)", "Waist (cm)",
    "BMI (kg/m^2)", "WHtR", "WHR",
    "FMI (kg/m^2)", "Fat Mass (kg)", "Fat percentage",
    "LMI (kg/m^2)", "Fat-Free Mass (kg)", "Muscle Mass (kg)",
    "FMR", "VFI", "Bone Mass (kg)")))


#----------------------------- SCATTER PLOT FUNCTION --------------------------#
# Personalized function to create scatter plots
fn_scatt <- function(x, y, z="Sex", data=mcps_r,
                     sm="loess", corr=F){ #Defaults to non-linear
  
  # Set variables and assamble data frame
  x_ <- data[[x]] # Variable in the x-axis
  y_ <- data[[y]] # Variable in the y-axis
  z_ <- data[[z]] # Filling categorical variable
  data_ <- data.frame(x_, y_, z_)
  
  # Get mean values for x and y to draw intersection lines
  means_sex <- data_ %>% group_by(z_) %>%
    summarise(mean_x = mean(x_, na.rm = TRUE),
              mean_y = mean(y_, na.rm = TRUE))
  
  # Get linear correlations
  cor_sex <- data_ %>%
    group_by(z_) %>%
    summarise(
      r = cor.test(x_, y_)$estimate %>% sprintf(fmt="%.3f"),
      l = cor.test(x_, y_)$conf.int[1] %>% sprintf(fmt="%.3f"),
      u = cor.test(x_, y_)$conf.int[2] %>% sprintf(fmt="%.3f")) %>%
    ungroup() %>%  mutate(label = paste0("Corr: ", r, "\n(", l, ", ", u, ")"))
  
  # Get non-linearity p-values by sex
  nlp_sex <- data_ %>% group_by(z_) %>%
    summarise(p = ols(y_ ~ rcs(x_, 4), data=pick(everything())) %>% anova %>%
                (\(x) format.pval(x[2,5], digits=2, eps=0.0001))) %>%
    ungroup() %>% mutate(label = paste0("Non-linearity\np-value ", p))
  
  # Choose between correlation or non-linearity p-value
  if(corr) {lab_sex <- cor_sex}
  else {lab_sex <- nlp_sex}
  
  # Scatter plot
  data_ %>% ggplot(aes(x=x_, y=y_, color=z_)) +
    #Rasterise plot layer to reduce file size
    rasterise(geom_point(alpha=0.75, size=3), dpi=600) +
    geom_smooth(color="black", method=sm) +
    scale_color_manual(values = c("Men"="#6F9EBB", "Women"="#E06A79")) +
    facet_wrap(~z_, nrow=1, ncol=2) + theme_bw() +
    theme(strip.text = element_text(size=15, face = "bold"),
          strip.background = element_blank(),
          axis.title = element_text(size=15, face = "bold"),
          axis.text = element_text(size=12),
          panel.grid.minor = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(size=12),
          legend.key.size = unit(0.75,"cm"),
          legend.position = "none") +
    # Intersection lines
    geom_vline(data=means_sex, aes(xintercept = mean_x),
               linetype = 2, linewidth = 0.7) +
    geom_hline(data=means_sex, aes(yintercept = mean_y),
               linetype = 2, linewidth = 0.7) +
    # Add correlations (for lm smooth only)
    geom_text(data=lab_sex, aes(x=Inf, y=-Inf, label=label),
              hjust=1.1, color="black", vjust=-0.5, size=4) -> p
  return(p)}

#Set distribution summaries for OLS models
ddist_ <- datadist(mcps_r %>% select(all_of(vars)))
options(datadist = "ddist_")


#### Change in AnthropoAgeAccel---------------F4A***** ####

# Create baseline -> resurvey acceleration categories by sex
mcps_r$accel_ <- factor(
  mcps_r$accel=="Accelerated", 0:1, c("N","A"))
mcps_r$R_accel_ <- factor(
  mcps_r$R_accel=="Accelerated", 0:1, c("N","A"))
mcps_r$accel_br <- fct_cross(mcps_r$accel_, mcps_r$R_accel_, sep="-to-") %>%
  fct_relevel(c("N-to-N", "A-to-N", "N-to-A", "A-to-A"))
mcps_r$cat2 <- fct_cross(mcps_r$sex, mcps_r$accel_br)
mcps_r$cat <- factor(mcps_r$accel_br, labels = paste0(
  "Overall:", levels(mcps_r$accel_br)))


#Plot aesthetic parameters
c("#D9D9D9", "#A6A6A6", "#666666", "black",
  "#F1B6BE", "#E06A79", "#C5283D", "#4A0B0B",
  "#AFC7D8", "#6F9EBB", "#255F85", "#0B2E4A") %>%
  `names<-`(c(levels(mcps_r$cat), levels(mcps_r$cat2))) -> fills_

paste0(c("Overall", "Men", "Women"), "\nn = ",
       c(nrow(mcps_r), tapply(mcps_r, mcps_r$Sex, nrow)) %>%
         format(big.mark=","))[c(1,3,2)] -> labels_sex

rbind(
  mcps_r %>% summarise(n=n(), d=sum(D000), .by=c(cat)) %>% arrange(cat),
  mcps_r %>% summarise(n=n(), d=sum(D000), .by=c(cat2)) %>%
    rename(cat = cat2) %>% arrange(cat)) %>% 
  separate(cat, c("sex", "accel_br"), ":", remove = F) %>%
  mutate(accel_br = factor(accel_br, levels=levels(mcps_r$accel_br)),
         sex = factor(sex, c("Overall", "Women", "Men"), c(labels_sex))) %>%
  mutate(p=n/sum(n)*100, .by=sex) %>%
  mutate(lab = sprintf("%.0f\n(%.1f%%)", n, p)) %>%
  ggplot(aes(x=accel_br, y=n, fill=cat)) +
  facet_wrap(~sex, ncol=3, nrow=1) +
  geom_col(linewidth=0.5, color="black") +
  labs(title="Shift in AnthropoAgeAccel status", y="Participants", x=NULL) +
  scale_y_continuous(limits = c(0, 4000), breaks = c(0, 1500, 3000)) +
  scale_fill_manual(values = fills_) + theme_bw() +
  geom_text(aes(label=lab, y=n+550), lineheight=1, size=3.75,fontface="bold") +
  theme(plot.title = element_text(size=17.5, face = "bold", hjust=.5),
        strip.text = element_text(size=15, face = "plain"),
        strip.background = element_blank(),
        axis.title = element_text(size=15, face = "bold"),
        axis.text = element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none") -> f4a

## TEXT ##
cbind(
  table(mcps_r$accel_br, mcps_r$sex),
  table(mcps_r$accel_br, mcps_r$sex) %>% prop.table(2)) %>%
  as.data.frame() %>% `colnames<-`(c("nw", "nm", "pw", "pm")) %>% 
  mutate(nw=format(nw, big.mark=",", trim=T),
         nm=format(nm, big.mark=",", trim=T),
         pw=round(pw,2)*100, pm=round(pm,2)*100) %>%
  rownames_to_column(var="tr") %>% transmute("lab" = paste0(
    "(", tr, "; ", nw, " [",pw,"%] women and ", nm, " [",pm,"%] men)")) %>%
  (\(x) paste0(x$lab, collapse=", "))


#### AnthropoAgeAccel changes - Cox models----F4B***** ####

#-------------------------- Cox model (text only) --------------------------#
cox_br_all <- coxph(Surv(PERSON_YEARS_2, D000) ~ accel_br + strata(Sex) +
                      Age + education + district + IDS +
                      smoking + drinking + phys_act +
                      n_comorb, data=mcps_r)

cox_br_men <- coxph(Surv(PERSON_YEARS_2, D000) ~ accel_br +
                      Age + education + district + IDS +
                      smoking + drinking + phys_act +
                      n_comorb, data=mcps_r %>% filter(MALE==1))

cox_br_women <- coxph(Surv(PERSON_YEARS_2, D000) ~ accel_br +
                        Age + education + district + IDS +
                        smoking + drinking + phys_act +
                        n_comorb, data=mcps_r %>% filter(MALE==0))


#Dataset with number of events and deaths per accel group and sex
rbind(
  mcps_r %>% summarise(
    "nd" = sum(D000, na.rm=T), .by=c(accel_br),
    "n" = n()) %>% arrange(accel_br) %>%
    transmute(accel_br, Sex=rep("Overall", 4), nd, n),
  mcps_r %>% summarise(
    "nd" = sum(D000, na.rm=T), .by=c(accel_br, Sex),
    "n" = n()) %>% arrange(accel_br) %>% arrange(Sex)) %>%
  mutate(label1 = paste0(nd, " / ", n),
         label2 = paste0(nd, " /\n", n)) -> labs_

#Floating confidence intervals for reference categories
list(cox_br_all, cox_br_men, cox_br_women) %>%
  lapply(
    function(model){
      x <- Epi::float(model, "accel_br")
      y <- x$coef[1]; z <- x$var[1]
      exp(y + c(-1,1)*qnorm(0.975)*sqrt(z))}) %>%
  do.call(what=rbind) -> fl_

#Data to construct plot
do.call(rbind, lapply(
  list(cox_br_all, cox_br_men, cox_br_women),
  function(x)summary(x)$conf.int[1:3,c(1,3:4)])) %>%
  as.data.frame %>% `colnames<-`(c("mean", "lower", "upper")) %>% 
  #add_row(mean=1, lower=fl_[1,1], upper=fl_[1,2], .before = 1) %>%
  #add_row(mean=1, lower=fl_[2,1], upper=fl_[2,2], .before = 5) %>%
  #add_row(mean=1, lower=fl_[3,1], upper=fl_[3,2], .before = 9) %>%
  add_row(mean=1, lower=NA, upper=NA, .before = 1) %>%
  add_row(mean=1, lower=NA, upper=NA, .before = 5) %>%
  add_row(mean=1, lower=NA, upper=NA, .before = 9) %>%
  mutate(
    "sex" = factor(rep(1:3, each=4), 1:3, c("Overall","Men", "Women")),
    "cat" = factor(rep(1:4, 3), 1:4, levels(mcps_r$accel_br)),
    "lab_hr" = sprintf("%1#.2f\n(%2#.2f, %3#.2f)", mean, lower, upper),
    "lab_n" = labs_$label2, "cat2" = fct_cross(sex, cat)) -> f4c_data

#Plot aesthetic parameters
c("#D9D9D9", "#A6A6A6", "#666666", "black",
  "#AFC7D8", "#6F9EBB", "#255F85", "#0B2E4A",
  "#F1B6BE", "#E06A79", "#C5283D", "#4A0B0B") %>%
  `names<-`(levels(f4c_data$cat2)) -> fills_
c("black", "#4A0B0B", "#0B2E4A") -> cols_

#Plot
f4c_data %>%
  mutate(lab_hr=ifelse(is.na(lower), NA, lab_hr),
         sex = factor(sex, c("Overall", "Women", "Men"), labels_sex)) %>% 
  ggplot(aes(y=mean, x=cat)) + theme_bw() +
  geom_hline(yintercept = 1, linetype=2) +
  geom_pointrange(aes(ymin=lower, ymax=upper, color=sex, fill=cat2),
                  shape=22, size=1, stroke=.75,  linewidth=.75,
                  position=position_dodge(width=.25)) +
  scale_fill_manual(values=fills_) +
  scale_color_manual(values=cols_) +
  scale_y_log10(limits=c(0.575, 3.2),
                breaks=c(.75, 1, 2, 3)) +
  facet_wrap(~sex, ncol=3, nrow=1) +
  geom_text(aes(label=lab_hr, y=upper+0.1, vjust=0),
            lineheight=1, fontface="bold", size=3.75) +
  geom_text(aes(label=lab_n, y=0.6, hjust=0.5),
            lineheight=1, fontface="plain", size=3.75) +
  labs(y="Hazard Ratio (95% CI)", x=NULL,
       title="All-cause mortality risk") +
  theme(plot.title = element_text(size=17.5, face = "bold", hjust=.5),
        strip.text = element_text(size=15, face = "plain"),
        strip.background = element_blank(),
        axis.title = element_text(size=15, face = "bold"),
        axis.text = element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none") -> f4b; f4b


#Stuff just for the manuscript
mcps_r %>% nrow %>% format(big.mark=",")
mcps_r %>% filter(Sex=="Men") %>% nrow %>% format(big.mark=",")
mcps_r %>% filter(Sex=="Women") %>% nrow %>% format(big.mark=",")

#Cox overall event / n
sprintf("Among %1s deaths in %2s participants",
        cox_br_all$nevent, format(cox_br_all$n, big.mark=","))

summary(cox_br_all$y[,"time"]) %>% round(2) %>% 
  (\(x) c(x[3], x[2], x[5]))



#### Body composition spiderplots-------------F4C***** ####

vars2 <- names(select(
  mcps_r,
  R_HEIGHT, R_WEIGHT_TANITA, R_BMI, R_ICE, R_ICC,
  R_FMI, R_FAT_MASS, R_FAT_PC, R_VISC_FAT_IDX, R_FMR,
  R_LMI, R_MUSCLE_MASS, R_BONE_MASS, R_BODY_WATER_PC))

spider_names <- c("Height", "Weight", "BMI","WHtR","WHR",
                  "FMI","Fat\nMass", "Fat %", "VFI", "FMR",
                  "LMI", "Muscle\nMass", "Bone\nmass", "Water %")

mcps_r %>% filter(Sex=="Men") %>% select(accel_br, all_of(vars2)) %>% 
  mutate(across(where(is.numeric), scale)) %>% group_by(accel_br) %>%
  summarise_if(is.numeric, mean, na.rm = T) %>%
  column_to_rownames("accel_br") %>% `colnames<-`(c(spider_names)) -> sm

mcps_r %>% filter(Sex=="Women") %>% select(accel_br, all_of(vars2)) %>% 
  mutate(across(where(is.numeric), scale)) %>% group_by(accel_br) %>%
  summarise_if(is.numeric, mean, na.rm = T) %>%
  column_to_rownames("accel_br") %>% `colnames<-`(c(spider_names)) -> sw

spiderm <- rbind(rep(1, ncol(sm)), rep(-1, ncol(sm)), sm)
spiderw <- rbind(rep(1, ncol(sw)), rep(-1, ncol(sw)), sw)


radar_fn <- function(sex = c("Men", "Women"), groups=c(1,2,3,4),
                     t=-40, r=-30, b=-60, l=-70){
  
  #groups = vector with any combination of the following:
  #1) N->N /// 2) A->N /// 3) N->A /// 4) A->A
  #E.g., groups=c(1,2) will plot N->N and A->N
  
  ##---------------------- Set parameters -----------------------------##
  #Border colors
  col_out <- c("#AFC7D8", "#6F9EBB", "#255F85", "#0B2E4A",
               "#F1B6BE", "#E06A79", "#C5283D", "#4A0B0B")
  
  #Fill color (ref. group)
  col_in <- col_out %>% (\(x) rgb(
    col2rgb(x)[1,], col2rgb(x)[2,], col2rgb(x)[3,],
    max=255, alpha=.5*255)) %>% (\(x) c(x[1],NA,NA,NA,x[5],NA,NA,NA))
  
  ##---------------------- Data and parameter selection ---------------##
  #Select sex- and transition-specific dataset
  data_list <- list("Men"=spiderm, "Women"=spiderw)
  data_ <- data_list[[sex]][c(1:2, 2+groups),]
  
  #Select sex- and transition-specific parameters
  index_list <- list("Men"=1:4, "Women"=5:8)
  index <- index_list[[sex]][groups]
  out_ <- col_out[index]
  in_ <- col_in[index]
  
  #Radarchart / Spiderplot
  ggplotify::as.ggplot(function(){
    radarchart(
      data_, axistype=1, seg=4, pcol=out_, pfcol=in_,
      plwd=3.5, pty=16, plty=1, vlcex=1.2,
      cglcol="black", cglty=2, axislabcol="black",
      caxislabels=seq(-1, 1, .5), cglwd=0.4,
      centerzero=F)}) +
    theme(plot.margin = margin(t=t, r=r, b=b, l=l))
}

ggarrange(
  annotate_figure(
    radar_fn("Women", c(1:4)), top=text_grob(
      label=labels_sex[2], size=15, face="plain", lineheight=1)),
  annotate_figure(
    radar_fn("Men", c(1:4)), top=text_grob(
      label=labels_sex[3], size=15, face="plain", lineheight=1))) -> f4c; f4c

annotate_figure(f4c, top = text_grob(
  label="Body composition at resurvey", size=17.5, face="bold")) -> f4c_


# Arrange
ggarrange(f4a, "", f4b, "", f4c_, nrow=5, ncol=1,
          heights = c(0.55, 0.05, 0.9, 0.05, 1.1),
          labels = c("A", "", "B", "", "C"), align = "hv",
          font.label = list(size=17.5)) -> f4_

# Save
#R in my computer (Mac Intel) often fails to save plots in PDF due to an issue
#in grDevices::dev.off(), thus I implemented a loop to make sure it's saved

{
  #1) Pathway of the file (from wd)
  remove(OUT_DIR)
  OUT_DIR <- "Figures/Figure4.pdf"
  
  #2) Remove the previous version of the file
  system(glue("rm -rf '{OUT_DIR}'"))
  
  #3) Check if the file exists
  CONDITION <- system(glue("ls '{OUT_DIR}'"), intern = T) %>%
    (\(x) length(x)==0) #If length == 0, the file does NOT exist
  
  #4) Try saving until the condition (length == 0) is no longer met
  while(CONDITION){
    ggsave(f4_, file="Figures/Figure4.pdf",
           height=35, width=30, units="cm", dpi=600)
    
    CONDITION <- system(glue("ls '{OUT_DIR}'"), intern = T) %>%
      (\(x) length(x)==0) #If length == 0, the file does NOT exist
  }
}




#### B-R AnthropoAgeAccel scatterplot---------SF14---- ####

# Sex-specific correlations between baseline and resurvey AAA
cor_sex_ <- mcps_r %>% group_by(Sex) %>% summarise(
  r = cor.test(AnthropoAgeAccel, R_AnthropoAgeAccel)$estimate %>%
    sprintf(fmt="%.3f"),
  l = cor.test(AnthropoAgeAccel, R_AnthropoAgeAccel)$conf.int[1] %>%
    sprintf(fmt="%.3f"),
  u = cor.test(AnthropoAgeAccel, R_AnthropoAgeAccel)$conf.int[2] %>%
    sprintf(fmt="%.3f")) %>%
  ungroup() %>% mutate(label = paste0("Corr: ", r, "\n(", l, ", ", u, ")"))

# Baseline and resurvey ranges (x and y plot limits)
yl <- range(mcps_r$R_AnthropoAgeAccel); xl <- range(mcps_r$AnthropoAgeAccel)

# Men scatterplot
mcps_r %>% filter(Sex=="Men") %>% 
  ggplot(aes(x=AnthropoAgeAccel, y=R_AnthropoAgeAccel, color=accel_br)) +
  # Rasterise point layer to reduce file size
  rasterise(geom_point(aes(fill=accel_br), alpha=0.75, size=3), dpi=600) +
  geom_smooth(color="black", method="lm") +
  scale_color_manual(values = c("#AFC7D8", "#6F9EBB", "#255F85", "#0B2E4A")) +
  scale_fill_manual(values = c("#AFC7D8", "#6F9EBB", "#255F85", "#0B2E4A")) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.7) +
  geom_text(data=filter(cor_sex_, Sex=="Men"), color="black", size=4,
            mapping=aes(x=-Inf, y=Inf, label=label), hjust=-0.1, vjust=1.25) +
  theme_bw() + ylim(yl) + xlim(xl) +
  labs(x="AnthropoAgeAccel (years) - Baseline",
       y="AnthropoAgeAccel (years) - Resurvey", title = "Men") +
  theme(plot.title = element_text(size=15, face = "bold", hjust=.5),
        strip.text = element_text(size=15, face = "bold"),
        strip.background = element_blank(),
        axis.title = element_text(size=15, face = "bold"),
        axis.text = element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=12),
        legend.key.size = unit(0.75,"cm"),
        legend.position = "inside",
        legend.background = element_rect(
          fill="white", color="black", linewidth = .15),
        legend.position.inside = c(1,0),
        legend.justification = c(1.1,-0.05)) -> f4a_m; f4a_m


# Women scatterplot
mcps_r %>% filter(Sex=="Women") %>% 
  ggplot(aes(x=AnthropoAgeAccel, y=R_AnthropoAgeAccel, color=accel_br)) +
  # Rasterise point layer to reduce file size
  rasterise(geom_point(aes(fill=accel_br), alpha=0.75, size=3), dpi=600) +
  geom_smooth(color="black", method="lm") +
  scale_color_manual(values = c("#F1B6BE", "#E06A79", "#C5283D", "#4A0B0B")) +
  scale_fill_manual(values = c("#F1B6BE", "#E06A79", "#C5283D", "#4A0B0B")) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.7) +
  geom_text(data=filter(cor_sex_, Sex=="Women"), color="black", size=4,
            mapping=aes(x=-Inf, y=Inf, label=label), hjust=-0.1, vjust=1.25) +
  theme_bw() + ylim(yl) + xlim(xl) +
  labs(x="AnthropoAgeAccel (years) - Baseline",
       y="AnthropoAgeAccel (years) - Resurvey", title = "Women") +
  theme(plot.title = element_text(size=15, face = "bold", hjust=.5),
        strip.text = element_text(size=15, face = "bold"),
        strip.background = element_blank(),
        axis.title.x = element_text(size=15, face = "bold"),
        axis.text.x = element_text(size=12),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=12),
        legend.key.size = unit(0.75,"cm"),
        legend.position = "inside",
        legend.background = element_rect(
          fill="white", color="black", linewidth = .15),
        legend.position.inside = c(1,0),
        legend.justification = c(1.1,-0.05)) -> f4a_w; f4a_w

sf14 <- ggarrange(f4a_m, f4a_w, ncol=2)

ggsave(sf14, file="Figures/FigureS14.png",
       width=32.5, height=17.5, units="cm", dpi=600)


#### Baseline -> Resurvey scatterplots--------SF15---- ####
#----------------------------- BASELINE ANTHROPOAGEACCEL ----------------------#
# Loops to obtain a list of plots for baseline AnthropoAgeAccel
# Set empty list
fsc_mw <- list()

# First row
for(i in 3+(1:3)){
  fsc <- fn_scatt(vars[1], vars[i], sm="lm", corr=T) + labs(x=NULL, y=name[i]) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  fsc_mw <- append(fsc_mw, list(fsc))
}

# Second, third and fourth rows
for(i in 3+(4:12)){
  fsc <- fn_scatt(vars[1], vars[i], sm="lm", corr=T) + labs(x=NULL, y=name[i]) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          strip.text = element_blank())
  fsc_mw <- append(fsc_mw, list(fsc))
}

# Fifth row
for(i in 3+(13:15)){
  fsc <- fn_scatt(vars[1], vars[i], sm="lm", corr=T) + labs(x=NULL, y=name[i]) +
    theme(strip.text = element_blank())
  fsc_mw <- append(fsc_mw, list(fsc))
}

# Arrange and save
sf15 <- ggarrange(
  fsc_mw[[1]], fsc_mw[[2]], fsc_mw[[3]],
  fsc_mw[[4]], fsc_mw[[5]], fsc_mw[[6]],
  fsc_mw[[7]], fsc_mw[[8]], fsc_mw[[9]],
  fsc_mw[[10]], fsc_mw[[11]], fsc_mw[[12]],
  fsc_mw[[13]], fsc_mw[[14]], fsc_mw[[15]],
  ncol=3, nrow=5, align = "v") %>%
  annotate_figure(bottom = text_grob(
    "Baseline AnthropoAgeAccel (years)",
    face = "bold", size = 17.5))

ggsave(sf15, file="Figures/FigureS15.png",
       width=50, height=31.25, units="cm", dpi=600)



#### Resurvey -> Resurvey scatterplots--------SF16---- ####

#----------------------------- RESURVEY ANTHROPOAGEACCEL ----------------------#
# Loops to obtain a list of plots for resurvey AnthropoAgeAccel
# Set empty list
fsc_mw_ <- list()

fsc_mw_[[1]] <- fn_scatt(vars[3+1], vars[2]) + labs(y=NULL, x=name[3+1])
fsc_mw_[[2]] <- fn_scatt(vars[3+2], vars[2]) + labs(y=NULL, x=name[3+2]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
fsc_mw_[[3]] <- fn_scatt(vars[3+3], vars[2]) + labs(y=NULL, x=name[3+3]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

fsc_mw_[[4]] <- fn_scatt(vars[3+4], vars[2]) + labs(y=NULL, x=name[3+4]) +
  theme(strip.text = element_blank())
fsc_mw_[[5]] <- fn_scatt(vars[3+5], vars[2]) + labs(y=NULL, x=name[3+5]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())
fsc_mw_[[6]] <- fn_scatt(vars[3+6], vars[2]) + labs(y=NULL, x=name[3+6]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())

fsc_mw_[[7]] <- fn_scatt(vars[3+7], vars[2]) + labs(y=NULL, x=name[3+7]) +
  theme(strip.text = element_blank())
fsc_mw_[[8]] <- fn_scatt(vars[3+8], vars[2]) + labs(y=NULL, x=name[3+8]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())
fsc_mw_[[9]] <- fn_scatt(vars[3+9], vars[2]) + labs(y=NULL, x=name[3+9]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())

fsc_mw_[[10]] <- fn_scatt(vars[3+10], vars[2]) + labs(y=NULL, x=name[3+10]) +
  theme(strip.text = element_blank())
fsc_mw_[[11]] <- fn_scatt(vars[3+11], vars[2]) + labs(y=NULL, x=name[3+11]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())
fsc_mw_[[12]] <- fn_scatt(vars[3+12], vars[2]) + labs(y=NULL, x=name[3+12]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())

fsc_mw_[[13]] <- fn_scatt(vars[3+13], vars[2]) + labs(y=NULL, x=name[3+13]) +
  theme(strip.text = element_blank())
fsc_mw_[[14]] <- fn_scatt(vars[3+14], vars[2]) + labs(y=NULL, x=name[3+14]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())
fsc_mw_[[15]] <- fn_scatt(vars[3+15], vars[2]) + labs(y=NULL, x=name[3+15]) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text = element_blank())

# Arrange and save plots
sf16 <- ggarrange(
  fsc_mw_[[1]], fsc_mw_[[2]], fsc_mw_[[3]],
  fsc_mw_[[4]], fsc_mw_[[5]], fsc_mw_[[6]],
  fsc_mw_[[7]], fsc_mw_[[8]], fsc_mw_[[9]],
  fsc_mw_[[10]], fsc_mw_[[11]], fsc_mw_[[12]],
  fsc_mw_[[13]], fsc_mw_[[14]], fsc_mw_[[15]],
  ncol=3, nrow=5) %>%
  annotate_figure(left = text_grob(
    "Resurvey AnthropoAgeAccel (years)",
    face = "bold", size = 17.5, rot = 90))

ggsave(sf16, file="Figures/FigureS16.png",
       width=50, height=31.25, units="cm", dpi=600)



#### Bioimpedance absolute values table-------ST10---- ####

# Data frames to use
vars3 <- c(vars2, "PERSON_YEARS_2", "D000")
st8_df1 <- mcps_r %>% filter(Sex=="Men") %>% select(accel_br, all_of(vars3))
st8_df2 <- mcps_r %>% filter(Sex=="Women") %>% select(accel_br, all_of(vars3))

# Set labels
labs3 <- c(spider_names, "Follow-up (years)", "Deaths")
for(i in seq_along(st8_df1[-1] )){
  attr(st8_df1[[ vars3[i] ]], "label") <- (labs3)[i]}
for(i in seq_along(st8_df2[-1] )){
  attr(st8_df2[[ vars3[i] ]], "label") <- (labs3)[i]}


# Set table parameters
set_flextable_defaults(font.size = 9, font.family = "Arial", split=F,
                       table.layout="autofit", table_align="center")

# Custom function to print p-values
pval_fun <- function(x){
  ifelse(x>=0.001, format.pval(x, digits=3),
         format(x, digits=2, scientific=T) %>% toupper)}

# Create table
# Men
st8_df1 %>%
  tbl_summary(
    by = accel_br, missing = "no", statistic = list(
      all_continuous() ~ "{mean}\n({sd})",
      all_continuous() ~ "{mean}\n({sd})",
      all_categorical() ~ "{n}\n({p}%)",
      PERSON_YEARS_2 ~ "{p50}\n({p25}, {p75})")) %>%
  bold_labels() %>% add_overall() %>%
  add_p(test = list(all_continuous() ~ "oneway.test"),
        pvalue_fun = pval_fun) -> st8a

# Women
st8_df2 %>%
  tbl_summary(
    by = accel_br, missing = "no", statistic = list(
      all_continuous() ~ "{mean}\n({sd})",
      all_categorical() ~ "{n}\n({p}%)",
      PERSON_YEARS_2 ~ "{p50}\n({p25}, {p75})")) %>%
  bold_labels() %>% add_overall() %>%
  add_p(test = list(all_continuous() ~ "oneway.test"),
        pvalue_fun = pval_fun) -> st8b

# Merge tables
gtsummary::tbl_merge(
  tbls = list(st8a, st8b), 
  tab_spanner = c("**Men**", "**Women**")) %>%
  as_flex_table() %>% autofit() %>%
  align(align = "center",part = "all") %>%
  vline(j=c(1,7)) -> st10; st10

# Export table
doc <- read_docx() %>% body_add_flextable(value = st10, split = TRUE) %>%
  body_end_section_landscape() %>% print(
    target = "Tables/TableS10.docx")

#N
mcps_r %>% nrow
#Mortality
mcps_r$D000 %>% (\(x) sprintf("%.0f (%.1f%%)", sum(x), mean(x)*100)) #Overall
#Follow-up time
mcps_r$PERSON_YEARS_2 %>% summary %>% #Overall
  (\(x) sprintf("%.1f (%.1f, %.1f)", x[3], x[2], x[5]))


#### Drafts----------------- ####
#----------------------------- C-statistic + NRI plot -------------------------#

cbind(Uno.a4, nri1.a4) %>%
  `colnames<-`(c("CA", "AAA", "NRI")) %>% `rownames<-`(NULL) %>% 
  separate(CA, into = c("c.CA", "CI.CA"), sep = " \\(") %>%
  separate(AAA, into = c("c.AAA", "CI.AAA"), sep = " \\(") %>%
  separate(NRI, into = c("NRI", "CI.NRI"), sep = " \\(") %>%
  mutate("CI.CA" = str_remove(CI.CA, "\\)"),
         "CI.AAA" = str_remove(CI.AAA, "\\)"),
         "CI.NRI" = str_remove(CI.NRI, "\\)")) %>%
  separate(CI.CA, into = c("l.CA", "u.CA"), sep = "–") %>%
  separate(CI.AAA, into = c("l.AAA", "u.AAA"), sep = "–") %>%
  separate(CI.NRI, into = c("l.NRI", "u.NRI"), sep = ", ") %>%
  mutate(across(everything(), as.numeric)) %>% 
  mutate(NRI=(NRI)*100, l.NRI=l.NRI*100, u.NRI=u.NRI*100) %>% 
  mutate("label"=paste0(NRI, " % (", l.NRI, ", ", u.NRI,")"),
         "cause"=factor(1:length(causes0), labels=names(causes0)),
         "cause"=reorder(cause, -c.AAA)) -> data_plots

data_plots %>%
  ggplot(aes(x=cause, y=NRI)) +
  geom_col(aes(fill=cause), color="black", linewidth=1) +
  scale_fill_manual(values= c(
    "#0D1B2A", "#1B263B", "#2E3F5A", "#415A77", "#778DA9",
    "#D1495B", "#F28B82", "#F2C2A0", "#F2D7A6", "#FFF4E6")) +
  geom_errorbar(aes(ymin=l.NRI, ymax=u.NRI), width=0.5, linewidth = 1) +
  geom_text(aes(label=label, y=u.NRI+3.5), fontface="bold",
            size=4.75) +
  labs(x=NULL, y="Net Reclassification\nImprovement (%)") +
  theme_bw() + ylim(-4,40) +
  theme(axis.text.y = element_text(size=15),
        axis.text.x = element_text(
          size=15, angle=25, face="bold", color="black", hjust = 1),
        axis.title = element_text(size=17),
        strip.text = element_text(size=17, face = "bold"),
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none") -> sf8b; sf8b

rbind(data_plots[,c("cause","c.CA", "l.CA",  "u.CA")] %>%
        `colnames<-`(c("cause","c","l","u")) %>% mutate("metric"="CA"),
      data_plots[,c("cause","c.AAA", "l.AAA",  "u.AAA")] %>%
        `colnames<-`(c("cause","c","l","u")) %>% mutate("metric"="CA+AAA")) %>%
  ggplot(aes(x=cause, y=c, color=metric, ymin=l, ymax=u)) + geom_pointrange(
    position=position_dodge(width=0.25), linewidth = 2, size=1) +
  scale_color_manual(values=c("#223E77","#D1495B")) + theme_bw() +
  labs(x=NULL, y="C-statistic") +
  theme(axis.text.y = element_text(size=15),
        axis.text.x = element_blank(),
        axis.title = element_text(size=17),
        strip.text = element_text(size=17, face = "bold"),
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        legend.background = element_rect(fill="transparent"),
        legend.title = element_blank(),
        legend.text = element_text(size=15),
        legend.key.size = unit(0.8,"cm"),
        legend.position = c(0.85,0.65)) -> sf8a; sf8a

sf8ab <- ggpubr::ggarrange(
  sf8a, sf8b, ncol=1, nrow=2, heights=c(1,1.5), align = "v") %>%
  annotate_figure(top = text_grob(
    "Cause-specific mortality prediction", face = "bold", size = 20))


#------------------------- Alternative prospective plot ----------------------#
f3_data <- list()
for(i in seq_along(plot_vars)){
  IDS <- long_data$ID[long_data$time!=0]
  long_data %>% filter(time!=0 | ID%in%IDS) %>% 
    select(all_of(c(
      "AnthropoAgeAccel", "interview", plot_vars[i]))) %>%
    `colnames<-`(c("aaa", "time", "group")) %>% na.omit %>% 
    mutate("time" = factor(
      time, c("B","R"), c("Baseline", "Resurvey"))) %>% 
    group_by(group, time) %>% 
    summarise(
      "mean" = mean(aaa), "se" = sd(aaa)/sqrt(n()),
      "low" = mean - qnorm(.975)*se,
      "upp" = mean + qnorm(.975)*se,
      .groups = "drop_last") -> newdata
  
  f3_data[[i]] <- newdata
}

