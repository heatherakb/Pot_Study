#TDR for Pots####

##task: model the change in salt over season
#1. load and clean data
#2. make models
  #does species play an important role? sep by species or no
  #how do these TDR measurements compare to Belanger tree measures.
    #could plot on the same axes with different colors
    #spots in fosse locations as different shapes, treatments as different shades of blue
    #species as a little letters, treatments different shades of pink
    #
#3. make ggplots
#4. make excel summary

# 1. Set up---------------------------------------
##prep data and libraries####
library(emmeans)
library(multcomp)
library(multcompView)
library(officer)
library(flextable)
library(lme4)
library(lmerTest)
library(dplyr)
library(ggplot2)
library(patchwork)
library(here)
library(glmmTMB)
library(readr)
library(lubridate)
library(purrr)
library(readxl)
library(tidyverse)
library(lme4)
library(tidyr)

project_root <- here::here()
data_dir <- file.path(project_root, "data", "raw")
figure_dir <- file.path(project_root, "outputs", "figures")
table_dir <- file.path(project_root, "outputs", "tables")


#path <- file.path(data_dir, "TDR_pots_all_dates.csv")

TDRpot_2025 <- read.csv(file.path(data_dir,"TDR_pots_all_dates.csv"), fileEncoding = "ISO-8859-1")
summary(TDRpot_2025)
TDRpot_2025 <- TDRpot_2025 |>
  mutate(
    Species_latin = ifelse(Species_latin=="na", "No tree", Species_latin),
    Species_latin = factor(trimws(Species_latin)),
    Sp = substr(as.character(CODE2), 1, 3),
    Sp = gsub("-", "", Sp, fixed = TRUE),
    Sp = as.factor(Sp),
    Salt = as.factor(recode_values(Salinity,
                                   "N" ~ "None",
                                   "L" ~ "Low",
                                   "H" ~ "High")),
    Salt    = factor(Salt, levels = c("None", "Low", "High")),
    Biochar = factor(Soil, levels = c("S", "B")),
    Block.old  = substr(as.character(Bloc), nchar(as.character(Bloc)), nchar(as.character(Bloc))),
    Block = substr(as.character(Bloc), 1, 1),
    CODE2 = as.factor(CODE2),
    ID = paste0(CODE2, " ", Block),
    Date = as.factor(Date),
    Conductivity_mS.cm = as.numeric(Conductivity_mS.cm),
    Humidity_percent = as.numeric(Humidity_percent))

##2. Models per species####
###2.1 Humidity per species####

#set up
sp_list <- split(TDRpot_2025, droplevels(TDRpot_2025$Sp))
rhs<-"Salt*Biochar*Date"
humidity_models<-list()
alpha<-0.1

#loop
for (sp in names(sp_list)){
  cat("n\n################################\n")
  cat("Species:", sp, "\n")
  cat("################################\n")
  
  sp_dat<-sp_list[[sp]]
  
  f <- as.formula(paste0("Humidity_percent ~ ", rhs, "+(1|Block) +(1|ID)+(1|Block:Salt)+(1|Block:Date)+(1|Block:Biochar)"))
  m<-lmer(f, data = sp_dat, REML = TRUE)
  humidity_models[[sp]]<-m
  a<-anova(m, type = 3)
  print(a)
  p<-setNames(a[["Pr(>F)"]], rownames(a))
  names(p)<-rownames(a)
  is_sig<-function(term) isTRUE(unname(p[term])<alpha)
  
  
  if (is_sig("Salt"))         show_emm(m, ~ Salt,           "Salt")
  if (is_sig("Biochar"))      show_emm(m, ~ Biochar,        "Biochar")
  if (is_sig("Salt:Biochar")) {
    show_emm(m, ~ Salt | Biochar, "Salt | Biochar")
    show_emm(m, ~ Biochar | Salt, "Biochar | Salt")
  }
  if (is_sig("Date"))         show_emm(m, ~ Salt,           "Salt")
  if (is_sig("Salt:Date"))      {
    show_emm(m, ~ Date | Salt, "Salt | Biochar")
    show_emm(m, ~ Salt | Date, "Biochar | Salt")
  }
  if (is_sig("Biochar:Date")) {
    show_emm(m, ~ Date | Biochar, "Salt | Biochar")
    show_emm(m, ~ Biochar | Date, "Biochar | Salt")
  }
  if(!any(sapply(c("Salt", "Biochar", "Salt:Biochar", "Salt:Date", "Biochar:Date", "Date", "Salt:Biochar:Date"), is_sig)))
    cat("\n(no term significant at p <", alpha, "-emmeans skipped)\n")
}

for(sp in names(humidity_models)){
  a<-anova(humidity_models[[sp]], type = 3)
  sig<- !is.na(a[["Pr(>F)"]]) & a[["Pr(>F)"]] < alpha
  if (any(sig)) {
    cat("\n--- ANOVA (Type III, Satterthwaite):", sp, "---\n")
    print(a[sig, ])
  }
}

#looking at residuals
pdf("humidity_residuals.pdf", width = 8.5, height = 11)
for (sp in names(humidity_models)) {
  m <- humidity_models[[sp]]
  d <- model.frame(m)
  d$fit  <- fitted(m)
  d$sres <- resid(m, scaled = TRUE)
  
  op <- par(mfrow = c(3, 2), oma = c(0, 0, 3, 0))
  plot(d$fit, d$sres, xlab = "Fitted", ylab = "Scaled residuals",
       main = "Residuals vs fitted"); abline(h = 0, lty = 2)
  qqnorm(d$sres, main = "Normal Q-Q"); qqline(d$sres)
  hist(d$sres, breaks = 20, main = "Residual histogram", xlab = "Scaled residuals")
  for (v in intersect(c("Salt", "Biochar", "Block"), names(d)))
    boxplot(sres ~ d[[v]], data = d, main = paste("Residuals by", v),
            xlab = v, ylab = "Scaled residuals")
  sw <- shapiro.test(d$sres)
  mtext(sprintf("%s  |  Shapiro-Wilk W = %.3f, p = %.3g", sp, sw$statistic, sw$p.value),
        outer = TRUE, font = 2)
  par(op)
}
dev.off()

###2.2 Conductivity per species ####

#set up
sp_list <- split(TDRpot_2025, droplevels(TDRpot_2025$Sp))
rhs<-"Salt*Biochar*Date"
conductivity_models<-list()
alpha<-0.1

#loop
for (sp in names(sp_list)){
  cat("n\n################################\n")
  cat("Species:", sp, "\n")
  cat("################################\n")
  
  sp_dat<-sp_list[[sp]]

  f <- as.formula(paste0("log(Conductivity_mS.cm) ~ Humidity_percent + ", rhs, "+(1|Block) +(1|ID)+(1|Block:Salt)+(1|Block:Date)+(1|Block:Biochar)"))
  m<-lmer(f, data = sp_dat, REML = TRUE)
  conductivity_models[[sp]]<-m
  a<-anova(m, type = 3)
  print(a)
  p<-setNames(a[["Pr(>F)"]], rownames(a))
  names(p)<-rownames(a)
  is_sig<-function(term) isTRUE(unname(p[term])<alpha)
  
  
  if (is_sig("Salt"))         show_emm(m, ~ Salt,           "Salt")
  if (is_sig("Biochar"))      show_emm(m, ~ Biochar,        "Biochar")
  if (is_sig("Salt:Biochar")) {
    show_emm(m, ~ Salt | Biochar, "Salt | Biochar")
    show_emm(m, ~ Biochar | Salt, "Biochar | Salt")
  }
  if (is_sig("Date"))         show_emm(m, ~ Salt,           "Salt")
  if (is_sig("Salt:Date"))      {
    show_emm(m, ~ Date | Salt, "Salt | Biochar")
    show_emm(m, ~ Salt | Date, "Biochar | Salt")
  }
  if (is_sig("Biochar:Date")) {
    show_emm(m, ~ Date | Biochar, "Salt | Biochar")
    show_emm(m, ~ Biochar | Date, "Biochar | Salt")
  }
  if(!any(sapply(c("Salt", "Biochar", "Salt:Biochar", "Salt:Date", "Biochar:Date", "Date", "Salt:Biochar:Date"), is_sig)))
    cat("\n(no term significant at p <", alpha, "-emmeans skipped)\n")
}

for(sp in names(conductivity_models)){
  a<-anova(conductivity_models[[sp]], type = 3)
  sig<- !is.na(a[["Pr(>F)"]]) & a[["Pr(>F)"]] < alpha
  if (any(sig)) {
    cat("\n--- ANOVA (Type III, Satterthwaite):", sp, "---\n")
    print(a[sig, ])
  }
}

#looking at residuals
pdf("conductivity_residuals.pdf", width = 8.5, height = 11)
for (sp in names(conductivity_models)) {
  m <- conductivity_models[[sp]]
  d <- model.frame(m)
  d$fit  <- fitted(m)
  d$sres <- resid(m, scaled = TRUE)
  
  op <- par(mfrow = c(3, 2), oma = c(0, 0, 3, 0))
  plot(d$fit, d$sres, xlab = "Fitted", ylab = "Scaled residuals",
       main = "Residuals vs fitted"); abline(h = 0, lty = 2)
  qqnorm(d$sres, main = "Normal Q-Q"); qqline(d$sres)
  hist(d$sres, breaks = 20, main = "Residual histogram", xlab = "Scaled residuals")
  for (v in intersect(c("Salt", "Biochar", "Block"), names(d)))
    boxplot(sres ~ d[[v]], data = d, main = paste("Residuals by", v),
            xlab = v, ylab = "Scaled residuals")
  sw <- shapiro.test(d$sres)
  mtext(sprintf("%s  |  Shapiro-Wilk W = %.3f, p = %.3g", sp, sw$statistic, sw$p.value),
        outer = TRUE, font = 2)
  par(op)
}
dev.off()


##3 Models-old: global version: Conductivity with Humidity as a cofactor####
###3.1 Humidity####
#testing if species is a significant part of model:
#
m_HumTDRp<-lmer(Humidity_percent ~ Salt*Biochar*Date*Sp+(1|ID)+(1|Block)+(1|Block:Salt)+(1|Block:Date)+(1|Block:Biochar)+(1|Block:Sp), data=TDRpot_2025, REML = TRUE)
plot(m_HumTDRp) #no transformation needed

Anova_Soil_Humidity<-anova(m_HumTDRp, type = 3)
Anova_Soil_Humidity
#species is significant therefore seperate by species


plot(residuals(m_HumTDRp))
qqnorm(ranef(m_HumTDRp)$Date_vis[,1]); qqline(ranef(m_HumTDRp)$Date_vis[,1])
qqnorm(ranef(m_HumTDRp)$Block[,1]); qqline(ranef(m_HumTDRp)$Block[,1])

#pairwise comparisons for the timeline model
salt_mtdrh<-emmeans(m_HumTDRp, pairwise~Salt, adjust="tukey", type="response")
Date_mtdrh<-emmeans(m_HumTDRp, pairwise~Date, adjust="tukey", type="response")
Salt_date_mtdrh<-emmeans(m_HumTDRp, pairwise~Salt|Date, adjust="tukey", type="response")
Biochar_date_mtdrh<-emmeans(m_HumTDRp, pairwise~Biochar|Date, adjust="tukey", type="response")


salt_mtdrh
Date_mtdrh
Salt_date_mtdrh
Biochar_date_mtdrh

###3.2_Conductivity####
#testing if species is a significant part of model:

m_ConTDRp<-lmer(log(Conductivity_mS.cm) ~Humidity_percent + Salt*Biochar*Date*Sp+(1|ID)+(1|Block)+(1|Block:Salt)+(1|Block:Date)+(1|Block:Biochar)+(1|Block:Sp),
                data = TDRpot_2025, REML = TRUE)
plot(m_ConTDRp) #no transformation needed

Anova_Soil_Conductivity<-anova(m_ConTDRp, type = 3)
Anova_Soil_Conductivity
#species is significant therefore seperate by species


plot(residuals(m_ConTDRp))
qqnorm(ranef(m_ConTDRp)$Sp[,1]); qqline(ranef(m_ConTDRp)$Sp[,1])
#qqnorm(ranef(m_ConTDRp)$Block[,1]); qqline(ranef(m_ConTDRp)$Block[,1]) #block caused model to be singular

#pairwise comparisons for the timeline model
salt_mtdrc<-emmeans(m_ConTDRp, pairwise~Salt, adjust="tukey", type="response")
Date_mtdrc<-emmeans(m_ConTDRp, pairwise~Date, adjust="tukey", type="response")
sp_mtdrc<-emmeans(m_ConTDRp, pairwise~Sp, adjust="tukey", type="response")
Salt_Date_mtdrc<-emmeans(m_ConTDRp, pairwise~Salt|Date, adjust="tukey", type="response")
#Sp_Salt_mtdrc<-emmeans(m_ConTDRp, pairwise~Sp|Salt, adjust="tukey", type="response")


salt_mtdrc
sp_mtdrc
Date_mtdrc
Salt_Date_mtdrc

#4. Plots####
####4.0 Visualizing raw data across studies####
TDRpot_2025$Date_vis <- as.Date(TDRpot_2025$Date)        
fertilization_date <- as.Date("2025-05-09") #can change ec because of added N P K.

#conductivity:
conduct_graph <- ggplot(TDRpot_2025,
                        aes(x = Date_vis, y = Conductivity_mS.cm, colour = Salt)) +
  geom_point(alpha = 0.2, size = 1) +
  geom_vline(xintercept = fert_date,
             linetype = "dashed", colour = "black", linewidth = 0.6) +
  annotate("text", x = fert_date, y = Inf, label = "Fertilizer added",
           angle = 90, vjust = -0.4, hjust = 1.1, size = 3) +
  labs(x = "Date", y = "Conductivity (mS/cm)", colour = "Salt") +
  theme_bw()

conduct_graph

#compared to Belanger
load(file.path("data", "cleaned", "TDRb_allyrs_cleaned.RData"))  
TDRb_2025<-TDRb_allyrs_cleaned |>
  filter(Year == 2025)|>
  mutate(Date = as.Date(Date_Vis))

trt_levelsb <- c("Open", "Partial", "Closed")
trt_colsb   <- c(Open = "#00BA38", Partial = "#619CFF", Closed = "#F8766D")

trt_levelsp <- c("None", "Low", "High")
trt_colsp   <- c("None" = "turquoise3", "Low" = "gold", "High" = "deeppink3")

# colour-blind friendly
#trt_colsp <- c("None" = "#1B9E77", "Low" = "#E6AB02", "High" = "#D95F04")

# sequential, light to dark (suits an increasing salt gradient)
#trt_colsp <- c("None" = "#9ECAE1", "Low" = "#4292C6", "High" = "#08306B")



library(ggnewscale)

conduct_study_comp <- ggplot() +
  geom_point(data = TDRpot_2025,
             aes(x = Date_vis, y = Conductivity_mS.cm, colour = Salt),
             alpha = 0.2, size = 1,
             position = position_jitter(width = 0.8, height = 0)) +
  scale_colour_manual(values = trt_colsp, breaks = trt_levelsp,
                      name = "Salinity (pots)",
                      guide = guide_legend(order = 1, override.aes = list(alpha = 1, size = 2))) +
  new_scale_colour() +
  geom_point(data = TDRb_2025,
             aes(x = Date, y = Conductivity, colour = Treatment),
             alpha = 0.6, size = 1.5, shape = 17,
             position = position_jitter(width = 0.8, height = 0)) +
  scale_colour_manual(values = trt_colsb, breaks = trt_levelsb,
                      name = "Inflow (field)",
                      guide = guide_legend(order = 2, override.aes = list(alpha = 1))) +
  geom_vline(xintercept = fert_date, linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = fert_date, y = Inf, label = "Fertilizer added",
           angle = 90, vjust = -0.4, hjust = 1.1, size = 3) +
  labs(x = "Date", y = "Conductivity (mS/cm)") +
  theme_bw()

conduct_study_comp

#humidity 
hum_graph <- ggplot(TDRpot_2025,
                    aes(x = Date_vis, y = Humidity_percent, colour = Salt)) +
  geom_point(alpha = 0.2, size = 1) +
  geom_vline(xintercept = fert_date,
             linetype = "dashed", colour = "black", linewidth = 0.6) +
  annotate("text", x = fert_date, y = Inf, label = "Fertilizer added",
           angle = 90, vjust = -0.4, hjust = 1.1, size = 3) +
  labs(x = "Date", y = "Conductivity (mS/cm)", colour = "Salt") +
  theme_bw()

hum_graph

plot(Humidity_percent~Date, data= TDRpot_2025)
hum_study_comp <- ggplot() +
  geom_point(data = TDRpot_2025,
             aes(x = Date_vis, y = Humidity_percent, colour = Salt),
             alpha = 0.2, size = 1,
             position = position_jitter(width = 0.8, height = 0)) +
  scale_colour_manual(values = trt_colsp, breaks = trt_levelsp,
                      name = "Salinity (pots)",
                      guide = guide_legend(order = 1, override.aes = list(alpha = 1, size = 2))) +
  new_scale_colour() +
  geom_point(data = TDRb_2025,
             aes(x = Date, y = Humidity, colour = Treatment),
             alpha = 0.6, size = 1.5, shape = 17,
             position = position_jitter(width = 0.8, height = 0)) +
  scale_colour_manual(values = trt_colsb, breaks = trt_levelsb,
                      name = "Inflow (field)",
                      guide = guide_legend(order = 2, override.aes = list(alpha = 1))) +
  geom_vline(xintercept = fert_date, linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = fert_date, y = Inf, label = "Fertilizer added",
           angle = 90, vjust = -0.4, hjust = 1.1, size = 3) +
  labs(x = "Date", y = "Conductivity (mS/cm)") +
  theme_bw()

hum_study_comp

###4.1 conductivity avg and per species geom-line ####

ggplot(TDRpot_2025, aes(Date_vis, Conductivity_mS.cm, colour = Salt, fill = Salt, shape = Biochar)) +
  geom_vline(xintercept = fert_date, linetype = "dashed") +
  geom_point(alpha = 0.25, size = 1,
             position = position_jitter(width = 0.8, height = 0)) +
  stat_summary(fun.data = mean_se, geom = "ribbon", alpha = 0.2, colour = NA) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
  scale_colour_manual(values = trt_colsp, breaks = trt_levelsp) +
  scale_fill_manual(values = trt_colsp, breaks = trt_levelsp) +
  scale_y_log10() +
  theme_bw()

ggplot(TDRpot_2025, aes(Date_vis, Conductivity_mS.cm, colour = Salt, fill = Salt, shape = Biochar)) +
  geom_vline(xintercept = fert_date, linetype = "dashed") +
  geom_point(alpha = 0.25, size = 1,
             position = position_jitter(width = 0.8, height = 0)) +
  facet_wrap(~Sp)+
  stat_summary(fun.data = mean_se, geom = "ribbon", alpha = 0.2, colour = NA) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
  scale_colour_manual(values = trt_colsp, breaks = trt_levelsp) +
  scale_fill_manual(values = trt_colsp, breaks = trt_levelsp) +
  scale_y_log10() +
  theme_bw()
###4.3 conductivity avg per species####
emm <- as.data.frame(emmeans(m_ConTDRp, ~ Salt | Sp|Biochar, type = "response"))
ggplot(emm, aes(Salt, response, colour = Salt, shape = Biochar)) +
  geom_pointrange(aes(ymin = lower.CL, ymax = upper.CL)) +
  facet_wrap(~ Sp, scales = "free_y") +
  scale_colour_manual(values = trt_colsp) +
  theme_bw()

### 4.4 humidity vs conductivity per species####
ggplot(TDRpot_2025, aes(Humidity_percent, Conductivity_mS.cm,
                        colour = Salt, shape = Biochar)) +
  geom_point(alpha = 0.5, size = 1.8) +
  facet_wrap(~ Biochar) +
  scale_colour_manual(values = trt_colsp, breaks = trt_levelsp) +
  scale_shape_manual(values = 0:2) +
  scale_y_log10() +
  labs(x = "Humidity (%)", y = "Conductivity (mS/cm)",
       colour = "Salt", shape = "Species") +
  theme_bw()

#4.5

spring_start <- 3 #"2025-03-01" # March
summer_start <- 6 #"2025-05-30"   # June
summer_end   <-9  #"2025-08-31"  # September

season_of <- function(d) {
  m <- month(d)
  case_when(m >= spring_start & m < summer_start ~ "Spring",
            m >= summer_start & m <= summer_end  ~ "Summer",
            TRUE ~ NA_character_)
}

# one common format: Group, Date, Conductivity
pots <- TDRpot_2025 |>
  transmute(Group = paste("Spring salinity -", as.character(Salt)),
            Date = as.Date(Date_vis), Cond = Conductivity_mS.cm)

field <- TDRb_2025 |>
  transmute(Group = "Field - Belanger",
            Date = as.Date(Date), Cond = Conductivity)

cond_tbl <- bind_rows(field, pots) |>
  mutate(Season = season_of(Date)) |>
  filter(!is.na(Season), !is.na(Cond)) |>
  group_by(Group, Season) |>
  summarise(avg = mean(Cond), min = min(Cond), max = max(Cond), n = n(),
            .groups = "drop")

summary_tbl <- cond_tbl |>
  mutate(avg = round(avg, 2),
         range = sprintf("%.2f to %.2f", min, max)) |>
  dplyr::select(Group, Season, avg, range) |>
  tidyr::pivot_wider(names_from = Season, values_from = c(avg, range),
                     names_glue = "{Season} {.value}") |>
  mutate(Group = factor(Group, levels = c("Field - Belanger", "Spring salinity - None",
                                          "Spring salinity - Low", "Spring salinity - High"))) |>
  arrange(Group) |>
  dplyr::select(Group, `Spring avg`, `Spring range`, `Summer avg`, `Summer range`)

summary_tbl
print(summary_tbl)


#5.excel####
library(openxlsx)

alpha      <- 0.1
skip_terms <- c("Humidity_percent", "Date_f")   # covariates / nuisance terms: no post-hoc

# ---- models: one lmer per species per response (built in section 2) ------------
# name = response label; each element is a list of models named by species
responses <- list(
  "Humidity"           = humidity_models,
  "Conductivity (log)" = conductivity_models
)
resp_short <- c("Humidity" = "Hum", "Conductivity (log)" = "Cond")  # used in sheet names

# ---- helpers ------------------------------------------------------------------
get_anova <- function(m) {
  a <- as.data.frame(anova(m, type = 3))
  data.frame(Term = rownames(a), NumDF = a$NumDF, DenDF = a$DenDF,
             F = a[["F value"]], p = a[["Pr(>F)"]], row.names = NULL)
}

# emmeans specs for a term (no Sp any more: models are fitted within species)
specs_for_term <- function(term) {
  v <- strsplit(term, ":", fixed = TRUE)[[1]]
  if (length(v) == 1) return(paste("~", v))
  if (length(v) == 2) return(c(paste("~", v[1], "|", v[2]), paste("~", v[2], "|", v[1])))
  paste("~", v[1], "|", paste(v[-1], collapse = " * "))
}

# contrasts -> tidy table with a direction column
tidy_con <- function(con, label) {
  df   <- as.data.frame(summary(con, type = "response"))   # ratios if the model has log(y)
  vcol <- intersect(c("ratio", "estimate"), names(df))[1]
  std  <- c("contrast", "estimate", "ratio", "SE", "df", "t.ratio", "z.ratio",
            "p.value", "lower.CL", "upper.CL", "null")
  by_cols <- setdiff(names(df), std)
  val   <- df[[vcol]]
  parts <- strsplit(gsub("[()]", "", as.character(df$contrast)), " [-/] ")
  dir <- mapply(function(p, v) {
    if (length(p) != 2 || is.na(v)) return(NA_character_)
    up <- if (vcol == "ratio") v > 1 else v > 0
    if (up) paste(p[1], ">", p[2]) else paste(p[2], ">", p[1])
  }, parts, val, USE.NAMES = FALSE)
  cont <- as.character(df$contrast)
  if (length(by_cols)) {
    by_txt <- apply(df[by_cols], 1, function(r)
      paste(paste(by_cols, trimws(r), sep = "="), collapse = ", "))
    cont <- paste0(cont, "  [", by_txt, "]")
  }
  data.frame(Comparison = label, Contrast = cont, Estimate = val,
             SE = df$SE, Direction = dir, p = df$p.value)
}

posthoc_term <- function(m, term) {
  do.call(rbind, lapply(specs_for_term(term), function(s)
    tidy_con(pairs(emmeans(m, as.formula(s)), adjust = "tukey"),
             sub("^~\\s*", "", s))))
}

model_info <- function(m) {
  vc <- as.data.frame(VarCorr(m))
  list(
    head = data.frame(
      Item  = c("Formula", "Observations", "Singular fit"),
      Value = c(paste(deparse(formula(m), width.cutoff = 500), collapse = " "),
                nobs(m), ifelse(isSingular(m), "YES", "no"))),
    vc = data.frame(Random_effect = vc$grp, Variance = vc$vcov, SD = vc$sdcor))
}

# ---- collect results (species outer, response inner) --------------------------
all_sp  <- unique(unlist(lapply(responses, names)))
entries <- list()
for (sp in all_sp) for (resp in names(responses)) {
  m <- responses[[resp]][[sp]]
  if (!is.null(m)) entries[[length(entries) + 1]] <- list(sp = sp, resp = resp, model = m)
}

collect <- lapply(seq_along(entries), function(i) {
  e  <- entries[[i]]
  m  <- e$model
  an <- get_anova(m)
  mf <- model.frame(m)
  sig_terms <- an$Term[!is.na(an$p) & an$p < alpha]
  keep <- vapply(strsplit(sig_terms, ":", fixed = TRUE), function(v)
    !any(v %in% skip_terms) &&
      !any(vapply(mf[intersect(v, names(mf))], is.numeric, logical(1))), logical(1))
  ph <- do.call(rbind, lapply(sig_terms[keep], function(t) {
    r <- tryCatch(posthoc_term(m, t), error = function(err) NULL)
    if (is.null(r)) return(NULL)
    cbind(Term = t, ANOVA_p = an$p[an$Term == t], r)
  }))
  if (!is.null(ph)) ph <- ph[!is.na(ph$p) & ph$p < alpha, , drop = FALSE]
  if (!is.null(ph) && nrow(ph) == 0) ph <- NULL
  list(sp = e$sp, resp = e$resp,
       anova = an, posthoc = ph, info = model_info(m))
})

# ---- write workbook -----------------------------------------------------------
wb   <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "bottom")
s05  <- createStyle(textDecoration = "bold", fgFill = "#FFE699")   # p < 0.05
s10  <- createStyle(fgFill = "#FFF2CC")                            # 0.05 <= p < 0.1
pfmt <- createStyle(numFmt = "0.000000000")
ttl  <- createStyle(textDecoration = "bold", fontSize = 12)
warn <- createStyle(fontColour = "#C00000", textDecoration = "bold")

write_tbl <- function(sheet, df, row) {
  df <- as.data.frame(df)
  num <- setdiff(names(df)[sapply(df, is.numeric)], c("p", "ANOVA_p"))
  for (cn in num) df[[cn]] <- round(df[[cn]], 4)
  writeData(wb, sheet, df, startRow = row, headerStyle = hdr)
  pc <- which(names(df) %in% c("p", "ANOVA_p"))
  if (length(pc))
    addStyle(wb, sheet, pfmt, rows = row + seq_len(nrow(df)), cols = pc,
             gridExpand = TRUE, stack = TRUE)
  if ("p" %in% names(df)) {
    r10 <- which(!is.na(df$p) & df$p >= 0.05 & df$p < 0.1)
    r05 <- which(!is.na(df$p) & df$p < 0.05)
    if (length(r10)) addStyle(wb, sheet, s10, rows = row + r10, cols = seq_along(df),
                              gridExpand = TRUE, stack = TRUE)
    if (length(r05)) addStyle(wb, sheet, s05, rows = row + r05, cols = seq_along(df),
                              gridExpand = TRUE, stack = TRUE)
  }
  row + nrow(df) + 2
}

# Summary sheet (all species and responses, with Species / Response columns)
addWorksheet(wb, "Summary")
writeData(wb, "Summary", paste0("TDR pots, per species: significant model terms (p < ", alpha,
                                "), Type III F-tests, Satterthwaite df"), startRow = 1)
addStyle(wb, "Summary", ttl, rows = 1, cols = 1)
sumtab <- do.call(rbind, lapply(collect, function(x) {
  a <- x$anova; a <- a[!is.na(a$p) & a$p < alpha, , drop = FALSE]
  if (nrow(a)) cbind(Species = x$sp, Response = x$resp, a)
}))
row <- 3
if (is.null(sumtab)) {
  writeData(wb, "Summary", "No term significant in any model.", startRow = row); row <- row + 2
} else row <- write_tbl("Summary", sumtab, row)
singular <- unlist(lapply(collect, function(x)
  if (x$info$head$Value[3] == "YES") paste0(x$sp, " (", x$resp, ")")))
if (length(singular)) {
  writeData(wb, "Summary", paste("Singular fit (a random-effect variance is ~0; p-values may be slightly unreliable):",
                                 paste(singular, collapse = ", ")), startRow = row)
  addStyle(wb, "Summary", warn, rows = row, cols = 1); row <- row + 2
}
writeData(wb, "Summary", c(
  "Each species was analysed with its own model (one sheet per species x response).",
  "Bold yellow rows: p < 0.05; light yellow: p < 0.1.",
  "Contrasts: Tukey-adjusted within each 'by' group; only contrasts with p < alpha are listed.",
  "Direction: first level > second level (from the sign / ratio of the estimate).",
  "Log-conductivity model: estimates are ratios on the original scale (> 1 means the first level is higher); humidity model: differences.",
  "Conductivity means are averaged over the other factors and evaluated at the mean Humidity_percent."),
  startRow = row, colNames = FALSE)
setColWidths(wb, "Summary", cols = 1:8, widths = c(18, 22, 24, 10, 10, 10, 14, 14))

# Sig_contrasts sheet (all species and models stacked)
addWorksheet(wb, "Sig_contrasts")
allph <- do.call(rbind, lapply(collect, function(x)
  if (!is.null(x$posthoc)) cbind(Species = x$sp, Response = x$resp, x$posthoc)))
if (is.null(allph)) writeData(wb, "Sig_contrasts", "No significant Tukey contrasts.") else
  write_tbl("Sig_contrasts", allph, 1)
setColWidths(wb, "Sig_contrasts", cols = 1:10, widths = c(18, 20, 20, 12, 24, 44, 12, 12, 18, 14))

# one sheet per response, species stacked one under the other
sp_banner <- createStyle(textDecoration = "bold", fontSize = 14, fgFill = "#C6E0B4")
for (resp in names(responses)) {
  sh <- substr(gsub("[][/\\\\?*:]", "_", resp), 1, 31)
  addWorksheet(wb, sh)
  row <- 1
  for (x in Filter(function(z) z$resp == resp, collect)) {
    # species banner
    writeData(wb, sh, paste0("SPECIES: ", x$sp), startRow = row)
    addStyle(wb, sh, sp_banner, rows = row, cols = 1:8, gridExpand = TRUE)
    row <- row + 2
    
    writeData(wb, sh, paste0(resp, ": ANOVA (Type III, Satterthwaite)"), startRow = row)
    addStyle(wb, sh, ttl, rows = row, cols = 1)
    row <- write_tbl(sh, x$anova, row + 1)
    
    writeData(wb, sh, "Model", startRow = row); addStyle(wb, sh, ttl, rows = row, cols = 1)
    row <- write_tbl(sh, x$info$head, row + 1) - 1
    row <- write_tbl(sh, x$info$vc, row + 1)
    if (x$info$head$Value[3] == "YES") {
      writeData(wb, sh, "Singular fit: at least one random-effect variance is ~0. Consider simplifying the random terms.",
                startRow = row - 1)
      addStyle(wb, sh, warn, rows = row - 1, cols = 1); row <- row + 1
    }
    
    writeData(wb, sh, paste0("Tukey-adjusted contrasts for significant terms (p < ", alpha, ")"), startRow = row)
    addStyle(wb, sh, ttl, rows = row, cols = 1)
    if (is.null(x$posthoc)) {
      writeData(wb, sh, "No significant contrasts (or the significant terms are covariates).", startRow = row + 1)
      row <- row + 4
    } else row <- write_tbl(sh, x$posthoc, row + 1) + 2
  }
  setColWidths(wb, sh, cols = 1:8, widths = c(28, 14, 24, 44, 12, 12, 18, 16))
}

saveWorkbook(wb, file.path(table_dir, "TDR_pots_model_summary_per_species.xlsx"), overwrite = TRUE)