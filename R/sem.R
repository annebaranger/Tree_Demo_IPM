library(targets)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lme4)
library(glmmTMB)
library(semEff)


tar_load(performance)
# performance<-readRDS("target_run_sandy/performance")
# load("target_run_sandy/species.combination.sandy.RData")
species.combination<- tar_read(species.combination) |>  #species.combination |> 
  dplyr::select(species,clim_id,species_combination,n_species,
                n,is.sim,is.sp,prop,prop_all) #



mean_pca<-tar_read(climate.cat)$FUNDIV_plotcat %>%  #readRDS("target_run_sandy/climate.cat")
  group_by(species) |> 
  mutate(pca1_opt=mean(pca1)) |> 
  group_by(species,pca1_opt,clim_id) %>% 
  summarise(pca1=mean(pca1),pca2=mean(pca2)) %>% 
  ungroup() %>% 
  group_by(species) %>% 
  mutate(pca_sc=as.numeric(scale(pca1)),
         dist_pca1=abs(pca1-pca1_opt)) |> #/(max(pca1)-min(pca1))
  ungroup()

mean_pca |> ggplot(aes(dist_pca1,species))+geom_boxplot()

performance_mod<-performance |> 
  # filter(gsub(" ","_",species)!=species_combination) |> 
  left_join(mean_pca, by=c("species","clim_id")) |> 
  left_join(species.combination,by=c("species","clim_id","species_combination")) |>
  dplyr::select(species,clim_id,species_combination,excluded,competexcluded,smallcombi,metric,
                metric_val,ba_target,ba_partner,pca1,pca1_opt,dist_pca1,prop_all ) |> #
  filter(metric%in%c("resilience","ba_dif","BA_100","inv_50")) |> 
  group_by(species,clim_id,species_combination) |> 
  arrange(species,clim_id,species_combination,metric) |> 
  mutate(ba_partner=case_when(metric%in%c("BA_100","inv_50")~ba_partner[2],
                                 TRUE~ba_partner),
         ba_target=case_when(metric%in%c("BA_100","inv_50")~ba_target[2],
                              TRUE~ba_target),
         metric_val=case_when(metric=="resilience"~log(metric_val*ba_target),
                              TRUE~metric_val)) |> 
  ungroup() |> 
  group_by(metric) |> #
  mutate(metric_val=as.numeric(scale(metric_val))) |>
  ungroup() |> 
  pivot_wider(names_from="metric",
              values_from = "metric_val") |> 
  mutate(pca1_2=as.numeric(scale(pca1^2)),
         pca1=as.numeric(scale(pca1)),
         #dist_pca1=as.numeric(scale(dist_pca1)),
         rel_ba=as.numeric(scale(case_when(excluded=="excluded"~1,
                          TRUE~ba_partner/(ba_partner+ba_target)))),
         ba_partner=as.numeric(scale(ba_partner)),
         ba_target=as.numeric(scale(ba_target))
         ) |> 
  filter(gsub(" ","_",species)!=species_combination)
  # filter(species%in%c("Abies alba","Carpinus betulus","Fagus sylvatica","Quercus ilex","Picea abies","Quercus robur"))
# performance_mod$rel_ba<-(performance_mod$rel_ba * (dim(performance_mod)[1] - 1) + 0.5) / dim(performance_mod)[1]


## plots of species exclusion by compet ####
tar_load(species.list.ipm)
performance_mod |> 
  mutate(species_combination=strsplit(species_combination,"\\.")) |> 
  unnest(species_combination) |> 
  mutate(pres=1) |> 
  pivot_wider(names_from = species_combination,
              values_from = pres) |>
  group_by(species, clim_id) |> 
  summarise(across(species.list.ipm,
                sum,
                na.rm=TRUE)) |> 
  pivot_longer(cols=species.list.ipm,
               names_to="species_partner",
               values_to = "count_pre") |> 
  ungroup()->pre_equil

performance_mod |> 
  rowwise() |> 
  mutate(species_combination=gsub(paste0(competexcluded),"",species_combination)) |> 
  mutate(species_combination=strsplit(species_combination,"\\.")) |> 
  unnest(species_combination) |> 
  mutate(pres=1) |> 
  pivot_wider(names_from = species_combination,
              values_from = pres) |>
  group_by(species, clim_id) |> 
  summarise(across(species.list.ipm,
                   sum,
                   na.rm=TRUE)) |> 
  pivot_longer(cols=species.list.ipm,
               names_to="species_partner",
               values_to = "count_post") |> 
  ungroup()->post_equil

pre_equil |> 
  left_join(post_equil) |>
  mutate(ratio_count=count_post/count_pre,
         ratio_count=case_when(is.nan(ratio_count)~NA,
                               TRUE~ratio_count)) |>
  group_by(species,species_partner) |> 
  summarise(ratio_mean=mean(ratio_count,na.rm=TRUE),
            ratio_mean=case_when(is.nan(ratio_mean)~NA,
                                 ratio_mean==0~0.05,
                                  TRUE~ratio_mean)) |> 
  ggplot(aes(ratio_mean,species_partner))+
  geom_col()+
  facet_wrap(~species)


## plots of compet/climat ####

## effect of climate on realtive basal area of competitors
#' @description
#' rel_ba is not scaled by species, thus the plot explore
#' how the proportion of competitors varies overall, it catches the effect of climate 
#' on the changes in competitors composition
#' @return higher rel_ba in intermediate climates, probably because high intersection of
#' species distributions

performance_mod |> 
  # filter(excluded=="notExcluded") |>
  # filter(smallcombi%in%c(NA,'absent')) |>
  mutate(pca_cat=cut(pca1,breaks = 15),
         pca_cat_mid = as.character(cut(
           pca1,
           breaks = 15,
           labels = as.character((head(seq(min(pca1, na.rm = TRUE), 
                                           max(pca1, na.rm = TRUE), 
                                           length.out = 16), -1) + 
                                    tail(seq(min(pca1, na.rm = TRUE), 
                                             max(pca1, na.rm = TRUE), 
                                             length.out = 16), -1)) / 2))
         )) |> 
  ggplot()+
  geom_boxplot(aes(as.numeric(pca_cat_mid),rel_ba,group=pca_cat),
               outlier.colour = NA,
               width=7)+
  geom_point(aes(pca1,rel_ba),color="lightgrey")+
  geom_smooth(aes(pca1,rel_ba),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Relative basal area of competitors")



## effect of climate on basal area of competitors
#' @description
#' ba_partner is not scaled by species, thus the plot explore
#' how the proportion of competitors varies overall, it catches the effect of climate 
#' on the changes in competitors composition
#' @return higher rel_ba in intermediate climates, probably because high intersection of
#' species distributions

performance_mod |> 
  # filter(excluded=="notExcluded") |>
  # filter(smallcombi%in%c(NA,'absent')) |>
  mutate(pca_cat=cut(dist_pca1,breaks = 15),
         pca_cat_mid = as.character(cut(
           dist_pca1,
           breaks = 15,
           labels = as.character((head(seq(min(dist_pca1, na.rm = TRUE), 
                                           max(dist_pca1, na.rm = TRUE), 
                                           length.out = 16), -1) + 
                                    tail(seq(min(dist_pca1, na.rm = TRUE), 
                                             max(dist_pca1, na.rm = TRUE), 
                                             length.out = 16), -1)) / 2))
         )) |> 
  ggplot()+
  geom_boxplot(aes(as.numeric(pca_cat_mid),ba_partner,group=pca_cat),
               outlier.colour = NA)+
  geom_point(aes(dist_pca1,ba_partner),color="lightgrey")+
  geom_smooth(aes(dist_pca1,ba_partner),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Basal area of competitors")

performance_mod |> 
  # filter(excluded=="notExcluded") |>
  # filter(smallcombi%in%c(NA,'absent')) |>
  mutate(pca_cat=cut(dist_pca1,breaks = 15),
         pca_cat_mid = as.character(cut(
           dist_pca1,
           breaks = 15,
           labels = as.character((head(seq(min(dist_pca1, na.rm = TRUE), 
                                           max(dist_pca1, na.rm = TRUE), 
                                           length.out = 16), -1) + 
                                    tail(seq(min(dist_pca1, na.rm = TRUE), 
                                             max(dist_pca1, na.rm = TRUE), 
                                             length.out = 16), -1)) / 2))
         )) |> 
  ggplot()+
  geom_boxplot(aes(as.numeric(pca_cat_mid),ba_partner,group=pca_cat),
               outlier.colour = NA)+
  geom_point(aes(dist_pca1,ba_partner),color="lightgrey")+
  geom_smooth(aes(dist_pca1,ba_partner),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Basal area of competitors")

## check distributions ####
logit <- function(x) log(x / (1 - x)) 
performance_mod |> 
  filter(smallcombi%in%c(NA,'absent')) |>
  ggplot(aes(logit(rel_ba)))+geom_density()

fit<-glmmTMB(rel_ba~pca1+I(pca1^2),
    data=performance_mod,
    family = beta_family(link="logit"))
sim_res <- DHARMa::simulateResiduals(fit)
plot(sim_res)


performance_mod |> 
  # filter(gsub(" ","_",species)!=species_combination) |> 
  # filter(smallcombi%in%c(NA,'absent')) |>
  ggplot(aes(ba_partner))+geom_density()

fit<-glmmTMB(ba_partner~pca1+I(pca1^2),
             data=performance_mod)
sim_res <- DHARMa::simulateResiduals(fit)
plot(sim_res)


## plots ####
#%%%%%%%%%%%%
performance_mod |>
  # filter(gsub(" ","_",species)!=species_combination) |> 
  # filter(excluded=="notExcluded") |> 
  ggplot(aes(dist_pca1,ba_partner,color=log(prop_all)))+
  geom_point()+
  geom_smooth(se=FALSE)+
  facet_wrap(~species)

performance_mod |>
  filter(metric=="ba_dif") |>
  ggplot(aes(pca1,ba_partner,color=log(prop_all)))+
  geom_point()+
  geom_smooth(se=FALSE)


performance_mod |> 
  filter(metric=="resilience") |> 
  ggplot(aes(clim_id,prop_all))+
  geom_point()+
  facet_wrap(~species)


## model ####
#%%%%%%%%%%%%
library(piecewiseSEM)

# one metric, no rd effect
mod_sem = list(
  lm(ba_partner~pca1+dist_pca1,
          data=performance_mod),
  lm(rel_ba~pca1+dist_pca1,
          data=performance_mod),
  lm(ba_target ~  pca1 + dist_pca1 + ba_partner + rel_ba,
       data=performance_mod))


plot.psem(
  as.psem(mod_sem),
  node_attrs = data.frame(shape = "rectangle", color = "black", fillcolor = "grey"),
  layout = "tree"
)

# one metric,  wieght
mod_sem = list(
  # lm(ba_partner~pca1+pca1_2,
  #      weights = prop_all,
  #      data=performance_mod),
  lm(ba_partner~pca1+pca1_2,
       weights = prop_all,
       data=performance_mod),
  lm(ba_target ~pca1 + pca1_2 + ba_partner,
       data=performance_mod))


piecewiseSEM::plot.psem(
  piecewiseSEM::as.psem(mod_sem),
  node_attrs = data.frame(shape = "rectangle", color = "black", fillcolor = "grey"),
  layout = "tree"
)


# one metric,  rd effect
mod_sem = list(
  lmer(ba_partner~(1|species)+pca1+pca1_2,
     data=performance_mod),
  lmer(rel_ba~(1|species)+pca1+pca1_2,
     data=performance_mod),
  lmer(ba_target ~(1|species)+  pca1 + pca1_2 + ba_partner + rel_ba,
     data=performance_mod))


piecewiseSEM:::plot.psem(
  piecewiseSEM::as.psem(mod_sem),
  node_attrs = data.frame(shape = "rectangle", color = "black", fillcolor = "grey"),
  layout = "tree"
)

## several vars together
mod_sem = list(
  lm(ba_partner~pca1+pca1_2,
     weights = prop_all,
     data=performance_mod),
  # lm(rel_ba~pca1+pca1_2,
  #    data=performance_mod),
  lm(ba_target ~  pca1 + pca1_2 + ba_partner,
     weights = prop_all,
     data=performance_mod),
  lm(inv_50 ~  pca1 + pca1_2 + ba_partner,
     weights = prop_all,
     data=performance_mod),
  lm(resilience ~  pca1 + pca1_2 + ba_partner,
     weights = prop_all,
     data=performance_mod))

# Convert to psem
psem_model <-piecewiseSEM::as.psem(mod_sem)

# Extract coefficients
coefs <- coefs(psem_model)

piecewiseSEM:::plot.psem(
  psem_model,
  node_attrs = data.frame(shape = "rectangle", color = "black", fillcolor = "grey"),
  layout = "tree"
)

# Create nodes
nodes <- data.frame(
  name = unique(c(coefs$Predictor, coefs$Response)),
  x = c(2, 4, 3, 1, 3, 5),  # Adjust x positions as needed
  y = c(3, 3, 2, 1, 1, 1)   # Adjust y positions as needed
)

# Create edges
edges <- coefs %>%
  select(from = Predictor, to = Response, estimate = Estimate) %>%
  mutate(curvature = 0.1) |>   # Set curvature for arrows
  left_join(nodes,by=c("from"="name")) |> 
  left_join(nodes,by=c("to"="name"))


ggplot() +
  geom_text(
    data = nodes,
    aes(
      x = x,
      y = y,
      label = name
    ),
    color = "blue",
    size = 3
  ) +
  # Draw arrows (edges)
  geom_segment(
    data = edges,
    aes(
      x = x.x,
      y = y.x,
      xend = x.y,
      yend = y.y,
    ),
    arrow = arrow(length = unit(0.03, "npc")),
    color = "black"
  ) +
  # Add coefficient labels to the arrows
  geom_text(
    data = edges,
    aes(
      x = (nodes$x[match(from, nodes$name)] + nodes$x[match(to, nodes$name)]) / 2,
      y = (nodes$y[match(from, nodes$name)] + nodes$y[match(to, nodes$name)]) / 2,
      label = round(estimate, 2)
    ),
    color = "blue",
    size = 3
  ) +
  # Draw nodes (variables)
  geom_rect(
    data = nodes,
    aes(
      xmin = x - 0.1, xmax = x + 0.1,
      ymin = y - 0.05, ymax = y + 0.05
    ),
    fill = "lightblue"
  ) +
  geom_text(
    data = nodes,
    aes(
      x = x, y = y, label = name
    ),
    color = "black",
    size = 4
  ) +
  theme_minimal() +
  labs(title = "Structural Equation Model", x = NULL, y = NULL)



## several vars together, using lavaan
library(lavaan)

# Define the SEM model
mod_sem_lavaan <- "
  # Regressions
  ba_partner ~ pca1 + pca1_2
  rel_ba ~ pca1 + pca1_2
  inv_50 ~ pca1 + pca1_2 + ba_partner + rel_ba
  resilience ~ pca1 + pca1_2 + ba_partner + rel_ba
  ba_target ~ pca1 + pca1_2 + ba_partner + rel_ba
  
  # Covariances (if required)
  ba_target ~~ inv_50 + resilience
  inv_50 ~~ resilience
  
  # latent var
  # performance =~ba_target + resilience + inv_50
"

# Fit the model using lavaan
fit <- sem(mod_sem_lavaan, data = performance_mod)

# Summarize the results
summary(fit, fit.measures = TRUE, standardized = FALSE)

# Plot the model (optional, using semPlot package)
library(semPlot)
semPaths(fit, whatLabels = "std", layout = "tree", edge.label.cex = 0.8)

library(lavaanPlot)
lavaanPlot(model = fit,
           node_options = list(shape = "box",
                               fontname = "Helvetica"),
           edge_options = list(color = "grey"), 
           coef=T, sig = .05,
           stand=TRUE,
           covs=TRUE,
           stars="regress")

lavaanPlot2(fit, include = "covs",
            graph_options = list(label = "my first graph with signficance stars"),
            node_options = list( fontname = "Helvetica"),
            edge_options = list(color = "grey"),
            stars = c("latent"),
            coef_labels = TRUE)


n_opts <- formatting(list(shape = "polygon", sides = "6", color = "orange"), list(shape = "polygon", sides = "8",color = "blue"), type = "node")
e_opts <- formatting(list(color = "orange"),list(color = "red", penwidth = 6), list(color = "blue"), type = "edge")
lavaanPlot2(fit, include = "all",
            graph_options = list(label = "my first graph with signficance stars"),
            node_options = n_opts,
            edge_options = e_opts,
            stars = c("latent"),
            coef_labels = TRUE)

### comp GK
tar_load(c(invasion_metric_2,invasion_metric_2.2))
data.frame(sp=invasion_metric_2$species,
           sim_1=invasion_metric_2$inv_50,
           sim_2=invasion_metric_2.2$inv_50) |> 
  ggplot(aes(sim_1,sim_2,color=sp))+
  geom_point()
