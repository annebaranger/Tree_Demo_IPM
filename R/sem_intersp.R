library(targets)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lme4)
library(glmmTMB)
library(semEff)

# get data 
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

performance_mod <- performance |> 
  # filter(gsub(" ","_",species)!=species_combination) |> 
  left_join(mean_pca, by=c("species","clim_id")) |> 
  left_join(species.combination,by=c("species","clim_id","species_combination")) |>
  dplyr::select(species,clim_id,species_combination,excluded,competexcluded,smallcombi,
                metric,metric_val,ba_target,ba_partner,pca1,pca1_opt,dist_pca1,prop_all ) |> 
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
  group_by(metric) |> 
  mutate(metric_val=as.numeric(scale(metric_val))) |>
  ungroup() |> 
  pivot_wider(names_from="metric",
              values_from = "metric_val") |> 
  mutate(pca1_2=as.numeric(scale(pca1^2)),
         pca1=as.numeric(scale(pca1)),
         # dist_pca1=as.numeric(scale(dist_pca1)),
         rel_ba=as.numeric(scale(case_when(excluded=="excluded"~1,
                                           TRUE~ba_partner/(ba_partner+ba_target)))),
         ba_partner=as.numeric(scale(ba_partner)),
         ba_target=as.numeric(scale(ba_target))
  ) |> 
  # filter(!is.na(resilience)) |> 
  dplyr::select(species,species_combination,clim_id,pca1,pca1_2,prop_all,ba_target,inv_50,resilience,ba_partner)
# |> 
# filter(gsub(" ","_",species)!=species_combination)
# filter(species%in%c("Abies alba","Carpinus betulus","Fagus sylvatica","Quercus ilex","Picea abies","Quercus robur"))
# performance_mod$rel_ba<-(performance_mod$rel_ba * (dim(performance_mod)[1] - 1) + 0.5) / dim(performance_mod)[1]


## plot

## effect of climate on basal area of competitors
#' @description
#' rel_ba is not scaled by species, thus the plot explore
#' how the proportion of competitors varies overall, it catches the effect of climate 
#' on the changes in competitors composition
#' @return higher rel_ba in intermediate climates, probably because high intersection of
#' species distributions
tar_load(c(sem_intersp,out_sem_intersp))

t<-as.data.frame(out_sem_intersp$eff.in$`Bootstrapped Effects`$ba.partner$Total) |> 
  mutate(iter=row_number()) |> 
  crossing(pca1_val=seq(min(performance_mod$pca1),max(performance_mod$pca1),length.out=1000)) |>
  mutate(pred_ba=`(Intercept)`+pca1*pca1_val+pca1.2*pca1_val^2) |> 
  group_by(pca1_val) |> 
  summarise(mean=mean(pred_ba),
            q05=quantile(pred_ba,probs=0.05)[[1]],
            q95=quantile(pred_ba,probs=0.95)) |> 
  ungroup() |> 
  filter(mean>min(performance_mod$ba_partner)-0.5) |> 
  filter(mean<max(performance_mod$ba_partner)+0.5) 

performance_mod |> 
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
  geom_boxplot(aes(as.numeric(pca_cat_mid),ba_partner,group=pca_cat),
               outlier.colour = NA,
               width=7)+
  geom_point(aes(pca1,ba_partner),color="lightgrey")+
  geom_ribbon(data=t,aes(x=pca1_val,ymin=q05,ymax=q95),fill="grey")+
  # geom_smooth(aes(pca1,ba_partner),color="black",
  #             method="gam")+
  geom_line(data=t,aes(pca1_val,mean),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Basal area of competitor")



## effect of climate on resilience
#' @description
#' rel_ba is not scaled by species, thus the plot explore
#' how the proportion of competitors varies overall, it catches the effect of climate 
#' on the changes in competitors composition
#' @return higher rel_ba in intermediate climates, probably because high intersection of
#' species distributions
tar_load(c(sem_intersp,out_sem_intersp))

t<-as.data.frame(out_sem_intersp$eff.in$`Bootstrapped Effects`$resilience$Total) |> 
  mutate(iter=row_number()) |> 
  crossing(pca1_val=seq(min(performance_mod$pca1),max(performance_mod$pca1),length.out=1000)) |>
  mutate(pred_res=`(Intercept)`+pca1*pca1_val+pca1.2*pca1_val^2) |> 
  group_by(pca1_val) |> 
  summarise(mean=mean(pred_res),
            q05=quantile(pred_res,probs=0.05)[[1]],
            q95=quantile(pred_res,probs=0.95)) |> 
  ungroup() 
performance_mod |> 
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
  geom_boxplot(aes(as.numeric(pca_cat_mid),resilience,group=pca_cat),
               outlier.colour = NA,
               width=7)+
  geom_point(aes(pca1,resilience),color="lightgrey")+
  geom_ribbon(data=t,aes(x=pca1_val,ymin=q05,ymax=q95),fill="grey")+
  # geom_smooth(aes(pca1,ba_partner),color="black",
  #             method="gam")+
  geom_line(data=t,aes(pca1_val,mean),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Resilience")


## effect of climate on resilience
#' @description
#' rel_ba is not scaled by species, thus the plot explore
#' how the proportion of competitors varies overall, it catches the effect of climate 
#' on the changes in competitors composition
#' @return higher rel_ba in intermediate climates, probably because high intersection of
#' species distributions
tar_load(c(sem_intersp,out_sem_intersp))

t<-as.data.frame(out_sem_intersp$eff.in$`Bootstrapped Effects`$inv.50$Total) |> 
  mutate(iter=row_number()) |> 
  crossing(pca1_val=seq(min(performance_mod$pca1),max(performance_mod$pca1),length.out=1000)) |>
  mutate(pred_inv=`(Intercept)`+pca1*pca1_val+pca1.2*pca1_val^2) |> 
  group_by(pca1_val) |> 
  summarise(mean=mean(pred_inv),
            q05=quantile(pred_inv,probs=0.05)[[1]],
            q95=quantile(pred_inv,probs=0.95)) |> 
  ungroup() 
performance_mod |> 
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
  geom_boxplot(aes(as.numeric(pca_cat_mid),inv_50,group=pca_cat),
               outlier.colour = NA,
               width=7)+
  geom_point(aes(pca1,inv_50),color="lightgrey")+
  geom_ribbon(data=t,aes(x=pca1_val,ymin=q05,ymax=q95),fill="grey")+
  # geom_smooth(aes(pca1,ba_partner),color="black",
  #             method="gam")+
  geom_line(data=t,aes(pca1_val,mean),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Invasion")



## effect of climate on equilibrium
#' @description
#' rel_ba is not scaled by species, thus the plot explore
#' how the proportion of competitors varies overall, it catches the effect of climate 
#' on the changes in competitors composition
#' @return higher rel_ba in intermediate climates, probably because high intersection of
#' species distributions
tar_load(c(sem_intersp,out_sem_intersp))

t<-as.data.frame(out_sem_intersp$eff.in$`Bootstrapped Effects`$ba.target$Total) |> 
  mutate(iter=row_number()) |> 
  crossing(pca1_val=seq(min(performance_mod$pca1),max(performance_mod$pca1),length.out=1000)) |>
  mutate(pred_ab=`(Intercept)`+pca1*pca1_val+pca1.2*pca1_val^2) |> 
  group_by(pca1_val) |> 
  summarise(mean=mean(pred_ab),
            q05=quantile(pred_ab,probs=0.05)[[1]],
            q95=quantile(pred_ab,probs=0.95)) |> 
  ungroup() 
performance_mod |> 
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
  geom_boxplot(aes(as.numeric(pca_cat_mid),ba_target,group=pca_cat),
               outlier.colour = NA,
               width=7)+
  geom_point(aes(pca1,ba_target),color="lightgrey")+
  geom_ribbon(data=t,aes(x=pca1_val,ymin=q05,ymax=q95),fill="grey")+
  # geom_smooth(aes(pca1,ba_partner),color="black",
  #             method="gam")+
  geom_line(data=t,aes(pca1_val,mean),color="black")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Abundance equilibrium")



# monospecific
performance_mod |> 
  filter(gsub(" ","_",species)==species_combination) -> mono_sp 
mono_sp |> 
  ggplot()+
  geom_point(aes(pca1,ba_target,color=species))+
  geom_smooth(aes(pca1,ba_target,color=species),
              method="gam")+
  theme_classic()+
  labs(x="PCA1 axis (hot/dry to cold/humid)",
       y="Abundance equilibrium")
performance_mod |> 
  rowwise() |>
  mutate(n_sp=length(strsplit(species_combination,"\\.")[[1]])) |> 
  ungroup() |> 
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
  ggplot(aes(pca1,fill=as.factor(n_sp))) +
  geom_histogram(bins = 15) +
  scale_fill_manual(values=hcl.colors(4))+
  labs(x="Climate (pca1)",
       y="",
       fill="Number of species \nin combination :")+
  theme_classic()+
  theme(legend.position = "bottom")
performance_mod |> 
  rowwise() |>
  mutate(n_sp=length(strsplit(species_combination,"\\.")[[1]])) |> 
  ungroup() |> 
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
  ggplot(aes(as.factor(clim_id),fill=as.factor(n_sp))) +
  geom_bar(bins = 15) +
  scale_fill_manual(values=hcl.colors(4))+
  labs(x="Climate (pca1)",
       y="",
       fill="Number of species \nin combination :")+
  theme_classic()+
  theme(legend.position = "bottom")+
  facet_wrap(~species)


## table results


tar_load(c(sem_intersp,out_sem_intersp))
library(xtable)
out_sem_intersp_format<-out_sem_intersp |> 
  mutate(col2=case_when(col2=="pca1"~"Climate",
                        col2=="pca1.2"~"Climate$^2$",
                        col2=="ba.partner"~"Basal Area",
                        TRUE~col2),
         col1=case_when(col1=="inv.50"~"Invasion",
                        col1=="resilience"~"Resilience",
                        col1=="ba.target"~"Maintenance",
                        col1=="ba.partner"~"Basal Area",
                        TRUE~col1))
print(xtable(out_sem_intersp_format, type = "latex", align = rep("c", dim(out_sem_intersp_format)[2]+1),
             caption = paste0("Direct, indirect  and total effect of each",
                              "explanatory variable on each response variable ",
                              "in the structural equation model. Total effect",
                              "is the sum of both direct and indirect effects.",
                              "* indicates significance."),
             label = "table_stat_sem"),
      include.rownames=FALSE, hline.after = c(0, 2, dim(out_sem_intersp_format)[1]),
      include.colnames = FALSE, caption.placement = "top",
      size="small")


## fig results
mod_sem=sem_intersp
  # -- Prepare some parameters about the box to drax
  {box.height = 2.5
  box.width = 6
  box.height.spacing = 4
  
  # -- Make a dataset to plot the box with the text
  data.plot.box = data.frame(
    text = c("pca1", "pca1_2", "ba_partner", "ba_target", "inv_50", "resilience"), 
    center.x =c(-7, 7, 18, -15, 0, 15), 
    height.level = c(4, 4, 3, 1, 1, 1)) %>%
    mutate(ymin = (height.level - 0.5*box.height)*(box.height + box.height.spacing), 
           ymax = ymin + box.height,
           xmin = center.x - box.width/2, 
           xmax = center.x + box.width/2,
           center.y = 0.5*(ymin + ymax))
  
  # Loop on all models to extract output
  for(i in 1:(length(mod_sem$sem))){
    
    # model output for model i
    data.plot.arrow.i = data.frame(
      var.resp = as.character(summary(mod_sem$sem[[i]])$terms[[2]]), 
      var.exp = as.character(rownames(summary(mod_sem$sem[[i]])$coefficients)[-1]), 
      est = as.numeric(summary(mod_sem$sem[[i]])$coefficients[-1, 1]), 
      se = as.numeric(summary(mod_sem$sem[[i]])$coefficients[-1, 2]), 
      p = as.numeric(summary(mod_sem$sem[[i]])$coefficients[-1, 4]), 
      class = ifelse("glm" %in% class(mod_sem$sem[[i]]), "glm", "lm")
    ) %>%
      mutate(R2 = ifelse(
        class == "glm", 
        with(summary(mod_sem$sem[[i]]), 1 - deviance/null.deviance), 
        summary(mod_sem$sem[[i]])$r.squared))
    # Add to final output
    if(i == 1) data.plot.arrow = data.plot.arrow.i
    else data.plot.arrow = rbind(data.plot.arrow, data.plot.arrow.i)
  }
  
  # -- Prepare model outputs for plotting
  data.plot.arrow = data.plot.arrow %>%
    # simplify the name of variables
    # mutate(var.exp = gsub("\\..+", "", gsub("\\_.+", "", var.exp)), 
    #        var.resp = gsub("\\..+", "", gsub("\\_.+", "", var.resp))) %>%
    # Add plot information on the resp variable
    left_join((data.plot.box %>%
                 dplyr::select(var.resp = text, level.resp = height.level, 
                               center.x.resp = center.x, center.y.resp = center.y)), 
              by = "var.resp") %>%
    # Add plot information on the exp variable
    left_join((data.plot.box %>%
                 dplyr::select(var.exp = text, level.exp = height.level, 
                               center.x.exp = center.x, center.y.exp = center.y)), 
              by = "var.exp") %>%
    # Add start and end of each arrow
    mutate(
      arrow.beg.y = case_when(
        (var.exp %in% c("H", "CWM1", "CWM2") & var.resp == "resilience") ~ center.y.resp,
        (var.exp == "H" & var.resp == "FD") ~ center.y.resp,
        TRUE ~ (center.y.exp - 0.5*box.height)),
      arrow.beg.x = ifelse((var.exp == "H" & var.resp == "FD"),
                           (center.x.exp + 0.5*box.width), center.x.exp),
      arrow.end.y = case_when(
        (var.exp %in% c("H", "CWM1", "CWM2") & var.resp == "resilience") ~ center.y.resp,
        (var.exp == "H" & var.resp == "FD") ~ center.y.resp,
        TRUE ~ (center.y.resp + 0.5*box.height)),
      arrow.end.x = case_when(
        (var.exp == "H" & var.resp == "resilience") ~ (center.x.resp - 0.5*box.width),
        (var.exp %in% c("CWM1", "CWM2") & var.resp == "resilience") ~ (center.x.resp + 0.5*box.width),
        (var.exp == "H" & var.resp == "FD") ~ (center.x.resp - 0.5*box.width),
        TRUE ~ center.x.resp)) %>%
    # Report significance, sign and absolute value of estimate
    mutate(significance = ifelse(p < 0.05, "yes", "no"), 
           sign = case_when(est < 0 & p < 0.05 ~ "negative", 
                            est > 0 & p < 0.05 ~ "positive", 
                            TRUE ~ "ns"), 
           est.abs = abs(est), 
           magnitude = case_when(
             est.abs <= quantile(est.abs, 0.33) ~ "low", 
             est.abs > quantile(est.abs, 0.33) & 
               est.abs <= quantile(est.abs, 0.66) ~ "mid", 
             TRUE ~ "high"
           ), 
           magnitude = ifelse(p >= 0.05, "low", magnitude)) %>%
    # Add position of text and format text to print
    mutate(
      text.coef = sample(c(10:80)/100, dim(.)[1], replace = TRUE),
      text.est = ifelse(
        significance == "yes", as.character(round(est, digits = 2)), ""), 
      text.est.x = arrow.beg.x + (arrow.end.x - arrow.beg.x)*text.coef, 
      text.est.y = arrow.beg.y + (arrow.end.y - arrow.beg.y)*text.coef)
  
  # Statistics table
  # -- Make the table
  # table.stat = make_sem_stat(mod_sem$boot)
  # # -- Export the table
  # print(xtable(table.stat, type = "latex", align = rep("c", dim(table.stat)[2]+1),
  #              caption = paste0("Direct, indirect  and total effect of each",
  #                               "explanatory variable on each response variable ",
  #                               "in the structural equation model. Total effect",
  #                               "is the sum of both direct and indirect effects.",
  #                               "* indicates significance."),
  #              label = "table_stat_sem"),
  #       include.rownames=FALSE, hline.after = c(0, 2, dim(table.stat)[1]),
  #       include.colnames = FALSE, caption.placement = "top",
  #       file = table.file.in, size = "\\tiny")
  # # -- Export as csv 
  # write.table(table.stat, table.file.csv.in, row.names = F, col.names = F, sep = ",")
  
  # Add stat to the plot box data
  data.plot.box = data.plot.box %>%
    left_join((data.plot.arrow %>% 
                 dplyr::select(text = var.resp, class, R2) %>% 
                 mutate(R2 = round(R2, digits = 3)) %>% 
                 distinct() %>% 
                 mutate(text_stat = case_when(
                   text == "pca1" ~ "atop('Climate','(pca1)')", 
                   text== "pca1_2" ~ "atop('Climate','quadratic')",
                   text== "ba_partner" ~ "atop('Competitors','(Basal area)')",
                   text == "inv_50" ~ paste0("atop('Invasion',r^2 == ", R2, ")"),
                   text == "ba_target" ~ paste0("atop('Maintenance',r^2 == ", R2, ")"),
                   text == "resilience" ~ paste0("atop('Resilience',r^2 == ", R2, ")"),
                   TRUE ~ paste0("atop('", text, "',", "r^2 == ", R2, ")")
                 ))), 
              by = "text") %>%
    mutate(text_stat = ifelse(text == "pca1", "atop('Climate','(pca1)')", text_stat),
           text_stat = ifelse(text == "pca1_2", "atop('Climate','quadratic')", text_stat))
  
  # Add rectangles
  data.box.cat = data.plot.box %>%
    # mutate(cat = case_when(
    #   text == "pca1" ~ "Climate", 
    #   text == "pca1_2" ~ "Climate^2", 
    #   text == "rel_ba" ~ "Basal area \ncompetitors", 
    #   text == "inv_50" ~ "Invasion", 
    #   text == "ba_target" ~ "Maintenance", 
    #   text == "resilience" ~ "Resilience"
    # )) %>%
    mutate(cat = case_when(
      text %in% c("pca1","pca1_2") ~ "Climate", 
      text %in% c("inv_50", "ba_target", "resilience") ~ "Species \nperformance"
    )) %>%
    group_by(cat) %>%
    summarise(xmin = min(xmin) - 0.05*diff(range(data.plot.box$center.x)), 
              xmax = max(xmax) + 0.05*diff(range(data.plot.box$center.x)), 
              ymin = min(ymin) - 0.05*diff(range(data.plot.box$center.y)), 
              ymax = max(ymax) + 0.05*diff(range(data.plot.box$center.y))) %>%
    mutate(center.x = xmax + 0.02*diff(range(data.plot.box$center.y)), 
           center.y = (ymin+ymax)/2) |> 
    filter(!is.na(cat))
  
  # -- Adjust data plot arrow to remove relations that are not of interest
  data.plot.arrow <- data.plot.arrow %>%
    filter(!(var.resp == "CWM1" & var.exp %in% c("H", "FD"))) %>%
    filter(!(var.resp == "CWM2" & var.exp %in% c("H", "FD", "CWM1"))) %>%
    filter(!(var.resp == "recovery" & var.exp == "resistance")) 
  
  # -- Plot the boxes
  plot.box = data.plot.box %>%
    ggplot(aes(x = center.x, y = center.y))  + 
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              data = data.box.cat,  color = "black", inherit.aes = TRUE, 
              show.legend = FALSE, fill = "#F8F9FA", size = 1, alpha = 0.7)+ 
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), 
              color = "black", fill = "#E9ECEF", size = 1, alpha = 0.7)+ 
    geom_text(aes(label = text_stat), size = 6, parse = TRUE) + 
    geom_text(aes(label = cat), data = data.box.cat,
              hjust = 0, size = 8, inherit.aes = TRUE) +
    xlim(min(data.box.cat$xmin) - 0.01*diff(range(data.plot.box$center.x)), 
         max(data.box.cat$center.x) + 0.15*diff(range(data.plot.box$center.x))) +
    theme(axis.title = element_blank(), 
          axis.ticks = element_blank(), 
          axis.text = element_blank(), 
          panel.background = element_rect(fill = "white", color = "black"), 
          panel.grid = element_blank(), 
          legend.key = element_blank())
  
  
  
  
  # -- plot the box with arrows
  plot.out = plot.box + 
    # Vertical segment
    geom_segment(data = subset(data.plot.arrow, var.exp %in% c("H", "CWM1", "CWM2") & 
                                 var.resp == "resilience"), 
                 aes(x = center.x.exp, xend = center.x.exp, 
                     y = center.y.exp - 0.5*box.height, yend = center.y.resp, 
                     size = magnitude, linetype = significance, color = sign)) + 
    # Arrows
    geom_segment(data = data.plot.arrow, 
                 aes(x = arrow.beg.x, xend = arrow.end.x, 
                     y = arrow.beg.y, yend = arrow.end.y, 
                     size = magnitude, linetype = significance, color = sign), 
                 arrow = arrow(length = unit(0.15, "cm")), 
                 type = "closed") + 
    # Add text of the estimates
    geom_label(data = (data.plot.arrow %>% filter(text.est != "")), 
               aes(x = text.est.x, y = text.est.y, label = text.est, color = sign)) +
    # -- scale linetype, color and size
    scale_color_manual(values = c(`negative` = "#0081A7", `positive` = "#F07167", 
                                  `ns` = "#495057")) + 
    scale_linetype_manual(values = c(`yes` = "solid", `no` = "dashed")) + 
    scale_size_manual(values = c(`low` = 0.3, `mid` = 0.6, `high` = 1.1)) + 
    theme(legend.position = "none")
  
  plot.out
  }
  # - Save the plot
  # ggsave(fig.file.in, plot.out, width = 37, height = 25, units = "cm", dpi = 600, bg = "white")


## complementary figrues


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
  labs(x="PCA1 axis (hot-dry to cold-humid)",
       y="Relative basal area \nof competitors")
