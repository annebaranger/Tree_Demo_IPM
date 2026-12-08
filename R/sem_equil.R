library(targets)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lme4)
library(glmmTMB)
library(semEff)

# check sem
tar_load(c(models_traits,models_traits_abs))
models_traits_abs$best_models |> 
  rename(aic_abs=AIC,ncof_abs=ncof,rmsep_abs=rmsep,formulas_abs=formulas) |> 
  select(-model) |> 
  left_join(models_traits$best_models,by=c("data_name","trait") ) |> 
  filter(!grepl("sp",data_name)) |> 
  mutate(daic=AIC-aic_abs,
         drmsep=rmsep-rmsep_abs) |> View()


tar_load(c(FUNDIV_data,species.list.ipm))

FUNDIV_data |> 
  dplyr::select(plotcode, longitude, latitude, sgdd, wai, pca1, pca2, species, BAtotSP) |>  # Select relevant columns
  unique() |> 
  mutate(pca1_cat=cut(pca1,breaks = quantile(pca1, probs = seq(0, 1, length.out = 21)),),
         species=case_when(species=="Betula pubescens"~"Betula",
                           species=="Betula pendula"~"Betula",
                           TRUE~species)) |> 
  group_by(pca1_cat,species) |> 
  summarise(BA=sum(BAtotSP,na.rm=TRUE)) |>
  mutate(is.sim=gsub(" ","_",species)%in%species.list.ipm) |> 
  ungroup() |> 
  group_by(pca1_cat) |> 
  filter(species!="" )|>
  summarise(sp.sim=sum(BA*is.sim,na.rm=TRUE)/sum(BA,na.rm=TRUE),
            n_sp=n()) 

tar_load(performance)
# select info regarding competition combination
species.combination<-tar_read(species.combination)|>
  dplyr::select(species,clim_id,species_combination,n_species,
                n,is.sim,is.sp,prop,prop_all) 

# mean condition for all species and climatec category
mean_pca<-tar_read(climate.cat)$FUNDIV_plotcat %>%  
  group_by(species) |> 
  mutate(pca1_opt=mean(pca1)) |> 
  group_by(species,pca1_opt,clim_id) %>% 
  summarise(pca1=mean(pca1),pca2=mean(pca2)) %>% 
  ungroup() %>% 
  group_by(species) %>% 
  mutate(pca_sc=as.numeric(scale(pca1)),
         dist_pca1=(pca1-pca1_opt)) |> 
  ungroup()

# format data for sem
performance_mod <- performance |> 
  left_join(mean_pca, by=c("species","clim_id")) |> 
  left_join(species.combination,by=c("species","clim_id","species_combination")) |>
  dplyr::select(species,clim_id,species_combination,excluded,competexcluded,smallcombi,
                metric,metric_val,ba_target,ba_partner,nih_WD,pca1,pca1_opt,dist_pca1,prop_all) |> 
  filter(metric%in%c("resilience","ba_dif","BA_100","inv_50")) |> 
  group_by(species,clim_id,species_combination) |> 
  arrange(species,clim_id,species_combination,metric) |> 
  # transform var, 
  mutate(ba_partner=case_when(metric%in%c("BA_100","inv_50")~ba_partner[2],
                              TRUE~ba_partner),
         ba_target=case_when(metric%in%c("BA_100","inv_50")~ba_target[2],
                             TRUE~ba_target),
         nih_WD=case_when(metric%in%c("BA_100","inv_50")~nih_WD[2],
                          TRUE~nih_WD),
         metric_val=case_when(metric=="resilience"~log(metric_val*ba_target),
                              TRUE~metric_val)) |> 
  ungroup() |> 
  # scaling of all metrics, by species 
  group_by(metric,species) |> #
  mutate(metric_val=as.numeric(scale(metric_val))) |>
  ungroup() |> 
  pivot_wider(names_from="metric",
              values_from = "metric_val") |> 
  group_by(species) |> 
  mutate(ba_target=as.numeric(scale(ba_target)),
         rel_ba=as.numeric(scale(case_when(excluded=="excluded"~1,
                                           TRUE~ba_partner/(ba_partner+ba_target)))),
         ba_partner=as.numeric(scale(ba_partner)),
         nih_WD=as.numeric(scale(nih_WD))
  ) |>  
  ungroup() |>
  mutate(pca1_2=as.numeric(scale(pca1^2)),
         pca1=as.numeric(scale(pca1)),
         dist_pca1=as.numeric(scale(dist_pca1)),
         pca1_opt=as.numeric(scale(pca1_opt))
  ) |> 
  # filter(!is.na(resilience)) |> 
  dplyr::select(pca1_opt,dist_pca1,prop_all,ba_target,inv_50,resilience,ba_partner,nih_WD)


# sem resilience

# fit sem 
mod_sem = list(
  lm(ba_partner~pca1_opt+dist_pca1,
     weights = prop_all,
     data=performance_mod),
  lm(nih_WD ~  pca1_opt + dist_pca1 ,
     weights = prop_all,
     data=performance_mod),
  lm(ba_target ~  pca1_opt + dist_pca1 + nih_WD + ba_partner,
     weights = prop_all,
     data=performance_mod),
  lm(resilience ~  pca1_opt + dist_pca1 + nih_WD + ba_partner,
     weights = prop_all,
     data=performance_mod),
  lm(inv_50 ~  pca1_opt + dist_pca1 + nih_WD + ba_partner,
     weights = prop_all,
     data=performance_mod)
  )

# Convert to psem
psem_model <-piecewiseSEM::as.psem(mod_sem)

piecewiseSEM:::plot.psem(
  psem_model,
  node_attrs = data.frame(shape = "rectangle", color = "black", fillcolor = "grey"),
  layout = "tree"
)


# Plot the results

tar_load(sem_intrasp)
mod_sem=sem_intrasp



tar_load(c(sem_intrasp_rel,out_sem_intrasp_rel))
library(xtable)
out_sem_intrasp_format<-tar_read(out_sem_intrasp_rel)$out |> 
  mutate(col2=case_when(col2=="pca1.opt"~"Climate optimum",
                        col2=="dist.pca1"~"Distance to optimum",
                        col2=="rel.ba"~"Relative basal Area",
                        col2=="nih.WD"~"Compet. Trait",
                        col2=="ba.partner"~"Basal area",
                        TRUE~col2),
         col1=case_when(col1=="inv.50"~"Invasion",
                        col1=="resilience"~"Resilience",
                        col1=="ba.target"~"Abundance equil.",
                        col1=="ba.partner"~"Basal area",
                        col1=="nih.WD"~"Compet. Trait",
                        TRUE~col1)) |> 
  dplyr::select(-col11,-col4,-col6)
print(xtable(out_sem_intrasp_format, type = "latex", align = rep("c", dim(out_sem_intrasp_format)[2]+1),
             caption = paste0("Direct, indirect  and total effect of each",
                              "explanatory variable on each response variable ",
                              "in the structural equation model. Total effect",
                              "is the sum of both direct and indirect effects.",
                              "* indicates significance."),
             label = "table_stat_sem"),
      include.rownames=FALSE, hline.after = c(0, 2, dim(out_sem_intrasp_format)[1]),
      include.colnames = FALSE, caption.placement = "top",
      size="small")

tar_load(sem_intrasp_rel)
mod_sem=sem_intrasp_rel
# mod_sem$sem=mod_sem
# -- Prepare some parameters about the box to drax
{box.height = 2.5
  box.width = 7
  box.height.spacing = 4
  
  # -- Make a dataset to plot the box with the text
  data.plot.box = data.frame(
    text = c("pca1_opt", "dist_pca1", "ba_partner", "nih_WD", "ba_dif","resilience","inv_50"), 
    center.x =c(-7, 7, -18, 18,-15,0,15), 
    height.level = c(4, 4, 2.5, 2.5, 1,1,1)) %>%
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
                   text == "pca1_opt" ~ "atop('Climate','optimum')", 
                   text== "dist_pca1" ~ "atop('Distance to ','climate optimum')",
                   text== "ba_partner" ~ "'Basal area'",
                   text== "nih_WD" ~ "atop('Trait compet.','(Wood density)')",
                   text == "inv_50" ~ paste0("atop('Establishment',r^2 == ", R2, ")"),
                   text == "resilience" ~ paste0("atop('Resilience',r^2 == ", R2, ")"),
                   text == "ba_dif" ~ paste0("atop('Abundance equil.',r^2 == ", R2, ")"),
                   TRUE ~ paste0("atop('", text, "',", "r^2 == ", R2, ")")
                 ))), 
              by = "text") %>%
    mutate(text_stat = ifelse(text == "pca1_opt", "atop('Climate','optimum')", text_stat),
           text_stat = ifelse(text == "dist_pca1", "atop('Distance to ','climate optimum')", text_stat))
  
  # Add rectangles
  data.box.cat = data.plot.box %>%
    # mutate(cat = case_when(
    #   text == "pca1" ~ "Climate", 
    #   text == "dist_pca1" ~ "Climate^2", 
    #   text == "rel_ba" ~ "Basal area \ncompetitors", 
    #   text == "inv_50" ~ "Invasion", 
    #   text == "ba_target" ~ "Maintenance", 
    #   text == "resilience" ~ "Resilience"
    # )) %>%
    mutate(cat = case_when(
      text %in% c("pca1_opt","dist_pca1") ~ "Climate", 
      text %in% c("ba_partner", "nih_WD") ~ "Competition"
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
ggsave("figure/draft_1/main_semclimrel_2.png",
       plot.out,
       scale=2.5,
       width = 15,
       height = 7, units = "cm", dpi = 600)

