library(targets)
library(tidyr)
library(dplyr)
library(stringr)
library(ggplot2)
library(viridis)
library(lme4)

#### clim

tar_load(models_clim)
models_clim$best_models|>
  pivot_longer(cols=matches(c("_slope","_poly"))) |> 
  separate(name,into=c("stats","pars")) |> 
  pivot_wider(names_from = stats,
              values_from = value) |> 
  filter(!is.na(mean)) |> 
  mutate(clim=case_when(grepl("pca_sc",formulas)~"Species-scaled climate",
                        grepl("pca1",formulas)~"European climate (PCA1)"),
         pars=case_when(pars=="slope"~"Clim",
                        pars=="poly"~"Clim2"),
         pval=case_when(pval>0.1~"p > 0.1",
                        pval<0.1&pval>0.05~"p < 0.1",
                        pval<0.05&pval>0.01~"p < 0.05",
                        pval<0.01~"p < 0.01"),
         text=case_when(pval=="p > 0.1"~paste0(pars," : ",pval),
                        pval!="p > 0.1"~paste0(pars," : ",
                                               round(mean,digits = 3),
                                               " [",
                                               round(lwr,digits = 3),
                                               ",",
                                               round(upr,digits = 3),
                                               "], ",pval))
         ) |> 
  group_by(data_name,clim) |> 
  summarise(text_2=paste0(text,collapse = "\n")) |> 
  mutate(x=case_when(clim=="Species-scaled climate"~-1.8,
                              clim=="European climate (PCA1)"~-2.8),
         y=case_when(data_name=="data_inv"~0.010,
                                  data_name=="data_maint"~-18,
                                  data_name=="data_resilience"~-5.5),
         data_name=case_when(data_name=="data_inv"~"Establishment",
                             data_name=="data_maint"~"Abundance equilibrium",
                             data_name=="data_resilience"~"Resilience"))-> text
  

models_clim$predict_traits|>
  mutate(data_name=case_when(data_name=="data_inv"~"Establishment",
                             data_name=="data_maint"~"Abundance equilibrium",
                             data_name=="data_resilience"~"Resilience"),
         clim=case_when(clim=="pca1"~"European climate (PCA1)",
                        clim=="pca_sc"~"Species-scaled climate")) |> 
  left_join(text,by=c("data_name","clim")) |>
  ggplot(aes(clim_value,predicted_mean))+
  geom_vline(xintercept = 0,color="grey",alpha=0.9,linetype="dashed")+
  geom_ribbon(aes(ymin=lwr,ymax=upr),fill="lightgrey",alpha=0.6)+
  geom_line()+
  geom_text(aes(x=x,y=y,label=text_2),
            hjust=0,size=3)+
  facet_grid(data_name~clim,scales="free")+
  theme_bw()+
  labs(x="Climate (dry/hot to humid/cold)",
       y="Demographic performance")->plot

# ggsave(filename="figure/draft_1/main_performances_4.png",
#        width = 15,
#        height = 12,
#        unit="cm",
#        dpi=600)


# table result
models_clim$best_models |> 
  mutate(data_name=case_when(data_name=="data_inv"~"Establishment",
                             data_name=="data_maint"~"Abundance equilibrium",
                             data_name=="data_resilience"~"Resilience")) |> 
  rowwise() |> 
  mutate(model_form=gsub("response",data_name,formulas),
         model_form=gsub("pca1","europe_climate",model_form),
         model_form=gsub("pca_sc","species_climate",model_form)) |> 
  dplyr::select(Model=model_form,AIC,R2=r2c)->table
  library(xtable)

print(xtable(table, type = "latex"),
      include.rownames=FALSE,
      include.colnames = TRUE, 
      size="small")


### traits
tar_load(models_traits)
models_traits$traits_effect |> 
  filter(!grepl("sp",data_name)) |> 
  ggplot()+
  geom_segment(aes(x=lwr,xend=upr,y=trait,yend=trait))+
  geom_point(aes(x=effect,y=trait))+
  theme_classic()+
  geom_vline(xintercept = 0)+
  labs(y="",x="Standardized trait effect")+
  facet_grid(interaction~data_name,scales="free_x")


models_traits$predict_traits |>
  filter(grepl("sp",data_name)) |> 
  group_by(data_name,pred_name) |> 
  filter(is.na(pred)) |>
  mutate(data_name=case_when(data_name=="data_inv_sp"~"Invasion",
                             data_name=="data_maint_sp"~"Maintenance",
                             data_name=="data_resilience_sp"~"Resilience")) |> 
  ggplot()+
  geom_ribbon(aes(x=pca_sc,ymax=upr,ymin=lwr),
              alpha=0.2)+
  geom_line(aes(pca_sc,predicted_mean),
            size=1)+
  scale_color_manual(values=c("darkseagreen","darksalmon","darkred"))+
  scale_fill_manual(values=c("darkseagreen","darksalmon","darkred"))+
  facet_wrap(~data_name,scale="free")+
  theme_classic()+
  theme(panel.background = element_rect(fill="white",colour="grey50"))+
  labs(color="Strength of competition \nexperienced by target species :",
       fill="Strength of competition \nexperienced by target species :",
       y="",
       x="Climate scaled by species")


tar_load(models_traits)
models_traits$traits_effect |> 
  filter(!grepl("sp",data_name)) |> 
  mutate(pred=case_when(pred=="nih_HM"~"Compet",
                        pred=="nih_WD"~"Compet",
                        pred=="nih_ba_partner"~"Compet",
                        pred=="nih_recruitment"~"Compet",
                        pred=="pca_sc"~"Clim",
                        pred=="I(pca_sc^2)"~"Clim2",
                        pred=="I(pca_sc^2):nih_HM"~"Clim2 x Compet",
                        pred=="I(pca_sc^2):nih_WD"~"Clim2 x Compet",
                        pred=="pca_sc:nih_ba_partner"~"Clim x Compet",
                        pred=="pca_sc:nih_HM"~"Clim x Compet",
                        pred=="pca_sc:nih_recruitment"~"Clim x Compet",
                        pred=="pca_sc:nih_WD"~"Clim x Compet"
  ),
  pval=case_when(pval>0.1~"p > 0.1",
                 pval<0.1&pval>0.05~"p < 0.1",
                 pval<0.05&pval>0.01~"p < 0.05",
                 pval<0.01~"p < 0.01"),
  text=case_when(pval=="p > 0.1"~paste0(pred," : ",pval),
                 pval!="p > 0.1"~paste0(pred," : ",
                                        round(estimate,digits = 3),
                                        " [",
                                        round(lwr,digits = 3),
                                        ",",
                                        round(upr,digits = 3),
                                        "] "
                                        # pval
                                        ))) |> 
  filter(pred%in%c("Clim","Clim2","Compet")|
           grepl("Clim x",pred)) |> 
  group_by(data_name,trait) |> 
  summarise(text=paste0(text,collapse = "\n")) |> 
  mutate(x=-1.9,
         y=0.07)->t
models_traits$predict_traits |> 
  filter(!grepl("sp",data_name)) |> 
  left_join(t,by=c("data_name","pred_name"="trait")) |> 
  group_by(data_name,pred_name) |> 
  # filter(data_name=="data_inv",pred_name=="nih_HM") |> 
  mutate(data_name=case_when(data_name=="data_inv"~"Establishment",
                             data_name=="data_maint"~"Abundance equil.",
                             data_name=="data_resilience"~"Resilience"),
         pred_cat=case_when(#pred==min(pred)&pred_name!="nih_ba_partner"~"High compet",
                            #pred==max(pred)&pred_name!="nih_ba_partner"~"Low compet",
                            pred==min(pred)~"Low compet",
                            pred==max(pred)~"High compet",
                            TRUE~"Medium compet"),
         pred_name=case_when(pred_name=="nih_HM"~"Competition (HM)",
                             pred_name=="nih_WD"~"Competition (WD)",
                             pred_name=="nih_recruitment"~"Competition (Rec.)",
                             pred_name=="nih_ba_partner"~"Competition (BA)",
                             pred_name=="none"~"none"),
         pred_name=factor(pred_name,levels=c("Competition (BA)","Competition (WD)","Competition (HM)","Competition (Rec.)")),
         pred_cat=factor(pred_cat,levels=c("Low compet","Medium compet","High compet"))) |> 
  # filter(pred_cat%in%c("Low compet","High compet")) |> 
  filter(pred_name!="none") |> 
  ggplot()+
  geom_ribbon(aes(x=pca_sc,ymax=upr,ymin=lwr,
                  fill=pred_cat),
              alpha=0.2)+
  geom_line(aes(pca_sc,predicted_mean,color=pred_cat),
            size=0.3)+
  geom_hline(yintercept = c(0,1))+
  geom_text(aes(x=x,y=y,label=text),
            hjust=0,vjust=0,size=2)+
  scale_color_manual(values=c("darkseagreen","darksalmon","darkred"))+
  scale_fill_manual(values=c("darkseagreen","darksalmon","darkred"))+
  facet_grid(pred_name~data_name)+
  theme_classic()+
  theme(panel.background = element_rect(fill="white",colour="grey50"),
        legend.position = "bottom")+
  labs(color="Strength of competition \nexperienced by target species :",
       fill="Strength of competition \nexperienced by target species :",
       y="Ratio of performance (competition/pure)",
       x="Climate scaled by species (dry/hot to humid/cold)")->plot
  plot
# scale_y_log10()
ggsave(filename="figure/draft_1/main_traiteffect_7.png",
       width = 15,
       height = 15,
       unit="cm",
       dpi=600)



## get table

models_traits$traits_effect |> 
  filter(!grepl("sp",data_name)) |> 
  mutate(pred=case_when(pred=="nih_HM"~"Compet",
                        pred=="nih_WD"~"Compet",
                        pred=="nih_ba_partner"~"Compet",
                        pred=="nih_recruitment"~"Compet",
                        pred=="pca_sc"~"Clim",
                        pred=="I(pca_sc^2)"~"Clim2",
                        pred=="I(pca_sc^2):nih_HM"~"Clim2 x Compet",
                        pred=="I(pca_sc^2):nih_WD"~"Clim2 x Compet",
                        pred=="pca_sc:nih_ba_partner"~"Clim x Compet",
                        pred=="pca_sc:nih_HM"~"Clim x Compet",
                        pred=="pca_sc:nih_recruitment"~"Clim x Compet",
                        pred=="pca_sc:nih_WD"~"Clim x Compet"
  ),
  pval=case_when(pval>0.1~"p > 0.1",
                 pval<0.1&pval>0.05~"p < 0.1",
                 pval<0.05&pval>0.01~"p < 0.05",
                 pval<0.01~"p < 0.01"),
  text=case_when(pval=="p > 0.1"~paste0(pred," : ",pval),
                 pval!="p > 0.1"~paste0(pred," : ",
                                        round(estimate,digits = 3),
                                        " [",
                                        round(lwr,digits = 3),
                                        ",",
                                        round(upr,digits = 3),
                                        "] "
                                        # pval
                 ))) |> 
  mutate(data_name=case_when(data_name=="data_inv"~"Invasion",
                             data_name=="data_maint"~"Abundance equil.",
                             data_name=="data_resilience"~"Resilience"),
         pred_name=case_when(trait=="nih_HM"~"Competition (HM)",
                             trait=="nih_WD"~"Competition (WD)",
                             trait=="nih_recruitment"~"Competition (Rec.)",
                             trait=="nih_ba_partner"~"Competition (RBA)",
                             trait=="none"~"none")) |> 
  dplyr::select(Performance=data_name,
                `Competition type`=pred_name,
                Effect = text
                )->table
print(xtable(table, type = "latex", align = rep("l", dim(table)[2]+1),
             caption = paste0("Caption"),
             label = "si:table_traiteffects"),
      include.rownames=FALSE, hline.after = c(0, 2, dim(table)[1]),
      include.colnames = TRUE, caption.placement = "top",
      size="normal")


tar_read(models_traits_abs)$predict_traits |> 
  filter(!grepl("sp",data_name)) |> 
  group_by(data_name,pred_name) |> 
  # filter(data_name=="data_inv",pred_name=="nih_HM") |> 
  mutate(data_name=case_when(data_name=="data_inv"~"Invasion",
                             data_name=="data_maint"~"Maintenance",
                             data_name=="data_resilience"~"Resilience"),
         pred_cat=case_when(#pred==min(pred)&pred_name!="nih_ba_partner"~"High compet",
           #pred==max(pred)&pred_name!="nih_ba_partner"~"Low compet",
           pred==min(pred)~"Low compet",
           pred==max(pred)~"High compet",
           TRUE~"Medium compet"),
         pred_name=case_when(pred_name=="nih_HM"~"Competition (HM)",
                             pred_name=="nih_WD"~"Competition (WD)",
                             pred_name=="nih_recruitment"~"Competition (Rec.)",
                             pred_name=="nih_ba_partner"~"Competition (REL)",
                             pred_name=="none"~"none"),
         pred_name=factor(pred_name,levels=c("Competition (REL)","Competition (WD)","Competition (HM)","Competition (Rec.)")),
         pred_cat=factor(pred_cat,levels=c("Low compet","Medium compet","High compet"))) |> 
  filter(pred_name!="none") |> 
  ggplot()+
  geom_ribbon(aes(x=pca1,ymax=upr,ymin=lwr,
                  fill=pred_cat),
              alpha=0.2)+
  geom_line(aes(pca1,predicted_mean,color=pred_cat),
            size=1)+
  geom_hline(yintercept = 1)+
  scale_color_manual(values=c("darkseagreen","darksalmon","darkred"))+
  scale_fill_manual(values=c("darkseagreen","darksalmon","darkred"))+
  facet_grid(data_name~pred_name)+
  theme_classic()+
  # xlim(c(-1.7,1.7))+ylim(c(0,1.5))+
  theme(panel.background = element_rect(fill="white",colour="grey50"),
        legend.position = "bottom")+
  labs(color="Strength of competition \nexperienced by target species :",
       fill="Strength of competition \nexperienced by target species :",
       y="",
       x="Absolute climate")->plot
# scale_y_log10()
ggsave(filename="figure/draft_1/si_traiteffect_abs.png",
       width = 15,
       height = 12,
       unit="cm",
       dpi=600)


# effects of direct clmate 
# investigate structure of competition
species.combination<- tar_read(species.combination) |>  
  dplyr::select(species,clim_id,species_combination,n_species,
                n,is.sim,is.sp,prop,prop_all)

mean_pca<-tar_read(climate.cat)$FUNDIV_plotcat %>%
  group_by(species) |> 
  mutate(pca1_opt=mean(pca1)) |> 
  group_by(species,pca1_opt,clim_id) %>% 
  summarise(pca1=mean(pca1),pca2=mean(pca2)) %>% 
  ungroup() %>% 
  group_by(species) %>% 
  mutate(pca_sc=as.numeric(scale(pca1)),
         dist_pca1=abs(pca1-pca1_opt)) |> #/(max(pca1)-min(pca1))
  ungroup()

performance |> 
  left_join(mean_pca, by=c("species","clim_id")) |> 
  left_join(species.combination,by=c("species","clim_id","species_combination")) |> 
  filter(metric=="resilience") |> 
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
  ggplot(aes(pca1,fill=as.factor(n_species))) +
  geom_histogram(bins = 15) +
  scale_fill_manual(values=hcl.colors(4))+
  labs(x="Climate (pca1)",
       y="",
       fill="Number of species \nin combination :")+
  theme_classic()+
  theme(legend.position = "bottom")

performance |> 
  left_join(mean_pca, by=c("species","clim_id")) |> 
  left_join(species.combination,by=c("species","clim_id","species_combination")) |> 
  filter(metric=="resilience") |> 
  rename("Absolute climate (PCA1)"=pca1,
         "Climate scaled"=pca_sc) |> 
  pivot_longer(cols=c("Absolute climate (PCA1)","Climate scaled"),
               names_to = "clim",
               values_to = "clim_val") |> 
  ggplot(aes(clim_val,nih_WD)) +
  geom_density_2d_filled(aes(fill = ..level..),
                         bins=20,
                         guide_legend="none")+
  geom_point(color="lightgrey",size=0.5)+
  labs(x="Climate",
       y="Competitive hierarchy\n for Wood Density")+
  theme_classic()+
  theme(legend.position = "none")+
  facet_wrap(~clim,scales="free_x")

performance |> 
  left_join(mean_pca, by=c("species","clim_id")) |> 
  left_join(species.combination,by=c("species","clim_id","species_combination")) |> 
  filter(metric=="resilience") |> 
  rename("Absolute climate (PCA1)"=pca1,
         "Climate scaled"=pca_sc) |> 
  pivot_longer(cols=c("Absolute climate (PCA1)","Climate scaled"),
               names_to = "clim",
               values_to = "clim_val") |> 
  ggplot(aes(clim_val,nih_HM)) +
  geom_density_2d_filled(aes(fill = ..level..),
                         bins=20,
                         guide_legend="none")+
  geom_point(color="lightgrey",size=0.5)+
  labs(x="Climate",
       y="Competitive hierarchy\n for maximum height")+
  theme_classic()+
  theme(legend.position = "none")+
  facet_wrap(~clim,scales="free_x")