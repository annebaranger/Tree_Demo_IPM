## packages
library(targets)
library(dplyr)
library(data.table)
library(ggplot2)

# ex pinus
tar_load(performance)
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
  filter(metric=="inv_50") |>
  filter(species %in% c("Pinus halepensis","Pinus nigra","Pinus pinaster")) |> 
  ggplot() +
  geom_point(aes(pca1,metric_val),size=0.5) +
  geom_line(aes(pca1,metric_val,group=species_combination),linewidth=0.3)+
  labs(x="Climate (hot/dry to cold/humid)",
       y="Establishment rate (m2/year)")+
  facet_wrap(~species,ncol=3)+
  theme_classic()+
  theme(legend.position = "bottom",
        panel.border = element_rect(color="black",fill=NA,linewidth = 0.3),
        strip.background = element_rect(color="black",fill=NA,linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3))->plot
ggsave(filename = "figure/draft_1/discuss_pinus.png",
       width=10,height=6,
       unit="cm",
       dpi=600)


## pca climate
tar_load(FUNDIV_climate_file)

FUNDIV_climate = fread(FUNDIV_climate_file) %>%
  # Remove Belgium
  filter(country != "WA") %>%
  # Only keep the mean sgdd and wai
  dplyr::select(plotcode, sgdd = sgdd_moreno_m, wai = wai_moreno_m) %>%
  # Remove null sgdd (points too close from the sea)
  filter(sgdd != 0)


pca <- prcomp((FUNDIV_climate %>% dplyr::select(sgdd, wai) %>% na.omit()), 
              center = TRUE, scale = TRUE)
factoextra::fviz_pca_var(pca)+
  labs(title="")->plot
ggsave(filename = "figure/draft_1/si_pca.png",
       width=7,height=7,
       unit="cm",
       dpi=600)


## combination number

tar_load(species.combination.select)


species.combi<-species.combination.select |> 
  group_by(species,clim_id,wai,sgdd,n_plot) |> unique() |> 
  group_by(species) |> 
  summarise(n_plot=sum(n_plot),
            n_combi=n())

library(xtable)
print(xtable(species.combi, type = "latex"),
      include.rownames=FALSE,
      size="small")


## combination for Abies alba
library(matreex)
species.combination=tar_read(sim_forest_list)$list.forests
species_list=tar_read(species_list.select)
species_object=tar_read(species_object_mu)
tar_load(harv_rules.ref)
sim.type="mu"


id<-species.combination |> 
  filter(species=="Abies alba") |> 
  filter(clim_id==2) |> 
  filter(forest.real) |> 
  pull(simul_eq)

distrib_all=data.frame(species=as.character(),
                       species_combi=as.character(),
                       var=as.character(),
                       time=as.integer(),
                       mesh=as.integer(),
                       size=as.numeric(),
                       equil=as.logical(),
                       value=as.numeric())
for(id_forest in id){
  sp=species.combination[id_forest,"species"][[1]]
  s_p=gsub(" ","_",sp)
  species.comb=species.combination[id_forest,"species_combination"][[1]]
  species.in=unlist(strsplit(species.comb,"\\."))
  clim=species.combination[id_forest,"ID.spclim"][[1]]
  
  list.species <- vector("list", length(species.in))
  names(list.species) = species.in
  
  if(sim.type=="mu"){id.obj="id.species.mu.obj"}else{id.obj="id.species.obj"}
  for(i in 1:length(species.in)){
    id.species.obj=species_list[species_list$ID.spclim==clim &
                                  species_list$species==sp &
                                  species_list$species_combination==species.in[i],
                                id.obj][[1]]
    # Identify the file in species containing species i
    species.file.i = species_object[id.species.obj]
    # Store the file in the list
    list.species[[i]] = readRDS(species.file.i)
    
  }
  
  # Make forest
  forest.in = new_forest(species = list.species, harv_rules = harv_rules.ref)
  
  if(sim.type=="mu"){
    sim.in = sim_deter_forest(forest.in, 
                              tlim = 4000,
                              climate=species.combination[id_forest,c("sgdd", "wai", "sgddb",
                                                                      "waib", "wai2", "sgdd2", 
                                                                      "PC1", "PC2", "N", "SDM")],
                              equil_time = 50000, 
                              equil_dist = 2000, 
                              equil_diff = 0.5, 
                              harvest = "default", 
                              SurfEch = 0.03,
                              verbose = TRUE)
  }else{
    sim.in = sim_deter_forest(forest.in, 
                              tlim = 4000,
                              equil_time = 50000, 
                              equil_dist = 2000, 
                              equil_diff = 0.5, 
                              harvest = "default", 
                              SurfEch = 0.03,
                              verbose = TRUE)
  }
  

  distrib_equil = sim.in %>%
    filter(var == "BAsp")
  
  distrib_all<-rbind(distrib_all,
                     distrib_equil |> mutate(species_combi=species.comb))
}

save(distrib_all,file="figure/draft_1/distrib_all_abal_2.rdata")


distrib_all |> ggplot(aes(time,value,color=species))+geom_line()+
  facet_wrap(~species_combi)

file_dist="rds/Abies_alba/clim_2/sim_disturbance/"
file_inv="rds/Abies_alba/clim_2/sim_invasion/"


distrib_inv_all=data.frame(species=as.character(),
                       species_combi=as.character(),
                       var=as.character(),
                       time=as.integer(),
                       mesh=as.integer(),
                       size=as.numeric(),
                       equil=as.logical(),
                       value=as.numeric())

distrib_dist_all=data.frame(species=as.character(),
                           species_combi=as.character(),
                           var=as.character(),
                           time=as.integer(),
                           mesh=as.integer(),
                           size=as.numeric(),
                           equil=as.logical(),
                           value=as.numeric())
for (i in id){
  species.comb=species.combination[i,"species_combination"][[1]]
  simu_inv=readRDS(paste0(file_inv,species.comb,".rds"))
  distrib_inv_all<-rbind(distrib_inv_all,
                         simu_inv |>
                           filter(var == "BAsp") |> 
                           mutate(species_combi=species.comb))
  simu_dist=readRDS(paste0(file_dist,species.comb,".rds"))
  distrib_dist_all<-rbind(distrib_dist_all,
                         simu_dist |>
                           filter(var == "BAsp") |> 
                           mutate(species_combi=species.comb))
}
distrib_all |> ggplot(aes(time,value,color=species))+geom_line()+
  facet_wrap(~species_combi,ncol=1) +
  theme_classic()+labs(y="Basal area (m2)",x="Time") -> p1
distrib_inv_all |> ggplot(aes(time,value,color=species))+geom_line()+
  facet_wrap(~species_combi,ncol=1) +
  theme_classic()+labs(y="Basal area (m2)",x="Time") -> p2
distrib_dist_all |> ggplot(aes(time,value,color=species))+geom_line()+
  facet_wrap(~species_combi,ncol=1) +
  theme_classic()+labs(y="Basal area (m2)",x="Time") -> p3


cowplot::plot_grid(p1+theme(legend.position = "none"),
                   p2+theme(legend.position = "none"),
                   p3+theme(legend.position = "none"),
                   rel_heights = c(0.8,0.1),# labels = c("Equilibrium","Establishment","Disturbance"),label_y = c(0.9,0.9,0.9),
                   ncol=3)->plot
ggsave(plot,
       filename = "figure/draft_1/si_simul.png",
       width=17,height=15,
       unit="cm",
       dpi=600)
