# Copy figures from separate chapter project folders into this project

# LiDAR Timelag

file_list<-c("../LiDAR_lag/3_output/tables/covariate_list.xlsx", 
             "../LiDAR_lag/3_output/figures/chapter1_workflow.pdf", 
             "../LiDAR_lag/3_output/maps/studyArea_inset.png",
             "../LiDAR_lag/3_output/tables/top_models.xlsx",
             "../LiDAR_lag/3_output/figures/timelag_stats/sppAll_AUC_lm.png",
             "../LiDAR_lag/3_output/figures/timelag_stats/sppAll_FACO_lm.png",
             "../LiDAR_lag/3_output/figures/timelag_stats/sppAll_FADIF_lm.png",
             "../LiDAR_lag/3_output/figures/timelag_stats/spp_scatter_00to15.png",
             "../LiDAR_lag/3_output/tables/spp_models_stats_00_b.png",
             "../LiDAR_lag/3_output/tables/spp_r2beta_long_rank.rData")

file.copy(file_list, "figures_tables_images/lidar-lag", overwrite=TRUE)



# Compare Remote sensing

file_list<-c("~/Google Drive/My Drive/UAlberta/thesis/chapter_3/manuscript/figures/studyArea_inset.png",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/tables/covariate_list.xlsx",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/empirical/3_output/tables/FD_variable_list.xlsx",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/empirical/3_output/tables/summary_all/summ_top_4a_ltx.rData",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/empirical/3_output/tables/summary_all/summ_top_2_ltx.rData",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/manuscript/figures/summ_freq_all_c.png",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/manuscript/figures/fixedR2_cov_all.png",
             "~/Google Drive/My Drive/UAlberta/thesis/chapter_3/manuscript/figures/chapter3_workflow.pdf")
file.copy(file_list, "figures_tables_images/compare-remote-sensing", overwrite=TRUE)  

# Harvest NBR

file_list<-c("../harvestSeverity_birds/0_data/covariate_list.xlsx",
             "../harvestSeverity_birds/0_data/response_variable_list.xlsx",
             "../harvestSeverity_birds/3_output/maps/studyArea_inset.png",
             "../harvestSeverity_birds/3_output/figures/time_nbrDist_dot_fdiv_2023-04-25.png",
             "../harvestSeverity_birds/3_output/figures/time_nbrDist_dot_div_2023-04-25.png",
             "../harvestSeverity_birds/3_output/tables/models_performance_2023-05-01.rData",
             "../harvestSeverity_birds/3_output/tables/top_models.xlsx",
             "../harvestSeverity_birds/3_output/tables/top_models.xlsx",
             "../harvestSeverity_birds/3_output/figures/NBR_workflow.pdf")
  
file.copy(file_list, "figures_tables_images/harvest-nbr", overwrite=TRUE)  
  
