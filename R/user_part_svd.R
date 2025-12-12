
###Figure2_part C & D

a <- read.csv("c:/SVD_final/SVD_paper/means_8to4.csv")
file_path <- "c:/SVD_final/SVD_paper/means_8to4.csv"
results <- process_svd_data(file_path)

# Accessing the prepared data and R-squared results for 8Envo model
E8_data <- results$prepared_data
r_squared_8E_model <- results$r_squared_results


# Use scatplot_conditions function to build plots for test conditions in 8Env model(Figure2_part )
Scatplot_test_condition <- scatplot_conditions(E8_data, r_squared_8E_model)
# Save the plot as an JPG
jpeg("Figure2_Part_D.jpeg", width = 8000, height = 6000, res = 600)
print(Scatplot_test_condition)
dev.off()


#bar plot of R2 for test conditions(Figure2_part C)
barplot_R2 <- ggplot(r_squared_8E_model, aes(x = factor(Condition, levels = c("HRHF", "HRLF", "LRHF", "LRLF")), 
                                             y = as.numeric(R_squared), fill = Condition, color = Condition)) + 
  geom_bar(stat = "identity", width = 0.4) +
  geom_text(aes(label = round(R_squared, 2)), vjust = -0.5, size = 6, color = "black") +  
  labs(x = "Double Drug Environment", y = "Prediction accuracy (R²)", title = "") +   
  theme_bw() +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0, 0)) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5, size = 30),
        axis.text.y = element_text(size = 25),
        axis.title.x = element_text(size = 30),
        axis.title.y = element_text(size = 30),
        legend.text = element_text(size = 30),
        legend.title = element_text(size = 30),
        plot.title = element_text(size = 30, hjust = 0.5),
        plot.subtitle = element_text(size = 30)) +
  scale_fill_manual(name = "Condition",
                    values = c("HRHF" = "mediumpurple4", "HRLF" = "mediumpurple1", 
                               "LRLF" = "plum1", "LRHF" = "plum3")) +
  scale_color_manual(name = "Condition",
                     values = c("HRHF" = "mediumpurple4", "HRLF" = "mediumpurple1", 
                                "LRLF" = "plum1", "LRHF" = "plum3"))
# Save the plot as an JPG
jpeg("Figure2_part_C.jpeg", width = 6000, height = 4000, res = 600)
print(barplot_R2)
dev.off()




#Figure4_ part A
# Show different combination of training sets for prediction accuracy

file_path <- "c:/SVD_final/SVD_paper/means_figure4A.csv"
results <- process_svd_data(file_path)

prepared_data_fig4 <- results$prepared_data
r_squared_results_fig4 <- results$r_squared_results

r_squared_results_fig4 <- subset(r_squared_results_fig4, Condition %in% c("HRHF", "HRLF", "LRHF", "LRLF"))

combination_training_envo_plot <- ggplot(r_squared_results_fig2, aes( x = factor( Condition_Training_Set, levels = c(
  "Rad only", "Control","Control,Rad","Flu only","Rad,Flu","Control,Flu","Control,Rad,Flu" )),
  y = as.numeric(R_squared), fill  = Condition, color = Condition)) +
  geom_point(position = position_dodge(width = 0), size = 10, alpha = 0.9) +
  geom_vline(xintercept = 3.5, color = "black") +
  labs(x = "Excluded Flu                                            Included Flu\n      Training Environments         ",
    y = "Prediction accuracy (R²)", title = "") +
  theme_bw() +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0, 0)) +
  scale_fill_manual(name = "Double Drug Environment", values = c( "HRHF" = "mediumpurple4","HRLF" = "mediumpurple1",
                                                                  "LRLF" = "plum1","LRHF" = "plum3")) +
  scale_color_manual(name = "Double Drug Environment", values = c("HRHF" = "mediumpurple4","HRLF" = "mediumpurple1",
                                                                  "LRLF" = "plum1","LRHF" = "plum3")) +
  theme(axis.text.x = element_blank(),
    axis.text.y = element_text(size = 30),
    axis.title.x  = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    legend.text = element_text(size = 30),
    legend.title = element_blank(),
    legend.position = c(0.97, 0.35),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = "white", color = NA))

# Save the plot as an JPG
jpeg("Figure4_part_A.jpeg", width = 7000, height = 4000, res = 600)
print(combination_training_envo_plot)
dev.off()


## Figure4 part b shows the important of each single environment in training set based on comparing 8Env model with 7Env model 

# Define file paths and dropped conditions
file_paths <- c(
  "means_7to4_drop_DMSO.csv",
  "means_7to4_drop_No Drug.csv",
  "means_7to4_drop_High Flu.csv",
  "means_7to4_drop_High Rad.csv",
  "means_7to4_drop_Low Flu.csv",
  "means_7to4_drop_Low Rad.csv",
  "means_7to4_drop_Med Flu.csv",
  "means_7to4_drop_Med Rad.csv")

dropped_conditions <- c("DMSO", "No Drug", "High Flu", "High Rad", "Low Flu", "Low Rad", "Med Flu", "Med Rad")
conditions_of_interest  <- c("HRHF","HRLF","LRHF","LRLF")
final_results <- adding_envo_effect(file_paths, dropped_conditions, 
                                    conditions_of_interest, r_squared_8E_model)


added_envo <- ggplot(final_results, aes(x = factor(Dropped_Condition, levels = c("Low Flu", "Med Flu", "High Flu","Low Rad",
                                                                                 "Med Rad", "High Rad","No Drug", "DMSO")),
                                        y = as.numeric(ΔR2), fill = Condition, color = Condition)) + 
  geom_point(position = position_dodge(width = 0), size = 10, alpha = 0.9) +
  # zero line
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  # labels
  labs(x = "Added Environment", y = "Prediction Improvement\nΔR²(8E - 7E)") +
    theme_bw() +
  theme(axis.text.x = element_blank(),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    legend.text = element_text(size = 30),
    legend.title  = element_blank(),
    legend.position = c(0.95, 0.95),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = "white", color = NA)) +
    scale_fill_manual(values = c("HRHF" = "mediumpurple4", "HRLF" = "mediumpurple1", 
                                 "LRLF" = "plum1", "LRHF" = "plum3")) +
    scale_color_manual(
    values = c("HRHF" = "mediumpurple4", "HRLF" = "mediumpurple1", 
               "LRLF" = "plum1", "LRHF" = "plum3"))
# Save the plot as an JPG
jpeg("Figure4_part_B.jpeg", width = 6500, height = 4000, res = 600)
print(added_envo)
dev.off()






# Figure4 _part D 

file_path <- "c:/SVD_final/SVD_paper/means_7to4_drop_Low Flu.csv"
dropped_lf <- process_svd_data(file_path)

# Accessing the prepared data and R-squared results
E7_data <- dropped_lf$prepared_data
E7_data <- subset(E7_data, condition %in% c("HRHF","HRLF","LRHF","LRLF"))
r_squared_7E_model <- dropped_lf$r_squared_results
E7_data <- as.data.frame(E7_data)
E8_data <- as.data.frame(E8_data)

E7_data_1 <- E7_data %>% mutate(true_fitness = round(true_fitness, 6))
E8_data_1 <- E8_data %>% mutate(true_fitness = round(true_fitness, 6))
# Combine the 7E and 8E model and calculate improvement by adding Low Flu in training set
combined_results <- improvement_calc(E8_data_1, E7_data_1)


results_groups <- pred_error_clustering(combined_results, 
                                        condition_value = "LRLF", n = 50) 

# seprated over and underpredicted mutants
top_50_over <- results_groups$top_n_over
#bottom_50_over <- results_groups$bottom_n_over
top_50_under <- results_groups$top_n_under
#bottom_50_under <- results_groups$bottom_n_under

top50 <- rbind(top_50_over,top_50_under)
#low50 <- rbind(bottom_50_over,bottom_50_under)

overunder_Bc <- top50[,c(4,11)]

LRLF <- subset(combined_results, condition %in% "LRLF")
LRLF_volc <- LRLF %>% left_join(overunder_Bc %>% rename(Status_new = Status), 
                                  by = "barcode") %>%
  mutate(Status_new = ifelse(is.na(Status_new), "other", Status_new))


volc <- ggplot(LRLF_volc, aes(y = -`Improvement`, x = -`T_P_E7`)) + 
  geom_point(aes(color = Status_new), alpha = 1, size = 3) + 
    labs(x = "Prediction Error",y = "Improvement\nwith Low Flu in Training") +
  theme_bw() + 
  scale_y_continuous(breaks = seq(-1, 1, by = 1), limits = c(-1.5, 1.5), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(-1, 1, by = 1), limits = c(-1.8, 1.8), expand = c(0, 0)) +
  
  # vertical reference line(zero)
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  # colors for groups
  scale_color_manual(values = c("Underprediction" = "blue", "Overprediction" = "red")) +
  theme(legend.position = "none",
    axis.text.x = element_text(size = 40, vjust = 0.5, hjust = 0.5),
    axis.text.y = element_text(size = 40),
    axis.title.x = element_text(size = 40),
    axis.title.y = element_text(size = 40)) +
  # legend for Underpredicted in upper left
  annotate("point", x = -1.67, y = 1.4, color = "blue", size = 9) +
  annotate("text",  x = -1.57, y = 1.3,label = "50 Underpredicted\nmutants",
           hjust = 0, size = 11, color = "black") +
   # legend for Overpredicted in upper right
  annotate("point", x =  0.19, y = 1.4, color = "red", size = 9) +
  annotate("text",  x =  1.75, y = 1.3,label = "50 Overpredicted\nmutants",
           hjust = 1, size = 11, color = "black")

# Save the plot as an JPG
jpeg("Figure4_part_D.jpeg", width = 6000, height = 6000, res = 600)
print(volc)
dev.off()






prep_fitprofile_data <- fitprofile_prepare(
  top_50_over, bottom_50_over,top_50_under, bottom_50_under,
  Envo  = c("No Drug", "Low Flu", "Med Flu", "High Flu", "LRLF"), 
  notnorm_data_path = "c:/SVD_final/SVD_paper/Small_Fitness_Table_all12cond_9may23.csv"
)

top_50_over_fitprof <- prep_fitprofile_data$top_50_over
top_50_under_fitprof <- prep_fitprofile_data$top_50_under
#bottom_50_over_fitprof <- prep_fitprofile_data$bottom_50_over_50_over
#bottom_50_under_fitprof <- prep_fitprofile_data$bottom_50_under_50_over

###############
#######Figure3E

df_figure4E <- top_50_over_fitprof
drug_levels <- c("No Drug", "Low Flu", "Med Flu", "High Flu", "LRLF")

df_left4E  <- df_figure4E %>% filter(Drug %in% drug_levels[1:4])
df_right4E <- df_figure4E %>% filter(Drug == drug_levels[5])

#label format
color_vals  <- c("True" = "red3", "7E" = "green", "8E" = "lightblue")
label_vals  <- c("True" = "True Fitness", "7E" = "Prediction without Low Flu", "8E" = "Prediction with Low Flu")

#Left panel(ND - LF - MF - HF)
p_left4E <- ggplot(df_left4E,aes(x = factor(Drug, levels = drug_levels[1:4]),y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  scale_color_manual(values = color_vals) +
  scale_fill_manual(values = color_vals) +
  labs(x = NULL, y = "True Fitness") +
  theme_bw() +
  theme(legend.position  = "none",
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.text.y = element_text(size = 40),
        axis.title.x = element_text(size = 30),
        axis.title.y = element_text(size = 40))

#Right panel(LRLF)
p_right4E <- ggplot(df_right4E,aes(x = factor(Drug, levels = drug_levels[5]),y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  scale_color_manual(name = NULL, values = color_vals,labels = label_vals) +
  scale_fill_manual(name   = NULL,values = color_vals,labels = label_vals) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.title.x = element_blank(),
        legend.position  = c(-0.85, 0.18),
        legend.direction = "vertical",
        legend.title = element_text(size = 30, face = "bold"),
        legend.text = element_text(size = 30),
        legend.background = element_blank())

#Combine panels
combined4E <- p_left4E + p_right4E +
  plot_layout(widths = c(4, 3)) +
  plot_annotation(theme = theme(plot.title = element_text(size = 40, face = "bold", hjust = 0.5)))
print(combined4E)

# Save the plot as an JPG
jpeg("Figure4_E.jpeg", width = 8000, height = 3500, res = 600)
print(combined4E)
dev.off()



###############
#######Figure4C

df_figure4C <- top_50_under_fitprof
drug_levels <- c("No Drug", "Low Flu", "Med Flu", "High Flu", "LRLF")

df_left4C  <- df_figure4C %>% filter(Drug %in% drug_levels[1:4])
df_right4C <- df_figure4C %>% filter(Drug == drug_levels[5])

#label format
color_vals  <- c("True" = "blue3", "7E" = "green", "8E" = "lightblue")
label_vals  <- c("True" = "True Fitness", "7E" = "Prediction without Low Flu", "8E" = "Prediction with Low Flu")

#Left panel(ND - LF - MF - HF)
p_left <- ggplot(df_left4C,aes(x = factor(Drug, levels = drug_levels[1:4]),y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  scale_color_manual(values = color_vals) +
  scale_fill_manual(values = color_vals) +
  labs(x = NULL, y = "True Fitness") +
  theme_bw() +
  theme(legend.position  = "none",
        axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.text.y      = element_text(size = 40),
        axis.title.x     = element_text(size = 30),
        axis.title.y     = element_text(size = 40))

#Right panel(LRLF)
p_right <- ggplot(df_right4C,aes(x = factor(Drug, levels = drug_levels[5]), y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),
               position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  scale_color_manual(name   = NULL,values = color_vals,labels = label_vals) +
  scale_fill_manual(name   = NULL,values = color_vals,labels = label_vals) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.title.x  = element_blank(),
        legend.position  = c(-0.85, 0.18),
        legend.direction = "vertical",
        legend.title = element_text(size = 30, face = "bold"),
        legend.text = element_text(size = 30),
        legend.background = element_blank())

#Combine panels
combined4C <- p_left4C + p_right4C +
  plot_layout(widths = c(4, 3)) +
  plot_annotation(theme = theme(plot.title = element_text(size = 40, face = "bold", hjust = 0.5)))
print(combined4C)

# Save the plot as an JPG
jpeg("Figure4_C.jpeg", width = 8000, height = 3500, res = 600)
print(combined)
dev.off()



#########################################################
#########################################################
#########################################################


###Figure6 and S7 for loadig matrix of mutants and environment

# Loading Environment loadinh matrix from SVD
environment_loadings <- read.csv("c:/SVD_final/SVD_paper/env_loadings_complete.csv",header = T)
rownames(environment_loadings) <- environment_loadings[,1]
environment_loadings <- environment_loadings[,-1]

# Loading mutants loadinh matrix from SVD
barcode_loadings <- read.csv("c:/SVD_final/SVD_paper/bc_loadings_comlete.csv",header = T)
rownames(barcode_loadings) <- barcode_loadings[,1]
barcode_loadings <- barcode_loadings[,-1]

# Runs k-means clustering for mutant loading mtrix
wss_bc <- sapply(1:20, function(k) {
  kmeans(barcode_loadings, centers = k, nstart = 10)$tot.withinss
})
plot(1:20, wss_bc, type = "b", pch = 19,
     xlab = "Number of Clusters (k)",
     ylab = "Total Within-Cluster Sum of Squares",
     main = "Elbow Method for Barcode Clustering")
abline(v = 4, col = "red", lty = 2, lwd = 2)

set.seed(90)
kmeans_bc <- kmeans(barcode_loadings, centers = 4, nstart = 25)
barcode_clusters <- kmeans_bc$cluster
write.csv(barcode_clusters,"barcode_clusters.csv")
#colors for each cluster

barcode_clusters <- factor(barcode_clusters, 
                           levels = c("3", "4", "2", "1"), 
                           labels = c("1", "2", "3", "4"))

# Define colors corresponding to the labels:
cluster_colors <- setNames(c("red3", "royalblue1", "palegreen2", "orange1"), 
                           c("4", "3", "2", "1"))


#create a row annotation for clusters with specific colors
row_annotation <- rowAnnotation(
  Cluster = factor(barcode_clusters),
  col = list(Cluster = cluster_colors)
)

#heatmap of loading matrix for mutants in 4 dimension(Figure6_A, and Figure S7_C)
jpeg("heatmap_svd_mutant.jpeg", width = 4000, height = 6000, res = 600)
Heatmap(as.matrix(barcode_loadings), 
  name = "weights",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = barcode_clusters,      
  show_row_names = FALSE,            
  show_column_names = TRUE,         
  column_names_gp = gpar(fontsize = 10, fontface = "bold"), 
  column_title = "Barcode Clustering Based on dimension", 
  left_annotation = row_annotation)
dev.off()


#data preprocecing for environment loading
df_long <- environment_loadings %>%
  as.data.frame() %>%
  rownames_to_column(var = "Environment") %>% 
  pivot_longer(cols = starts_with("PC"),names_to = "Dimension",values_to = "Value") %>%
  mutate(Dimension = sub("^PC", "Dimension", Dimension))


#Figure 7S_G whcih show loading matrix of environment based on SVD
plots <- list()

# Iterate through each dimension  for environment loading matrix
for (component in unique(df_long$Component)) {
  df_component <- df_long %>%
    filter(Component == component) %>%
    arrange(-Value) %>%
    mutate(Environment = factor(Environment, levels = Environment))
  
  # Create the plot for each dimension
  p <- ggplot(df_component, aes(x = Environment, y = Value, fill = Value)) +
    geom_bar(stat = "identity", color = "white") +
    geom_hline(yintercept = 0, color = "black", lwd = 0.3) +
    geom_text(aes(label = Environment, hjust = ifelse(Value < 0, 1.1, -0.1)),
              size = 2.5, color = "black") +
    xlab("Environment") +
    ylab("Loading Value") +
    scale_y_continuous(breaks = seq(-3, 3, by = 1), limits = c(-3.5, 3.5)) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    coord_flip() +
    ggtitle(paste("Environment for", component)) +
    theme_bw() +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), 
          panel.grid.major.y = element_blank(), 
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          legend.position = "none")
  
  plots[[component]] <- p
}
jpeg("4plot_env_loading.jpeg", width = 8000, height = 6000, res = 600)
grid.arrange(grobs = plots, ncol = 2)
dev.off()


# fitness profile of each of 4 dimensions of all mutants in 12 environments(Figure S7_C)
bc_c <- as.data.frame(barcode_clusters) 
bc_c$barcode <- rownames(bc_c)
colnames(bc_c) <- c("cluster","barcode")

fitdata <- read.csv("C:/SVD_project/Small_Fitness_Table_all12cond_9may23.csv",header = T)


#fitdata is a fitness table
fitdata$barcode <- as.character(fitdata$barcode)
c4_model <- left_join(fitdata,bc_c, by = "barcode")


#clust1:
c1_bc <- subset(c4_model,cluster %in% "1")

#clust2: 
c2_bc <- subset(c4_model,cluster %in% "2")

#clust3:
c3_bc <- subset(c4_model,cluster %in% "3")

#clust4: 
c4_bc <- subset(c4_model,cluster %in% "4")


clust1_plot <- ggplot(c1_bc, aes(x = factor(Drug, 
                                            levels = c("Low Rad", "Med Rad", "High Rad", 
                                                       "Low Flu", "Med Flu", "High Flu", 
                                                       "HRHF", "HRLF", "LRHF", "LRLF", 
                                                       "DMSO", "No Drug")), 
                                 y = Fitness)) +
  geom_boxplot(fill = "red3", color = "red3", alpha = 0.4, outlier.shape = NA,
               position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2), 
              size = 2, alpha = 0.4, color = "red3") +
  stat_summary(fun = median, geom = "line", aes(group = 1), 
               position = position_dodge(width = 0.75), 
               size = 1, color = "red3") + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 1") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.position = "none",
        plot.title = element_text(size = 20, hjust = 0.5),
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))


## CLUSTER 2
clust2_plot <- ggplot(c2_bc, aes(x = factor(Drug,
                                            levels = c("Low Rad","Med Rad","High Rad",
                                                       "Low Flu","Med Flu","High Flu",
                                                       "HRHF","HRLF","LRHF","LRLF",
                                                       "DMSO","No Drug")),
                                 y = Fitness)) +
  geom_boxplot(fill = "royalblue1", color = "royalblue1", alpha = 0.4,
               outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2),
              size = 2, alpha = 0.4, color = "royalblue1") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               position = position_dodge(width = 0.75),
               size = 1, color = "royalblue1") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 2") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title   = element_text(size = 20, hjust = 0.5),
        legend.position = "none") +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))

## CLUSTER 3
clust3_plot <- ggplot(c3_bc, aes(x = factor(Drug,
                                            levels = c("Low Rad","Med Rad","High Rad",
                                                       "Low Flu","Med Flu","High Flu",
                                                       "HRHF","HRLF","LRHF","LRLF",
                                                       "DMSO","No Drug")),
                                 y = Fitness)) +
  geom_boxplot(fill = "palegreen2", color = "palegreen2", alpha = 0.4,
               outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2),
              size = 2, alpha = 0.4, color = "palegreen2") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               position = position_dodge(width = 0.75),
               size = 1, color = "palegreen2") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 3") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title   = element_text(size = 20, hjust = 0.5),
        legend.position = "none") +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))


## CLUSTER 4
clust4_plot <- ggplot(c4_bc, aes(x = factor(Drug,
                                            levels = c("Low Rad","Med Rad","High Rad",
                                                       "Low Flu","Med Flu","High Flu",
                                                       "HRHF","HRLF","LRHF","LRLF",
                                                       "DMSO","No Drug")),
                                 y = Fitness)) +
  geom_boxplot(fill = "orange1", color = "orange1", alpha = 0.4,
               outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2),
              size = 2, alpha = 0.4, color = "orange1") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               position = position_dodge(width = 0.75),
               size = 1, color = "orange1") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 4") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title   = element_text(size = 20, hjust = 0.5),
        legend.position = "none") +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))


jpeg("c1.jpeg", width = 10000, height = 2500, res = 600)
print(clust1_plot)
dev.off()

jpeg("c2.jpeg", width = 10000, height = 2500, res = 600)
print(clust2_plot)
dev.off()

jpeg("c3.jpeg", width = 10000, height = 2500, res = 600)
print(clust3_plot)
dev.off()

jpeg("c4.jpeg", width = 10000, height = 2500, res = 600)
print(clust4_plot)
dev.off()


#####################################################################
#####################################################################
#####################################################################

###FigureS7 for loadig matrix of mutants and environment based on SSD

# Loading Environment loading matrix from SSD
environment_loadings_ssd <- read.csv("c:/SVD_final/Rank/ssd_loadings/environment_loadings_SSD.csv",header = T)
rownames(environment_loadings_ssd) <- environment_loadings_ssd[,1]
environment_loadings_ssd <- environment_loadings_ssd[,-1]


# Loading mutant loading matrix from SSD
barcode_loadings_ssd <- read.csv("c:/SVD_final/Rank/ssd_loadings/mutant_loadings_SSD.csv",header = T)
rownames(barcode_loadings_ssd) <- barcode_loadings_ssd[,1]
barcode_loadings_ssd <- barcode_loadings_ssd[,-1]

# Runs k-means clustering for mutant loading mtrix
wss_bc <- sapply(1:20, function(k) {
  kmeans(barcode_loadings_ssd, centers = k, nstart = 10)$tot.withinss
})
plot(1:20, wss_bc, type = "b", pch = 19,
     xlab = "Number of Clusters (k)",
     ylab = "Total Within-Cluster Sum of Squares",
     main = "Elbow Method for Barcode Clustering")
abline(v = 4, col = "red", lty = 2, lwd = 2)

set.seed(80)
kmeans_bc <- kmeans(barcode_loadings_ssd, centers = 4, nstart = 25)
barcode_clusters_ssd <- kmeans_bc$cluster
write.csv(barcode_clusters_ssd,"barcode_clusters_ssd.csv")

barcode_clusters_ssd <- factor(barcode_clusters_ssd, 
                               levels = c("3", "4", "2", "1"), 
                               labels = c("1", "2", "3", "4"))

# Define colors corresponding to the  labels:
cluster_colors <- setNames(c("red3", "royalblue1", "palegreen2", "orange1"), 
                           c("1", "2", "3", "4"))


#create a row annotation for clusters with specific colors
row_annotation <- rowAnnotation(
  Cluster = factor(barcode_clusters_ssd),
  col = list(Cluster = cluster_colors)
)



jpeg("heatmap_svd_mutant.jpeg", width = 4000, height = 6000, res = 600)
Heatmap(
  as.matrix(barcode_loadings_ssd), 
  name = "weights",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = barcode_clusters_ssd,      
  show_row_names = FALSE,            
  show_column_names = TRUE,         
  column_names_gp = gpar(fontsize = 10, fontface = "bold"), 
  column_title = "Barcode Clustering Based on dimension", 
  left_annotation = row_annotation)
dev.off()


#data preprocecing for environment loading
df_long <- environment_loadings %>%
  as.data.frame() %>%
  rownames_to_column(var = "Environment") %>% 
  pivot_longer(cols = starts_with("PC"),names_to = "Dimension",values_to = "Value") %>%
  mutate(Dimension = sub("^PC", "Dimension", Dimension))

#Figure 7S_F whcih show loading matrix of environment based on SSD
plots <- list()

# Iterate through each dimension 
for (component in unique(df_long$Component)) {
  df_component <- df_long %>%
    filter(Component == component) %>%
    arrange(-Value) %>%
    mutate(Environment = factor(Environment, levels = Environment))
  
  # Create the plot for each dimension
  p <- ggplot(df_component, aes(x = Environment, y = Value, fill = Value)) +
    geom_bar(stat = "identity", color = "white") +
    geom_hline(yintercept = 0, color = "black", lwd = 0.3) +
    geom_text(aes(label = Environment, hjust = ifelse(Value < 0, 1.1, -0.1)),
              size = 2.5, color = "black") +
    xlab("Environment") +
    ylab("Loading Value") +
    scale_y_continuous(breaks = seq(-3, 3, by = 1), limits = c(-3.5, 3.5)) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    coord_flip() +
    ggtitle(paste("Environment for", component)) +
    theme_bw() +
    theme(axis.text.y = element_blank(),  
      axis.ticks.y = element_blank(), 
      panel.grid.major.y = element_blank(), 
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "none")
  
    plots[[component]] <- p
}

jpeg("4plot_env_loading_ssd.jpeg", width = 8000, height = 6000, res = 600)
grid.arrange(grobs = plots, ncol = 2)
dev.off()


# fitness profile of each of 4 dimensions of all mutants in 12 environments(Figure S7_F)
bc_c <- as.data.frame(barcode_clusters_ssd) 
bc_c$barcode <- rownames(bc_c)
colnames(bc_c) <- c("cluster","barcode")

fitdata <- read.csv("C:/SVD_final/SVD_paper/Small_Fitness_Table_all12cond_9may23.csv",header = T)


#fitdata is a fitness table
fitdata$barcode <- as.character(fitdata$barcode)
c4_model <- left_join(fitdata,bc_c, by = "barcode")


#clust1: 
c1_bc <- subset(c4_model,cluster %in% "1")

#clust2:
c2_bc <- subset(c4_model,cluster %in% "2")

#clust3:
c3_bc <- subset(c4_model,cluster %in% "3")

#clust4:
c4_bc <- subset(c4_model,cluster %in% "4")




clust1_plot <- ggplot(c1_bc, aes(x = factor(Drug, 
                                            levels = c("Low Rad", "Med Rad", "High Rad", 
                                                       "Low Flu", "Med Flu", "High Flu", 
                                                       "HRHF", "HRLF", "LRHF", "LRLF", 
                                                       "DMSO", "No Drug")), 
                                 y = Fitness)) +
  geom_boxplot(fill = "red3", color = "red3", alpha = 0.4, outlier.shape = NA,
               position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2), 
              size = 2, alpha = 0.4, color = "red3") +
  stat_summary(fun = median, geom = "line", aes(group = 1), 
               position = position_dodge(width = 0.75), 
               size = 1, color = "red3") + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 1") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.position = "none",  
        plot.title = element_text(size = 20, hjust = 0.5)) +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))


## CLUSTER 2
clust2_plot <- ggplot(c2_bc, aes(x = factor(Drug,
                                            levels = c("Low Rad","Med Rad","High Rad",
                                                       "Low Flu","Med Flu","High Flu",
                                                       "HRHF","HRLF","LRHF","LRLF",
                                                       "DMSO","No Drug")),
                                 y = Fitness)) +
  geom_boxplot(fill = "royalblue1", color = "royalblue1", alpha = 0.4,
               outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2),
              size = 2, alpha = 0.4, color = "royalblue1") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               position = position_dodge(width = 0.75),
               size = 1, color = "royalblue1") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 2") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title   = element_text(size = 20, hjust = 0.5),
        legend.position = "none") +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))

## CLUSTER 3
clust3_plot <- ggplot(c3_bc, aes(x = factor(Drug,
                                            levels = c("Low Rad","Med Rad","High Rad",
                                                       "Low Flu","Med Flu","High Flu",
                                                       "HRHF","HRLF","LRHF","LRLF",
                                                       "DMSO","No Drug")),
                                 y = Fitness)) +
  geom_boxplot(fill = "palegreen2", color = "palegreen2", alpha = 0.4,
               outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2),
              size = 2, alpha = 0.4, color = "palegreen2") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               position = position_dodge(width = 0.75),
               size = 1, color = "palegreen2") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 3") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title   = element_text(size = 20, hjust = 0.5),
        legend.position = "none") +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))


## CLUSTER 4
clust4_plot <- ggplot(c4_bc, aes(x = factor(Drug,
                                            levels = c("Low Rad","Med Rad","High Rad",
                                                       "Low Flu","Med Flu","High Flu",
                                                       "HRHF","HRLF","LRHF","LRLF",
                                                       "DMSO","No Drug")),
                                 y = Fitness)) +
  geom_boxplot(fill = "orange1", color = "orange1", alpha = 0.4,
               outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitter(width = 0.2),
              size = 2, alpha = 0.4, color = "orange1") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               position = position_dodge(width = 0.75),
               size = 1, color = "orange1") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "Cluster 4") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 5),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title   = element_text(size = 20, hjust = 0.5),
        legend.position = "none") +
  scale_y_continuous(breaks = seq(-2, 3, by = 2), limits = c(-3, 4), expand = c(0, 0))



jpeg("c1_ssd.jpeg", width = 10000, height = 2500, res = 600)
print(clust1_plot)
dev.off()


jpeg("c2_ssd.jpeg", width = 10000, height = 2500, res = 600)
print(clust2_plot)
dev.off()

jpeg("c3_ssd.jpeg", width = 10000, height = 2500, res = 600)
print(clust3_plot)
dev.off()

jpeg("c4_ssd.jpeg", width = 10000, height = 2500, res = 600)
print(clust4_plot)
dev.off()


###################################################
###################################################
##################################################

#Figure6 (bottom plots) for environment loading

###Dimesnion 1 for Env(Figure6_B)
#Build a long data frame with SVD dimension1
df_long_c1 <- data.frame(Environment = rownames(environment_loadings),Value = environment_loadings[, 1],
                         Measurement = "SVD Loadings",row.names   = NULL)
#Filter for the desired environments
desired_envs <- c("No Drug", "DMSO", "High Flu", 
                  "High Rad", "HRHF", "LRHF")
df_long_c1 <- df_long_c1 %>%
  filter(Environment %in% desired_envs) %>%
  mutate(Environment = factor(Environment, levels = desired_envs))

jpeg("env_load_d1_new.jpeg", width = 8000, height = 2000, res = 600)
ggplot(df_long_c1, aes(x = Environment, y = Measurement, fill = Value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Value") +
  labs(title = "",
       x = "Environment",
       y = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        legend.title = element_text(size = 14),  
        legend.text  = element_text(size = 12),  
        legend.key.size = unit(1, "cm"))
dev.off()

###Dimesnion 2 for Env(Figure6_C)
#Build a long data frame with SVD dimension2
df_long_c2 <- data.frame(Environment = rownames(environment_loadings),Value = environment_loadings[, 2],
                         Measurement = "SVD Loadings",row.names   = NULL)
#Filter for the desired environments
desired_envs <- c("Low Rad", "Med Rad", "High Rad",
                  "Low Flu", "Med Flu", "High Flu")
df_long_c2 <- df_long_c2 %>%
  filter(Environment %in% desired_envs) %>%
  mutate(Environment = factor(Environment, levels = desired_envs))

jpeg("env_load_d2_new.jpeg", width = 8000, height = 2000, res = 600)
ggplot(df_long_c2, aes(x = Environment, y = Measurement, fill = Value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Value") +
  labs(title = "",
       x = "Environment",
       y = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        legend.title = element_text(size = 14),  
        legend.text  = element_text(size = 12),  
        legend.key.size = unit(1, "cm"))
dev.off()


###Dimesnion 3 for Env(Figure6_D)
#Build a long data frame with SVD dimension3
df_long_c3 <- data.frame(Environment = rownames(environment_loadings),Value = environment_loadings[, 3],
                         Measurement = "SVD Loadings",row.names   = NULL)
#Filter for the desired environments
desired_envs <- c("No Drug","Low Rad", "Med Rad",
                  "Low Flu", "Med Flu", "High Flu")
df_long_c3 <- df_long_c3 %>%
  filter(Environment %in% desired_envs) %>%
  mutate(Environment = factor(Environment, levels = desired_envs))

jpeg("env_load_d3_new.jpeg", width = 8000, height = 2000, res = 600)
ggplot(df_long_c3, aes(x = Environment, y = Measurement, fill = Value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Value") +
  labs(title = "",
       x = "Environment",
       y = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        legend.title = element_text(size = 14),  
        legend.text  = element_text(size = 12),  
        legend.key.size = unit(1, "cm"))
dev.off()


###Dimesnion 4 for Env(Figure6_E)
#Build a long data frame with SVD dimension4
df_long_c4 <- data.frame(Environment = rownames(environment_loadings),Value = environment_loadings[, 4],
                         Measurement = "SVD Loadings",row.names   = NULL)
#Filter for the desired environments
desired_envs <- c("Low Rad", "Med Rad", "High Rad",
                  "Low Flu", "Med Flu", "High Flu")
df_long_c4 <- df_long_c4 %>%
  filter(Environment %in% desired_envs) %>%
  mutate(Environment = factor(Environment, levels = desired_envs))

jpeg("env_load_d4_new.jpeg", width = 8000, height = 2000, res = 600)
ggplot(df_long_c4, aes(x = Environment, y = Measurement, fill = Value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Value") +
  labs(title = "",
       x = "Environment",
       y = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        legend.title = element_text(size = 14),  
        legend.text  = element_text(size = 12),  
        legend.key.size = unit(1, "cm"))
dev.off()


##################################################################
##################################################################
##################################################################


##Figure 6_fitness profiles


#fitness profiles of mutants in environment with high loading weights in first dimension
# Filter to show only the selected environments
selected_envs <- c("No Drug", "DMSO", "High Flu", "High Rad", "HRHF", "LRHF")

c2_bc_subset <- c2_bc %>% filter(Drug %in% selected_envs)

# Create a fitness profile plot for Cluster 2
jpeg("dimension1_fitprof.jpeg", width = 8000, height = 4500, res = 600)
ggplot(c2_bc_subset, aes(x = factor(Drug, levels = selected_envs), y = Fitness)) +
  geom_boxplot(fill = "palegreen2", color = "palegreen2", alpha = 0.4, outlier.shape = NA) +
  geom_jitter(color = "palegreen4", position = position_jitter(width = 0.2), size = 3, alpha = 0.8) +
  stat_summary(fun = median, geom = "line", aes(group = 1), size = 1, color = "palegreen2") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 10),
        axis.text.y = element_text(size = 20),
        legend.position = "none")+
  scale_y_continuous(breaks = seq(-1, 3, by = 1), limits = c(-1.5, 3.1), expand = c(0, 0))
dev.off()



#fitness profiles of mutants in environment with high loading weights in second dimension
# Filter to show only the selected environments
selected_envs <- c("Low Rad", "Med Rad", "High Rad", "Low Flu", "Med Flu", "High Flu")

# Combine data from clusters 1 and 2
combined_bc_c1.2 <- bind_rows(
  c1_bc %>% mutate(Cluster = "Cluster 1"),
  c2_bc %>% mutate(Cluster = "Cluster 2"))

c12_bc_subset <- combined_bc_c1.2 %>% filter(Drug %in% selected_envs)

jpeg("dimension2_fitprof.jpeg", width = 8000, height = 4500, res = 600)
ggplot(c12_bc_subset, aes(x = factor(Drug, levels = selected_envs), y = Fitness, fill = Cluster)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0)) +
  geom_jitter(aes(color = Cluster), position = position_jitter(width = 0.2), size = 2, alpha = 0.6) +
  stat_summary(fun = median, geom = "line", aes(group = Cluster, color = Cluster), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 10),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 15),
        legend.position = "bottom") +
  scale_fill_manual(values = c("Cluster 2" = "palegreen2", "Cluster 1" = "orange1")) +
  scale_color_manual(values = c("Cluster 2" = "palegreen4", "Cluster 1" = "darkorange3"))
dev.off()






#fitness profiles of mutants in environment with high loading weights in third dimension
# Filter to show only the selected environments
selected_envs <- c("No Drug","Low Rad", "Med Rad", "Low Flu", "Med Flu", "High Flu")

c4_bc_subset <- c4_bc %>% filter(Drug %in% selected_envs)

# Create a simplified plot for Cluster 4
jpeg("dimension3_fitprof.jpeg", width = 8000, height = 4500, res = 600)
ggplot(c4_bc_subset, aes(x = factor(Drug, levels = selected_envs), y = Fitness)) +
  geom_boxplot(fill = "red3", color = "red3", alpha = 0.4, outlier.shape = NA) +
  geom_jitter(color = "red4", position = position_jitter(width = 0.2), size = 3, alpha = 0.8) +
  stat_summary(fun = median, geom = "line", aes(group = 1), size = 1, color = "red3") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 10),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 15),
        legend.position = "none")+
  scale_y_continuous(breaks = seq(-1, 3, by = 1), limits = c(-1.9, 3.1), expand = c(0, 0))
dev.off()






#fitness profiles of mutants in environment with high loading weights in dimension 4
# Filter to show only the selected environments
selected_envs <- c("Low Rad", "Med Rad", "High Rad", "Low Flu", "Med Flu", "High Flu")
filtered_bc_c3 <-  c3_bc%>% filter(Drug %in% selected_envs)


jpeg("dimension4_fitprof.jpeg", width = 8000, height = 4500, res = 600)
ggplot(filtered_bc_c3, aes(x = factor(Drug, levels = selected_envs), y = Fitness)) +
  geom_boxplot(fill = "royalblue1", color = "royalblue1", alpha = 0.4, outlier.shape = NA) +
  geom_jitter(color = "royalblue3", position = position_jitter(width = 0.2), size = 3, alpha = 0.8) +
  stat_summary(fun = median, geom = "line", aes(group = 1), size = 1, color = "royalblue1") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 10),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 15),
        legend.position = "none")+
  scale_y_continuous(breaks = seq(-1, 3, by = 1), limits = c(-1.9, 3.1), expand = c(0, 0))
dev.off()


####################################################
####################################################
####################################################


#Loading the fitness data

SVD_real <- read.csv("c:/SVD_final/SVD_paper/Small_Fitness_Table_all12cond_9may23.csv",header = T)
names(SVD_real) <- c("barcode","genotype_full","genotype","condition","true_fitness")
svd_cluster <- read.csv("c:/SVD_final/SVD_paper/svd_p.csv",header = T)
svd_cluster <- svd_cluster[,c(1,6)]
svd_cluster <- unique(svd_cluster)
SVD_real <- left_join(SVD_real,svd_cluster,by = c("barcode"))



##Correlation between environment for Figure S5

# Prepare the data in a wide format and reorder columns
custom_order <- c("Low Rad", "Med Rad", "High Rad", 
                  "Low Flu", "Med Flu", "High Flu", 
                  "HRHF", "HRLF", "LRHF", "LRLF",
                  "DMSO", "No Drug")

# Reorganize the columns in the desired order
fitness_wide <- SVD_real %>%
  select(barcode, condition, true_fitness) %>%
  spread(key = condition, value = true_fitness) %>%
  select(barcode, all_of(custom_order))  

# Define function to color panels according to correlation with a gradient
cor_func <- function(data, mapping, method = 'pearson', symbol = "Corr:\n", ...) {
  # Extract x and y variables
  x <- eval_data_col(data, mapping$x)
  y <- eval_data_col(data, mapping$y)
  
  # Calculate the correlation
  corr <- cor(x, y, method = method, use = 'complete.obs')
  
  # Define color gradient function for the range -1 to +1
  colFn <- colorRampPalette(c("firebrick", "white", "dodgerblue"), interpolate = 'spline')
  
  # Generate the color for the correlation value
  fill <- colFn(100)[findInterval(corr, seq(-1, 1, length = 100))]
  
  # Display correlation text with colored background
  ggally_text(
    label = paste(symbol, round(corr, 2)), 
    mapping = aes(),
    xP = 0.5, yP = 0.5,
    color = 'black',...) + 
    theme_void() +
    theme(panel.background = element_rect(fill = fill))
}

# Create the pair plot
pair_plot <- ggpairs(fitness_wide %>% select(-barcode),
                     upper = list(continuous = wrap(cor_func, method = 'pearson', symbol = "Corr:\n")), # Upper with gradient colored correlations
                     lower = list(continuous = function(data, mapping, ...) {
                       ggally_smooth_lm(data = data, mapping = mapping)  # Lower: scatterplot with regression line
                     }),
                     diag = list(continuous = function(data, mapping, ...) {
                       ggally_densityDiag(data = data, mapping = mapping)  # Diagonal: density plots
                     }))

print(pair_plot)

# Save the plot as an JPG
jpeg("pair_plot_figure_S5.jpeg", width = 6000, height = 6000, res = 600)
print(pair_plot)
dev.off()


cor_table <- data.frame(Environment = c("High Rad", "Med Rad", "No Drug", "DMSO","Low Rad", "High Flu", "Med Flu", "Low Flu"),
                        cor = c(0.84, 0.84, 0.80, 0.80, 0.79, 0.74, 0.74, 0.68))



ord <- cor_table %>% arrange(desc(cor)) %>% pull(Environment)
cor_table <- cor_table %>% mutate(Environment = factor(Environment, levels = ord))

# Dot plot for paired correlation
p_cor <- ggplot(cor_table, aes(x = Environment, y = cor)) +
  geom_point(size = 12) +
  scale_y_continuous(limits = c(0.65, 0.85), breaks = seq(0.65, 0.85, 0.1)) +
  labs(x = NULL, y = "Highest pairwise correlation") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 25),
        axis.text.y = element_text(size = 35), 
        axis.title.x = element_text(size = 40), 
        axis.title.y = element_text(size = 35)) 
print(p_cor)
ggsave("env_correlation_dotplot_figure_S5.png", p_cor, width = 10, height = 7.5, dpi = 600)


#####################################################################################
#####################################################################################
#####################################################################################


##Figure_S3

#fitness profiles of GMM clusters for cluster 1 and 6 based on previous study by schmidlin et al. 2024 elife

cluster6_fitness_notnorm <- subset(SVD_real,gmm %in% "6")
cluster6_fitness_notnorm <- subset(cluster6_fitness_notnorm,condition %in% c("No Drug","Low Flu", "Med Flu","High Flu","LRLF"))
cluster3_fitness_notnorm <- subset(SVD_real,gmm %in% "3")
cluster3_fitness_notnorm <- subset(cluster3_fitness_notnorm,condition %in% c("No Drug","Low Flu", "Med Flu","High Flu","LRLF"))



cluster6_plot <- ggplot(cluster6_fitness_notnorm,aes(x = factor(condition,levels = c("No Drug", "Low Flu", "Med Flu",
                                                                    "High Flu", "LRLF")),y = true_fitness)) + 
  geom_boxplot(color = "#FDAE61", fill = "#FDAE61",alpha = 0.5, outlier.shape = NA) +
  geom_jitter(color = "#FDAE61",position = position_jitter(width = 0.2, height = 0),size = 2, alpha = 0.7) +
   # Median line for linking boxplots
  stat_summary(fun = median, aes(group = 1),geom = "line", color = "#FDAE61", size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "cluster6") +
  theme_bw() +
  scale_y_continuous(breaks = seq(-2, 2, by = 2),limits = c(-2.5, 2.5),expand = c(0, 0)) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
    axis.text.y = element_text(size = 25),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    plot.title = element_text(size = 20, hjust = 0.5))



#cluster3 in Figure S3 labeled as cluster1!

cluster3_plot <- ggplot(cluster3_fitness_notnorm,aes(x = factor(condition,levels = c("No Drug", "Low Flu", "Med Flu",
                                                                                    "High Flu", "LRLF")),y = true_fitness)) + 
  geom_boxplot(color = "#5E4FA2", fill = "#5E4FA2",alpha = 0.5, outlier.shape = NA) +
  geom_jitter(color = "#5E4FA2",position = position_jitter(width = 0.2, height = 0),size = 2, alpha = 0.7) +
  # Median line for linking boxplots
  stat_summary(fun = median, aes(group = 1),geom = "line", color = "#5E4FA2", size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "Environment", y = "True Fitness", title = "cluster6") +
  theme_bw() +
  scale_y_continuous(breaks = seq(-2, 2, by = 2),limits = c(-2.5, 2.5),expand = c(0, 0)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.text.y = element_text(size = 25),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title = element_text(size = 20, hjust = 0.5))


################################################################
###############################################################
################################################################


## Figure_S6 for LRHF 

file_path <- "c:/SVD_final/SVD_paper/means_7to4_drop_High Flu.csv"
dropped_hf <- process_svd_data(file_path)

# Accessing the prepared data and R-squared results
E7_data <- dropped_hf$prepared_data
E7_data <- subset(E7_data, condition %in% c("HRHF","HRLF","LRHF","LRLF"))
r_squared_7E_model <- dropped_hf$r_squared_results
E7_data <- as.data.frame(E7_data)
E8_data <- as.data.frame(E8_data)

E7_data_1 <- E7_data %>% mutate(true_fitness = round(true_fitness, 6))
E8_data_1 <- E8_data %>% mutate(true_fitness = round(true_fitness, 6))
# Combine the 7E and 8E model and calculate improvement by adding High Flu in training set
combined_results <- improvement_calc(E8_data_1, E7_data_1)


results_groups <- pred_error_clustering(combined_results, condition_value = "LRHF", n = 50) 

# Top over and under predicted(High Flu-LRHF)
top_50_over <- results_groups$top_n_over
bottom_50_over <- results_groups$bottom_n_over
top_50_under <- results_groups$top_n_under
bottom_50_under <- results_groups$bottom_n_under

top50 <- rbind(top_50_over,top_50_under)
low50 <- rbind(bottom_50_over,bottom_50_under)


overunder_Bc <- top50[,c(4,11)]

LRHF <- subset(combined_results, condition %in% "LRHF")
df1_updated <- LRHF %>%
  left_join(overunder_Bc %>% rename(Status_new = Status),
            by = "barcode") %>%
  mutate(Status_new = ifelse(is.na(Status_new), "other", Status_new))

# volcano plot for LRHF for improvement by adding HF
volc <- ggplot(df1_updated, aes(y = -`Improvement`, x = -`T_P_E7`)) + 
  geom_point(aes(color = Status_new), alpha = 1, size = 3) + 
  labs(x = "Prediction Error",y = "Improvement\nwith High Flu in Training",subtitle = "") +
  theme_bw() + 
  scale_y_continuous(breaks = seq(-1, 1, by = 1), limits = c(-1.5, 1.5), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(-2, 2, by = 1), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Underprediction" = "blue", "Overprediction" = "red")) +
  theme(legend.position = "none",
        axis.text.x   = element_text(size = 40, vjust = 0.5, hjust = 0.5),
        axis.text.y   = element_text(size = 40),
        axis.title.x  = element_text(size = 40),
        axis.title.y  = element_text(size = 40),
        plot.title    = element_text(size = 20, hjust = 0.5),
        plot.subtitle = element_text(size = 20)) +
  annotate("point", x = -2.3, y = 1.4, color = "blue", size = 9) +
  annotate("text",  x = -2.2, y = 1.3,label = "50 Underpredicted\nmutants",hjust = 0, size = 11, color = "black") +
  annotate("point", x =  0.19, y = 1.4, color = "red", size = 9) +
  annotate("text",  x =  2.4, y = 1.3,label = "50 Overpredicted\nmutants",hjust = 1, size = 11, color = "black")

# Save the plot as an jpeg
jpeg("volc_plot33_new_LRHF.jpeg", width = 6000, height = 6000, res = 600)
print(volc)
dev.off()


prep_fitprofile_data <- fitprofile_prepare(
  top_50_over, bottom_50_over,top_50_under, bottom_50_under,
  Envo  = c("No Drug", "Low Flu", "Med Flu", "High Flu", "LRHF"), 
  notnorm_data_path = "c:/SVD_final/SVD_paper/Small_Fitness_Table_all12cond_9may23.csv"
)

top_50_over_fitprof <- prep_fitprofile_data$top_50_over
top_50_under_fitprof <- prep_fitprofile_data$top_50_under
bottom_50_over_fitprof <- prep_fitprofile_data$bottom_50_over_50_over
bottom_50_under_fitprof <- prep_fitprofile_data$bottom_50_under_50_over

###############
#######FigureS6

df_figures6 <- top_50_over_fitprof
drug_levels <- c("No Drug", "Low Flu", "Med Flu", "High Flu", "LRHF")

df_lefts6  <- df_figures6 %>% filter(Drug %in% drug_levels[1:4])
df_rights6 <- df_figures6 %>% filter(Drug == drug_levels[5])

#label format
color_vals  <- c("True" = "red3", "7E" = "green", "8E" = "lightblue")
label_vals  <- c("True" = "True Fitness", "7E" = "Prediction without High Flu", "8E" = "Prediction with High Flu")

#Left panel(ND - LF - MF - HF)
p_lefts6 <- ggplot(df_lefts6,aes(x = factor(Drug, levels = drug_levels[1:4]),y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  scale_color_manual(values = color_vals) +
  scale_fill_manual(values = color_vals) +
  labs(x = NULL, y = "Fitness") +
  theme_bw() +
  theme(legend.position  = "none",
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.text.y = element_text(size = 40),
        axis.title.x = element_text(size = 30),
        axis.title.y = element_text(size = 40))

#Right panel(LRHF)
p_rights6 <- ggplot(df_rights6,aes(x = factor(Drug, levels = drug_levels[5]),y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.5, 2.5), expand = c(0, 0)) +
  scale_color_manual(name = NULL, values = color_vals,labels = label_vals) +
  scale_fill_manual(name   = NULL,values = color_vals,labels = label_vals) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.title.x = element_blank(),
        legend.position  = c(-0.82, 0.18),
        legend.direction = "vertical",
        legend.title = element_text(size = 30, face = "bold"),
        legend.text = element_text(size = 30),
        legend.background = element_blank())

#Combine panels
combineds6 <- p_lefts6 + p_rights6 +
  plot_layout(widths = c(4, 3)) +
  plot_annotation(theme = theme(plot.title = element_text(size = 40, face = "bold", hjust = 0.5)))
print(combineds6)

jpeg("top_50_over_combined_LRHF_figure_S6_F.jpeg", width = 8000, height = 3500, res = 600)
print(combineds6)
dev.off()



###############
#######Figures6D

df_figures6D <- top_50_under_fitprof
drug_levels <- c("No Drug", "Low Flu", "Med Flu", "High Flu", "LRHF")

df_lefts6D  <- df_figures6D %>% filter(Drug %in% drug_levels[1:4])
df_rights6D <- df_figures6D %>% filter(Drug == drug_levels[5])

#label format
color_vals  <- c("True" = "blue3", "7E" = "green", "8E" = "lightblue")
label_vals  <- c("True" = "True Fitness", "7E" = "Prediction without High Flu", "8E" = "Prediction with High Flu")

#Left panel(ND - LF - MF - HF)
p_lefts6D <- ggplot(df_lefts6D,aes(x = factor(Drug, levels = drug_levels[1:4]),y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.7, 2.7), expand = c(0, 0)) +
  scale_color_manual(values = color_vals) +
  scale_fill_manual(values = color_vals) +
  labs(x = NULL, y = "Fitness") +
  theme_bw() +
  theme(legend.position  = "none",
        axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.text.y      = element_text(size = 40),
        axis.title.x     = element_text(size = 30),
        axis.title.y     = element_text(size = 40))

#Right panel(LRHF)
p_rights6D <- ggplot(df_rights6D,aes(x = factor(Drug, levels = drug_levels[5]), y = Fitness,fill  = model,color = model)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA,position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),size = 2, alpha = 0.7) +
  stat_summary(fun = median, geom = "line", aes(group = model),
               position = position_dodge(width = 0.75), size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_y_continuous(breaks = seq(-2, 2, by = 2), limits = c(-2.7, 2.7), expand = c(0, 0)) +
  scale_color_manual(name   = NULL,values = color_vals,labels = label_vals) +
  scale_fill_manual(name   = NULL,values = color_vals,labels = label_vals) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 15),
        axis.title.x  = element_blank(),
        legend.position  = c(-0.82, 0.18),
        legend.direction = "vertical",
        legend.title = element_text(size = 30, face = "bold"),
        legend.text = element_text(size = 30),
        legend.background = element_blank())

#Combine panels
combineds6D <- p_lefts6D + p_rights6D +
  plot_layout(widths = c(4, 3)) +
  plot_annotation(theme = theme(plot.title = element_text(size = 40, face = "bold", hjust = 0.5)))
print(combineds6D)

jpeg("top_50_under_combined_LRHF_figure_S6_D.jpeg", width = 8000, height = 3500, res = 600)
print(combineds6D)
dev.off()

###########################################################
###########################################################
###########################################################

##Figure S1

#Loading the test metrics of two datasets including Shmidlin et al. elife 2024, and Kinsler et al. elife 2020
kara <- read_csv("C:/SVD_final/SVD_paper/svd_test_metrics_12E.csv") %>%
  mutate(dataset = "Kara")
kinsler <- read_csv("C:/SVD_final/SVD_paper/svd_test_metrics_45E.csv") %>%
  mutate(dataset = "Kinsler")

metrics <- bind_rows(kara, kinsler)

#Average R² per test_condition × num_conditions across iterations
avg_R2 <- metrics %>%
  group_by(dataset, test_condition, num_conditions) %>%
  summarise(meanR2 = mean(R2, na.rm = TRUE), .groups = "drop")

# Compute successive improvements, ΔR² from N-1 to N
all_diff <- avg_R2 %>%
  arrange(dataset, test_condition, num_conditions) %>%
  group_by(dataset, test_condition) %>%
  mutate(improvement = meanR2 - lag(meanR2),delta = num_conditions) %>%
  filter(!is.na(improvement), delta >= 2) %>%
  ungroup()

all_diff <- subset(all_diff,delta %in% c("2","3","4","5","6","7","8","9","10","11"))
all_diff3 <- subset(all_diff,delta %in% c("4","5","6"))



ggplot(all_diff3, aes(x = delta, y = improvement, fill = dataset, color = dataset)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, position = position_dodge(width = 0.8), aes(group = interaction(dataset, delta))) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
              size = 1.5, alpha = 0.7) +
  scale_x_continuous(breaks = 2:11) +
  labs(x = "Number of Training Environments",y = expression(Delta * R^2 ~ " Improvement"),title = "Improvement by Dataset") +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 12))


p <- ggplot(all_diff, aes(x = delta, y = improvement,fill = dataset, color = dataset)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA,position = position_dodge(width = 0.8), aes(group = interaction(dataset, delta))) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15,dodge.width = 0.8),size = 1.5, alpha = 0.7) +
  scale_x_continuous(breaks = 2:11) +
  scale_fill_manual(name = NULL,values = scales::hue_pal()(2),labels = c("12E", "45E")) +
  scale_color_manual(name = NULL,values = scales::hue_pal()(2),labels = c("12E", "45E")) +
  labs(x = "Number of Training Environments",y = expression(Delta * R^2 ~ " Improvement"),title = "Improvement by Dataset") +
  theme_bw(base_size = 14) +
  theme(legend.position = c(0.9, 0.89), 
    legend.background = element_rect(fill = "white", colour = "black"),
    plot.title = element_text(face = "bold", size = 25, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 25 ),
    axis.title.y = element_text(face = "bold", size = 30 ),
    axis.text.x = element_text(size = 25),
    axis.text.y = element_text(size = 25),
    legend.text = element_text(size = 30))

ggsave("improvement_by_dataset11.jpg",p,device = "jpeg",dpi = 600,width = 8,
       height = 6,units = "in",bg = "white",quality = 100)

############################################################
############################################################
############################################################

## Figure S4
base_path   <- "C:/SVD_final/clean code/dropped_e/"
file_prefix <- "means_dropped_"
file_suffix <- ".csv"

conditions_of_interest <- c("HRHF", "HRLF", "LRHF", "LRLF")
final_results$drop_count <- "1"

# 2 dropped environments
final_results_two <- run_dropped_env_analysis(k= 2, base_path = base_path,prefix = file_prefix,
                                              suffix = file_suffix,conditions_of_interest = conditions_of_interest,
                                              r_squared_reference_data = r_squared_8E_model, drop_count_label = "2")

# 3 dropped environments
final_results_three <- run_dropped_env_analysis(k = 3,base_path = base_path,prefix = file_prefix,
                                                suffix = file_suffix,conditions_of_interest = conditions_of_interest,
                                                r_squared_reference_data = r_squared_8E_model,drop_count_label = "3")

# Order each by ΔR2
final_results <- final_results[order(final_results$ΔR2,decreasing = TRUE), ]
final_results_two <- final_results_two[order(final_results_two$ΔR2,decreasing = TRUE), ]
final_results_three <- final_results_three[order(final_results_three$ΔR2,decreasing = TRUE), ]

# Reset rownames
rownames(final_results) <- seq_len(nrow(final_results))
rownames(final_results_two) <- seq_len(nrow(final_results_two))
rownames(final_results_three) <- seq_len(nrow(final_results_three))

# Combine everything
final_results_combined <- rbind(final_results,final_results_two,final_results_three)

# Factor for Dropped_Condition
final_results_combined$Dropped_Condition <- factor(final_results_combined$Dropped_Condition,
                                                   levels = unique(final_results_combined$Dropped_Condition))

added_envo <- ggplot(final_results_combined,aes(x = Dropped_Condition,y = as.numeric(ΔR2),
                                                fill = Condition,color = Condition)) +
  geom_point(position = position_dodge(width = 0),size = 5, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed",color = "black") +
  facet_wrap(~ drop_count,scales = "free_x",nrow = 1) +
  labs(x = "Added Environment", y = "Prediction Improvement\nΔR²(8E - 7E)",
       title = "Effect of Added Environments on Prediction Improvement") +
  theme_bw() +
  scale_fill_manual(name = "Double Drug Environment",
                    values = c("HRHF" = "mediumpurple4","HRLF" = "mediumpurple1",
                               "LRLF" = "plum1","LRHF" = "plum3")) +
  scale_color_manual(name = "Double Drug Environment",
                     values = c("HRHF" = "mediumpurple4","HRLF" = "mediumpurple1",
                                "LRLF" = "plum1","LRHF" = "plum3")) +
  guides(fill = guide_legend(override.aes = list(size = 6)),color = guide_legend(override.aes = list(size = 6))) +
  theme(axis.text.x= element_text(angle = 90,vjust = 0.5,hjust = 0.5,size = 10),
        axis.text.y = element_text(size = 25),
        axis.title.x= element_text(size = 30),
        axis.title.y= element_text(size = 30),
        plot.title = element_text(size = 30, hjust = 0.5),
        plot.subtitle= element_text(size = 30),
        legend.text = element_text(size = 30),
        legend.title = element_blank(),
        legend.position = c(0.98, 0.95),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", color = NA))

jpeg("added_envo123_figure_S4.jpeg", width = 15000, height = 4000, res = 600)
print(added_envo)
dev.off()







