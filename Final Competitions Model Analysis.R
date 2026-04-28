
install.packages("pbkrtest")
library(lme4)
library(lmerTest)
library(emmeans)
library(pbkrtest)
library(dplyr)
comp<- Competitions_Long_Format_Data
names(comp)

comp<- comp%>%
  rename(
    focal_strain = 'Focal Strain',
    comp_strain = 'Competitor Strain',
  )
comp <- comp%>%
  rename(
    well = '12well'
  )
comp

#Run a full model with all possible factors
mod1 <- lmer(Mu~focal_strain*comp_strain*Inside*Temperature+(1|well), data = comp)
summary(mod1)

#Effect of location in the well 'Inside' is not significant, so I am going to 
#drop it from the model

mod2 <- lmer(Mu~focal_strain*comp_strain*Temperature+(1|well), data = comp)
summary(mod2)
#check homogeneity of variance and normality of residuals
par(mfrow = c(2,2))
plot(mod2)
qqnorm(residuals(mod2))
par(mfrow = c(1,1))

#convert with emmeans
#nesting stops it from making K1912 - 1085/20 comparisons
emm2 <- emmeans(mod2,~comp_strain|focal_strain*Temperature, 
                nesting = "comp_strain %in% focal_strain")
pairs(emm2)


#plot the pairwise comparisons
emm2_plot <- as.data.frame(emmeans(mod2, ~ comp_strain | focal_strain * Temperature,
                                   nesting = "comp_strain %in% focal_strain"))
pd <- position_dodge(width = 0.4)
emm2_plot <- emm2_plot |>
  mutate(
    focal_disp = fct_recode(focal_strain,
                            "CCAP\n1085/20" = "1085/20")   
  )

ggplot(emm2_plot,
       aes(x      = focal_disp,          
           y      = emmean,
           colour = comp_strain,
           fill   = comp_strain)) +
  geom_vline(xintercept = seq_along(levels(emm2_plot$focal_disp)),
             colour = "grey85", linewidth = .3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0, linewidth = .8,
                position = pd) +
  geom_point(shape = 21, size = 3.5, stroke = 1,
             position = pd) +
  

scale_colour_manual(
  values = c("1085/20" = "darkred",
             "K1912"   = "darkorange2",
             "UIO 483" = "cornflowerblue"),
  labels = c("1085/20" = "CCAP\n1085/20",
             "K1912"   = "K1912",
             "UIO 483" = "UIO 483"),
  name   = "Competitor\nstrain"
) +
  scale_fill_manual(
    values = c("1085/20" = "#8B0000",
               "K1912"   = "darkorange2",
               "UIO 483" = "cornflowerblue"),
    labels = c("1085/20" = "CCAP\n1085/20",
               "K1912"   = "K1912",
               "UIO 483" = "UIO 483"),
    name   = "Competitor\nstrain"
  ) +
  
  facet_wrap(~ Temperature, nrow = 1,
             labeller = label_bquote(T == .(Temperature)*degree*C)) +
  labs(x = "Focal Strain",
       y = "Growth Rate μ (day⁻¹)") +
  coord_cartesian(ylim = c(-0.5, NA)) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "bottom",
    strip.text.x       = element_text(face = "bold"),
    axis.text.x        = element_text(angle = 45, hjust = 1)
  )
while (!is.null(dev.list())) dev.off()
