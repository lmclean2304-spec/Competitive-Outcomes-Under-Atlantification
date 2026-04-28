library(tidyverse)

dat <- Competitions_Long_Format_Data

dat <- dat %>%
  mutate(across(c(`Focal Strain`, `Competitor Strain`, type), trimws)) %>%
  mutate(
    type   = factor(type, levels = c("mono", "co")),   # set plotting order
    Mu     = as.numeric(Mu),# make sure Mu is numeric
    Temperature = factor(Temperature)
     )

p <- ggplot(dat,
            aes(x      = `Focal Strain`,
                y      = Mu,
                colour = type)) +
  geom_jitter(position = position_dodge(width = 0.6),  # separates mono & co
             # width    = 0.25,   # horizontal jitter
            #height   = 0,      # no vertical jitter
              size     = 2,
              alpha    = 0.85) +
  scale_colour_brewer(palette = "Dark2",
                      labels   = c(mono = "Monoculture",
                                   co   = "Co-culture")) +
  labs(x = "Focal strain",
       y = "Growth rate (µ)",
       colour = NULL,
       title = "Growth rates in mono- vs co-culture") +
  theme_classic(base_size = 12)

print(p)


p_fac <- ggplot(dat,
                aes(x = type, y = Mu, colour = type)) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 0.85) +
  facet_wrap(~ `Focal Strain`, nrow = 1) +
  scale_colour_brewer(palette = "Dark2", guide = "none") +
  scale_x_discrete(labels = c(mono = "Monoculture", co = "Co-culture")) +
  labs(x = NULL, y = "Growth rate (µ)") +
  theme_classic(base_size = 12)

print(p_fac)

#with temperature
p_grid <- ggplot(dat,
                 aes(x = type, y = Mu, colour = type)) +
  geom_jitter(width  = .15, height = 0, size = 2, alpha = .85) +
  facet_grid(rows = vars(Temperature),
             cols  = vars(`Focal Strain`),
             labeller = label_both) +                    # shows value in strip
  scale_colour_brewer(palette = "Dark2",
                      labels  = c(mono = "Monoculture",
                                  co   = "Co-culture"),
                      guide   = "none") +
  labs(x = NULL, y = "Growth rate (µ)") + 
  theme_classic(base_size = 12) +
  theme(strip.text = element_text(face = "bold"),
        panel.spacing = unit(1, "lines"))

print(p_grid)
