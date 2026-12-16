Full Community Metabolites
================
Karis Moon
2026-12-13

- [Import data](#import-data)
- [Find metabolite contributions for each
  microbe](#find-metabolite-contributions-for-each-microbe)

# Import data

``` r
# Libraries
library(readxl)
library(tidyverse)
library(janitor)
library(dplyr)

metabolic_result_full_community_path <- "../data/METABOLIC_result_full_community.xlsx"

df_HMMHitNum <- read_excel(metabolic_result_full_community_path, sheet = "HMMHitNum")
df_FunctionHit <- read_excel(metabolic_result_full_community_path, sheet = "FunctionHit")
```

``` r
df_HMMHitNum <- df_HMMHitNum %>% 
  clean_names() %>% 
  rename(gene_function = 'function')
```

Define microbe names for later use throughout

``` r
microbes <- c(
  "chitinophaga",
  "koribacteraceae",
  "parvibaculum",
  "propionicimonas",
  "rhodomicrobium",
  "rhodopseudomonas",
  "sporomusa",
  "terracidiphilus"
)
```

# Find metabolite contributions for each microbe

``` r
df_products <-
  df_HMMHitNum %>% 
  select(
    product,
    contains("_presence")
  ) %>% 
  mutate(
    across(
      contains("_presence"),
      ~ if_else(.x == "Present", product, "")
    )
  ) %>%
  select(-product) %>% 
  separate_longer_delim(everything(), delim = ";") %>%
  summarize(
    chitinophaga = n_distinct(chitinophaga_hmm_presence),
    koribacteraceae = n_distinct(koribacteraceae_hmm_presence),
    parvibaculum = n_distinct(parvibaculum_hmm_presence),
    propionicimonas = n_distinct(propionicimonas_hmm_presence),
    rhodomicrobium = n_distinct(rhodomicrobium_hmm_presence),
    rhodopseudomonas = n_distinct(rhodopseudomonas_hmm_presence),
    sporomusa = n_distinct(sporomusa_hmm_presence),
    terracidiphilus = n_distinct(terracidiphilus_hmm_presence)
    ) %>% 
  pivot_longer(
    everything(),
    names_to = "microbe",
    values_to = "unique_metabolites_produced"
  ) %>% 
  arrange(desc(unique_metabolites_produced)) %>% 
  mutate(proportion_of_total = unique_metabolites_produced / sum(unique_metabolites_produced))

df_products
```

    ## # A tibble: 8 × 3
    ##   microbe          unique_metabolites_produced proportion_of_total
    ##   <chr>                                  <int>               <dbl>
    ## 1 rhodopseudomonas                          89              0.178 
    ## 2 rhodomicrobium                            77              0.154 
    ## 3 parvibaculum                              73              0.146 
    ## 4 koribacteraceae                           64              0.128 
    ## 5 chitinophaga                              62              0.124 
    ## 6 sporomusa                                 55              0.110 
    ## 7 terracidiphilus                           46              0.0918
    ## 8 propionicimonas                           35              0.0699

``` r
# glimpse(df_HMMHitNum)

df_HMMHitNum %>% 
  select(contains("_presence")) %>%
  summarize(
    chitinophaga = sum(chitinophaga_hmm_presence == "Present"),
    koribacteraceae = sum(koribacteraceae_hmm_presence == "Present"),
    parvibaculum = sum(parvibaculum_hmm_presence == "Present"),
    propionicimonas = sum(propionicimonas_hmm_presence == "Present"),
    rhodomicrobium = sum(rhodomicrobium_hmm_presence == "Present"),
    rhodopseudomonas = sum(rhodopseudomonas_hmm_presence == "Present"),
    sporomusa = sum(sporomusa_hmm_presence == "Present"),
    terracidiphilus = sum(terracidiphilus_hmm_presence == "Present")
  ) %>% 
  pivot_longer(
    cols = everything(),
    names_to = "microbe",
    values_to = "counts"
  ) %>% 
  mutate(microbe = fct_reorder(microbe, counts)) %>% 
  ggplot(aes(microbe, counts)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
```

![](metabolites_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->
