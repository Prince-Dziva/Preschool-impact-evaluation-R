# Long-term effects of a preschool programme (R code sample)

Cleaning, merging and analysis of a two-round panel from a
cluster-randomised preschool evaluation. Data are simulated.

**Run:** open `code_sample.R`, set the folder path in `setwd()`,
and run. Packages: fixest, ggplot2.

**Steps:** clean baseline and follow-up (duplicates, IDs, missing codes,
PII removal) → merge → attrition and balance checks → ITT effects with
SEs clustered by community, IPW for attrition, BH-adjusted p-values →
heterogeneity by sex → figure.

Author: Prince Dziva. I used an AI assistant while writing this code;
I ran and checked all results myself.
