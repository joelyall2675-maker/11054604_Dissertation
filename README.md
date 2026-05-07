# 11054604_Dissertation
Datasets and R scripts used in the attached dissertation to analyse the water quality and benthic macroinvertebrate community composition of the River Petteril. 

# Datasets
Four datasets are included:

*WaterQualityData_transposeed.csv* - physicochemical data, arranged by sampling month and siteID 

*InvertData_transposed.csv* - benthic macroinvertebrate data, arranged by sampling month and siteID

*Invert_WHPT_ASPT.csv* - Whalley Hawkes Paisley Trigg (WHPT) Assigned Score per Taxon (ASPT) and number of taxa (NTAXA) scores, arranged by sampling month and siteID

*RE_calcs.csv* - calculations of nitrate and phosphate removal efficiencies for the retention ponds

# R Scripts
Six R scripts are included:
*QQ_plots.R* - Normal distribution assessment of benthic macroinvertebrate data, using quantile-quantile plots and Shapiro-Wilk tests

*PC_analyses.R* - Principal component analyses of 1) river sites and 2) tributary and pond sites, with stepwise backward regression included

*WQ_data_visualisation.R* - Spatial and temporal visualisation of conductivity, nitrate, phosphate, DO ppm and DO percent data by watershed

*NMDS_ordination.R* - Non-metric multidimensional scaling ordination of macroinvertebrate community data with embedded PERMANOVA analysis

*Invert_data_statistical_analysis.R* - Wilcoxon rank-sum and Kruskal-Wallis tests comparing watershed and sampling month for total abundance, EPT%, Ephemeroptera, Plecoptera and Trichoptera

*WHPT_statistical_analysis.R* - Wilcoxon rank-sum and Kruskal Wallis for WHPT-ASPT and NTAXA scores
