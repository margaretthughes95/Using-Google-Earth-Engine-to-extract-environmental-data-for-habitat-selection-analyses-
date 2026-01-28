# Using-Google-Earth-Engine-to-extract-environmental-data-for-habitat-selection-analyses-
This repository will include Google Earth Engine (GEE) code that was used to extract different environmental variables for habitat selection analyses in wildlife. Data used throughout scripts will be mixed between publicly available data and sensitive location data (not publicly available).   

This repository contains Google Earth Engine (GEE) scripts used to extract environmental variables for wildlife habitat selection analyses. These scripts support work completed during my PhD (https://dx.doi.org/10.11575/PRISM/50786) and subsequent publications.

**Data Sources:** 
The data processed here is a mix of publicly available information and sensitive location data (not publicly available). Comprehensive descriptions of all environmental data can be found in the supplementary materials of the linked publications.

***GEE Datasets:*** Predominantly used for dynamic environmental variables.

***Natural Resources Canada (CanVec):*** Vector data (following: (1) http://ftp.geogratis.gc.ca/pub/nrcan_rncan/vector/canvec/shp/Transport/, (2) http://ftp.geogratis.gc.ca/pub/nrcan_rncan/vector/canvec/shp/Res_MGT, and (3) http://ftp.geogratis.gc.ca/pub/nrcan_rncan/vector/canvec/shp/Land). 

**Workflow & Computational Constraints:**
Because I worked with large datasets (approx. 30.7 GB), the data was partitioned into smaller groups to accommodate the memory constraints of free GEE accounts and ensure reasonable processing times (though extraction could still exceed 7 days). Post-extraction, data was merged and formatted in R using the Arc computer cluster (University of Calgary). For specific manuscript analyses, please refer to my other repositories (note: some are currently under development).

Our goal was to evaluate habitat selection of caribou, and we did this using Resource Selection Functions (RSFs). The GPS telemetry data includes both "used" and "available" points. Due to the temporal scale of our data, running Step Selection Functions (SSF) would have required dropping a significant number of individuals.

***To address this while maintaining temporal accuracy:***

*Random Sampling:* We sampled random points within a 550m buffer around each "used" location.

*Temporal Matching:* This allowed us to assign each "available" point the exact same date as its corresponding "used" location.

*Dynamic Variables:* This approach ensured we sampled the relevant values for temporally dynamic variables (e.g., Canopy Cover, EVI, Snow-Water Equivalent) on the specific day (or as close to when) they occurred, rather than relying on broader seasonal averages.

This repository will be updated periodically as I continue through analyses, however I still feel I am a *'beginner'* when it comes to coding (especially when it comes to GEE), and there are likely way more efficient ways to acheive the above. In saying that, should there be any questions related to these scripts (or perhaps you have advice) please feel free to contact me, and I will do my best to answer: margaret.hughes@ucalgary.ca
