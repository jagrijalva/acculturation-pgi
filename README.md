# The invisible majority

Grijalva, Jessala A. 2026. “The Invisible Majority: Rethinking Acculturation and Incorporation.” *Politics, Groups, and Identities*. Published online November 19. [https://doi.org/10.1080/21565503.2026.2762523](https://doi.org/10.1080/21565503.2026.2762523).

This repository contains two independent R scripts. The 2016 analysis starts from the survey file. The 2006 script checks the study's preserved four-group assignment. It requires that intermediate file and covers only the verification of the fitted partition. The scripts print aggregate results to the console and leave the inputs untouched.

## Setup

Use R 4.5.3 with dplyr 1.2.0, mclust 6.1.2 and cluster 2.1.8.2 to match the tested environment. Install any missing packages in R. The following command installs the current releases.

```r
install.packages(c("dplyr", "mclust", "cluster"))
```

Run the commands below from the repository root. Each command accepts an optional path to its input file. Keep survey files and respondent-level outputs outside version control and follow the data provider's access requirements.

## 2016 replication from the CMPS survey

Obtain the R file from [ICPSR 38040, dataset 1](https://www.icpsr.umich.edu/web/ICPSR/studies/38040). Place `38040-0001-Data.rda` in `Data/Raw/` or pass its path as the final argument.

```sh
Rscript --vanilla cmps-2016.R
```

The script selects registered voters in the Hispanic or Latino quota group. It reverses the four-point identity items and standardizes complete cases within each specification. Specification A uses American and pan-Latino identity centrality. Specification B adds national-origin identity centrality. Each compares k-means, Gaussian mixtures and Ward clustering at two through five groups, using mean pairwise adjusted Rand agreement to select the number of groups. The orientation labels use the midpoint of the first two scales in both specifications. Percentages are unweighted.

The reference run retained 1,816 respondents in both specifications. Five groups maximized agreement in each. In specification A, two of the five fitted groups together accounted for the 81.6% bicultural share.

## 2006 verification from the preserved LNS partition

The survey source is [Latino National Survey, ICPSR 20862, dataset 3](https://www.icpsr.umich.edu/web/ICPSR/studies/20862). The raw ICPSR file alone cannot run this check. The required input is an authorized copy of the processed study file with the saved four-group assignments. This repository distributes code only.

Place `lns_with_clusters_k4.rda` in `Data/Processed/` or pass its path as the final argument. The script accepts the stored `lns_subset` or `bam_clustered` data frame.

```sh
Rscript --vanilla lns-2006.R
```

The script applies the study's corrected orientation labels to the saved numerical assignments. It checks sample size and group counts, then computes unweighted indicator means, standardized profiles, mean silhouette width, the Calinski–Harabasz index and the Dunn index. The reference partition has 4,785 respondents. The respective diagnostics round to 0.36, 1063.27 and 0.06.

New imputation or mixture fits can produce a different partition. The 2006 script therefore conditions on the saved assignments. It does not rerun the original imputation, model selection, bootstrap or cross-validation.
