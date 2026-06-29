# Chickpea-metabolomics
R scripts for data processing for an untargeted metabolomics study.

================================================================================
README
Chickpea RGB-light untargeted metabolomics: R analysis scripts
================================================================================

Author:        Luis Fernando Perez Hernandez
Contact:       luisfernandoperezhernandezibt@gmail.com
ORCID:         https://orcid.org/0009-0007-9830-326X 
Affiliation:   TEC
Version:       1.0
Date:          29/06/2026
License:       MIT


--------------------------------------------------------------------------------
1. OVERVIEW
--------------------------------------------------------------------------------
This repository contains the R scripts used for data processing and visualization
for untargeted LC-MS metabolomics dataset of chickpea (Cicer arietinum L.).


--------------------------------------------------------------------------------
2. TREATMENT / SAMPLE CODES
--------------------------------------------------------------------------------
Light colour:  B = Blue, G = Green, R = Red
Intensity:     H = High, L = Low

  BH = Blue, High intensity        GL = Green, Low intensity
  BL = Blue, Low intensity         RH = Red, High intensity
  GH = Green, High intensity       RL = Red, Low intensity
  CD = Control, Dark               CS = Control, Sunlight (reference control)
  MEOH = methanol blank (used for blank subtraction, then removed)


--------------------------------------------------------------------------------
3. FILE LIST
--------------------------------------------------------------------------------
01_xcms_preprocessing.R
    XCMS-based raw-data.
    - Reads raw .mzML files, performs peak picking (CentWave), retention-time
      alignment (Obiwarp), correspondence/grouping (peak density) and gap
      filling.
    - Blank subtraction using the MEOH blank.
    - Analysis: feature summary, ANOVA-based feature ranking, PCA,
      hierarchical-clustering heatmaps, and PAM clustering.
    - Also builds the offline chickpea compound library (cam.qs / plant_cam.json)
      and runs an initial offline mummichog test.
   
02_mummichog_gsea_batch_enrichment.R
    Batch functional analysis with mummichog v2 + GSEA (MetaboAnalystR).




--------------------------------------------------------------------------------
4. EXECUTION ORDER
--------------------------------------------------------------------------------
Run the scripts in numerical order:

    01  ->  02  



--------------------------------------------------------------------------------
5. LICENSE
--------------------------------------------------------------------------------

MIT

--------------------------------------------------------------------------------
