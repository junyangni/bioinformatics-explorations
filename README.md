# Bioinformatics Explorations | Public Research Portfolio

**Junyang Ni — Biotechnology undergraduate, WUT–AMU double-degree program**

My interests are computational biology, functional genomics, and robust translational and experimental data analysis. This curated collection presents **completed exploratory analyses of publicly available research data**, with emphasis on experimental design, biological interpretation, independent validation, and reproducible computational workflows. AI-assisted coding and iterative review were used; the scripts are research snapshots rather than claims of sole manual authorship.

The case studies deliberately include negative and inconclusive results. A null or unstable result can be a useful reason to stop a hypothesis, refine an analysis, or prioritize better data. None of these studies is presented as a published paper, clinical recommendation, validated predictor, or novel causal mechanism.

## Featured case studies

| Case study | Main question and result | Files |
|---|---|---|
| AML: does combination interaction improve prediction? | 95 adult AML participants, 47 responders. Repeated patient-level cross-validation, fixed clinical covariates, matched dose-grid Bliss decomposition and unrelated-drug sensitivity control. CV AUROC for clinical+observed combination was 0.704; adding Bliss excess was 0.705. Pediatric pilot had different outcomes and dose designs, so it did not independently validate synergy. Not a treatment-selection tool. | [Analysis archive](01_aml.zip) · [Example code](01_aml_combo_pilot.py) |
| Toxicogenomics: liver histology and serum indicators | Screened 6,263 chemical–dose–time conditions in the integrated DrugMatrix/TG-GATEs resource. Strict precursor-normal to later-necrosis cases were rare, and expression did not consistently improve cross-database held-out chemical prediction. Clinical translation is not established. | [Analysis archive](02_liver_toxicology.zip) · [Example code](02_liver_toxicology_pilot.py) |
| Arabidopsis: molecular stress versus growth | 89 primary accessions and six accessions in a separate experiment from the same research group. A stress score detected exposure in 88/89 primary accessions, but the primary held-out mature leaf-area MAE changed from 0.2119 to 0.2154 with the score. No stable functional prediction gain. Five shared accessions were excluded from training for the independent-experiment check. | [Analysis archive](03_plant_drought.zip) · [Example code](03_plant_drought_growth_prediction.py) |
| Yeast: respiration expression and actual growth | Matched expression and growth in 501 strains, then 912 strains after a control-gene missingness sensitivity check. Leave-genetic-cluster-out RMSE in the larger analysis was 0.36244 versus 0.36260 with the RNA score. No robust incremental value for the specified functional endpoint. | [Analysis archive](04_yeast_respiration.zip) · [Example code](04_yeast_respiration_natural_sensitivity.py) |
| GCK: orthogonal functional-assay evidence | Compared published fixed activity and abundance thresholds against independent kinetic and thermal stability measurements. In the strict 16-variant subset, adding abundance produced only one additional correct positive with no false-positive reduction; insufficient incremental evidence. Functional classification is not clinical pathogenicity. | [Analysis archive](05_gck.zip) · [Example code](05_gck_pilot.py) |
| Collagen production and uptake: cross-screen comparison | Compared 99 intersecting transcription factors in distinct collagen-related assays. None of the four apparent dual-function candidates had FDR-supported positive uptake effects. The assays measure different functions and cannot establish net tissue turnover or a therapeutic effect. | [Analysis archive](06_fibrosis.zip) · [Example code](06_fibrosis_pilot.py) |
| Normothermic liver perfusion: early RNA changes | 36 paired livers in the larger cohort and six independent donors in the external cohort. The proposed relative metabolic/transport signal was not reproducibly associated with viability. Endpoints differ between cohorts; not a validated transplant predictor. | [Analysis archive](07_liver_perfusion.zip) · [Example code](07_liver_perfusion_pilot.py) |
| Cystic fibrosis: early expression and late outcome | 20 complete donor trajectories. Leave-donor-out ridge comparison found no gain from adding early RNA marker changes to clinical measurements for later lung function or sinus opacification. No independent same-endpoint trajectory cohort was verified. | [Analysis archive](08_cf_response.zip) · [Example code](08_cf_response_cf_pilot.py) |
| Doxorubicin: low-exposure signal versus measured injury | Donor-held-out analyses of published cell-line functional measurements, comparing a transcriptomic panel with a simpler measured endpoint. The improvement was small and inconsistent across exposure comparisons; the six-person external dataset did not support stable transfer. This is not a clinical risk prediction. | [Analysis archive](09_dox_cardiotoxicity.zip) · [Example code](09_dox_cardiotoxicity_screen.py) |

## Portfolio scope

9 stopped exploratory case studies, 23 archived scripts, and 9 screened result files. Some files are successive versions, not independent studies.

## How to review the work

1. Select a case study above. Its ZIP preserves the original script layout and provides a short description of the public dataset and decision.
2. Open the representative script directly in GitHub for an example of the computational analysis.
3. Consult the [data source index](DATA_SOURCES.csv) and [project index](PROJECTS.csv). Data remain attributable to the original authors and databases.
4. Download permitted inputs, install the appropriate Python/R dependencies, and adapt any historical locations or preprocessing steps before continuing. The complete raw source matrices are not bundled. No claim is made that each historical workflow runs without configuration.

This public release excludes individual-level human records, raw third-party inputs, information with uncertain redistribution rights, unpublished manuscript drafts, and ongoing work. Aggregate result files are derived analyses, not original data collections. Please respect the original data licenses and cite the source publication.

**Selected metrics:** [Adult AML cross-validation results](01_aml_cv_summary.csv) · [Paired performance comparison](01_aml_paired_cv.csv)

**Last curated:** 29 December 2026.
