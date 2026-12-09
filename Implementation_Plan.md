# Implementation Plan: KDM5D Expression and KDM5C Dependency in Male-Derived Cancer Cell Lines

**Course:** BIOM/CIS/MTR 5350  
**Dataset:** DepMap Public 26Q3  
**Approach:** Human + AI  
**Planning Date:** December 8, 2026

## 1. Research Question and Hypothesis

**Research Question:** Is lower KDM5D expression associated with stronger genetic dependency on KDM5C in male-derived cancer cell lines, and does this association persist after accounting for cancer lineage?

My current laboratory research involves KDM5C and KDM5D in prostate cancer cells. KDM5C and KDM5D are homologous histone demethylases located on the X and Y chromosomes, respectively. Their potentially overlapping biological functions motivate this investigation.

I hypothesize that lower KDM5D expression is associated with stronger genetic dependency on KDM5C. Since more negative Chronos gene-effect scores indicate stronger dependency, a positive correlation and regression coefficient are expected.

## 2. Data Sources and Variables

All datasets are obtained from DepMap Public 26Q3 (https://depmap.org/portal/).

| File | Relevant Variables |
|---|---|
| CRISPRGeneEffect.csv | Model identifier, KDM5C (8242) |
| OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv | ModelID, KDM5D (8284), IsDefaultEntryForModel |
| Model.csv | ModelID, PatientID, Sex, OncotreeLineage, OncotreePrimaryDisease, ModelType, EngineeredModel, TissueOrigin, CellLineName |
| README.txt | Dataset definitions and preprocessing documentation |

KDM5D mRNA expression will be the predictor, KDM5C Chronos gene-effect score will be the outcome, and cancer lineage will be the categorical covariate.

The provided expression values and gene-effect scores will be retained on their original scales without further transformation.

## 3\. Data Processing and Quality Control

1. Load the required columns using pandas and inspect dataset dimensions, identifiers, data types, and missing values.
2. Retain expression profiles with `IsDefaultEntryForModel == "Yes"` to obtain one representative expression profile per model.
3. Merge the three datasets using one-to-one inner joins on ModelID.
4. Retain male-derived, human-derived conventional cancer cell lines. Exclude organoids, non-cancerous models, and explicitly engineered models.
5. Perform complete-case analysis for required analytical variables without imputation. Retain valid zero expression values and extreme observations.
6. Sort eligible models by ModelID and retain the first model for each PatientID to reduce potential non-independence.
7. Retain all eligible cancer lineages without imposing a minimum lineage sample size.
8. Summarize the final cohort, variable distributions, lineage counts, within-lineage expression variation, and prostate cancer cell lines.

Record sample counts and exclusions throughout the workflow. Verify identifier uniqueness, missing values, and non-finite numerical values.

Ambiguous disease annotations and EngineeredModel categories will be reviewed before applying additional filtering rules.

Preliminary AI-assisted feasibility estimates suggest approximately 615 eligible cell lines after PatientID deduplication. This estimate must be independently checked during implementation and will not be treated as a verified result.

## 4. Statistical Analysis

### Analysis 1: Pearson Correlation (Supporting Analysis)

Evaluate the unadjusted linear association between KDM5D expression and KDM5C gene-effect scores.

- H0: The population Pearson correlation coefficient equals zero.
- H1: The population Pearson correlation coefficient does not equal zero.
- Report Pearson's r, 95% confidence interval, nominal p-value, and sample size.

Pearson correlation was selected to maintain consistency with the subsequent linear regression analysis.

### Analysis 2: Lineage-Adjusted Linear Regression (Primary Analysis)

Fit an ordinary least squares (OLS) regression model:

`KDM5C_gene_effect ~ KDM5D_expression + C(OncotreeLineage)`

The model allows different cancer lineages to have different intercepts while estimating a shared KDM5D expression coefficient.

- H0: The KDM5D expression coefficient equals zero after accounting for cancer lineage.
- H1: The KDM5D expression coefficient does not equal zero after accounting for cancer lineage.
- Use HC3 heteroscedasticity-robust standard errors.
- Report the expression coefficient, standard error, 95% confidence interval, p-value, and sample size.

Fit an unadjusted OLS model using the same cohort and HC3 standard errors to obtain a comparable expression coefficient for visualization.

Assess model assumptions and influential observations using residuals versus fitted values, a Q-Q plot, and Cook's distance. Verify model estimability and the validity of HC3 standard errors, particularly if singleton lineages are present. Diagnostic findings will not automatically lead to observation removal.

### Statistical Inference and Optional Analyses

Use two-sided tests with a significance level of 0.05.

No multiple testing correction is planned for the single prespecified primary hypothesis. Pearson correlation will be treated as a supporting analysis, with its nominal p-value reported.

Additional sensitivity or exploratory analyses may be considered only if the core analyses, diagnostics, main figure, and corresponding verification are completed before December 9, 2026, at 12:00 AM EST.

At most two additional analyses will be considered. Possible extensions include Spearman correlation or sensitivity analyses examining the influence of related models or individual cancer lineages. Their selection will not depend on whether the primary result is statistically significant. Multiple testing implications will be considered before conducting additional hypothesis tests.

## 5. Visualization and Interpretation

Generate a two-panel main figure:

- **Panel A:** Scatterplot of KDM5D expression against KDM5C gene-effect scores, with an unadjusted regression line. Prostate cancer cell lines will be highlighted in orange and other cancer cell lines in gray.
- **Panel B:** Comparison of unadjusted and lineage-adjusted OLS expression coefficients with HC3-based 95% confidence intervals.

Prostate cancer cell lines will be examined descriptively without separate hypothesis testing due to their limited expected sample size.

A positive association indicates that lower KDM5D expression is associated with more negative KDM5C gene-effect scores and, therefore, stronger KDM5C dependency.

The following limitations will be considered when interpreting the results:

- KDM5D mRNA expression does not necessarily reflect protein abundance or demethylase activity.
- Low KDM5D expression does not establish loss of the Y chromosome or complete functional loss of KDM5D.
- The association may be influenced by KDM5C expression, loss of the Y chromosome, genetic alterations, and other cellular characteristics.
- The adjusted regression estimates a shared linear association and does not establish identical associations across all lineages.
- Observational associations cannot establish causality, functional compensation, or synthetic lethality.
- Cancer cell lines may not fully represent patient tumors, and the limited prostate cancer sample size prevents reliable prostate-specific inference.

## 6. Implementation and Verification Workflow

The analysis will be implemented in a sequential Jupyter Notebook on CoCalc using basic Python, pandas, NumPy, SciPy, statsmodels, and Matplotlib.

| Stage | Task | Verification |
|---|---|---|
| 1 | Load and inspect datasets | Dimensions, required columns, identifiers, and data types |
| 2 | Select default expression profiles | Profile counts and unique ModelIDs |
| 3 | Merge datasets | Matched and unmatched models, identifier uniqueness |
| 4 | Apply eligibility criteria | Metadata categories and exclusion counts |
| 5 | Resolve related models | Unique PatientIDs and reproducible selection |
| 6 | Descriptive analysis | Missing values, distributions, lineage counts, prostate cancer models |
| 7 | Pearson correlation | Sample size, coefficient, confidence interval, and p-value |
| 8 | OLS regression | Model specification, coefficients, HC3 standard errors, and sample consistency |
| 9 | Regression diagnostics | Assumptions and potentially influential observations |
| 10 | Generate main figure | Correct observations, labels, coefficients, and confidence intervals |
| 11 | Reproducibility verification | Restart Kernel & Run All; clone repository and reproduce the figure |

Following Modules 39 and 40, each implementation stage will follow these principles:

- Plan before you build.
- Predict, then check.
- One verified step, one commit.
- Paste, don't describe.
- "Done" is a claim, not a result.

Code will include readable variable names and English comments explaining the rationale behind important operations. Original datasets will remain unchanged, and large raw data files will not be uploaded to GitHub.

The public GitHub repository will include the analysis notebook, README, implementation plan, AI interaction history, software dependency information, and generated outputs.

The README will document AI usage and distinguish independently verified information, tested code and outputs, and information taken on faith. Only checks actually performed will be reported as completed.

## 7. Decision Log

The Raised by column identifies who originally introduced each analytical decision. All confirmed decisions were discussed with and approved by the student before formal implementation.

| Decision | Why | Raised by |
|---|---|---|
| Use DepMap Public 26Q3 and focus on KDM5C and KDM5D. | Relevant to my laboratory research and provides a focused, feasible question. | me |
| Restrict the analysis to male-derived models. | KDM5D is located on the Y chromosome. | me |
| Include human-derived conventional cancer cell lines and exclude organoids, non-cancerous models, and explicitly engineered models. | Focus on cancer cell lines and reduce biological and experimental heterogeneity. | agent |
| Retain one eligible model per PatientID after sorting by ModelID. | Reduce potential non-independence using a reproducible, outcome-independent rule despite the absence of biological priority. | agent |
| Select DepMap's default expression profile for each ModelID. | Maintain a consistent model-level unit of analysis without averaging potentially different experimental conditions. | agent |
| Use one-to-one inner joins on ModelID. | Retain models with matching measurements and metadata without duplicate observations. | agent |
| Use complete-case analysis without imputation. | Avoid introducing artificial measurements. | agent |
| Retain valid zero expression values and extreme observations. | Zero expression is not missing data, and extreme observations may represent genuine biological effects. | agent |
| Retain all eligible cancer lineages without a minimum sample size threshold. | The research question concerns an overall pan-cancer association rather than individual cancer lineages. | agent |
| Conduct correlation analysis. | Evaluate the overall unadjusted association. | me |
| Select Pearson correlation. | Maintain consistency with the linear regression framework. | agent |
| Adjust for cancer lineage. | Investigate whether the association persists after accounting for lineage differences. | me |
| Use OLS with lineage as the only categorical covariate. | Provide a simple and interpretable adjusted analysis. | agent |
| Designate adjusted regression as primary and Pearson correlation as supporting. | Define the main inferential hypothesis before examining statistical results. | agent |
| Use two-sided tests, alpha = 0.05, and 95% confidence intervals. | Detect associations in either direction and quantify uncertainty. | agent |
| Do not apply multiple testing correction to the prespecified primary hypothesis. | The study has one primary hypothesis and a supporting unadjusted analysis. | agent |
| Use HC3 robust standard errors. | Address potential heteroscedasticity in regression inference. | agent |
| Examine regression diagnostics. | Assess model assumptions and influential observations without automatically removing valid data. | agent |
| Establish a time cutoff for optional analyses. | Prioritize completion and verification while allowing additional investigation if time permits. | me |
| Generate a two-panel figure comparing unadjusted and adjusted associations. | Present both analyses and compare regression coefficients on the same scale. | agent |
| Highlight prostate cancer cell lines without separate significance testing. | Maintain relevance to my laboratory research while acknowledging limited subgroup size. | me |
| Distinguish mRNA expression from protein abundance and enzymatic activity. | RNA-seq does not directly measure protein abundance or functional activity. | me |
| Acknowledge residual biological confounding. | Lineage adjustment does not eliminate other genetic and cellular influences. | me |
| Retain the original Chronos score scale and interpret its direction correctly. | More negative gene-effect scores indicate stronger dependency. | agent |
| Avoid causal and mechanistic claims. | Observational associations cannot establish functional compensation or synthetic lethality. | agent |

### Outstanding Items Identified During Plan Review

| Item | Required Action | Raised by |
|---|---|---|
| Ambiguous disease annotations | Review actual metadata before applying additional exclusions. | agent |
| EngineeredModel annotations | Inspect observed categories and confirm the filtering rule. | agent |
| Singleton lineages and HC3 estimability | Check the final cohort and discuss solutions if necessary. | nobody |
| Expression transformation | Confirm the exact logarithmic convention against official documentation. | agent |
| Preliminary sample counts | Independently reproduce the AI-assisted feasibility estimates in CoCalc. | agent |

At the end of planning, no formal hypothesis testing has been performed. The next step is to implement and independently verify the analysis in CoCalc.

### Decision Log Addendum: Stage 4 (December 8, 2026)

The following decisions were discussed and approved during implementation after inspecting the actual metadata.

| Decision | Why | Raised by |
|---|---|---|
| Do not use TissueOrigin as a filtering criterion. | TissueOrigin was missing for all 640 male-derived conventional cell lines. The analysis relies on the human cancer model context of DepMap without imputing missing species annotations. Individual species annotations could not be verified through this field. | agent |
| Review ambiguous primary disease annotations using OncotreeSubtype, OncotreeCode, and external cell line documentation. | Broad disease categories do not always accurately distinguish malignant from non-malignant models. | agent |
| Exclude TE 130.T (ACH-003064) and retain the other 26 reviewed models. | Available documentation did not clearly establish the malignant origin of TE 130.T. Excluding this single model maintains consistency with the research question with minimal sample loss. | agent |

These decisions were approved before formal statistical analysis and were not based on KDM5D expression or KDM5C gene-effect values. External cell line documentation was reviewed by the AI assistant and verified by me.


### Decision Log Addendum: Stage 7 (December 9, 2026)

| Decision | Why | Raised by |
|---|---|---|
| Add Spearman correlation as a post-hoc sensitivity analysis. | The observed scatterplot contained a concentration of zero and near-zero expression values, and the gene-effect distribution contained extreme observations. Rank correlation provides a complementary assessment of the unadjusted association. | me |

This analysis was approved after inspecting the observed data and Pearson results, despite the original optional analysis time cutoff. It does not replace Pearson correlation or change the primary lineage-adjusted regression hypothesis. Results from both correlation methods will be reported transparently.

