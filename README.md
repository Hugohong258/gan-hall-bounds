# Carrier density and anisotropy bounds from magnetotransport in GaN hole gases

**YiXiang Hong** · Nanjing University, Nanjing, China  
[241180142@smail.nju.edu.cn](mailto:241180142@smail.nju.edu.cn) · [ORCID 0009-0001-6883-2538](https://orcid.org/0009-0001-6883-2538)

Research code and data for the r4 manuscript (pre-submission). The manuscript and submission materials are maintained separately.

For the 2 K GaN/AlN Hall bar of Chang et al., eight pairs of longitudinal and Hall readings give a minimum total hole density of **5.65 × 10¹³ cm⁻²** at 1 Ω tolerance under field-independent isotropic dissipation with same-sign carriers. Comparing this bound with oscillation counts requires the same carrier populations across measurements. The analysis does not identify a microscopic mechanism. The square sample of Dill et al. is analyzed separately.

[SOURCE.md](SOURCE.md) records the physical specimens, public sources, transformations, attribution and optional re-extractions. [run_summary.json](run_summary.json) contains the main checks from the reference build. `code/checked/` contains the resulting numerical tables. The article includes a disclosure of the use of OpenAI Codex (GPT-6) in the research, code, figures and writing.

## Two ways to reproduce the results

Start in the repository directory containing `reproduce.py`. Use a different, previously nonexistent output directory for each run. All input files stay unchanged. Paths below are relative to the current directory. Omitting `--out` creates a new working directory and prints its location.

### Check the supplied proofs

    python -I -S -B reproduce.py --verify --out ../proof

This uses the Python standard library, including exact rational arithmetic. It verifies the supplied witnesses, interval bounds, algebraic identities, archived prediction scores and raw-sweep tests. It does not repeat nonlinear fits, redraw figures or typeset the paper. No external source documents, network access or laboratory software are needed. Python 3.12.3 was used for the reference run.

### Rebuild the comparisons and plots

Use a Python 3.12 environment with the packages in `requirements.txt`. The two rebuild commands are alternatives.

    python -m pip install -r requirements.txt
    python -B reproduce.py --out ../figures_run
    python -B reproduce.py --search --out ../full_run

The first rebuild uses archived certificates and refits the comparative models. The last also regenerates the candidate files for the benchmark and the isotropic density calculation and checks the regenerated candidates. The optional --compile mode requires separate manuscript sources.

The search flag does not select new experiments, design inequalities or re-digitize plots. Specifically, the four-reading coefficients and the tables in Appendix C and Sec. S2 are fixed rational inputs. The checks test their signs over the continuous domain. Finite-precision fits can differ across optimizers and libraries. Only results with an explicit exclusion and a feasible construction claim a bracketed optimum. PDF metadata and numerical optimizer traces need not be byte identical between runs.

## Reproduce one result by hand

Take the 2 K rows of `code/published_bar.csv`. In ohms, form

    5 × 84.867 + 98.951 − 8 × (242.513 − 221.096) = 351.950

The sum of the absolute coefficients is 22. With one ohm allowed per reading, the largest possible right side is 373.950 ohms. Divide by 33.6 tesla to bound the asymptotic Hall slope from above. The reciprocal divided by the elementary charge gives the total density lower bound in inverse square metres. Divide by 10,000 for inverse square centimetres. For the full grid read `positive.csv` at `T_K=2` and `cap_T=0`. A zero cap in this table denotes the density minimization problem.

## Apply the short tests to another Hall bar

`code/hall_check.py` accepts a CSV with headers `B_T,X_ohm,Y_ohm` containing positive, distinct, paired field magnitudes and the even longitudinal and odd Hall readings. Keep one sample, geometry and temperature per trace. For density tests, use calibrated sheet ohms with the positive hole sign, without subtracting a linear Hall background. For multiple temperatures add a `T_K` column and select one with `--temp`. All three examples below run using only the supplied files and the standard library.

    python -B -S code/hall_check.py code/published_bar.csv --temp 2 --ex 1 --ey 1
    python -B -S code/hall_check.py code/published_bar.csv --temp 2 --ex 1.1 --ey 1.2 --db .02 --ds .05 --dg .02
    python -B -S code/hall_check.py code/published_bar.csv --temp 2 --ex 1 --ey 1 --triple 1 4.2 9

Here `--ex` and `--ey` are absolute ordinate tolerances, `--db` a field tolerance, and `--ds` and `--dg` fractional longitudinal and Hall gain allowances. The field intervals must stay positive and disjoint. The first two commands return short isotropic lower bounds of 5.62327200 and 5.26724047 and tensor lower bounds of 5.34467669 and 5.08423597, rounded down in units of 10¹³ cm⁻². The two-field test uses the upper ordinate limits, positive Hall weights and the favorable longitudinal increase, including the vertex of the bounding quadratic in the allowed interval when it has one. The four-reading test requires exact nominal field ratios. A missing bound is inconclusive. These quick checks need not reach the full-spectrum optimum.

The third command tests the three-point determinant only. It allows both carrier signs and separate constant scale factors for the two axes. On this GaN example it does not exclude two constant channels. A surviving model can still contradict a density constraint. `check_tables.py` checks the command-line calculations on 120 constructed traces and independently recomputes the signed enclosures of all 704 raw three-field rows. The three-field decision tests the shape of the curves independently of a physical density assignment.

## Where to look

Scripts are in `code/`. Tables in this map are in `code/checked/`. Read complete CSV rows for binding constraints. Rounded model parameters in the article can lie on the wrong side of a boundary.

| Question | Main scripts | Selected tables |
|---|---|---|
| Which static symbols and counts are used? | `record_check.py`, `parity.py` | `record_counts.csv`, `record_variants.csv`, `parity_test.csv` |
| What do four readings and the full spectrum imply? | `four_readings.py`, `positive.py`, `positive_search.py` | `four_readings.csv`, `positive.csv`, `positive_stress.csv`, `positive_witness.csv` |
| How much anisotropy can many independent channels hide? | `many.py` | `many_bounds.csv`, `many_examples.csv` |
| Can two coupled sheets attain the minimum? | `density.py`, `record_check.py`, `counterflow.py` | `record_limits.csv`, `record_thresholds.csv`, `record_omissions.csv` |
| What must a directional measurement show? | `bar_direction.py`, `record_angles.py`, `counterflow.py` | `bar_direction.csv`, `record_angles.csv`, `increment_bound.csv`, `cancellation.csv` |
| Which mobilities can change with field? | `pointwise.py`, `bar_scalar.py` | `point_bounds.csv`, `point_reversals.csv`, `bar_scalar_rows.csv` |
| Are fixed parameters predictive on other traces? | `transfer.py`, `coupling.py`, `published.py`, `score_check.py` | `transfer.csv`, `coupled_transfer.csv`, `published.csv`, `score_check.csv` |
| What error is attainable after viewing the test set? | `oracle.py`, `record_check.py` | `oracle.csv`, `record_oracle.csv` |
| How sensitive is the oscillation count? | `spectrum.py`, `extrapolate.py` | `wave_fft.csv`, `wave_transfer.csv`, `additional_rows.csv` |
| What happens in a well with known parallel conduction? | `well_control.py`, `current_bound.py`, `check_currents.py` | `well_count.csv`, `well_required.csv`, `well_table.csv` |
| Do raw Hall pairs share one field scale? | `sample_c.py`, `shape_control.py` | `sample_c_profile.csv`, `sample_c_three.csv`, `sample_c_transfer.csv`, `shape_gan.csv` |
| Can directions be predicted from other bridges? | `direction.py`, `hold_directions.py` | `oxide_common.csv`, `oxide_heldout.csv`, `oxide_14T.csv` |
| What changes for the separately identified square? | `window.py`, `predict.py`, `predict_bar.py`, `alternatives.py` | `windows.csv`, `window_witnesses.csv`, `prediction.csv`, `bar_prediction.csv` |
| Does the untagged example match a known specimen? | `series_match.py`, `compare_protocols.py`, `check_isotropic.py` | `series_match.csv`, `protocols.csv`, `isotropic_audit.csv` |
| How do geometry and mobility support change that benchmark? | `bar_optimum.py`, `angular.py`, `mobility.py`, `tensor_floor.py`, `certify.py` | `bar_optimum.csv`, `angular.csv`, `mobility.csv`, `tensor_floor.csv`, `brackets.csv` |

## Scope and audit trail

* The principal Hall bar uses Chang and coauthors' journal data at 2 and 17 K. The preprint data at 3 and 20 K are separate records. The graphs do not prove that they are separate devices. The square of Dill and coauthors and their untagged example are separate analyses. Sections S14–S30 apply to the benchmark.
* Density transfer between pulsed and static measurements, unit Hall factors, fixed populations and the specified homogeneous transport laws are physical assumptions. A deterministic error box has no assigned confidence level. No GaN angular scan is supplied or inferred. The three-current example preserves the total count alone.
* `journal_protocol.md`, `lock_pretest.sha256` and `pretest/checked/` preserve the local prediction procedure before numerical extraction of the journal symbols. Keep their bytes and line endings intact. The captions, preprint and identity of the image were already known. The file hashes check consistency. They do not furnish an independent timestamp. `code/forecast_examples.csv` holds target parameters for exact re-scoring, checked against refits in the full run.
* `sample_c_plan.md` records what had been seen before calculation of that low-field test. Selection of the three-field illustration was retrospective. Neither note constitutes a public preregistration. The extra measurements test the method in their own materials.
* SHA-256 checksums cover the distributed files except the checksum list itself. All numeric analysis can run locally. Optional re-extraction from versioned public documents is described in [SOURCE.md](SOURCE.md).
