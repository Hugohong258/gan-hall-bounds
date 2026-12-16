# Measurement sources and transformations

The units in the analysis are tesla, ohms and SI mobilities unless indicated. Densities labelled `1e13` are in units of 10¹³ cm⁻². Resistance changes labelled `pp` are in percentage points. This archive contains numerical readings and our analyses of them. Figures are original plots of numerical results. No source-paper pages, screenshots, third-party figure artwork or third-party programs are included. The source authors and data providers have not endorsed this analysis.

The supplied numerical tables are sufficient to run the analysis offline. The precise document versions below are needed only for a separate extraction audit. SHA-256 values refer to the files as retrieved, before processing. A publisher may route an image URL to a different encoding. Keep the originals outside the analysis directory.

## 1. GaN/AlN Hall bar and quantum oscillations

**Chang and coauthors, Nature Electronics 9, 346 (2026).** [Article](https://doi.org/10.1038/s41928-026-01590-8) · [Extended Data Fig. 1](https://www.nature.com/articles/s41928-026-01590-8/figures/5) · [geometry and conversion in Extended Data Fig. 2](https://www.nature.com/articles/s41928-026-01590-8/figures/6) · [supplementary information](https://static-content.springer.com/esm/art%3A10.1038%2Fs41928-026-01590-8/MediaObjects/41928_2026_1590_MOESM1_ESM.pdf).

* `Published.webp` is the [image endpoint](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41928-026-01590-8/MediaObjects/41928_2026_1590_Fig5_ESM.jpg), received as WebP, 1536 by 1308 pixels, SHA-256 `fc6571053f3ca3697be5a2473724a265b8c17e5a27a7808c8c1c9555f3d8d7be`. The endpoint extension is not a reliable indication of the encoding.
* `read_published.py` calibrates the axes and estimates the solid disk centers. `published_points.csv` includes both polarities for each of five extraction choices. The longitudinal half-sum and transverse half-difference give `published_variants.csv` and the main `published_bar.csv`. The bar ordinates are the published sheet values. Multiplying by width over length a second time would change the physical test. No optical fit to the published dashed model curves is used. The underlying static voltage files were unavailable to this study.
* `ChangPublishedSupp.pdf` has SHA-256 `ee45ffdece03cb65569602a624388c4dcfcff3fbc8610da86a38fd96362d153c`. PDF pages 6 and 8 give Supplementary Tables 1 and 3. We transcribed the three pairs of orbit densities with their widths and the separate simulation inputs. The authors explicitly compared transport and oscillation densities. We examine whether this difference can be removed by changing the assumed mobility distribution. We do not use their simulated curves as measurements. The comparison across pulse and static experiments is conditional on equal occupations.
* If a different image encoding is delivered at the same dimensions, `python -B code/read_published.py ../sources/Published.webp --alternate --write ../alternate` creates separate inputs for comparison. Any alternate file needs its own calibration and residual checks before use. It will not replace the reference inputs.

**Chang and coauthors, [arXiv:2501.16213v1](https://arxiv.org/abs/2501.16213v1)**. [PDF](https://arxiv.org/pdf/2501.16213v1) `Chang.pdf` has SHA-256 `d740e66b560f05c6f6f9ba13cd56f68dbf6c09759a2f348e3323558a123075cd`.

* `read_chang.py` reads the 3 and 20 K static markers in Extended Data Fig. 2 on PDF page 26 and the processed frequency panel on page 16. `chang_bar.csv` and `chang_variants.csv` contain paired static values. `chang_fft.csv` is a plot reading. This source and the journal panels at 2 and 17 K are kept separate. No device or run identifier is imputed.
* `read_wave.py` reconstructs the two processed signals at each of seven temperatures in Fig. 2(a,c) on PDF page 16. `chang_wave.csv` records changes in the coordinate and color choices. `spectrum.py` varies the windows and evaluates peak locations. These are curves after the original authors' background and component separation.
* The [version 9 archive](https://zenodo.org/records/23743716) of Mahim, Mohsin and Rahman provides another digitization of the same source. The [download](https://zenodo.org/api/records/23743716/files/gan-2dhg-masses-lifetimes-v9.zip/content), saved as `Mahim9.zip`, has SHA-256 `8383e447537b8452706222243541532004603c6373f41e5a530c82c4daf78979`. `read_comparison.py` reads only `data/chang2026_fig2_digitized.json`, SHA-256 `e3f7788d234a7f3dee999ba0551a73e781850a061c62b6b418af34338e09ae92`. It runs no code from that archive. `oscillation_audit.csv` records correlation, centered mismatch and peak comparisons on matched grids with four tapers. Agreement assesses digitization reproducibility on one experiment.

## 2. Raw Hall-bar control in a (Pb,Sn)Se quantum well

Alexander Kazakov, Gauthier Krizman, Valentine Volobuev, Michal Szot, Wojciech Wolkanowicz, Chang-Woo Cho, Benjamin Piot, Tomasz Wojciechowski, Gunther Springholz, Tomasz Wojtowicz and Tomasz Dietl. *Optical control of conductivity type and valley polarization via persistent photoconductivity in (Pb,Sn)Se quantum wells*. [Physical Review B](https://doi.org/10.1103/22jv-4k2z) · [device description and supplement](https://arxiv.org/abs/2605.19025v2) · [dataset](https://doi.org/10.5281/zenodo.20155927) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

* The [paper PDF](https://arxiv.org/pdf/2605.19025v2) has SHA-256 `1a4f2e07aef371c6df84d71f1431823233f10c6e0f3b605512b1048765aedeb5`. Use the etched Hall bar C in Sec. II and Sec. S7. [Low-T Magnetoresistance.zip](https://zenodo.org/api/records/20155927/files/Low-T%20Magnetoresistance.zip/content) has 516,655,334 bytes, MD5 `088db5c047a6ff467e5434723b0fe94c` and SHA-256 `d6c9bc0f893111eab6200a24d866bb155172ccd4e667e6b12c213c03fae494cd`.
* `read_sample_c.py` reads the directory `Low-T Magnetoresistance/Sample C/HelioxVT_He3_MR/`. The time table `python graphs/n_vs_t(SdH).csv` supplies times and two zero-field readings per record. Both readings agree exactly with the corresponding pair in each of the 44 odd-numbered sweeps `meas_015.DAT` through `meas_101.DAT`. The unique two-value match is checked before any field pairing. The inferred Hall densities from the time table do not enter these tests.
* The derived `sample_c.csv` reorders descending sweeps, restricts each to steps −112 through +112 including zero and removes unused columns. Multiply `step` by 0.009 T. `Tpot_K` is the recorded thermometer channel, and `Rx1,Ry1,Rx2,Ry2` are the measured resistances in ohms. The 9,900 signed-field rows are the selected numerical readings, stripped of instrument headers and with decimal formatting normalized. Derived pairings, intervals, residuals and predictions are our calculations. We assume no value for the contact scale and infer no in-plane angle or material density from those channels. The original data remain subject to CC BY 4.0.

## 3. Occupancy and directional controls

* **GaAs/InGaAs**. M. van der Burgt and coauthors, [Phys. Rev. B 52, 12218 (1995)](https://doi.org/10.1103/PhysRevB.52.12218). The [v2 PDF](https://arxiv.org/pdf/cond-mat/9508147v2) `Twosub.pdf` has SHA-256 `61e76f4689803ec7b89bebf2c632fee46ecbb288f0cda76cee98c273b7900e13`. `read_well.py` samples the solid and dotted measurement curves of Fig. 3 on PDF page 26 at 0.5 through 1.3 T in steps of 0.1 T. The original model line is excluded. `well.csv` has 36 pairs across four illumination states. We reverse the electron Hall sign for the hole-sign inequality. The population comparison and checks on the reported fit inputs use Table I and pp. 7–9.
* **Al₂O₃/SrTiO₃ microbridges**. K. Wolff and coauthors, [Phys. Rev. B 95, 245132 (2017)](https://doi.org/10.1103/PhysRevB.95.245132) and [Phys. Rev. B 98, 125122 (2018)](https://doi.org/10.1103/PhysRevB.98.125122). The [(001) PDF](https://arxiv.org/pdf/1705.10159v1) `Wolff001.pdf` has SHA-256 `7268910dcf6b7e597ede669f907a8f9aa8de39345cd764ef8c3d264c3b44016f`. The [(110) PDF](https://arxiv.org/pdf/1803.02646v1) `Wolff110.pdf` has SHA-256 `6dae451ec4edeffa975eac596be469957dc026348d613eac75673f98ac92a186`. `read_oxide.py` samples Figs. 2(c) and 5(a) of the first and Figs. 2(a) and 3(a,b) of the second. `oxide.csv` has 280 magnetoresistance entries, and `oxide_baseline.csv` has the ten zero-field baselines. The direction test withholds two of the five bridges on each interface at 10 K. Different bridges may have different material or fabrication histories.

## 4. Dill and coauthors' GaN specimens and example

Joseph Dill, Chuan Chang, Debdeep Jena and Huili Xing. *Data for the Publication “Two-carrier model-fitting of Hall effect in semiconductors with dual-band occupation: A case study in GaN two-dimensional hole gas”*. Zenodo, version 1, 21 November 2025. [Versioned record](https://zenodo.org/records/17673936) · [DOI](https://doi.org/10.5281/zenodo.17673936) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

- `code/data.csv` is an unchanged copy of the record's [example data](https://zenodo.org/records/17673936/files/data.csv). The MD5 supplied by Zenodo is `0da57a2b27bed416c91ff77d658fe159`. Its SHA-256 is `64fc3e418f49d544f6a0f89d9dad6428fc4e213b102022e9df9ecd8053732875`.
- All paired observations, spectra, comparisons, figures and numerical bounds in this study are derived analyses. No endorsement by the source authors is implied. No source code from the original study is needed to run it.
- The derived table in `code/checked/paired.csv` uses zero-based mirrored row pairs about row 54. It averages their longitudinal values, takes half their Hall difference, and uses half their signed field difference. `certificates_pairs.json` is for a separate calculation averaging predictions at the two recorded field magnitudes.
- The three columns do not identify temperature, device, raw contact readings, covariance, a guaranteed error envelope or the contact layout. We use separate idealized bar and van der Pauw interpretations. The 1-ohm budget is a sensitivity choice.

### Equation and protocol check

The [publisher's full HTML erratum](https://doi.org/10.1063/5.0329983) amends Eqs. (6a), (6b), (7b) and (8) of the [original paper](https://doi.org/10.1063/5.0248998). The authors retain Eqs. (9)–(11) and their interpretation of the fitted data. They point to the same Zenodo deposit. The notice supplies no replacement resistance series, temperature, device identifier or contact geometry.

Section S29 derives the signed isotropic response from the conductivity sum. Its slope follows by differentiation of the corrected resistance formula and agrees with p. 3 of the [authors’ derivation](https://zenodo.org/records/17673936/files/2carrier-equations.pdf?download=1). The sum of conductances is squared in the denominator of the slope. The analysis evaluates the rational response at every field. The truncated series and the normalized coefficient formula are unnecessary for the optimization.

The released CSV was compared byte for byte with a fresh copy. The author-provided derivation and fitting program matched the Zenodo MD5 checksums `72bbc8fc8893cc08445043ab175678be` and `608fffc5df8a317942ad284eacd67337`. They are available from the record above. The new comparison script implements the staged fitting procedure directly and checks the six printed curvature coefficients. Its RMS and peak scores use the paired grid of this paper and are our calculations.

### Geometry and plot readings

The versioned CSV is the benchmark for the two possible readouts. We did not append a temperature, device label or contact geometry to any CSV observation. Two different specimens are documented in the primary sources.

| Document and link | What it establishes | SHA-256 of PDF used |
|---|---|---|
| [Dill et al., J. Appl. Phys. 137, 025702 (2025), Cornell copy](https://djena.engineering.cornell.edu/papers-new/2025/dill2025two.pdf) | Page 4 describes the square van der Pauw specimen, the Hall configuration and the low-field exclusion. Pages 5 and 7 show Figs. 2 and 4. Pages 8–9 identify a separate Hall bar. | `f52482a0d30601523c979b45b5d1b772a8a540a7aba84d9f5319f1b3d16fa8d0` |
| [Dill, Chang, Jena and Xing, arXiv:2412.03818v1 (2024)](https://arxiv.org/pdf/2412.03818) | The version used is marked v1 on the first page. Pages 4 and 7 supply vector markers in Figs. 2 and 4. These are the source of the main-specimen readings. | `f393f9d1b729524e5f6259d81ac08d5014b0db3c0662f91713f817205c72551e` |
| [Dill, Chang, Jena and Xing, AIP Supplementary Material, version 1](https://doi.org/10.60893/figshare.jap.28074995.v1) · [PDF](https://ndownloader.figshare.com/files/51336092) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | The [Figshare metadata](https://api.figshare.com/v2/articles/28074995) identifies the parent DOI 10.1063/5.0248998. Pages 2 and 4 supply the comparison specimen description and Figs. S1 and S3. | `ed53a0a70a879ac67ba2ace2f076e4d75403d7789ebb80f3ba6ba7908cdacb66` |

The main and supplemental specimens have different structures and contact layouts. The printed S1 caption mentions a 2 K starting temperature, but its graphic and the S3 caption identify 3 K. We use the explicit S3 label. File similarity is evaluated separately and cannot establish sample identity. The 2 K and 3 K figures are distinct labelled cases from the same study. Their different outcomes cannot isolate the effect of geometry.

### Transformations

- `code/plot_coefficients.csv` holds readings of the paired disk and square centers in Figs. 2(c) and S1(c). An affine log-axis calibration and division by 9 T for the square produce c0 and c1. The plotted RMS traces also carry temperatures without both symbols. The 42 rows are joint markers only.
- `code/plot_shared.csv` compares the same six negative nominal fields in Figs. 2(a,b) and 4(Aiv,Avi). Its inferred scale and removed slope are diagnostics. Neither parameter is necessary for excluding an isotropic pair.
- `code/plot_2K.csv` and `code/plot_3K.csv` use only black measurement markers in panels Aiv and Avi. The script pairs positive and negative field positions in order, averages the longitudinal coordinates and takes half the difference of the reduced Hall coordinates. W is the plotted Hall signal after subtraction of a linear background. Pair numbers count from each panel's own center. The adopted field grids, cutoffs, rounding, extra coordinate allowances and explicit model curves are given in Sec. S12.
- `code/plot_s1_3K.csv` provides 18 fields on the same 3 K comparison bar. `code/plot_warm.csv` gives eight additional pairs at each of 50 and 130 K in Fig. S3 for a temperature stress test. The repeated 3 K records are compared with the preprint grid before scoring additional fields.
- The Cornell journal copy contains rasterized plots. The extraction rechecks registration against dark ink in Fig. 4 and the two symbol colors in Fig. 2(c). A coarse alignment check does not measure instrumental or extraction accuracy. The vector readings are attributed to the precise source versions above. No original figure artwork is redistributed.

## 5. Optional re-extraction

Place the public files beside the project in a directory called `sources`. The original Dill preprint, journal paper and AIP supplement are named `arxiv.pdf`, `paper.pdf` and `supplement-published.pdf` in these commands. Run each command in the directory with `reproduce.py`. The extraction scripts verify local content and make no network requests.

    python -m pip install -r requirements-plots.txt
    python -B code/read_published.py ../sources/Published.webp
    python -B code/read_chang.py ../sources/Chang.pdf
    python -B code/read_wave.py ../sources/Chang.pdf
    python -B code/read_comparison.py ../sources/Mahim9.zip
    python -B code/read_well.py ../sources/Twosub.pdf
    python -B code/read_oxide.py ../sources/Wolff001.pdf ../sources/Wolff110.pdf
    python -B code/source_plots.py --arxiv ../sources/arxiv.pdf --supplement ../sources/supplement-published.pdf --journal ../sources/paper.pdf
    python -B code/read_sample_c.py "../sources/Low-T Magnetoresistance.zip"

Default execution compares extracted readings with the tables in `code/`. The parser versions and hashes matter for raster encodings and PDF path indexing. If a provider changes a file, check the updated document and its axes before using it. Extraction variations quantify reading sensitivity on the available plots. They do not recover experimental precision, device identifiers or correlations. For non-tabulated physical inputs and formulae, use the cited locations in the article and supplement. The data licences above cover their respective sources. No blanket licence for the original paper or code is implied.
