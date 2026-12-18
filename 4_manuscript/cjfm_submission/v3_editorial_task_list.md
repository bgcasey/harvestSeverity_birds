# CJFR First Look: editorial requests and actions (cjfr-2026-0265)

Prepared 2026-12-16. Upload folder: `v3_production_upload/`. This
file is a record and is not part of the upload.

## Upload folder contents

| File | What it is |
| --- | --- |
| `harvestSeverity_manuscript_anonymized.tex` | Editable manuscript (LaTeX), anonymized for double-anonymous review. References are already formatted, so no `.bib` is needed. Figure paths point to the files below. |
| `harvestSeverity_manuscript_anonymized.pdf` | The anonymized `.tex` compiled inside this folder (0 LaTeX errors). |
| `harvestSeverity_title_page.tex` / `.pdf` | Non-anonymized title page for publication: authors, ORCID iDs, affiliation, corresponding author, and the Data availability statement with the Dryad DOI. |
| `Figure1.pdf` | Study area map |
| `Figure2.pdf` | NBR workflow |
| `Figure3.pdf` | Recovery curves, taxonomic diversity |
| `Figure4.pdf` | Recovery curves, functional diversity |
| `cjfr-2026-0265suppla.pdf` | Supplementary material: Tables S1–S5, Figs. S1–S2 |
| `footnotehyper.sty`, `orcidlink.sty`, `xurl.sty` | LaTeX packages the submission system lacks; upload them with the `.tex` |

## Requests and actions

| # | Editorial office request | What was done | File(s) | Status |
| --- | --- | --- | --- | --- |
| 1 | Manuscript in an editable format (Word or LaTeX) | Supplied the LaTeX source, with figure paths flattened so the `.tex` compiles from the upload folder alone. Checked by compiling it there with pdflatex: 0 errors, 0 warnings. | `harvestSeverity_manuscript.tex` | Done |
| 2 | Author affiliation must be where the research was conducted | Both authors are listed at the University of Alberta, Edmonton, AB. That was already the case, so the title page is unchanged and there is no change-of-address footnote (author decision). The Dryad README's contact line now reads "University of Alberta" instead of "Alberta Biodiversity Monitoring Institute". ABMI still appears there, but only as a data source (Human Footprint Inventory, WildTrax). | `index.rmd`; `5_dryad/README.md` | Done. **Your action:** upload the edited README to Dryad as a new version, and check the author affiliations in the Dryad web metadata. |
| 3 | Add a Competing Interests statement before the References | Added "Competing interests: The authors declare there are no competing interests." (CSP's standard wording). | `manuscript.md` | Done (please verify the wording against CSP's guideline page, which blocks automated access) |
| 4 | Add a Data Availability statement before the References | Added a statement: data and code are openly available in Dryad (DOI link). Site coordinates, original identifiers and harvest polygons are withheld and available from the providers (BAM, WildTrax, CAS-FRI, ABMI HFI). The Dryad dataset is also cited in the References: Casey & Bayne 2026, (Dataset), Dryad. | `manuscript.md`; `library.bib` | Done (please verify the dataset title matches the Dryad record) |
| 5 | Replace the provisional Dryad link with the live DOI | The manuscript had no provisional link. The live DOI https://doi.org/10.5061/dryad.x0k6djj1v was added to the Data Availability statement, the reference list, and the top of the Dryad README. | `manuscript.md`; `library.bib`; `5_dryad/README.md` | Done. **Your action:** replace the provisional link in the submission system's data fields too, if there is one. |
| 6 | High-resolution figures (≥ 600 dpi line art, ≥ 300 dpi colour/halftone) in an accepted format, or PostScript/PDF | All figures are supplied as PDF. **Fig. 1:** colour map with satellite imagery, 2250 × 2649 px at 300 dpi (meets the colour/halftone rule), wrapped pixel-for-pixel in a PDF. **Figs 3–4 (and S1–S2):** line art, supplied as vector PDF (resolution-independent). The original vector PDFs did not embed their fonts, and the Δ in the legend title rendered as "?" (the problem the editor warns about). Text was converted to vector outlines with Ghostscript; Δ was checked visually. The pipeline now writes PDFs with `cairo_pdf`, which embeds fonts. **Fig. 2:** replaced with a vector PDF of the source slide (`3_output/figures/NBR_workflow_2_final_cropped.pdf`, 8.09 × 7.53 in), supplied by the author. Text is vector with CMU Serif embedded; the panel C graph is vector. The two main screenshots are embedded at about 600 dpi and 326 dpi at their printed size, above the 300 dpi halftone minimum. | `Figure1.pdf`–`Figure4.pdf`; `apriori_models_pipeline.R`; `figures_tables.R` | Done |
| 7 | Delete old files | Only current files are in the upload folder. Earlier versions are archived locally in `cjfm_submission/` (v1, v2, v3 clean). | — | **Your action:** delete the old files in the submission system before uploading. |
| 8 | Decide appendix vs supplementary material; label accordingly | Assessed item by item (table below). All seven items moved out of the main manuscript into a separate file, `cjfr-2026-0265suppla.pdf`. Main-text citations read "Table S1" … "Table S5" and "Figs. S1 and S2". There is no appendix. | `manuscript.md`; `supplementary.Rmd`; `cjfr-2026-0265suppla.pdf` | Done |
| 9 | Figure 1 caption: software and version, data sources (with URLs and access dates), base-map attribution | Added: R 4.5.0 with ggplot2 4.0.3, sf 1.1.2, terra 1.9.46, tidyterra 0.7.2, ggspatial 1.1.9, maptiles 0.10.0, elevatr 0.99.0 and cowplot 1.1.3. Data sources: Natural Regions and Subregions of Alberta (Government of Alberta, Open Government Licence – Alberta, URL, accessed 24 Sep 2026); harvest polygons, ABMI Human Footprint Inventory 2019; hillshade from AWS Terrain Tiles (URL, accessed 2 Oct 2026); survey locations from this study. Inset base map: Esri World Imagery, cited as a reference (Esri, 2026) with the credit from the item's Credits field (URL, accessed 2 Oct 2026). Versions are those installed when the map was rendered (2 Oct 2026). The map was narrowed (68% text width) so the longer caption fits on the page. | `manuscript.md` | Done. No public URL was found for the HFI 2019 layer, so it is cited by reference only; add one if available. |
| 10 | Permission for map imagery/data; give attribution if not visible on the map | Attribution is now in the caption, following Esri's guidance for ArcGIS Online basemaps in printed material (Esri technical article 000012040): the credit from the World Imagery item's Credits field, "Source: Esri, Vantor, Earthstar Geographics, and the GIS User Community" (checked 17 Dec 2026; Vantor is the 2025 rename of Maxar Intelligence). The basemap is also in the References in Esri's format: Esri, 2026. World Imagery [basemap]. Scale not given. URL (accessed 2 Oct 2026). Esri's suggested "created using ArcGIS software" statement was left out because the map was made in R. The Natural Regions layer is credited under the Open Government Licence – Alberta. Esri's terms generally allow static World Imagery basemaps in publications with attribution, without a separate permission letter. The Natural Regions layer is under an open licence; AWS Terrain Tiles are open data. | `manuscript.md` | **Your action:** confirm against Esri's current terms of use; supply a permission letter only if the editor asks. |
| 11 | Open the system-generated PDF and check tables, figures and equations | The local PDFs were checked page by page as rendered images: title page, Fig. 1 and its full caption, Figs 3–4 (Δ correct), statements, references, Supplementary Tables S1–S5 and Figs S1–S2. All fonts in every PDF are embedded. | both PDFs | **Your action:** repeat this on the PDF the submission system generates. |

## Double-anonymous review (added 2026-12-17)

CJFR reviews submissions made after 2026-12-01 double-anonymously.

| Item | Anonymized copy (for review) | Title page (for publication) |
| --- | --- | --- |
| Author names, ORCID iDs, affiliation, email | Removed | Included |
| PDF author metadata (manuscript, supplement, Figure 2) | Cleared | Included |
| Dryad DOI and dataset reference | "DOI withheld for double-anonymous review"; reference removed | Full statement with DOI and reference |
| Acknowledgements: funding, projects and people thanked | "Withheld for double-anonymous review" | Included (also in the publication version) |
| Acknowledgements: AI-use statement | Kept | Included |
| Casey and Bayne (2022) citation | Kept, cited in the third person | — |
| "University of Alberta's Bioacoustic Unit" as a data source | Kept (see note) | — |

The named version of the manuscript is in
`cjfm_submission/v3_publication_version/` and is not uploaded for
review. The supplementary file no longer lists authors.

**Your action:** confirm in the submission system that you have read
the double-anonymous requirements, upload the anonymized manuscript as
the main document and the title page as the title page, and decide
whether to mask the Bioacoustic Unit data source.

## Appendix vs supplementary: assessment

CJFR's rule: an appendix is essential to understand the article and is
published with it. Supplementary material is cited but archived
separately. The main text already reports every number it takes from
these items.

| Item | Description | Cited in | Decision |
| --- | --- | --- | --- |
| Table S1 | All 25 candidate models × 6 responses: df, AICc, ΔAICc, weight, R²m, R²c | Methods (Analyses) | Supplementary. A long reference listing; Table 4 summarizes it. |
| Table S2 | Fixed-effect coefficients (SE, Wald and bootstrap CIs) of the recovery estimation model (H2) and its H3 alternative | Methods (Analyses) | Supplementary. Long, on a standardized scale; Figs 3–4 and Tables 5–6 carry the result. (Borderline: could be an appendix if effect sizes should appear in the version of record.) |
| Table S3 | Hypothesis support among the 13 models without vegetation structure | Results | Supplementary. Sensitivity analysis; the key ERs are restated in the text. |
| Table S4 | First and second baseline crossings from the estimation model and three sensitivity approaches | Results | Supplementary. Robustness check; the text summarizes the ranges. |
| Table S5 | Number and cumulative area of harvest areas by RΔNBR bin | Methods (Forest harvest data) | Supplementary. Describes the data distribution, which the text summarizes. (Borderline: it is short and could become a main-text table.) |
| Fig. S1 | Recovery curves from the interaction model (H3) | Results | Supplementary. Sensitivity figure. |
| Fig. S2 | Recovery curves without vegetation structure | Results | Supplementary. Sensitivity figure. |

## Other changes made along the way

- `library.bib` was reduced to the 78 references the manuscript
  cites, including the new Dryad dataset, R 4.5.0, and Esri World Imagery entries. Pruning
  did not change the rendered reference list. The full Zotero export is in
  git history.
- `code/build_production_upload.R` (new) rebuilds the whole upload
  folder in one step. `4_manuscript/README.md` documents it.
- `*_outlined.pdf` copies of the four recovery-curve PDFs were added to
  `3_output/cjfm_revisions/v2/figures/manuscript_m3f/`. The originals
  are unchanged.
- ScholarOne reported four LaTeX packages missing (footnotehyper,
  orcidlink, xltabular, xurl). `footnotehyper.sty`, `orcidlink.sty`
  and `xurl.sty` (copied from TinyTeX) are now uploaded beside the
  `.tex`; `xltabular`, loaded by kableExtra but not used by any
  table, was dropped from the `.tex`.
- The track-changes PDF was not regenerated, since the editorial office
  did not ask for it at this stage.
