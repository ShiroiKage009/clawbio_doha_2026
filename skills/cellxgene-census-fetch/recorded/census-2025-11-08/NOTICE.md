# Notice: recorded CELLxGENE Census capture

The files in this folder (`slice.h5ad`, `capture.json`) hold data from **CZ CELLxGENE Discover Census, release 2025-11-08** (LTS; Census schema 2.4.0), curated and distributed by CZ CELLxGENE Discover.

## Licence

The data are licensed under **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/). Re-use requires attribution to the original data contributors, given below.

Sources, read 2026-12-06:

- AWS Open Data registry entry, https://raw.githubusercontent.com/awslabs/open-data-registry/main/datasets/biohub-cellxgene-census.yaml: `License: CC-BY 4.0`.
- cellxgene-census README, https://github.com/chanzuckerberg/cellxgene-census/blob/2d356b05178dec539857982f6e8e3cb3ee58fd4b/README.md: "Data in the Census are available for re-use under the CC-BY license." (The repository's code is MIT.)
- CZ CELLxGENE Discover Data Submission Policy, https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data: "anyone will be able to access it subject to a CC-BY 4.0 license, meaning they can download, share, and use the data without restriction beyond providing attribution to the original data contributor(s)".

## Source datasets

Each citation string is the `citation` field of the release's `census_info/datasets` table, copied into `capture.json`.

### Single-nucleus cross-tissue molecular reference maps to decipher disease gene function

- Collection: Single-nucleus cross-tissue molecular reference maps to decipher disease gene function; DOI 10.1126/science.abl4290
- Dataset 4ed927e9-c099-49af-b8ce-a2652d069333, version 002308e1-0121-4aa1-b8f2-9d034cf44b0f
- Citation: Publication: https://doi.org/10.1126/science.abl4290 Dataset Version: https://datasets.cellxgene.cziscience.com/002308e1-0121-4aa1-b8f2-9d034cf44b0f.h5ad curated and distributed by CZ CELLxGENE Discover in Collection: https://cellxgene.cziscience.com/collections/a3ffde6c-7ad2-498a-903c-d58e732f7470

### Total - Cells of the human intestinal tract mapped across space and time

- Collection: Cells of the human intestinal tract mapped across space and time; DOI 10.1038/s41586-021-03852-1
- Dataset 80a2c5b6-02e7-4fc0-9f12-179f5247c1bc, version f34d2b82-9265-4a73-bda4-852933bf2a8d
- Citation: Publication: https://doi.org/10.1038/s41586-021-03852-1 Dataset Version: https://datasets.cellxgene.cziscience.com/f34d2b82-9265-4a73-bda4-852933bf2a8d.h5ad curated and distributed by CZ CELLxGENE Discover in Collection: https://cellxgene.cziscience.com/collections/e33ffcd3-7cbf-4b8c-b0f4-85587ad5019a

### A Single-Cell Transcriptome Atlas of the Human Pancreas

- Collection: Muraro Pancreas; DOI 10.1016/j.cels.2016.09.002
- Dataset b07e5164-baf6-43d2-bdba-5a249d0da879, version e4218427-f7ce-4506-a8fd-40607a652149
- Citation: Publication: https://doi.org/10.1016/j.cels.2016.09.002 Dataset Version: https://datasets.cellxgene.cziscience.com/e4218427-f7ce-4506-a8fd-40607a652149.h5ad curated and distributed by CZ CELLxGENE Discover in Collection: https://cellxgene.cziscience.com/collections/6e8c5415-302c-492a-a5f9-f29c57ff18fb

## Changes

This is a modified subset: 100 cells x 6 genes of the release. It was fetched on 2026-12-06 by `skills/cellxgene-census-fetch/validation/ccf_record_fixture.py` with `cellxgene_census.get_anndata` (cellxgene-census 1.17.0), filtered to every cell of cell types CL:0002280, CL:0002457, CL:0008024 (any tissue, primary and duplicate cells) and genes ENSG00000100604 (CHGA), ENSG00000111640 (GAPDH), ENSG00000115263 (GCG), ENSG00000116031 (CD207), ENSG00000157005 (SST), ENSG00000254647 (INS). The raw counts were kept as float32; cell and gene metadata were cut to the columns of `ccf_defaults.json` and stored as plain strings; cells were ordered by `soma_joinid` and genes by `feature_id`; the feature presence matrix was cut to the slice's datasets and genes (`uns['feature_presence']`). `capture.json` adds rows of the release's own metadata tables.
