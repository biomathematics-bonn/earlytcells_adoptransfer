# earlyTcells_adopTransfer

Analysis code for the manuscript

**Spatiotemporal dissection of early Tfh and Th1 differentiation reveals a pre-diversified naive T cell pool**

## Repository structure

| Folder | Content | Figures |
|---|---|---|
| [`scrnaseq_gitlab/`](scrnaseq_gitlab/) | scRNA-seq time course after adoptive transfer (days 0–6): preprocessing, integration, T-cell annotation, module scores; GEX + TCR + hashtag data of CD62L/KLF2-sorted naive CD4 T cells (mouse); dual-TCR analysis of a public human CD4 T-cell reference | Fig. 2, 3a, 5d–f, 6a–d, 6g–i; Suppl. Fig. 2b, 5 |
| [`xenium_gitlab/`](xenium_gitlab/) | Xenium In Situ data (two slides): QC, cell-type and Tg-subtype annotation, T/B-border inference, positioning of transgenic T cells relative to the border | Fig. 4; Suppl. Fig. 4 |
| [`mathematical_modelling/`](mathematical_modelling/) | Mathematical model of early T-helper differentiation and proliferation (ODE model, parameter fitting) | Fig. 3c–e; Suppl. Fig. 3b; Suppl. Tables 2–3 |

Every folder has its own README with the order of the scripts, inputs / outputs and a table that maps each
figure panel to the script and output file that produce it. Output files of manuscript panels carry the panel as
prefix (e.g. `Fig4c_...pdf`).

Flow-cytometry data (Fig. 1, 3b, 5b–c, 6e–f, 7; Suppl. Fig. 1, 3a, 6) were analysed with FlowJo / GraphPad Prism
and are not part of this repository.

## System requirements and installation

* **Operating system:** Linux x86-64; tested on Ubuntu 22.04.5 LTS (server) and Ubuntu 24.04.5 LTS (workstation). The environment files were exported on Linux and contain Linux-specific packages.
* **Software:** conda / mamba. Every folder contains the conda environment(s) used for its analyses with exact
  package versions (see the folder README); create them with `conda env create -f <file>.yml`. Typical installation
  time: about 30–60 min per environment.
* **Hardware:** no special hardware and no GPU required; for the Xenium analysis (~1.5 million cells), TCR analysis, reanalysis of the human data, and mathematical modelling scripts were run on a Linux server with 512 GB RAM. The longitudial scRNA seq data was run on a Linux computer with 80GB RAM.

## Running the code and expected output

The scripts are the analysis code of this study, not a general-purpose software tool. They run on the data deposited
for this study (see *Data availability*), which serve as input; no separate demo data set is provided. Run the scripts
of each folder in the order given in its README. The expected outputs are the figure panels and tables listed in the
figure tables of the folder READMEs. Approximate run times on <hardware>:

| Folder | Run time |
|---|---|
| `scrnaseq_gitlab/` | less than an hour for longitudinal scrna-seq, 15 mins for TCR, 1-2 h for reanalysis of human sc-data |
| `xenium_gitlab/` | 1-2 h (with recomputation of whole UMAP ca 6h)  |
| `mathematical_modelling/` | 1 run approx 1-5min (depending on model and initial values) |

## License

MIT License – see `LICENSE`

## Data availability

| Data set | Repository | Accession |
|---|---|---|
| scRNA-seq time course, processed Seurat object | Zenodo | |
| GEX + TCR + hashtags, CD62L/KLF2-sorted naive CD4 T cells | GEO | GSE354524 |
| Xenium In Situ (two slides, raw and processed) | GEO | GSE354577 |
| Human CD4 T-cell reference (Terekhova et al.) | Synapse | syn49637038 |

Paths in the scripts are relative to the respective folder; the expected layout of the data folders is
described in each folder's README.


