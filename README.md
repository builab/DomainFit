# DomainFit v2.0
Identify which protein domain fits an isolated cryo-EM density, by fitting AlphaFold domains into it with ChimeraX.

Goal: given a list of candidate proteins and an isolated density, find the protein (domain) that best fits the density geometrically. Works on Linux and macOS.

The main workflow needs only **ChimeraX** and **Python** (no Phenix, no R):

1. `get_domains_using_pae.py`: download AlphaFold DB models and split them into single-domain PDBs
2. `fit_domains_in_chimerax.py`: fit every domain into the density and score it (correlation, p-value)
3. Analyse: plot, view and filter the top hits

Older and optional tools (Phenix-based domain parsing, ColabFold / AlphaFold3 models, extra plots) are in [`ext_scr/`](ext_scr/README.md).

Try the [example](example/example.md) to test your installation.

## Requirements
- **ChimeraX** 1.5 or higher (https://www.cgl.ucsf.edu/chimerax/)
- **Python** 3.10 or higher, tested with numpy 2.1, pandas 2.2.3, matplotlib and tqdm

## Installation

It is easiest to use a conda environment, to avoid conflicts between numpy versions (1 and 2):

	conda create -n DomainFit python=3.10
	conda activate DomainFit
	pip install numpy==2.1 pandas==2.2.3 matplotlib tqdm

	git clone https://github.com/builab/DomainFit.git
	cd DomainFit
	./install.sh

Before each use:

	source DOMAIN_FIT_DIR/source_env.sh

This puts both the main scripts and the `ext_scr/` scripts on your PATH.

On macOS, set `chimerax_path` in `fit_domains_in_chimerax.py` and `load_tophits_in_chimerax.py` to your ChimeraX binary, e.g. `/Applications/ChimeraX-1.10.1.app/Contents/MacOS/ChimeraX`.

**No need to install pandas (or anything else) with ChimeraX's Python.** Earlier versions of DomainFit needed pandas inside ChimeraX. Now the scripts that run inside ChimeraX use only numpy, which ChimeraX already includes. This applies to the extended scripts in `ext_scr/` too. BioPython and R are no longer needed either.

## Workflow

### 1. Get single-domain PDBs from AlphaFold DB
`get_domains_using_pae.py` downloads each AlphaFold DB model and its PAE file, splits the protein into domains (PAE graph with a 3D-contact bonus, spectral splitting) and writes one PDB per domain. Residues with pLDDT < 50 are left out.

> Input: a list of UniProt IDs (CSV/TSV/text; the ID column is detected automatically) or IDs typed with -u

> Output: `single_domains/<ID>_D<n>.pdb`, `domains.csv`, `discarded_domains.csv`, `errors.csv` (IDs with no AlphaFold model, etc.), `domain_histograms.png`

	get_domains_using_pae.py -i list_proteins.csv -t 5 --min-length 40 --max-length 1000 -o single_domains

- `-t` is the PAE threshold (Å): lower gives more, smaller domains; higher gives fewer, larger ones.
- `--plot` saves `<ID>_PAE.png` with the domains boxed, useful for checking a few proteins before a big run.
- Downloads are cached in `single_domains/alphafold_cache`, so running the same command again continues where it stopped.
- Run it without arguments for a guided mode, or with `-h` for all options.

> **Not using AlphaFold DB models?** `get_domains_using_pae.py` only works on models downloaded from AlphaFold DB, together with their PAE files. For **local models**, such as predictions from **ESMFold / ESMFold2**, ColabFold or AlphaFold3, or any structure files **without a PAE file**, use the Phenix-based domain parsing in [`ext_scr/`](ext_scr/README.md#local-models-without-pae-esmfold--esmfold2--other-predictors). It splits `.pdb`/`.cif` models into domains from the structure alone, and its output goes straight into step 2. This includes proteins listed in `errors.csv` because they have no AlphaFold DB model.

### 2. Fit all domains into the density
Each domain is fitted into the density with ChimeraX `fitmap` (no-GUI mode, in parallel). For each domain, the script saves the best-fit PDB, a screenshot, all fits as a CSV, and p-values for the fits (`<domain>_pvalues.csv`). The results are summarised in `fit_logs.txt` and `fit_logs_revised.csv` (sorted by BH-adjusted p-value, then correlation about mean).

> Input: single-domain PDB folder, density map, map level, resolution, number of search placements, number of processors

> Output: solutions folder with best-fit PDBs, PNGs, CSVs, `fit_logs_revised.csv`

	fit_domains_in_chimerax.py inputDir outputDir inputMap mapLevel resolution searchNo noProcessor

Scripts involved:
- `fit_domains_in_chimerax.py`: batch driver (runs ChimeraX in parallel, compiles the logs)
- `fit_in_chimerax.py`: fits one domain inside ChimeraX
- `pval_from_solutions.py`: p-values for one domain's fits. It is run automatically inside ChimeraX and can also be run on its own: `pval_from_solutions.py domain.csv [correlation_about_mean] [pdf_prefix]`. The method is the same as the R package fdrtool (statistic="normal", cutoff.method="pct0", pct0=0.95): a normal null model is fitted to the central 95% of the Fisher-z transformed scores, and Benjamini-Hochberg adjusted p-values are reported.
- `generate_fit_log_revised.py`: rebuilds `fit_logs_revised.csv` from the `*_pvalues.csv` files, e.g. after an interrupted run:

		generate_fit_log_revised.py solutions_dir solutions_dir

### 3. Analyse the results

**visualize_fit_stats.py**: plots -log10(p-value) and -log10(BH-adjusted p-value) against the normalized correlation coefficient, with an optional size filter. Saves `summaryplot.eps` in the solutions folder.

	visualize_fit_stats.py solutions/fit_logs_revised.csv minsize

**load_tophits_in_chimerax.py**: writes a .cxc file that opens the density and the top hits in ChimeraX.

	load_tophits_in_chimerax.py density solutions_dir number_of_top_hit minsize

**filter_solution_list.py**: writes a new solution list without domains smaller than minsize.

	filter_solution_list.py solutions/fit_logs_revised.csv minsize

**clean_up_solutions.py**: when you are done, keeps only the files of the top N hits in the solutions folder.

	clean_up_solutions.py solutions_dir numberTopHitsRetained

## Extended scripts
See [`ext_scr/README.md`](ext_scr/README.md) for:
- **Local models without PAE**: ESMFold / ESMFold2 predictions, or any `.pdb`/`.cif` models that have no PAE file, split into domains with Phenix
- Phenix-based domain parsing (the original DomainFit v1 steps 1-3)
- ColabFold / AlphaFold3 predictions for proteins missing from AlphaFold DB
- Extra plots: p-value diagnostic PDFs, polar plots, solutions across many densities

## Changelog
- v2.0 (2026/12): main workflow without Phenix or R. New `get_domains_using_pae.py` (domains straight from AlphaFold DB). P-values computed in Python inside ChimeraX. Optional scripts moved to `ext_scr/`. License changed to GPL-3.0.
- v1.3.1 (2026/05/14): fix for AlphaFold DB v6.
- v1.3 (2026/01/05): tqdm progress bar, as in DomainSeeker.
- v1.2 (2025/01/20): MIT license.
- 2024/06/15: better domain parsing using PAE.

## License
DomainFit is free software, licensed under the GNU General Public License v3.0 or later (see [LICENSE](LICENSE)). The p-value calculation follows the method of the GPL-licensed R package fdrtool (Strimmer 2008).

## Citation
If you use DomainFit for your work, please cite the following publication:

	Gao, J., Tong, M., Lee, C., Gaertig, J., Legal., T., Bui, K.H., (2024) DomainFit: Identification of Protein Domains in cryo-EM maps at Intermediate Resolution using AlphaFold2-predicted Models. Structure. Doi: https://doi.org/10.1016/j.str.2024.04.017
