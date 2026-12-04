# DomainFit example (v2.0 workflow)

## Goal
Find the protein whose domain fits the density [density2.mrc](density2.mrc), out of 164 candidate proteins in [list_proteins.csv](list_proteins.csv).

The example uses the main v2.0 workflow, which needs only ChimeraX and Python (no Phenix, no R):

| Step | Script | Output |
|---|---|---|
| 1. Get domains | `get_domains_using_pae.py` | `single_domains/` |
| 2. Fit domains | `fit_domains_in_chimerax.py` | `solutions/` |
| 3. Analyse | `visualize_fit_stats.py`, `load_tophits_in_chimerax.py`, `filter_solution_list.py` | plots, ChimeraX session, filtered list |
| 4. Clean up | `clean_up_solutions.py` | smaller `solutions/` |

## Before you start
Install DomainFit as described in the [README](../README.md), then run the example from this folder:

	conda activate DomainFit
	source DOMAIN_FIT_DIR/source_env.sh
	cd DOMAIN_FIT_DIR/example

Step 1 needs internet access to the AlphaFold DB (alphafold.ebi.ac.uk).

## Step 1: Get single-domain PDBs from AlphaFold DB
For each protein in `list_proteins.csv`, this step:
- downloads the AlphaFold DB model and its PAE file
- splits the protein into domains using the PAE plot (5 Å threshold)
- leaves out low-confidence residues (pLDDT < 50)
- saves every domain of 40-1000 amino acids as its own PDB in `single_domains`. The upper limit catches proteins where the splitting fails.

	get_domains_using_pae.py -i list_proteins.csv -t 5 --min-length 40 --max-length 1000 -o single_domains

The UniProt ID column of the CSV is found automatically. Domains are named `<UniProtID>_D<n>.pdb`, e.g. `Q238X3_D1.pdb`, `Q238X3_D2.pdb`.

What to check in `single_domains`:
- `domains.csv`: every kept domain with its residue range, mean PAE and mean pLDDT.
- `discarded_domains.csv`: domains outside the 40-1000 residue range.
- `domain_histograms.png`: domains per protein and residues per domain.
- `errors.csv`: proteins that could not be processed. In this example, 4 proteins (I7M688, I7LWA5, I7LU47, Q230X9) have no AlphaFold DB model. They tend to be big proteins (> 100 kDa). For the example, just ignore them (see [Proteins missing from AlphaFold DB](#proteins-missing-from-alphafold-db) below).

To see how a protein was split, add `--plot`. It saves `<ID>_PAE.png`, the PAE plot with each domain boxed in red. If a protein looks under-split (one domain where you expect two), try a lower threshold, e.g. `-t 4`. If it has many small domains, try a higher one, e.g. `-t 8`.

Downloads are cached in `single_domains/alphafold_cache`. If the run stops (network error, Ctrl+C), run the same command again and it continues without downloading again.

## Step 2: Fit all domains into the density
Every domain in `single_domains` is fitted into `density2.mrc` with the ChimeraX `fitmap` command. ChimeraX runs with no screen, many domains at a time. The arguments are:
- **map level** (0.886): read it from ChimeraX for your density.
- **resolution** of the search (4 Å).
- **number of initial placements** per domain (200).
- **number of processors** (10). Use more if your machine has them: each ChimeraX process needs little memory for a small density.

	fit_domains_in_chimerax.py single_domains solutions density2.mrc 0.886 4 200 10

For each domain, `solutions` contains:
- `<domain>_bestfit.pdb`: the best-fit position
- `<domain>.png`: a screenshot (Linux only)
- `<domain>.csv`: all fits
- `<domain>_pvalues.csv`: the fits with their p-values

The p-values are computed inside ChimeraX during the fit.

The summary of all domains is in:
- `solutions/fit_logs.txt`: one line per domain: number of residues, best correlation, correlation about mean, eta0, p-value and Benjamini-Hochberg (BH) adjusted p-value.
- `solutions/fit_logs_revised.csv`: the same, sorted by BH-adjusted p-value (best first), then by correlation about mean. This is the file the analysis scripts use.

If the run was interrupted, rebuild `fit_logs_revised.csv` from the per-domain p-value files:

	generate_fit_log_revised.py solutions solutions

**Optional: fit the complete models.** To see how the complete AlphaFold models fit, fit the full models that step 1 downloaded to `single_domains/alphafold_cache`. You might get lucky if the tertiary structure of the model is good. Full models need more initial placements (400-800) and a bigger segmented density. As a demonstration:

	fit_domains_in_chimerax.py single_domains/alphafold_cache solutions_complete density2.mrc 0.886 4 400 10

## Step 3: Analyse the results

### Plot p-values against correlation
Open `solutions/fit_logs_revised.csv` in Excel for the details. For a quick overview of all fits:

	visualize_fit_stats.py solutions/fit_logs_revised.csv

This plots -log10(p-value) and -log10(BH-adjusted p-value) against the normalized correlation coefficient (correlation about mean). The plot is also saved as `solutions/summaryplot.eps`. Add a minimum size in amino acids to leave out small domains, e.g. `visualize_fit_stats.py solutions/fit_logs_revised.csv 80`.

True hits stand apart in the top right corner. In the run shown below, the top 2 hits are clearly distinct from all other solutions, so they are likely paralogs.

![summaryplot](https://github.com/builab/DomainFit/blob/main/example/summaryplot.png?raw=true)

### View the top hits in ChimeraX
Write a ChimeraX command file (`load_tophits.cxc`) that opens the density and the best-fit PDBs of the top hits. Here it loads the top 2 hits of at least 80 amino acids. The size filter removes small domains that reach good correlations by chance.

	load_tophits_in_chimerax.py density2.mrc solutions 2 80

ChimeraX should open from the terminal. If it does not, open `load_tophits.cxc` in ChimeraX yourself. The hits are ordered by rank: model #2 is rank 1, #3 is rank 2, and so on. In the run shown below, the top 2 hits are the two PACRG paralogs.

![tophits](https://github.com/builab/DomainFit/blob/main/example/tophits.png?raw=true)

Note: the two figures come from an earlier DomainFit version, which made its domains with Phenix. With v2.0 domains, the domain names and exact values can differ.

### Filter the solution list by size
Write a new solution list without domains of 80 amino acids or fewer:

	filter_solution_list.py solutions/fit_logs_revised.csv 80

This creates `solutions/fit_logs_revised_min80.csv`.

### Optional: p-value diagnostic plots
For a closer look at how the p-values of the top hits were computed (score histograms, the fitted null model, sorted p-values), make one PDF per hit for the top 10 hits:

	generate_pvalue_plots.py solutions/fit_logs_revised.csv 10

## Step 4: Clean up
When you have found your protein, clean up the solutions folder. The script reads `fit_logs_revised.csv` and keeps only the files of the top 10 hits:

	clean_up_solutions.py solutions 10

## Proteins missing from AlphaFold DB
To include the 4 proteins without an AlphaFold DB model (listed in `single_domains/errors.csv`):
1. Predict them with ColabFold, AlphaFold3, ESMFold or ESMFold2.
2. Split the predictions into domains with the scripts in [`ext_scr/`](../ext_scr/README.md#local-models-without-pae-esmfold--esmfold2--other-predictors). These need Phenix, but not a PAE file.
3. Fit the resulting domains as in step 2.

For example, with localcolabfold:

	retrieve_fasta_from_uniprot.py --ilist missing_ids.txt --odir fasta
	colabfold_batch fasta colabfold_pred
	copy_colabfold_predictions.py colabfold_pred my_models
	process_predicted_models.py my_models domains 10
	save_domains_from_info.py my_models domains single_domains_extra 40 1000 10
	fit_domains_in_chimerax.py single_domains_extra solutions_extra density2.mrc 0.886 4 200 10

`missing_ids.txt` is a text file with one UniProt ID per line (the IDs from `errors.csv`).
