# DomainFit extended scripts

These scripts are optional and not needed for the main workflow (see the [main README](../README.md)). `source_env.sh` puts them on your PATH as well, so you can run them by name.

Extra requirements, only for the scripts that use them:
- **Phenix** 1.21 or higher (https://phenix-online.org/): `process_predicted_models.py`
- **scipy**: `plot_domain_histogram.py`
- **pandas inside ChimeraX**: `save_domains_from_info.py` (through `save_domain_single_from_info.py`) and `write_pdb_length.py` run inside ChimeraX and need pandas there:

		# macOS
		/Applications/ChimeraX-1.7.1.app/Contents/bin/python3.11 -m pip install pandas
		# Linux
		/usr/lib/ucsf-chimerax/bin/python3.11 -m pip install pandas==2.2.3

  On macOS, also set `chimerax_path` in `save_domains_from_info.py`.

## Local models without PAE (ESMFold / ESMFold2 / other predictors)
`get_domains_using_pae.py` in the main folder needs AlphaFold DB models together with their PAE files. Use the scripts below instead when your models are **local files without a PAE file**, for example:
- **ESMFold** predictions. The ESM Atlas / ESMFold server gives no PAE for new predictions.
- **ESMFold2** predictions. ESMFold2 computes a PAE (`result.pae`), but it writes only the mmCIF unless you save the PAE yourself.
- any other `.pdb`/`.cif` models: other predictors, homology models, edited structures.

`process_predicted_models.py` splits the models into domains from the structure alone (Phenix `process_predicted_model`, using the pLDDT in the B-factor column). No PAE file is needed.

1. Put all models in one folder, one file per protein, named after the protein (e.g. `P69905.pdb` or `P69905.cif`). ESMFold2 writes mmCIF (`result.complex.to_mmcif()`), which works as it is.
2. Parse them into domains (Phenix must be sourced):

		process_predicted_models.py my_models domains 10

3. Save each domain as a single PDB, keeping 40-1000 residues:

		save_domains_from_info.py my_models domains single_domains 40 1000 10

4. Fit `single_domains` with `fit_domains_in_chimerax.py` (main workflow, step 2).

If you do have PAE files (AlphaFold-format JSON named `<model>.json` or `<model>_pae.json` next to each model, e.g. saved from ESMFold2 or written by `rank_AF3_models.py`), add `--pae` in step 2. Models without a PAE file are still processed, without PAE. Steps 1-3 below show the same tools used on AlphaFold DB downloads.

## Phenix-based domain parsing (DomainFit v1 steps 1-3)
`get_domains_using_pae.py` in the main folder replaces these steps. Use them if you want Phenix's `process_predicted_model` domain parsing, or to parse your own predictions (see the next section).

### 1. Fetch AlphaFold PDBs (and PAEs)
> Input: a list of UniProt IDs (1 per line) in text format (.txt or .csv)

> Output: a folder of PDBs downloaded from alphafold.ebi.ac.uk; `missingAF.log` lists proteins without a model

	getAlphaFoldPDBs.py --ilist list_proteins.csv --odir pdb_files
	getAlphaFoldPAEs.py --ilist list_proteins.csv --odir pdb_files --ignore_existing

The ID list must be free of special characters, otherwise you get a Unicode utf-8 error.

### 2. Parse the models into domains with Phenix
Phenix must be sourced. `process_predicted_models.py` reads every `.pdb`/`.cif` in the input folder and writes domain-parsed models (`<model>_domains.pdb`) and domain info files (`<model>.domains`, e.g. `D1<TAB>10-150`, or `D2<TAB>151-200,320-410` for a domain made of several pieces). Models that Phenix could not process are listed in `failed_models.txt`.

	process_predicted_models.py pdb_files domains nocpu [--pae] [--adaptive] [phenix options]

- No phenix options: `split_model_by_compact_regions=True` is used. Any `key=value` options you give replace this default and are passed to `phenix.process_predicted_model`.
- `--pae` also uses the PAE file of each model (`<model>.json` or `<model>_pae.json`), as in https://github.com/tristanic/pae_to_domains. Raise pae_graph_resolution from 1 to 5 for more domains:

		process_predicted_models.py pdb_files domains 10 --pae pae_graph_resolution=1

- `--adaptive` sets `maximum_domains` to about 1 domain per 100 residues for each model (rarely needed).

### 3. Save each domain as a single PDB
Writes one PDB (plus a screenshot) per domain, keeping domains between minResidueNo and maxResidueNo residues. Runs ChimeraX in parallel.

	save_domains_from_info.py pdb_files domains single_domains minResidueNo maxResidueNo nocpu

The output folder goes straight into `fit_domains_in_chimerax.py`.

### Domain statistics
**plot_domain_histogram.py**: histogram of residues per domain from a folder of `.domains` files.

	plot_domain_histogram.py domain_info_dir

**write_pdb_length.py**: run inside ChimeraX; writes the length of every PDB in a folder and flags those outside minAA-maxAA.

	runscript write_pdb_length.py input_dir minAA maxAA

## Your own predictions (ColabFold / AlphaFold3)
For proteins without an AlphaFold DB model (`errors.csv` from `get_domains_using_pae.py`, or `missingAF.log`).

Download the FASTA files and predict them, e.g. with localcolabfold (https://github.com/YoshitakaMo/localcolabfold):

	retrieve_fasta_from_uniprot.py --ilist missingAF.log --odir fasta
	colabfold_batch fasta colabfold_pred

Copy and rename the top-ranked ColabFold model (rank_001) of each protein into the PDB folder:

	copy_colabfold_predictions.py colabfold_pred pdb_files

AlphaFold3: rank the models and extract the PAE in AlphaFold DB format, then copy the top model (rank_000):

	rank_AF3_models.py af3_output_dir
	copy_AF3_predictions.py af3_output_dir pdb_files

Then parse the folder into domains with step 2 and step 3 above.

## Extra analysis and publication plots
**generate_pvalue_plots.py**: one diagnostic PDF per top hit (score histograms, fitted null model, sorted p-values), from the domain's fit CSV in the solutions folder.

	generate_pvalue_plots.py solutions/fit_logs_revised.csv number_of_tophits

**visualize_pvalue.py**: polar plot of the top hit of each solution list, coloured by p-value, BH-adjusted p-value or correlation about mean.

	visualize_pvalue.py solutions_csv_list.txt column minsize

**visualize_solutions.py**: top solutions from many densities in one figure. The input is a text file listing the `fit_logs_revised.csv` of each density.

	visualize_solutions.py solutions_csv_list.txt cutoff_rank min_size plot.eps
