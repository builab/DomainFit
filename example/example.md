# DomainFit example

## Goal: Find the identity of the domain beloging to [density2.mrc](density2.mrc)


## Step 1: Get single-domain PDBs from AlphaFold DB

[`list_proteins.csv`](list_proteins.csv) is a shortened list of 164 proteins. This step downloads the AlphaFold DB model and PAE file of each protein, splits it into domains, and saves every domain of 40-1000 amino acids as its own PDB in the `single_domains` folder. The upper limit catches cases where the domain splitting fails.

	get_domains_using_pae.py -i list_proteins.csv -t 5 --min-length 40 --max-length 1000 -o single_domains

To check how a few proteins were split, add `--plot`: each `<ID>_PAE.png` shows the PAE plot with the domains boxed in red. `single_domains/domains.csv` lists every domain with its residue range.

Proteins without an AlphaFold DB model are listed in `single_domains/errors.csv`. In this example there are 4 (I7M688, I7LWA5, I7LU47, Q230X9). They tend to be big proteins (> 100 kDa). For the example, just ignore them. Otherwise, predict them with ColabFold or AlphaFold3 and parse them with the scripts in [`ext_scr/`](../ext_scr/README.md).

## Step 2: fit_domains_in_chimerax.py
Fitting all domains from `single_domains` folder in the `density2.mrc` using ChimeraX: Take each domain and fit it into the density automatically using ChimeraX built-in function *fitmap* in no screen mode. The script writes best fitted position of PDB for each domain in `solutions` folder. The script also generates a non-sorted csv file and sorted csv file (`solutions/fit_logs.csv` and `solutions/fit_logs_revised.csv`) to document all hits and their respective values (number of residues, correlation, overlap, correlation about mean, p-value etc.). You need to determine the map level from ChimeraX (here 0.886) and the resolution of the search (here 4 Å). We use 10 processors here but if your machine has more, use more since ChimeraX will be run in no screen mode and require small memory for the small density.

	fit_domains_in_chimerax.py single_domains solutions density2.mrc 0.886 4 200 10

Alternatively, to see how the complete AlphaFold models fit into the density, fit the full models that step 1 downloaded to `single_domains/alphafold_cache`. You might get lucky if the tertiary structure of the AlphaFold model is good. For full models, use more initial search placements (400-800) and a bigger segmented density. As this is only a demonstration, just run the command below to see if you find the protein.

	fit_domains_in_chimerax.py single_domains/alphafold_cache solutions_complete density2.mrc 0.886 4 400 10


## Step 3: Analysing results

### Visualize the p-value & correlations
You can look at the `solutions/fit_logs_revised.csv` in Excel for details. For a quick visualization of the overall fitting

	visualize_fit_stats.py solutions/fit_logs_revised.csv
	
	
A graph of -log10(pvalue) and -log10(BenjaminiHochberg_adjusted_pvalue) vs. Normalized correlation coefficient should show up. The graph is also saved as `solutions/summaryplot.eps`. In this case, the top 2 hits (right top corner) are clearly distinct from other solutions. So, they are likely paralogs.


![summaryplot](https://github.com/builab/DomainFit/blob/main/example/summaryplot.png?raw=true)


### Visualize the top hits in ChimeraX
Generate a .cxc file to load the top hits for visualization in ChimeraX. Here, we choose to load only the top 5 hits with the minimum size of 80 amino acids. Size filtering is helpful in filtering small domains fitting wrongly with good correlations.

	load_tophits_in_chimerax.py density2.mrc solutions 2 80

ChimeraX is supposed to open from the terminal. If it is not, open the `load_tophits.cxc` using ChimeraX manually. The domains are sorted by rank in ChimeraX, #2 = rank 1, #3 = rank 2, etc. As you can clearly see, the top 2 hits are paralogs (PACRG paralogs)


![summaryplot](https://github.com/builab/DomainFit/blob/main/example/tophits.png?raw=true)


### Filter the solution list file size
Generate a new .csv file with a minimum size in amino acids filtering. Filter all domains < 100 amino acids. The output .csv will contain NO domain with a size < 100 amino acids. A new solution list file `solutions_example/fit_logs_revised_min80.csv` is created in this case.

	filter_solution_list.py solutions/fit_log_revised.csv 80
	
	
## Step 4: Clean up results
Once you are done analyzing and found your data, you can clean up the data. The script reads `fit_log_revised.csv` file in the provided directory and only keeps the top X (10 in this case) hits.

	clean_up_solutions.py solutions 10
