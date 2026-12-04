#!/usr/bin/env python3
# # -*- coding: utf-8 -*-

"""
@Authors Jerry Gao & Huy Bui
Script to generate p-value stats (z_score histogram etc) for top hits used in manuscript.
"""

import sys,os, subprocess
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
script_dir=os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.dirname(script_dir))  # main DomainFit folder
from pval_from_solutions import compute_pvalues


def print_usage ():
	print("usage: generate_pvalue_plots.py solutions_list number_of_tophits")
	print("\tsolutions_list the revised csv file")
	print("\tnumber_of_tophits Number of hit included in pdf generation (default = 10)")
	print("eg: generate_pvalue_plots.py solutions_density1/fit_logs_revised.csv 100")
	sys.exit()
	
def generate_Rpdf (outlist, model_basename):
	''' Generate the p-value stats and diagnostic plots (<model_basename>_pvalue.pdf) '''
	print(f"Generating p-value stats for {outlist}")
	try:
		compute_pvalues(outlist, "correlation_about_mean", model_basename)
	except Exception as e:
		print(f"Error generating p-value stats for {outlist}: {e}")
		return 1
	return 0
	
if __name__ == "__main__":
	if len(sys.argv) < 2:
		print_usage()

	fitcsv = sys.argv[1]
	if len(sys.argv) == 3:
		noTophits = int(sys.argv[2])
	else:
		noTophits = 10
	
	# Generate plot
	print(f"Plotting result for {fitcsv}")
	if os.path.exists(fitcsv):
		df = pd.read_csv(fitcsv, header = 0)
	else:
		print(f"WARNING: {fitcsv} does not exist. Check again!")
		exit(0)
	
	
	soldir = os.path.dirname(fitcsv)

	for index, row in df.iterrows():
		if index < noTophits:
			domain_name = row['Domain']
			generate_Rpdf(os.path.join(soldir, f"{domain_name}.csv"), os.path.join(soldir, f"{domain_name}"))
		else:
			break	

