#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Split predicted models (.pdb / .cif) into domains with Phenix
process_predicted_model, and write one <model>.domains file per model for
save_domains_from_info.py.

Works on any local models: AlphaFold DB downloads, ColabFold / AlphaFold3,
ESMFold / ESMFold2 or other predictors. A PAE file is optional.

Usage:
    process_predicted_models.py inputDir outputDir noProc [--pae] [--adaptive] [phenix options ...]

    --pae       also use a PAE file for each model: <model>.json or
                <model>_pae.json (AlphaFold format) next to the model.
                Models without one are processed without PAE (with a warning).
    --adaptive  set maximum_domains = ceil(residues / 100) per model,
                unless maximum_domains is given in the phenix options.
    phenix options are passed on to phenix.process_predicted_model;
    default: split_model_by_compact_regions=True

Examples:
    process_predicted_models.py models domains 10
    process_predicted_models.py models domains 10 --pae pae_cutoff=5 pae_graph_resolution=1
    process_predicted_models.py models domains 10 --adaptive maximum_rmsd=.8

Output in outputDir: <model>_domains.pdb (from Phenix) and <model>.domains,
one line per domain, e.g. "D1<TAB>10-150" or "D2<TAB>151-200,320-410".

Requires Phenix 1.21 or higher (sourced). Merges and replaces the former
process_predicted_models_adaptive.py and process_predicted_models_using_pae.py.

@Authors Max Tong & Huy Bui
"""
import math
import multiprocessing
import os
import re
import subprocess
import sys
from datetime import datetime

DEFAULT_OPTIONS = ["split_model_by_compact_regions=True"]
MODEL_EXT = (".pdb", ".cif")


# ---------------------------------------------------------------------------
# Minimal structure reading (no BioPython): residues per chain
# ---------------------------------------------------------------------------
def _cif_atom_rows(path):
    """Yield dicts for _atom_site rows of an mmCIF file (simple tokenizer)."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith("_atom_site."):
            i += 1
            keys = []
            while i < len(lines) and lines[i].startswith("_atom_site."):
                keys.append(lines[i].split()[0][len("_atom_site."):])
                i += 1
            while i < len(lines):
                line = lines[i].strip()
                if not line or line.startswith(("loop_", "_", "#", "data_")):
                    break
                vals = re.findall(r"'[^']*'|\"[^\"]*\"|\S+", line)
                if len(vals) == len(keys):
                    yield dict(zip(keys, (v.strip("'\"") for v in vals)))
                i += 1
            return
        i += 1


def residues_by_chain(path):
    """Ordered dict chain -> sorted list of residue numbers (protein atoms)."""
    chains = {}
    if path.endswith(".cif"):
        for row in _cif_atom_rows(path):
            if row.get("group_PDB") != "ATOM":
                continue
            chain = row.get("auth_asym_id", row.get("label_asym_id", "A"))
            try:
                resnum = int(row.get("auth_seq_id", row.get("label_seq_id")))
            except (TypeError, ValueError):
                continue
            chains.setdefault(chain, set()).add(resnum)
    else:
        with open(path) as fh:
            for line in fh:
                if line.startswith("ATOM  ") and len(line) >= 26:
                    try:
                        resnum = int(line[22:26])
                    except ValueError:
                        continue
                    chains.setdefault(line[21], set()).add(resnum)
    return {c: sorted(r) for c, r in chains.items()}


def count_residues(path):
    return sum(len(r) for r in residues_by_chain(path).values())


# ---------------------------------------------------------------------------
# Domain info
# ---------------------------------------------------------------------------
def domain_segments(chains):
    """
    Turn Phenix domain chains into residue ranges. A domain's residues are
    joined across gaps (e.g. removed low-pLDDT loops) unless the gap contains
    residues of another domain, in which case the domain is written as
    several ranges ("10-50,120-160") so domains never overlap.
    """
    owner = {}
    for k, residues in enumerate(chains.values()):
        for r in residues:
            owner[r] = k
    out = []
    for k, residues in enumerate(chains.values()):
        if not residues:
            continue
        segs, start, prev = [], residues[0], residues[0]
        for r in residues[1:]:
            if any(owner.get(x, k) != k for x in range(prev + 1, r)):
                segs.append((start, prev))
                start = r
            prev = r
        segs.append((start, prev))
        out.append(",".join(f"{a}-{b}" for a, b in segs))
    return out


def write_domains(domains_model, outfile):
    ranges = domain_segments(residues_by_chain(domains_model))
    with open(outfile, "w") as log:
        for n, rng in enumerate(ranges, 1):
            log.write(f"D{n}\t{rng}\n")
    return len(ranges)


# ---------------------------------------------------------------------------
# Running Phenix
# ---------------------------------------------------------------------------
def find_pae(input_dir, model):
    base = model[:-4]
    for name in (f"{base}.json", f"{base}_pae.json"):
        if os.path.exists(os.path.join(input_dir, name)):
            return os.path.join(input_dir, name)
    return None


def execute(job):
    name, cmd, workdir = job
    print(f"start {name}", datetime.now(), flush=True)
    result = subprocess.run(cmd, cwd=workdir, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        tail = result.stderr.strip().splitlines()[-3:]
        print(f"FAILED {name}: " + " | ".join(tail), flush=True)
    return name, result.returncode


def print_usage():
    print(__doc__)
    sys.exit(1)


def main(argv):
    if len(argv) < 3 or argv[0] in ("-h", "--help"):
        print_usage()
    input_dir = os.path.abspath(argv[0])
    output_dir = os.path.abspath(argv[1])
    threads = int(argv[2])
    rest = argv[3:]
    use_pae = "--pae" in rest
    adaptive = "--adaptive" in rest
    unknown = [a for a in rest if a.startswith("--") and a not in ("--pae", "--adaptive")]
    if unknown:
        sys.exit(f"Unknown option(s): {' '.join(unknown)}")
    options = [a for a in rest if not a.startswith("--")] or list(DEFAULT_OPTIONS)

    os.makedirs(output_dir, exist_ok=True)
    print(f"Phenix options: {' '.join(options)}"
          f"{'  [PAE]' if use_pae else ''}{'  [adaptive maximum_domains]' if adaptive else ''}")

    jobs, no_pae = [], []
    for model in sorted(os.listdir(input_dir)):
        if not model.endswith(MODEL_EXT) or model.endswith(("_domains.pdb", "_domains.cif")):
            continue
        path = os.path.join(input_dir, model)
        opts = list(options)
        if use_pae:
            pae = find_pae(input_dir, model)
            if pae:
                opts.append(f"pae_file={pae}")
            else:
                no_pae.append(model)
        if adaptive and not any(o.replace(" ", "").startswith("maximum_domains=") for o in opts):
            n_res = count_residues(path)
            opts.append(f"maximum_domains={max(1, math.ceil(n_res / 100))}")
            print(f"{model}: {n_res} residues -> {opts[-1]}")
        prefix = os.path.join(output_dir, model[:-4] + "_domains")
        cmd = ["phenix.process_predicted_model", path, f"processed_model_prefix={prefix}"] + opts
        jobs.append((model, cmd, output_dir))

    if not jobs:
        sys.exit(f"No .pdb or .cif models found in {input_dir}")
    if no_pae:
        print(f"WARNING: no PAE file (<model>.json or <model>_pae.json) for {len(no_pae)} model(s), "
              f"processed without PAE: {' '.join(no_pae[:10])}{' ...' if len(no_pae) > 10 else ''}")

    with multiprocessing.Pool(processes=threads) as pool:
        results = pool.map(execute, jobs)
    failed = [name for name, code in results if code != 0]

    # Domain info files, and clean up Phenix side files
    n_written = 0
    for f in sorted(os.listdir(output_dir)):
        path = os.path.join(output_dir, f)
        if re.search(r"_domains_[A-Za-z0-9]+\.(pdb|cif)$", f) or f.endswith("remainder.seq"):
            os.remove(path)
        elif f.endswith(("_domains.pdb", "_domains.cif")):
            base = re.sub(r"_domains\.(pdb|cif)$", "", f)
            n = write_domains(path, os.path.join(output_dir, f"{base}.domains"))
            print(f"{base}.domains: {n} domain(s)")
            n_written += 1

    print(f"\nDone: {n_written} of {len(jobs)} models parsed into domains in {output_dir}")
    if failed:
        with open(os.path.join(output_dir, "failed_models.txt"), "w") as fh:
            fh.write("\n".join(failed) + "\n")
        print(f"{len(failed)} model(s) failed; listed in {output_dir}/failed_models.txt")


if __name__ == "__main__":
    main(sys.argv[1:])
