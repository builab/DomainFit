#!/usr/bin/env python3
"""
===============================================================================
 DomainFit v6 - split AlphaFold models into domains (no Phenix needed)
===============================================================================

 WHAT IT DOES
   For each UniProt ID: downloads the AlphaFold DB model and its PAE file,
   splits the protein into domains (PAE graph + 3D contacts, spectral
   splitting), and writes one PDB file per domain: <ID>_D1.pdb, <ID>_D2.pdb...
   Low-confidence residues (pLDDT < 50) are left out of the domain files.

 REQUIREMENTS
   Python 3.8+, numpy. Optional: matplotlib (plots), certifi (SSL on macOS).
     pip install numpy matplotlib certifi

 QUICK START
   python3 get_domains_using_pae.py                      guided mode: asks
                                                        for IDs and settings
   python3 get_domains_using_pae.py -u P69905 P04637     IDs typed directly
   python3 get_domains_using_pae.py -i ids.csv           IDs from a file
   python3 get_domains_using_pae.py -i ids.csv --plot    + PAE plot per protein
   python3 get_domains_using_pae.py -i ids.csv --ask     file + settings menu
   python3 get_domains_using_pae.py -h                   all options

 INPUT FILE (-i)
   CSV, TSV or plain text; lines starting with # are ignored.
   The UniProt column is found automatically (header such as 'uniprot',
   'uniprot_id', 'accession', 'id', or the column that looks like UniProt
   IDs). Choose it yourself with  -c "UniProt ID"  or  -c 2.

 MAIN SETTINGS (lab defaults)
   -t 5               PAE threshold (A). Lower = stricter = more, smaller
                      domains. Higher = fewer, larger domains.
   --min-length 40    shorter domains are discarded
   --max-length 1000  longer domains are discarded
   -o single_domains  output folder
   Advanced (see -h): --min-plddt 50, --max-conductance 0.20 (higher = more
   splits), --min-segment 10, --contact-weight 1 (0 = PAE only), ...

 OUTPUT (in the output folder)
   <ID>_D<n>.pdb             one file per kept domain
   domains.csv               kept domains: residue ranges, mean PAE/pLDDT,
                             AlphaFold model version
   discarded_domains.csv     domains outside the length limits
   errors.csv                IDs that failed, with the reason
   domain_histograms.png     domains per protein + residues per domain
   histogram_*.csv           the histogram numbers
   <ID>_PAE.png              PAE plot with domains boxed (--plot only)
   domainfit.log             everything printed during the run
   alphafold_cache/          downloaded files, reused on the next run

 LARGE BATCHES
   * Downloads are cached: re-running the same command skips proteins that
     were already downloaded. Ctrl+C stops safely and saves results so far.
   * Share one cache between runs (e.g. testing settings):
       --cache-dir ~/alphafold_cache
   * Be gentle with the AlphaFold DB server: --delay 1 for big lists.
     Failed downloads (429 / 5xx / network) are retried (--retries 6).
   * For tens of thousands of proteins, bulk-download from the AlphaFold DB
     Google Cloud dataset instead of the API (FTP has no PAE files).
   * Proteins with more than 2500 confident residues are skipped (memory);
     change with --max-residues.

 TIPS
   * Remake the histograms without downloading:
       python3 get_domains_using_pae.py --hist-only -o single_domains
   * One domain where you expect two? Lower -t (e.g. 4) or raise
     --max-conductance. Too many small domains? Raise -t (e.g. 8).
   * Check a few results with --plot before a big run.

 METHOD AND CREDITS
   PAE-weighted residue graph (1/PAE, as in Tristan Croll's pae_to_domains)
   with a bonus for 3D contacts, then recursive normalised-cut splitting.
   Defaults (5 A, 40-1000 residues) and <ID>_D<n>.pdb naming follow the
   DomainSeeker / DomainFit convention. Download handling from pae_split.py.

-------------------------------------------------------------------------------
 VERSION HISTORY
 v6  v5 parsing + pae_split.py download/input handling: retries with backoff
     (honours Retry-After), --delay, download cache (--cache-dir,
     --no-cache), CSV/TSV column detection (-c), vectorised smoothing (same
     result as v5, ~30x faster), run log, safe Ctrl+C, progress counter.
 v5  PAE graph edges (1/PAE) with 3D-contact bonus (v3 used contacts only);
     residues without confident contacts no longer block splitting;
     disconnected regions separated first; short fragments (< --min-segment)
     merged into neighbours; domains of any size written; AFDB model
     version recorded; histogram report.
===============================================================================
"""

import argparse
import csv
import json
import re
import ssl
import sys
import time
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np

try:
    import certifi
except ImportError:
    certifi = None

API = "https://alphafold.ebi.ac.uk/api/prediction/"
HEADERS = {"User-Agent": "DomainFit-domain-parser/0.6"}
RETRY_STATUS = {429, 500, 502, 503, 504}
_net = {"delay": 0.5, "last": 0.0, "retries": 6, "cache": None, "ctx": None}


class Tee:
    """Write to the terminal and to the run log at the same time."""
    def __init__(self, stream, log):
        self.stream, self.log = stream, log

    def write(self, text):
        self.stream.write(text)
        self.log.write(text)

    def flush(self):
        self.stream.flush()
        self.log.flush()


# ---------------------------------------------------------------- download
def fetch(url):
    """GET with a minimum gap between requests; retry with exponential
    backoff on 429 / 5xx / network errors, honouring Retry-After.
    A 404 is not retried."""
    if not url.startswith("https://"):
        raise ValueError("Expected HTTPS URL")
    if _net["ctx"] is None:
        _net["ctx"] = (ssl.create_default_context(cafile=certifi.where())
                       if certifi else ssl.create_default_context())
    last = None
    for attempt in range(_net["retries"] + 1):
        wait = _net["delay"] - (time.time() - _net["last"])
        if wait > 0:
            time.sleep(wait)
        _net["last"] = time.time()
        retry_after = None
        try:
            with urlopen(Request(url, headers=HEADERS), context=_net["ctx"],
                         timeout=120) as response:
                return response.read()
        except HTTPError as error:
            if error.code == 404:
                raise FileNotFoundError(f"404 not found: {url}") from None
            if error.code not in RETRY_STATUS:
                raise
            last = f"HTTP {error.code}"
            retry_after = error.headers.get("Retry-After")
        except (URLError, HTTPException, TimeoutError,
                ConnectionError) as error:
            last = f"{type(error).__name__}: {error}"
        if attempt == _net["retries"]:
            break
        try:
            pause = float(retry_after)
        except (TypeError, ValueError):
            pause = min(2 ** (attempt + 1), 60)      # 2, 4, 8, 16, 32, 60 s
        print(f"  {last} - waiting {pause:.0f} s before retry "
              f"{attempt + 1}/{_net['retries']}", flush=True)
        time.sleep(pause)
    raise RuntimeError(f"failed to download {url} after {_net['retries']} "
                       f"retries: {last}")


def download(uid):
    """Return (entry, pdb_bytes, pae_bytes) for a UniProt ID, using the
    on-disk cache when it holds all three files."""
    cache = _net["cache"]
    if cache:
        files = (cache / f"{uid}_meta.json", cache / f"{uid}.pdb",
                 cache / f"{uid}_pae.json")
        if all(f.exists() for f in files):
            print("  using cached download", flush=True)
            return (json.loads(files[0].read_text()),
                    files[1].read_bytes(), files[2].read_bytes())
    try:
        metadata = json.loads(fetch(API + uid))
    except FileNotFoundError:
        raise ValueError("No AlphaFold model found") from None
    if not metadata:
        raise ValueError("No AlphaFold model found")
    entry = next((e for e in metadata
                  if e.get("pdbUrl") and e.get("paeDocUrl")), None)
    if entry is None:
        raise ValueError("Missing PDB or PAE URL")
    pdb_raw = fetch(entry["pdbUrl"])
    pae_raw = fetch(entry["paeDocUrl"])
    if cache:   # write the metadata last: it marks a complete download
        files[1].write_bytes(pdb_raw)
        files[2].write_bytes(pae_raw)
        files[0].write_text(json.dumps(entry))
    return entry, pdb_raw, pae_raw


def parse_pae(raw):
    obj = json.loads(raw)
    if isinstance(obj, list):
        obj = obj[0]
    if "predicted_aligned_error" in obj:
        pae = np.asarray(obj["predicted_aligned_error"], dtype=np.float32)
    elif "pae" in obj:
        pae = np.asarray(obj["pae"], dtype=np.float32)
    elif all(k in obj for k in ("residue1", "residue2", "distance")):
        a = np.asarray(obj["residue1"], dtype=int) - 1
        b = np.asarray(obj["residue2"], dtype=int) - 1
        n = max(int(a.max()), int(b.max())) + 1
        pae = np.full((n, n), np.nan, dtype=np.float32)
        pae[a, b] = np.asarray(obj["distance"], dtype=np.float32)
    else:
        raise ValueError("Unknown PAE format")
    if (pae.ndim != 2 or pae.shape[0] != pae.shape[1]
            or not np.isfinite(pae).all()):
        raise ValueError("Invalid PAE matrix")
    return pae


def parse_pdb(raw):
    coords, plddt, atoms = {}, {}, {}
    for line in raw.decode("utf-8").splitlines():
        if not line.startswith("ATOM  ") or len(line) < 66:
            continue
        if line[21] not in ("A", " "):
            continue
        try:
            r = int(line[22:26])
        except ValueError:
            continue
        atoms.setdefault(r, []).append(line)
        if line[12:16].strip() == "CA" and line[16] in (" ", "A"):
            coords[r] = [float(line[i:i + 8]) for i in (30, 38, 46)]
            plddt[r] = float(line[60:66])
    if not coords:
        raise ValueError("No C-alpha atoms found")
    return coords, plddt, atoms


# ------------------------------------------------------------------- graph
def build_graph(pae, coords, plddt, args):
    n = len(pae)
    ids = np.array(sorted(r for r in coords
                          if 1 <= r <= n and plddt[r] >= args.min_plddt),
                   dtype=int)
    if len(ids) < 2:
        raise ValueError("Too few confident residues")
    if len(ids) > args.max_residues:
        raise ValueError(f"{len(ids)} confident residues exceed "
                         f"--max-residues {args.max_residues}")

    xyz = np.asarray([coords[r] for r in ids], dtype=np.float32)
    dist2 = np.zeros((len(ids), len(ids)), dtype=np.float32)
    for k in range(3):                       # avoids an n*n*3 temp array
        d = xyz[:, k][:, None] - xyz[:, k][None, :]
        dist2 += d * d

    separation = np.abs(ids[:, None] - ids[None, :])
    contacts = ((dist2 <= args.contact_cutoff ** 2)
                & (separation > args.min_sequence_separation))

    ix = ids - 1
    sub = pae[np.ix_(ix, ix)]
    sym = np.maximum((sub + sub.T) / 2, 0.1)
    # PAE graph (as in pae_to_domains): every pair with PAE below the
    # cutoff, weighted 1/PAE^power; 3D contacts add a bonus on top.
    weights = np.where(sym <= args.pae_cutoff,
                       1.0 / sym ** args.pae_power, 0.0)
    weights *= 1.0 + args.contact_weight * contacts
    weights = weights.astype(np.float32)
    np.fill_diagonal(weights, 0)
    return ids, weights


def components(weights, members):
    """Connected components of the sub-graph on `members`."""
    sub = weights[np.ix_(members, members)] > 0
    seen = np.zeros(len(members), dtype=bool)
    out = []
    for start in range(len(members)):
        if seen[start]:
            continue
        stack, comp = [start], []
        seen[start] = True
        while stack:
            i = stack.pop()
            comp.append(i)
            for j in np.nonzero(sub[i] & ~seen)[0]:
                seen[j] = True
                stack.append(j)
        out.append(members[np.sort(comp)])
    return out


def candidate_split(weights, min_size):
    """Best normalised-cut split of a CONNECTED graph."""
    n = len(weights)
    if n < 2 * min_size:
        return None
    degree = weights.sum(axis=1)
    if np.any(degree <= 0):                  # should not happen (connected)
        return None
    inv = 1 / np.sqrt(degree)
    lap = np.eye(n) - inv[:, None] * weights * inv[None, :]
    _, vectors = np.linalg.eigh(lap)
    order = np.argsort(vectors[:, 1] * inv, kind="stable")

    w = weights[np.ix_(order, order)]
    volume = np.cumsum(w.sum(axis=1))
    total = volume[-1]
    internal = np.cumsum(np.cumsum(w, axis=0), axis=1).diagonal()

    best = None
    for k in range(min_size, n - min_size + 1):
        left = volume[k - 1]
        crossing = left - internal[k - 1]
        score = crossing / max(min(left, total - left), 1e-10)
        if best is None or score < best[0]:
            best = (float(score), order[:k], order[k:])
    return best


def partition(ids, weights, args):
    # 1) residues with no confident contacts are set aside (linkers/loops)
    degree = weights.sum(axis=1)
    core = np.nonzero(degree > 0)[0]
    loose = np.nonzero(degree <= 0)[0]

    # 2) disconnected regions are separate domains from the start
    clusters = components(weights, core)

    # 3) recursive spectral bisection, lowest conductance first
    while len([c for c in clusters if len(c) >= args.min_domain_size]) \
            < args.max_domains:
        best = None
        for idx, members in enumerate(clusters):
            result = candidate_split(weights[np.ix_(members, members)],
                                     args.min_domain_size)
            if result is None or result[0] > args.max_conductance:
                continue
            if best is None or result[0] < best[0]:
                best = (result[0], idx, members[result[1]],
                        members[result[2]])
        if best is None:
            break
        _, idx, left, right = best
        pieces = components(weights, left) + components(weights, right)
        clusters[idx:idx + 1] = pieces

    labels = np.full(len(ids), -1, dtype=int)
    for k, members in enumerate(clusters):
        labels[members] = k
    labels[loose] = -1
    return smooth(labels, ids, weights, args.min_segment)


def smooth(labels, ids, weights, min_segment):
    """Merge short sequence runs into the best neighbouring domain."""
    labels = labels.copy()
    for _ in range(20):
        changed = False
        runs, start = [], 0
        for i in range(1, len(ids) + 1):
            if (i == len(ids) or labels[i] != labels[start]
                    or ids[i] - ids[i - 1] > min_segment):
                runs.append((start, i))
                start = i
        for s, e in runs:
            lab = labels[s]
            if e - s >= min_segment and lab != -1:
                continue
            # contact-weighted vote, else nearest flanking label
            pull = weights[s:e].sum(axis=0, dtype=np.float64)
            pull[s:e] = 0
            voters = (labels != -1) & (pull > 0)
            if voters.any():
                new = int(np.argmax(np.bincount(labels[voters],
                                                weights=pull[voters])))
            else:
                flank = [labels[x] for x in (s - 1, e)
                         if 0 <= x < len(ids) and labels[x] != -1]
                new = flank[0] if flank else lab
            if new != lab:
                labels[s:e] = new
                changed = True
        if not changed:
            break

    groups = {}
    for i, lab in enumerate(labels):
        if lab != -1:
            groups.setdefault(lab, []).append(i)
    return sorted((np.array(g) for g in groups.values()),
                  key=lambda g: int(ids[g].min()))


# ------------------------------------------------------------------ output
def residue_ranges(values):
    values = sorted(set(map(int, values)))
    if not values:
        return ""
    out, start = [], values[0]
    end = start
    for r in values[1:]:
        if r == end + 1:
            end = r
            continue
        out.append(f"{start}-{end}" if start != end else str(start))
        start = end = r
    out.append(f"{start}-{end}" if start != end else str(start))
    return ";".join(out)


def process(uid, args, output):
    entry, pdb_raw, pae_raw = download(uid)
    coords, plddt, atoms = parse_pdb(pdb_raw)
    pae = parse_pae(pae_raw)
    ids, weights = build_graph(pae, coords, plddt, args)
    domains = partition(ids, weights, args)
    if not domains:
        raise ValueError(f"no residue pairs at or below -t {args.threshold} "
                         f"A; try a larger threshold")

    afdb = f"{entry.get('entryId', '')}_v{entry.get('latestVersion', '')}"
    kept, discarded, number = [], [], 0
    for members in domains:
        residues = sorted(map(int, ids[members]))
        ix = np.asarray(residues) - 1
        rec = {
            "uniprot_id": uid,
            "domain": "",
            "file": "",
            "residues": len(residues),
            "start": residues[0],
            "end": residues[-1],
            "residue_ranges": residue_ranges(residues),
            "mean_internal_pae": round(float(pae[np.ix_(ix, ix)].mean()), 2),
            "mean_plddt": round(float(np.mean([plddt[r] for r in residues])),
                                2),
            "afdb_model": afdb,
        }
        if not args.min_length <= len(residues) <= args.max_length:
            rec["kept"] = "no"
            discarded.append(rec)
            why = "short" if len(residues) < args.min_length else "long"
            print(f"  discarded ({why}): {len(residues)} residues "
                  f"({rec['start']}-{rec['end']})", flush=True)
            continue
        number += 1
        name = f"{uid}_D{number}.pdb"
        lines = [ln for r in residues for ln in atoms.get(r, [])]
        (output / name).write_text("\n".join(lines + ["TER", "END"]) + "\n")
        rec.update(domain=f"D{number}", file=name, kept="yes")
        kept.append(rec)
        print(f"  {name}: {len(residues)} residues ({rec['start']}-"
              f"{rec['end']})", flush=True)
    if not kept:
        print("  no domain within the length limits", flush=True)
    if args.plot:
        plot_pae(uid, pae, kept, output)
    return kept, discarded


def plot_pae(uid, pae, kept, output):
    """Save <uid>_PAE.png: the PAE matrix with each kept domain boxed in red."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
    except ImportError:
        print("  --plot needs matplotlib (pip install matplotlib)")
        return
    n = len(pae)
    fig, ax = plt.subplots(figsize=(6, 5.2))
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=30,
                   extent=(0.5, n + 0.5, n + 0.5, 0.5))
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04,
                 label="Expected position error (Å)")
    for rec in kept:
        for k, part in enumerate(rec["residue_ranges"].split(";")):
            a, _, b = part.partition("-")
            a, b = int(a), int(b or a)
            ax.add_patch(Rectangle((a - 0.5, a - 0.5), b - a + 1, b - a + 1,
                                   fill=False, edgecolor="#e34948", lw=1.6))
            if k == 0:
                ax.text(a + 2, a + 2, rec["domain"], color="#e34948",
                        fontsize=9, fontweight="bold", va="top")
    ax.set_xlabel("Scored residue")
    ax.set_ylabel("Aligned residue")
    ax.set_title(f"{uid}: {len(kept)} domain(s)", loc="left")
    fig.tight_layout()
    fig.savefig(output / f"{uid}_PAE.png", dpi=150)
    plt.close(fig)
    print(f"  saved {uid}_PAE.png", flush=True)


def histograms(records, output, min_size=0, max_size=10 ** 9, bin_width=20,
               fit_range=(40, 1000)):
    """Report (1) domains per protein and (2) residues per domain.

    Writes histogram_domain_number.csv / histogram_domain_size.csv and,
    if matplotlib is installed, domain_histograms.png.
    """
    # right panel: every domain found (kept and discarded);
    # left panel: kept domains per protein
    sizes = [int(r["residues"]) for r in records
             if min_size <= int(r["residues"]) <= max_size]
    per_protein = {}
    for r in records:
        if (r.get("kept", "yes") == "yes"
                and min_size <= int(r["residues"]) <= max_size):
            per_protein[r["uniprot_id"]] = per_protein.get(
                r["uniprot_id"], 0) + 1
    counts = list(per_protein.values()) or [0]
    if not sizes:
        print("No domains in the size range; no histogram written.")
        return

    # --- histogram tables -------------------------------------------------
    num_hist = {k: counts.count(k) for k in range(1, max(counts) + 1)}
    with (output / "histogram_domain_number.csv").open("w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["domains_per_protein", "number_of_proteins"])
        w.writerows(num_hist.items())

    edges = list(range((min(sizes) // bin_width) * bin_width,
                       max(sizes) + bin_width + 1, bin_width))
    size_hist = [(edges[i], edges[i + 1] - 1,
                  sum(edges[i] <= s < edges[i + 1] for s in sizes))
                 for i in range(len(edges) - 1)]
    with (output / "histogram_domain_size.csv").open("w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["residues_from", "residues_to", "number_of_domains"])
        w.writerows(size_hist)

    # --- terminal summary -------------------------------------------------
    label = ("" if (min_size, max_size) == (0, 10 ** 9)
             else f" (domains of {min_size}-{max_size} residues)")
    print(f"\nHistogram report{label}")
    print(f"  Proteins: {len(counts)}   Domains: {len(sizes)}")
    print(f"  Domains per protein: mean {np.mean(counts):.1f}, "
          f"median {np.median(counts):.0f}, max {max(counts)}")
    print(f"  Residues per domain: mean {np.mean(sizes):.0f}, "
          f"median {np.median(sizes):.0f}, range {min(sizes)}-{max(sizes)}")
    print("  Domains/protein : proteins")
    for k, v in num_hist.items():
        print(f"    {k:>3} : {v:>4} {'#' * v}")

    # --- figure -----------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not installed: wrote CSV tables only "
              "(pip install matplotlib for the figure).")
        return

    blue, aqua, orange, gray = "#2a78d6", "#1baf7a", "#eb6834", "#b4b2aa"
    ink, muted, grid = "#0b0b0b", "#52514e", "#e4e3df"
    from matplotlib.patches import Patch
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8))

    # Panel 1: single-domain proteins (aqua) vs multi-domain (blue)
    ks = list(num_hist.keys())
    a1.bar(ks, list(num_hist.values()), width=0.8,
           color=[aqua if k == 1 else blue for k in ks])
    for k, v in num_hist.items():
        if v:
            a1.text(k, v, str(v), ha="center", va="bottom", fontsize=8,
                    color=muted)
    a1.set_xticks(ks)
    a1.set_xlabel("Domains kept per protein")
    a1.set_ylabel("Number of proteins")
    a1.set_title(f"Domain number ({len(counts)} proteins)", loc="left")
    single = num_hist.get(1, 0)
    a1.legend(handles=[
        Patch(color=aqua, label=f"Single-domain ({single})"),
        Patch(color=blue, label=f"Multi-domain ({len(counts) - single})")],
        frameon=False, loc="upper right")

    # Panel 2: colour by whether the domain goes on to fitting
    lo, hi = fit_range
    n_small = sum(s < lo for s in sizes)
    n_big = sum(s > hi for s in sizes)
    for i in range(len(edges) - 1):
        start, stop = edges[i], edges[i + 1]
        n = sum(start <= s < stop for s in sizes)
        if not n:
            continue
        colour = gray if stop <= lo else orange if start > hi else blue
        a2.bar(start, n, width=bin_width * 0.85, align="edge", color=colour)
    a2.axvline(lo, color=muted, lw=1, ls=":")
    a2.legend(handles=[
        Patch(color=gray, label=f"< {lo} aa, discarded ({n_small})"),
        Patch(color=blue, label=f"{lo}-{hi} aa, kept "
                                f"({len(sizes) - n_small - n_big})"),
        Patch(color=orange, label=f"> {hi} aa, discarded ({n_big})")],
        frameon=False, loc="upper right")
    a2.axvline(np.median(sizes), color=muted, lw=1.5, ls="--")
    a2.text(np.median(sizes), a2.get_ylim()[1] * 0.95,
            f" median {np.median(sizes):.0f} ", color=muted, va="top",
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
    a2.set_xlabel(f"Residues per domain (bins of {bin_width})")
    a2.set_ylabel("Number of domains")
    a2.set_title(f"Domain size (all {len(sizes)} domains found)", loc="left")

    for ax in (a1, a2):
        ax.grid(axis="y", color=grid, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(muted)
        ax.tick_params(colors=muted)
        ax.title.set_color(ink)
    fig.tight_layout()
    fig.savefig(output / "domain_histograms.png", dpi=200)
    plt.close(fig)
    print(f"  Figure: {output}/domain_histograms.png")


def ask_for_ids(again=False):
    """No file and no -u: guide the user through typing IDs."""
    import sys
    if not sys.stdin.isatty():
        return []
    line = "=" * 64
    if again:
        print("\nRe-enter ALL proteins (the old list is replaced). "
              "Press Enter on an empty line when done.")
    else:
        print(f"""{line}
 DomainFit domain parser - guided mode
{line}
 This program downloads AlphaFold models, splits each protein into
 domains using the PAE plot, and saves one PDB file per domain.

 Step 1 of 2: enter your proteins
   - Use UniProt accession IDs, e.g. P69905 (hemoglobin alpha)
     or P04637 (p53). Find them at https://www.uniprot.org
   - Type several on one line, separated by spaces or commas,
     or one per line.
   - When you are done, press Enter on an EMPTY line to continue.
   (Have a list in a file? Quit with Ctrl+C and run:
      python3 get_domains_using_pae.py -i yourfile.csv --ask)
{line}""")
    ids = []
    while True:
        try:
            prompt = ("UniProt ID(s): " if not ids else
                      f"  {len(ids)} ID(s) so far. Add more, or press "
                      f"Enter to continue: ")
            text = input(prompt)
        except EOFError:
            break
        if not text.strip():
            if ids:
                break
            print("  Please type at least one UniProt ID (e.g. P69905).")
            continue
        new = [x for x in re.split(r"[\s,;]+", text) if x]
        bad = [x for x in new if not re.fullmatch(r"[A-Za-z0-9]{6,10}", x)]
        if bad:
            print(f"  Not a UniProt ID, ignored: {' '.join(bad)} "
                  f"(IDs are 6-10 letters/digits, e.g. P69905)")
        ids += [x for x in new if x not in bad]
    print(f"  Proteins to process: {' '.join(x.upper() for x in ids)}")
    return ids


def ask(prompt, default, cast=str):
    """Ask one setting; Enter keeps the default."""
    while True:
        try:
            raw = input(f"  {prompt} [{default}]: ").strip()
        except EOFError:
            return default
        if not raw:
            return default
        try:
            return cast(raw)
        except ValueError:
            print("    please enter a valid value")


# Lab default settings: (attribute, prompt, type, explanation)
BASIC = [
    ("threshold", "PAE threshold (A)", float,
     "pairs at or below this PAE are linked; smaller = stricter, "
     "more and smaller domains"),
    ("min_length", "Minimum domain length (residues)", int,
     "shorter domains are discarded"),
    ("max_length", "Maximum domain length (residues)", int,
     "longer domains are discarded"),
]
ADVANCED = [
    ("min_plddt", "Minimum pLDDT", float,
     "residues below this AlphaFold confidence are removed first; "
     "lower it to keep more loops"),
    ("max_conductance", "Split strictness (max conductance)", float,
     "a cut is made only below this; larger = more splits"),
    ("max_domains", "Maximum domains per protein", int,
     "stops splitting after this many domains"),
    ("min_segment", "Minimum fragment length (residues)", int,
     "shorter stretches are merged into a neighbouring domain"),
    ("contact_cutoff", "3D contact distance (A)", float,
     "C-alpha atoms closer than this count as in contact"),
    ("contact_weight", "3D contact weight", float,
     "extra weight for pairs in contact; 0 = use PAE only"),
    ("max_residues", "Maximum protein size (residues)", int,
     "larger proteins are skipped (memory limit)"),
]


def show_settings(args, rows, title):
    print(title)
    for attr, prompt, _, _ in rows:
        print(f"  {prompt:<38} {getattr(args, attr)}")


def ask_settings(args, lab):
    """Choose the lab defaults or set every option yourself."""
    print("\n" + "=" * 64)
    print(" Step 2 of 2: choose the settings")
    print("=" * 64)
    print("Lab default settings:")
    for attr, prompt, _, _ in BASIC:
        print(f"  {prompt:<38} {lab[attr]}")
    print("  (advanced settings also at lab defaults)")
    print("\n  1. Use the lab default settings (recommended if unsure)")
    print("  2. Choose my own settings (if you know your proteins, e.g.")
    print("     expected domain sizes)")
    choice = ask("Choose 1 or 2", "1")
    if choice.strip() == "2":
        print("\nPress Enter to keep the value in brackets.")
        for attr, prompt, cast, why in BASIC:
            print(f"  - {why}")
            setattr(args, attr, ask(prompt, getattr(args, attr), cast))
        if ask("Change advanced settings too? (y/n)", "n").lower() \
                .startswith("y"):
            for attr, prompt, cast, why in ADVANCED:
                print(f"  - {why}")
                setattr(args, attr, ask(prompt, getattr(args, attr), cast))
    else:
        for attr, _, _, _ in BASIC + ADVANCED:
            setattr(args, attr, lab[attr])
    args.output = ask("Output folder", args.output)
    yes = ask("Save a PAE plot with domains boxed in red? (y/n)",
              "y" if args.plot else "n")
    args.plot = yes.lower().startswith("y")


ID_HEADERS = {"uniprot", "uniprotid", "uniprot_id", "uniprot id",
              "uniprot_ac", "uniprot accession", "uniprotkb", "accession",
              "id", "protein", "entry"}
ID_PATTERN = re.compile(r"[A-Za-z0-9]{6,10}")
UNIPROT = re.compile(r"[OPQ][0-9][A-Z0-9]{3}[0-9]"        # UniProt's own
                     r"|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}")


def read_ids_file(path, column=None):
    """UniProt IDs from a CSV/TSV (header optional) or a plain list.

    column: header name or 1-based number; default = a column whose header
    looks like a UniProt column, else the first column. A first row that
    does not look like an ID is treated as a header and skipped."""
    text = Path(path).read_text(encoding="utf-8-sig")
    lines = [ln for ln in text.splitlines()
             if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return []
    if any("\t" in ln for ln in lines):
        rows = list(csv.reader(lines, delimiter="\t"))
    elif any("," in ln for ln in lines):
        rows = list(csv.reader(lines))
    else:
        rows = [ln.split() for ln in lines]
    rows = [[c.strip() for c in r] for r in rows if any(c.strip() for c in r)]
    header = [c.lower() for c in rows[0]]

    col, has_header = 0, False
    if column is not None:
        column = str(column).strip()
        if column.isdigit():
            col = int(column) - 1
            if col < 0 or col >= len(header):
                raise SystemExit(f"column {column} does not exist; the "
                                 f"first row has {len(header)} column(s)")
        elif column.lower() in header:
            col, has_header = header.index(column.lower()), True
        else:
            raise SystemExit(f"column '{column}' not found in the header: "
                             f"{rows[0]}")
    else:
        for i, h in enumerate(header):
            if h in ID_HEADERS:
                col, has_header = i, True
                break
        else:   # no known header: the column with the most UniProt-like IDs
            width = max(len(r) for r in rows)
            hits = [sum(i < len(r) and bool(UNIPROT.fullmatch(r[i].upper()))
                        for r in rows) for i in range(width)]
            if max(hits) > 0:
                col = hits.index(max(hits))
    if not has_header and col < len(header) \
            and not ID_PATTERN.fullmatch(rows[0][col]):
        has_header = True                    # e.g. "Gene,Protein ID"
    if has_header:
        print(f"Reading IDs from column {col + 1} ('{rows[0][col]}') "
              f"of {path}")
    return [r[col] for r in (rows[1:] if has_header else rows)
            if col < len(r) and r[col]]


def collect_ids(args):
    """IDs from the file (-i) and/or typed IDs, upper-cased, no repeats."""
    ids = []
    if args.input:
        ids += [x.upper() for x in read_ids_file(args.input, args.column)]
    if args.uniprot:
        ids += [x.strip().upper() for arg in args.uniprot
                for x in re.split(r"[\s,;]+", arg) if x.strip()]
    return list(dict.fromkeys(ids))


def settings_problem(args):
    """Return a message if a setting is impossible, else None."""
    if args.threshold <= 0:
        return "PAE threshold must be above 0"
    if args.min_length < 2:
        return "minimum domain length must be at least 2"
    if args.max_length < args.min_length:
        return "maximum domain length is smaller than the minimum"
    if args.max_domains < 1 or args.min_segment < 1 \
            or args.contact_cutoff <= 0:
        return "an advanced setting is out of range"
    return None


def confirm(args, lab, guided):
    """Repeat everything back and ask the user to confirm."""
    while True:
        ids = collect_ids(args)
        line = "=" * 64
        print(f"\n{line}\n Please check your entries\n{line}")
        source = (f"from file {args.input}" if args.input else "typed in")
        print(f"Proteins ({len(ids)}, {source}):")
        for i in range(0, len(ids), 8):
            print("  " + "  ".join(ids[i:i + 8]))
        changed = [a for a, *_ in BASIC + ADVANCED
                   if getattr(args, a) != lab[a]]
        print("\nSettings" + (" (lab defaults):" if not changed
                              else " (* = changed from lab default):"))
        for attr, prompt, _, _ in BASIC + ADVANCED:
            mark = "*" if attr in changed else " "
            print(f" {mark}{prompt:<38} {getattr(args, attr)}")
        print(f"  {'Output folder':<38} {args.output}/")
        print(f"  {'PAE plot':<38} {'yes' if args.plot else 'no'}")
        problem = settings_problem(args)
        if problem:
            print(f"\n  Problem: {problem}. Please change the settings.")
        print(line)
        print("  y = yes, start    p = change proteins    "
              "s = change settings    q = quit")
        answer = ask("Is everything correct?",
                     "s" if problem else "y").lower()
        if answer.startswith("y") and not problem:
            if not ids:
                print("  No proteins entered yet.")
                continue
            return
        if answer.startswith("q"):
            raise SystemExit("Stopped. Nothing was run.")
        if answer.startswith("p"):
            if guided or not args.input:
                args.uniprot = ask_for_ids(again=True)
            else:
                new = ask("New ID file (Enter to keep)", args.input)
                if Path(new).exists():
                    args.input = new
                else:
                    print(f"  File not found: {new}")
        elif answer.startswith("s") or problem:
            ask_settings(args, lab)


def main():
    p = argparse.ArgumentParser(
        description="Split AlphaFold models into domains using PAE "
                    "(no Phenix).",
        epilog="examples:\n"
               "  python3 get_domains_using_pae.py -i candidates.csv -t 5\n"
               "  python3 get_domains_using_pae.py -u P69905 P04637 --plot\n"
               "  python3 get_domains_using_pae.py -i ids.txt --ask   "
               "(menu: lab defaults or your own)\n"
               "  python3 get_domains_using_pae.py      (asks for IDs and "
               "settings)",
        formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("ids_file", nargs="?", help=argparse.SUPPRESS)
    p.add_argument("-i", "--input", metavar="FILE",
                   help="CSV/TSV or text file with UniProt IDs")
    p.add_argument("-c", "--column", metavar="COL",
                   help="column of -i holding the IDs: header name or "
                        "1-based number.\ndefault: a header such as "
                        "'uniprot', 'uniprot_id', 'accession' or 'id',\n"
                        "otherwise the first column")
    p.add_argument("-u", "--uniprot", nargs="+", metavar="ID",
                   help="UniProt IDs typed directly instead of -i, "
                        "e.g. -u P69905 P04637")
    p.add_argument("-t", "--threshold", "--pae-cutoff", dest="threshold",
                   type=float, default=5.0,
                   help="PAE threshold in A (default 5); residue pairs at or "
                        "below it are linked.\nsmaller = more strict (more "
                        "splitting), larger = less strict")
    p.add_argument("-o", "--output", default="single_domains",
                   help="output folder (default single_domains)")
    p.add_argument("--min-length", "--min-domain-size", dest="min_length",
                   type=int, default=40,
                   help="minimum domain length in residues (default 40); "
                        "shorter domains are discarded")
    p.add_argument("--max-length", type=int, default=1000,
                   help="maximum domain length in residues (default 1000); "
                        "longer domains are discarded")
    p.add_argument("--plot", action="store_true",
                   help="save <ID>_PAE.png with each domain boxed in red")
    p.add_argument("--ask", action="store_true",
                   help="show the settings menu (lab defaults or your own) "
                        "even when IDs come from -i or -u")
    net = p.add_argument_group("downloads")
    net.add_argument("--delay", type=float, default=0.5,
                     help="minimum seconds between requests to AlphaFold "
                          "DB (default 0.5);\nraise it (e.g. 2) if you get "
                          "'too many requests' errors")
    net.add_argument("--retries", type=int, default=6,
                     help="retries per download after 429/5xx/network "
                          "errors (default 6)")
    net.add_argument("--cache-dir", metavar="DIR",
                     help="download cache (default <output>/alphafold_cache)"
                          "; share one\nfolder between runs to avoid "
                          "downloading again")
    net.add_argument("--no-cache", action="store_true",
                     help="do not reuse or save downloads")
    adv = p.add_argument_group("advanced")
    adv.add_argument("--max-conductance", type=float, default=0.20,
                     help="split only if the halves are linked less than "
                          "this (default 0.20)")
    adv.add_argument("--max-domains", type=int, default=12)
    adv.add_argument("--min-plddt", type=float, default=50.0)
    adv.add_argument("--min-segment", type=int, default=10,
                     help="sequence runs shorter than this are merged")
    adv.add_argument("--contact-cutoff", type=float, default=8.0)
    adv.add_argument("--contact-weight", type=float, default=1.0)
    adv.add_argument("--pae-power", type=float, default=1.0)
    adv.add_argument("--min-sequence-separation", type=int, default=3)
    adv.add_argument("--max-residues", type=int, default=2500)
    adv.add_argument("--hist-only", action="store_true",
                     help="remake the histograms from an existing output "
                          "folder (no download)")
    adv.add_argument("--hist-bin", type=int, default=20)
    args = p.parse_args()
    args.input = args.input or args.ids_file

    if args.hist_only:
        output = Path(args.output)
        records = []
        for name in ("domains.csv", "discarded_domains.csv"):
            if (output / name).exists():
                with (output / name).open() as h:
                    records += list(csv.DictReader(h))
        histograms(records, output, 0, 10 ** 9, args.hist_bin,
                   (args.min_length, args.max_length))
        return

    lab = {a: p.get_default(a) for a, *_ in BASIC + ADVANCED}
    if not args.input and not args.uniprot:
        args.uniprot = ask_for_ids()
        if not args.uniprot:
            p.error("no UniProt IDs given (use -i FILE or -u ID ...)")
        ask_settings(args, lab)
        confirm(args, lab, guided=True)
    elif args.ask:
        ask_settings(args, lab)
        confirm(args, lab, guided=False)

    problem = settings_problem(args)
    if problem:
        p.error(f"invalid settings: {problem}")
    args.pae_cutoff = args.threshold          # used by build_graph
    args.min_domain_size = args.min_length    # smallest piece a split makes

    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    log = (output / "domainfit.log").open("w")
    sys.stdout = Tee(sys.stdout, log)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  Command: "
          f"{' '.join(sys.argv)}")

    _net["delay"] = max(0.0, args.delay)
    _net["retries"] = max(0, args.retries)
    if not args.no_cache:
        _net["cache"] = Path(args.cache_dir or output / "alphafold_cache")
        _net["cache"].mkdir(parents=True, exist_ok=True)

    ids = collect_ids(args)
    if not ids:
        p.error("no UniProt IDs found in the input")

    print(f"Settings: threshold {args.threshold} A, length "
          f"{args.min_length}-{args.max_length}, plot "
          f"{'on' if args.plot else 'off'}, output {output}/, cache "
          f"{_net['cache'] or 'off'}")
    print(f"{len(ids)} unique ID(s)")

    kept, discarded, errors = [], [], []
    started = time.time()
    for n, uid in enumerate(ids, 1):
        if not re.fullmatch(r"[A-Z0-9]{6,10}", uid):
            errors.append((uid, "Invalid ID format"))
            print(f"Skipping {uid}: invalid ID format", flush=True)
            continue
        print(f"[{n}/{len(ids)}] Processing {uid}...", flush=True)
        try:
            k, d = process(uid, args, output)
            kept += k
            discarded += d
        except KeyboardInterrupt:
            errors += [(x, "not run (stopped with Ctrl+C)")
                       for x in ids[n - 1:]]
            print("\nStopped with Ctrl+C: saving the results so far. "
                  "Run the same command again to continue (downloads "
                  "are cached).", flush=True)
            break
        except Exception as error:
            errors.append((uid, str(error)))
            print(f"  ERROR: {error}", flush=True)
    print(f"Time: {time.time() - started:.0f} s")

    fields = ["uniprot_id", "domain", "file", "residues", "start", "end",
              "residue_ranges", "mean_internal_pae", "mean_plddt",
              "afdb_model", "kept"]
    for name, rows in (("domains.csv", kept),
                       ("discarded_domains.csv", discarded)):
        with (output / name).open("w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
    with (output / "errors.csv").open("w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["uniprot_id", "error"])
        w.writerows(errors)

    print(f"\nDone: {len(kept)} domain files saved, {len(discarded)} "
          f"domains discarded (outside {args.min_length}-{args.max_length} "
          f"residues), {len(errors)} failed IDs. Output: {output}/")
    histograms(kept + discarded, output, 0, 10 ** 9, args.hist_bin,
               (args.min_length, args.max_length))


if __name__ == "__main__":
    main()
