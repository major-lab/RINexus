import multiprocessing as mp
mp.set_start_method("fork", force=True)
import subprocess
import sys
from multiprocessing import Pool, cpu_count
from itertools import islice, combinations, product
import uuid
import re
import math
import scipy.stats as stats
from pathlib import Path
import os
import importlib
import numpy as np
import matplotlib.pyplot as plt
from cache_db import get, set_value
import hashlib

#################
### VARIABLES ###
#################
wt, va = '', ''
rna, rbp = '', ''
mut_start, mut_end = 0, -1 # Python indices, inclusive
init_seqs_wt = []
init_sites_wt = [] #0-indexed inclusive
motif_list_wt = []
init_seqs_va = []
init_sites_va = [] #0-indexed inclusive
motif_list_va = []

#################
### CONSTANTS ###
#################
EMFOLD_DIR = Path(__file__).resolve().parent
MCFF_LOCAL = False
INFINITY = 10.0
REPORT = 8.0
colors = ['blue', 'cyan', 'green', 'olive', 'purple', 'pink', 'black', 'gray']
IGNORE_NON_CANONICAL = True
SYMBOL_NB = 3
encoding = {'.': 0, '(': 1, ')': 2}
MAX_MOTIF_LENGTH = 30
POWERS = [SYMBOL_NB ** i for i in range(MAX_MOTIF_LENGTH)]
PROCESSES = cpu_count()
CHUNCKSIZE = 1

#################
### Functions ###
#################
def get_rbp_list():
    return ['SFPQ', 'SRSF3', 'KHSRP', 'HUR', 'DGCR8', 'HNRNPL', 'MBNL', 'DAZAP1', 'DROSHA']

def find_RBP_motifs(seq, rbp):
    instances = []
    n = len(seq)
    if rbp == 'SRSF3': # CNC, CNNC, CNNNC
        for i in range(n):
            if seq[i] == 'C':
                for k in [2, 3, 4]:
                    if i+k >= n: continue
                    if seq[i+k] == 'C':
                        instances.append((i, i+k))
    elif rbp == 'KHSRP': #'G{2,}'
        i = 0
        while i < n - 1:
            if seq[i:i+2] == 'GG':
                k = 2
                while i + k < n and seq[i + k] == 'G': k += 1
                instances.append((i, i+k-1))
                i += k
            else:
                i += 1
    elif rbp in ['HUR', 'TIAL1']: #'U{3,}'
        i = 0
        while i < n - 2:
            if seq[i:i+3] == 'UUU':
                k = 3
                while i + k < n and seq[i + k] == 'U': k += 1
                instances.append((i, i+k-1))
                i += k
            else:
                i += 1
    elif rbp == 'SFPQ': #'[AU]{6,}'
        i = 0
        while i < n - 5:
            if set(seq[i:i+6]).issubset({'A', 'U'}):
                k = 6
                while i + k < n and seq[i + k] == 'U': k += 1
                instances.append((i, i+k-1))
                i += k
            else:
                i += 1
        for i in range(n-3):
            if seq[i:i+4] in ['UGUA', 'UGUG', 'AGUA', 'AGUG']:
                instances.append((i, i+3))
    elif rbp == 'DGCR8':
        for i in range(n-2):
            if seq[i:i+3] == 'UGU':
                instances.append((i, i+2))
    elif rbp == 'MBNL':
        for i in range(n-3):
            if seq[i:i+4] in ['CGCC', 'CGCU', 'UGCC', 'UGCU']:
                instances.append((i, i+3))
    elif rbp == 'HNRNPL': #CACA, CACACA, CACACACA, ...
        i = 0
        while i < n - 3:
            if seq[i:i+4] == 'CACA':
                k = 4
                while i+k+1 < n and seq[i+k:i+k+2] == 'CA': k += 2
                instances.append((i, i+k-1))
                i += k
            else:
                i += 1
    elif rbp == 'DAZAP1': # At least 4 purines.
        i = 0
        while i < n - 3:
            if set(seq[i:i+4]).issubset({'A', 'G'}):
                k = 4
                while i + k < n and seq[i + k] in {'A', 'G'}: k += 1
                instances.append((i, i+k-1))
                i += k
            else:
                i += 1
    elif rbp == 'hnRNP A1':
        for i in range(n-1):
            if seq[i:i+2] == 'AG':
                instances.append((i, i+1))
    elif rbp == 'DROSHA':
        for i in range(n-2):
            if seq[i:i+3] in ['GAG', 'GCG', 'GUG']:
                instances.append((i, i+2))
    return sorted(set(instances))

def analyze_gain(data, make_plots=False, name='', verbose=False):
    data = np.asarray(data, dtype=float)
    data = data[~np.isnan(data)]
    if len(data) < 2: raise ValueError("At least two observations are necessary.")
    n = len(data)
    mean = np.mean(data)
    median = np.median(data)
    sd = np.std(data, ddof=1)
    sem = stats.sem(data)
    ci_low, ci_high = stats.t.interval(
        confidence=0.95,
        df=n - 1,
        loc=mean,
        scale=sem
    )
    t_stat, p_two = stats.ttest_1samp(data, popmean=0)
    p_greater = p_two / 2 if t_stat > 0 else 1 - p_two / 2
    p_less = p_two / 2 if t_stat < 0 else 1 - p_two / 2
    try:
        w_greater = stats.wilcoxon(data, alternative="greater")
        w_less = stats.wilcoxon(data, alternative="less")
        w_two = stats.wilcoxon(data, alternative="two-sided")
    except ValueError:
        w_greater = w_less = w_two = None
    cohen_d = mean / sd if sd > 0 else np.nan
    results = {
        "n": n,
        "mean": mean,
        "median": median,
        "std": sd,
        "sem": sem,
        "ci95_low": ci_low,
        "ci95_high": ci_high,
        "cohen_d": cohen_d,
        "t_statistic": t_stat,
        "p_t_greater": p_greater,
        "p_t_less": p_less,
        "p_t_two_sided": p_two,
        "wilcoxon_statistic_greater": np.nan if w_greater is None else w_greater.statistic,
        "wilcoxon_p_greater": np.nan if w_greater is None else w_greater.pvalue,
        "wilcoxon_statistic_less": np.nan if w_less is None else w_less.statistic,
        "wilcoxon_p_less": np.nan if w_less is None else w_less.pvalue,
        "wilcoxon_statistic_two_sided": np.nan if w_two is None else w_two.statistic,
        "wilcoxon_p_two_sided": np.nan if w_two is None else w_two.pvalue,
    }
    if verbose:
        print("\n===== DESCRIPTIF =====")
        print(f"n={n}")
        print(f"mean={mean:.6f}")
        print(f"median={median:.6f}")
        print(f"sd={sd:.6f}")
        print(f"sem={sem:.6f}")
        print("\n===== IC95% =====")
        print(f"[{ci_low:.6f}, {ci_high:.6f}]")
        print("\n===== COHEN'S d =====")
        print(f"{cohen_d:.6f}")
        print("\n===== TEST t =====")
        print(f"t = {t_stat:.6f}")
        print(f"p(mean > 0)  = {p_greater:.6e}")
        print(f"p(mean < 0)  = {p_less:.6e}")
        print(f"p(mean != 0) = {p_two:.6e}")
        print("\n===== WILCOXON =====")
        print(f"p(median > 0)  = {results['wilcoxon_p_greater']:.6e}")
        print(f"p(median < 0)  = {results['wilcoxon_p_less']:.6e}")
        print(f"p(median != 0) = {results['wilcoxon_p_two_sided']:.6e}")
    if make_plots:
        fig, axes = plt.subplots(1, 3, figsize=(15, 4))
        axes[0].hist(data, bins="auto")
        axes[0].axvline(mean, linestyle="--", label=f"mean={mean:.3f}")
        axes[0].axvline(0, linestyle=":")
        axes[0].set_title("Histogram")
        axes[0].legend()
        axes[1].boxplot(data)
        axes[1].axhline(0, linestyle=":")
        axes[1].set_title("Boxplot")
        stats.probplot(data, dist="norm", plot=axes[2])
        axes[2].set_title("QQ-plot")
        plt.tight_layout()
        plt.savefig(f'figures/statistics-{name}.png', dpi=512)
        plt.clf()
    return results

def encode_motif(motif):
    return sum(encoding[symbol] * POWERS[i] for (i, symbol) in enumerate(motif[::-1]))

def compute_k_free_motifs(k, n):
    motifs = set()
    for m in range(k, n+1):
        for dot_indices in combinations(range(n), m):
            dot_motif = [''] * n
            for dot_index in dot_indices: dot_motif[dot_index] = '.'
            remaining_indices = [i for i in range(n) if i not in dot_indices]
            for parentheses in product('()', repeat=len(remaining_indices)):
                motif = dot_motif.copy()
                for idx, symbol in zip(remaining_indices, parentheses):
                    motif[idx] = symbol
                motifs.add(''.join(motif))
    return motifs

def compute_k_consecutive_free_motifs(k, n):
    motifs = set()
    for motif in product('.()', repeat=n):
        motif = ''.join(motif)
        if '.' * k in motif: motifs.add(motif)
    return motifs

def fold(sequence, complete_seq, mask=None, shift=0, t=None):
    N = len(sequence)
    if mask is None: mask = 'x' * N
    assert complete_seq[shift:shift+N] == sequence
    if t is None:
        if N <= 100: t = 3.0
        elif N <= 300: t = 2.0
        else: t = 1.0
    command = './' * MCFF_LOCAL + f'mcff -s {sequence} -m \'{mask}\' -t {t}' + ' -alt' * IGNORE_NON_CANONICAL + ' -ns'
    key = hashlib.sha256(command.encode("utf-8")).hexdigest()
    dotbs = get(key)
    if dotbs is not None: return dotbs
    print(f'Folding a {N}-nt sequence with -t {t}', flush=True)
    str_output = str(subprocess.check_output(command, shell=True, cwd=EMFOLD_DIR))
    if IGNORE_NON_CANONICAL: str_output = str_output.replace('<', '.').replace('>', '.')
    dotbs = str_output[2:-1].split('\\n')[:-1]
    print(f'updating dotbDB...')
    set_value(key, dotbs)
    return dotbs

def compute_motif_occurrences(complete_seq, encoded_motifs, M, dotbs, site_nb, shift=0):
    """
    Input:
        complete_seq: (str) Complete RNA sequence (wt or va)
        encoded_motifs: (set of ints) Set of encoded motifs to which a specific RBP can bind
        M: (int) Length of motifs
        dotbs: (list of str) mcff output
        site_nb: (int) Site number for which we compute motif occurences
        shift: (int) Index where sequence starts within complete_seq (0-indexed)
    Output:
        occurrences: (float) Fraction of dotb for which some motif in motifs is present in rbp_binding_site number site_nb
    """
    if complete_seq == wt: site = init_sites_wt[site_nb]
    else: site = init_sites_va[site_nb]
    a = site[0] - shift # 0-indexed, inclusive
    biggest_power = POWERS[M-1]
    occurrences = 0
    for dotb in dotbs:
        subseq = dotb[a:a+M]
        encoded_subseq = encode_motif(subseq)
        if encoded_subseq in encoded_motifs: occurrences += 1
    return occurrences / len(dotbs)

def compute_occurrence_changes(site_nb, context_left, context_right, t=None):
    # Get site_nb info
    wt_motifs = motif_list_wt[site_nb]
    wt_M = len(next(iter(wt_motifs)))
    encoded_wt_motifs = set(encode_motif(wt_motif) for wt_motif in wt_motifs)
    va_motifs = motif_list_va[site_nb]
    va_M = len(next(iter(va_motifs)))
    encoded_va_motifs = set(encode_motif(va_motif) for va_motif in va_motifs)
    init_seq_wt, init_site_wt = init_seqs_wt[site_nb], init_sites_wt[site_nb]
    init_seq_va, init_site_va = init_seqs_va[site_nb], init_sites_va[site_nb]
    a_wt = max(0, min(init_site_wt[0], mut_start) - context_left)
    b_wt = min(len(wt) - 1, max(init_site_wt[1], len(wt) + mut_end) + context_right)
    shift_wt = a_wt
    sequence_wt = wt[a_wt: b_wt+1]
    a_va = max(0, min(init_site_va[0], mut_start) - context_left)
    b_va = min(len(va) - 1, max(init_site_va[1], len(va) + mut_end) + context_right)
    shift_va = a_va
    sequence_va = va[a_va: b_va+1]
    # Compute wt and va accessibilities
    wt_dotbs = fold(sequence_wt, wt, shift=shift_wt, t=t)
    wt_xs = compute_motif_occurrences(wt, encoded_wt_motifs, wt_M, wt_dotbs, site_nb, shift=shift_wt)
    va_dotbs = fold(sequence_va, va, shift=shift_va, t=t)
    va_xs = compute_motif_occurrences(va, encoded_va_motifs, va_M, va_dotbs, site_nb, shift=shift_va)
    return wt_xs, va_xs

def _compute_results_motif_worker(args):
    sample_iter, site_nb, context_left, context_right, t = args
    wt_xs, va_xs = compute_occurrence_changes(site_nb, context_left, context_right, t)
    diff = va_xs - wt_xs
    if wt_xs == 0.0:
        if va_xs == 0.0: ratio = 0.0
        else: ratio = INFINITY
    else:
        if va_xs == 0.0: ratio = -INFINITY
        else: ratio = math.log2(va_xs / wt_xs)
    return (sample_iter, context_left, context_right, t, wt_xs, va_xs, diff, ratio)

def compute_results_motif(site_nb, context_grid, t_grid, processes=None, variant_site_nb=-1):
    if variant_site_nb == -1: variant_site_nb = site_nb
    sample_nb = len(context_grid) * len(t_grid)
    wt_xss = [0.0] * sample_nb
    va_xss = [0.0] * sample_nb
    diffs = [0.0] * sample_nb
    ratios = [0.0] * sample_nb
    tasks = [(sample_iter, site_nb, context_left, context_right, t) for sample_iter, (t, (context_left, context_right)) in enumerate(product(t_grid, context_grid))]
    with Pool(processes=processes or PROCESSES) as pool:
        for result in pool.imap_unordered(_compute_results_motif_worker, tasks, chunksize=CHUNCKSIZE):
            (sample_iter, context_left, context_right, t, wt_xs, va_xs, diff, ratio) = result
            if abs(ratio) >= REPORT:
                print(f'context = {(context_left, context_right)}, '
                    f't = {t}: log ratio = {ratio}')
            wt_xss[sample_iter] = wt_xs
            va_xss[sample_iter] = va_xs
            diffs[sample_iter] = diff
            ratios[sample_iter] = ratio
    to_write = ''
    to_write += f'wt_xss = {wt_xss}\n'
    to_write += f'va_xss = {va_xss}\n'
    to_write += f'diffs = {diffs}\n'
    to_write += f'ratios = {ratios}\n'
    with open(f'results/site{variant_site_nb+1}.py', 'w') as file: file.write(to_write)

def print_histograms_motif(site_nb, variant_site_nb=-1):
    if variant_site_nb == -1: variant_site_nb = site_nb
    module_name = f'results.site{variant_site_nb+1}'
    results = importlib.import_module(module_name)
    globals().update({k: np.array(v) for k, v in vars(results).items() if not k.startswith("__")})
    labels = [f'wildType site{site_nb+1}', f'variant site{site_nb+1}', f'wt -> variant (diff)', f'wt -> variant (log ratio)']
    data = np.array([wt_xss, va_xss, diffs, ratios])
    means = data.mean(axis=1)
    print(f'Means for wt_xss, va_xss, diffs, ratios:')
    print(means)
    wt_stats = analyze_gain(wt_xss, make_plots=False, name=f'site{site_nb + 1}', verbose=False)
    va_stats = analyze_gain(va_xss, make_plots=False, name=f'site{site_nb + 1}', verbose=False)
    wt_lb, wt_ub = wt_stats["ci95_low"], wt_stats["ci95_high"]
    va_lb, va_ub = va_stats["ci95_low"], va_stats["ci95_high"]
    print(wt_lb, wt_ub, va_lb, va_ub)
    stds = data.std(axis=1)
    x = np.arange(len(means))
    plt.bar(x, means, yerr=stds, capsize=5, alpha=0.7, color=colors[:4])
    plt.axhline(y=0.0, linestyle='--', color='black')
    plt.axhline(y=means[3], linestyle='--', color=colors[3])
    for i in range(len(data)):
        y = data[i]
        jitter = np.random.normal(0, 0.05, size=len(y))
        plt.scatter(np.full(len(y), x[i]) + jitter, y, alpha=0.6, color='black')
    plt.xticks(x, labels, rotation=30, ha='right')
    plt.ylabel("Accessibility fraction/change")
    plt.title(f"Accessibility changes for {rbp} over {rna} variants")
    plt.tight_layout()
    plt.savefig(f'figures/snpStats-site{site_nb+1}.png', dpi=512)
    plt.clf()
    return diffs
