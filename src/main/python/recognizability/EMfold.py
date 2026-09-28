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
transcript, transcript_seq = '', ''
mir, rbp = '', ''
mir_seqs, rbp_seqs = [], []
mir_init_seqs, rbp_init_seqs = [], []
mir_sites, rbp_sites = [], [] #0-indexed inclusive
mir_init_sites, rbp_init_sites = [], []
mir_motif_list, rbp_motif_list = [], []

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
print(f'Using up to {PROCESSES} processes.')
CHUNCKSIZE = 1

#################
### Functions ###
#################
def analyze_gain(data, make_plots=True, name='', verbose=False):
    data = np.asarray(data, dtype=float)
    data = data[~np.isnan(data)]
    if len(data) < 2: raise ValueError("At least two observations are necessary.")
    n = len(data)
    mean = np.mean(data)
    median = np.median(data)
    sd = np.std(data, ddof=1)
    sem = stats.sem(data)
    ci_low, ci_high = stats.t.interval(confidence=0.95, df=n-1, loc=mean, scale=sem)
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

def fold(sequence, mask=None, shift=0, t=None):
    N = len(sequence)
    if mask is None: mask = 'x' * N
    assert transcript_seq[shift:shift+N] == sequence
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

def compute_motif_occurrences(encoded_motifs, M, dotbs, shift=0, regions=[]):
    """
    Input:
        motifs: (set of ints) Set of encoded motifs to which a specific RBP can bind
        M: (int) Length of motifs
        dotbs: (list of str) mcff output
        shift: (int) Index where sequence starts within transcript_seq (0-indexed)
        regions: (list of 2-tuple of ints) Region in transcript_seq for which we want the p-nt accessibility, 1-indexed, inclusive
    Output:
        occurrences: (list of tuples) Fraction of dotb for which some motif in motifs is present in specified region, 1-indexed
    """
    if not regions: regions = [(1, N)]
    biggest_power = POWERS[M-1]
    raw_occurrences = [0 for i in range(len(transcript_seq))]
    for dotb in dotbs:
        for region in regions:
            a, b = region[0] - shift - 1, region[1] - shift # 0-indexed, a inclusive, b exc
            subseq = dotb[a:a+M]
            encoded_subseq = encode_motif(subseq)
            if encoded_subseq in encoded_motifs: raw_occurrences[a + shift] += 1
            for i in range(a+1, b-M+1):
                encoded_subseq -= encoding[dotb[i-1]] * biggest_power
                encoded_subseq *= SYMBOL_NB
                encoded_subseq += encoding[dotb[i+M-1]]
                if encoded_subseq in encoded_motifs: raw_occurrences[i + shift] += 1
    occurrences = []
    for i in range(len(transcript_seq)):
        if raw_occurrences[i]:
            occurrences.append((i+1, i+M, raw_occurrences[i] / len(dotbs)))
    return occurrences

def compute_occurrence_changes(mir_nb, rbp_nb, context_left, context_right, t=None):
    # Get mir_nb and rbp_nb info
    mir_motifs = mir_motif_list[mir_nb]
    mir_M = len(next(iter(mir_motifs)))
    encoded_mir_motifs = set(encode_motif(mir_motif) for mir_motif in mir_motifs)
    rbp_motifs = rbp_motif_list[rbp_nb]
    rbp_M = len(next(iter(rbp_motifs)))
    encoded_rbp_motifs = set(encode_motif(rbp_motif) for rbp_motif in rbp_motifs)
    mir_seq, mir_init_seq = mir_seqs[mir_nb], mir_init_seqs[mir_nb]
    mir_site, mir_init_site = mir_sites[mir_nb], mir_init_sites[mir_nb]
    rbp_seq, rbp_init_seq = rbp_seqs[rbp_nb], rbp_init_seqs[rbp_nb]
    rbp_site, rbp_init_site = rbp_sites[rbp_nb], rbp_init_sites[rbp_nb]
    a = max(0, min(mir_site[0], rbp_site[0]) - context_left)
    b = min(len(transcript_seq) - 1, max(mir_site[1], rbp_site[1]) + context_right)
    shift = a
    sequence = transcript_seq[a: b+1]
    mir_regions = [(mir_init_site[0]+1, mir_init_site[1]+1)]
    rbp_regions = [(rbp_init_site[0]+1, rbp_init_site[1]+1)]
    n = b - a + 1
    # Compute a priori accessibilities
    mir_xs_priori, mir_xs_posteriori = 0.0, 0.0
    rbp_xs_priori, rbp_xs_posteriori = 0.0, 0.0
    print(f'Folding a {n}-nt sequence with -t {t}')
    naked_mask = ['x' for i in range(n)]
    naked_dotbs = fold(sequence, mask=''.join(naked_mask), shift=shift, t=t)
    mir_occ_priori = compute_motif_occurrences(encoded_mir_motifs, mir_M, naked_dotbs, shift=shift, regions=mir_regions)
    if mir_occ_priori:
        i, j, xs = mir_occ_priori[0]
        assert len(mir_occ_priori) == 1
        assert (i, j) == mir_regions[0]
        mir_xs_priori = xs
    rbp_occ_priori = compute_motif_occurrences(encoded_rbp_motifs, rbp_M, naked_dotbs, shift=shift, regions=rbp_regions)
    if rbp_occ_priori:
        i, j, xs = rbp_occ_priori[0]
        assert len(rbp_occ_priori) == 1
        assert (i, j) == rbp_regions[0]
        rbp_xs_priori = xs
    # Simulate mir binding
    mir_mask = ['x' for i in range(n)]
    for i in range(mir_site[0]-shift, mir_site[1]-shift+1): mir_mask[i] = '.'
    rbp_dotbs = fold(sequence, mask=''.join(mir_mask), shift=shift, t=t)
    rbp_occ_posteriori = compute_motif_occurrences(encoded_rbp_motifs, rbp_M, rbp_dotbs, shift=shift, regions=rbp_regions)
    if rbp_occ_posteriori:
        i, j, xs = rbp_occ_posteriori[0]
        assert len(rbp_occ_posteriori) == 1
        assert (i, j) == rbp_regions[0]
        rbp_xs_posteriori = xs
    # Simulate rbp binding
    rbp_mask = ['x' for i in range(n)]
    for i in range(rbp_site[0]-shift, rbp_site[1]-shift+1): rbp_mask[i] = '.'
    mir_dotbs = fold(sequence, mask=''.join(rbp_mask), shift=shift, t=t)
    mir_occ_posteriori = compute_motif_occurrences(encoded_mir_motifs, mir_M, mir_dotbs, shift=shift, regions=mir_regions)
    if mir_occ_posteriori:
        i, j, xs = mir_occ_posteriori[0]
        assert len(mir_occ_posteriori) == 1
        assert (i, j) == mir_regions[0]
        mir_xs_posteriori = xs
    return mir_xs_priori, mir_xs_posteriori, rbp_xs_priori, rbp_xs_posteriori

def compute_occurrence_changes_rbps(mir_nb, rbp_nbs, context_left, context_right, t=None):
    """
    Simulate the binding of one single RBP on multiple binding sites
    Measure the effect on one miR site
    """
    # Get mir_nb info
    mir_motifs = mir_motif_list[mir_nb]
    mir_M = len(next(iter(mir_motifs)))
    encoded_mir_motifs = set(encode_motif(mir_motif) for mir_motif in mir_motifs)
    mir_site, mir_init_site = mir_sites[mir_nb], mir_init_sites[mir_nb]
    rbp_active_sites = [rbp_site for (i, rbp_site) in enumerate(rbp_sites) if i in rbp_nbs]
    c = min(mir_site[0], min(rbp_site[0] for rbp_site in rbp_active_sites))
    d = max(mir_site[1], max(rbp_site[1] for rbp_site in rbp_active_sites))
    a = max(0, c - context_left)
    b = min(len(transcript_seq) - 1, d + context_right)
    shift = a
    sequence = transcript_seq[a: b+1]
    n = b - a + 1
    mir_regions = [(mir_init_site[0]+1, mir_init_site[1]+1)]
    # Compute a priori accessibilities
    mir_xs_priori, mir_xs_posteriori = 0.0, 0.0
    print(f'Folding a {n}-nt sequence with -t {t}')
    naked_mask = ['x' for i in range(n)]
    naked_dotbs = fold(sequence, mask=''.join(naked_mask), shift=shift, t=t)
    mir_occ_priori = compute_motif_occurrences(encoded_mir_motifs, mir_M, naked_dotbs, shift=shift, regions=mir_regions)
    if mir_occ_priori:
        i, j, xs = mir_occ_priori[0]
        assert len(mir_occ_priori) == 1
        assert (i, j) == mir_regions[0]
        mir_xs_priori = xs
    # Simulate rbp bindings
    rbp_mask = ['x' for i in range(n)]
    for rbp_site in rbp_active_sites:
        for i in range(rbp_site[0]-shift, rbp_site[1]-shift+1):
            rbp_mask[i] = '.'
    mir_dotbs = fold(sequence, mask=''.join(rbp_mask), shift=shift, t=t)
    mir_occ_posteriori = compute_motif_occurrences(encoded_mir_motifs, mir_M, mir_dotbs, shift=shift, regions=mir_regions)
    if mir_occ_posteriori:
        i, j, xs = mir_occ_posteriori[0]
        assert len(mir_occ_posteriori) == 1
        assert (i, j) == mir_regions[0]
        mir_xs_posteriori = xs
    return mir_xs_priori, mir_xs_posteriori

def compute_occurrence_changes_mirs(mir_nbs, rbp_nb, context_left, context_right, t=None):
    """
    Simulate the binding of one single miR on multiple binding sites
    Measure the effect on one RBP site
    """
    # Get mir_nb and rbp_nb info
    rbp_motifs = rbp_motif_list[rbp_nb]
    rbp_M = len(next(iter(rbp_motifs)))
    encoded_rbp_motifs = set(encode_motif(rbp_motif) for rbp_motif in rbp_motifs)
    rbp_site, rbp_init_site = rbp_sites[rbp_nb], rbp_init_sites[rbp_nb]
    mir_active_sites = [mir_site for (i, mir_site) in enumerate(mir_sites) if i in mir_nbs]
    c = min(rbp_site[0], min(mir_site[0] for mir_site in mir_active_sites))
    d = max(rbp_site[1], max(mir_site[1] for mir_site in mir_active_sites))
    a = max(0, c - context_left)
    b = min(len(transcript_seq) - 1, d + context_right)
    shift = a
    sequence = transcript_seq[a: b+1]
    n = b - a + 1
    rbp_regions = [(rbp_init_site[0]+1, rbp_init_site[1]+1)]
    # Compute a priori accessibilities
    rbp_xs_priori, rbp_xs_posteriori = 0.0, 0.0
    print(f'Folding a {n}-nt sequence with -t {t}')
    naked_mask = ['x' for i in range(n)]
    naked_dotbs = fold(sequence, mask=''.join(naked_mask), shift=shift, t=t)
    rbp_occ_priori = compute_motif_occurrences(encoded_rbp_motifs, rbp_M, naked_dotbs, shift=shift, regions=rbp_regions)
    if rbp_occ_priori:
        i, j, xs = rbp_occ_priori[0]
        assert len(rbp_occ_priori) == 1
        assert (i, j) == rbp_regions[0]
        rbp_xs_priori = xs
    # Simulate mir binding
    mir_mask = ['x' for i in range(n)]
    for mir_site in mir_active_sites:
        for i in range(mir_site[0]-shift, mir_site[1]-shift+1):
            mir_mask[i] = '.'
    rbp_dotbs = fold(sequence, mask=''.join(mir_mask), shift=shift, t=t)
    rbp_occ_posteriori = compute_motif_occurrences(encoded_rbp_motifs, rbp_M, rbp_dotbs, shift=shift, regions=rbp_regions)
    if rbp_occ_posteriori:
        i, j, xs = rbp_occ_posteriori[0]
        assert len(rbp_occ_posteriori) == 1
        assert (i, j) == rbp_regions[0]
        rbp_xs_posteriori = xs
    return rbp_xs_priori, rbp_xs_posteriori

def _compute_results_motif_worker(args):
    sample_iter, mir_nb, rbp_nb, context_left, context_right, t = args
    mir_xs_priori, mir_xs_posteriori, rbp_xs_priori, rbp_xs_posteriori = compute_occurrence_changes(mir_nb, rbp_nb, context_left, context_right, t)
    abs_mean_mir = mir_xs_posteriori - mir_xs_priori
    abs_mean_rbp = rbp_xs_posteriori - rbp_xs_priori
    if mir_xs_priori == 0.0:
        if mir_xs_posteriori == 0.0: rel_mean_mir = 0.0
        else: rel_mean_mir = INFINITY
    else:
        if mir_xs_posteriori == 0.0: rel_mean_mir = -INFINITY
        else: rel_mean_mir = math.log2(mir_xs_posteriori / mir_xs_priori)
    if rbp_xs_priori == 0.0:
        if rbp_xs_posteriori == 0.0: rel_mean_rbp = 0.0
        else: rel_mean_rbp = INFINITY
    else:
        if rbp_xs_posteriori == 0.0: rel_mean_rbp = -INFINITY
        else: rel_mean_rbp = math.log2(rbp_xs_posteriori / rbp_xs_priori)
    return (sample_iter, context_left, context_right, t, mir_xs_priori, mir_xs_posteriori, rbp_xs_priori, rbp_xs_posteriori, abs_mean_mir, rel_mean_mir, abs_mean_rbp, rel_mean_rbp)

def _compute_results_motif_worker_rbps(args):
    sample_iter, mir_nb, rbp_nbs, context_left, context_right, t = args
    mir_xs_priori, mir_xs_posteriori = compute_occurrence_changes_rbps(mir_nb, rbp_nbs, context_left, context_right, t)
    abs_mean_mir = mir_xs_posteriori - mir_xs_priori
    if mir_xs_priori == 0.0:
        if mir_xs_posteriori == 0.0: rel_mean_mir = 0.0
        else: rel_mean_mir = INFINITY
    else:
        if mir_xs_posteriori == 0.0: rel_mean_mir = -INFINITY
        else: rel_mean_mir = math.log2(mir_xs_posteriori / mir_xs_priori)
    return (sample_iter, context_left, context_right, t, mir_xs_priori, mir_xs_posteriori, abs_mean_mir, rel_mean_mir)

def _compute_results_motif_worker_mirs(args):
    sample_iter, mir_nbs, rbp_nb, context_left, context_right, t = args
    rbp_xs_priori, rbp_xs_posteriori = compute_occurrence_changes_mirs(mir_nbs, rbp_nb, context_left, context_right, t)
    abs_mean_rbp = rbp_xs_posteriori - rbp_xs_priori
    if rbp_xs_priori == 0.0:
        if rbp_xs_posteriori == 0.0: rel_mean_rbp = 0.0
        else: rel_mean_rbp = INFINITY
    else:
        if rbp_xs_posteriori == 0.0: rel_mean_rbp = -INFINITY
        else: rel_mean_rbp = math.log2(rbp_xs_posteriori / rbp_xs_priori)
    return (sample_iter, context_left, context_right, t, rbp_xs_priori, rbp_xs_posteriori, abs_mean_rbp, rel_mean_rbp)

def compute_results_motif(mir_nb, rbp_nb, context_grid, t_grid, processes=None):
    sample_nb = len(context_grid) * len(t_grid)
    mir_xs_prioris = [0.0] * sample_nb
    mir_xs_posterioris = [0.0] * sample_nb
    rbp_xs_prioris = [0.0] * sample_nb
    rbp_xs_posterioris = [0.0] * sample_nb
    abs_mean_mirs = [0.0] * sample_nb
    rel_mean_mirs = [0.0] * sample_nb
    abs_mean_rbps = [0.0] * sample_nb
    rel_mean_rbps = [0.0] * sample_nb
    tasks = [(sample_iter, mir_nb, rbp_nb, context_left, context_right, t) for sample_iter, (t, (context_left, context_right)) in enumerate(product(t_grid, context_grid))]
    with Pool(processes=processes or PROCESSES) as pool:
        for result in pool.imap_unordered(_compute_results_motif_worker, tasks, chunksize=CHUNCKSIZE):
            (sample_iter, context_left, context_right, t, mir_xs_priori, mir_xs_posteriori, rbp_xs_priori, rbp_xs_posteriori, abs_mean_mir, rel_mean_mir, abs_mean_rbp, rel_mean_rbp) = result
            if abs(rel_mean_mir) >= REPORT:
                print(f'context = {(context_left, context_right)}, '
                    f't = {t}: rel_mean_mir = {rel_mean_mir}')
            if abs(rel_mean_rbp) >= REPORT:
                print(f'context = {(context_left, context_right)}, '
                    f't = {t}: rel_mean_rbp = {rel_mean_rbp}')
            mir_xs_prioris[sample_iter] = mir_xs_priori
            mir_xs_posterioris[sample_iter] = mir_xs_posteriori
            rbp_xs_prioris[sample_iter] = rbp_xs_priori
            rbp_xs_posterioris[sample_iter] = rbp_xs_posteriori
            abs_mean_mirs[sample_iter] = abs_mean_mir
            rel_mean_mirs[sample_iter] = rel_mean_mir
            abs_mean_rbps[sample_iter] = abs_mean_rbp
            rel_mean_rbps[sample_iter] = rel_mean_rbp
    to_write = ''
    to_write += f'mir_xs_prioris = {mir_xs_prioris}\n'
    to_write += f'mir_xs_posterioris = {mir_xs_posterioris}\n'
    to_write += f'rbp_xs_prioris = {rbp_xs_prioris}\n'
    to_write += f'rbp_xs_posterioris = {rbp_xs_posterioris}\n'
    to_write += f'abs_mean_mirs = {abs_mean_mirs}\n'
    to_write += f'rel_mean_mirs = {rel_mean_mirs}\n'
    to_write += f'abs_mean_rbps = {abs_mean_rbps}\n'
    to_write += f'rel_mean_rbps = {rel_mean_rbps}\n'
    with open(f'results/miR{mir_nb+1}RBP{rbp_nb+1}.py', 'w') as file: file.write(to_write)

def compute_results_motif_rbps(mir_nb, rbp_nbs, context_grid, t_grid, processes=None):
    sample_nb = len(context_grid) * len(t_grid)
    mir_xs_prioris = [0.0] * sample_nb
    mir_xs_posterioris = [0.0] * sample_nb
    abs_mean_mirs = [0.0] * sample_nb
    rel_mean_mirs = [0.0] * sample_nb
    tasks = [(sample_iter, mir_nb, rbp_nbs, context_left, context_right, t) for sample_iter, (t, (context_left, context_right)) in enumerate(product(t_grid, context_grid))]
    with Pool(processes=processes or PROCESSES) as pool:
        for result in pool.imap_unordered(_compute_results_motif_worker_rbps, tasks, chunksize=CHUNCKSIZE):
            (sample_iter, context_left, context_right, t, mir_xs_priori, mir_xs_posteriori, abs_mean_mir, rel_mean_mir) = result
            if abs(rel_mean_mir) >= REPORT:
                print(f'context = {(context_left, context_right)}, '
                    f't = {t}: rel_mean_mir = {rel_mean_mir}')
            mir_xs_prioris[sample_iter] = mir_xs_priori
            mir_xs_posterioris[sample_iter] = mir_xs_posteriori
            abs_mean_mirs[sample_iter] = abs_mean_mir
            rel_mean_mirs[sample_iter] = rel_mean_mir
    to_write = ''
    to_write += f'mir_xs_prioris = {mir_xs_prioris}\n'
    to_write += f'mir_xs_posterioris = {mir_xs_posterioris}\n'
    to_write += f'abs_mean_mirs = {abs_mean_mirs}\n'
    to_write += f'rel_mean_mirs = {rel_mean_mirs}\n'
    rbp_id = '-'.join([str(rbp_nb + 1) for rbp_nb in rbp_nbs])
    with open(f'results/miR{mir_nb+1}RBP{rbp_id}.py', 'w') as file: file.write(to_write)
    return abs_mean_mirs, rel_mean_mirs

def compute_results_motif_mirs(mir_nbs, rbp_nb, context_grid, t_grid, processes=None):
    sample_nb = len(context_grid) * len(t_grid)
    rbp_xs_prioris = [0.0] * sample_nb
    rbp_xs_posterioris = [0.0] * sample_nb
    abs_mean_rbps = [0.0] * sample_nb
    rel_mean_rbps = [0.0] * sample_nb
    tasks = [(sample_iter, mir_nbs, rbp_nb, context_left, context_right, t) for sample_iter, (t, (context_left, context_right)) in enumerate(product(t_grid, context_grid))]
    with Pool(processes=processes or PROCESSES) as pool:
        for result in pool.imap_unordered(_compute_results_motif_worker_mirs, tasks, chunksize=CHUNCKSIZE):
            (sample_iter, context_left, context_right, t, rbp_xs_priori, rbp_xs_posteriori, abs_mean_rbp, rel_mean_rbp) = result
            if abs(rel_mean_rbp) >= REPORT:
                print(f'context = {(context_left, context_right)}, '
                    f't = {t}: rel_mean_rbp = {rel_mean_rbp}')
            rbp_xs_prioris[sample_iter] = rbp_xs_priori
            rbp_xs_posterioris[sample_iter] = rbp_xs_posteriori
            abs_mean_rbps[sample_iter] = abs_mean_rbp
            rel_mean_rbps[sample_iter] = rel_mean_rbp
    to_write = ''
    to_write += f'rbp_xs_prioris = {rbp_xs_prioris}\n'
    to_write += f'rbp_xs_posterioris = {rbp_xs_posterioris}\n'
    to_write += f'abs_mean_rbps = {abs_mean_rbps}\n'
    to_write += f'rel_mean_rbps = {rel_mean_rbps}\n'
    mir_id = '-'.join([str(mir_nb + 1) for mir_nb in mir_nbs])
    with open(f'results/miR{mir_id}RBP{rbp_nb+1}.py', 'w') as file: file.write(to_write)
    return abs_mean_rbps, rel_mean_rbps

def print_histograms_motif(mir_nb, rbp_nb):
    module_name = f'results.miR{mir_nb+1}RBP{rbp_nb+1}'
    results = importlib.import_module(module_name)
    globals().update({k: np.array(v) for k, v in vars(results).items() if not k.startswith("__")})
    #1. Prioris and posterioris mean
    labels = [f'priori miR site {mir_nb+1}', f'posteriori miR site {mir_nb+1}', f'priori RBP site {rbp_nb+1}', f'posteriori RBP site {rbp_nb+1}']
    data = np.array([mir_xs_prioris, mir_xs_posterioris, rbp_xs_prioris, rbp_xs_posterioris])
    means = data.mean(axis=1)
    print(f'Means for mir_xs_priori, mir_xs_posteriori, rbp_xs_priori, rbp_xs_posteriori:')
    print(means)
    stds = data.std(axis=1)
    x = np.arange(len(means))
    plt.bar(x, means, yerr=stds, capsize=5, alpha=0.7, color=colors[:4])
    for i in range(len(data)):
        y = data[i]
        jitter = np.random.normal(0, 0.05, size=len(y))
        plt.scatter(np.full(len(y), x[i]) + jitter, y, alpha=0.6, color='black')
    plt.xticks(x, labels, rotation=30, ha='right')
    plt.ylabel("Accessible fraction")
    plt.title(f"Accessibility changes for {mir} and {rbp} over {transcript}")
    plt.tight_layout()
    plt.savefig(f'figures/motifPriorPosterior-miR{mir_nb+1}-RBP{rbp_nb+1}.png', dpi=512)
    plt.clf()
    #2. mean changes, absolute and relative
    labels = [f'RBP{rbp_nb+1} -> miR{mir_nb+1} (diff)', f'RBP{rbp_nb+1} -> miR{mir_nb+1} (log ratio)', f'miR{mir_nb+1} -> RBP{rbp_nb+1} (diff)', f'miR{mir_nb+1} -> RBP{rbp_nb+1} (log ratio)']
    data = np.array([abs_mean_mirs, rel_mean_mirs, abs_mean_rbps, rel_mean_rbps])
    means = data.mean(axis=1)
    print(f'Means for diff RBP->miR, ratio RBP->miR, diff miR->RBP, ratio miR->RBP:')
    print(means)
    stds = data.std(axis=1)
    x = np.arange(len(means))
    plt.axhline(y=0.0, linestyle='--', color='black')
    plt.axhline(y=means[1], linestyle='--', color=colors[1])
    plt.axhline(y=means[3], linestyle='--', color=colors[3])
    plt.bar(x, means, yerr=stds, capsize=5, alpha=0.7, color=colors[:4])
    for i in range(len(data)):
        y = data[i]
        jitter = np.random.normal(0, 0.05, size=len(y))
        plt.scatter(np.full(len(y), x[i]) + jitter, y, alpha=0.6, color='black')
    plt.xticks(x, labels, rotation=30, ha='right')
    plt.ylabel("Accessibility change")
    plt.title(f"Accessibility changes for {mir} and {rbp} over {transcript}")
    plt.tight_layout()
    plt.savefig(f'figures/motifChanges-miR{mir_nb+1}-RBP{rbp_nb+1}.png', dpi=512)
    plt.clf()
    return abs_mean_mirs, abs_mean_rbps
   