###############
### MODULES ###
###############
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[1]))
import SNPfold as snp
import numpy as np

#################
### VARIABLES ###
#################
rna = 'miR-30c-1'
ACCESSIBLE_NT_NB = 2
CONSECUTIVE = False
rbp = 'SRSF3'
rbp = 'hnRNP A1'
mut_start, mut_end = 0, -1 # Python indices, inclusive
with open('wt.txt') as f: wt = f.readlines()[0].upper().replace('T', 'U')
with open('va.txt') as f: va = f.readlines()[0].upper().replace('T', 'U')
for i in range(min(len(wt), len(va))):
    if wt[i] == va[i]: mut_start += 1
    else: break
for i in range(1, 1 + min(len(wt), len(va))):
    if wt[-i] == va[-i]: mut_end -= 1
    else: break
init_seqs_wt = []
init_sites_wt = [] #0-indexed inclusive
motif_list_wt = []
init_seqs_va = []
init_sites_va = [] #0-indexed inclusive
motif_list_va = []

print(f'Considering binding {rbp} to {rna}')
else:
    for site_iter, (a, b) in enumerate(snp.find_RBP_motifs(wt, rbp)):
        if rbp == 'SRSF3' and (a, b) != (101, 104): continue
        if rbp == 'hnRNP A1' and (a, b) != (52, 53): continue
        init_seqs_wt.append(wt[a:b+1])
        init_sites_wt.append((a, b))
        if CONSECUTIVE: motif_list_wt.append(snp.compute_k_consecutive_free_motifs(ACCESSIBLE_NT_NB, len(init_seqs_wt[-1])))
        else: motif_list_wt.append(snp.compute_k_free_motifs(ACCESSIBLE_NT_NB, len(init_seqs_wt[-1])))
        init_seqs_va.append(va[a:b+1])
        init_sites_va.append((a, b))
        if CONSECUTIVE: motif_list_va.append(snp.compute_k_consecutive_free_motifs(ACCESSIBLE_NT_NB, len(init_seqs_va[-1])))
        else: motif_list_va.append(snp.compute_k_free_motifs(ACCESSIBLE_NT_NB, len(init_seqs_va[-1])))
        print(f'Site {site_iter + 1}: {init_seqs_wt[-1]} at positions {init_sites_wt[-1]}')

#######################
### Couplage EMfold ###
#######################
snp.wt, snp.va = wt, va
snp.rna, snp.rbp = rna, rbp
snp.mut_start, snp.mut_end = mut_start, mut_end
snp.init_seqs_wt = init_seqs_wt
snp.init_sites_wt = init_sites_wt
snp.motif_list_wt = motif_list_wt
snp.init_seqs_va = init_seqs_va
snp.init_sites_va = init_sites_va
snp.motif_list_va = motif_list_va

if __name__ == '__main__':
    if 1:
        symetric_context_grid = [1000]
        context_grid = [(c, c) for c in symetric_context_grid]
        t_grid = [3, 3.5, 4, 4.5, 5, 5.5, 6]
        site_nbs = [i for i in range(len(init_sites_wt))]
        if not site_nbs: print(f'There is no binding site')
        for site_nb in site_nbs:
            print(f'Working on site number {site_nb+1}')
            snp.compute_results_motif(site_nb, context_grid, t_grid)
            diffs = snp.print_histograms_motif(site_nb)
            statistics = snp.analyze_gain(diffs, make_plots=False, name=f'site{site_nb+1}', verbose=False)
            p_greater = statistics['p_t_greater']
            p_less = statistics['p_t_less']
            print(f'p(mean > 0): {p_greater}    p(mean < 0): {p_less}')
            if np.mean(diffs) > 0.01 and p_greater < 0.05:
                print(f'\n################################################')
                print(f'### AUGMENTATION PERTINENTE ET SIGNIFICATIVE ###')
                print(f'################################################\n')
            if np.mean(diffs) < -0.01 and p_less < 0.05:
                print(f'\n#############################################')
                print(f'### REDUCTION PERTINENTE ET SIGNIFICATIVE ###')
                print(f'#############################################\n')