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
ACCESSIBLE_NT_NB = 2
CONSECUTIVE = False
rna = 'FKBP5-201'
rbp = 'miR-320a-3p'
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
mir_seq = 'GCUUU'
mir_seq_start = 2501
if CONSECUTIVE: binding_motifs = snp.compute_k_consecutive_free_motifs(ACCESSIBLE_NT_NB, len(mir_seq))
else: binding_motifs = snp.compute_k_free_motifs(ACCESSIBLE_NT_NB, len(mir_seq))
init_seqs_wt.append(mir_seq)
init_sites_wt.append((mir_seq_start, mir_seq_start + len(mir_seq) - 1))
motif_list_wt.append(binding_motifs)
assert wt[init_sites_wt[-1][0]:init_sites_wt[-1][1]+1] == init_seqs_wt[-1]
init_seqs_va.append(mir_seq)
init_sites_va.append((mir_seq_start, mir_seq_start + len(mir_seq) - 1))
motif_list_va.append(binding_motifs)
assert va[init_sites_va[-1][0]:init_sites_va[-1][1]+1] == init_seqs_va[-1]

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
        symetric_context_grid = [i for i in range(5, 15 + 1)]
        context_grid = [(c, c) for c in symetric_context_grid]
        t_grid = [3, 3.5, 4, 4.5, 5, 5.5, 6]
        site_nbs = [0]
        for site_nb in site_nbs:
            print(f'Working on site number {site_nb+1}')
            snp.compute_results_motif(site_nb, context_grid, t_grid)
            diffs = snp.print_histograms_motif(site_nb)
            statistics = snp.analyze_gain(diffs, make_plots=False, name=f'site{site_nb+1}', verbose=False)
            p_greater = statistics['p_t_greater']
            p_less = statistics['p_t_less']
            print(f'p(mean > 0): {p_greater}    p(mean < 0): {p_less}')
            if np.mean(diffs) > 0.05 and p_greater < 0.01:
                print(f'\n################################################')
                print(f'### AUGMENTATION PERTINENTE ET SIGNIFICATIVE ###')
                print(f'################################################\n')
            if np.mean(diffs) < -0.05 and p_less < 0.01:
                print(f'\n#############################################')
                print(f'### REDUCTION PERTINENTE ET SIGNIFICATIVE ###')
                print(f'#############################################\n')
