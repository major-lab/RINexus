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
snp.IGNORE_NON_CANONICAL = False
rna = 'FTL'
rbp = 'IREBP'
va_nb = 0
mut_start, mut_end = 0, -1 # Python indices, inclusive
with open('wt.txt') as f: wt = f.readlines()[0].upper().replace('T', 'U')
with open(f'va{va_nb + 1}.txt') as f: va = f.readlines()[0].upper().replace('T', 'U')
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

IRE_binding_motifs = [
"((..(.(.((((...).))).)).))",
#"((..(.(.(((......))).)).))",
#"((..(.(.(((.(...)))).)).))",
"((....(.((((...).))).)..))",
#"((....(.(((......))).)..))",
#"((....(.(((.(...)))).)..))",
"((..(...((((...).)))..).))",
#"((..(...(((......)))..).))",
#"((..(...(((.(...))))..).))",
"((......((((...).)))....))",
#"((......(((......)))....))",
#"((......(((.(...))))....))"
]
IRE_binding_motifs = ["(((.(.((((((...).)))))))))"]

site_seq = 'UCUUGCUUCAACAGUGUUUGGACGGA'
site_start = 27 #28-53 1-indexed inclusive
for variant_nb in range(4):
    init_seqs_wt.append(site_seq)
    init_sites_wt.append((site_start, site_start + len(site_seq) - 1))
    motif_list_wt.append(IRE_binding_motifs)
    assert wt[init_sites_wt[-1][0]:init_sites_wt[-1][1]+1] == init_seqs_wt[-1]
    init_seqs_va.append(site_seq)
    init_sites_va.append((site_start, site_start + len(site_seq) - 1))
    motif_list_va.append(IRE_binding_motifs)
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
        symetric_context_grid = [10 * i for i in range(1, 1 + 5)]
        context_grid = [(c, c) for c in symetric_context_grid]
        t_grid = [6, 6.5, 7, 7.5, 8]
        site_nbs = [va_nb]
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
