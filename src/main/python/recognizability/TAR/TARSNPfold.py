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
snp.PROCESSES = 1
rna = 'TAR'
rbp = 'TAT'
variant_nb = 17
va_nb = int(sys.argv[1]) - 1
t = float(sys.argv[2])
HAIRPIN_MOTIF = int(sys.argv[3])
assert va_nb >= 0 and va_nb < variant_nb
mut_start, mut_end = 0, -1 # Python indices, inclusive
with open('wt.txt') as f: wt = f.readlines()[0].upper().replace('T', 'U')
with open(f'variants/va{va_nb + 1}.txt') as f: va = f.readlines()[0].upper().replace('T', 'U')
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

INCLUSIVE = 0
if HAIRPIN_MOTIF == 0:
    if INCLUSIVE:
        TAT_binding_motifs_3 = snp.compute_k_free_motifs(1, 3)
    else:
        TAT_binding_motifs_3 = ['...',
                                '..(',
                                '.(.',
                                '.((']
    
    if INCLUSIVE:
        TAT_binding_motifs_2 = snp.compute_k_free_motifs(1, 2)
    else:
        TAT_binding_motifs_2 = ['..',
                                '.(']
    for variant_nb in range(variant_nb):
        init_seqs_wt.append('UCU')
        init_sites_wt.append((6, 8))
        motif_list_wt.append(TAT_binding_motifs_3)
    # variant 1: G28U
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 2: G36U
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 3: TAR^{ES2}
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 4: A27C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 5: C24G
    init_seqs_va.append('UGU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 6: U25A
    init_seqs_va.append('UCA')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 7: U38A
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 8: A22G/U40C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 9: C29G/G36C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 10: C29A/G36U
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 11: G28C/C37G
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 12: U31C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 13: U25A/ΔC24
    init_seqs_va.append('UA')
    init_sites_va.append((6, 7))
    motif_list_va.append(TAT_binding_motifs_2)
    # variant 14: A35C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 15: G28C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 16: U38C
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
    # variant 17: A22G
    init_seqs_va.append('UCU')
    init_sites_va.append((6, 8))
    motif_list_va.append(TAT_binding_motifs_3)
elif HAIRPIN_MOTIF == 1:
    #UCUGAGCCUGGGAGCUC
    TAT_binding_motifs_17 = [
    "...(((........)))",
    "...((((......))))",
    "...(((.(....).)))",
    "...(((((....)))))",
    "...(((..(..)..)))",
    "...((((.(..).))))",
    "...(((.((..)).)))",
    "...((((((..))))))",
    "...(((.(...)..)))",
    "...(((((...).))))",
    "...(((..(...).)))",
    "...((((.(...)))))"
    ]

    TAT_binding_motifs_18 = [
    "...(((.........)))",
    "...((((.......))))",
    "...(((.(.....).)))",
    "...(((((.....)))))",
    "...(((..(...)..)))",
    "...((((.(...).))))",
    "...(((.((...)).)))",
    "...((((((...))))))",
    "...(((.(....)..)))",
    "...(((((....).))))",
    "...(((.((..))..)))",
    "...((((((..)).))))"
    ]
    
    TAT_binding_motifs_19 = [
    "...(((..........)))",
    "...((((........))))",
    "...(((.(......).)))",
    "...(((((......)))))",
    "...(((..(....)..)))",
    "...((((.(....).))))",
    "...(((.((....)).)))",
    "...((((((....))))))",
    "...(((...(..)...)))",
    "...((((..(..)..))))",
    "...(((.(.(..).).)))",
    "...(((((.(..).)))))",
    "...(((..((..))..)))",
    "...((((.((..)).))))",
    "...(((.(((..))).)))",
    "...(((((((..)))))))",
    "...(((.(.....)..)))",
    "...(((((.....).))))",
    "...(((.((...))..)))",
    "...((((((...)).))))",
    "...(((.((..).)..)))",
    "...((((((..).).))))",
    "...(((..(.....).)))",
    "...((((.(.....)))))",
    "...(((..((...)).)))",
    "...((((.((...))))))",
    "...(((..((..).).)))",
    "...((((.((..).)))))"
    ]

    TAT_binding_motifs_16 = [
    "..(((........)))",
    "..((((......))))",
    "..(((.(....).)))",
    "..(((((....)))))",
    "..(((..(..)..)))",
    "..((((.(..).))))",
    "..(((.((..)).)))",
    "..((((((..))))))",
    "..(((.(...)..)))",
    "..(((((...).))))",
    "..(((..(...).)))",
    "..((((.(...)))))"
    ]

    for variant_nb in range(variant_nb):
        init_seqs_wt.append('UCUGAGCCUGGGAGCUC')
        init_sites_wt.append((6, 22))
        motif_list_wt.append(TAT_binding_motifs_17)
    # variant 1: G28U
    init_seqs_va.append('UCUGAUCCUGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 2: G36U
    init_seqs_va.append('UCUGAGCCUGGGAUCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 3: TAR^{ES2}
    init_seqs_va.append('UCUGAGCCUUCGGGAGCUC')
    init_sites_va.append((6, 24))
    motif_list_va.append(TAT_binding_motifs_19)
    # variant 4: A27C
    init_seqs_va.append('UCUGCGCCUGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 5: C24G
    init_seqs_va.append('UGUGAGCCUGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 6: U25A
    init_seqs_va.append('UCAGAGCCUGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 7: U38A
    init_seqs_va.append('UCUGAGCCUGGGAGCAC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 8: A22G/U40C
    init_seqs_va.append('UCUGAGCCUGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 9: C29G/G36C
    init_seqs_va.append('UCUGAGGCUGGGACCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 10: C29A/G36U
    init_seqs_va.append('UCUGAGACUGGGAUCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 11: G28C/C37G
    init_seqs_va.append('UCUGACCCUGGGAGGUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 12: U31C
    init_seqs_va.append('UCUGAGCCCGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 13: U25A/ΔC24
    init_seqs_va.append('UAGAGCCUGGGAGCUC')
    init_sites_va.append((6, 21))
    motif_list_va.append(TAT_binding_motifs_16)
    # variant 14: A35C
    init_seqs_va.append('UCUGAGCCUGGGCGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 15: G28C
    init_seqs_va.append('UCUGACCCUGGGAGCUC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 16: U38C
    init_seqs_va.append('UCUGAGCCUGGGAGCCC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
    # variant 17: A22G
    init_seqs_va.append('UCUGAGCCUGGGAGCCC')
    init_sites_va.append((6, 22))
    motif_list_va.append(TAT_binding_motifs_17)
elif HAIRPIN_MOTIF == 2:
    #GAUCUGAGCCUGGGAGCUCUC
    TAT_binding_motifs_21 = [
    "((...(((........)))))",
    "((...((((......))))))",
    "((...(((.(....).)))))",
    "((...(((((....)))))))",
    "((...(((..(..)..)))))",
    "((...((((.(..).))))))",
    "((...(((.((..)).)))))",
    "((...((((((..))))))))",
    "((...(((.(...)..)))))",
    "((...(((((...).))))))",
    "((...(((..(...).)))))",
    "((...((((.(...)))))))"
    ]

    TAT_binding_motifs_22 = [
    "((...(((.........)))))",
    "((...((((.......))))))",
    "((...(((.(.....).)))))",
    "((...(((((.....)))))))",
    "((...(((..(...)..)))))",
    "((...((((.(...).))))))",
    "((...(((.((...)).)))))",
    "((...((((((...))))))))",
    "((...(((.(....)..)))))",
    "((...(((((....).))))))",
    "((...(((.((..))..)))))",
    "((...((((((..)).))))))"
    ]
    
    TAT_binding_motifs_23 = [
    "((...(((..........)))))",
    "((...((((........))))))",
    "((...(((.(......).)))))",
    "((...(((((......)))))))",
    "((...(((..(....)..)))))",
    "((...((((.(....).))))))",
    "((...(((.((....)).)))))",
    "((...((((((....))))))))",
    "((...(((...(..)...)))))",
    "((...((((..(..)..))))))",
    "((...(((.(.(..).).)))))",
    "((...(((((.(..).)))))))",
    "((...(((..((..))..)))))",
    "((...((((.((..)).))))))",
    "((...(((.(((..))).)))))",
    "((...(((((((..)))))))))",
    "((...(((.(.....)..)))))",
    "((...(((((.....).))))))",
    "((...(((.((...))..)))))",
    "((...((((((...)).))))))",
    "((...(((.((..).)..)))))",
    "((...((((((..).).))))))",
    "((...(((..(.....).)))))",
    "((...((((.(.....)))))))",
    "((...(((..((...)).)))))",
    "((...((((.((...))))))))",
    "((...(((..((..).).)))))",
    "((...((((.((..).)))))))"
    ]

    TAT_binding_motifs_20 = [
    "((..(((........)))))",
    "((..((((......))))))",
    "((..(((.(....).)))))",
    "((..(((((....)))))))",
    "((..(((..(..)..)))))",
    "((..((((.(..).))))))",
    "((..(((.((..)).)))))",
    "((..((((((..))))))))",
    "((..(((.(...)..)))))",
    "((..(((((...).))))))",
    "((..(((..(...).)))))",
    "((..((((.(...)))))))"
    ]

    for variant_nb in range(variant_nb):
        init_seqs_wt.append('GAUCUGAGCCUGGGAGCUCUC')
        init_sites_wt.append((4, 24))
        motif_list_wt.append(TAT_binding_motifs_21)
    # variant 1: G28U
    init_seqs_va.append('GAUCUGAUCCUGGGAGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 2: G36U
    init_seqs_va.append('GAUCUGAGCCUGGGAUCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 3: TAR^{ES2}
    init_seqs_va.append('GAUCUGAGCCUUCGGGAGCUCUC')
    init_sites_va.append((4, 26))
    motif_list_va.append(TAT_binding_motifs_23)
    # variant 4: A27C
    init_seqs_va.append('GAUCUGCGCCUGGGAGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 5: C24G
    init_seqs_va.append('GAUGUGAGCCUGGGAGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 6: U25A
    init_seqs_va.append('GAUCAGAGCCUGGGAGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 7: U38A
    init_seqs_va.append('GAUCUGAGCCUGGGAGCACUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 8: A22G/U40C
    init_seqs_va.append('GGUCUGAGCCUGGGAGCUCCC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 9: C29G/G36C
    init_seqs_va.append('GAUCUGAGGCUGGGACCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 10: C29A/G36U
    init_seqs_va.append('GAUCUGAGACUGGGAUCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 11: G28C/C37G
    init_seqs_va.append('GAUCUGACCCUGGGAGGUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 12: U31C
    init_seqs_va.append('GAUCUGAGCCCGGGAGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 13: U25A/ΔC24
    init_seqs_va.append('GAUAGAGCCUGGGAGCUCUC')
    init_sites_va.append((4, 23))
    motif_list_va.append(TAT_binding_motifs_20)
    # variant 14: A35C
    init_seqs_va.append('GAUCUGAGCCUGGGCGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 15: G28C
    init_seqs_va.append('GAUCUGACCCUGGGAGCUCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 16: U38C
    init_seqs_va.append('GAUCUGAGCCUGGGAGCCCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)
    # variant 17: A22G
    init_seqs_va.append('GGUCUGAGCCUGGGAGCCCUC')
    init_sites_va.append((4, 24))
    motif_list_va.append(TAT_binding_motifs_21)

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
    print(f'Using up to {snp.PROCESSES} processes.')
    
    if 1:
        symetric_context_grid = [200]
        context_grid = [(c, c) for c in symetric_context_grid]
        if t == 0:
            t_grid = [i for i in range(7, 1+13)]
            t_grid += [i + 0.5 for i in range(7, 1+12)]
        else: t_grid = [t, t]
        site_nbs = [va_nb]
        for site_nb in site_nbs:
            print(f'Working on site number {site_nb + 1}')
            snp.compute_results_motif(site_nb, context_grid, t_grid)
            diffs = snp.print_histograms_motif(site_nb)
            statistics = snp.analyze_gain(diffs, make_plots=False, name=f'site{site_nb + 1}', verbose=False)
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
