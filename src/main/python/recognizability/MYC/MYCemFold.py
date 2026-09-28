###############
### MODULES ###
###############
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[1]))
import EMfold as em

#################
### VARIABLES ###
#################
transcript, transcript_seq = 'MYC-202', ''
with open(f'{transcript}.txt') as file: transcript_seq = file.readlines()[0]
mir, rbp = 'let-7b-5p', 'HuR'
mir_seqs, rbp_seqs = [], []
mir_init_seqs, rbp_init_seqs = [], []
mir_sites, rbp_sites = [], [] #0-indexed inclusive
mir_init_sites, rbp_init_sites = [], []
mir_motif_list, rbp_motif_list = [], []
mir_seqs.append('GAAAGAUUUAGCCAUAAUGUAAACUGCCUCA')
mir_init_seqs.append('GCCUC')
mir_sites.append((1990, 2020)) #0-indexed inclusive
mir_init_sites.append((2015, 2019))
mir_motif_list.append(em.compute_k_consecutive_free_motifs(2, len(mir_init_seqs[-1])))
assert transcript_seq[mir_sites[-1][0]:mir_sites[-1][1]+1] == mir_seqs[-1]
assert transcript_seq[mir_init_sites[-1][0]:mir_init_sites[-1][1]+1] == mir_init_seqs[-1]
rbp_seqs.append('CAGAUUUGUAUUUAAGAAUUGUUUUUAAA')
rbp_init_seqs.append('UUUUU')
rbp_sites.append((2080, 2108))
rbp_init_sites.append((2101, 2105))
rbp_motif_list.append(em.compute_k_consecutive_free_motifs(2, len(rbp_init_seqs[-1])))
assert transcript_seq[rbp_sites[-1][0]:rbp_sites[-1][1]+1] == rbp_seqs[-1]
assert transcript_seq[rbp_init_sites[-1][0]:rbp_init_sites[-1][1]+1] == rbp_init_seqs[-1]

#######################
### Couplage EMfold ###
#######################
em.transcript, em.transcript_seq = transcript, transcript_seq
em.mir, em.rbp = mir, rbp
em.mir_seqs, em.rbp_seqs = mir_seqs, rbp_seqs
em.mir_init_seqs, em.rbp_init_seqs = mir_init_seqs, rbp_init_seqs
em.mir_sites, em.rbp_sites = mir_sites, rbp_sites #0-indexed inclusive
em.mir_init_sites, em.rbp_init_sites = mir_init_sites, rbp_init_sites
em.mir_motif_list, em.rbp_motif_list = mir_motif_list, rbp_motif_list

if __name__ == '__main__':
    if 1:
        mir_nb, rbp_nb = 0, 0
        if 1:
            symetric_context_grid = [0, 1, 2, 3, 5, 8, 13]
            context_grid = [(c, c) for c in symetric_context_grid]
            t_grid = [3, 4, 5, 6]
            em.compute_results_motif(mir_nb, rbp_nb, context_grid, t_grid)
            abs_mean_mirs, abs_mean_rbps = em.print_histograms_motif(mir_nb, rbp_nb)
            stats_mir = em.analyze_gain(abs_mean_mirs, make_plots=False, name=f'RBP{rbp_nb+1}-miR{mir_nb+1}', verbose=False)
            stats_rbp = em.analyze_gain(abs_mean_rbps, make_plots=False, name=f'miR{mir_nb+1}-RBP{rbp_nb+1}', verbose=False)
            p_greater_mir = stats_mir['p_t_greater']
            p_less_mir = stats_mir['p_t_less']
            p_greater_rbp = stats_rbp['p_t_greater']
            p_less_rbp = stats_rbp['p_t_less']
            print(f'RBP -> miR: p(mean > 0) = {p_greater_mir}    p(mean < 0) = {p_less_mir}')
            print(f'miR -> RBP: p(mean > 0) = {p_greater_rbp}    p(mean < 0) = {p_less_rbp}')
