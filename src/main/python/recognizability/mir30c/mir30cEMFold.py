###############
### MODULES ###
###############
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[1]))
import EMfold as em
from SNPfold import find_RBP_motifs

#################
### VARIABLES ###
#################
ACCESSIBLE_NT_NB = 2
transcript, transcript_seq = 'miR-30c-1-A52', ''
with open(f'{transcript}.txt') as file: transcript_seq = file.readlines()[0]
mir, rbp = 'SRSF3', 'hnRNP A1'
mir_seqs, rbp_seqs = [], []
mir_init_seqs, rbp_init_seqs = [], []
mir_sites, rbp_sites = [], [] #0-indexed inclusive
mir_init_sites, rbp_init_sites = [], []
mir_motif_list, rbp_motif_list = [], []
mir_seqs.append('CAUC')
mir_init_seqs.append('CAUC')
mir_sites.append((101, 104))
mir_init_sites.append((101, 104))
mir_motif_list.append(em.compute_k_free_motifs(ACCESSIBLE_NT_NB, len(mir_init_seqs[-1])))
assert transcript_seq[mir_sites[-1][0]:mir_sites[-1][1]+1] == mir_seqs[-1]
assert transcript_seq[mir_init_sites[-1][0]:mir_init_sites[-1][1]+1] == mir_init_seqs[-1]

for site_iter, (a, b) in enumerate(find_RBP_motifs(transcript_seq, rbp)):
    if (a, b) not in [(52, 53), (58, 59)]: continue
    motif_seq = transcript_seq[a:b+1]
    rbp_seqs.append(motif_seq)
    rbp_init_seqs.append(motif_seq)
    rbp_sites.append((a, b))
    rbp_init_sites.append((a, b))
    rbp_motif_list.append(em.compute_k_free_motifs(ACCESSIBLE_NT_NB, len(rbp_init_seqs[-1])))
    assert transcript_seq[rbp_sites[-1][0]:rbp_sites[-1][1]+1] == rbp_seqs[-1]
    assert transcript_seq[rbp_init_sites[-1][0]:rbp_init_sites[-1][1]+1] == rbp_init_seqs[-1]
    print(f'Site {site_iter + 1}: {rbp_seqs[-1]} at positions {rbp_sites[-1]}')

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
        mir_nb = 0
        for rbp_nb in range(len(rbp_seqs)):
            print(f'\nWorking on {rbp} site {rbp_nb+1}')
            symetric_context_grid = [1000]
            context_grid = [(c, c) for c in symetric_context_grid]
            t_grid = [3, 3.5, 4, 4.5, 5, 5.5, 6]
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
