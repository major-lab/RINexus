###############
### MODULES ###
###############
from concurrent.futures import ProcessPoolExecutor
import subprocess
import sys
import math
from itertools import product
import numpy as np
import matplotlib.pyplot as plt

#################
### Constants ###
#################
Kd_wt, sd_wt = 32, 9
logKd_wt = np.log(Kd_wt)
min_logKd_wt, max_logKd_wt = np.log(Kd_wt - sd_wt), np.log(Kd_wt + sd_wt)
Kds = [1377, 57, 34, 1179, 28, 110, 238, 62, 61, 34, 108, 74, 76, 39, 1392, 272, 584]
sds = [587, 17, 10, 269, 5, 3, 31, 11, 14, 16, 12, 6, 10, 9, 283, 41, 35]
assert len(Kds) == 17 and len(sds) == len(Kds)
logKds = [np.log(Kd) for Kd in Kds]
min_logKds = [np.log(Kds[i] - sds[i]) for i in range(len(Kds))]
max_logKds = [np.log(Kds[i] + sds[i]) for i in range(len(Kds))]
BLUE = 'blue'
GRAY = 'cyan'
PINK = 'pink'
RED = 'red'
HUGE = 'o'
BIG = 'd'
MEDIUM = 's'
SMALL = '^'
LABELS = ['WT', 'G28U', 'G36U', 'U31UUC', 'A27C', 'C24G', 'U25A', 'U38A', 'A22G/U40C', 'C29G/G36C', 'C29A/G36U', 'G28C/C37G', 'U31C', 'U25A/ΔC24', 'A35C', 'G28C', 'U38C', 'A22G']
LABELS = ['WT', 'G28U', 'G36U', 'U31UUC', 'A27C',     '',     '', 'U38A',          '',          '',          '', 'G28C/C37G',     '', 'U25A/ΔC24',     '', 'G28C', 'U38C', 'A22G']
COLORS = [BLUE,  RED,    RED,    RED,   RED,    BLUE,   GRAY,   GRAY,      BLUE,       BLUE,        BLUE,        BLUE,      BLUE,     GRAY,      GRAY,   PINK,   BLUE,   BLUE]
COLORS = [BLUE] * len(COLORS)
COLORS = [
    "#4C72B0",  # blue
    "#55A868",  # green
    "#C44E52",  # red
    "#8172B2",  # purple
    "#64B5CD",  # cyan
    "#DD8452",  # orange
    "#937860",  # brown
    "#5A9BD4",  # light blue
    "#CCB974",  # mustard
    "#DA8BC3",  # pink
    "#8C8C8C",  # gray
    "#86BCB6",  # teal
    "#6B6ECF",  # indigo
    "#7FBF7B",  # light green
    "#E17C05",  # dark orange
    "#A06A9B",  # mauve
    "#B3A23A",  # olive
    "#CC78BC",  # magenta
]
MAGE = "#CC78BC"
RED  = "#C44E52"
PINK = "#DA8BC3"
#LABELS = ['WT', 'G28U', 'G36U', 'U31UUC', 'A27C', 'C24G', 'U25A', 'U38A', 'A22G/U40C', 'C29G/G36C', 'C29A/G36U', 'G28C/C37G', 'U31C', 'U25A/ΔC24', 'A35C', 'G28C', 'U38C', 'A22G']
COLORS = ['red',    RED,    RED,    'red',    RED,   PINK,   PINK,    RED,        PINK,        PINK,        PINK,        PINK,  PINK,   'red',         PINK,    RED,    RED,    RED]
MARKRS = [HUGE, MEDIUM,  MEDIUM,    HUGE, MEDIUM,   BIG,    BIG,   MEDIUM,       BIG,         BIG,          BIG,        BIG,    BIG,    HUGE,          BIG, MEDIUM, MEDIUM, MEDIUM]
#MARKRS = [HUGE] * len(MARKRS)

def run_variant(args):
    i, t, hairpin_motif = args
    #print(f'Working on variant {i+1}')
    with open(f"vaLogs/va{i+1}-{t}-{hairpin_motif}.log", "w") as f:
        subprocess.run(
            [sys.executable, "TARSNPfold.py", str(i+1), str(t), str(hairpin_motif)],
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True)
    #print(f'Task {i+1} done')

def compute(tasks):
    with ProcessPoolExecutor(max_workers=10) as pool:
        pool.map(run_variant, tasks)

def RMSE(X, Y):
    total = 0.0
    for (x, y) in zip(X, Y):
        total += (x-y)**2
    return np.sqrt(total / len(X))
    
def leave_one_out(X, Y):
    y_true = [y for y in Y]
    y_pred = []
    for j in range(len(X)):
        X_minus_one = [x for (i, x) in enumerate(X) if i != j]
        Y_minus_one = [y for (i, y) in enumerate(Y) if i != j]
        X_minus_one = np.asarray(X_minus_one).ravel()
        Y_minus_one = np.asarray(Y_minus_one).ravel()
        # linear fit Y = aX + b
        a, b = np.polyfit(X_minus_one, Y_minus_one, 1)
        predicted_y = a * X[j] + b
        y_pred.append(predicted_y)
    rmse = RMSE(y_true, y_pred)
    return rmse

def plot_correlation(X, Y, min_y, max_y, min_x, max_x, xlabel, corr_id=''):
    """
    Input:
        X: (np.ndarray) Predictions
        Y: (np.ndarray) Targets
    """
    print('\n'.join([str(float(i)) for i in X]))
    rmse = leave_one_out(X, Y)
    X = np.asarray(X).ravel()
    Y = np.asarray(Y).ravel()
    min_y = np.asarray(min_y).ravel()
    max_y = np.asarray(max_y).ravel()
    min_x = np.asarray(min_x).ravel()
    max_x = np.asarray(max_x).ravel()
    if not (len(X) == len(Y) == len(min_y) == len(max_y)):
        print(len(X), len(Y), len(min_y), len(max_y))
        raise ValueError("All arrays must have the same length.")
    # --- metrics ---
    r = np.corrcoef(X, Y)[0, 1]
    # linear fit Y = aX + b
    a, b = np.polyfit(X, Y, 1)
    print(f'a = {a}, b = {b}')
    # line for plotting
    overlap = (np.max(X) - np.min(X)) / 20
    x_line = np.linspace(np.min(X) - 0.25 * overlap, np.max(X) + overlap, 100)
    y_line = a * x_line + b
    yerr = np.vstack((Y - min_y, max_y - Y))
    if min_x.size > 0: xerr = np.vstack((X - min_x, max_x - X))
    # --- plot ---
    figureSize = (6, 6)
    plt.figure(figsize=figureSize)
    if min_x.size > 0:
        for x, y, ymin, ymax, xmin, xmax, color, marker in zip(
            X, Y, min_y, max_y, min_x, max_x, COLORS, MARKRS):
            plt.errorbar(x, y, xerr=[[x - xmin], [xmax - x]], yerr=[[y - ymin], [ymax - y]], 
                fmt=marker, color=color, ecolor=color, markersize=8.0,
                elinewidth=2.0, capsize=6, capthick=2.0, alpha=0.9)
    else:
        for x, y, ymin, ymax, color, marker in zip(
            X, Y, min_y, max_y, COLORS, MARKRS):
            plt.errorbar(x, y, yerr=[[y - ymin], [ymax - y]], 
                fmt=marker, color=color, ecolor=color, markersize=8.0,
                elinewidth=2.0, capsize=6, capthick=2.0, alpha=0.9)
    plt.plot(x_line, y_line, color="gray", linestyle="--", alpha=0.8, linewidth=3)
    for x, y, label in zip(X, Y, LABELS):
        plt.annotate(label, (x, y), xytext=(4, 4), textcoords="offset points", fontsize=11)
    plt.xlabel(xlabel, fontsize=14)
    plt.ylabel(r"Measured $\log K_D$", fontsize=14)
    r2 = r ** 2
    text = f"R² = {r2:.2f}"
    if figureSize == (6, 6): hauteur = 0.9
    elif figureSize == (6, 4): hauteur = 0.9
    else: hauteur = 0.85
    plt.gca().text(
        0.65, hauteur, text,
        transform=plt.gca().transAxes, fontsize=22, fontweight="bold",
        verticalalignment="top"#, bbox=dict(boxstyle="round", facecolor="white", alpha=0.8)
    )
    plt.tight_layout()
    plt.savefig(f'figures/{xlabel}_{corr_id}.png', dpi=512)
    plt.close()
    print(f'{xlabel}: Pearson R = {r:.3f}')
    return float(r)

def analyse(tasks, purine_penalty, log_access, corr_id=''):
    y = np.array([logKd_wt] + logKds)
    min_y = np.array([min_logKd_wt] + min_logKds)
    max_y = np.array([max_logKd_wt] + max_logKds)
    x, min_x, max_x = [], [], []
    for (i, t, hairpin_motif) in tasks:
        with open(f"vaLogs/va{i+1}-{t}-{hairpin_motif}.log", "r") as f:
            lines = f.readlines()
            for line_iter, line in enumerate(lines):
                if line[:-1] == "Means for wt_xss, va_xss, diffs, ratios:":
                    sl1 = [x for x in lines[line_iter + 1][1:-2].split(' ') if x != '']
                    wt_xs, va_xs, diff, ratio = (float(x) for x in sl1)
                    sl2 = [x for x in lines[line_iter + 2][:-1].split(' ') if x != '']
                    wt_lb, wt_ub, va_lb, va_ub = (float(x) for x in sl2)
                    if purine_penalty:
                        with open(f'variants/va{i + 1}.txt') as f:
                            va_seq = f.readlines()[0].upper().replace('T', 'U')
                            if len(va_seq) == 28: stem_seq = va_seq[8:11]
                            else: stem_seq = va_seq[9:12]
                            Y_nb = stem_seq.count('U') + stem_seq.count('C')
                            va_xs = va_xs / (2 ** Y_nb)
                            if not math.isnan(wt_lb):
                                va_lb = va_lb / (2 ** Y_nb)
                                va_ub = va_ub / (2 ** Y_nb)
                    if log_access:
                        alpha = 1e-5
                        wt_xs = alpha * 1.0 + (1.0 - alpha) * wt_xs
                        va_xs = alpha * 1.0 + (1.0 - alpha) * va_xs
                        wt_lb = alpha * 1.0 + (1.0 - alpha) * wt_lb
                        wt_ub = alpha * 1.0 + (1.0 - alpha) * wt_ub
                        va_lb = alpha * 1.0 + (1.0 - alpha) * va_lb
                        va_ub = alpha * 1.0 + (1.0 - alpha) * va_ub
                        wt_xs = np.log(wt_xs)
                        va_xs = np.log(va_xs)
                        if not math.isnan(wt_lb):
                            wt_lb = np.log(wt_lb)
                            wt_ub = np.log(wt_ub)
                            va_lb = np.log(va_lb)
                            va_ub = np.log(va_ub)
                    if len(x) == 0:
                        x.append(wt_xs)
                        if not math.isnan(wt_lb):
                            min_x.append(wt_lb)
                            max_x.append(wt_ub)
                    x.append(va_xs)
                    if not math.isnan(va_lb):
                        min_x.append(va_lb)
                        max_x.append(va_ub)
    x = np.array(x)
    if tasks[0][1] == 0:
        min_x, max_x = np.array(min_x), np.array(max_x)
        xlabel = "Log recognizability score" if log_access else "Recognizability score"
    else:
        xlabel = "Log recognizability score" if log_access else "Recognizability score"
    r = plot_correlation(x, y, min_y, max_y, min_x, max_x, xlabel, corr_id)
    return r

if __name__ == "__main__":
    if 0:
        purine_penalty = 1
        log_access = 1
        t = 0 # t = 0 implies variables t_grid, no fixed t
        hairpin_motif = 2
        tasks = [(i, t, hairpin_motif) for i in range(len(Kds))]
        compute(tasks)
        r = analyse(tasks, purine_penalty, log_access)