import numpy as np

def closest_snp_index(positions, target_pos):
    exact = np.where(positions == target_pos)[0]
    if len(exact) > 0:
        return int(exact[0]), positions[int(exact[0])]
    idx = int(np.argmin(np.abs(positions - target_pos)))
    return idx, positions[idx]

def p_risk_given_ancestry(genotypes_sel, anc_sel, idx, K):
    g_t = genotypes_sel[idx]
    anc_t = anc_sel[idx]

    risk = np.zeros(K)
    total = np.zeros(K)

    for j in range(len(g_t)):
        g = g_t[j]
        k = anc_t[j]
        if g >= 0:
            risk[k] += g
            total[k] += 2

    p = np.where(total > 0, risk/total, np.nan)
    return p
