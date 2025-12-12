import numpy as np

def log_emission_prob(g, p):
    if g == 0:
        return 2*np.log1p(-p)
    elif g == 1:
        return np.log(2) + np.log(p) + np.log1p(-p)
    elif g == 2:
        return 2*np.log(p)
    else:
        raise ValueError("Genotype must be 0,1,2")

def viterbi_single(g_vec, allele_freqs, recomb_probs):
    T = g_vec.shape[0]
    K = allele_freqs.shape[1]

    log_init = -np.log(K)
    V = np.empty((T, K), dtype=np.float64)
    B = np.zeros((T, K), dtype=np.int16)

    # initialize
    g0 = g_vec[0]
    p0 = allele_freqs[0]
    for k in range(K):
        V[0,k] = log_init + log_emission_prob(g0, p0[k])

    # recursion
    for t in range(1, T):
        g = g_vec[t]
        p_t = allele_freqs[t]
        r = np.clip(recomb_probs[t-1], 1e-8, 1 - 1e-8)

        log_stay   = np.log1p(-r)
        log_switch = np.log(r) - np.log(K-1)
        prev = V[t-1]

        for k in range(K):
            scores = prev + log_switch
            scores[k] = prev[k] + log_stay

            best_prev = np.argmax(scores)
            B[t,k] = best_prev
            V[t,k] = scores[best_prev] + log_emission_prob(g, p_t[k])

    # backtrack
    path = np.zeros(T, dtype=np.int16)
    path[-1] = np.argmax(V[-1])

    for t in range(T-2, -1, -1):
        path[t] = B[t+1, path[t+1]]

    return path
