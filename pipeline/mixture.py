"""Supervised ancestry proportions with fixed source allele frequencies.

Each individual is modelled as a mixture q of K sources with allele-1 frequencies F
(SNPs x K): P(allele 1 at SNP j) = sum_k q_k F_jk, genotypes binomial. The
log-likelihood is concave in q, so the optimum on the simplex is unique. EM with
SQUAREM acceleration (Varadhan & Roland 2008) reaches it in a few dozen cycles.
app/js/analysis.js implements the same algorithm.
"""

import numpy as np

EPS = 1e-6


def source_freqs(count1, count_obs):
    """Allele-1 frequencies with a half-count pseudocount, so no source has f = 0 or 1."""
    return (count1 + 0.5) / (count_obs + 1.0)


def _parts(G):
    obs = G >= 0
    g = np.where(obs, G, 0).astype(np.float64)
    h = np.where(obs, 2 - G, 0).astype(np.float64)
    return g, h, 2 * obs.sum(1, keepdims=True).astype(np.float64)


def _em(Q, F, g, h, n2):
    P = np.clip(Q @ F.T, EPS, 1 - EPS)
    return Q * ((g / P) @ F + (h / (1 - P)) @ (1 - F)) / n2


def loglik(Q, F, g, h):
    P = np.clip(Q @ F.T, EPS, 1 - EPS)
    return (g * np.log(P) + h * np.log(1 - P)).sum(1)


def em_batch(G, F, Q0=None, max_cycles=400, tol=1e-7):
    """Rows of G: allele-1 counts (-1 missing). Returns proportions, rows sum to 1."""
    g, h, n2 = _parts(G)
    K = F.shape[1]
    Q = np.full((G.shape[0], K), 1.0 / K) if Q0 is None else Q0.copy()
    active = np.ones(G.shape[0], bool)
    for _ in range(max_cycles):
        a = np.flatnonzero(active)
        if not len(a):
            break
        q0 = Q[a]
        ga, ha, na = g[a], h[a], n2[a]
        q1 = _em(q0, F, ga, ha, na)
        q2 = _em(q1, F, ga, ha, na)
        r, v = q1 - q0, q2 - 2 * q1 + q0
        nr, nv = np.linalg.norm(r, axis=1), np.linalg.norm(v, axis=1)
        alpha = np.where(nv > 0, -nr / np.maximum(nv, 1e-300), -1.0)
        alpha = np.minimum(alpha, -1.0)[:, None]
        qx = np.clip(q0 - 2 * alpha * r + alpha ** 2 * v, 1e-12, None)
        qx /= qx.sum(1, keepdims=True)
        q3 = _em(qx, F, ga, ha, na)
        worse = loglik(q3, F, ga, ha) < loglik(q2, F, ga, ha)
        q3[worse] = q2[worse]
        Q[a] = q3
        active[a] = np.abs(q3 - q0).max(1) > tol
    return Q
