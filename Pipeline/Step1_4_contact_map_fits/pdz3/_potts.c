/* ============================================================================
   _potts.c — Rejection-Free Continuous-Time Gillespie / BKL Glauber Kernel
              for a Sparse Multi-Basin Residue Potts + Ligand Lattice-Gas Model
   ============================================================================

   THEORETICAL & ALGORITHMIC BASIS
   -------------------------------
   1. Stochastic Dynamics (Glauber 1963; Bortz, Kalos & Lebowitz 1975; Gillespie 1977):
      We simulate continuous-time single-flip Markov jump dynamics on the discrete
      conformational space (q_0, ..., q_{N-1}, L), where:
        - q[i] in {0, 1, ..., Q-1} is residue i's local conformational state:
            q = 0 : U  (locally unfolded / "cracked"; Muñoz & Eaton 1999 WSME;
                        Miyashita, Onuchic & Wolynes 2003; Whitford et al. 2007)
            q = 1 : A  (apo native basin, PDB 5HDY)
            q = 2 : B1 (CRIPT-bound holo basin, PDB 5HEB)
            q = 3 : B2 (T-2F-bound holo basin, PDB 5HED; 4-state mode)
        - L in {0, 1, ..., ML-1} is the global ligand occupancy state:
            L = 0 : unbound
            L = 1 : ligand 1 bound (CRIPT)
            L = 2 : ligand 2 bound (T-2F; 4-state mode)

      Single-site transition rates follow Glauber (1963, J. Math. Phys. 4:294)
      symmetric thermal Metropolis-like logit rates:
        w(x -> y) = k_0 * 1 / (1 + exp(beta * (E(y) - E(x))))
      which satisfy detailed balance identically:
        w(x -> y) / w(y -> x) = exp(-beta * (E(y) - E(x))) = P_eq(y) / P_eq(x)
      for any symmetric prefactor k_0 > 0 (k_0 = 1.0 for residue flips,
      k_0 = k_lig for ligand flips). Because k_lig multiplies both L -> L' and
      L' -> L equally, the stationary Boltzmann distribution
        P(q, L) = exp(-beta * E(q, L)) / Z
      is strictly invariant under k_lig > 0, while accelerating ligand-binding
      equilibration relative to residue flips (verified in test P1).

   2. Multi-Basin Potts + Ligand Hamiltonian (Okazaki et al. 2006; Itoh & Sasai 2010):
        E(q, L) = sum_{i=0}^{N-1} h_res[i, q_i]
                + (1/2) * sum_{i=0}^{N-1} sum_{k in nbr(i)} W_edge[k, q_i, q_{nbr[k]}]
                - mu_lig[L]
                + sum_{i=0}^{N-1} W_lig[i, q_i, L]

      CSR Graph Symmetry Requirement:
      The neighbor list (nbr_off, nbr_idx, W_edge) stores BOTH directed edges
      (i -> j) and (j -> i) with NO self-loops (i != j), and must satisfy
        W_ji(q_j, q_i) == W_ij(q_i, q_j)
      so that the factor of 1/2 counts each undirected edge once and updates to
      neighbor j's local energy on a flip of i can read i's outgoing W_edge
      slice directly in O(deg(i) * Q) time.

      Site Sparsity Requirement:
      site_idx[0..n_site-1] must list every residue i where W_lig[i, :, :] != 0
      so that ligand flips only update affected binding-site residues.

   3. Rejection-Free BKL / Gillespie Time Advancement:
      At each step, let R = R_lig + sum_i R_res[i] be the total transition rate.
      The waiting time tau ~ Exp(R) is drawn via inverse transform:
        tau = -ln(u) / R
      Because continuous-time sampling at fixed intervals dt visits states in
      proportion to their residence times, sample averages converge to exact
      Boltzmann ensemble expectations (no waiting-time bias).

   4. Numerical Stability:
      - glauber_rate() clamps beta*dE to [-40, 40] to avoid exp() overflow.
      - Total transition rate R is recomputed from per-residue totals R_res[i] and
        R_lig on every step (O(N) additions, preventing cancellation drift in R).
      - Every 10,000 flips, recompute_all() rebuilds E_loc, E_lig, and all rates
        from scratch to eliminate accumulated floating-point drift in E_loc/E_lig.
      - Transition counts (trans_mat, trans_lig) are tallied ONLY for t >= tburn
        so burn-in relaxation does not contaminate equilibrium pathway statistics.

   Compilation (macOS / Linux):
      gcc -O3 -shared -fPIC -Wall -Wextra -o _potts.so _potts.c -lm
   ============================================================================ */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* xorshift64* uniform PRNG in (0, 1).
   Mid-point offset (+0.5)/2^53 guarantees strict positivity so log(ur()) never
   receives 0.0 and avoids 1.0 boundary artifacts in cumulative rate search. */
static inline double ur(uint64_t *state) {
    uint64_t s = *state;
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    *state = s;
    return ((s >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

/* Glauber (1963) detailed-balance flip rate: 1 / (1 + exp(beta * dE)).
   Clamped at |beta * dE| = 40 (exp(-40) ~ 4.2e-18 < double eps). */
static inline double glauber_rate(double beta, double dE) {
    double x = beta * dE;
    if (x > 40.0) return 0.0;
    if (x < -40.0) return 1.0;
    return 1.0 / (1.0 + exp(x));
}

/* Full O(N*Q + 2*E*Q) exact recomputation of:
     - E_loc[i, qi] = energy contribution of residue i if placed in state qi
                      (given current neighbors q[j] and current ligand L),
     - E_lig[l]     = total ligand-dependent energy if ligand takes state l
                      (given current residues q[:]),
     - rate_res[i, qi], R_res[i], rate_lig[l], R_lig.
   Called once at initialization and every 10,000 flips to prevent drift. */
static void recompute_all(
    int N, int Q, int ML, double beta, double k_lig,
    const int *nbr_off, const int *nbr_idx, const double *W_edge,
    const double *h_res, const double *mu_lig, const double *W_lig,
    const int *q, int L,
    double *E_loc, double *E_lig,
    double *rate_res, double *R_res, double *rate_lig, double *R_lig
) {
    int QQ = Q * Q;
    for (int i = 0; i < N; i++) {
        int a0 = nbr_off[i], a1 = nbr_off[i + 1];
        for (int qi = 0; qi < Q; qi++) {
            double e = h_res[i * Q + qi] + W_lig[(i * Q + qi) * ML + L];
            for (int k = a0; k < a1; k++) {
                int j = nbr_idx[k];
                e += W_edge[k * QQ + qi * Q + q[j]];
            }
            E_loc[i * Q + qi] = e;
        }
    }
    for (int l = 0; l < ML; l++) {
        double e = -mu_lig[l];
        for (int i = 0; i < N; i++) {
            e += W_lig[(i * Q + q[i]) * ML + l];
        }
        E_lig[l] = e;
    }
    for (int i = 0; i < N; i++) {
        double e0 = E_loc[i * Q + q[i]];
        double rs = 0.0;
        for (int qi = 0; qi < Q; qi++) {
            if (qi == q[i]) {
                rate_res[i * Q + qi] = 0.0;
            } else {
                double r = glauber_rate(beta, E_loc[i * Q + qi] - e0);
                rate_res[i * Q + qi] = r;
                rs += r;
            }
        }
        R_res[i] = rs;
    }
    double eL = E_lig[L];
    double rl = 0.0;
    for (int l = 0; l < ML; l++) {
        if (l == L) {
            rate_lig[l] = 0.0;
        } else {
            double r = k_lig * glauber_rate(beta, E_lig[l] - eL);
            rate_lig[l] = r;
            rl += r;
        }
    }
    *R_lig = rl;
}

/* Recompute the Q-1 outgoing Glauber transition rates for residue i from E_loc[i, :]. */
static inline void update_res_rates(int i, int Q, double beta, const int *q,
                                    const double *E_loc, double *rate_res, double *R_res) {
    int qi_cur = q[i];
    double e0 = E_loc[i * Q + qi_cur];
    double rs = 0.0;
    for (int qi = 0; qi < Q; qi++) {
        if (qi == qi_cur) {
            rate_res[i * Q + qi] = 0.0;
        } else {
            double r = glauber_rate(beta, E_loc[i * Q + qi] - e0);
            rate_res[i * Q + qi] = r;
            rs += r;
        }
    }
    R_res[i] = rs;
}

/* Recompute the ML-1 outgoing ligand transition rates (scaled by symmetric k_lig). */
static inline void update_lig_rates(int ML, double beta, double k_lig, int L,
                                    const double *E_lig, double *rate_lig, double *R_lig) {
    double eL = E_lig[L];
    double rl = 0.0;
    for (int l = 0; l < ML; l++) {
        if (l == L) {
            rate_lig[l] = 0.0;
        } else {
            double r = k_lig * glauber_rate(beta, E_lig[l] - eL);
            rate_lig[l] = r;
            rl += r;
        }
    }
    *R_lig = rl;
}

/* ----------------------------------------------------------------------------
   run_potts — Main BKL / Gillespie sampler accumulating equilibrium statistics.

   Parameters:
     N, Q, ML        : residue count, conformational states/residue, ligand states
     beta            : inverse temperature 1 / (k_B T)
     k_lig           : symmetric ligand flip rate multiplier (preserves Boltzmann eq.)
     nbr_off, nbr_idx, W_edge : CSR undirected graph (both directions stored)
     h_res[N*Q]      : single-residue state fields
     mu_lig[ML]      : ligand chemical potentials
     W_lig[N*Q*ML]   : residue-ligand coupling energies
     n_site, site_idx: indices of residues with non-zero W_lig[:, :, :]
     tburn, dt, nsamp: equilibration time, sample spacing, number of samples
     seed            : 64-bit PRNG seed
     target_q        : conformational state tracked in pair_out (e.g. 2 = B1)
     q[N], L_ptr     : initial state (updated in place on exit for continuation)
     cnt[ML]         : accumulated sample count per ligand state
     occ[ML*N*Q]     : marginal state occupancy counts per ligand state
     f_sum[ML*Q], f_sq[ML*Q] : 1st and 2nd moments of global basin fraction f_q
     pair_out[ML*N*N]: optional co-occurrence counts of (q_i == target_q & q_j == target_q)
                       Pass NULL to skip O(N^2) work during fast evolutionary KMC.
     trans_mat[Q*Q]  : optional post-burn-in residue transition counts q_old -> q_new
     trans_lig[ML*ML]: optional post-burn-in ligand transition counts L_old -> L_new
   ---------------------------------------------------------------------------- */
void run_potts(
    int N, int Q, int ML, double beta, double k_lig,
    const int *nbr_off, const int *nbr_idx, const double *W_edge,
    const double *h_res, const double *mu_lig, const double *W_lig,
    int n_site, const int *site_idx,
    double tburn, double dt, long nsamp, uint64_t seed, int target_q,
    int *q, int *L_ptr,
    double *cnt, double *occ, double *f_sum, double *f_sq,
    double *pair_out, double *trans_mat, double *trans_lig
) {
    /* Knuth multiplicative hash mixes small integer seeds (0, 1, 2...) before xorshift. */
    uint64_t rng = seed * 2654435761ULL + 88172645463325252ULL;
    if (rng == 0) rng = 88172645463325252ULL;
    int QQ = Q * Q;
    int L = *L_ptr;

    double *E_loc = (double *)malloc((size_t)N * Q * sizeof(double));
    double *E_lig = (double *)malloc((size_t)ML * sizeof(double));
    double *rate_res = (double *)malloc((size_t)N * Q * sizeof(double));
    double *R_res = (double *)malloc((size_t)N * sizeof(double));
    double *rate_lig = (double *)malloc((size_t)ML * sizeof(double));
    int *on_idx = (int *)malloc((size_t)N * sizeof(int));
    double *cnt_q = (double *)malloc((size_t)Q * sizeof(double));
    double R_lig = 0.0;

    recompute_all(N, Q, ML, beta, k_lig, nbr_off, nbr_idx, W_edge, h_res, mu_lig, W_lig,
                  q, L, E_loc, E_lig, rate_res, R_res, rate_lig, &R_lig);

    double t = 0.0, tn = tburn;
    long k = 0;
    long flips = 0;

    while (k < nsamp) {
        double R = R_lig;
        for (int i = 0; i < N; i++) R += R_res[i];
        if (R <= 0.0) break;

        /* Draw residence time tau ~ Exp(R) in current microstate (q, L). */
        double tau = -log(ur(&rng)) / R;

        /* Record every fixed-interval sample tn <= t + tau before executing the jump at t + tau. */
        while (t + tau >= tn && k < nsamp) {
            cnt[L] += 1.0;
            memset(cnt_q, 0, (size_t)Q * sizeof(double));
            int no = 0;
            for (int i = 0; i < N; i++) {
                int qi = q[i];
                occ[(L * N + i) * Q + qi] += 1.0;
                cnt_q[qi] += 1.0;
                if (qi == target_q) on_idx[no++] = i;
            }
            for (int qi = 0; qi < Q; qi++) {
                double fq = cnt_q[qi] / (double)N;
                f_sum[L * Q + qi] += fq;
                f_sq[L * Q + qi] += fq * fq;
            }
            if (pair_out != NULL) {
                double *PL = pair_out + (size_t)L * N * N;
                for (int a = 0; a < no; a++) {
                    int ia = on_idx[a];
                    for (int b = 0; b < no; b++) {
                        PL[(size_t)ia * N + on_idx[b]] += 1.0;
                    }
                }
            }
            k++;
            tn += dt;
        }
        if (k >= nsamp) break;
        t += tau;

        /* Select next reaction proportional to its rate (BKL two-level scan: O(N + Q)). */
        double u = ur(&rng) * R;
        if (u < R_lig) {
            /* --- Event A: Ligand flip L_old -> L_new --- */
            int L_old = L, L_new = ML - 1;
            double acc = 0.0;
            for (int l = 0; l < ML; l++) {
                acc += rate_lig[l];
                if (acc >= u) { L_new = l; break; }
            }
            if (L_new == L_old) {
                for (int l = 0; l < ML; l++) {
                    if (l != L_old) { L_new = l; break; }
                }
            }
            L = L_new;
            if (t >= tburn && trans_lig != NULL) {
                trans_lig[L_old * ML + L_new] += 1.0;
            }
            /* Only binding-site residues feel the ligand change. */
            for (int s = 0; s < n_site; s++) {
                int i = site_idx[s];
                for (int qi = 0; qi < Q; qi++) {
                    E_loc[i * Q + qi] += W_lig[(i * Q + qi) * ML + L_new] - W_lig[(i * Q + qi) * ML + L_old];
                }
                update_res_rates(i, Q, beta, q, E_loc, rate_res, R_res);
            }
            update_lig_rates(ML, beta, k_lig, L, E_lig, rate_lig, &R_lig);
        } else {
            /* --- Event B: Residue flip i_sel: q_old -> q_new --- */
            double u2 = u - R_lig;
            int i_sel = N - 1;
            double acc = 0.0;
            for (int i = 0; i < N - 1; i++) {
                acc += R_res[i];
                if (acc >= u2) { i_sel = i; break; }
            }
            double prev = 0.0;
            for (int i = 0; i < i_sel; i++) prev += R_res[i];
            double u3 = u2 - prev;
            int q_old = q[i_sel], q_new = -1;
            double accq = 0.0;
            for (int qi = 0; qi < Q; qi++) {
                accq += rate_res[i_sel * Q + qi];
                if (accq >= u3 && qi != q_old) { q_new = qi; break; }
            }
            if (q_new < 0) {
                /* Floating-point boundary fallback: pick last positive-rate state != q_old. */
                for (int qi = Q - 1; qi >= 0; qi--) {
                    if (qi != q_old && rate_res[i_sel * Q + qi] > 0.0) { q_new = qi; break; }
                }
                if (q_new < 0) q_new = (q_old + 1) % Q;
            }

            q[i_sel] = q_new;
            if (t >= tburn && trans_mat != NULL) {
                trans_mat[q_old * Q + q_new] += 1.0;
            }

            /* Incremental update of every neighbor j's local energy E_loc[j, qj].
               Uses symmetry W_{j,i}(qj, q_i) == W_{i,j}(q_i, qj) stored on edge i->j. */
            int a0 = nbr_off[i_sel], a1 = nbr_off[i_sel + 1];
            for (int k_e = a0; k_e < a1; k_e++) {
                int j = nbr_idx[k_e];
                const double *w_new = W_edge + k_e * QQ + q_new * Q;
                const double *w_old = W_edge + k_e * QQ + q_old * Q;
                for (int qj = 0; qj < Q; qj++) {
                    E_loc[j * Q + qj] += w_new[qj] - w_old[qj];
                }
                update_res_rates(j, Q, beta, q, E_loc, rate_res, R_res);
            }
            update_res_rates(i_sel, Q, beta, q, E_loc, rate_res, R_res);

            /* Update global ligand energy vector E_lig[0..ML-1] for residue i_sel's flip. */
            for (int l = 0; l < ML; l++) {
                E_lig[l] += W_lig[(i_sel * Q + q_new) * ML + l] - W_lig[(i_sel * Q + q_old) * ML + l];
            }
            update_lig_rates(ML, beta, k_lig, L, E_lig, rate_lig, &R_lig);
        }

        flips++;
        if (flips % 10000 == 0) {
            recompute_all(N, Q, ML, beta, k_lig, nbr_off, nbr_idx, W_edge, h_res, mu_lig, W_lig,
                          q, L, E_loc, E_lig, rate_res, R_res, rate_lig, &R_lig);
        }
    }

    *L_ptr = L;
    free(E_loc); free(E_lig); free(rate_res); free(R_res);
    free(rate_lig); free(on_idx); free(cnt_q);
}

/* ----------------------------------------------------------------------------
   run_potts_traj — Same BKL/Gillespie dynamics, storing full (nsamp x (N+1))
   trajectory snapshots (uint8) for explicit transition-pathway & cracking
   detection (detecting transient U spikes during global A <-> B1 switches).
   ---------------------------------------------------------------------------- */
void run_potts_traj(
    int N, int Q, int ML, double beta, double k_lig,
    const int *nbr_off, const int *nbr_idx, const double *W_edge,
    const double *h_res, const double *mu_lig, const double *W_lig,
    int n_site, const int *site_idx,
    double tburn, double dt, long nsamp, uint64_t seed,
    int *q, int *L_ptr, unsigned char *out
) {
    uint64_t rng = seed * 2654435761ULL + 88172645463325252ULL;
    if (rng == 0) rng = 88172645463325252ULL;
    int QQ = Q * Q;
    int L = *L_ptr;

    double *E_loc = (double *)malloc((size_t)N * Q * sizeof(double));
    double *E_lig = (double *)malloc((size_t)ML * sizeof(double));
    double *rate_res = (double *)malloc((size_t)N * Q * sizeof(double));
    double *R_res = (double *)malloc((size_t)N * sizeof(double));
    double *rate_lig = (double *)malloc((size_t)ML * sizeof(double));
    double R_lig = 0.0;

    recompute_all(N, Q, ML, beta, k_lig, nbr_off, nbr_idx, W_edge, h_res, mu_lig, W_lig,
                  q, L, E_loc, E_lig, rate_res, R_res, rate_lig, &R_lig);

    double t = 0.0, tn = tburn;
    long k = 0;
    long flips = 0;

    while (k < nsamp) {
        double R = R_lig;
        for (int i = 0; i < N; i++) R += R_res[i];
        if (R <= 0.0) break;

        double tau = -log(ur(&rng)) / R;
        while (t + tau >= tn && k < nsamp) {
            unsigned char *row = out + (size_t)k * (N + 1);
            for (int i = 0; i < N; i++) row[i] = (unsigned char)q[i];
            row[N] = (unsigned char)L;
            k++;
            tn += dt;
        }
        if (k >= nsamp) break;
        t += tau;

        double u = ur(&rng) * R;
        if (u < R_lig) {
            int L_old = L, L_new = ML - 1;
            double acc = 0.0;
            for (int l = 0; l < ML; l++) {
                acc += rate_lig[l];
                if (acc >= u) { L_new = l; break; }
            }
            if (L_new == L_old) {
                for (int l = 0; l < ML; l++) {
                    if (l != L_old) { L_new = l; break; }
                }
            }
            L = L_new;
            for (int s = 0; s < n_site; s++) {
                int i = site_idx[s];
                for (int qi = 0; qi < Q; qi++) {
                    E_loc[i * Q + qi] += W_lig[(i * Q + qi) * ML + L_new] - W_lig[(i * Q + qi) * ML + L_old];
                }
                update_res_rates(i, Q, beta, q, E_loc, rate_res, R_res);
            }
            update_lig_rates(ML, beta, k_lig, L, E_lig, rate_lig, &R_lig);
        } else {
            double u2 = u - R_lig;
            int i_sel = N - 1;
            double acc = 0.0;
            for (int i = 0; i < N - 1; i++) {
                acc += R_res[i];
                if (acc >= u2) { i_sel = i; break; }
            }
            double prev = 0.0;
            for (int i = 0; i < i_sel; i++) prev += R_res[i];
            double u3 = u2 - prev;
            int q_old = q[i_sel], q_new = -1;
            double accq = 0.0;
            for (int qi = 0; qi < Q; qi++) {
                accq += rate_res[i_sel * Q + qi];
                if (accq >= u3 && qi != q_old) { q_new = qi; break; }
            }
            if (q_new < 0) {
                for (int qi = Q - 1; qi >= 0; qi--) {
                    if (qi != q_old && rate_res[i_sel * Q + qi] > 0.0) { q_new = qi; break; }
                }
                if (q_new < 0) q_new = (q_old + 1) % Q;
            }

            q[i_sel] = q_new;
            int a0 = nbr_off[i_sel], a1 = nbr_off[i_sel + 1];
            for (int k_e = a0; k_e < a1; k_e++) {
                int j = nbr_idx[k_e];
                const double *w_new = W_edge + k_e * QQ + q_new * Q;
                const double *w_old = W_edge + k_e * QQ + q_old * Q;
                for (int qj = 0; qj < Q; qj++) {
                    E_loc[j * Q + qj] += w_new[qj] - w_old[qj];
                }
                update_res_rates(j, Q, beta, q, E_loc, rate_res, R_res);
            }
            update_res_rates(i_sel, Q, beta, q, E_loc, rate_res, R_res);

            for (int l = 0; l < ML; l++) {
                E_lig[l] += W_lig[(i_sel * Q + q_new) * ML + l] - W_lig[(i_sel * Q + q_old) * ML + l];
            }
            update_lig_rates(ML, beta, k_lig, L, E_lig, rate_lig, &R_lig);
        }

        flips++;
        if (flips % 10000 == 0) {
            recompute_all(N, Q, ML, beta, k_lig, nbr_off, nbr_idx, W_edge, h_res, mu_lig, W_lig,
                          q, L, E_loc, E_lig, rate_res, R_res, rate_lig, &R_lig);
        }
    }

    *L_ptr = L;
    free(E_loc); free(E_lig); free(rate_res); free(R_res);
    free(rate_lig);
}
