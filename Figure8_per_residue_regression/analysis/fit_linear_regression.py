"""Per-domain linear regression of experimental ddG on per-residue structural descriptors
(dRSA, dHB, dSS, dLDDT) across Free MuMi, AF2 (step3 & step4a), and Constrained MuMi (min1 & min2).

Exact per-domain model (matching benchmark_64/mumi/analysis/fit_perres_domain.py & regstats.py):
  ddG = sum_k [a_k dRSA_k + b_k dHB_k + c_k dSS_k + d_k dLDDT_k] + e

Evaluations for each dataset (64 domains, 65,887 single mutants):
  1. Model 1 (global 2-descriptor linear regression): dSASA_total + dHB_total
  2. Summed 4-descriptor linear regression (5 params/domain): sum_k dRSA_k + ... + sum_k dLDDT_k
  3. Per-residue 4N linear regression (all residues):
       - In-sample linear regression (OLS, with R^2, adjusted R^2, F-test)
       - 5-fold CV linear regression (L2-regularised inside each training fold)
  4. Per-residue 4N linear regression (mutated site excluded):
       - In-sample linear regression (OLS)
       - 5-fold CV linear regression
  5. Per-residue 3N heavy-atom subset (dRSA, dSS, dLDDT; no dHB) & single-descriptor ablations
  6. Distance-shell linear regression (leave-one-domain-out, 32 shared weights)
  7. Controls: position-only linear regression (one-hot) and site-excluded + position one-hot

Usage:
  python fit_linear_regression.py [--datasets free_mumi af2_step3 af2_step4a ...] [--out-dir .]
"""
import argparse
import glob
import os
import time
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import f as fdist, pearsonr
from sklearn.linear_model import LinearRegression, RidgeCV
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
EXP_CSV = os.path.join(ROOT, "fold", "test_data", "physics_step2_mutants.csv")
FREE_MUMI_NPZ = os.path.join(ROOT, "benchmark_64", "mumi", "analysis", "per_residue")
FREE_MUMI_STRUCT = os.path.join(ROOT, "benchmark_64", "mumi", "analysis", "mumi_struct_all.csv")
CTS_ROOT = os.path.join(
    ROOT, "contact_to_structure", "contact_to_structure_mumi", "full_mumi_k200", "per_residue_regression"
)

DATASET_DIRS = {
    "free_mumi": ("Free MuMi", FREE_MUMI_NPZ),
    "af2_step3": ("AF2 (step3)", os.path.join(HERE, "per_residue_step3")),
    "af2_step4a": ("AF2 (step4a)", os.path.join(HERE, "per_residue_step4a")),
    "mumi_min1_step3": ("Constrained MuMi min1 (step3)", os.path.join(CTS_ROOT, "per_residue_min1_step3")),
    "mumi_min1_step4a": ("Constrained MuMi min1 (step4a)", os.path.join(CTS_ROOT, "per_residue_min1_step4a")),
    "mumi_min2_step3": ("Constrained MuMi min2 (step3)", os.path.join(CTS_ROOT, "per_residue_min2_step3")),
    "mumi_min2_step4a": ("Constrained MuMi min2 (step4a)", os.path.join(CTS_ROOT, "per_residue_min2_step4a")),
}

DESC_KEYS = ["dRSA", "dHB", "dSS", "dLDDT"]
ALPHAS = np.logspace(-2, 5, 15)


def ols_stats(X, y):
    """Ordinary least squares linear regression (in-sample), matching regstats.py."""
    keep = X.std(axis=0) > 0
    Xk = X[:, keep]
    A = np.c_[Xk, np.ones(len(y))]
    w = np.linalg.lstsq(A, y, rcond=None)[0]
    pred = A @ w
    ss_res = ((y - pred) ** 2).sum()
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    n = len(y)
    p = int(np.linalg.matrix_rank(A) - 1)
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / (n - p - 1) if n > p + 1 else np.nan
    F = (r2 / p) / ((1.0 - r2) / (n - p - 1)) if (p > 0 and n > p + 1 and r2 < 1.0) else np.nan
    fp = float(fdist.sf(F, p, n - p - 1)) if np.isfinite(F) else np.nan
    r = float(pearsonr(pred, y)[0]) if np.std(pred) > 0 else 0.0
    mae = float(np.abs(pred - y).mean())
    return pred, r, float(r2), float(adj_r2), fp, p, mae


def cv_linear(X, y):
    """5-fold cross-validated linear regression with internal L2 regularisation (matching fit_perres.py)."""
    pred = np.zeros(len(y), dtype=float)
    kf = KFold(5, shuffle=True, random_state=0)
    for tr, te in kf.split(X):
        Xtr, Xte = X[tr], X[te]
        keep = Xtr.std(axis=0) > 1e-12
        if not np.any(keep):
            pred[te] = y[tr].mean()
            continue
        Xtr_k, Xte_k = Xtr[:, keep], Xte[:, keep]
        try:
            mdl = make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS)).fit(Xtr_k, y[tr])
        except np.linalg.LinAlgError:
            mdl = make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS, gcv_mode="eigen")).fit(Xtr_k, y[tr])
        pred[te] = mdl.predict(Xte_k)
    r = float(pearsonr(pred, y)[0]) if np.std(pred) > 0 else 0.0
    mae = float(np.abs(pred - y).mean())
    return pred, r, mae


def _eval_one_domain(task):
    f, key, label, subP_dict, free_m1_dict = task
    did = os.path.basename(f)[:-4]
    z = np.load(f)
    idx_pairs = list(zip(z["res"], z["mut"]))
    y = np.array([subP_dict[p] for p in idx_pairs], dtype=float)
    n, N = z["dRSA"].shape
    site = np.zeros((n, N), dtype=bool)
    site[np.arange(n), z["res"]] = True

    if "dsasa_total" in z and "dhb_total" in z:
        X_m1 = np.column_stack([z["dsasa_total"].astype(float), z["dhb_total"].astype(float)])
    elif free_m1_dict is not None:
        X_m1 = np.array([free_m1_dict[p] for p in idx_pairs], dtype=float)
    else:
        X_m1 = None

    X_sum = np.column_stack([z[k].astype(float).sum(axis=1) for k in DESC_KEYS])
    X_all = np.hstack([z[k].astype(float) for k in DESC_KEYS])
    X_nosite = np.hstack([np.where(site, 0.0, z[k].astype(float)) for k in DESC_KEYS])
    X_3desc = np.hstack([z[k].astype(float) for k in ["dRSA", "dSS", "dLDDT"]])
    X_3desc_nosite = np.hstack([np.where(site, 0.0, z[k].astype(float)) for k in ["dRSA", "dSS", "dLDDT"]])
    oh = site.astype(float)

    dom_rows = []
    if X_m1 is not None:
        _, r_in, r2, adj_r2, fp, p, mae_in = ols_stats(X_m1, y)
        _, r_cv, mae_cv = cv_linear(X_m1, y)
        dom_rows.append(dict(dataset=key, label=label, model="Model 1: global dSASA + dHB",
                             DMS_id=did, n=n, slopes=p, r_insample=r_in, R2=r2, adj_R2=adj_r2,
                             F_p=fp, mae_insample=mae_in, r_cv=r_cv, mae_cv=mae_cv))

    _, r_in, r2, adj_r2, fp, p, mae_in = ols_stats(X_sum, y)
    _, r_cv, mae_cv = cv_linear(X_sum, y)
    dom_rows.append(dict(dataset=key, label=label, model="Summed 4 descriptors (4 slopes)",
                         DMS_id=did, n=n, slopes=p, r_insample=r_in, R2=r2, adj_R2=adj_r2,
                         F_p=fp, mae_insample=mae_in, r_cv=r_cv, mae_cv=mae_cv))

    pin_all, r_in, r2, adj_r2, fp, p, mae_in = ols_stats(X_all, y)
    pcv_all, r_cv, mae_cv = cv_linear(X_all, y)
    dom_rows.append(dict(dataset=key, label=label, model="Per-residue 4N: all residues",
                         DMS_id=did, n=n, slopes=p, r_insample=r_in, R2=r2, adj_R2=adj_r2,
                         F_p=fp, mae_insample=mae_in, r_cv=r_cv, mae_cv=mae_cv))
    pred_all = pd.DataFrame(dict(DMS_id=did, res=z["res"], mut=z["mut"], y=y, pred_insample=pin_all, pred_cv=pcv_all))

    pin_ns, r_in, r2, adj_r2, fp, p, mae_in = ols_stats(X_nosite, y)
    pcv_ns, r_cv, mae_cv = cv_linear(X_nosite, y)
    dom_rows.append(dict(dataset=key, label=label, model="Per-residue 4N: site excluded",
                         DMS_id=did, n=n, slopes=p, r_insample=r_in, R2=r2, adj_R2=adj_r2,
                         F_p=fp, mae_insample=mae_in, r_cv=r_cv, mae_cv=mae_cv))
    pred_ns = pd.DataFrame(dict(DMS_id=did, res=z["res"], mut=z["mut"], y=y, pred_insample=pin_ns, pred_cv=pcv_ns))

    for mname, Xm in [
        ("Per-residue 3N (no dHB): all residues", X_3desc),
        ("Per-residue 3N (no dHB): site excluded", X_3desc_nosite),
        ("Control: position one-hot", oh),
        ("Per-residue 4N (all) + position one-hot", np.hstack([X_all, oh])),
        ("Per-residue 4N (site excl) + position one-hot", np.hstack([X_nosite, oh])),
    ]:
        _, r_in, r2, adj_r2, fp, p, mae_in = ols_stats(Xm, y)
        _, r_cv, mae_cv = cv_linear(Xm, y)
        dom_rows.append(dict(dataset=key, label=label, model=mname,
                             DMS_id=did, n=n, slopes=p, r_insample=r_in, R2=r2, adj_R2=adj_r2,
                             F_p=fp, mae_insample=mae_in, r_cv=r_cv, mae_cv=mae_cv))

    for dk in DESC_KEYS:
        Xd = z[dk].astype(float)
        _, r_in, r2, adj_r2, fp, p, mae_in = ols_stats(Xd, y)
        _, r_cv, mae_cv = cv_linear(Xd, y)
        dom_rows.append(dict(dataset=key, label=label, model=f"Single descriptor: {dk} (all)",
                             DMS_id=did, n=n, slopes=p, r_insample=r_in, R2=r2, adj_R2=adj_r2,
                             F_p=fp, mae_insample=mae_in, r_cv=r_cv, mae_cv=mae_cv))

    d = z["dist"][z["res"]]
    shells = [site, (d <= 6.7) & ~site, (d > 6.7) & (d <= 12.0), d > 12.0]
    feats = [np.where(s, z[k], 0.0).sum(axis=1) for k in DESC_KEYS for s in shells] + [
        np.where(s, np.abs(z[k]), 0.0).sum(axis=1) for k in DESC_KEYS for s in shells
    ]
    shell_df = pd.DataFrame(np.array(feats, dtype=float).T).assign(DMS_id=did, y=y)
    return dom_rows, pred_all, pred_ns, shell_df


def evaluate_dataset(key, label, npz_dir, P, free_struct_df, out_dir, workers=12):
    files = sorted(glob.glob(os.path.join(npz_dir, "*.npz")))
    if not files:
        print(f"[SKIP] {key}: no .npz files in {npz_dir}", flush=True)
        return [], [], None, None

    print(f"=== Evaluating {label} ({len(files)} domains, {workers} workers) ===", flush=True)
    t0 = time.time()
    tasks = []
    for f in files:
        did = os.path.basename(f)[:-4]
        subP = P[P.DMS_id == did]
        subP_dict = dict(zip(zip(subP["res"], subP["mut"]), subP["y"]))
        free_m1_dict = None
        if key == "free_mumi" and free_struct_df is not None:
            g = free_struct_df[free_struct_df.DMS_id == did]
            free_m1_dict = dict(zip(
                zip(g["res"], g["mut"]),
                zip(g["dsasa_total"], g["hb_total_mut"] - g["hb_total_wt"]),
            ))
        tasks.append((f, key, label, subP_dict, free_m1_dict))

    dom_rows, pred_all_rows, pred_nosite_rows, shell_frames = [], [], [], []
    if workers <= 1:
        results = [_eval_one_domain(t) for t in tasks]
    else:
        with Pool(workers) as pool:
            results = pool.map(_eval_one_domain, tasks)
    for dr, pa, pns, sf in results:
        dom_rows.extend(dr)
        pred_all_rows.append(pa)
        pred_nosite_rows.append(pns)
        shell_frames.append(sf)

    # Leave-one-domain-out distance-shell linear regression (32 shared weights)
    if len(shell_frames) >= 2:
        B = pd.concat(shell_frames, ignore_index=True)
        cols = [c for c in B.columns if c not in ("DMS_id", "y")]
        for did in B.DMS_id.unique():
            m = (B.DMS_id == did).values
            try:
                mdl = make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS)).fit(B.loc[~m, cols].values, B.y[~m])
            except np.linalg.LinAlgError:
                mdl = make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS, gcv_mode="eigen")).fit(
                    B.loc[~m, cols].values, B.y[~m]
                )
            p_te = mdl.predict(B.loc[m, cols].values)
            r_te = float(pearsonr(p_te, B.y[m])[0]) if np.std(p_te) > 0 else 0.0
            mae_te = float(np.abs(p_te - B.y[m]).mean())
            dom_rows.append(dict(dataset=key, label=label, model="Distance shells (LODO, 32 weights)",
                                 DMS_id=did, n=int(m.sum()), slopes=32, r_insample=np.nan, R2=np.nan,
                                 adj_R2=np.nan, F_p=np.nan, mae_insample=np.nan, r_cv=r_te, mae_cv=mae_te))

    df_all = pd.concat(pred_all_rows, ignore_index=True)
    df_ns = pd.concat(pred_nosite_rows, ignore_index=True)
    df_all.to_csv(os.path.join(out_dir, f"predictions_{key}_all.csv"), index=False)
    df_ns.to_csv(os.path.join(out_dir, f"predictions_{key}_nosite.csv"), index=False)

    # Summarise this dataset
    dom_df = pd.DataFrame(dom_rows)
    sum_rows = []
    for mname, g in dom_df.groupby("model", sort=False):
        r_in_med = g["r_insample"].median()
        r_in_sd = g["r_insample"].std(ddof=0)
        r_cv_med = g["r_cv"].median()
        r_cv_sd = g["r_cv"].std(ddof=0)
        sum_rows.append(dict(
            dataset=key,
            label=label,
            model=mname,
            n_domains=len(g),
            slopes_med=g["slopes"].median(),
            r_insample_med=r_in_med,
            r_insample_sd=r_in_sd,
            r_insample_min=g["r_insample"].min(),
            r_insample_max=g["r_insample"].max(),
            R2_med=g["R2"].median(),
            adj_R2_med=g["adj_R2"].median(),
            mae_insample_med=g["mae_insample"].median(),
            r_cv_med=r_cv_med,
            r_cv_sd=r_cv_sd,
            r_cv_min=g["r_cv"].min(),
            r_cv_max=g["r_cv"].max(),
            mae_cv_med=g["mae_cv"].median(),
        ))
        print(
            f"  {mname:46s} | in-sample r={r_in_med:.3f}+-{r_in_sd:.3f} (adjR2={g['adj_R2'].median():.3f}) "
            f"| 5-fold CV r={r_cv_med:.3f}+-{r_cv_sd:.3f}",
            flush=True,
        )
    print(f"  Finished {label} in {time.time() - t0:.1f}s\n", flush=True)
    return dom_rows, sum_rows, df_all, df_ns


def plot_domain_grid(pred_df, title, col, out_png, color="#257de0"):
    INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
    plt.rcParams.update({
        "font.size": 7, "axes.edgecolor": GRID, "axes.linewidth": 0.6,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 2,
        "ytick.major.size": 2, "axes.labelcolor": INK2,
    })
    scores = {}
    for did, g in pred_df.groupby("DMS_id"):
        r_in = pearsonr(g["pred_insample"], g["y"])[0]
        r_cv = pearsonr(g["pred_cv"], g["y"])[0]
        scores[did] = (r_in, r_cv)
    sort_idx = 0 if col == "pred_insample" else 1
    doms = sorted(scores, key=lambda d: -scores[d][sort_idx])

    fig, axs = plt.subplots(8, 8, figsize=(16, 17), constrained_layout=True)
    for ax, did in zip(axs.flat, doms):
        g = pred_df[pred_df.DMS_id == did]
        ax.scatter(g["y"], g[col], s=3, c=color, lw=0, alpha=0.55, rasterized=True)
        ax.set_title(f"{did.split('_')[0]} {did[-4:]}", fontsize=7.5, color=INK, pad=2)
        ax.text(0.03, 0.97, f"in-sample r = {scores[did][0]:.2f}", transform=ax.transAxes, va="top",
                fontsize=6.3, color=INK if col == "pred_insample" else INK2)
        ax.text(0.03, 0.85, f"5-fold CV r = {scores[did][1]:.2f}", transform=ax.transAxes, va="top",
                fontsize=6.3, color=INK if col == "pred_cv" else INK2)
        lo = min(g["y"].min(), g[col].min())
        hi = max(g["y"].max(), g[col].max())
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.6, ls="--", zorder=0)
        ax.grid(color=GRID, lw=0.4)
        ax.set_axisbelow(True)
    for ax in axs[-1]:
        ax.set_xlabel("Experimental ΔΔG (kcal/mol)")
    for ax in axs[:, 0]:
        ylabel = "Linear regression fit (kcal/mol)" if col == "pred_insample" else "Linear regression, 5-fold CV (kcal/mol)"
        ax.set_ylabel(ylabel)
    med_in = np.median([v[0] for v in scores.values()])
    med_cv = np.median([v[1] for v in scores.values()])
    fig.suptitle(
        f"{title}\nMedian within-domain Pearson r: in-sample = {med_in:.3f} | 5-fold CV = {med_cv:.3f}  (dashed = y = x)",
        fontsize=11, color=INK,
    )
    fig.savefig(out_png, dpi=110)
    plt.close(fig)


def plot_summary_comparison(dom_df, sum_df, out_png):
    INK, INK2, GRID = "#191919", "#555555", "#e5e5e5"
    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": "#cccccc", "axes.linewidth": 0.8,
        "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK,
    })
    ds_order = [k for k in DATASET_DIRS if k in dom_df["dataset"].unique()]
    palette = {
        "free_mumi": "#7b8fa1",
        "af2_step3": "#e8985e",
        "af2_step4a": "#d95f3e",
        "mumi_min1_step3": "#6aa8d6",
        "mumi_min1_step4a": "#257de0",
        "mumi_min2_step3": "#7ac29a",
        "mumi_min2_step4a": "#2c9966",
    }

    fig, axs = plt.subplots(1, 3, figsize=(18.5, 5.8), constrained_layout=True)

    # Panel A: Grouped bar chart of median r (in-sample & 5-fold CV) for main models
    ax = axs[0]
    models_a = [
        ("Per-residue 4N: all residues", "r_insample_med", "r_insample_sd", "4N All (in-sample)"),
        ("Per-residue 4N: site excluded", "r_insample_med", "r_insample_sd", "4N No-site (in-sample)"),
        ("Per-residue 4N: all residues", "r_cv_med", "r_cv_sd", "4N All (5-fold CV)"),
        ("Per-residue 4N: site excluded", "r_cv_med", "r_cv_sd", "4N No-site (5-fold CV)"),
        ("Distance shells (LODO, 32 weights)", "r_cv_med", "r_cv_sd", "Dist. shells (LODO)"),
    ]
    x = np.arange(len(models_a))
    w = 0.82 / max(len(ds_order), 1)
    for j, dk in enumerate(ds_order):
        sub = sum_df[sum_df.dataset == dk].set_index("model")
        vals = [sub.loc[m, col] if m in sub.index else np.nan for m, col, _, _ in models_a]
        errs = [sub.loc[m, scol] if m in sub.index else 0.0 for m, _, scol, _ in models_a]
        off = (j - (len(ds_order) - 1) / 2.0) * w
        bars = ax.bar(x + off, vals, width=w * 0.90, yerr=errs, capsize=2.0,
                      color=palette.get(dk, "#444444"), edgecolor="white", lw=0.5,
                      error_kw=dict(ecolor="#444444", lw=0.7), label=DATASET_DIRS[dk][0])
        for bx, val, err in zip(bars, vals, errs):
            if np.isfinite(val):
                y_txt = val + (err if np.isfinite(err) else 0.0) + 0.012
                ax.text(bx.get_x() + bx.get_width() / 2, y_txt, f"{val:.2f}",
                        ha="center", va="bottom", fontsize=6.2 if len(ds_order) > 3 else 6.8,
                        color=INK, rotation=90 if len(ds_order) > 3 else 0)
    # Reference lines for position-only control
    pos_row = sum_df[(sum_df.dataset == ds_order[0]) & (sum_df.model == "Control: position one-hot")]
    if len(pos_row):
        ax.axhline(pos_row["r_insample_med"].iloc[0], color="#444444", ls=":", lw=1.0, label="Position-only (in-sample)")
        ax.axhline(pos_row["r_cv_med"].iloc[0], color="#888888", ls="--", lw=1.0, label="Position-only (5-fold CV)")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, _, _, lbl in models_a], rotation=20, ha="right", fontsize=8)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Median within-domain Pearson r")
    ax.set_title("A. Per-domain linear regression across methods", fontsize=10, fontweight="bold", color=INK)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, loc="lower right", ncol=1)

    # Panel B: Per-domain sorted curve (5-fold CV, 4N all residues)
    ax = axs[1]
    ref_ds = "af2_step4a" if "af2_step4a" in ds_order else ds_order[-1]
    ref_sub = dom_df[(dom_df.dataset == ref_ds) & (dom_df.model == "Per-residue 4N: all residues")].sort_values("r_cv")
    dom_order = list(ref_sub["DMS_id"])
    xx = np.arange(len(dom_order))
    plot_b_keys = [k for k in ["free_mumi", "af2_step4a", "mumi_min1_step4a", "mumi_min2_step4a"] if k in ds_order]
    if len(plot_b_keys) < 2:
        plot_b_keys = ds_order
    for dk in plot_b_keys:
        s = dom_df[(dom_df.dataset == dk) & (dom_df.model == "Per-residue 4N: all residues")].set_index("DMS_id").loc[dom_order]
        ax.plot(xx, s["r_cv"].values, "o-", ms=3, lw=1.3, color=palette.get(dk, "#444444"),
                label=f"{DATASET_DIRS[dk][0]} (CV med {s['r_cv'].median():.3f})")
        ax.plot(xx, s["r_insample"].values, "--", lw=1.0, alpha=0.55, color=palette.get(dk, "#444444"))
    ax.set_xlabel("Domain (64 domains sorted by AF2 step4a CV r)")
    ax.set_ylabel("Within-domain Pearson r")
    ax.set_ylim(0, 1.05)
    ax.set_title("B. Per-domain 4N all-residue r (solid: CV, dashed: in-sample)", fontsize=10, fontweight="bold", color=INK)
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(fontsize=7.5, frameon=True, facecolor="white", loc="lower right")

    # Panel C: Single-descriptor ablation (5-fold CV)
    ax = axs[2]
    abl_models = [
        ("Single descriptor: dRSA (all)", "ΔRSA"),
        ("Single descriptor: dHB (all)", "ΔHB"),
        ("Single descriptor: dSS (all)", "ΔSS"),
        ("Single descriptor: dLDDT (all)", "ΔlDDT"),
        ("Per-residue 3N (no dHB): all residues", "3N (no ΔHB)"),
        ("Per-residue 4N: all residues", "4N (all)"),
        ("Per-residue 4N (all) + position one-hot", "4N + Pos"),
    ]
    x2 = np.arange(len(abl_models))
    for j, dk in enumerate(ds_order):
        sub = sum_df[sum_df.dataset == dk].set_index("model")
        vals = [sub.loc[m, "r_cv_med"] if m in sub.index else np.nan for m, _ in abl_models]
        off = (j - (len(ds_order) - 1) / 2.0) * w
        ax.bar(x2 + off, vals, width=w * 0.92, color=palette.get(dk, "#444444"),
               edgecolor="white", lw=0.6, label=DATASET_DIRS[dk][0])
    if len(pos_row):
        ax.axhline(pos_row["r_cv_med"].iloc[0], color="#888888", ls="--", lw=1.0, label="Position-only CV")
    ax.set_xticks(x2)
    ax.set_xticklabels([lbl for _, lbl in abl_models], rotation=22, ha="right", fontsize=8)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("Median within-domain 5-fold CV r")
    ax.set_title("C. Descriptor ablation (5-fold CV linear regression)", fontsize=10, fontweight="bold", color=INK)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(fontsize=7.5, frameon=True, facecolor="white", loc="upper left")

    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=list(DATASET_DIRS.keys()))
    ap.add_argument("--out-dir", default=HERE)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--reuse-dir", default=None)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    P = pd.read_csv(EXP_CSV)
    free_struct_df = pd.read_csv(FREE_MUMI_STRUCT) if os.path.exists(FREE_MUMI_STRUCT) else None

    reuse_dom = reuse_sum = None
    if args.reuse_dir:
        p_d = os.path.join(args.reuse_dir, "per_domain_linear_regression.csv")
        p_s = os.path.join(args.reuse_dir, "summary_linear_regression.csv")
        if os.path.exists(p_d) and os.path.exists(p_s):
            reuse_dom = pd.read_csv(p_d)
            reuse_sum = pd.read_csv(p_s)

    all_dom, all_sum = [], []
    preds = {}
    for dk in args.datasets:
        if dk not in DATASET_DIRS:
            raise SystemExit(f"Unknown dataset key: {dk}")
        label, npz_dir = DATASET_DIRS[dk]
        if reuse_dom is not None and dk in set(reuse_dom["dataset"]):
            print(f"[REUSE] {label} from {args.reuse_dir}", flush=True)
            all_dom.extend(reuse_dom[reuse_dom["dataset"] == dk].to_dict("records"))
            all_sum.extend(reuse_sum[reuse_sum["dataset"] == dk].to_dict("records"))
            continue
        drows, srows, df_all, df_ns = evaluate_dataset(
            dk, label, npz_dir, P, free_struct_df, args.out_dir, workers=args.workers
        )
        all_dom.extend(drows)
        all_sum.extend(srows)
        if df_all is not None:
            preds[dk] = (label, df_all, df_ns)

    dom_df = pd.DataFrame(all_dom)
    sum_df = pd.DataFrame(all_sum)
    dom_df.to_csv(os.path.join(args.out_dir, "per_domain_linear_regression.csv"), index=False)
    sum_df.to_csv(os.path.join(args.out_dir, "summary_linear_regression.csv"), index=False)

    plot_summary_comparison(dom_df, sum_df, os.path.join(args.out_dir, "fig_linear_reg_comparison.png"))

    color_map = {
        "af2_step3": "#e8985e",
        "af2_step4a": "#d95f3e",
        "mumi_min1_step3": "#6aa8d6",
        "mumi_min1_step4a": "#257de0",
        "mumi_min2_step3": "#7ac29a",
        "mumi_min2_step4a": "#2c9966",
    }
    for dk, (label, df_all, df_ns) in preds.items():
        if dk == "free_mumi":
            continue
        c = color_map.get(dk, "#257de0")
        plot_domain_grid(
            df_all,
            f"{label}: per-residue 4N linear regression (all residues) — in-sample fit",
            "pred_insample",
            os.path.join(args.out_dir, f"fig_{dk}_64domains_insample.png"),
            color=c,
        )
        plot_domain_grid(
            df_all,
            f"{label}: per-residue 4N linear regression (all residues) — 5-fold CV",
            "pred_cv",
            os.path.join(args.out_dir, f"fig_{dk}_64domains_cv.png"),
            color=c,
        )
        plot_domain_grid(
            df_ns,
            f"{label}: per-residue 4N linear regression (mutated site excluded) — 5-fold CV",
            "pred_cv",
            os.path.join(args.out_dir, f"fig_{dk}_nosite_64domains_cv.png"),
            color=c,
        )

    print(f"Saved tables and figures to {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
