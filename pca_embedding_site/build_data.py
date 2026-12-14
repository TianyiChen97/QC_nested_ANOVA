"""Build the data for the interactive QC embedding pages.   Usage: python build_data.py [D=3]   ->  D=3: data_<age>.json (3D site, index.html); D=2: data2d_<age>.json (2D site, 2d/index.html)
Per age:
  electrodes = all eligible electrodes (active, >= 30 ISIs, NO thinning): empirical quantile function of log10(ISI ms) on K = 200 levels
               (distribution_gmm_wasserstein/<age>/nmin30/Q_emp_all.npy + eligible_all_meta.csv).
  PCA of the quantile functions (= classical MDS of the 2-Wasserstein distance matrix), 3 components, coordinates in log10-ms units.
  PC signs: PC1 increases with the electrode's median ISI.
  well point = mean of its electrodes' points (= embedding of the well barycenter); shown/used only for wells with >= MIN_E electrodes.
  run point  = mean of its well points (equal weight per well).
QC ellipsoids (model on well points y_ij = mu + r_i + w_ij, Cov r = S_run, Cov w = S_w; S_w includes electrode noise and spatial correlation at the actual m):
  S_w   = pooled within-run covariance of well points (runs with >= 2 wells)
  S_run = Cov(run points) - S_w * mean(1/b_i)   (eigenvalues clipped at 0)
  mu    = mean of run points,  Var(mu) = (1/a^2) sum_i (S_run + S_w / b_i)
  QC well (new well from a new run):  S_A = S_run + S_w + Var(mu)
  QC run  (new run with B_NEW wells): S_C = S_run + S_w / B_NEW + Var(mu)
  cutoff k = 95th percentile of D^2 = (y_new - mu_hat)' S_hat^-1 (y_new - mu_hat) by parametric bootstrap of the whole estimation (same design).
  ellipsoid {y : (y - mu)' S^-1 (y - mu) <= k}: axes = eigenvectors of S, semi-axes sqrt(k * eigenvalue)."""
import os, sys, json, pickle
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.environ.get('QC_DIST_DIR', os.path.join(os.path.dirname(HERE), 'distribution_gmm_wasserstein'))   # needs <age>/isis.pkl, <age>/nmin30/{Q_emp_all.npy, eligible_all_meta.csv} (not in the git repo: large)
D = int(sys.argv[1]) if len(sys.argv) > 1 else 3; MIN_E = 10; B_NEW = 6; NBOOT = 4000; LEVEL = 0.95
RUN_ORDER = ['22', '23', '24', '42', '43', '45', 'AR']           # tab10 order, same as the figures (runs sorted numerically, AR last)

def estimate(Y, run_of):
    runs = np.unique(run_of); a = len(runs)
    rm = np.vstack([Y[run_of == r].mean(0) for r in runs]); b = np.array([(run_of == r).sum() for r in runs])
    dev = [Y[run_of == r] - rm[k] for k, r in enumerate(runs) if b[k] >= 2]
    Sw = sum(d.T @ d for d in dev) / sum(len(d) - 1 for d in dev)
    Sr = np.cov(rm.T, ddof=1) - Sw * np.mean(1 / b)
    lam, V = np.linalg.eigh(Sr); Sr = (V * np.clip(lam, 0, None)) @ V.T
    mu = rm.mean(0); Vmu = sum(Sr + Sw / bi for bi in b) / a ** 2
    return mu, Sr, Sw, Vmu, rm

def posthoc_runs(Y, run_of, Sw, alpha=0.05):
    """Run i vs the mean of the other runs (H0: Sigma_run = 0).  ybar_i = mean of its b_i well points, centre = mean of the other run points.
    Under H0  Var(ybar_i - centre) = Sw * (1/b_i + sum_{l != i} 1/b_l / (a-1)^2).  Sw = pooled within-run covariance of well points, df nu = W - a.
    Hotelling: T2 = D2,  F = T2 (nu - d + 1) / (nu d) ~ F(d, nu - d + 1).  Ellipse = acceptance region at the Bonferroni level alpha/a,
    so the run point is outside its ellipse  <=>  Bonferroni-adjusted p < alpha."""
    from scipy import stats
    runs = np.unique(run_of); a = len(runs); d = Y.shape[1]
    rm = np.vstack([Y[run_of == r].mean(0) for r in runs]); b = np.array([(run_of == r).sum() for r in runs])
    nu = len(Y) - a; kB = nu * d / (nu - d + 1) * stats.f.ppf(1 - alpha / a, d, nu - d + 1); res = []
    for k in range(a):
        o = np.arange(a) != k; c = rm[o].mean(0); S = Sw * (1 / b[k] + (1 / b[o]).sum() / (a - 1) ** 2)
        D2 = float((rm[k] - c) @ np.linalg.solve(S, rm[k] - c)); p = float(stats.f.sf(D2 * (nu - d + 1) / (nu * d), d, nu - d + 1))
        res.append(dict(run=int(runs[k]), D2=round(D2, 3), p=p, p_bonf=min(1.0, p * a), ell=ellipsoid(c, S, kB)))
    ps = np.array([r['p'] for r in res]); o = np.argsort(ps); holm = np.minimum(1, np.maximum.accumulate((a - np.arange(a)) * ps[o]))
    for j, i in enumerate(o): res[i]['p_holm'] = float(holm[j])
    return dict(alpha=alpha, nu=int(nu), k=round(float(kB), 3), runs=res)

D_THIN = {'early': 100.0, 'mid': 150.0, 'late': 150.0}             # um, same thinning distances as the ANOVA (residual correlograms)
def thin_mask(meta, widx, dmin, seed=0):
    """greedy spatial thinning within each well (positions only, random order): electrodes kept are >= dmin um apart"""
    rng = np.random.default_rng(seed); keep = np.zeros(len(meta), bool); xy = meta[['px', 'py']].values
    for w in np.unique(widx):
        idx = np.where(widx == w)[0]; kept = []
        for i in idx[rng.permutation(len(idx))]:
            if not kept or np.min(np.hypot(*(xy[kept] - xy[i]).T)) >= dmin: kept.append(i)
        keep[kept] = True
    return keep

def posthoc_wells(X, widx, keep, wpts, used, wrun, wells, alpha=0.05):
    """Well j vs the mean of its sister wells in the same run (H0: wells of the run are equal).
    Well points are the all-electrode means (as displayed); their noise is Sigma_e / m_j, with m_j = number of spatially THINNED electrodes in the well
    (effective number of independent electrodes) and Sigma_e = pooled within-well covariance of the thinned electrodes (df nu = N_thin - wells).
    Var(ybar_j - centre) = Sigma_e (1/m_j + sum_{l != j} 1/m_l / (b-1)^2),  centre = mean of the other wells' points (equal weight, as the run point).
    Hotelling T2 -> F(d, nu - d + 1); Bonferroni within the run (family = its b wells); ellipse = acceptance region at alpha / b."""
    from scipy import stats
    d = X.shape[1]; kw = np.unique(widx[keep]); dev = [X[keep & (widx == w)] - X[keep & (widx == w)].mean(0) for w in kw]
    Se = sum(z.T @ z for z in dev) / (keep.sum() - len(kw)); nu = int(keep.sum() - len(kw))
    m = np.bincount(widx[keep], minlength=len(wells)); out = []
    for i in np.unique(wrun[used]):
        js = np.where(used & (wrun == i))[0]; b = len(js)
        if b < 2: continue
        kB = nu * d / (nu - d + 1) * stats.f.ppf(1 - alpha / b, d, nu - d + 1); res = []
        for j in js:
            o = js[js != j]; c = wpts[o].mean(0); S = Se * (1 / m[j] + (1 / m[o]).sum() / (b - 1) ** 2)
            D2 = float((wpts[j] - c) @ np.linalg.solve(S, wpts[j] - c)); p = float(stats.f.sf(D2 * (nu - d + 1) / (nu * d), d, nu - d + 1))
            res.append(dict(well=int(wells[j].split('_w')[1]), id=wells[j], m_thin=int(m[j]), D2=round(D2, 3), p=p, p_bonf=min(1.0, p * b), ell=ellipsoid(c, S, kB)))
        out.append(dict(run=int(i), k=round(float(kB), 3), wells=res))
    return dict(alpha=alpha, nu=nu, n_thin=int(keep.sum()), runs=out)

def boot_k(Sr, Sw, b, rng):
    a = len(b); run_of = np.repeat(np.arange(a), b); LA = np.linalg.cholesky(Sr + 1e-12 * np.eye(D)); LW = np.linalg.cholesky(Sw)
    dA, dC = [], []
    for _ in range(NBOOT):
        r = rng.standard_normal((a, D)) @ LA.T; Y = r[run_of] + rng.standard_normal((len(run_of), D)) @ LW.T
        mu, Sr_, Sw_, Vmu, _ = estimate(Y, run_of)
        rn = rng.standard_normal(D) @ LA.T
        yA = rn + rng.standard_normal(D) @ LW.T                                          # new well from a new run
        yC = rn + (rng.standard_normal((B_NEW, D)) @ LW.T).mean(0)                        # new run with B_NEW wells
        SA = Sr_ + Sw_ + Vmu; SC = Sr_ + Sw_ / B_NEW + Vmu
        dA.append((yA - mu) @ np.linalg.solve(SA, yA - mu)); dC.append((yC - mu) @ np.linalg.solve(SC, yC - mu))
    return float(np.quantile(dA, LEVEL)), float(np.quantile(dC, LEVEL))

def ellipsoid(mu, S, k):
    lam, V = np.linalg.eigh(S)
    if np.linalg.det(V) < 0: V[:, -1] *= -1                                         # right-handed basis for the rotation
    return dict(center=mu.round(5).tolist(), axes=V.T.round(5).tolist(), semi=np.sqrt(k * np.clip(lam, 0, None)).round(5).tolist(), k=round(k, 3))

for age in ['early', 'mid', 'late']:
    rng = np.random.default_rng(0)
    meta = pd.read_csv(f'{SRC}/{age}/nmin30/eligible_all_meta.csv'); Q = np.load(f'{SRC}/{age}/nmin30/Q_emp_all.npy')
    meta['run'] = meta.run.astype(str); meta['wid'] = meta.run + '_w' + meta.well.astype(str)
    Q0 = Q.mean(0); Qc = Q - Q0; K = Q.shape[1]
    lam, V = np.linalg.eigh(Qc.T @ Qc / K); o = np.argsort(lam)[::-1]; lam, V = lam[o], V[:, o]   # inner product = mean over the grid (W2^2)
    X = Qc @ V[:, :D] / np.sqrt(K)                                                       # coordinates: ||x_k - x_l|| ~ W2 distance
    med = Q[:, K // 2]
    for j in range(D):
        if np.corrcoef(X[:, j], med)[0, 1] < 0 and j == 0: X[:, j] *= -1
        elif j > 0 and X[np.argmax(np.abs(X[:, j])), j] < 0: X[:, j] *= -1
    varpct = (lam / lam.sum() * 100)[:D]
    runs = [r for r in RUN_ORDER if r in set(meta.run)]
    wells = sorted(meta.wid.unique(), key=lambda w: (runs.index(w.split('_')[0]), int(w.split('_w')[1])))
    widx = meta.wid.map({w: i for i, w in enumerate(wells)}).values
    n_e = np.bincount(widx, minlength=len(wells))
    wpts = np.vstack([X[widx == i].mean(0) for i in range(len(wells))])
    # ISI summaries (ms) for the hover box: mean ISI = average of the electrodes' mean ISIs (raw ISIs);
    # 25% / median / 75% = quantiles of the barycenter distribution (mean of the electrodes' log10 quantile functions)
    isis = pickle.load(open(f'{SRC}/{age}/isis.pkl', 'rb')); emean = np.array([float(np.mean(isis[k])) for k in meta.key])
    U = (np.arange(1, K + 1) - 0.5) / K
    def summ(Qbar, mean_isi):
        q = 10 ** np.interp([.25, .5, .75], U, Qbar); return dict(mean=round(float(mean_isi), 1), q25=round(float(q[0]), 1), med=round(float(q[1]), 1), q75=round(float(q[2]), 1))
    wQ = np.vstack([Q[widx == i].mean(0) for i in range(len(wells))]); wmean = np.array([emean[widx == i].mean() for i in range(len(wells))])
    wstat = [summ(wQ[i], wmean[i]) for i in range(len(wells))]
    # hover-box density of a barycenter: Gaussian KDE (h = 0.08 log10 units, as in the tree figures) of its quantile values Qbar(u_k), on DX (log10 ms)
    DX = np.linspace(0.3, 4.6, 87)
    def dens(Qbar): return (np.exp(-0.5 * ((DX[:, None] - Qbar[None, :]) / 0.08) ** 2).mean(1) / (0.08 * np.sqrt(2 * np.pi))).round(3).tolist()
    used = n_e >= MIN_E; wrun = np.array([runs.index(w.split('_')[0]) for w in wells])
    Y = wpts[used]; run_of = wrun[used]
    mu, Sr, Sw, Vmu, rm = estimate(Y, run_of)
    b = np.array([(run_of == i).sum() for i in np.unique(run_of)])
    kA, kC = boot_k(Sr, Sw, b, rng)
    out = dict(age=age, runs=runs, dens_x=[0.3, 4.6, 87], varpct=varpct.round(2).tolist(), min_e=MIN_E, b_new=B_NEW, level=LEVEL,
               electrodes=dict(x=X.round(4).flatten().tolist(), well=widx.tolist()),
               wells=[dict(id=w, run=int(wrun[i]), well=int(w.split('_w')[1]), n=int(n_e[i]), used=bool(used[i]), x=wpts[i].round(5).tolist(), isi=wstat[i], dens=dens(wQ[i])) for i, w in enumerate(wells)],
               run_points=[dict(run=int(i), x=rm[k].round(5).tolist(), wells=int(b[k]), n=int(n_e[used & (wrun == i)].sum()),
                                isi=summ(wQ[used & (wrun == i)].mean(0), wmean[used & (wrun == i)].mean()), dens=dens(wQ[used & (wrun == i)].mean(0))) for k, i in enumerate(np.unique(run_of))],     # run: equal weight per used well
               qc_well=ellipsoid(mu, Sr + Sw + Vmu, kA), qc_run=ellipsoid(mu, Sr + Sw / B_NEW + Vmu, kC), posthoc_run=posthoc_runs(Y, run_of, Sw),
               posthoc_well=posthoc_wells(X, widx, thin_mask(meta, widx, D_THIN[age]), wpts, used, wrun, wells))
    OUTF = f'{HERE}/data_{age}.json' if D == 3 else f'{HERE}/2d/data2d_{age}.json'; os.makedirs(os.path.dirname(OUTF), exist_ok=True)
    json.dump(out, open(OUTF, 'w'), separators=(',', ':'))
    print(f'{age}: {len(X)} electrodes, {used.sum()}/{len(wells)} wells used, {len(rm)} runs | PC var% {varpct.round(1)} | k_well {kA:.2f} k_run {kC:.2f} (chi2_D 95%: D=2 5.99, D=3 7.81)'
          f' | tr S_run {np.trace(Sr):.4f} tr S_w {np.trace(Sw):.4f} | size {os.path.getsize(OUTF)/1e3:.0f} KB')
