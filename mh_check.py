"""mh_check.py — the q sampler against Python, through PyKX.

Two checks on Lab A1's model (normal returns, theta = (mu, log sigma)):
  1. Exact.          A NumPy transcription of the pseudo-code, fed the very same
                     N(0,1) and U(0,1] draws as .mc.mwgz, must reproduce the q chain
                     draw for draw.
  2. Distributional. PyMC's own Metropolis sampler, configured to match, runs on the
                     same returns; its posterior mean and sd must agree with q's within
                     4 Monte Carlo standard errors, with KS showing no detectable difference.

Run from the repository root, where mcmc.q and models.q are, after mcmcDump[]:
    python mh_check.py
Needs: pykx (licensed, so it can run q in-process), numpy, scipy, pandas, xarray, pymc, arviz.
ESS, MCSE and R-hat come from ArviZ, run the same way on both samplers' chains.
Written for ArviZ 1.x (summary with ci_prob/ci_kind); falls back to the 0.x call.

Writes, beside dump.q's output, so both sides can be charted together:
  mcmcData.txt              a "mh_check.py" section, replaced on every run
  bench/exact_diff.csv      per sweep: |q - NumPy| for each parameter
  bench/pymc_draws.csv      chain, i, source (q | pymc), mu, logsigma: after burn-in
  bench/pymc_compare.csv    per parameter: both summaries and the three tests
  bench/pymc_acf.csv        lag, autocorrelation of each parameter, q and PyMC
  bench/pymc_running.csv    running mean per chain, q and PyMC
"""
import os
import numpy as np
import pandas as pd
import pykx as kx
import xarray as xr
import pymc as pm
import arviz as az
from scipy import stats

LOG = []
def log(*a):                              # print, and keep for mcmcData.txt
    line = ' '.join(str(x) for x in a)
    print(line)
    LOG.append(line)

os.makedirs('bench', exist_ok=True)

# ---------------------------------------------------------------- q side
kx.q(r'\l mcmc.q')
kx.q(r'\l models.q')
kx.q(r'\S 42')
kx.q('r:.sim.norm[2500;0.0004;0.01]')
kx.q('sc:0.0005 0.035; th0:(0f;log 0.02); n:20000')
kx.q('m:.mc.rwm[.post.normal r;sc]')
kx.q('Z:(n;2)#.mc.nrm 2*n; U:(n;2)#1-(2*n)?1f')           # the randomness, drawn once in q
kx.q('c:.mc.mwgz[m;th0;Z;U]')

r   = kx.q('r').np()
sc  = kx.q('sc').np()
th0 = kx.q('th0').np()
Z   = kx.q('raze Z').np().reshape(-1, 2)
U   = kx.q('raze U').np().reshape(-1, 2)
th_q  = kx.q('raze c`th').np().reshape(-1, 2)
acc_q = kx.q('last c`acc').np()

# ---------------------------------------------------------------- check 1: exact
def lp_normal(th):                       # .post.normal, line for line
    z = (r - th[0]) / np.exp(th[1])
    return -len(r) * th[1] - 0.5 * np.sum(z * z)

def mwg_numpy(th0, Z, U):                # the pseudo-code, as loops
    th, lp = th0.copy(), lp_normal(th0)
    out, acc = np.empty_like(Z), np.zeros(Z.shape[1], int)
    for i in range(Z.shape[0]):          # for i = 1 to N
        for j in range(Z.shape[1]):      #   for j = 1 to k
            p = th.copy()
            p[j] = th[j] + sc[j] * Z[i, j]            # propose
            lpp = lp_normal(p)
            if np.log(U[i, j]) < lpp - lp:            # u < min(1, r), in logs
                th, lp = p, lpp
                acc[j] += 1                           # accept
        out[i] = th                                   # (reject: th unchanged)
    return out, acc

th_py, acc_py = mwg_numpy(th0, Z, U)
diff = np.abs(th_q - th_py).max()
pd.DataFrame({'i': np.arange(len(th_q)),
              'diffMu': np.abs(th_q[:, 0] - th_py[:, 0]),
              'diffLogSigma': np.abs(th_q[:, 1] - th_py[:, 1])}).to_csv('bench/exact_diff.csv', index=False)
log('\n1 · exact, same draws')
log(f'   accepted     q {acc_q}   numpy {acc_py}')
log(f'   max |q - numpy| over {th_q.size:,} values: {diff:.3e}')
exact_ok = bool((acc_q == acc_py).all() and diff < 1e-9)
log('   identical: every accept/reject decision matches' if exact_ok else '   CHAINS DIFFER')

# ---------------------------------------------------------------- check 2: PyMC
# four q chains from scattered starts, and four PyMC chains, same model, same steps
kx.q('starts:(-0.01 -3f;0.01 -3f;-0.01 -6f;0.01 -6f)')
kx.q('chs:{5000_(.mc.mwg[m;x;20000])`th} each starts')   # burn-in dropped in q
q_draws = np.array(kx.q('chs').py())                     # chains × draws × 2
starts = kx.q('starts').py()

# ---------------------------------------------------------------- diagnostics: ArviZ, same call for both
def summary(data):
    """ArviZ summary, one row per parameter: mean, sd, 94% equal-tailed interval,
    MCSE of mean and sd, bulk and tail ESS, rank-normalised split R-hat."""
    try:                                 # ArviZ 1.x
        t = az.summary(data, var_names=names, kind='all', ci_prob=0.94, ci_kind='eti', round_to='none')
    except TypeError:                    # ArviZ 0.x
        t = az.summary(data, var_names=names, kind='all', hdi_prob=0.94)
    return t.rename(columns=lambda c: 'ci_lb' if c.endswith('_lb') or c.startswith('hdi_3') else
                                      'ci_ub' if c.endswith('_ub') or c.startswith('hdi_97') else c)

names = ['mu', 'logsigma']

with pm.Model():
    mu = pm.Flat('mu')                   # flat on mu
    ls = pm.Flat('logsigma')             # flat on log sigma, i.e. p(sigma) ∝ 1/sigma
    pm.Normal('y', mu=mu, sigma=pm.math.exp(ls), observed=r)
    steps = [pm.Metropolis([mu], S=np.array([sc[0]]), tune=False),   # one parameter at a time,
             pm.Metropolis([ls], S=np.array([sc[1]]), tune=False)]   # fixed normal steps: the pseudo-code
    kw = dict(draws=15000, tune=5000, step=steps, chains=4, cores=1,
              initvals=[{'mu': s[0], 'logsigma': s[1]} for s in starts],
              random_seed=42, progressbar=False)
    try:
        idata = pm.sample(**kw, compute_convergence_checks=False)
    except TypeError:                    # newer PyMC without that option
        idata = pm.sample(**kw)

p_draws = np.stack([np.asarray(idata.posterior[v].values) for v in names], axis=-1)   # chains × draws × 2
q_ds = xr.Dataset({v: (('chain', 'draw'), q_draws[:, :, k]) for k, v in enumerate(names)})
sq = summary(q_ds)                       # q's chains, as an xarray Dataset
sp = summary(idata)                      # PyMC's own output

cols = [c for c in ['mean', 'sd', 'ci_lb', 'ci_ub', 'mcse_mean', 'mcse_sd', 'ess_bulk', 'ess_tail', 'r_hat']
        if c in sq.columns]
log('\n2 · distributional, q vs PyMC Metropolis')
log('   q\n' + sq[cols].to_string())
log('   PyMC\n' + sp[cols].to_string())

# Monte Carlo consistency: mean and sd each within TOL Monte Carlo standard errors
# (ArviZ's mcse_mean and mcse_sd) decide pass or fail. KS is reported on draws thinned
# to the effective sample size, as a description only: thinned draws are still not
# independent, and a high p means no detectable difference, not equality.
TOL = 4.0
ok, rows = True, []
n_total = q_draws.shape[0] * q_draws.shape[1]
for k, v in enumerate(names):
    z_mean = (sq.loc[v, 'mean'] - sp.loc[v, 'mean']) / np.hypot(sq.loc[v, 'mcse_mean'], sp.loc[v, 'mcse_mean'])
    z_sd = (sq.loc[v, 'sd'] - sp.loc[v, 'sd']) / np.hypot(sq.loc[v, 'mcse_sd'], sp.loc[v, 'mcse_sd'])
    thin = max(1, int(np.ceil(n_total / min(sq.loc[v, 'ess_bulk'], sp.loc[v, 'ess_bulk']))))
    a = q_draws[:, ::thin, k].ravel()
    b = p_draws[:, ::thin, k].ravel()
    ks = stats.ks_2samp(a, b).pvalue
    ratio = sq.loc[v, 'sd'] / sp.loc[v, 'sd']
    passed = bool(abs(z_mean) < TOL and abs(z_sd) < TOL)            # KS is reported, not tested: thinned draws are still not independent
    log(f'   {v:9s} mean gap = {z_mean:+.2f} MCSE   sd gap = {z_sd:+.2f} MCSE   sd ratio = {ratio:.3f}'
        f'   KS p = {ks:.2f} (every {thin}th draw, descriptive)   {"pass" if passed else "FAIL"}')
    ok &= passed
    rows.append({'param': v,
                 **{f'q_{c}': sq.loc[v, c] for c in cols},
                 **{f'pymc_{c}': sp.loc[v, c] for c in cols},
                 'meanGapMCSE': z_mean, 'sdGapMCSE': z_sd, 'sdRatio': ratio,
                 'ksThin': thin, 'ksP': ks, 'tol': TOL, 'pass': passed})
pd.DataFrame(rows).to_csv('bench/pymc_compare.csv', index=False)

# acceptance in PyMC, where the sampler reports it
try:
    acc_p = np.asarray(idata.sample_stats['accepted'].values, float)
    log(f'   acceptance   PyMC (all steps) {acc_p.mean():.3f}   q per component {acc_q / th_q.shape[0]}')
except Exception as e:
    log(f'   PyMC acceptance not reported ({e.__class__.__name__})')

# draws, autocorrelation and running means, both sides, for the charts
def frame(d, src):
    c, n, _ = d.shape
    return pd.DataFrame({'chain': np.repeat(np.arange(c), n), 'i': np.tile(np.arange(n), c),
                         'source': src, 'mu': d[..., 0].ravel(), 'logsigma': d[..., 1].ravel()})
pd.concat([frame(q_draws, 'q'), frame(p_draws, 'pymc')]).to_csv('bench/pymc_draws.csv', index=False)

def acf(x, L=100):
    x = x - x.mean()
    v = np.sum(x * x)
    return np.array([np.sum(x[k:] * x[:-k]) for k in range(1, L + 1)]) / v
acf_tab = {'lag': np.arange(1, 101)}
for k, v in enumerate(names):
    acf_tab[f'q_{v}'] = np.mean([acf(ch[:, k]) for ch in q_draws], axis=0)      # averaged over chains
    acf_tab[f'pymc_{v}'] = np.mean([acf(ch[:, k]) for ch in p_draws], axis=0)
pd.DataFrame(acf_tab).to_csv('bench/pymc_acf.csv', index=False)

def running(d):
    return np.cumsum(d, axis=1) / np.arange(1, d.shape[1] + 1)[None, :, None]
pd.concat([frame(running(q_draws), 'q'), frame(running(p_draws), 'pymc')]).to_csv('bench/pymc_running.csv', index=False)

log(f'   closed form for mu: mean {r.mean():.6f}, sd {r.std(ddof=1)/np.sqrt(len(r)):.6f}')
log(f'   consistent within Monte Carlo error: means and sds within {TOL:g} MCSE' if ok
    else '   INCONSISTENT: posteriors disagree beyond Monte Carlo error')

# ---------------------------------------------------------------- into mcmcData.txt
MARK = '\n==== mh_check.py · q vs NumPy (exact) and q vs PyMC (distributional) ====\n'
txt = open('mcmcData.txt').read() if os.path.exists('mcmcData.txt') else ''
txt = txt.split(MARK)[0]                  # replace any earlier section, keep dump.q's part
with open('mcmcData.txt', 'w') as f:
    f.write(txt + MARK + '\n'.join(LOG) + '\n')
print('\nwrote mcmcData.txt (mh_check section), bench/exact_diff.csv and bench/pymc_*.csv')
assert exact_ok and ok, 'check failed: see above'
