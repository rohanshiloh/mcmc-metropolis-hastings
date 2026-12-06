# MCMC Sampling with q/KDB+ · Chapter One: Metropolis–Hastings

Markov chain Monte Carlo in q, written to be read line by line beside its pseudo-code.
Chapter One builds component-wise Metropolis–Hastings in log space, the weighted
(waste-recycling) estimator, independence proposals and adaptive Metropolis, then
applies them to equity returns, trade prices, venue fills, and the TCA measures of Anatomy of a Fill: shortfall by algo, markouts by symbol, pre-trade cost.

**Read it:** <https://rohanshiloh.github.io/mcmc-metropolis-hastings/>

## Files

| File | What it is |
|---|---|
| `index.html` | The document: the slow introduction, the algorithm (pseudo-code ↔ q), the labs, the charts |
| `mcmc.q` | The engine, in `.mc`: samplers (`mwg`, `rw`, `ind`, `am`), estimators (`plain`, `wr`), diagnostics (`ess`, `rhat`, `rhatSplit`, `acf`) |
| `models.q` | The labs' log posteriors (`.post.*`), synthetic data (`.sim.*`), Roll's Gibbs sampler (`.roll.*`), venue shrinkage (`.venue.*`) |
| `dump.q` | Runs every lab on seed 42: `mcmcDump[]` writes `mcmcData.txt`, `chainDump[]` writes `bench/*.csv` |
| `mh_check.py` | The PyKX check: an exact match against a NumPy copy on the same draws, then q against PyMC's Metropolis, summarised with ArviZ |
| `charts.py` | Draws the labs' *Measured* charts from `bench/*.csv` into `measured/*.svg` |
| `mcmcData.txt` | The reference log of one full run (KDB-X 5.0, seed 42) |

## Run it

```
cd ~/Code/mcmc-metropolis-hastings && q
q)\l dump.q
q)mcmcDump[]          / every lab, a few minutes; writes mcmcData.txt
q)chainDump[]         / the chains behind the charts; writes bench/*.csv
q)\\
python3 mh_check.py   / ends: consistent within Monte Carlo error
python3 charts.py     / optional: redraw the charts into measured/
```

`mh_check.py` needs `pykx numpy scipy pandas pymc arviz`; `charts.py` needs `numpy pandas`.

## The labs

| Lab | Question | Sampler |
|---|---|---|
| A1 | One chain, checked against the closed form; the Hastings term made visible | component-wise MH |
| A2 | Step size, ESS, R̂ from scattered starts | component-wise MH |
| A3 | Does keeping the rejected proposals help? | block MH, weighted estimator |
| B1 | How fat are the tails? (Student-t ν) | component-wise MH |
| B2 | Is the alpha real? (CAPM) | component-wise MH |
| B3 | GARCH(1,1) and a band around tomorrow's VaR | component-wise MH |
| B4 | Independence proposals from least squares, and how they fail | independence sampler |
| B5 | Learning the GARCH ridge | adaptive Metropolis, frozen |
| C1 | The spread from the tape (Roll, 1984) | Gibbs |
| C2 | Venue fill rates, shrunk | component-wise MH, hierarchical |
| D1 | Which algo is cheaper? Arrival slippage by algo | component-wise MH, hierarchical Student-t |
| D2 | Markouts by symbol and horizon, shrunk | MH on (μ, τ), normal–normal |
| D3 | Pre-trade cost with outliers: the square-root law fitted | adaptive Metropolis, Student-t |

## Companions

- [The Order & Trade Lifecycle](https://rohanshiloh.github.io/order-trade-lifecycle/)
- [Chapter Three: Gradients](https://rohanshiloh.github.io/mcmc-gradients/)
- [Anatomy of a Fill](https://rohanshiloh.github.io/exec-tca-stack/): the TCA measures whose uncertainty Labs C1–C2 and D1–D3 put an interval around
