"""charts.py — the Measured charts in the labs, drawn from the bench/*.csv files that
chainDump[] (dump.q) and mh_check.py write. Run from the repo root, after both:

    python3 charts.py            # writes measured/A1.svg … measured/PYMC.svg

Each SVG uses the page's CSS variables (--s0, --sig, --fg, --muted, --line, --sheet), so it
follows the document's light and dark themes. Needs numpy and pandas only."""
import numpy as np, pandas as pd, math, os
B = os.environ.get("BENCH", "bench")
F = 'font-family="Schibsted Grotesk,sans-serif"'
M = 'font-family="JetBrains Mono,monospace"'
C0, C1, REF = "var(--s0)", "var(--sig)", "var(--muted)"      # two series: blue / orange (validated pair)
rd = lambda f: pd.read_csv(os.path.join(B, f))

def esc(s): return str(s).replace("&", "&amp;").replace("<", "&lt;")
def T(x, y, s, size=11, fill="var(--muted)", anchor="start", fam=F, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" {fam} font-size="{size}" fill="{fill}" {extra}>{esc(s)}</text>'

def fmt(v):
    a = abs(v)
    if a == 0: return "0"
    if a >= 1000: return f"{v:,.0f}"
    if a >= 10: return f"{v:.0f}"
    if a >= 1: return f"{v:.2f}".rstrip("0").rstrip(".")
    if a >= 0.01: return f"{v:.3f}".rstrip("0").rstrip(".")
    return f"{v:.1e}"

class Panel:
    """One plot area: scales, recessive grid, axes, title."""
    def __init__(s, x, y, w, h, xl, yl, title, xt=None, yt=None, xlab="", ylab="", logx=False, xfmt=fmt, yfmt=fmt):
        s.x, s.y, s.w, s.h, s.xl, s.yl, s.logx = x, y, w, h, xl, yl, logx
        s.o = [T(x, y - 12, title, 12, "var(--fg)", extra='font-weight="600"')]
        for v in (yt if yt is not None else np.linspace(*yl, 5)):
            yy = s.sy(v)
            s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="var(--line)" stroke-width="1"/>')
            s.o.append(T(x - 6, yy + 3.5, yfmt(v), 10, anchor="end", fam=M))
        for v in (xt if xt is not None else np.linspace(*xl, 5)):
            xx = s.sx(v)
            s.o.append(T(xx, y + h + 15, xfmt(v), 10, anchor="middle", fam=M))
        s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{y+h}" y2="{y+h}" stroke="var(--muted)" stroke-width="1"/>')
        if xlab: s.o.append(T(x + w / 2, y + h + 31, xlab, 10.5, anchor="middle"))
        if ylab: s.o.append(T(x - 44, y + h / 2, ylab, 10.5, anchor="middle", extra=f'transform="rotate(-90 {x-44} {y+h/2})"'))
    def sx(s, v):
        a, b = s.xl
        if s.logx: v, a, b = math.log10(v), math.log10(a), math.log10(b)
        return s.x + (v - a) / (b - a) * s.w
    def sy(s, v):
        a, b = s.yl
        return s.y + s.h - (min(max(v, a), b) - a) / (b - a) * s.h
    def line(s, xs, ys, col, w=2, dash="", tip=""):
        pts = " ".join(f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, ys))
        d = f' stroke-dasharray="{dash}"' if dash else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{w}" stroke-linejoin="round"{d}>{t}</polyline>')
    def hline(s, v, col=REF, lab="", dash="4 3", right=True):
        yy = s.sy(v)
        s.o.append(f'<line x1="{s.x}" x2="{s.x+s.w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(s.x + s.w - 4 if right else s.x + 4, yy - 5, lab, 10, "var(--fg)", "end" if right else "start", extra='stroke="var(--sheet)" stroke-width="3" paint-order="stroke"'))
    def vline(s, v, col=REF, lab="", dash="4 3", top=0):
        xx = s.sx(v)
        s.o.append(f'<line x1="{xx:.1f}" x2="{xx:.1f}" y1="{s.y}" y2="{s.y+s.h}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(xx + 5, s.y + 10 + top, lab, 10, "var(--fg)", extra='stroke="var(--sheet)" stroke-width="3" paint-order="stroke"'))
    def bars(s, x0s, x1s, ys, col, tips, op=1):
        for a, b, v, t in zip(x0s, x1s, ys, tips):
            X0, X1 = s.sx(a) + 1, s.sx(b) - 1                                   # 2px gap between adjacent bars
            Y = s.sy(v); H = s.y + s.h - Y
            if H <= 0: continue
            r = min(4, (X1 - X0) / 2, H)
            s.o.append(f'<path d="M{X0:.1f},{s.y+s.h:.1f} V{Y+r:.1f} Q{X0:.1f},{Y:.1f} {X0+r:.1f},{Y:.1f} H{X1-r:.1f} Q{X1:.1f},{Y:.1f} {X1:.1f},{Y+r:.1f} V{s.y+s.h:.1f}Z" fill="{col}" fill-opacity="{op}"><title>{esc(t)}</title></path>')
    def dot(s, x, y, col, tip, r=4.5):
        s.o.append(f'<circle cx="{s.sx(x):.1f}" cy="{s.sy(y):.1f}" r="{r}" fill="{col}" stroke="var(--sheet)" stroke-width="2"><title>{esc(tip)}</title></circle>')
    def svg(s): return "".join(s.o)

def legend(x, y, items):
    o, cx = [], x
    for lab, col, dash in items:
        d = f' stroke-dasharray="{dash}"' if dash else ""
        o.append(f'<line x1="{cx}" x2="{cx+18}" y1="{y-4}" y2="{y-4}" stroke="{col}" stroke-width="2.5"{d}/>')
        o.append(T(cx + 24, y, lab, 10.5, "var(--fg)"))
        cx += 34 + 6.4 * len(lab)
    return "".join(o)

def svg(W, H, aria, parts):
    return f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(aria)}">' + "".join(parts) + "</svg>"

def nice(m):
    st = next(v for v in [.01, .02, .025, .05, .1, .2, .25] if m / v <= 5)
    return list(np.arange(0, m + st * .999, st))
pct = lambda v: f"{v:.0%}" if v * 100 == round(v * 100) else f"{v:.1%}"

def hist(x, bins):
    c, e = np.histogram(x, bins=bins); return c / c.sum(), e

# ───────────────────────── A1 ─────────────────────────
def a1():
    c = rd("a1_chain.csv"); acf = rd("a1_acf.csv"); run = rd("a1_running.csv")
    n = 3000; mu = c.mu.values[:n] * 1e4
    p = Panel(70, 40, 380, 190, (0, n), (-2, 13), "μ, first 3,000 sweeps (bp/day)", xt=[0, 1000, 2000, 3000],
              xlab="sweep", yt=[0, 4, 8, 12])
    p.line(np.arange(n), mu, C0, 1, tip="μ trace")
    r = run.mu.values * 1e4
    p.line(np.arange(n), r[:n], C1, 2, tip="running mean of μ")
    p.hline(5.1366, lab="closed form 5.14")
    q = Panel(560, 40, 380, 190, (1, 40), (0, 1), "Autocorrelation", xt=[1, 10, 20, 30, 40], xlab="lag", yt=[0, .25, .5, .75, 1])
    q.line(acf.lag[:40], acf.mu[:40], C0, 2, tip="ACF μ")
    q.line(acf.lag[:40], acf.logsigma[:40], C1, 2, dash="5 3", tip="ACF log σ")
    q.o.append(T(q.sx(3) + 8, q.sy(acf.mu[2]), "μ", 10.5, "var(--fg)"))
    q.o.append(T(q.sx(6) + 8, q.sy(acf.logsigma[5]) - 2, "log σ (dashed)", 10.5, "var(--fg)"))
    return svg(960, 290, "Lab A1 measured. Left: the first 3000 sweeps of mu with its running mean settling on the closed-form 5.14 basis points. Right: autocorrelation of mu and log sigma, falling from about 0.63 at lag 1 to near zero by lag 15.",
               [p.svg(), q.svg(), legend(70, 282, [("trace", C0, ""), ("running mean", C1, "")])])

# ───────────────────────── A2 ─────────────────────────
def a2():
    t = rd("a2_tune.csv"); r = rd("a2_rhat.csv")
    p = Panel(70, 40, 380, 190, (0.07, 14), (0, 2000), "ESS of μ by step size (10,000 sweeps)", xt=list(t.step), logx=True,
              xlab="step, × the base scale", yt=[0, 500, 1000, 1500, 2000])
    xs = t.step.values
    for s_, e, a in zip(xs, t.essMu, t.accMu):
        p.bars([s_ / 1.25], [s_ * 1.25], [e], C0, [f"step ×{s_}: ESS {e:.0f}, acceptance {a:.2f}"])
        p.o.append(T(p.sx(s_), p.sy(e) - 6, f"acc {a:.2f}", 10, "var(--fg)", "middle"))
    q = Panel(560, 40, 380, 190, (50, 10000), (1, 4), "R̂ for μ as four chains lengthen", xt=list(r.n), logx=True,
              xlab="draws per chain (log scale)", yt=[1, 2, 3, 4], xfmt=lambda v: f"{v:,.0f}")
    q.line(r.n, r.rhatMu, C0, 2, tip="classical R̂, μ")
    q.line(r.n, r.splitRhatMu, C1, 2, dash="5 3", tip="split R̂, μ")
    for a, b, k in zip(r.n, r.rhatMu, r.splitRhatMu):
        q.dot(a, b, C0, f"n {a}: R̂ {b:.4f}", 3.5); q.dot(a, k, C1, f"n {a}: split R̂ {k:.4f}", 3.5)
    q.hline(1.01, lab="1.01")
    return svg(960, 290, "Lab A2 measured. Left: effective sample size of mu peaks at about 1700 for the base step, where acceptance is 0.43; both much smaller and much larger steps lose most of it. Right: classical and split R-hat for mu fall from above 2 at 50 draws to under 1.01 by a few thousand draws.",
               [p.svg(), q.svg(), legend(560, 282, [("classical R̂", C0, ""), ("split R̂", C1, "5 3")])])

# ───────────────────────── A3 ─────────────────────────
def a3():
    e = rd("a3_estimates.csv")[["plain", "weighted"]] * 1e2
    lo, hi = e.values.min(), e.values.max(); pad = (hi - lo) * .08
    p = Panel(130, 40, 680, 110, (lo - pad, hi + pad), (0, 2), "40 independent runs: estimate of E[σ] (% per day; sd in decimal return)", xlab="estimate", xfmt=lambda v: f"{v:.4f}")
    p.o = p.o[:1] + [o for o in p.o[1:] if 'text-anchor="end"' not in o]      # no y labels: rows are categorical
    for k, (col, name, c_) in enumerate([("plain", "plain", C0), ("weighted", "weighted", C1)]):
        y = 1.5 - k
        p.o.append(T(p.x - 10, p.sy(y) + 4, name, 11, "var(--fg)", "end"))
        sd = e[col].std(ddof=0)                                       # as q's dev
        for i, v in enumerate(e[col]):
            p.dot(v, y + (((i * 37) % 11) - 5) * 0.035, c_, f"run {i}: {name} {v:.5f}", 4)
        p.o.append(T(p.x + p.w + 10, p.sy(y) + 4, f"sd {sd/100:.2e}", 10, "var(--fg)", fam=M))
    return svg(960, 195, "Lab A3 measured. Forty runs, each estimating the posterior mean of sigma two ways from the same chain. The weighted estimates are visibly less spread out than the plain ones: about 7 percent lower standard deviation.", [p.svg()])

# ───────────────────────── B1 / B2 ─────────────────────────
def b1():
    d = rd("b1_draws.csv").nu.values
    h, e = hist(d, np.linspace(2.8, 5.4, 40))
    p = Panel(70, 40, 860, 180, (2.8, 5.4), (0, max(h.max() * 1.1, nice(h.max())[-1])), "Posterior of ν, the tail index (15,000 draws)", xlab="ν (degrees of freedom)",
              yt=nice(h.max()), yfmt=pct, xt=[3, 3.5, 4, 4.5, 5])
    p.bars(e[:-1], e[1:], h, C0, [f"ν {a:.2f}–{b:.2f}: {v*100:.1f}% of draws" for a, b, v in zip(e[:-1], e[1:], h)])
    p.vline(4, lab="true ν = 4")
    q = np.quantile(d, [.025, .975])
    p.o.append(T(p.x + p.w, p.y + 10, f"mean {d.mean():.2f}, 95% [{q[0]:.2f}, {q[1]:.2f}]; P(ν < 6) = {np.mean(d<6):.2f}", 10.5, "var(--fg)", "end"))
    return svg(960, 260, f"Lab B1 measured. Histogram of the posterior of nu, centred near {d.mean():.1f} with 95 percent of draws between {q[0]:.1f} and {q[1]:.1f}; the true value 4 sits inside it.", [p.svg()])

def b2():
    d = rd("b2_draws.csv").alphaAnn.values * 100
    h, e = hist(d, np.linspace(-45, 55, 50))
    p = Panel(70, 40, 860, 180, (-45, 55), (0, max(h.max() * 1.1, nice(h.max())[-1])), "Posterior of annualised α, % (15,000 draws)", xlab="α, % a year",
              yt=nice(h.max()), yfmt=pct, xt=[-40, -20, 0, 20, 40])
    mid = (e[:-1] + e[1:]) / 2
    pos = mid > 0
    p.bars(e[:-1][~pos], e[1:][~pos], h[~pos], C1, [f"α {a:.0f}% to {b:.0f}%: {v*100:.1f}%" for a, b, v in zip(e[:-1][~pos], e[1:][~pos], h[~pos])])
    p.bars(e[:-1][pos], e[1:][pos], h[pos], C0, [f"α {a:.0f}% to {b:.0f}%: {v*100:.1f}%" for a, b, v in zip(e[:-1][pos], e[1:][pos], h[pos])])
    p.vline(0)
    pp = np.mean(d > 0)
    p.o.append(T(p.sx(30), p.sy(h.max() * .8), f"α > 0: {pp:.0%} of draws", 11, "var(--fg)", "start"))
    p.o.append(T(p.sx(-30), p.sy(h.max() * .8), f"α ≤ 0: {1-pp:.0%}", 11, "var(--fg)", "end"))
    return svg(960, 260, f"Lab B2 measured. Histogram of annualised alpha, centred near {d.mean():.0f} percent a year; {pp:.0%} of draws are above zero, so the data favour a positive alpha without settling it.", [p.svg()])

# ───────────────────────── B3 · the ridge ─────────────────────────
def b3():
    d3 = rd("b3_draws.csv").iloc[::20]; d5 = rd("b5_draws.csv").iloc[::20]
    al, bl = (0.04, 0.14), (0.82, 0.96)
    p = Panel(70, 40, 380, 230, al, bl, "B3 draws, component-wise (every 20th)", xlab="a", ylab="b", xt=[.04, .06, .08, .1, .12, .14], yt=[.82, .86, .9, .94])
    for a, b in zip(d3.a, d3.b): p.o.append(f'<circle cx="{p.sx(a):.1f}" cy="{p.sy(b):.1f}" r="2.2" fill="{C1}" fill-opacity=".45"><title>a {a:.4f}, b {b:.4f}</title></circle>')
    q = Panel(560, 40, 380, 230, al, bl, "B5 draws, adaptive block (every 20th)", xlab="a", ylab="b", xt=[.04, .06, .08, .1, .12, .14], yt=[.82, .86, .9, .94])
    for a, b in zip(d5.a, d5.b): q.o.append(f'<circle cx="{q.sx(a):.1f}" cy="{q.sy(b):.1f}" r="2.2" fill="{C0}" fill-opacity=".45"><title>a {a:.4f}, b {b:.4f}</title></circle>')
    r3 = np.corrcoef(d3.a, d3.b)[0, 1]; r5 = np.corrcoef(d5.a, d5.b)[0, 1]
    p.o.append(T(p.x + p.w - 4, p.y + 12, f"cor(a, b) = {r3:.2f}", 10.5, "var(--fg)", "end"))
    q.o.append(T(q.x + q.w - 4, q.y + 12, f"cor(a, b) = {r5:.2f}", 10.5, "var(--fg)", "end"))
    p.vline(0.08, lab="true a"); p.hline(0.90, lab="true b")
    return svg(960, 320, f"Lab B3 measured: the GARCH ridge. Left, the component-wise chain's draws of a against b, correlation {r3:.2f}, clumped along a diagonal because the chain moves slowly. Right, the adaptive block chain's draws of the same posterior, spread evenly along the same ridge.", [p.svg(), q.svg()])

# ───────────────────────── B4 ─────────────────────────
def b4():
    c = rd("b4_compare.csv"); d = rd("b4_draws.csv")
    names = {"t5wide": "independence, t₅ wide", "normalNarrow": "independence, too narrow", "componentRW": "component-wise RW (B2)"}
    p = Panel(240, 40, 260, 170, (0, 13000), (0, 3), "ESS of β, 20,000 draws", xt=[0, 4000, 8000, 12000], xlab="effective sample size")
    p.o = p.o[:1] + [o for o in p.o[1:] if 'text-anchor="end"' not in o]
    for k, row in c.iterrows():
        y0 = p.sy(3 - k - .2); y1 = p.sy(3 - k - .8); X1 = p.sx(row.essBeta)
        col = C0 if row.proposal == "t5wide" else (C1 if row.proposal == "normalNarrow" else REF)
        p.o.append(f'<path d="M{p.x},{y0:.1f} H{X1-4:.1f} Q{X1:.1f},{y0:.1f} {X1:.1f},{y0+4:.1f} V{y1-4:.1f} Q{X1:.1f},{y1:.1f} {X1-4:.1f},{y1:.1f} H{p.x}Z" fill="{col}"><title>{names[row.proposal]}: ESS {row.essBeta:.0f}, acceptance {row.acc:.2f}</title></path>')
        p.o.append(T(p.x - 8, (y0 + y1) / 2 + 4, names[row.proposal], 10.5, "var(--fg)", "end"))
        p.o.append(T(X1 + 5, (y0 + y1) / 2 + 4, f"{row.essBeta:,.0f}", 10, "var(--fg)", fam=M))
    ix = d.ixNarrow.values
    starts = np.r_[0, np.flatnonzero(np.diff(ix)) + 1]; lens = np.diff(np.r_[starts, len(ix)])
    q = Panel(600, 40, 340, 170, (0, len(ix)), (0, 400), "Too narrow: how long each stick lasts", xt=[0, 5000, 10000, 15000, 20000], yt=[0, 100, 200, 300, 400], xlab="step", ylab="steps stuck")
    big = lens >= 20
    for s_, l_ in zip(starts[big], lens[big]):
        X = q.sx(s_); Y = q.sy(l_)
        q.o.append(f'<line x1="{X:.1f}" x2="{X:.1f}" y1="{q.y+q.h}" y2="{Y:.1f}" stroke="{C1}" stroke-width="2" stroke-linecap="round"><title>step {s_}: stuck {l_} steps</title></line>')
    lw = c.set_index("proposal")
    q.o.append(T(q.x + q.w, q.y + 10, f"importance ESS {lw.loc['normalNarrow','isEssPct']:.0f}% (wide: {lw.loc['t5wide','isEssPct']:.0f}%)", 10.5, "var(--fg)", "end"))
    return svg(960, 260, f"Lab B4 measured. Left: effective sample size of beta from 20000 draws — about 11800 for the wide independence proposal, 3500 for the component-wise random walk, 325 for the too-narrow independence proposal. Right: the too-narrow chain's sticks of 20 steps or more, the longest {lens.max()} steps.", [p.svg(), q.svg()])

# ───────────────────────── B5 ─────────────────────────
def b5():
    a = rd("b5_acf.csv"); acc = rd("b5_accept.csv"); v3 = rd("b3_var99.csv").var99; v5 = rd("b5_var99.csv").var99
    p = Panel(70, 40, 260, 180, (1, 100), (0, 1), "Autocorrelation of b", xt=[1, 25, 50, 75, 100], yt=[0, .25, .5, .75, 1], xlab="lag")
    p.line(a.lag, a.bB3, C1, 2, tip="B3, component-wise"); p.line(a.lag, a.b, C0, 2, tip="B5, adaptive")
    p.o.append(T(p.sx(60), p.sy(a.bB3[59]) - 7, "B3", 10.5, "var(--fg)")); p.o.append(T(p.sx(20), p.sy(a.b[19]) - 7, "B5", 10.5, "var(--fg)"))
    q = Panel(390, 40, 230, 180, (0.5, 20.5), (0, .5), "Acceptance per adaptation batch", xt=[1, 5, 10, 15, 20], yt=[0, .1, .2, .3, .4, .5], xlab="batch of 500")
    q.bars(acc.batch - .5, acc.batch + .5, acc.acc, C0, [f"batch {b}: {x:.3f}" for b, x in zip(acc.batch, acc.acc)])
    q.hline(0.234, lab="0.234")
    lo, hi = 3.3, 4.5; bins = np.linspace(lo, hi, 36)
    h3, e = hist(v3, bins); h5, _ = hist(v5, bins)
    r = Panel(680, 40, 260, 180, (lo, hi), (0, max(max(h3.max(), h5.max()) * 1.1, nice(max(h3.max(), h5.max()))[-1])), "Tomorrow's 99% VaR, %", xt=[3.4, 3.7, 4.0, 4.3], xlab="VaR, %",
              yt=nice(max(h3.max(), h5.max())), yfmt=pct)
    step = lambda h: [x for i in range(len(h)) for x in ((e[i], h[i]), (e[i + 1], h[i]))]
    for hh, col, nm in [(h3, C1, "B3"), (h5, C0, "B5")]:
        pts = step(hh); r.line([x for x, _ in pts], [y for _, y in pts], col, 2, tip=f"{nm}: 5/50/95% {np.quantile(v3 if nm=='B3' else v5,[.05,.5,.95]).round(2)}")
    return svg(960, 290, "Lab B5 measured. Left: autocorrelation of b, which stays above 0.6 at lag 50 for the component-wise chain of B3 but falls to near zero by lag 25 for the adaptive chain. Middle: acceptance per adaptation batch, starting at 0.44 and settling near 0.25. Right: the two VaR distributions overlap almost exactly.",
               [p.svg(), q.svg(), r.svg(), legend(70, 282, [("B3 component-wise", C1, ""), ("B5 adaptive", C0, "")])])

# ───────────────────────── C1 ─────────────────────────
def c1():
    c = rd("c1_chain.csv"); s = rd("c1_signs.csv")
    p = Panel(70, 40, 500, 180, (0, len(c)), (0.0095, 0.0215), "Gibbs chain for the half-spread c", xt=[0, 300, 600, 900, 1200, 1500], xlab="sweep",
              yt=[0.01, 0.0125, 0.015, 0.0175, 0.02], yfmt=lambda v: f"{v:.4f}")
    p.line(c.i, c.c, C0, 1.5, tip="c")
    p.hline(0.02, lab="true c = 0.02")
    p.vline(300, lab="burn-in", top=60)
    truth = s.truth > 0
    g = np.mean((s.pBuy > .5) == truth); t = np.mean((s.tick > 0) == truth)
    q = Panel(690, 40, 250, 180, (0, 2), (0, 1), "Trade signs right", xt=[], yt=[0, .25, .5, .75, 1], yfmt=lambda v: f"{v:.0%}")
    q.bars([0.15], [0.85], [g], C0, [f"Gibbs: {g:.1%}"]); q.bars([1.15], [1.85], [t], C1, [f"tick test: {t:.1%}"])
    q.o.append(T(q.sx(.5), q.sy(g) - 6, f"{g:.1%}", 10.5, "var(--fg)", "middle")); q.o.append(T(q.sx(1.5), q.sy(t) - 6, f"{t:.1%}", 10.5, "var(--fg)", "middle"))
    q.o.append(T(q.sx(.5), q.y + q.h + 15, "Gibbs", 10.5, "var(--fg)", "middle")); q.o.append(T(q.sx(1.5), q.y + q.h + 15, "tick test", 10.5, "var(--fg)", "middle"))
    return svg(960, 270, f"Lab C1 measured. Left: the Gibbs chain for the half-spread starts at 0.01 and settles within a few dozen sweeps on 0.0198, against a true 0.02. Right: the posterior buy probability classifies {g:.1%} of trade signs correctly, against {t:.1%} for the tick test.", [p.svg(), q.svg()])

# ───────────────────────── C2 ─────────────────────────
def c2():
    v = rd("c2_venues.csv").sort_values("n", ascending=False).reset_index(drop=True)
    k = len(v); pool = v.y.sum() / v.n.sum()
    p = Panel(190, 40, 650, 26 * k, (0, 1), (0, k), "Fill rate by venue: raw → shrunk", xt=[0, .2, .4, .6, .8, 1], xlab="fill rate", yt=[])
    p.vline(pool, lab=f"pooled {pool:.2f}")
    for i, r in v.iterrows():
        y = k - i - .5; Y = p.sy(y)
        p.o.append(T(p.x - 10, Y + 4, f"{r.venue}  n={r.n:,}", 10.5, "var(--fg)", "end", fam=M))
        p.o.append(f'<line x1="{p.sx(r.raw):.1f}" x2="{p.sx(r.post):.1f}" y1="{Y:.1f}" y2="{Y:.1f}" stroke="var(--muted)" stroke-width="1.5"/>')
        if "lo" in v.columns:
            p.o.append(f'<line x1="{p.sx(r.lo):.1f}" x2="{p.sx(r.hi):.1f}" y1="{Y:.1f}" y2="{Y:.1f}" stroke="{C0}" stroke-width="5" stroke-opacity=".25" stroke-linecap="round"><title>{r.venue} 90% band {r.lo:.3f}–{r.hi:.3f}</title></line>')
        p.dot(r.raw, y, C1, f"{r.venue} raw {r.y}/{r.n} = {r.raw:.3f}", 4)
        p.dot(r.post, y, C0, f"{r.venue} posterior {r.post:.3f}", 5)
    return svg(960, 40 + 26 * k + 70, "Lab C2 measured. Each venue's raw fill rate and its shrunk posterior estimate. Venues with thousands of orders barely move; venues with a handful, such as DARK2 at 5 orders, are pulled most of the way toward the pooled rate. Bands are approximate: a normal approximation to each venue's Beta posterior.",
               [p.svg(), legend(190, 40 + 26 * k + 62, [("raw y/n", C1, ""), ("posterior mean · approx. 90% band", C0, "")])])

# ───────────────────────── PyMC ─────────────────────────
def pymc():
    d = rd("pymc_draws.csv"); a = rd("pymc_acf.csv"); cmp_ = rd("pymc_compare.csv").set_index("param")
    q_ = d[d.source == "q"].mu.values * 1e4; m_ = d[d.source == "pymc"].mu.values * 1e4
    bins = np.linspace(-2, 12, 60); hq, e = hist(q_, bins); hm, _ = hist(m_, bins)
    p = Panel(70, 40, 400, 190, (-2, 12), (0, max(max(hq.max(), hm.max()) * 1.1, nice(max(hq.max(), hm.max()))[-1])), "Posterior of μ, bp/day: 60,000 draws each", xt=[-2, 0, 2, 4, 6, 8, 10, 12], xlab="μ, bp/day",
              yt=nice(max(hq.max(), hm.max())), yfmt=pct)
    step = lambda h: [x for i in range(len(h)) for x in ((e[i], h[i]), (e[i + 1], h[i]))]
    for hh, col, nm, dash in [(hq, C0, "q", ""), (hm, C1, "PyMC", "5 3")]:
        pts = step(hh); p.line([x for x, _ in pts], [y for _, y in pts], col, 2, dash=dash, tip=nm)
    r = cmp_.loc["mu"]
    p.o.append(T(p.x + p.w, p.y + 10, f"mean gap {r.meanGapMCSE:+.2f} MCSE · KS p {r.ksP:.2f}", 10.5, "var(--fg)", "end"))
    q = Panel(560, 40, 380, 190, (1, 40), (0, 1), "Autocorrelation of μ", xt=[1, 10, 20, 30, 40], yt=[0, .25, .5, .75, 1], xlab="lag")
    q.line(a.lag[:40], a.q_mu[:40], C0, 2, tip="q"); q.line(a.lag[:40], a.pymc_mu[:40], C1, 2, dash="5 3", tip="PyMC")
    return svg(960, 290, "The PyKX check, measured. Left: the posterior of mu from the q sampler and from PyMC's Metropolis, overlaid; the two histograms overlap closely. Right: their autocorrelations of mu are close at every lag, consistent with the two samplers mixing alike.",
               [p.svg(), q.svg(), legend(70, 282, [("q, .mc.mwg", C0, ""), ("PyMC Metropolis", C1, "5 3")])])


# ───────────────────────── D1 ─────────────────────────
def d1():
    t = rd("d1_algos.csv"); k = len(t)
    lo = min(t.raw.min(), t.q05.min()) - 1; hi = max(t.raw.max(), t.q95.max()) + 1
    p = Panel(170, 40, 600, 46 * k, (math.floor(lo), math.ceil(hi)), (0, k), "Arrival slippage by algo, bps (+ = favourable)", xlab="slippage, bps", yt=[], xt=list(range(math.floor(lo), math.ceil(hi) + 1, 3)))
    p.vline(0)
    for i, r in t.iterrows():
        y = k - i - .5; Y = p.sy(y)
        p.o.append(T(p.x - 10, Y + 4, f"{r.algo}  n={r.n}", 10.5, "var(--fg)", "end", fam=M))
        p.o.append(f'<line x1="{p.sx(r.q05):.1f}" x2="{p.sx(r.q95):.1f}" y1="{Y:.1f}" y2="{Y:.1f}" stroke="{C0}" stroke-width="6" stroke-opacity=".28" stroke-linecap="round"><title>{r.algo}: 90% band {r.q05:.2f} to {r.q95:.2f}</title></line>')
        p.dot(r.raw, y, C1, f"{r.algo}: raw mean {r.raw:.2f} bps over {r.n} parents", 4)
        p.dot(r.post, y, C0, f"{r.algo}: posterior mean {r.post:.2f} bps", 5)
        p.o.append(T(p.x + p.w + 12, Y + 4, f"P(cheapest) {r.pBest:.0%}", 10.5, "var(--fg)", fam=M))
    return svg(960, 40 + 46 * k + 70, "Lab D1 measured. For each algo, the raw average arrival slippage and the posterior mean with a 90 percent band. The algos with few parents, POV and IS, are pulled most toward the pooled mean, and their bands are widest. Each row also shows the probability that algo is the cheapest.",
               [p.svg(), legend(170, 40 + 46 * k + 62, [("raw average", C1, ""), ("posterior mean · 90% band", C0, "")])])

# ───────────────────────── D2 ─────────────────────────
def d2():
    t = rd("d2_shrunk.csv"); H = sorted(t.horizonSec.unique())
    order = t[t.horizonSec == H[0]].sort_values("n", ascending=False).sym.tolist(); k = len(order)
    parts = []
    for j, h in enumerate(H):
        d = t[t.horizonSec == h].set_index("sym").loc[order]
        lo = math.floor(min(d.ybar.min(), d.lo.min())); hi = math.ceil(max(d.ybar.max(), d.hi.max()))
        p = Panel(110 + j * 290, 40, 240, 22 * k, (lo, hi), (0, k), f"{h}s markout, bps", xlab="bps (+ = our way)", yt=[],
                  xt=list(np.linspace(lo, hi, 4).round(0)))
        p.vline(0)
        for i, (sym, r) in enumerate(d.iterrows()):
            y = k - i - .5; Y = p.sy(y)
            if j == 0: p.o.append(T(p.x - 8, Y + 4, f"{sym} {int(r.n):,}", 10, "var(--fg)", "end", fam=M))
            p.o.append(f'<line x1="{p.sx(r.lo):.1f}" x2="{p.sx(r.hi):.1f}" y1="{Y:.1f}" y2="{Y:.1f}" stroke="{C0}" stroke-width="5" stroke-opacity=".28" stroke-linecap="round"><title>{sym} {h}s: 90% band {r.lo:.2f} to {r.hi:.2f}</title></line>')
            p.dot(r.ybar, y, C1, f"{sym} {h}s: raw {r.ybar:.2f} ± {r.se:.2f} over {r.n} fills", 3.2)
            p.dot(r.post, y, C0, f"{sym} {h}s: posterior {r.post:.2f}", 4)
        parts.append(p.svg())
    parts.append(legend(110, 40 + 22 * k + 62, [("raw average", C1, ""), ("posterior mean · 90% band", C0, "")]))
    parts.append(T(950, 40 + 22 * k + 62, "each panel on its own x scale", 10, "var(--muted)", "end"))
    return svg(960, 40 + 22 * k + 72, "Lab D2 measured, each horizon on its own scale. Average markout per symbol at 1, 10 and 60 seconds, raw against the posterior mean with its 90 percent band. Busy symbols keep their own markout; symbols with a few dozen fills or fewer are pulled toward the pooled mean, and the pull grows with the horizon, where the noise is largest.", parts)

# ───────────────────────── D3 ─────────────────────────
def d3():
    pt = rd("d3_points.csv"); ln = rd("d3_lines.csv").set_index("method"); dr = rd("d3_draws.csv")
    xmax = math.ceil(pt.x.quantile(.995) / 10) * 10
    p = Panel(70, 40, 560, 260, (0, xmax), (-40, 380), "Realised cost against the impact term σ·√(Q/ADV)", xlab="x = 1e4·σ·√(Q/ADV), bps", xt=list(range(0, xmax + 1, 20)),
              ylab="cost, bps", yt=[-40, 0, 100, 200, 300])
    for x, y in zip(pt.x, pt.costBps):
        if x <= xmax:
            p.o.append(f'<circle cx="{p.sx(x):.1f}" cy="{p.sy(y):.1f}" r="2.4" fill="var(--muted)" fill-opacity="{.85 if y > 150 else .35}"><title>x {x:.1f}, cost {y:.1f}</title></circle>')
    xs = np.linspace(0, xmax, 50)
    band = np.quantile(dr.a.values[:, None] + dr.C.values[:, None] * xs[None, :], [.05, .95], axis=0)
    poly = " ".join(f"{p.sx(a):.1f},{p.sy(b):.1f}" for a, b in zip(xs, band[1])) + " " + " ".join(f"{p.sx(a):.1f},{p.sy(b):.1f}" for a, b in zip(xs[::-1], band[0][::-1]))
    p.o.append(f'<polygon points="{poly}" fill="{C0}" fill-opacity=".2"/>')
    for m, col, dash, nm in [("ols", C1, "", "least squares"), ("winsorised", REF, "5 3", "winsorised"), ("posterior", C0, "", "Student-t posterior")]:
        a, c = ln.loc[m, "a"], ln.loc[m, "C"]
        p.line([0, xmax], [a, a + c * xmax], col, 2.2, dash, tip=f"{nm}: a {a:.2f}, C {c:.3f}")
        p.o.append(T(p.sx(xmax) - 4, p.sy(a + c * xmax) + {"ols": -8, "winsorised": 16, "posterior": 16}[m], f"{nm} C={c:.2f}", 10.5, "var(--fg)", "end", extra='stroke="var(--sheet)" stroke-width="3" paint-order="stroke"'))
    x0 = 1e4 * 0.01 * math.sqrt(200000 / 4e6)
    cst = dr.a + dr.C * x0
    q = Panel(720, 40, 220, 260, (16, 30), (0, 1), "Expected cost at x₀ = 22.4", xt=[16, 20, 24, 28], xlab="bps", yt=[])
    h, e = np.histogram(cst, bins=np.linspace(16, 30, 57)); h = h / h.max()
    q.bars(e[:-1], e[1:], h * .9, C0, [f"{a:.1f}–{b:.1f} bps" for a, b in zip(e[:-1], e[1:])])
    for m, col, dash in [("ols", C1, ""), ("winsorised", REF, "5 3")]:
        v = ln.loc[m, "a"] + ln.loc[m, "C"] * x0
        if 16 <= v <= 30: q.vline(v, col, dash=dash, lab={"ols": "least squares", "winsorised": "winsorised"}[m], top={"ols": 14, "winsorised": 28}[m])
    q.vline(x0, "var(--fg)", lab="baseline", dash="2 2", top=-2)
    qq = np.quantile(cst, [.05, .5, .95])
    q.o.append(T(q.x, q.y + q.h + 46, f"90% band {qq[0]:.1f}–{qq[2]:.1f} bps", 10.5, "var(--fg)"))
    q.o.append(T(q.x, q.y + q.h + 60, "baseline: Anatomy's a = 0, C = 1", 10, "var(--muted)"))
    return svg(960, 372, f"Lab D3 measured. Realised cost against the square-root impact term for 800 orders, with 2 percent busted prints near 300 bps on high-impact orders. Least squares is pulled up to C {ln.loc['ols','C']:.2f} and winsorising barely helps; the Student-t posterior gives C {ln.loc['posterior','C']:.2f} near the true 0.8. Right: the posterior of the expected cost of Anatomy's worked example, {qq[0]:.1f} to {qq[2]:.1f} bps.",
               [p.svg(), q.svg(), legend(70, 352, [("least squares", C1, ""), ("winsorised", REF, "5 3"), ("Student-t posterior · 90% band", C0, "")])])

ALL = dict(A1=a1, A2=a2, A3=a3, B1=b1, B2=b2, B3=b3, B4=b4, B5=b5, C1=c1, C2=c2, D1=d1, D2=d2, D3=d3, PYMC=pymc)
if __name__ == "__main__":
    os.makedirs("measured", exist_ok=True)
    for k, f in ALL.items():
        p = os.path.join("measured", k + ".svg")
        open(p, "w").write(f()); print("wrote", p)
