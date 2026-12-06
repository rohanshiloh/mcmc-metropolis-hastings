if[not `mc in key `; system"l mcmc.q"];                                      / models need the .mc engine
/ models.q — the labs' posteriors and synthetic data. Needs mcmc.q loaded first.
/ Each .post function is a log posterior: data first, θ last, so lp:.post.x[data] is a projection.

/ ======================= synthetic data =======================
.sim.norm:{[n;mu;s] mu+s*.mc.nrm n}
.sim.t4:{[n;mu;s] z:.mc.nrm n; c:sum {x*x} each .mc.nrm each 4#n; mu+s*z%sqrt c%4}   / Student-t, 4 df
.sim.capm:{[n;a;b;s] rm:0.0003+0.011*.mc.nrm n; `rm`ri!(rm;a+(b*rm)+s*.mc.nrm n)}
.sim.garch:{[w;a;b;n]                                                       / % returns
  last each {[w;a;b;s;z] h:w+(a*s[1]*s[1])+b*s 0; (h;z*sqrt h)}[w;a;b]\[(w%1-a+b;0f);.mc.nrm n]}
.sim.roll:{[n;c;su]                                                         / Roll (1984): p = m + c q
  q:-1 1f n?2; m:100+sums su*.mc.nrm n; `p`q!(m+c*q;q)}
.sim.venues:{[]
  n:5000 2000 800 300 60 25 12 5;
  th:0.42 0.35 0.48 0.30 0.55 0.38 0.25 0.60;
  ([] venue:`ARCA`BATS`EDGX`IEX`MEMX`LTSE`DARK1`DARK2; n:n; y:{[n;t] sum t>n?1f}'[n;th])}

/ ======================= A · normal returns =======================
/ θ = (μ; log σ). Flat prior on μ and on log σ, i.e. p(σ) ∝ 1/σ.
.post.normal:{[r;th] z:(r-th 0)%exp th 1; (neg (count r)*th 1)-.5*z wsum z}
/ θ = (μ; σ): the same posterior on σ itself, for the Hastings lab
.post.normS:{[r;th] s:th 1; if[s<=0f; :-0w]; z:(r-th 0)%s; (neg (1+count r)*log s)-.5*z wsum z}

/ ======================= B1 · fat tails =======================
/ θ = (μ; log σ; log(ν-2)). Prior ν-2 ~ Exponential(0.1); the last term is the Jacobian of ν = 2+e^θ2.
.post.t:{[r;th] mu:th 0; s:exp th 1; v:2+exp th 2; z:(r-mu)%s;
  ll:((count r)*(.mc.lgam[.5*v+1]-.mc.lgam .5*v)-(.5*log v*.mc.pi)+log s)-(.5*v+1)*sum log 1+(z*z)%v;
  ll+(neg .1*v-2)+th 2}

/ ======================= B2 · CAPM =======================
/ θ = (α; β; log σ), daily
.post.capm:{[ri;rm;th] e:ri-th[0]+th[1]*rm; (neg (count ri)*th 2)-.5*(e wsum e)%exp 2*th 2}

/ a cheap normal approximation from least squares — the independence sampler's proposal centre and shape (Lab B4)
.capm.ols:{[ri;rm] n:count ri; X:flip (n#1f;rm); XtXi:inv flip[X] mmu X;
  b:XtXi mmu flip[X] mmu ri; e:ri-X mmu b; s2:(e wsum e)%n-2;
  S:(3;3)#0f; S[0 1;0 1]:s2*XtXi; S[2;2]:1%2*n;                      / log σ: sd ≈ 1/√(2n)
  `mu`S!(b,.5*log s2;S)}

/ ======================= B3 · GARCH(1,1) =======================
/ θ = (ω; a; b) on % returns, stationary region only
.post.gh:{[r;w;a;b] (var r),{[w;a;b;hp;rp] w+(a*rp*rp)+b*hp}[w;a;b]\[var r;-1_r]}
.post.garch:{[r;th] w:th 0; a:th 1; b:th 2;
  if[(w<=0)|(a<0)|(b<0)|1<=a+b; :-0w];
  h:.post.gh[r;w;a;b]; neg .5*sum (log h)+(r*r)%h}
/ tomorrow's 1-day 99% VaR (in %) under one draw θ — the posterior of VaR is this, over the draws
.post.var99:{[r;th] h:.post.gh[r;th 0;th 1;th 2]; rT:last r;
  2.326*sqrt th[0]+(th[1]*rT*rT)+th[2]*last h}

/ ======================= C1 · Roll's spread, by Gibbs =======================
/ p_t = m_t + c q_t,  m_t = m_(t-1) + u_t,  u ~ N(0,σ²),  q_t = ±1 (buy/sell), latent.
/ Three full conditionals: q | c,σ² (odd t then even t), c | q,σ² (normal, c>0), σ² | c,q (inverse chi-square).
.roll.qdraw:{[dp;c;s2;q;ix]
  T:count dp; qp:0f,-1_q; qn:(1_q),0f;
  a:0f,dp; b:dp,0f; mA:0f,T#1f; mB:(T#1f),0f;                  / u_t and u_(t+1) terms, masked at the ends
  uAp:a-c*1-qp; uAm:a+c*1+qp; uBp:b-c*qn-1; uBm:b-c*qn+1;        / residuals if q_t = +1 / -1
  d:((mA*(uAm*uAm)-uAp*uAp)+mB*(uBm*uBm)-uBp*uBp)%2*s2;         / log P(+1) - log P(-1)
  @[q;ix;:;-1f+2*((count ix)?1f)<(1%1+exp neg d) ix]}
.roll.step:{[dp;ix;s]
  q:.roll.qdraw[dp;s`c;s`s2]/[s`q;ix];
  dq:1_deltas q;
  vc:1%1f+(dq wsum dq)%s`s2;                                     / prior c ~ N+(0,1)
  c:.mc.tn[vc*(dq wsum dp)%s`s2;sqrt vc];
  u:dp-c*dq; s2:(u wsum u)%.mc.chi2 count dp;                    / Jeffreys prior on σ²
  `c`s2`q`qs`cs`s2s!(c;s2;q;s[`qs]+q>0;s[`cs],c;s[`s2s],s2)}
.roll.gibbs:{[p;n]
  dp:1_deltas p; i:til count p; ix:(i where 1=i mod 2;i where 0=i mod 2);
  q0:{?[x=0f;1f;x]} `float$signum deltas p;                      / start from the tick test
  n .roll.step[dp;ix]/`c`s2`q`qs`cs`s2s!(0.01;var dp;q0;(count p)#0;`float$();`float$())}
/ Roll's moment estimator, as a half-spread: sqrt(-cov(Δp_t, Δp_(t-1))) = c.
/ Roll (1984) states the full spread, 2 sqrt(-cov); this returns half of it, to compare with c.
.roll.moment:{d:1_deltas x; g:cov[1_d;neg[1]_d]; $[g<0;sqrt neg g;0n]}

/ ======================= C2 · venue fill rates, shrunk =======================
/ y_v fills from n_v child orders; θ_v ~ Beta(a,b); p(a,b) ∝ (a+b)^-2.5 (Gelman et al., BDA §5.3).
/ θ = (logit(a/(a+b)); log(a+b)); the last line is the prior times the Jacobian.
.venue.lp:{[y;n;th] m:1%1+exp neg th 0; k:exp th 1; a:m*k; b:k-a;
  ll:sum .mc.lbeta'[a+y;b+n-y]-.mc.lbeta[a;b];
  ll+(log m)+(log 1-m)-.5*th 1}
.venue.ab:{m:1%1+exp neg x 0; k:exp x 1; (m*k;k-m*k)}
/ posterior mean fill rate per venue: E[(a+y)/(a+b+n)] over the draws — no Beta sampler needed
.venue.shrink:{[v;draws] AB:.venue.ab each draws;
  th:{[y;n;ab] m:(ab[0]+y)%k:(sum ab)+n; 0f|1f&m+(sqrt m*(1-m)%k+1)*.mc.nrm count y}[v`y;v`n] each AB;  / Beta(a+y, b+n-y), normal approx
  update raw:y%n, post:avg {[y;n;ab] (ab[0]+y)%(sum ab)+n}[y;n] each AB, lo:.mc.qt[.05] each flip th, hi:.mc.qt[.95] each flip th from v}

/ ======================= D · TCA: intervals on Anatomy of a Fill's measures =======================
/ Inputs have the shape of Anatomy of a Fill's outputs: arrival[] (slipBps per parent, + = favourable),
/ .b.markout (bps per fill and horizon, + = our way), and .b.pretrade's impact term σ·√(Q/ADV).
.sim.tn:{[N;v] z:.mc.nrm N; g:(N;v)#.mc.nrm N*v; z%sqrt (sum each g*g)%v}   / Student-t, v df

/ ── D1 · arrival slippage by algo: Student-t fills, algos pooled ─────────────
/ θ = (μ0; log τ; log σ; log(ν-2); μ_1 … μ_K). y_i ~ t_ν(μ_algo(i), σ); μ_k ~ N(μ0, τ²); τ ~ half-normal(0, 10 bps).
.sim.slip:{[]
  a:`VWAP`TWAP`POV`IS; n:400 200 60 10; mu:-3 -4 -6 -1f;
  g:raze n#'til count a;
  ([] parentOrderID:til count g; algo:a g; slipBps:mu[g]+15*.sim.tn[count g;3])}
.post.slipH:{[g;y;K;th]
  mu0:th 0; tau:exp th 1; s:exp th 2; v:2+exp th 3; m:K#4_th;
  z:(y-m g)%s;
  ll:((count y)*(.mc.lgam[.5*v+1]-.mc.lgam .5*v)-(.5*log v*.mc.pi)+log s)-(.5*v+1)*sum log 1+(z*z)%v;
  e:(m-mu0)%tau;
  lpm:(neg K*th 1)-.5*e wsum e;                                     / the algos around the pool
  lpt:(th 1)-(tau*tau)%200;                                         / half-normal(0,10) on τ, with its Jacobian
  lpv:(th 3)-.1*v-2;                                                / ν-2 ~ Exponential(0.1), with its Jacobian
  ll+lpm+lpt+lpv}
/ per algo: orders, raw mean, posterior mean and 90% band of μ_k, and P(this algo is the best)
.slip.byAlgo:{[t;a;D] K:count a; M:D[;4+til K];
  raw:exec avg slipBps by algo from t;
  ([] algo:a; n:(count each group t`algo) a; raw:raw a; post:avg M;
      q05:.mc.qt[.05] each flip M; q95:.mc.qt[.95] each flip M; pBest:avg each flip M=max each M)}

/ ── D2 · markouts by symbol and horizon, shrunk ─────────────────────────────
/ Per symbol and horizon, ȳ_s ~ N(θ_s, se_s²) and θ_s ~ N(μ, τ²). θ integrated out: ȳ_s ~ N(μ, se_s² + τ²).
/ θ = (μ; log τ), uniform prior on τ (so + log τ, the Jacobian).
.sim.marks:{[]
  S:`AAPL`MSFT`AMZN`NVDA`META`GOOG`JPM`XOM`KO`F`SIRI`GME; n:3000 2500 1500 1200 800 600 300 150 60 25 10 4;
  g:raze n#'til count S; u:.mc.nrm count S;
  H:0D00:00:01 0D00:00:10 0D00:01:00; b:-0.8 -2 -3.5; t:0.6 1.2 2.5; e:4 9 18f;
  raze {[S;g;u;h;b;t;e] ([] sym:S g; horizon:(count g)#h; bps:b+(t*u g)+e*.mc.nrm count g)}[S;g;u]'[H;b;t;e]}
.mark.agg:{[m] 0!select n:count i, ybar:avg bps, se:(dev bps)%sqrt count i by horizon, sym from m}
.post.nn:{[y;se;th] mu:th 0; tau:exp th 1; v:(se*se)+tau*tau;
  (th 1)+(neg .5*sum log v)-.5*sum ((y-mu)*(y-mu))%v}
/ each symbol's θ_s: one draw from its normal conditional per (μ, τ) draw — mean, 90% band
.mark.shrink:{[a;D]
  th:{[y;se;d] tau:exp d 1; p:(1%se*se)+1%tau*tau; ((((y%se*se)+d[0]%tau*tau))%p)+(sqrt 1%p)*.mc.nrm count y}[a`ybar;a`se] each D;
  update post:avg th, lo:.mc.qt[.05] each flip th, hi:.mc.qt[.95] each flip th from a}

/ ── D3 · pre-trade cost with outliers ─────────────────────────────────────────
/ cost_i = a + C·x_i + e_i,  x_i = 1e4·σ_i·√(Q_i/ADV_i) (Anatomy's .b.pretrade with C = 1),  e ~ t_ν(0, s).
/ θ = (a; log C; log s; log(ν-2)); flat on a and C (so + log C), ν-2 ~ Exponential(0.1).
.ptc.x:{[sigma;Q;ADV] 1e4*sigma*sqrt Q%ADV}
.sim.pretrade:{[N]
  sig:0.01+0.02*N?1f; adv:1e6*exp 1.5*.mc.nrm N; q:adv*exp -4.5+.mc.nrm N;   / participation near 1%
  x:.ptc.x[sig;q;adv]; cost:2+(0.8*x)+8*.sim.tn[N;3];
  big:where x>.mc.qt[.8] x; bad:neg[floor 0.02*N]?big; cost[bad]+:300f;   / 2% busted prints, on orders in the top quintile of impact
  ([] parentOrderID:til N; sigma:sig; Q:q; ADV:adv; x:x; costBps:cost)}
.post.ptc:{[x;y;th] a:th 0; C:exp th 1; s:exp th 2; v:2+exp th 3; z:(y-a+C*x)%s;
  ll:((count y)*(.mc.lgam[.5*v+1]-.mc.lgam .5*v)-(.5*log v*.mc.pi)+log s)-(.5*v+1)*sum log 1+(z*z)%v;
  ll+(th 1)+(th 3)-.1*v-2}
.ptc.ols:{[x;y] X:flip ((count x)#1f;x); inv[flip[X] mmu X] mmu flip[X] mmu y}    / (a; C) by least squares
.ptc.winsor:{[y;lo;hi] q:.mc.qt[lo,hi] y; q[0]|q[1]&y}                            / as Anatomy's .b.winsor, at quantiles
