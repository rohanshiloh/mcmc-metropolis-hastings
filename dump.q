/ mcmc-metropolis-hastings : write every lab's output to mcmcData.txt
/ usage, in a q session started in the repo root:   \l dump.q      then   mcmcDump[]
/ It reloads mcmc.q and models.q every time (so edits are always picked up), and writes into the
/ directory q was started in, wherever the repo lives.
/ Each query is trapped, so one failure prints its error and the rest still run.
/ Every lab from A1 to D3 runs on the same seed, so two runs write the same file.
/ It takes a few minutes, most of it Lab B3 (GARCH: a scan inside every proposal).
/ Names made here start with dmp, so nothing of the labs' own is overwritten.
/ chainDump[] then writes the chains and diagnostics behind the charts to bench/*.csv;
/ python mh_check.py adds the PyMC comparison to both: a section of mcmcData.txt and bench/pymc_*.csv.

system"l mcmc.q"; system"l models.q";          / always reload: a session that loaded older copies would run stale code

DMPDIR:raze system"cd";                          / write beside the files: start q in the repo root
if[not `mcmc.q in key hsym `$DMPDIR; -1"dump: ",DMPDIR," has no mcmc.q: start q in the repo root"];

mcmcQueries:(
  ".z.P";
  "(.z.K;.z.k;.z.o)";
  "system\"S 42\"";
  / ── Lab A1: one chain, checked against the closed form
  "dmpR:.sim.norm[2500;0.0004;0.01]";
  "dmpM:.mc.rwm[.post.normal dmpR;0.0005 0.035]";
  "\\t dmpC:.mc.mwg[dmpM;(0f;log 0.02);20000]";
  "(last dmpC`acc)%count dmpC";
  ".mc.summ[`mu`sigma;{(x 0;exp x 1)} each 5000_dmpC`th]";
  "`closedMean`closedSd!(avg dmpR;dev[dmpR]%sqrt count dmpR)";
  "dmpAcf:.mc.acf[;100] each flip 5000_dmpC`th; `lag1`lag5`lag20!/:dmpAcf[;0 4 19]";
  "dmpRun:.mc.run each flip dmpC`th; last each dmpRun";
  "dmpAccW:avg each 500 cut 1_deltas dmpC`acc; `firstWindow`lastWindow`min`max!(first dmpAccW;last dmpAccW;min dmpAccW;max dmpAccW)";
  / ── Lab A1: the Hastings term, made visible on one month
  "dmpR20:.sim.norm[20;0f;0.01]";
  "dmpHs:{[h] c:.mc.mwg[.mc.lnm[.post.normS dmpR20;0.005 0.3;enlist 1;h];(0f;0.01);100000]; avg (10000_c`th)[;1]}";
  "\\t dmpHE:dmpHs each 10b";
  "`withHastings`without`gapPct!(dmpHE 0;dmpHE 1;100*1-(dmpHE 1)%dmpHE 0)";
  / ── the sampler is deterministic given its draws: the property mh_check.py relies on
  "dmpZ:(1000;2)#.mc.nrm 2000; dmpU:(1000;2)#1-2000?1f";
  "(.mc.mwgz[dmpM;(0f;log 0.02);dmpZ;dmpU]`th)~.mc.mwgz[dmpM;(0f;log 0.02);dmpZ;dmpU]`th";
  / ── Lab A2: step size, ESS, R-hat
  "dmpTune:{[f] t0:.z.p; c:.mc.mwg[.mc.rwm[.post.normal dmpR;f*0.0005 0.035];(0f;log 0.01);10000]; ms:1e-6*`long$.z.p-t0; a:(last c`acc)%count c; e:.mc.ess each flip 2000_c`th; `step`accMu`accLogSigma`essMu`essLogSigma`ms`essPerSecMu!(f;a 0;a 1;e 0;e 1;ms;1000*(e 0)%ms)}";
  "\\t dmpT:dmpTune each 0.1 0.3 1 3 10f";
  "dmpT";
  "dmpStarts:(-0.01 -3f;0.01 -3f;-0.01 -6f;0.01 -6f)";
  "\\t dmpChs:{.mc.mwg[dmpM;x;10000]} each dmpStarts";
  "{(x 0;exp x 1)} each {last x`th} each dmpChs";
  "`rhatMu`rhatLogSigma`splitRhatMu`splitRhatLogSigma!(.mc.rhat {(5000_x`th)[;0]} each dmpChs;.mc.rhat {(5000_x`th)[;1]} each dmpChs;.mc.rhatSplit {(5000_x`th)[;0]} each dmpChs;.mc.rhatSplit {(5000_x`th)[;1]} each dmpChs)";
  "dmpRhatN:{[n] `n`rhatMu`rhatLogSigma`splitRhatMu!(n;.mc.rhat {[n;c](n#c`th)[;0]}[n] each dmpChs;.mc.rhat {[n;c](n#c`th)[;1]}[n] each dmpChs;.mc.rhatSplit {[n;c](n#c`th)[;0]}[n] each dmpChs)} each 50 100 250 500 1000 2500 5000 10000; dmpRhatN";
  "dmpEssCh:{.mc.ess each flip 5000_x`th} each dmpChs; `essMuByChain`essLogSigmaByChain`essMuSum`essLogSigmaSum!(dmpEssCh[;0];dmpEssCh[;1];sum dmpEssCh[;0];sum dmpEssCh[;1])";
  / ── Lab A3: weighted against plain, forty runs
  "dmpTh0:(avg dmpR;log dev dmpR)";
  "dmpOne:{c:.mc.rw[.post.normal dmpR;dmpTh0;0.0004 0.03;5000]; (.mc.plain[{exp x 1};c];.mc.wr[{exp x 1};dmpTh0;c])}";
  "\\t dmpE:dmpOne each til 40";
  "`plainMean`weightedMean`plainSd`weightedSd!(avg each flip dmpE),dev each flip dmpE";
  "(enlist`sdReductionPct)!enlist 100*1-(dev dmpE[;1])%dev dmpE[;0]";
  "avg (.mc.rw[.post.normal dmpR;dmpTh0;0.0004 0.03;5000])`a";
  / ── Lab B1: how fat are the tails?
  "dmpRt:.sim.t4[2500;0.0004;0.007]";
  "\\t dmpF1:.mc.fit[.post.t dmpRt;(avg dmpRt;log dev dmpRt;log 3f);0.0002 0.02 0.2;20000;5000]";
  "`sc`acc#dmpF1";
  "dmpD1:{(x 0;exp x 1;2+exp x 2)} each 5000_dmpF1`draws";
  ".mc.summ[`mu`sigma`nu;dmpD1]";
  "(enlist`pNuBelow6)!enlist avg 6>dmpD1[;2]";
  "dmpAcf1:.mc.acf[;100] each flip dmpD1; `lag1`lag20!/:dmpAcf1[;0 19]";
  / ── Lab B2: is the alpha real?
  "dmpCp:.sim.capm[1000;0.0001;1.2;0.015]";
  "\\t dmpF2:.mc.fit[.post.capm[dmpCp`ri;dmpCp`rm];0 1 -4f;0.0005 0.05 0.05;20000;5000]";
  "`sc`acc#dmpF2";
  "dmpD2:{(252*x 0;x 1;exp x 2)} each 5000_dmpF2`draws";
  ".mc.summ[`alphaAnn`beta`sigma;dmpD2]";
  "(enlist`pAlphaPositive)!enlist avg 0<dmpD2[;0]";
  / ── Lab B3: GARCH(1,1) and a VaR band
  "dmpRg:.sim.garch[0.05;0.08;0.90;2000]; dmpRg-:avg dmpRg";
  "\\t dmpF3:.mc.fit[.post.garch dmpRg;0.1 0.1 0.8;0.02 0.02 0.02;20000;5000]";
  "`sc`acc#dmpF3";
  "dmpX:5000_dmpF3`draws; .mc.summ[`omega`a`b;dmpX]";
  "(enlist`corAB)!enlist dmpX[;1] cor dmpX[;2]";
  "dmpAcf3:.mc.acf[;100] each flip dmpX; `ess`lag1`lag20!/:flip ((.mc.ess each flip dmpX);dmpAcf3[;0];dmpAcf3[;19])";
  "\\t dmpV:.post.var99[dmpRg] each .mc.thin[10;dmpX]";
  "`var99q05`q50`q95!.mc.qt[.05 .5 .95] dmpV";
  / ── Lab B4: independence sampler on B2's CAPM, proposal from least squares
  "dmpO:.capm.ols[dmpCp`ri;dmpCp`rm]; dmpO";
  "dmpLpB4:.post.capm[dmpCp`ri;dmpCp`rm]";
  "\\t dmpI1:.mc.ind[dmpLpB4;dmpO`mu;1.2*.mc.chol dmpO`S;5;20000]";
  "\\t dmpI2:.mc.ind[dmpLpB4;dmpO`mu;0.5*.mc.chol dmpO`S;50;20000]";
  "dmpIrow:{[nm;c] `proposal`acc`essAlpha`essBeta`essLogSigma`longestStick`isEssPct!(nm;c`acc),(.mc.ess each flip c`th),(.mc.stick c`ix;100*c`isEss)}";
  "dmpB4:(dmpIrow[`t5wide;dmpI1];dmpIrow[`normalNarrow;dmpI2]),enlist `proposal`acc`essAlpha`essBeta`essLogSigma`longestStick`isEssPct!(`componentRW;avg dmpF2`acc),(.mc.ess each flip 5000_dmpF2`draws),0N 0n; dmpB4";
  ".mc.summ[`alphaAnn`beta`sigma;{(252*x 0;x 1;exp x 2)} each dmpI1`th]";
  "(enlist`pAlphaPositive)!enlist avg 0<dmpI1[`th][;0]";
  / ── Lab B5: adaptive Metropolis on B3's GARCH
  "\\t dmpA:.mc.am[.post.garch dmpRg;0.1 0.1 0.8;0.005 0.005 0.005;500;20;15000]";
  "`accFinal`accByBatch!(dmpA`acc;dmpA`accs)";
  "dmpXA:dmpA`draws; .mc.summ[`omega`a`b;dmpXA]";
  "dmpAcfA:.mc.acf[;100] each flip dmpXA";
  "([] param:`omega`a`b; essB3:.mc.ess each flip dmpX; essB5:.mc.ess each flip dmpXA; lag20B3:dmpAcf3[;19]; lag20B5:dmpAcfA[;19])";
  "`learned`posterior!(dmpA[`L] mmu flip dmpA`L;.mc.covm dmpX)";
  "\\t dmpVA:.post.var99[dmpRg] each .mc.thin[10;dmpXA]";
  "`var99q05`q50`q95!.mc.qt[.05 .5 .95] dmpVA";
  / ── Lab C1: the spread from the tape
  "dmpS:.sim.roll[5000;0.02;0.01]";
  "\\t dmpG:.roll.gibbs[dmpS`p;1500]";
  ".mc.summ[`c`sigma_u;flip (300_dmpG`cs;sqrt 300_dmpG`s2s)]";
  "(enlist`rollMoment)!enlist .roll.moment dmpS`p";
  "dmpPb:dmpG[`qs]%1500";
  "`signsRightGibbs`signsRightTick!(avg (dmpPb>0.5)=dmpS[`q]>0;avg (0<{?[x=0f;1f;x]} `float$signum deltas dmpS`p)=dmpS[`q]>0)";
  "(enlist`essC)!enlist .mc.ess 300_dmpG`cs";
  "dmpTick:{?[x=0f;1f;x]} `float$signum deltas dmpS`p";
  "select n:count i, gibbsRight:avg gibbs=truth, tickRight:avg tick=truth by pBucket:0.1*floor 10*pb from ([] pb:dmpPb; gibbs:dmpPb>0.5; tick:dmpTick>0; truth:dmpS[`q]>0)";
  / ── Lab C2: venue fill rates, shrunk
  "dmpV2:.sim.venues[]";
  "\\t dmpF4:.mc.fit[.venue.lp[dmpV2`y;dmpV2`n];(0f;log 10f);0.3 0.5;20000;5000]";
  "`sc`acc#dmpF4";
  "`a`b!avg .venue.ab each 5000_dmpF4`draws";
  ".venue.shrink[dmpV2;5000_dmpF4`draws]";
  / ── Lab D1: arrival slippage by algo, Student-t and pooled
  "dmpSl:.sim.slip[]; dmpSlA:`VWAP`TWAP`POV`IS; dmpSlG:dmpSlA?dmpSl`algo";
  "dmpSlLp:.post.slipH[dmpSlG;dmpSl`slipBps;count dmpSlA]";
  "\\t dmpF5:.mc.fit[dmpSlLp;(avg dmpSl`slipBps;log 2f;log dev dmpSl`slipBps;log 3f),4#avg dmpSl`slipBps;0.5 0.3 0.05 0.2 1 1 1 1f;20000;5000]";
  "`sc`acc#dmpF5";
  "dmpD5:5000_dmpF5`draws; .mc.summ[`mu0`tau`sigma`nu;{(x 0;exp x 1;exp x 2;2+exp x 3)} each dmpD5]";
  ".slip.byAlgo[dmpSl;dmpSlA;dmpD5]";
  "(enlist`pISbeatsVWAP)!enlist avg dmpD5[;7]>dmpD5[;4]";
  "dmpAcf5:.mc.acf[;100] each flip dmpD5; `ess`lag1`lag20!/:flip ((.mc.ess each flip dmpD5);dmpAcf5[;0];dmpAcf5[;19])";
  / ── Lab D2: markouts by symbol, shrunk, per horizon
  "dmpMk:.sim.marks[]; dmpAg:.mark.agg dmpMk; count dmpMk";
  "dmpH:0D00:00:01 0D00:00:10 0D00:01:00";
  "\\t dmpF6:{[h] a:select from dmpAg where horizon=h; `a`f!(a;.mc.fit[.post.nn[a`ybar;a`se];(avg a`ybar;0f);0.5 0.3;20000;5000])} each dmpH";
  "raze {[h;r] update horizon:h from .mc.summ[`mu`tau;{(x 0;exp x 1)} each 5000_r[`f]`draws]}'[dmpH;dmpF6]";
  "dmpSh:raze {.mark.shrink[x`a;5000_x[`f]`draws]} each dmpF6; select sym,n,ybar,se,post,lo,hi from dmpSh where horizon=0D00:01:00";
  / ── Lab D3: pre-trade cost with outliers
  "dmpPt:.sim.pretrade[800]";
  "dmpOls:.ptc.ols[dmpPt`x;dmpPt`costBps]; dmpWin:.ptc.ols[dmpPt`x;.ptc.winsor[dmpPt`costBps;.01;.99]]; `ols`winsorised!(dmpOls;dmpWin)";
  "\\t dmpA2:.mc.am[.post.ptc[dmpPt`x;dmpPt`costBps];(dmpOls 0;log 0.1|dmpOls 1;log dev dmpPt`costBps;log 3f);0.2 0.02 0.02 0.1;500;20;15000]";
  "`accFinal`accByBatch!(dmpA2`acc;dmpA2`accs)";
  "dmpD7:{(x 0;exp x 1;exp x 2;2+exp x 3)} each dmpA2`draws; .mc.summ[`a`C`s`nu;dmpD7]";
  "dmpX0:.ptc.x[0.01;200000f;4e6]; `x0`costQ05`costQ50`costQ95!dmpX0,.mc.qt[.05 .5 .95] dmpD7[;0]+dmpD7[;1]*dmpX0");

mcmcDump:{[]
  file:hsym `$DMPDIR,"/mcmcData.txt";
  c:system"c"; system"c 2000 2000";                 / wide console so tables are not truncated
  run:{[q] "q)",q,"\n",@[{.Q.s value x};q;{"'",x,"\n"}],"\n"};
  out:raze run each mcmcQueries;
  system"c ",(" " sv string c);                     / restore the console size
  file 0: "\n" vs out;
  -1"wrote ",(1_string file);
  file };

/ the chains behind the charts: one CSV each in bench/. Run mcmcDump[] first.
chainDump:{[]
  if[not `dmpC in key `.; :"run mcmcDump[] first"];
  system"mkdir -p ",DMPDIR,"/bench";
  w:{[nm;t] p:hsym `$DMPDIR,"/bench/",nm,".csv"; p 0: csv 0: t;
     -1"wrote ",(1_string p)," · ",string[count t]," rows"; p};
  / A1: the chain, its autocorrelation, running means, acceptance per 500 sweeps
  w["a1_chain"; ([] i:til count dmpC; mu:dmpC[`th][;0]; logsigma:dmpC[`th][;1])];
  w["a1_acf"; ([] lag:1+til 100; mu:dmpAcf 0; logsigma:dmpAcf 1)];
  w["a1_running"; ([] i:til count dmpC; mu:dmpRun 0; logsigma:dmpRun 1)];
  w["a1_accept"; ([] window:til count dmpAccW; mu:dmpAccW[;0]; logsigma:dmpAccW[;1])];
  / A2: the step-size sweep, four chains from scattered starts, R-hat as they lengthen
  w["a2_tune"; dmpT];
  w["a2_chains"; raze {[k;c] ([] chain:k; i:til count c; mu:c[`th][;0]; logsigma:c[`th][;1])}'[til count dmpChs;dmpChs]];
  w["a2_rhat"; dmpRhatN];
  / A3, B1-B3, C1, C2
  w["a3_estimates"; ([] run:til count dmpE; plain:dmpE[;0]; weighted:dmpE[;1])];
  w["b1_draws"; ([] mu:dmpD1[;0]; sigma:dmpD1[;1]; nu:dmpD1[;2])];
  w["b1_acf"; ([] lag:1+til 100; mu:dmpAcf1 0; sigma:dmpAcf1 1; nu:dmpAcf1 2)];
  w["b2_draws"; ([] alphaAnn:dmpD2[;0]; beta:dmpD2[;1]; sigma:dmpD2[;2])];
  w["b3_draws"; ([] omega:dmpX[;0]; a:dmpX[;1]; b:dmpX[;2])];
  w["b3_acf"; ([] lag:1+til 100; omega:dmpAcf3 0; a:dmpAcf3 1; b:dmpAcf3 2)];
  w["b3_var99"; ([] var99:dmpV)];
  w["b4_draws"; ([] alphaAnn:252*dmpI1[`th][;0]; beta:dmpI1[`th][;1]; sigma:exp dmpI1[`th][;2]; ixWide:dmpI1`ix; ixNarrow:dmpI2`ix)];
  w["b4_compare"; ([] proposal:`$string dmpB4`proposal; acc:"f"$dmpB4`acc; essAlpha:"f"$dmpB4`essAlpha; essBeta:"f"$dmpB4`essBeta;
     essLogSigma:"f"$dmpB4`essLogSigma; longestStick:"j"$dmpB4`longestStick; isEssPct:"f"$dmpB4`isEssPct)];
  w["b5_draws"; ([] omega:dmpXA[;0]; a:dmpXA[;1]; b:dmpXA[;2])];
  w["b5_acf"; ([] lag:1+til 100; omega:dmpAcfA 0; a:dmpAcfA 1; b:dmpAcfA 2; aB3:dmpAcf3 1; bB3:dmpAcf3 2)];
  w["b5_accept"; ([] batch:1+til count dmpA`accs; acc:dmpA`accs)];
  w["b5_var99"; ([] var99:dmpVA)];
  w["c1_chain"; ([] i:til count dmpG`cs; c:dmpG`cs; sigma_u:sqrt dmpG`s2s)];
  w["c1_signs"; ([] t:til count dmpPb; pBuy:dmpPb; truth:dmpS`q; tick:dmpTick; price:dmpS`p)];
  w["c2_venues"; .venue.shrink[dmpV2;5000_dmpF4`draws]];
  w["d1_algos"; .slip.byAlgo[dmpSl;dmpSlA;dmpD5]];
  w["d1_draws"; ([] mu0:dmpD5[;0]; tau:exp dmpD5[;1]; sigma:exp dmpD5[;2]; nu:2+exp dmpD5[;3]; VWAP:dmpD5[;4]; TWAP:dmpD5[;5]; POV:dmpD5[;6]; IS:dmpD5[;7])];
  w["d2_shrunk"; select horizonSec:`long$horizon%0D00:00:01, sym, n, ybar, se, post, lo, hi from dmpSh];
  w["d3_points"; select x, costBps from dmpPt];
  w["d3_lines"; ([] method:`ols`winsorised`posterior; a:(dmpOls 0;dmpWin 0;med dmpD7[;0]); C:(dmpOls 1;dmpWin 1;med dmpD7[;1]))];
  w["d3_draws"; ([] a:dmpD7[;0]; C:dmpD7[;1]; s:dmpD7[;2]; nu:dmpD7[;3])] };

-1"dump → mcmcDump[]  writes ",DMPDIR,"/mcmcData.txt; then chainDump[] writes bench/*.csv";
