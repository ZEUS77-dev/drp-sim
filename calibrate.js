// Fit engine calibration constants so the default inputs reproduce the Rev C design balance.
const E = require('./engine.js').MidrexSim;
const U = E.util;
let cal = Object.assign({}, E.CAL);

const T = [ // [param, getter, target, step]
  ['dT1', r => r.L['116'].pct.CH4, 1.42, 5],
  ['dT2', r => r.L['116'].pct.CO2, 2.36, 5],
  ['bustleLoss', r => r.K.Tb, 930, 1e6],
  ['botSealUp', r => r.L['101'].pct.N2, 3.25, 50],
  ['phiRef', r => r.L['101'].pct.CH4, 1.36, 0.05],
  ['Ktop', r => r.L['101'].pct.CO, 19.55, 0.05],
  ['kMet', r => r.K.Mfurn, 94.0, 0.1],
  ['lowLoss', r => r.K.Tprod, 700, 5],
  ['furnLoss', r => r.K.Ttop, 379, 1e6],
  ['rcT', r => r.K.Tsuct, 73, 5],
  ['etaP', r => r.K.Tdis, 172, 0.02],
  ['boxLoss', r => r.K.ngFuel, 3874, 1e6],
  ['fErg', r => r.K.dPfurn, 1.145, 0.05],
  ['kPort', r => r.K.dPport, 0.054, 0.2],
  ['hrLoss', r => r.K.TflueOut, 408, 1e6],
];
function run(c) { return E.simulate({}, c); }
function sweep(targets, c, n) {
  for (let s = 0; s < n; s++) for (const [p, get, tgt, step] of targets) {
    let x0 = c[p], f0 = get(run(c)) - tgt; let x1 = x0 + step; c[p] = x1; let f1 = get(run(c)) - tgt;
    for (let i = 0; i < 12 && Math.abs(f1) > 1e-6 * Math.max(1, Math.abs(tgt)); i++) {
      if (f1 === f0) break; const x2 = x1 - f1 * (x1 - x0) / (f1 - f0); x0 = x1; f0 = f1; x1 = x2; c[p] = x1; f1 = get(run(c)) - tgt;
    }
  }
}
// stage 1: heat recovery frozen at design temperatures
cal.freezeHR = true;
sweep(T, cal, 3);
let r = run(cal), R = r.raw;
cal.QrefD = R.ref.duty;
// UA from design temperatures, flue temperatures marched from duties
const fl = R.flueHR, air = R.airMain, feed = R.feed, ng = R.ngPre;
const steps = [[air, 251, 648], [feed, cal.TmidFG, 556], [feed, 138, cal.TmidFG], [ng, 25, 382], [air, 42, 251]];
let Tf = R.Thr; const UA = [];
for (const [c, ti, to] of steps) {
  const Q = U.Hstream(c, to) - U.Hstream(c, ti); const Tout = U.TfromH(fl, U.Hstream(fl, Tf) - Q, Tf - 100);
  UA.push(U.uaFromDesign(fl, Tf, Tout, c, ti, to)); console.log('HX', Tf.toFixed(1), '->', Tout.toFixed(1), 'Q GJ/h', (Q / 1e6).toFixed(2)); Tf = Tout;
}
if (process.argv[2] === 'full') cal.UA = UA;
cal.hrLoss = U.Hstream(fl, Tf) - U.Hstream(fl, 408);
cal.freezeHR = false;
// stage 2: unfrozen, refine
sweep(T, cal, 3);
r = run(cal); R = r.raw;
cal.QrefD = R.ref.duty;
// water side references
cal.pwOther = 70.5 * 4.1868e6 - R.Qscrub; // sea-water HX duty (lines 538/543)
r = run(cal); R = r.raw; cal.QpwD = R.Qpw;
cal.mcwBase = 602.4 * 9 * 4186 - 0.03 * (R.Wcomp + R.Wblow + R.Wej) * 3600;
r = run(cal); cal.QmcwD = r.raw.Qmcw;
r = run(cal); cal.mkOther = cal.mkOther + (46.9 - r.K.makeup);
sweep(T, cal, 2);
r = run(cal);
delete cal.freezeHR; delete cal.maxIter;
const out = {}; for (const k in cal) out[k] = Array.isArray(cal[k]) ? cal[k].map(v => +v.toPrecision(6)) : +(+cal[k]).toPrecision(6);
console.log('CAL=' + JSON.stringify(out));
require('fs').writeFileSync('cal.json', JSON.stringify(out));
const K = r.K; console.log(JSON.stringify(K, (k, v) => typeof v === 'number' ? +v.toFixed(3) : v));
for (const l of ['101', '102', '105', '114', '115', '116', '121', '141', '144', '310', '405', 'FLUE', 'HRIN', 'HROUT', '209']) { const x = r.L[l]; console.log(l, x.nm3.toFixed(0), x.T.toFixed(1), (x.P ?? 0).toFixed(3), Object.entries(x.pct).filter(e => e[1] > 0.005).map(e => e[0] + ':' + e[1].toFixed(2)).join(' ')); }
console.log(r.S); console.log(r.alarms);
