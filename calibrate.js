// Fit engine calibration constants (and two basis inputs) so the default case reproduces the
// 2018 gas balance, DWG E4556-00001-P1-020 Rev A. Solids/quality targets carry over from the
// 2009 solids balance (no 2018 solids data): furnace metallization 94 %, carbon 1.50 %, product 700 °C.
const E = require('./engine.js').MidrexSim;
const U = E.util;
const cal = Object.assign({}, E.CAL, { botSealUp: 0 });
const inp = Object.assign({}, E.DEFAULTS);
const run = () => E.simulate(inp, cal);

// [object, key, getter, target, step]
const T = [
  [inp, 'oxide', r => r.K.product, 215.0, 2],
  [inp, 'upperSeal', r => r.L['101'].pct.N2, 1.83, 100],
  [cal, 'dT1', r => r.L['116'].pct.CH4, 0.75, 5],
  [cal, 'dT2', r => r.L['116'].pct.CO2, 2.35, 5],
  [cal, 'bustleLoss', r => r.K.Tb, 959, 1e6],
  [cal, 'phiRef', r => r.L['101'].pct.CH4, 2.77, 0.05],
  [cal, 'Ktop', r => r.L['101'].pct.CO, 18.32, 0.05],
  [cal, 'kMet', r => r.K.Mfurn, 94.0, 0.1],
  [cal, 'cScale', r => r.K.Cprod, 1.50, 0.05],
  [cal, 'lowLoss', r => r.K.Tprod, 700, 5],
  [cal, 'furnLoss', r => r.K.Ttop, 355, 1e6],
  [cal, 'etaP', r => r.K.Tdis, 191, 0.02],
  [cal, 'boxLoss', r => r.K.ngFuel - r.K.flare * r.K.tgfLHV / 10329, 600, 5e6],
  [cal, 'fErg', r => r.K.Pbo, 1.645, 0.05],
  [cal, 'hrLoss', r => r.K.TflueOut, 424, 1e6],
];
function sweep(n) {
  for (let s = 0; s < n; s++) for (const [o, p, get, tgt, step] of T) {
    let x0 = o[p], f0 = get(run()) - tgt; let x1 = x0 + step; o[p] = x1; let f1 = get(run()) - tgt;
    for (let i = 0; i < 14 && Math.abs(f1) > 1e-6 * Math.max(1, Math.abs(tgt)); i++) {
      if (f1 === f0) break; const x2 = x1 - f1 * (x1 - x0) / (f1 - f0); x0 = x1; f0 = f1; x1 = x2; o[p] = x1; f1 = get(run()) - tgt;
    }
  }
}
cal.boxLoss += 45e6;
// stage 1: heat recovery frozen at design temperatures, then UA from design temperatures
cal.freezeHR = true;
sweep(3);
let r = run(), R = r.raw;
cal.QrefD = R.ref.duty;
const fl = R.flueHR, air = R.airMain, feed = R.feed, ng = R.ngPre;
// 2018 temperatures: air 50 -> (256) -> 675; feed gas 162 -> (TmidFG) -> 557; NG 25 -> 325; flue 1140 -> 424
const steps = [[air, 256, 675], [feed, cal.TmidFG, 557], [feed, 162, cal.TmidFG], [ng, 25, 325], [air, 50, 256]];
let Tf = R.Thr; const UA = [];
for (const [c, ti, to] of steps) {
  const Q = U.Hstream(c, to) - U.Hstream(c, ti); const Tout = U.TfromH(fl, U.Hstream(fl, Tf) - Q, Tf - 100);
  UA.push(U.uaFromDesign(fl, Tf, Tout, c, ti, to)); console.log('HX', Tf.toFixed(1), '->', Tout.toFixed(1), 'Q GJ/h', (Q / 1e6).toFixed(2)); Tf = Tout;
}
cal.UA = UA;
cal.freezeHR = false;
sweep(4);
r = run(); R = r.raw; cal.QrefD = R.ref.duty;
cal.pwOther = 70.5 * 4.1868e6 - R.Qscrub;
r = run(); R = r.raw; cal.QpwD = R.Qpw;
cal.mcwBase = 602.4 * 9 * 4186 - 0.03 * (R.Wcomp + R.Wblow + R.Wej) * 3600;
r = run(); cal.QmcwD = r.raw.Qmcw;
sweep(2);
r = run();
delete cal.freezeHR; delete cal.maxIter;
const out = {}; for (const k in cal) out[k] = Array.isArray(cal[k]) ? cal[k].map(v => +v.toPrecision(6)) : +(+cal[k]).toPrecision(6);
require('fs').writeFileSync('cal.json', JSON.stringify(out));
require('fs').writeFileSync('inp.json', JSON.stringify({ oxide: +inp.oxide.toFixed(1), upperSeal: Math.round(inp.upperSeal) }));
console.log('INP', inp.oxide.toFixed(2), inp.upperSeal.toFixed(0));
const K = r.K; const show = ['product', 'Mfurn', 'Mprod', 'Cprod', 'Tprod', 'Ttop', 'Tb', 'Tsuct', 'Tdis', 'Pd', 'Pbo', 'dPmbar', 'ngFuel', 'refCH4', 'refCO2', 'kFactor', 'sr', 'h2co', 'Thr', 'TflueOut', 'Tair', 'TfgPre', 'TngPre', 'airMain', 'tgfNm3', 'ngGcalt', 'co2t', 'kWht', 'makeup', 'drag', 'iter'];
console.log(show.map(k => k + '=' + (+K[k]).toFixed(3)).join('  '));
for (const l of ['101', '102', '103', '105', '112', '114', '116', '121', '141', '144', 'FLUE', 'HRIN', 'HROUT', '209']) { const x = r.L[l]; console.log(l, x.nm3.toFixed(0), x.T.toFixed(1), (x.P ?? 0).toFixed(3), Object.entries(x.pct).filter(e => e[1] > 0.005).map(e => e[0] + ':' + e[1].toFixed(2)).join(' ')); }
console.log(r.alarms.map(a => a.msg));
