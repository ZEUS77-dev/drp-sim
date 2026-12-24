/* Shadeed DRP (Midrex) steady-state material & energy balance engine.
   Instant re-balance: every call re-solves the full plant from inputs.
   Basis: gas loop DWG E4556-00001-P1-020 Rev A (2018); water 3821-P1-30 and solids 3821-CP-040 (2009).
   Internal units: kmol/h, degC, barg, kJ/h. Nm3 = kmol * 22.414. */
(function (root) {
  'use strict';
  const NM3 = 22.414, R = 8.314, PATM = 1.01325;
  const SP = ['CO', 'CO2', 'H2', 'H2O', 'CH4', 'N2', 'O2', 'C2H6', 'C3H8', 'C4H10', 'C5H12', 'C6H14'];
  const HC = { CH4: 1, C2H6: 2, C3H8: 3, C4H10: 4, C5H12: 5, C6H14: 6 };
  // Smith-Van Ness cp/R = A + B T + C T^2 + D/T^2 (T in K)
  const CP = {
    CO: [3.376, 0.557e-3, 0, -0.031e5], CO2: [5.457, 1.045e-3, 0, -1.157e5], H2: [3.249, 0.422e-3, 0, 0.083e5],
    H2O: [3.470, 1.450e-3, 0, 0.121e5], N2: [3.280, 0.593e-3, 0, 0.040e5], O2: [3.639, 0.506e-3, 0, -0.227e5],
    CH4: [1.702, 9.081e-3, -2.164e-6, 0], C2H6: [1.131, 19.225e-3, -5.561e-6, 0], C3H8: [1.213, 28.785e-3, -8.824e-6, 0],
    C4H10: [1.935, 36.915e-3, -11.402e-6, 0], C5H12: [2.464, 45.351e-3, -14.111e-6, 0], C6H14: [3.025, 53.722e-3, -16.791e-6, 0]
  };
  const HF = { CO: -110530, CO2: -393510, H2: 0, H2O: -241820, N2: 0, O2: 0, CH4: -74520, C2H6: -83820, C3H8: -104680, C4H10: -125790, C5H12: -146760, C6H14: -166920 }; // kJ/kmol
  const LHV = { CO: 282990, H2: 241820, CH4: 802300, C2H6: 1428600, C3H8: 2043100, C4H10: 2657300, C5H12: 3244900, C6H14: 3855100 }; // kJ/kmol
  const ATOMS = {
    CO: { C: 1, O: 1 }, CO2: { C: 1, O: 2 }, H2: { H: 2 }, H2O: { H: 2, O: 1 }, N2: { N: 2 }, O2: { O: 2 },
    CH4: { C: 1, H: 4 }, C2H6: { C: 2, H: 6 }, C3H8: { C: 3, H: 8 }, C4H10: { C: 4, H: 10 }, C5H12: { C: 5, H: 12 }, C6H14: { C: 6, H: 14 }
  };
  const MW = { CO: 28.01, CO2: 44.01, H2: 2.016, H2O: 18.015, N2: 28.013, O2: 31.999, CH4: 16.043, C2H6: 30.07, C3H8: 44.097, C4H10: 58.12, C5H12: 72.15, C6H14: 86.18 };
  // compositions (vol %)
  const COMP = {
    ngRaw: { CO2: 1, CH4: 85, N2: 4, C2H6: 5.4, C3H8: 3.0, C4H10: 0.9, C5H12: 0.4, C6H14: 0.3 },
    ngFeed: { CO2: 1, CH4: 86.2, N2: 4, C2H6: 6.0, C3H8: 2.0, C4H10: 0.7, C5H12: 0.08, C6H14: 0.02 },
    air: { H2O: 3.00, N2: 76.64, O2: 20.36 },
    o2: { O2: 99.5, N2: 0.5 },
    wetSeal: { CO2: 19.0, H2O: 4.21, N2: 75.01, O2: 1.77 },
    drySeal: { CO2: 19.75, H2O: 0.46, N2: 77.95, O2: 1.84 },
    n2: { N2: 100 }
  };
  // solids: kJ/kg K mean cp; Hf kJ/kg
  const SOL = { Fe2O3: { cp: 0.90, hf: -824200 / 159.69, mw: 159.69 }, FeO: { cp: 0.80, hf: -272000 / 71.85, mw: 71.85 }, Fe: { cp: 0.70, hf: 0, mw: 55.845 }, C: { cp: 1.50, hf: 25100 / 12.011, mw: 12.011 }, G: { cp: 1.00, hf: 0, mw: 60 } };

  // ---------- thermo helpers ----------
  function hs(sp, T) { const c = CP[sp], T1 = T + 273.15, T0 = 298.15; return R * (c[0] * (T1 - T0) + c[1] / 2 * (T1 * T1 - T0 * T0) + c[2] / 3 * (T1 ** 3 - T0 ** 3) - c[3] * (1 / T1 - 1 / T0)); }
  function cpi(sp, T) { const c = CP[sp], T1 = T + 273.15; return R * (c[0] + c[1] * T1 + c[2] * T1 * T1 + c[3] / (T1 * T1)); }
  const mk = (n, T, P) => ({ n: Object.assign({}, n), T, P });
  function tot(n) { let s = 0; for (const k in n) s += n[k]; return s; }
  function add(...ns) { const o = {}; for (const n of ns) for (const k in n) o[k] = (o[k] || 0) + n[k]; return o; }
  function scale(n, f) { const o = {}; for (const k in n) o[k] = n[k] * f; return o; }
  function fromNm3(comp, nm3) { const o = {}, s = tot(comp); for (const k in comp) o[k] = nm3 / NM3 * comp[k] / s; return o; }
  function Hstream(n, T) { let h = 0; for (const k in n) if (n[k]) h += n[k] * (HF[k] + hs(k, T)); return h; }
  function Hsens(n, T) { let h = 0; for (const k in n) if (n[k]) h += n[k] * hs(k, T); return h; }
  function cpMix(n, T) { let c = 0; for (const k in n) if (n[k]) c += n[k] * cpi(k, T); return c; }
  function TfromH(n, H, Tg) { let T = Tg == null ? 300 : Tg; for (let i = 0; i < 40; i++) { const f = Hstream(n, T) - H; const d = cpMix(n, T); const dT = f / d; T -= dT; if (Math.abs(dT) < 1e-4) break; } return T; }
  function atoms(n) { const a = { C: 0, H: 0, O: 0, N: 0 }; for (const k in n) { const at = ATOMS[k]; for (const e in at) a[e] += at[e] * n[k]; } return a; }
  function pct(n) { const s = tot(n), o = {}; for (const k of SP) o[k] = s > 0 ? 100 * (n[k] || 0) / s : 0; return o; }
  function lhvMix(n) { let h = 0; for (const k in n) if (LHV[k]) h += n[k] * LHV[k]; return h; } // kJ/h
  function mwMix(n) { let m = 0; for (const k in n) m += n[k] * MW[k]; return m / tot(n); }
  function psat(T) { return Math.pow(10, 8.07131 - 1730.63 / (233.426 + T)) / 750.062; } // bar
  // gas viscosity: Sutherland per species, Herning-Zipperer mixing (Pa s)
  const SUTH = { H2: [8.76e-6, 293.85, 72], CO: [1.72e-5, 288.15, 118], CO2: [1.48e-5, 293.15, 240], N2: [1.781e-5, 300.55, 111],
    O2: [2.018e-5, 292.25, 127], H2O: [1.12e-5, 350, 1064], CH4: [1.20e-5, 273.15, 198], C2H6: [0.90e-5, 273.15, 252], C3H8: [0.80e-5, 273.15, 278], C4H10: [0.70e-5, 273.15, 330], C5H12: [0.65e-5, 273.15, 350], C6H14: [0.60e-5, 273.15, 380] };
  function muMix(n, T) { const TK = T + 273.15; let a = 0, b = 0; for (const k in n) { if (!n[k]) continue; const [m0, T0, S] = SUTH[k];
      const mu = m0 * Math.pow(TK / T0, 1.5) * (T0 + S) / (TK + S), w = n[k] * Math.sqrt(MW[k]); a += w * mu; b += w; } return a / b; }
  // Sauter mean diameter from a sieve analysis [[mid size mm, wt %], ...]
  function d32(sieve) { let W = 0, s = 0; for (const [d, w] of sieve) { W += w; s += w / d; } return W / s; }
  const SIEVE = {
    oxide: [[17.5, 8.47], [14.25, 52.17], [11.0, 34.48], [8.75, 3.87], [7.15, 0.52], [5.5, 0.18], [3.0, 0.28]],
    product: [[17.75, 0.37], [14.25, 18.60], [11.0, 67.66], [7.9, 11.18], [5.15, 1.13], [2.5, 1.03]]
  };
  // Ergun pressure drop through the reduction zone, marched from stockline (x=0) to bustle (x=1)
  // desulfurization unit DSV-1/2/3 (P&ID 3821-M5-012A Rev 6): ZnO beds between the cold and hot feed gas coils, vessels in
  // parallel, manual bypass. Ergun over the layered bed (top to bottom: 20 mm Al balls 150 mm, 4.7 mm ZnO extrudates, 20 mm Al
  // balls 150 mm, 50 mm Al balls 100 mm); cal.fDS lumps nozzles, distributor and grating, fitted to 97.5 mbar per vessel at
  // 238,000 Nm3/h feed gas with 87 % through two vessels (plant: 85-110 mbar).
  function dsUnit(I, cal, gas, T, P) {
    const nV = Math.max(1, Math.round(I.dsN || 2)), frac = Math.min(1, Math.max(0, (I.dsFrac ?? 87) / 100));
    const nIn = tot(gas) * frac / nV; // kmol/h per vessel
    if (nIn <= 0) return { dP: 0, u: 0, Q: 0, nV, frac };
    const TK = T + 273.15, Pa = (P + PATM) * 1e5, A = Math.PI / 4 * I.dsD ** 2;
    const y = {}; const nt = tot(gas); for (const k in gas) y[k] = gas[k] / nt;
    const M = mwMix(y), mu = muMix(y, T), rho = Pa * M / (8314.46 * TK), u = nIn / 3600 * 8314.46 * TK / Pa / A;
    const L = I.dsLD || 2, dz = I.dsDz / 1000, dSV = 1.5 * dz * (L * dz) / (L * dz + dz / 2); // surface-volume equivalent diameter of a cylinder
    const layers = [[0.150, 0.020, 0.40], [I.dsHz, dSV, I.dsEps], [0.150, 0.020, 0.40], [0.100, 0.050, 0.42]];
    let dP = 0; for (const [h, d, eps] of layers) dP += h * (150 * mu * u * (1 - eps) ** 2 / (eps ** 3 * d * d) + 1.75 * rho * u * u * (1 - eps) / (eps ** 3 * d));
    return { dP: (cal.fDS || 1) * (I.dsFoul || 1) * dP / 1e5, u, Q: nIn * NM3, nV, frac };
  }

  function ergun(I, cal, gTop, Ttop, gBot, Tb, Ptop) {
    const A = Math.PI / 4 * I.rzD ** 2, N = 40, dz = I.rzH / N, prof = [];
    const yT = {}, yB = {}, nT = tot(gTop), nB = tot(gBot);
    for (const k of SP) { yT[k] = (gTop[k] || 0) / nT; yB[k] = (gBot[k] || 0) / nB; }
    const Tx = x => Ttop + (Tb - Ttop) * (1 - Math.exp(-x / 0.2)) / (1 - Math.exp(-5));
    let P = (Ptop + PATM) * 1e5, maxR = 0, xMax = 0, dpVisc = 0, dpIner = 0;
    for (let i = 0; i <= N; i++) {
      const x = i / N, T = Tx(x), TK = T + 273.15;
      const y = {}; for (const k of SP) y[k] = yT[k] + (yB[k] - yT[k]) * x;
      const nf = (nT + (nB - nT) * x) / 3600; // kmol/s
      const M = mwMix(y), mu = muMix(y, T), rho = P * M / (8314.46 * TK), u = nf * 8314.46 * TK / P / A;
      const d = (I.dOx + (I.dProd - I.dOx) * x) / 1000 * I.phi, eps = I.epsOx + (I.epsProd - I.epsOx) * x;
      const fv = 150 * mu * u * (1 - eps) ** 2 / (eps ** 3 * d * d), fi = 1.75 * rho * u * u * (1 - eps) / (eps ** 3 * d);
      const fE = cal.fErg * (I.ergF ?? 1); // design fit x plant burden factor
      const grad = fE * (fv + fi); // Pa/m
      const wt = (I.bdOx + (I.bdProd - I.bdOx) * x) * 1000 * 9.81; // burden weight, Pa/m
      const r = grad / wt; if (r > maxR) { maxR = r; xMax = x; }
      prof.push({ z: I.rzH * (1 - x), x, T, P: P / 1e5 - PATM, u, rho, mu, d: d * 1000 / I.phi, eps, grad, ratio: r });
      if (i < N) { P += grad * dz; dpVisc += fE * fv * dz; dpIner += fE * fi * dz; }
    }
    return { dP: P / 1e5 - PATM - Ptop, Pb: P / 1e5 - PATM, prof, maxR, zMax: I.rzH * (1 - xMax), uBot: prof[N].u, uTop: prof[0].u, viscFrac: dpVisc / (dpVisc + dpIner), A };
  }
  function hSol(m, T) { let h = 0; for (const k in m) h += m[k] * 1000 * (SOL[k].hf + SOL[k].cp * (T - 25)); return h; } // m in t/h -> kJ/h
  function cpSol(m) { let c = 0; for (const k in m) c += m[k] * 1000 * SOL[k].cp; return c; }
  const lnK1 = TK => 30.114 - 26830 / TK;          // CH4 + H2O = CO + 3H2 (bar^2)
  const lnK2 = TK => 4400 / TK - 4.036;            // CO + H2O = CO2 + H2
  const etaCO = TK => { const K = Math.pow(10, 688 / TK - 0.90); return K / (1 + K); };
  const etaH2 = TK => { const K = Math.pow(10, -827 / TK + 0.468); return K / (1 + K); };

  // ---------- calibration (fitted to Rev C design case, see calibrate.js) ----------
  const CAL = {
    fDS: 1.6659,
    fPox: 0.225783,
    dT1: 86.6011,
    dT2: 33.0272,
    bustleLoss: 2.60362e+07,
    phiRef: 0.332269,
    Ktop: 1.24874,
    furnLoss: 1.03456e+07,
    kMet: 1.95377,
    Minf: 0.995,
    aB: 0.27,
    aTZ: 0.718,
    aCZ: 0.6,
    dTrz: 80,
    lowLoss: 9.8514,
    rcT: 122.355,
    etaP: 0.733017,
    boxLoss: 7.92413e+07,
    dTbox: 195,
    dTflue: 25,
    UA: [297293, 252665, 161795, 28243.1, 197724],
    hrLoss: 2.48432e+07,
    TmidFG: 340,
    dPscrub: 0.108,
    dPme: 0.001,
    fErg: 0.41205,
    kPort: 4.92071,
    dPbo: 0.054,
    dPrb: 0.102,
    cScale: 0.788246,
    dPref: 0.254,
    dPpre: 0.045,
    dPmix: 0.01,
    pwOther: 3.86764e+07,
    mcwBase: 2.10938e+07,
    mkOther: 64.97,
    metE: 60000,
    QrefD: 6.4278e+08,
    QpwD: 2.95173e+08,
    QmcwD: 2.26948e+07
  };

  const DEFAULTS = {
    pdOn: 0, pdProd: 215, pdM: 93, pdC: 1.8, pdTGF: 0, Tburden: 850, refTubes: 480, refTubeD: 250,
    pdR_CO2: 0, pdR_CO: 0, pdR_CH4: 0, pdR_H2: 0, pdR_N2: 0,
    pdB_CO2: 0, pdB_CO: 0, pdB_CH4: 0, pdB_H2: 0, pdB_N2: 0, pdB_C2H6: 0, pdB_C3H8: 0,
    pdP_CO2: 0, pdP_CO: 0, pdP_CH4: 0, pdP_H2: 0, pdP_N2: 0, pdP_C2H6: 0, pdP_C3H8: 0,
    blendOn: 0, sToProd: 50, bMix1: 100, bFe1: 67.23, bSi1: 2.00, bAl1: 0.50, bP1: 0.06, bS1: 0.01, bCa1: 2.00, bMg1: 0.50, bMix2: 0, bFe2: 67.23, bSi2: 2.00, bAl2: 0.50, bP2: 0.06, bS2: 0.01, bCa2: 2.00, bMg2: 0.50, bMix3: 0, bFe3: 67.23, bSi3: 2.00, bAl3: 0.50, bP3: 0.06, bS3: 0.01, bCa3: 2.00, bMg3: 0.50, bMix4: 0, bFe4: 67.23, bSi4: 2.00, bAl4: 0.50, bP4: 0.06, bS4: 0.01, bCa4: 2.00, bMg4: 0.50, bMix5: 0, bFe5: 67.23, bSi5: 2.00, bAl5: 0.50, bP5: 0.06, bS5: 0.01, bCa5: 2.00, bMg5: 0.50, insitu: 33.23, CH4meas: 0, CO2meas: 0,
    prodT: 0, scaleGas: 0, TbFix: 0, TbFixVal: 959, specMC: 0, Mspec: 93, Cspec: 1.8, // discharge-rate target (UI solves oxide feed) and gas scaling switch
    oxide: 300.62, feoOx: 0.28, gangue: 2.97, loi: 1.42, moist: 0, coat: 1.5, oxLoss: 1.463,
    tzNG: 5400, czNG: 0, upperSeal: 681, botSeal: 0,
    procGas: 201000, recycle: 0, superNG: 5400, ngFuelOn: 0, ngFuelSet: 600, compEta: 72.1, motorEta: 97, PdOn: 0, PdSet: 2.055,
    dsFrac: 87, dsN: 2, dsFoul: 1, dsD: 5.749, dsHz: 2.076, dsDz: 4.7, dsLD: 2, dsEps: 0.40, Tps: 63, Ptop: 0.408, PboOn: 0, PboSet: 1.645, ergF: 1, PtopMeas: 0, PscrOn: 0, PscrSet: 0.301, TpcOn: 0, TpcSet: 35,
    feedNG: 32200, Tref: 970, enrichNG: 13600, o2: 2800, reheat: 6000, reheatT: 970,
    flueO2: 1.45, airOn: 0, airSet: 273560, refApp: 0, auxNG: 700, auxAir: 9300, Tamb: 36, hrSP: 1150, hrAuto: 1, hotAirSP: 0, airBypass: 0, refWgs: 0, bustleLossAdj: 0, poxPct: 22.58, uaF1: 1, uaF2: 1, uaF3: 1, uaF4: 1, uaF5: 1, boxLossAdj: 0, dTboxAdj: 0, ejAir: 488300, sealFlue: 0,
    Tsw: 33, swPW: 8748, swMCW: 910, Tmk: 25,
    tzT: 25, sulfur: 3, dilAir: 0,
    minRefCO2: 1.5, minRefH2CO: 1.40, minTref: 900, maxC2: 1.2, measCH4: 0,
    rCO2: 1.19, rCH4: 88.52, rN2: 3.51, rC2: 4.24, rC3: 1.67, rC4: 0.66, rC5: 0.18, rC6: 0.03,
    pCO2: 1.25, pCH4: 89.79, pN2: 4.11, pC2: 3.82, pC3: 0.86, pC4: 0.14, pC5: 0.02, pC6: 0.01,
    hCO2: 1.18, hCH4: 78.71, hN2: 3.24, hC2: 6.77, hC3: 5.74, hC4: 3.30, hC5: 0.93, hC6: 0.13,
    h2Feed: 0, h2FeedT: 25, h2Bustle: 0, h2BustleT: 25,
    rzH: 12.156, rzD: 6.73, epsOx: 0.38, epsProd: 0.38, phi: 0.90,
    dOx: +d32(SIEVE.oxide).toFixed(2), dProd: +d32(SIEVE.product).toFixed(2), bdOx: 2.35, bdProd: 1.74,
    nPortA: 90, dPortA: 98, nPortB: 90, dPortB: 127
  };

  // design reference flows, Nm3/h (DWG E4556-00001-P1-020 Rev A, 2018)
  const REF = { top: 369200, proc: 201000, feed: 238900, ref: 323200, bustle: 333400, flueHR: 344000, air: 275100, ngPre: 19000 };

  // ---------- unit models ----------
  function reformer(feed, Tout, Pout, cal) {
    const n = Object.assign({}, feed.n);
    // heavies reform completely: CnH2n+2 + n H2O -> n CO + (2n+1) H2
    for (const k of ['C2H6', 'C3H8', 'C4H10', 'C5H12', 'C6H14']) {
      const v = n[k] || 0, c = HC[k]; if (!v) continue;
      n.H2O = (n.H2O || 0) - c * v; n.CO = (n.CO || 0) + c * v; n.H2 = (n.H2 || 0) + (2 * c + 1) * v; n[k] = 0;
    }
    const c0 = n.CH4 || 0, w0 = n.H2O || 0, o0 = n.CO || 0, h0 = n.H2 || 0, d0 = n.CO2 || 0;
    const other = tot(n) - c0 - w0 - o0 - h0 - d0;
    const P = Pout + PATM, T1 = Tout + 273.15 - cal.dT1, T2 = Tout + 273.15 - cal.dT2;
    const st = (x1, x2) => ({ CH4: c0 - x1, H2O: w0 - x1 - x2, CO: o0 + x1 - x2, H2: h0 + 3 * x1 + x2, CO2: d0 + x2 });
    const F = (x1, x2) => { const s = st(x1, x2); const N = c0 + w0 + o0 + h0 + d0 + 2 * x1 + other;
      return [Math.log(s.CO * s.H2 ** 3 / (s.CH4 * s.H2O)) + 2 * Math.log(P / N) - lnK1(T1), Math.log(s.CO2 * s.H2 / (s.CO * s.H2O)) - lnK2(T2)]; };
    const ok = (x1, x2) => { const s = st(x1, x2); return s.CH4 > 1e-9 && s.H2O > 1e-9 && s.CO > 1e-9 && s.CO2 > 1e-9; };
    // nested bisection: inner WGS extent x2 for given x1, outer SMR extent x1 (both monotone)
    const solveX2 = x1 => { let lo = -(d0) + 1e-9 * (c0 + 1), hi = Math.min(w0 - x1, o0 + x1) - 1e-9 * (c0 + 1);
      for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2, s = st(x1, m); const g = Math.log(s.CO2 * s.H2 / (s.CO * s.H2O)) - lnK2(T2); if (g > 0) hi = m; else lo = m; }
      return (lo + hi) / 2; };
    let a = 1e-9, b = Math.min(c0, w0 + d0) * (1 - 1e-9);
    let x1 = 0, x2 = 0;
    for (let i = 0; i < 80; i++) { const m = (a + b) / 2, m2 = solveX2(m); const f = F(m, m2)[0]; if (f > 0 || !isFinite(f)) b = m; else a = m; }
    x1 = (a + b) / 2; x2 = solveX2(x1);
    const s = st(x1, x2);
    const out = Object.assign({}, n, s);
    out.CH4 = s.CH4;
    const prod = mk(out, Tout, Pout);
    const duty = Hstream(out, Tout) - Hstream(feed.n, feed.T);
    return { out: prod, duty, conv: x1 / c0 };
  }

  function burnFrac(n, o2kmol, fPox) { // share fPox of the O2 partially oxidises hydrocarbons to CO + H2, the rest burns H2 and CO
    const o = Object.assign({}, n);
    if (fPox > 0 && o2kmol > 0) {
      let hcO = 0; for (const k in HC) hcO += (o[k] || 0) * HC[k] / 2;
      const po = Math.min(fPox * o2kmol, 0.9 * hcO);
      if (po > 0) { const f = po / hcO; for (const k in HC) { const x = (o[k] || 0) * f; if (!x) continue; const m = 2 * HC[k] + 2; o[k] -= x; o.CO = (o.CO || 0) + HC[k] * x; o.H2 = (o.H2 || 0) + m / 2 * x; } o.O2 = (o.O2 || 0) - po; }
      o2kmol -= po;
    } const red = (o.H2 || 0) + (o.CO || 0); const fuel = Math.min(2 * o2kmol, 0.98 * red);
    const fH = (o.H2 || 0) / red; o.H2 -= fuel * fH; o.H2O = (o.H2O || 0) + fuel * fH; o.CO -= fuel * (1 - fH); o.CO2 = (o.CO2 || 0) + fuel * (1 - fH);
    o.O2 = (o.O2 || 0) - fuel / 2; if (o.O2 < 1e-9) o.O2 = 0; return o;
  }

  function combustProducts(n) { // complete combustion, returns {prod, o2need}
    const a = atoms(n); const o2in = n.O2 || 0;
    const prod = { CO2: a.C, H2O: a.H / 2, N2: a.N / 2 };
    const o2need = a.C + a.H / 4 - a.O / 2; // net O2 needed beyond oxygen in fuel
    return { prod, o2need };
  }

  function hx(hot, Thin, cold, Tcin, UA) { // counterflow e-NTU with iteration on mean cp
    let Tho = Thin - 100, Tco = Tcin + 100;
    for (let i = 0; i < 6; i++) {
      const Ch = (Hsens(hot, Thin) - Hsens(hot, Tho)) / Math.max(Thin - Tho, 1e-3);
      const Cc = (Hsens(cold, Tco) - Hsens(cold, Tcin)) / Math.max(Tco - Tcin, 1e-3);
      const Cmin = Math.min(Ch, Cc), Cmax = Math.max(Ch, Cc), Cr = Cmin / Cmax, NTU = UA / Cmin;
      const eps = Math.abs(1 - Cr) < 1e-6 ? NTU / (1 + NTU) : (1 - Math.exp(-NTU * (1 - Cr))) / (1 - Cr * Math.exp(-NTU * (1 - Cr)));
      const Q = eps * Cmin * (Thin - Tcin);
      Tco = TfromH(cold, Hstream(cold, Tcin) + Q, Tco); Tho = TfromH(hot, Hstream(hot, Thin) - Q, Tho);
    }
    return { Tho, Tco, Q: Hstream(cold, Tco) - Hstream(cold, Tcin) };
  }
  function uaFromDesign(hot, Thin, Tho, cold, Tcin, Tco) {
    const Q = Hstream(cold, Tco) - Hstream(cold, Tcin);
    const d1 = Thin - Tco, d2 = Tho - Tcin; const lm = Math.abs(d1 - d2) < 1e-6 ? d1 : (d1 - d2) / Math.log(d1 / d2);
    return Q / lm;
  }

  const NGK = [['CO2', 'CO2'], ['CH4', 'CH4'], ['N2', 'N2'], ['C2', 'C2H6'], ['C3', 'C3H8'], ['C4', 'C4H10'], ['C5', 'C5H12'], ['C6', 'C6H14']];
  function ngComp(I, p) { const c = {}; let s = 0; for (const [k, sp] of NGK) { const v = Math.max(+I[p + k] || 0, 0); c[sp] = v; s += v; } if (s <= 0) return Object.assign({}, p === 'p' ? COMP.ngFeed : COMP.ngRaw); for (const k in c) c[k] *= 100 / s; return c; }
  // relative reforming capacity vs total sulfur in feed gas (ppmv), from the catalyst supplier table
  const SCAP = [[5, 1.0], [20, 0.9], [30, 0.7], [40, 0.6]];
  function sulfurCap(S) { if (S <= SCAP[0][0]) return 1; for (let i = 1; i < SCAP.length; i++) { const [x0, y0] = SCAP[i - 1], [x1, y1] = SCAP[i]; if (S <= x1) return y0 + (y1 - y0) * (S - x0) / (x1 - x0); }
    return Math.max(0.6 - 0.01 * (S - 40), 0.25); }

  // ---------- full plant ----------
  function simulate(inpUser, calUser, design) {
    const I = Object.assign({}, DEFAULTS, inpUser || {});
    const cal = Object.assign({}, CAL, calUser || {});
    const D = design || root.MidrexDesignRef || null;
    const warn = [];

    // --- solids feed ---
    // oxide feed blend: up to 5 pellet sources, chemistry on dry as-charged basis (LOI inside the 100 %). T.Fe sets Fe2O3; gangue is the balance
    let blend = null;
    if (I.blendOn) {
      const b = { Fe: 0, Si: 0, Al: 0, P: 0, S: 0, Ca: 0, Mg: 0 }; let sw = 0;
      for (let i = 1; i <= 5; i++) { const w = Math.max(+I['bMix' + i] || 0, 0); if (!w) continue; sw += w; for (const k in b) b[k] += w * (+I['b' + k + i] || 0); }
      if (sw > 0) {
        for (const k in b) b[k] /= sw;
        const fe2 = (b.Fe - I.feoOx * 55.845 / 71.844) * 159.69 / 111.69;
        const gD = 100 - I.loi - I.feoOx - fe2;
        I.gangue = Math.max(0.2, gD);
        blend = Object.assign(b, { mix: sw, gangue: gD, others: gD - (b.Si + b.Al + b.P + b.S + b.Ca + b.Mg) });
        if (Math.abs(sw - 100) > 0.05) warn.push({ lvl: 'warn', msg: `Feed blend mix adds to ${sw.toFixed(1)} %, normalised to 100 %.` });
        if (gD < 0.2) warn.push({ lvl: 'alarm', msg: `Blended T.Fe ${b.Fe.toFixed(2)} % leaves no room for gangue (Fe₂O₃ + FeO + LOI > 100 %). Check the pellet analyses.` });
        else if (blend.others < -0.05) warn.push({ lvl: 'warn', msg: `Feed analysis does not close: listed gangue (${(gD - blend.others).toFixed(2)} %) is more than the balance left by T.Fe (${gD.toFixed(2)} %). T.Fe is used for the iron; "others" shows ${blend.others.toFixed(2)} %.` });
      } else warn.push({ lvl: 'alarm', msg: 'Feed blend is on but all mix % are zero; using the oxide gangue input.' });
    }
    const fe2o3Ox = 100 - I.feoOx - I.gangue - I.loi;
    const lossT = I.oxide * I.oxLoss / 100;
    const dryOx = I.oxide * (1 - I.loi / 100) - lossT;
    const dryBasis = 100 - I.loi;
    const coatKmol = I.oxide * (I.coat || 0) / 100.087; // limestone coating, kg/t oxide -> kmol/h CaCO3 (calcines fully in the furnace)
    const mOx = { Fe2O3: dryOx * fe2o3Ox / dryBasis, FeO: dryOx * I.feoOx / dryBasis, G: dryOx * I.gangue / dryBasis + coatKmol * 56.077 / 1000 }; // coating CaO stays in product
    const FeTot = (mOx.Fe2O3 * 2 / 159.69 + mOx.FeO / 71.85) * 1000; // kmol/h
    const Oox = (mOx.Fe2O3 * 3 / 159.69 + mOx.FeO / 71.85) * 1000;
    const loiH2O = I.oxide * ((I.loi || 0) + (I.moist || 0)) / 100 * 1000 / 18.015; // LOI water + free moisture, both leave with the top gas
    const lossSol = { Fe2O3: lossT * fe2o3Ox / 100, FeO: lossT * I.feoOx / 100, G: lossT * I.gangue / 100 };

    // fixed small streams
    const ngRawC = ngComp(I, 'r'), ngFeedC = ngComp(I, 'p'), ngHvyC = ngComp(I, 'h'), refCap = sulfurCap(I.sulfur);
    const nSH = fromNm3(ngRawC, I.superNG); // NG superheat to compressor suction (via NG preheater)
    const nTZ = fromNm3(ngHvyC, I.tzNG), nCZ = fromNm3(ngHvyC, I.czNG);
    const nUS = fromNm3(COMP.n2, I.upperSeal), nBS = fromNm3(COMP.n2, I.botSeal || 0); // both seal legs use N2
    const nEN = fromNm3(ngRawC, I.enrichNG), nO2 = fromNm3(COMP.o2, I.o2);
    const nFeedNG = fromNm3(ngFeedC, I.feedNG);
    const nH2F = { H2: I.h2Feed / NM3 }, nH2B = { H2: I.h2Bustle / NM3 };
    const nAuxNG = fromNm3(ngHvyC, I.auxNG), nAuxAir = fromNm3(COMP.air, I.auxAir);

    // tear variables (start at design)
    let top = { n: fromNm3({ CO: 18.32, CO2: 14.94, H2: 36.80, H2O: 25.34, CH4: 2.77, N2: 1.83 }, REF.top), T: 355 };
    let TairHot = 648, TfgPre = 556, TngPre = 382, TfgMid = cal.TmidFG, TairCold = 251, TfgMix = 138;
    let Tpc = I.TpcOn ? I.TpcSet : I.Tsw + 2, Gb_ratio = 1;
    let RES = {};
    let Pd = 1.913, PrefOut = 1.592, Pbustle = 1.533, Ps = 0.285;
    let PtopC = I.Ptop, PboErr = 0; // furnace top pressure: input, or back-calculated from a set bustle inlet pressure

    for (let iter = 0; iter < (cal.maxIter || 80); iter++) {
      const topPrev = tot(top.n);
      // ---- top gas scrubber ----
      const topFlowRatio = tot(top.n) * NM3 / REF.top;
      const Pscr = I.PscrOn ? I.PscrSet : PtopC - cal.dPscrub * topFlowRatio ** 2; // scrubber pressure: set directly or top pressure minus scrubber drop
      const PscrA = Pscr + PATM;
      const Tfs = Tpc + 5;
      const yPS = Math.min(psat(I.Tps) / PscrA, 0.9), yFS = Math.min(psat(Tfs) / PscrA, 0.9);
      const dry = Object.assign({}, top.n); delete dry.H2O; const nDry = tot(dry);
      const procDry = I.procGas / NM3 * (1 - yPS);
      let fuelDryAmt = nDry - procDry; let infeasible = false;
      if (fuelDryAmt < 0.02 * nDry) { infeasible = true; fuelDryAmt = 0.02 * nDry; }
      const procDryUse = nDry - fuelDryAmt;
      const proc = scale(dry, procDryUse / nDry); proc.H2O = procDryUse * yPS / (1 - yPS);
      const tgf = scale(dry, fuelDryAmt / nDry); tgf.H2O = fuelDryAmt * yFS / (1 - yFS);
      const condensate = (top.n.H2O || 0) - proc.H2O - tgf.H2O; // kmol/h
      const Qscrub = Hstream(top.n, top.T) - Hstream(proc, I.Tps) - Hstream(tgf, Tfs) - condensate * (-285830 + 75.3 * (I.Tps - 25));

      // ---- process gas compressor ----
      Ps = Pscr - cal.dPme * (tot(proc) * NM3 / REF.proc) ** 2;
      const rc = scale(proc, I.recycle / NM3 / tot(proc));
      const suct = add(proc, rc, nSH);
      const Tsuct = TfromH(suct, Hstream(proc, I.Tps) + Hstream(rc, cal.rcT) + Hstream(nSH, TngPre), 70);
      // upgraded train (Howden Roots RC-K27849 Rev B): CP-A57 (OIB-200) then CP-A58 (OIB-105) in series, no intercooler.
      // Polytropic compression at the data-sheet efficiency; the two machines share the head equally (sheet: 6,217 / 6,153 kW),
      // so the interstage temperature sits midway (sheet: 72.2 -> 138.5 -> 204.2 °C).
      // discharge pressure: set directly (the excess over what the loop needs is throttled downstream) or what the loop needs
      const PdC = I.PdOn ? I.PdSet : Pd;
      const PR = (PdC + PATM) / (Ps + PATM), etaC = (I.compEta || 72.1) / 100;
      const Tm = Tsuct + 65; const cpm = cpMix(suct, Tm) / tot(suct), mExp = R / cpm / etaC;
      const Tdis = (Tsuct + 273.15) * Math.pow(PR, mExp) - 273.15;
      const Tint = (Tsuct + Tdis) / 2, PRint = Math.pow((Tint + 273.15) / (Tsuct + 273.15), 1 / mExp), Pint = (Ps + PATM) * PRint - PATM;
      const Wgas1 = (Hstream(suct, Tint) - Hstream(suct, Tsuct)) / 3600, Wgas2 = (Hstream(suct, Tdis) - Hstream(suct, Tint)) / 3600; // kW
      const mechF = 6249 / 6217; // gear and bearing losses, brake / gas power on the sheet
      const Wbrake1 = Wgas1 * mechF, Wbrake2 = Wgas2 * mechF;
      const Wcomp = (Wbrake1 + Wbrake2) / ((I.motorEta || 97) / 100); // electric kW

      // ---- feed gas mixer ----
      const procSH = add(proc, nSH);
      const feed = add(procSH, nFeedNG, nH2F);
      TfgMix = TfromH(feed, Hstream(procSH, Tdis) + Hstream(nFeedNG, 25) + Hstream(nH2F, I.h2FeedT), 140);
      const feedFlowRatio = tot(feed) * NM3 / REF.feed;

      // ---- reformer ----
      const load = feedFlowRatio / refCap, dT1eff = (I.refApp > 0 ? I.refApp : cal.dT1) * Math.pow(load, 1.2); // CH4 approach: plant-calibrated input or design fit
      const ref = reformer(mk(feed, TfgPre, Pd), I.Tref, PrefOut, Object.assign({}, cal, { dT1: dT1eff, dT2: I.refWgs > 0 ? I.refWgs : cal.dT2 }));
      const refFlowRatio = tot(ref.out.n) * NM3 / REF.ref;

      // ---- bustle: enrichment NG + O2 injection ----
      const fRH = Math.min(0.3, Math.max(0, (I.reheat || 0) / (tot(ref.out.n) * NM3))), refB = scale(ref.out.n, 1 - fRH), nRH = scale(ref.out.n, fRH);
      const mixIn = add(refB, nEN, nO2, nH2B);
      const bn = burnFrac(mixIn, nO2.O2 || 0, I.poxPct != null ? I.poxPct / 100 : (cal.fPox || 0));
      const Hb = Hstream(refB, I.Tref) + Hstream(nEN, TngPre) + Hstream(nO2, 25) + Hstream(nH2B, I.h2BustleT) - cal.bustleLoss - (I.bustleLossAdj || 0) * 4.1868e6; // + plant-balance adjustment, Gcal/h
      const Tb = TfromH(bn, Hb, 930);
      const Gb = tot(bn); Gb_ratio = Gb * NM3 / REF.bustle;

      // ---- pressures (quadratic in flow) ----
      const erg = ergun(I, cal, top.n, top.T, add(bn, nTZ, nCZ, nBS, nRH), Tb, PtopC);
      Pbustle = erg.Pb;
      const aPort = Math.PI / 4 * (I.nPortA * (I.dPortA / 1000) ** 2 + I.nPortB * (I.dPortB / 1000) ** 2);
      const rhoB = (Pbustle + PATM) * 1e5 * mwMix(bn) / (8314.46 * (Tb + 273.15));
      const vPort = Gb / 3600 * 8314.46 * (Tb + 273.15) / ((Pbustle + PATM) * 1e5) / aPort;
      const dPport = cal.kPort * 0.5 * rhoB * vPort * vPort / 1e5;
      const Pbo = Pbustle + dPport;
      // bustle inlet pressure set: top pressure = bustle inlet - port loss - furnace bed dP (relaxed, converges with the loop)
      if (I.PboOn) { PboErr = I.PboSet - Pbo; PtopC = Math.max(0.01, PtopC + 0.8 * PboErr); }
      PrefOut = Pbo + cal.dPrb * refFlowRatio ** 2;
      const PrefIn = PrefOut + cal.dPref * feedFlowRatio ** 2;
      const PdsOut = PrefIn + cal.dPpre * feedFlowRatio ** 2 / 2; // DS unit sits midway through the feed gas preheater
      const ds = dsUnit(I, cal, feed, TfgMid, PdsOut);
      const Ppre = PrefIn + cal.dPpre * feedFlowRatio ** 2 + ds.dP;
      Pd = Ppre + cal.dPmix * feedFlowRatio ** 2;

      // ---- shaft furnace ----
      const lowerGas = add(bn, nTZ, nCZ, nBS, nRH); // reheat reformed gas (line 37) enters the lower furnace
      const hcC = n => { let c = 0; for (const k in HC) c += (n[k] || 0) * HC[k]; return c; };
      const CbHC = hcC(bn) + hcC(nRH), CtzHC = hcC(nTZ), CczHC = hcC(nCZ);
      let Cred = cal.cScale * cal.aB * CbHC, Ctz = cal.cScale * (cal.aTZ * CtzHC + cal.aCZ * CczHC), Cdep = Cred + Ctz;
      // product chemistry given: carbon is set; cracking is limited to what the kinetics give, the rest comes from CO/H2 (2CO -> C + CO2, CO + H2 -> C + H2O)
      let CfromHC = Cdep, CfromCO = 0, CdepMod = Cdep;
      if (I.specMC) {
        const c = Math.min(Math.max(I.Cspec, 0), 10) / 100, Ms = Math.min(Math.max(I.Mspec, 0), 99.9) / 100;
        const base = FeTot * Ms * 55.845 / 1000 + FeTot * (1 - Ms) * 71.85 / 1000 + mOx.G;
        Cdep = c / (1 - c) * base * 1000 / 12.011;
        CfromHC = Math.min(Cdep, CdepMod); CfromCO = Cdep - CfromHC;
        const sc = CdepMod > 0 ? Cdep / CdepMod : 0; Cred *= sc; Ctz *= sc;
      }
      const hcLeft = CbHC + CtzHC + CczHC - CfromHC;
      const xiR = (I.insitu != null ? Math.min(Math.max(I.insitu, 0), 99) / 100 : cal.phiRef) * hcLeft;
      const CH4top = hcLeft - xiR;
      const red0 = (lowerGas.H2 || 0) + (lowerGas.CO || 0), ox0 = (lowerGas.H2O || 0) + (lowerGas.CO2 || 0);
      const Rp = red0 + ox0 + 2 * Cdep + 3 * xiR;
      const fH2 = ((lowerGas.H2 || 0) + 2 * Cdep + 3 * xiR) / (red0 + 2 * Cdep + 4 * xiR);
      // bustle T dependency can be frozen: equilibrium, kinetics and reduction-zone T use a fixed value; the gas still brings its real enthalpy (top gas T absorbs it)
      const TbF = I.TbFix ? I.TbFixVal : Tb;
      const TbK = TbF + 273.15;
      const etaEq = fH2 * etaH2(TbK) + (1 - fH2) * etaCO(TbK);
      const Omax = etaEq * Rp - (ox0 - xiR);
      const rCap = Math.max(Omax, 0) / FeTot;
      const kin = cal.kMet * Math.exp(-cal.metE / 8.314 * (1 / TbK - 1 / (930 + 273.15))) * Math.pow(273.4 / I.oxide, 0.3);
      let M = cal.Minf * (1 - Math.exp(-kin * rCap)); M = Math.min(M, rCap, 0.999); M = Math.max(M, 0);
      const Mkin = M;
      if (I.specMC) {
        M = Math.min(Math.max(I.Mspec, 0), 99.9) / 100;
        if (M > rCap + 1e-4) warn.push({ lvl: 'alarm', msg: `Set metallization ${(100 * M).toFixed(1)} % is above what the bustle gas can reach at equilibrium (${(100 * Math.min(rCap, 1)).toFixed(1)} %): top gas would be past FeO/Fe equilibrium. More reductant, higher bustle T or lower production.` });
      }
      const Oprod = FeTot * (1 - M);
      const Orem = Oox - Oprod;
      // top gas by element balance + shift equilibrium
      const gasIn = add(lowerGas, nUS); gasIn.H2O = (gasIn.H2O || 0) + loiH2O; gasIn.CO2 = (gasIn.CO2 || 0) + coatKmol; // coating CO2
      const A = atoms(gasIn);
      const Ctot = A.C - Cdep, Htot = A.H, Otot = A.O + Orem;
      const Cc = Ctot - CH4top, Hh2 = (Htot - 4 * CH4top) / 2;
      let lo = Math.max(1e-9, Otot - Cc - Hh2 + 1e-9), hi = Math.min(Cc, Otot - Cc) - 1e-9;
      const fa = a => { const CO = Cc - a, H2O = Otot - Cc - a, H2 = Hh2 - H2O; return a * H2 - cal.Ktop * CO * H2O; };
      if (hi <= lo) { warn.push({ lvl: 'alarm', msg: 'Furnace top-gas element balance infeasible (check oxygen vs reductant).' }); hi = lo + 1; }
      for (let i = 0; i < 100; i++) { const m = (lo + hi) / 2; if (fa(m) > 0) hi = m; else lo = m; }
      const aCO2 = (lo + hi) / 2;
      const topN = { CO: Cc - aCO2, CO2: aCO2, H2O: Otot - Cc - aCO2, H2: Hh2 - (Otot - Cc - aCO2), CH4: CH4top, N2: A.N / 2 };
      // product
      const Trz = TbF - cal.dTrz;
      const mProd = { Fe: FeTot * M * 55.845 / 1000, FeO: Oprod * 71.85 / 1000, G: mOx.G, C: Cdep * 12.011 / 1000 };
      const mRZ = Object.assign({}, mProd, { C: Cred * 12.011 / 1000 });
      const fHCq = Cdep > 0 ? CfromHC / Cdep : 1;
      const Qtz = Ctz * (74520 * fHCq - 150000 * (1 - fHCq)) + Hsens(add(nTZ), Trz) - Hsens(nTZ, I.tzT) + Hsens(nCZ, Trz) - Hsens(nCZ, 25) + Hsens(nRH, Trz) - Hsens(nRH, I.reheatT ?? I.Tref);
      const Tprod = Trz - Qtz / cpSol(mProd) - cal.lowLoss;
      // energy -> top gas T
      const Hin = Hstream(bn, Tb) + Hstream(nRH, I.reheatT ?? I.Tref) + Hstream(nTZ, I.tzT) + Hstream(nCZ, 25) + Hstream(nBS, 95) + Hstream(nUS, 42)
        + hSol(mOx, 25) + hSol(lossSol, 25) + loiH2O * (-285830) - coatKmol * 571800; // CaCO3 enters as carbonate: Hf(CaCO3) - Hf(CaO); calcination is +178 kJ/mol with the CO2 leaving
      const Hout0 = hSol(mProd, Tprod) + cal.furnLoss;
      const Ttop = (function () { let T = top.T; for (let i = 0; i < 30; i++) { const f = Hstream(topN, T) + hSol(lossSol, T) - (Hin - Hout0); const d = cpMix(topN, T) + cpSol(lossSol); T -= f / d; } return T; })();
      const topNew = { n: topN, T: Ttop };

      // ---- reformer combustion ----
      const Tflue = I.Tref + cal.dTbox * Math.sqrt(Math.max(ref.duty, 1) / (cal.QrefD || ref.duty)) + (I.dTboxAdj || 0); // plant-balance adjustment of the box exit temperature
      const yO2 = I.flueO2 / 100;
      const TblowOut = I.Tamb + 14 * 1; // updated below
      const firing = (xNG, beta) => {
        const ngF = fromNm3(ngHvyC, xNG);
        const fuel = add(scale(tgf, beta), ngF);
        const all = add(fuel, nAuxNG);
        const cp = combustProducts(all);
        const S = cp.o2need - (nAuxAir.O2 || 0); // O2 needed from main air
        const Fp = tot(cp.prod) + tot(nAuxAir) - (nAuxAir.O2 || 0);
        // main air A (kmol): flue O2 = 0.1975 A - S ; flue tot = Fp + A - S ... (aux air O2 used first)
        const xO2 = COMP.air.O2 / 100;
        const Aair = I.airOn ? Math.max(I.airSet / NM3, 0) : Math.max((S + yO2 * (Fp - S)) / (xO2 - yO2), 0); // main air: set directly, or trimmed to the flue O2 setpoint
        const air = scale(COMP.air, Aair / 100);
        const flue = add(cp.prod, scale(COMP.air, (Aair + tot(nAuxAir)) / 100)); flue.O2 = xO2 * (Aair + tot(nAuxAir)) - cp.o2need;
        const Hin = Hstream(scale(tgf, beta), Tfs) + Hstream(ngF, 25) + Hstream(nAuxNG, 25) + Hstream(air, TairHot) + Hstream(nAuxAir, I.Tamb + 14);
        const resid = Hin - Hstream(flue, Tflue) - ref.duty - cal.boxLoss - (I.boxLossAdj || 0) * 4.1868e6; // + plant-balance box loss adjustment, Gcal/h
        return { resid, ngF, fuel, air, Aair, flue, Hin };
      };
      let xNG = 3874, beta = 1, fr;
      { const f0 = firing(0, 1).resid;
        if (f0 >= 0) { xNG = 0; let b0 = 0, b1 = 1; for (let i = 0; i < 50; i++) { const bm = (b0 + b1) / 2; if (firing(0, bm).resid > 0) b1 = bm; else b0 = bm; } beta = (b0 + b1) / 2; }
        else { let x0 = 0, x1 = 80000; for (let i = 0; i < 60; i++) { const xm = (x0 + x1) / 2; if (firing(xm, 1).resid > 0) x1 = xm; else x0 = xm; } xNG = (x0 + x1) / 2; }
        fr = firing(xNG, beta); }
      const airMain = fr.air, flueBox = fr.flue;

      // ---- flue split, dilution, heat recovery ----
      const sealFlueN = scale(flueBox, Math.min(I.sealFlue / NM3, 0.5 * tot(flueBox)) / tot(flueBox));
      const flueHR0 = add(flueBox, scale(sealFlueN, -1));
      const blowNm3 = tot(airMain) * NM3 + I.dilAir; // CP-B01 delivers combustion air and dilution air
      const TblowA = I.Tamb + 14 * (blowNm3 / REF.air) ** 2;
      const Thr0 = TfromH(flueHR0, Hstream(flueHR0, Tflue) - cal.dTflue * cpMix(flueHR0, Tflue), Tflue - 25);
      const mixDil = d => { const dn = fromNm3(COMP.air, d); const m = add(flueHR0, dn); return { dn, T: TfromH(m, Hstream(flueHR0, Thr0) + Hstream(dn, TblowA), Thr0) }; };
      const ngPre = add(nEN, nSH); // enrichment NG + compressor superheat NG are preheated; TZ NG is injected cold
      // cold air bypass (TC-B36-1/2): part of the blower air skips the cold air coil and joins its outlet ahead of the hot air coil
      const fBy = Math.min(0.95, Math.max(0, (I.airBypass || 0) / 100)), airCold = scale(airMain, 1 - fBy), airBy = scale(airMain, fBy);
      const TairIn = fBy > 0 ? TfromH(airMain, Hstream(airCold, TairCold) + Hstream(airBy, TblowA), TairCold) : TairCold;
      const chain = d => { // heat recovery train for a given total dilution air flow
        const m = mixDil(d), fl = add(flueHR0, m.dn), fR = tot(fl) * NM3 / REF.flueHR;
        const UAs = cal.UA.map((u, i) => {
          const cr = [tot(airMain) * NM3 / REF.air, tot(feed) * NM3 / REF.feed, tot(feed) * NM3 / REF.feed, tot(ngPre) * NM3 / REF.ngPre, tot(airCold) * NM3 / REF.air][i];
          return u * Math.pow(fR, 0.4) * Math.pow(Math.max(cr, 0.05), 0.4) * (I['uaF' + (i + 1)] ?? 1); }); // per-coil performance factor (fouling / plant balance)
        let Tf = m.T; const e1 = hx(fl, Tf, airMain, TairIn, UAs[0]); Tf = e1.Tho;
        const e2 = hx(fl, Tf, feed, TfgMid, UAs[1]); Tf = e2.Tho;
        const e3 = hx(fl, Tf, feed, TfgMix, UAs[2]); Tf = e3.Tho;
        const e4 = hx(fl, Tf, ngPre, 25, UAs[3]); Tf = e4.Tho;
        const e5 = hx(fl, Tf, airCold, TblowA, UAs[4]); Tf = e5.Tho;
        return { m, fl, e1, e2, e3, e4, e5, Tf };
      };
      // dilution air: the set flow, plus whatever TC-C02 (heat recovery inlet limit) or TC-C03 (hot air limit) need
      let dilNm3 = I.dilAir, dilC02 = 0, dilC03 = 0;
      if ((I.hrAuto ?? 1) && mixDil(dilNm3).T > I.hrSP) { /* TC-C02 in auto */ let d0 = dilNm3, d1 = dilNm3 + 200000; for (let i = 0; i < 50; i++) { const dm = (d0 + d1) / 2; if (mixDil(dm).T > I.hrSP) d0 = dm; else d1 = dm; } dilC02 = (d0 + d1) / 2 - dilNm3; }
      if (I.hotAirSP > 0 && chain(dilNm3 + dilC02).e1.Tco > I.hotAirSP) { let d0 = dilNm3 + dilC02, d1 = d0 + 200000; for (let i = 0; i < 40; i++) { const dm = (d0 + d1) / 2; if (chain(dm).e1.Tco > I.hotAirSP) d0 = dm; else d1 = dm; } dilC03 = (d0 + d1) / 2 - dilNm3 - dilC02; }
      const dilAuto = dilC02 + dilC03; dilNm3 += dilAuto;
      const ch = chain(dilNm3), dil = ch.m.dn, Thr = ch.m.T, flueHR = ch.fl;
      let Tf = ch.Tf; const { e1, e2, e3, e4, e5 } = ch;
      const TflueOut = TfromH(flueHR, Hstream(flueHR, Tf) - cal.hrLoss, Tf);
      const relax = cal.freezeHR ? 0 : 0.6;
      TairCold = TairCold + relax * (e5.Tco - TairCold);
      TairHot = TairHot + relax * (e1.Tco - TairHot);
      TfgMid = TfgMid + relax * (e3.Tco - TfgMid);
      TfgPre = TfgPre + relax * (e2.Tco - TfgPre);
      TngPre = TngPre + relax * (e4.Tco - TngPre);

      // ---- ejector stack ----
      const ejA = fromNm3(COMP.air, I.ejAir);
      const TejA = I.Tamb + 6 * (I.ejAir / 515859) ** 2;
      const stack = add(flueHR, ejA);
      const Tstack = TfromH(stack, Hstream(flueHR, TflueOut) + Hstream(ejA, TejA), 170);

      // ---- water: process water / sea water ----
      const Qpw = Qscrub + cal.pwOther * (1 + 0 * 0); // kJ/h to process water
      const QpwD = cal.QpwD || Qpw;
      const swCp = 4.0 * 1025; // kJ/m3K
      const TswOutPW = I.Tsw + Qpw / (I.swPW * swCp);
      const TpcNew = I.Tsw + 2 * (Qpw / QpwD) * Math.sqrt(8748 / Math.max(I.swPW, 1));
      Tpc = I.TpcOn ? I.TpcSet : Tpc + 0.6 * (TpcNew - Tpc); // cold process water: set directly or from sea water
      const pwFlow = 1922.8 * (Qpw / QpwD);
      const TpwHot = Tpc + Qpw / (Math.max(pwFlow, 1) * 4186);
      // MCW
      const blowTot = tot(airMain) * NM3 + dilNm3;
      const Wblow = blowTot / 3600 * (0.185 * (blowTot / REF.air) ** 2 * 1e5) / 0.80 / 1000 * ((I.Tamb + 273.15) / 273.15); // kW
      const Waux = I.auxAir / 3600 * 0.105e5 / 0.75 / 1000 * ((I.Tamb + 273.15) / 273.15);
      const Wej = I.ejAir / 3600 * 0.101e5 / 0.80 / 1000 * ((TejA + 273.15) / 273.15);
      const Qmcw = cal.mcwBase + 0.03 * (Wcomp + Wblow + Wej) * 3600; // kJ/h
      const Tmcws = I.Tsw + 6 * Math.sqrt(910 / Math.max(I.swMCW, 1)) * (Qmcw / (cal.QmcwD || Qmcw));
      const Tmcwr = Tmcws + Qmcw / (602.4 * 4186);
      const TswOutMCW = I.Tsw + Qmcw / (Math.max(I.swMCW, 1) * swCp);

      // ---- solids products ----
      const disch = mProd.Fe + mProd.FeO + mProd.G + mProd.C;
      // the furnace discharge is the final product: no dust deduction, no briquetting, no reoxidation
      const bsgDust = 0;
      const hdri = disch;
      const toBriq = 0, hbDust = 0, fines = 0, hbi = 0;
      const Mp = M;
      const prodComp = (Mx) => { const FeM = FeTot * Mx * 55.845 / 1000, FeO = FeTot * (1 - Mx) * 71.85 / 1000; const s = FeM + FeO + mProd.G + mProd.C;
        return { Fe: 100 * FeM / s, FeO: 100 * FeO / s, G: 100 * mProd.G / s, C: 100 * mProd.C / s, FeT: 100 * FeTot * 55.845 / 1000 / s, M: 100 * Mx }; };
      const product = hdri + hbi;

      // ---- water balance ----
      const condM3 = condensate * 18.015 / 1000;
      const solidsWater = 3.225 * ((lossT + hbDust + bsgDust) / 9.0);
      const quenchLoss = 0;
      const makeup = Math.max(cal.mkOther + quenchLoss + solidsWater / 0.8 * 0.2 + 7.5 - condM3, 0);

      RES = { PrefIn, ngHvyC, procSH, nSH, refCap, dT1eff, load, ngRawC, ngFeedC, erg, vPort, dPport, aPort, rhoB, nH2F, nH2B, iter, I, cal, Ps, Pd, PdC, ds, Pscr, PtopC, Pbustle, PrefOut, Tsuct, Tdis, Wcomp, PR, Tint, Pint, Wgas1, Wgas2, Wbrake1, Wbrake2, suct,
        proc, tgf, condensate, Qscrub, Tfs, rc, feed, TfgMix, TfgPre, TfgMid, ref, nRH, bn, Tb, Gb, top: topNew,
        M, Mp, Mkin, CfromHC, CfromCO, rCap, etaEq, Cdep, Cred, Ctz, CH4top, xiR, mProd, mRZ, Trz, Tprod, FeTot, Oox, Orem, mOx, lossT, loiH2O,
        xNG, beta, fr, airMain, flueBox, Tflue, sealFlueN, flueHR, Thr, Thr0, dilNm3, dilAuto, dil, e1, e2, e3, e4, e5, TflueOut, stack, Tstack, TairHot: e1.Tco, TairCold: e5.Tco, TairIn, fBy, dilC02, dilC03, TngPre: e4.Tco, TblowA, ngPre, ejA,
        Qpw, TswOutPW, Tpc, TpwHot, pwFlow, Qmcw, Tmcws, Tmcwr, TswOutMCW, Wblow, Waux, Wej,
        disch, bsgDust, hdri, toBriq, hbDust, fines, hbi, product, prodComp, condM3, makeup, solidsWater, quenchLoss,
        infeasible, nTZ, nCZ, nEN, nO2, nFeedNG, nAuxNG, nAuxAir, nUS, yPS, yFS };
      // relax top gas
      const rl = 0.7;
      const nn = {}; for (const k of new Set([...Object.keys(top.n), ...Object.keys(topN)])) nn[k] = (top.n[k] || 0) * (1 - rl) + (topN[k] || 0) * rl;
      top = { n: nn, T: top.T * (1 - rl) + Ttop * rl };
      if (iter > 5 && Math.abs(tot(top.n) - topPrev) / topPrev < 1e-7 && Math.abs(e1.Tco - TairHot) < 0.01 && Math.abs(PboErr) < 2e-4) break;
    }
    RES.top = top;
    RES.warn = warn;
    Object.assign(RES, { blend, dryOx, dryBasis, coatKmol, fe2o3Ox });
    return post(RES, D);
  }

  // carbon activity (graphite = 1) from gas composition at T (degC) and P (bar abs)
  function carbonAct(n, T, Pbar) {
    const TK = T + 273.15, Pa = Pbar / PATM, N = tot(n), y = k => (n[k] || 0) / N;
    const Kb = Math.exp(-(170700 - 174.5 * TK) / (8.314 * TK));      // C + CO2 = 2CO
    const Kw = Math.exp(4400 / TK - 4.036);                           // CO + H2O = CO2 + H2
    const Kh = Kb * Kw;                                               // C + H2O = CO + H2
    const Km = Math.exp(-(90165 - 109.56 * TK) / (8.314 * TK));      // CH4 = C + 2H2
    const pCO = y('CO') * Pa, pCO2 = Math.max(y('CO2'), 1e-6) * Pa, pH2 = Math.max(y('H2'), 1e-6) * Pa, pH2O = Math.max(y('H2O'), 1e-6) * Pa, pCH4 = y('CH4') * Pa;
    return { co: pCO * pCO / (pCO2 * Kb), coh2: pCO * pH2 / (pH2O * Kh), ch4: Km * pCH4 / (pH2 * pH2) };
  }
  function hcCarbon(n) { let c = 0; for (const k in HC) c += (n[k] || 0) * HC[k]; return c; }

  // ---------- SuperData-style checks ----------
  function solveLin(A, b) { // small dense Gaussian elimination with partial pivoting
    const n = b.length, M = A.map((r, i) => r.concat([b[i]]));
    for (let c = 0; c < n; c++) {
      let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      [M[c], M[p]] = [M[p], M[c]]; if (Math.abs(M[c][c]) < 1e-12) return null;
      for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
    }
    return M.map((r, i) => r[n] / r[i]);
  }
  const elOf = n => { const t = tot(n); const a = atoms(n); return t > 0 ? { C: a.C / t, H: a.H / t, O: a.O / t } : { C: 0, H: 0, O: 0 }; };
  const elAdd = (...ps) => { const o = { C: 0, H: 0, O: 0 }; for (const [f, e] of ps) { o.C += f * e.C; o.H += f * e.H; o.O += f * e.O; } return o; };
  const dryOf = n => { const o = {}; for (const k in n) if (k !== 'H2O') o[k] = n[k]; return o; };
  // methanation check: CH4 needed in a gas for CH4 + H2O = CO + 3H2 to be at equilibrium at T (degC), P (bar a)
  function methCheck(n, T, P, ngC) {
    const N = tot(n), y = k => (n[k] || 0) / N;
    if (!(y('H2O') > 0) || !(y('CO') > 0)) return null;
    const eq = y('CO') * y('H2') ** 3 * P * P / (y('H2O') * Math.exp(lnK1(T + 273.15)));
    const ch4 = y('CH4'), xng = Math.max(ngC, 0.5);
    const extraKmol = (eq * N - (n.CH4 || 0)) / (xng - eq); // NG to add (+) for methanation to stop, or that could be removed (-)
    return { eq: 100 * eq, ch4: 100 * ch4, extraNm3: extraKmol * NM3, reforming: ch4 > eq };
  }


  function plantCheck(I, R, L, K, ngCeq) {
    const an = (p, ks) => { const o = {}; let s = 0; for (const k of ks) { const v = Math.max(+I[p + k] || 0, 0); if (v) { o[k] = v; s += v; } } return s > 0 ? { n: o, sum: s } : null; };
    const KS = ['CO2', 'CO', 'CH4', 'H2', 'N2'], KS2 = KS.concat(['C2H6', 'C3H8']);
    const rgA = an('pdR_', KS), bgA = an('pdB_', KS2), pgA = an('pdP_', KS2);
    const out = { ok: false, msgs: [] };
    if (!rgA || !bgA || !pgA) { out.msgs.push('Enter the reformed, bustle and process gas dry analyses (or fill them from the model).'); return out; }
    const fN = a => { const o = {}; for (const k in a.n) o[k] = a.n[k] / a.sum; return o; };
    const rgD = fN(rgA), bgD = fN(bgA), pgD = fN(pgA);
    out.sums = { rg: rgA.sum, bg: bgA.sum, pg: pgA.sum };
    // reformed gas H2O from water-gas shift equilibrium at the reformed gas temperature
    const K2 = Math.exp(lnK2(I.Tref + 273.15));
    const wRG = (rgD.CO2 || 0) * (rgD.H2 || 0) / Math.max((rgD.CO || 0) * K2, 1e-9);
    const rgW = Object.assign({}, rgD, { H2O: wRG }); const eRG = elOf(rgW);
    out.rgH2O = 100 * wRG / (1 + wRG);
    const eNGp = elOf(R.ngFeedC), eNGr = elOf(R.ngRawC), eH2 = elOf({ H2: 1 }), eH2O = elOf({ H2O: 1 }), eO2 = elOf(COMP.o2), eNGh = elOf(R.ngHvyC);
    const PGm = I.procGas, wPGmod = (L['102'].pct.H2O || 0) / 100, PGdry = PGm * (1 - wPGmod);
    // 1) reformer balance, per kmol wet reformed gas: unknowns X (dry PG), Y (process NG), W (PG water)
    const sr = I.superNG / PGdry, hr = (I.h2Feed || 0) / PGdry;
    const ePG = elAdd([1, elOf(pgD)], [sr, eNGr], [hr, eH2]);
    const s1 = solveLin([[ePG.C, eNGp.C, 0], [ePG.H, eNGp.H, 2], [ePG.O, eNGp.O, 1]], [eRG.C, eRG.H, eRG.O]);
    if (!s1 || s1[0] <= 0 || s1[1] <= 0) { out.msgs.push('Reformer balance has no physical solution: check the reformed and process gas analyses.'); return out; }
    const [X, Y, W] = s1, RGRAT = 1 / (X + W), PNRAT = Y / (X + W);
    out.ref = { pgH2Ocalc: 100 * W / (X + W), pgH2Omodel: 100 * wPGmod, RGrat: RGRAT, PNrat: PNRAT,
      B: { PG: PGm, RG: PGm * RGRAT, PNG: PGm * PNRAT }, C: { PG: I.feedNG / PNRAT, RG: I.feedNG / PNRAT * RGRAT, PNG: I.feedNG } };
    // 2) overall balance on the bustle gas dry analysis, per kmol wet PG: unknowns X3 (process NG), Y3 (dry BG), YP3 (BG water)
    const wPG = W / (X + W), q = v => (v || 0) / PGm;
    const ePGw = elAdd([1 - wPG, elOf(pgD)], [wPG, eH2O]);
    const Ein = elAdd([1, ePGw], [q(I.superNG), eNGr], [q(I.h2Feed), eH2], [q(I.enrichNG), eNGr], [q(I.o2), eO2], [q(I.h2Bustle), eH2], [-q(I.reheat), eRG]);
    const eB = elOf(bgD);
    const s2 = solveLin([[eNGp.C, -eB.C, 0], [eNGp.H, -eB.H, -2], [eNGp.O, -eB.O, -1]], [-Ein.C, -Ein.H, -Ein.O]);
    if (!s2 || s2[1] <= 0 || s2[2] < 0) { out.msgs.push('Overall balance has no physical solution: check the bustle gas analysis against the others.'); return out; }
    const [X3, Y3, YP3] = s2, BGrat = Y3 + YP3;
    out.ovr = { bgH2O: 100 * YP3 / BGrat, PNrat: X3, BGrat,
      B: { PG: PGm, PNG: PGm * X3, BG: PGm * BGrat }, C: { PG: I.feedNG / X3, PNG: I.feedNG, BG: I.feedNG / X3 * BGrat } };
    // bustle gas from the reformer balance: RG - reheat + enrichment NG + H2 + O2 (partial oxidation of CH4 adds 3 mol per mol O2)
    const fP = (I.poxPct != null ? I.poxPct : 22.58) / 100, addB = -I.reheat + I.enrichNG + (I.h2Bustle || 0) + I.o2 * (1 + 3 * fP);
    out.ref.B.BG = out.ref.B.RG + addB; out.ref.C.BG = out.ref.C.RG + addB;
    // 3) reduction furnace balance with bustle analysis (A) and the measured top gas: unknowns bustle flow, production, top gas water
    const bgW = Object.assign({}, bgD, { H2O: YP3 / Y3 }), eA = elOf(bgW);
    const TGFm = I.pdTGF > 0 ? I.pdTGF : L['141'].nm3, wTGF = (L['141'].pct.H2O || 0) / 100;
    const DRYk = (PGdry + TGFm * (1 - wTGF)) / NM3, eTG = elOf(pgD);
    const nRHm = fromNm3(rgW, I.reheat), nIn = add(fromNm3(R.ngHvyC, I.tzNG), fromNm3(R.ngHvyC, I.czNG || 0), nRHm), aIn = atoms(nIn);
    // per tonne DRI from the given metallization and carbon with the oxide chemistry
    const M = Math.min(Math.max(I.pdM, 50), 99.9) / 100, c = Math.min(Math.max(I.pdC, 0), 8) / 100;
    const fe2 = R.fe2o3Ox / 100, feo = I.feoOx / 100, FeT = (fe2 * 2 / 159.69 + feo / 71.85) * 1000, Oox = (fe2 * 3 / 159.69 + feo / 71.85) * 1000;
    const coatK = (I.coat || 0) / 100.087, G = I.gangue / 100 + coatK * 56.077 / 1000;
    const base = FeT * M * 55.845 / 1000 + FeT * (1 - M) * 71.85 / 1000 + G, dri = base / (1 - c);
    const orem = (Oox - FeT * (1 - M)) / dri, carb = c * dri * 1000 / 12.011 / dri, wat = ((I.loi || 0) + (I.moist || 0)) / 100 * 1000 / 18.015 / dri, cc = coatK / dri;
    const s3 = solveLin([[eA.C, cc - carb, 0], [eA.H, 2 * wat, -2], [eA.O, orem + wat + 2 * cc, -1]],
      [DRYk * eTG.C - aIn.C, DRYk * eTG.H - aIn.H, DRYk * eTG.O - aIn.O]);
    if (!s3 || s3[0] <= 0 || s3[1] <= 0) { out.msgs.push('Furnace balance has no physical solution: check the top gas analysis, metallization and carbon.'); return out; }
    const [Xb, TPH, YP] = s3, BGf = Xb * NM3, r = TPH / BGf;
    out.fur = { BG: BGf, TPH, topH2O: 100 * YP / (DRYk + YP), oxDri: 1 / dri, oremT: orem };
    out.methA = methCheck(fromNm3(bgW, BGf), I.Tburden || 850, K.Pbo + PATM, ngCeq);
    const est = [['Furnace balance (top gas flow)', TPH, BGf], ['Reformer balance, process gas meter right', r * out.ref.B.BG, out.ref.B.BG], ['Reformer balance, process NG meter right', r * out.ref.C.BG, out.ref.C.BG],
      ['Overall balance, process gas meter right', r * out.ovr.B.BG, out.ovr.B.BG], ['Overall balance, process NG meter right', r * out.ovr.C.BG, out.ovr.C.BG]];
    const v = est.map(x => x[1]), avg = v.reduce((a, b) => a + b, 0) / v.length, sd = Math.sqrt(v.reduce((a, b) => a + (b - avg) ** 2, 0) / (v.length - 1));
    Object.assign(out, { ok: true, est, avg, sd, rep: I.pdProd, dev: 100 * (avg - I.pdProd) / I.pdProd });
    const dPNG = 100 * (out.ref.B.PNG - I.feedNG) / I.feedNG;
    if (Math.abs(dPNG) > 3) out.msgs.push(`Process gas and process NG meters disagree by ${dPNG.toFixed(1)} % (reformer balance): one of them, or the reformed / process gas analysis, is off.`);
    if (Math.abs(out.dev) > 3) out.msgs.push(`Calculated production is ${Math.abs(out.dev).toFixed(1)} % ${out.dev < 0 ? 'below' : 'above'} reported: check the production weigher, product metallization/carbon, oxide T.Fe and the gas meters.`);
    if (Math.abs(out.ref.pgH2Ocalc - out.ref.pgH2Omodel) > 1.5) out.msgs.push(`Process gas H₂O from the reformer balance (${out.ref.pgH2Ocalc.toFixed(1)} %) differs from scrubber saturation (${out.ref.pgH2Omodel.toFixed(1)} %).`);
    return out;
  }

  function post(R, D) {
    const I = R.I, blend = R.blend, dryOx = R.dryOx, dryBasis = R.dryBasis, coatKmol = R.coatKmol, fe2o3Ox = R.fe2o3Ox, g = (n, T, P) => ({ nm3: tot(n) * NM3, T, P, pct: pct(n), mw: mwMix(n), lhv: tot(n) ? lhvMix(n) / tot(n) / NM3 / 4.1868 : 0, n });
    const L = {};
    L['101'] = g(R.top.n, R.top.T, R.PtopC);
    L['102'] = g(R.proc, I.Tps, R.Pscr);
    L['103'] = g(add(R.proc, R.rc, R.nSH), R.Tsuct, R.Ps);
    L['105'] = g(add(R.proc, R.rc, R.nSH), R.Tdis, R.PdC);
    L['108'] = g(R.rc, R.Tdis, R.PdC);
    L['112'] = g(R.procSH, R.Tdis, R.Pd - 0.010);
    L['SH'] = g(R.nSH, R.TngPre, 3.067);
    L['114'] = g(R.feed, R.TfgMix, R.Pd - 0.017);
    L['115'] = g(R.feed, R.TfgPre, R.Pd - 0.074);
    L['116'] = g(R.ref.out.n, I.Tref, R.PrefOut);
    L['37'] = g(R.nRH, I.reheatT ?? I.Tref, R.PrefOut);
    L['121'] = g(R.bn, R.Tb, R.Pbustle + 0.054);
    L['141'] = g(R.tgf, R.Tfs, R.Pscr);
    L['142'] = g(scale(R.tgf, 1 - R.beta), R.Tfs, R.Pscr);
    L['144'] = g(R.fr.fuel, R.Tfs, 0.104);
    L['307'] = g(R.nFeedNG, 25, 2.046);
    L['308'] = g(R.ngPre, 25, 3.1);
    L['309'] = g(R.ngPre, R.TngPre, 3.067);
    L['310'] = g(R.fr.ngF, 25, 0.273);
    L['311'] = g(R.nAuxNG, 25, 0.003);
    L['312'] = g(R.nEN, R.TngPre, 3.067);
    L['313'] = g(R.nTZ, I.tzT, 3.1);
    L['317'] = g(R.nCZ, 25, 3.1);
    L['403'] = g(R.airMain, R.TblowA, 0.124);
    L['404'] = g(R.airMain, R.TairCold, 0.110);
    L['405'] = g(R.airMain, R.TairHot, 0.059);
    L['410'] = g(R.nAuxAir, I.Tamb + 14, 0.100);
    L['FLUE'] = g(R.flueBox, R.Tflue, -0.003);
    L['220'] = g(R.sealFlueN, R.Tflue, -0.003);
    L['406'] = g(R.dil, R.TblowA, 0.11);
    L['HRIN'] = g(R.flueHR, R.Thr, -0.003);
    L['HROUT'] = g(R.flueHR, R.TflueOut, -0.008);
    L['209'] = g(R.stack, R.Tstack, 0);
    L['431'] = g(R.ejA, I.Tamb + 6, 0.096);
    L['493'] = g(R.nO2, 25, 3.067);
    L['H2F'] = g(R.nH2F, I.h2FeedT, R.Pd);
    L['H2B'] = g(R.nH2B, I.h2BustleT, R.Pbustle + R.dPport);
    L['233'] = g(R.nUS, 42, 0.393);

    const ngTotal = I.feedNG + R.xNG + I.auxNG + I.enrichNG + I.tzNG + I.czNG + I.superNG;
    const ngLHV = (lhvMix(R.nFeedNG) + lhvMix(add(R.fr.ngF, R.nAuxNG, R.nEN, R.nTZ, R.nCZ, R.nSH))) / 4.1868 / 1e6; // Gcal/h
    const ngHHVfac = 10239 / 9267;
    const prod = R.product;
    const kWtot = R.Wcomp + R.Wblow + R.Waux + R.Wej;
    const bn = pct(R.bn);
    const fe = pct(R.feed);
    const ac = atoms(R.feed);
    const K = {
      product: prod, hdri: R.hdri, hbi: R.hbi, disch: R.disch,
      topCO2dry: (() => { const n = R.top.n, t = tot(n) - (n.H2O || 0); return 100 * (n.CO2 || 0) / t; })(),
      topCH4dry: (() => { const n = R.top.n, t = tot(n) - (n.H2O || 0); return 100 * (n.CH4 || 0) / t; })(),
      insituPct: I.insitu, blend, gangueOx: I.gangue,
      Mfurn: 100 * R.M, Mprod: 100 * R.Mp, Mkin: 100 * R.Mkin, Meq: 100 * Math.min(R.rCap, 1), CfromCO: 100 * R.CfromCO / Math.max(R.Cdep, 1e-9), Cprod: 100 * R.mProd.C / R.disch,
      Tprod: R.Tprod, Ttop: R.top.T, Tb: R.Tb, Tref: I.Tref, Tflue: R.Tflue, Thr: R.Thr, TflueOut: R.TflueOut, Tstack: R.Tstack,
      quality: (bn.H2 + bn.CO) / (bn.H2O + bn.CO2), h2co: bn.H2 / bn.CO, bustleCH4: bn.CH4,
      bustleNm3t: tot(R.bn) * NM3 / prod,
      refDuty: R.ref.duty / 4.1868e6, refCH4: pct(R.ref.out.n).CH4, refConv: 100 * R.ref.conv,
      oxRatio: ((R.feed.H2O || 0) + (R.feed.CO2 || 0)) / hcCarbon(R.feed), sc: (R.feed.H2O || 0) / hcCarbon(R.feed),
      ngTotal, ngNm3t: ngTotal / prod, ngGcalt: ngLHV / prod, ngGJt: ngLHV * 4.1868 / prod, ngHHVGcalt: ngLHV * ngHHVfac / prod,
      Tint: R.Tint, Pint: R.Pint, Wgas1: R.Wgas1, Wgas2: R.Wgas2, Wbrake1: R.Wbrake1, Wbrake2: R.Wbrake2, compQ: tot(R.suct) * NM3, PsA: R.Ps + PATM, PdA: R.PdC + PATM, PdReq: R.Pd, Pthr: R.PdC - R.Pd, Ptop: R.PtopC, dsDP: 1000 * R.ds.dP, dsU: R.ds.u, dsQ: R.ds.Q, dsN: R.ds.nV, dsFrac: 100 * R.ds.frac, dsT: R.TfgMid,
      compMW: mwMix(R.suct), compHead: (I.compEta || 72.1) / 100 * (R.Wgas1 + R.Wgas2) * 3600 / Math.max(tot(R.suct) * mwMix(R.suct), 1) * 1000,
      o2Nm3t: I.o2 / prod, kW: kWtot, kWht: kWtot / prod, Wcomp: R.Wcomp, Wblow: R.Wblow, Wej: R.Wej,
      ngFuel: R.xNG, flare: tot(R.tgf) * (1 - R.beta) * NM3, tgfNm3: tot(R.tgf) * NM3,
      tgfLHV: L['141'].lhv, airMain: tot(R.airMain) * NM3, flueO2: 100 * Math.max(R.flueBox.O2 || 0, -1e9) / tot(R.flueBox), flueO2set: I.flueO2, dil: R.dilNm3, dilAuto: R.dilAuto, dilC02: R.dilC02, dilC03: R.dilC03, TairIn: R.TairIn, TairColdOut: R.TairCold, airBypass: 100 * R.fBy, ThrBefore: R.Thr0,
      condensate: R.condM3, makeup: R.makeup, Qscrub: R.Qscrub / 4.1868e6, TswOutPW: R.TswOutPW, Tpc: R.Tpc, TpwHot: R.TpwHot,
      Tfs: R.Tfs, Qmcw: R.Qmcw / 4.1868e6, Tmcws: R.Tmcws, Tmcwr: R.Tmcwr, TswOutMCW: R.TswOutMCW,
      solidsPonds: R.solidsWater, Pd: R.PdC, Ps: R.Ps, PR: R.PR, Pbustle: R.Pbustle, Tdis: R.Tdis, Tsuct: R.Tsuct,
      fuelFromNG: 100 * lhvMix(R.fr.ngF) / Math.max(lhvMix(R.fr.fuel), 1), rCap: R.rCap, etaEq: 100 * R.etaEq,
      oxideNet: R.mOx.Fe2O3 + R.mOx.FeO + R.mOx.G, FeTotOx: 100 * R.FeTot * 55.845 / 1000 / (R.mOx.Fe2O3 + R.mOx.FeO + R.mOx.G),
      iter: R.iter, Tair: R.TairHot, TfgPre: R.TfgPre, TngPre: R.TngPre,
      kFactor: (R.feed.CO || 0) * (R.feed.H2 || 0) / ((R.feed.H2O || 1e-9) * tot(R.feed)),
      ...(() => { // reducing gas utilisation
        const t = R.top.n, b = R.bn, red = n => (n.H2 || 0) + (n.CO || 0), ox = n => (n.H2O || 0) + (n.CO2 || 0);
        return { topOxDeg: 100 * ox(t) / (red(t) + ox(t)), utilNet: 100 * (1 - red(t) / red(b)), etaH2: 100 * (t.H2O || 0) / ((t.H2 || 0) + (t.H2O || 0)), etaCO: 100 * (t.CO2 || 0) / ((t.CO || 0) + (t.CO2 || 0)),
          redPerT: red(b) * NM3 / R.product, reqRatio: red(b) / Math.max(R.Orem, 1) }; })(),
      ...(() => { // carburizing potential of the bustle gas, at bustle and at 700 degC
        const P = R.Pbustle + PATM, a = carbonAct(R.bn, R.Tb, P), c = carbonAct(R.bn, 700, P);
        return { acCO: a.co, acCOH2: a.coh2, acCH4: a.ch4, acCO700: c.co, acCOH2700: c.coh2, acCH4700: c.ch4 }; })(),
      ...(() => { // heavy hydrocarbons in feed gas
        const f = R.feed, N = tot(f), c2 = ['C2H6', 'C3H8', 'C4H10', 'C5H12', 'C6H14'].reduce((s, k) => s + (f[k] || 0), 0), hc = hcCarbon(f);
        return { c2pct: 100 * c2 / N, c2Cshare: 100 * (hc - (f.CH4 || 0)) / hc }; })(),
      ...(() => { // catalyst activity: model approach and optional back-calculation from measured CH4
        const o = R.ref.out.n, N = tot(o), P = (R.PrefOut + PATM), out = { approach: R.dT1eff, approachDesign: R.cal.dT1, activity: 100 * R.cal.dT1 / R.dT1eff, measApproach: null, measActivity: null };
        if (I.measCH4 > 0) { const yCH4 = I.measCH4 / 100, y = k => (o[k] || 0) / N; const Q = y('CO') * y('H2') ** 3 * P * P / (yCH4 * y('H2O'));
          const Teq = 26830 / (30.114 - Math.log(Q)) - 273.15; out.measApproach = I.Tref - Teq; out.measActivity = 100 * R.cal.dT1 / Math.max(out.measApproach, 1); }
        return out; })(),
      sr: ((R.feed.H2O || 0) + (R.feed.CO2 || 0)) / hcCarbon(R.feed),
      refH2CO: (R.ref.out.n.H2 || 0) / (R.ref.out.n.CO || 1), refCO2: pct(R.ref.out.n).CO2,
      superNG: I.superNG,
      refCap: 100 * R.refCap, refLoad: 100 * R.load, dT1eff: R.dT1eff, sulfur: I.sulfur,
      ngRawLHV: lhvMix(fromNm3(R.ngRawC, NM3)) / NM3 / 4.1868, ngFeedLHV: lhvMix(fromNm3(R.ngFeedC, NM3)) / NM3 / 4.1868,
      dPmbar: 1000 * R.erg.dP, dPportMbar: 1000 * R.dPport, dPfurn: R.erg.dP, dPgrad: 1e5 * R.erg.dP / I.rzH / 1000, drag: 100 * R.erg.maxR, zDrag: R.erg.zMax, uBot: R.erg.uBot, uTop: R.erg.uTop, viscFrac: 100 * R.erg.viscFrac,
      vPort: R.vPort, dPport: R.dPport, Pbo: R.Pbustle + R.dPport,
      h2Total: I.h2Feed + I.h2Bustle, h2Nm3t: (I.h2Feed + I.h2Bustle) / prod,
      h2Gcalt: (I.h2Feed + I.h2Bustle) / NM3 * LHV.H2 / 4.1868e6 / prod,
      energyGcalt: ngLHV / prod + (I.h2Feed + I.h2Bustle) / NM3 * LHV.H2 / 4.1868e6 / prod,
      co2t: ((R.stack.CO2 || 0) + atoms(scale(R.tgf, 1 - R.beta)).C) * 44.01 / 1000 / prod
    };
    const S = {
      '914': Object.assign({ t: I.oxide, T: 25, Gt: I.gangue, FeT: fe2o3Ox * 111.69 / 159.69 + I.feoOx * 55.845 / 71.844, FeO: I.feoOx },
        blend ? { SiO2: blend.Si, Al2O3: blend.Al, CaO: blend.Ca, MgO: blend.Mg, P: blend.P, S: blend.S, Oth: blend.others, B2: blend.Ca / Math.max(blend.Si, 1e-9) } : {}), '915': { t: R.lossT, T: R.top.T }, '931': { t: K.oxideNet, T: R.top.T },
      '933': { t: R.mRZ.Fe + R.mRZ.FeO + R.mRZ.G + R.mRZ.C, T: R.Trz, M: 100 * R.M, C: 100 * R.mRZ.C / (R.mRZ.Fe + R.mRZ.FeO + R.mRZ.G + R.mRZ.C) },
      '950': Object.assign({ t: R.disch, T: R.Tprod }, R.prodComp(R.M), (() => {
        const o = { Gt: 100 * R.mProd.G / R.disch };
        if (!blend) return o;
        const f = dryOx / dryBasis, cao = coatKmol * 56.077 / 1000;
        const m = { SiO2: f * blend.Si, Al2O3: f * blend.Al, CaO: f * blend.Ca + cao, MgO: f * blend.Mg, P: f * blend.P, S: f * blend.S * (I.sToProd ?? 50) / 100 };
        let s = 0; for (const k in m) { s += m[k]; o[k] = 100 * m[k] / R.disch; }
        o.Oth = 100 * (R.mProd.G - s) / R.disch; o.B2 = m.CaO / Math.max(m.SiO2, 1e-9);
        return o; })()),
      '951': { t: R.hbDust, T: R.Tprod }, '952': Object.assign({ t: R.hbi, T: 100 }, R.prodComp(R.Mp)),
      '953': { t: R.bsgDust, T: R.Tprod }, '955': { t: R.fines, T: 70 },
      '956': Object.assign({ t: R.hdri, T: R.Tprod - 30 }, R.prodComp(R.Mp))
    };
    // alarms vs balance maxima & operating guidance
    const A = R.warn.slice();
    const chk = (cond, lvl, msg) => { if (cond) A.push({ lvl, msg }); };
    chk(I.PscrOn && I.PscrSet >= R.PtopC, 'warn', `Scrubber pressure ${(+I.PscrSet).toFixed(3)} barg is not below furnace top pressure ${R.PtopC.toFixed(3)} barg.`);
    chk(I.PboOn && R.PtopC < 0.05, 'alarm', `Bustle inlet pressure ${(+I.PboSet).toFixed(3)} barg is too low to push the bustle gas through the furnace: top pressure would be ${R.PtopC.toFixed(3)} barg.`);
    chk(R.infeasible, 'alarm', 'Process gas demand exceeds available top gas: top gas fuel driven to minimum. Reduce process gas flow (FC on line 112) or raise reducing gas generation.');
    chk(K.Tb > 1050, 'alarm', `Bustle gas ${K.Tb.toFixed(0)} °C above design max 1050 °C (line 13).`);
    chk(K.Tb > 1000 && K.Tb <= 1050, 'warn', `Bustle gas ${K.Tb.toFixed(0)} °C: clustering/sticking risk above ~1000 °C.`);
    chk(I.Tref > 1000, 'alarm', 'Reformed gas temperature above design max 1000 °C (line 9).');
    chk(K.Tflue > 1200, 'alarm', `Reformer flue gas ${K.Tflue.toFixed(0)} °C above 1200 °C.`);
    chk(K.Thr > 1175, 'alarm', 'Heat recovery inlet above 1175 °C.');
    chk(!(I.hrAuto ?? 1) && R.Thr > I.hrSP + 0.5, 'alarm', `Heat recovery inlet ${R.Thr.toFixed(0)} °C above the ${(+I.hrSP).toFixed(0)} °C limit: TC-C02 is in manual and the set dilution air is not enough.`);
    chk(R.dilC02 > 1, 'warn', `TC-C02 is adding ${R.dilC02.toFixed(0)} Nm³/h dilution air on top of the set flow to hold the heat recovery inlet at ${I.hrSP.toFixed(0)} °C.`);
    chk(R.dilC03 > 1, 'warn', `TC-C03 is adding ${R.dilC03.toFixed(0)} Nm³/h dilution air to hold hot combustion air at ${(+I.hotAirSP).toFixed(0)} °C.`);
    chk(K.TflueOut > 530, 'alarm', `Flue gas out of heat recovery ${K.TflueOut.toFixed(0)} °C above max 530 °C.`);
    chk(K.Tair > 700, 'alarm', `Combustion air preheat ${K.Tair.toFixed(0)} °C above max 700 °C (line 23).`);
    chk(K.TfgPre > 600, 'alarm', `Feed gas preheat ${K.TfgPre.toFixed(0)} °C above max 600 °C (line 8).`);
    chk(K.TngPre > 425, 'warn', `NG preheat ${K.TngPre.toFixed(0)} °C above max 425 °C (line 30).`);
    chk(K.Ttop > 800, 'alarm', 'Top gas temperature above design max 800 °C.');
    chk(K.Ttop < 250, 'warn', `Top gas ${K.Ttop.toFixed(0)} °C is low: risk of poor upper-zone heating.`);
    chk(K.Tdis > 288, 'alarm', `Compressor discharge ${K.Tdis.toFixed(0)} °C above max 288 °C.`);
    chk(L['112'].nm3 > 215600, 'warn', 'Process gas to feed mixer above design max 215,600 Nm³/h (line 6).');
    chk(L['114'].nm3 > 249500, 'warn', 'Feed gas above design max 249,500 Nm³/h (line 7).');
    chk(L['121'].nm3 > 348700, 'warn', 'Bustle gas above design max 348,700 Nm³/h (line 13).');
    chk(K.airMain + K.dil > 295800, 'alarm', `CP-B01 air ${(K.airMain + K.dil).toFixed(0)} Nm³/h exceeds max 295,800 (line 22).`);
    chk(R.xNG > 10000, 'alarm', `NG to top gas fuel ${R.xNG.toFixed(0)} Nm³/h exceeds max 10,000 (line 18).`);
    chk(K.flare > 1, 'warn', `Surplus top gas fuel ${K.flare.toFixed(0)} Nm³/h to flare — reformer heat demand below top-gas fuel supply.`);
    chk(K.flare > 60000, 'alarm', 'Top gas to flare exceeds 60,000 Nm³/h.');
    if (I.CO2meas > 0) chk(Math.abs(K.topCO2dry - I.CO2meas) > 1, 'warn', `Top gas CO₂ model ${K.topCO2dry.toFixed(2)} % dry vs measured ${I.CO2meas.toFixed(2)} %: check feed chemistry, metallization, carbon or gas flows.`);
    chk(K.Mprod < 92, 'warn', `Metallization ${K.Mprod.toFixed(1)} % below 92 %.`);
    chk(K.Cprod < 1.0, 'warn', `Product carbon ${K.Cprod.toFixed(2)} % low (<1.0 %): raise transition-zone NG or bustle CH4.`);
    chk(K.Cprod > 3.0, 'warn', `Product carbon ${K.Cprod.toFixed(2)} % high (>3.0 %).`);
    chk(K.refCH4 > 2.5, 'warn', `Reformed gas CH4 slip ${K.refCH4.toFixed(2)} % high.`);
    chk(K.refCO2 < I.minRefCO2, 'warn', `Reformed gas CO₂ ${K.refCO2.toFixed(2)} % below the minimum ${I.minRefCO2.toFixed(2)} %.`);
    chk(K.refH2CO < I.minRefH2CO, 'warn', `Reformed gas H₂/CO ${K.refH2CO.toFixed(2)} below the minimum ${I.minRefH2CO.toFixed(2)}.`);
    chk(I.Tref < I.minTref, 'alarm', `Reformed gas temperature ${I.Tref.toFixed(0)} °C below the minimum ${I.minTref.toFixed(0)} °C.`);
    chk(K.c2pct > I.maxC2, 'warn', `C₂+ hydrocarbons ${K.c2pct.toFixed(2)} % in feed gas above ${I.maxC2.toFixed(2)} %: heavy hydrocarbon carbon risk on the catalyst.`);
    chk(K.measActivity != null && K.measActivity < 70, 'warn', `Back-calculated catalyst activity ${(K.measActivity || 0).toFixed(0)} % of design (approach ${(K.measApproach || 0).toFixed(0)} K).`);
    chk(K.kFactor > 0.74, 'alarm', `Feed gas K-factor ${K.kFactor.toFixed(2)} above 0.74: carbon deposition from CO likely on the reformer catalyst.`);
    chk(K.kFactor > 0.70 && K.kFactor <= 0.74, 'warn', `Feed gas K-factor ${K.kFactor.toFixed(2)} near the 0.74 limit (typical 0.4 to 0.7).`);
    chk(K.sr < 1.25, 'alarm', `Stoichiometric ratio ${K.sr.toFixed(2)} well below the typical 1.37: high tendency to form carbon from CO.`);
    chk(K.sr >= 1.25 && K.sr < 1.32, 'warn', `Stoichiometric ratio ${K.sr.toFixed(2)} below the typical 1.37.`);
    chk(K.h2co < 1.45, 'warn', `Bustle H₂/CO ${K.h2co.toFixed(2)} below the usual 1.5 to 1.6: feed gas water may be low, raising the K-factor.`);
    chk(K.bustleCH4 > 4.5, 'warn', 'Bustle CH4 above ~4.5 %: in-furnace reforming may chill the burden.');
    chk(I.o2 > 4950, 'alarm', 'O₂ injection above design max 4,950 Nm³/h (line 35).');
    chk(I.enrichNG > 14200, 'alarm', 'Enrichment NG above max 14,200 Nm³/h (line 19).');
    chk(I.tzNG > 6000, 'alarm', 'Transition zone NG above max 6,000 Nm³/h (line 20).');
    chk(I.superNG > 8000, 'alarm', 'NG superheat to compressor above max 8,000 Nm³/h (line 31).');
    chk(K.Tsuct > 83, 'warn', `Compressor suction ${K.Tsuct.toFixed(0)} °C above max 83 °C (line 32).`);
    chk(K.TswOutPW > 49, 'warn', `Sea water return ${K.TswOutPW.toFixed(1)} °C above 49 °C max.`);
    chk(I.PdOn && K.Pthr < -0.005, 'alarm', `Set compressor discharge ${(+I.PdSet).toFixed(3)} barg is below the ${K.PdReq.toFixed(3)} barg the loop needs at this flow: the process gas flow cannot be delivered.`);
    chk(I.dsN > 2, 'warn', `All three desulfurization vessels in service: no standby vessel.`);
    chk(K.dsDP > 150, 'warn', `Desulfurization vessel ΔP ${K.dsDP.toFixed(0)} mbar, well above the 85–110 mbar normally seen.`);
    chk(I.airOn && K.flueO2 < 0.5, 'alarm', `Flue O₂ ${K.flueO2.toFixed(2)} % with main air fixed at ${Math.round(I.airSet).toLocaleString('en-US')} Nm³/h: not enough air for complete combustion.`);
    chk(I.airOn && K.flueO2 > 4, 'warn', `Flue O₂ ${K.flueO2.toFixed(2)} %: excess air is costing reformer efficiency.`);
    chk(K.Pd > 2.454, 'alarm', `Compressor discharge ${K.Pd.toFixed(2)} barg above max 2.454 barg (line 4).`);
    chk(K.compQ > 244639, 'alarm', `Compressor suction ${Math.round(K.compQ).toLocaleString('en-US')} Nm³/h wet above data-sheet maximum 244,639 (case A).`);
    chk(K.compQ > 232876 && K.compQ <= 244639, 'warn', `Compressor suction ${Math.round(K.compQ).toLocaleString('en-US')} Nm³/h wet above data-sheet normal 232,876.`);
    chk(K.PdA > 3.599, 'warn', `Compressor discharge ${K.PdA.toFixed(3)} bar a above data-sheet maximum 3.599 bar a (case A).`);
    chk(Math.max(K.Wbrake1, K.Wbrake2) > 6807, 'warn', `Compressor brake power ${Math.round(Math.max(K.Wbrake1, K.Wbrake2))} kW per machine above data-sheet maximum 6,807 kW (case A).`);
    chk(K.drag > 85, 'alarm', `Gas drag reaches ${K.drag.toFixed(0)} % of burden weight at ${K.zDrag.toFixed(1)} m above the bustle: high risk of burden hanging or fluidization.`);
    chk(K.drag > 70 && K.drag <= 85, 'warn', `Gas drag reaches ${K.drag.toFixed(0)} % of burden weight at ${K.zDrag.toFixed(1)} m above the bustle: approaching hanging/fluidization territory.`);
    chk(K.dPfurn > 1.40, 'warn', `Reduction zone ΔP ${(1000 * K.dPfurn).toFixed(0)} mbar is well above the design value.`);
    chk(I.h2Feed > 0 && K.oxRatio < 1.10, 'warn', 'H₂ in feed gas pushes reforming backwards; check reformed gas CH₄ slip.');
    chk(I.sulfur > 5 && I.sulfur <= 20, 'warn', `Feed gas sulfur ${I.sulfur.toFixed(1)} ppmv: reforming capacity down to ${K.refCap.toFixed(0)} % of clean catalyst.`);
    chk(I.sulfur > 20, 'alarm', `Feed gas sulfur ${I.sulfur.toFixed(1)} ppmv: reforming capacity ${K.refCap.toFixed(0)} %, catalyst load ${K.refLoad.toFixed(0)} % of capacity.`);
    chk(K.refLoad > 110, 'warn', `Reformer running at ${K.refLoad.toFixed(0)} % of its sulfur-adjusted capacity: expect rising CH₄ slip.`);

    // ---- normalized pressure drops (Midrex SuperData convention) ----
    {
      const bg = L['121'], dPf = (K.Pbo - R.PtopC) * 1000, Q = bg.nm3 * 0.6221, Pf = ((K.Pbo + R.PtopC) / 2 + PATM) * 14.5038, TR = (R.Tb + 273.15) * 1.8, SG = bg.mw / 28.964;
      K.dPfurnMeas = dPf; K.dPnormF = dPf * (211500 / Q) ** 1.65 * (Pf / 36.45) * (1977 / TR) * (0.46 / SG) ** 0.65;
      const fg = L['115'], rg = L['116'], dPr = (R.PrefIn - R.PrefOut) * 1000, nT = I.refTubes || 480, fD = (I.refTubeD || 250) <= 210 ? 220 / 288 : 1;
      const Pr = (R.PrefIn + R.PrefOut) / 2 + PATM, SGr = (fg.mw + rg.mw) / 2 / 28.964;
      K.dPrefMeas = dPr; K.dPnormR = dPr * (410 * fD / (fg.nm3 / nT)) ** 1.85 * (Pr / 2.573) * (1025.15 / (fg.T / 3 + 2 * I.Tref / 3 + 273.15)) * (0.55 / SGr) ** 0.85;
    }
    // ---- methanation check on the model bustle gas at the average burden temperature ----
    const ngCeq = (() => { const c = R.ngRawC, s = tot(c); let C = 0; for (const k in c) C += c[k] * ((ATOMS[k] || {}).C || 0); return C / s; })();
    K.meth = methCheck(R.bn, I.Tburden || 850, K.Pbo + PATM, ngCeq);
    K.methNG = K.meth ? K.meth.extraNm3 : null; K.methEq = K.meth ? K.meth.eq : null;
    // ---- plant data check (SuperData-style element balances on measured analyses) ----
    if (I.pdOn) K.pd = plantCheck(I, R, L, K, ngCeq);
    return { L, K, S, alarms: A, raw: R };
  }

  root.MidrexSim = { simulate, DEFAULTS, CAL, COMP, NM3, SP, SIEVE, sulfurCap, util: { d32, muMix,  Hstream, TfromH, hs, uaFromDesign, fromNm3, tot, pct, add, scale, reformer, psat, atoms } };
})(typeof module !== 'undefined' ? module.exports : window);
