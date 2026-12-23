/*!
 * pbpk-course, the calculation. No DOM, so it runs in Node and in the browser alike.
 *
 * Three compartments, a dose of 1 into plasma at t = 0:
 *   dCp/dt = -(CLrenal + CLhepatic + CLin) Cp / Vp
 *   dCb/dt = (CLin Cp - CLout Cb - CLglymph Cb) / Vb - kUp Cb + kEx Cl
 *   dCl/dt = kUp Cb - kEx Cl
 * The system is linear with constant coefficients, so it is solved here in closed form (no step size, no tolerance):
 * plasma decays as one exponential, and brain and lysosome are the response of a 2x2 system to that exponential.
 * The rate constants, the permeability expression, the window and the summary values follow the original calculation,
 * which integrated the same equations numerically. MIT licence.
 */

import { sha256 } from './sha256.js';

export const VERSION = '1.0.1'; // the same as package.json; a test keeps the two equal
export const DEFAULTS = Object.freeze({
  vPlasma: 3.0, // L
  vBrain: 1.35, // L
  clRenal: 0.1, // L/h
  clHepatic: 0.5, // L/h
  bbbSA: 160, // cm2, a lumped parameter, not the anatomical area
  efflux: 1.2, // CLout / CLin
  glymphBase: 3.0, // mL/min at MW 200
  glymphExp: 0.3, // CLglymph = base x (MW / 200)^-exp
  kUp: 0.2, // 1/h, brain to lysosome
  kEx: 0.05, // 1/h, lysosome to brain
  tEnd: 24, // h
});
export const POINTS = 500; // grid of the summary values, t = tEnd x i / 499
export const WINDOW = 0.2; // the last fifth of the run
export const CLASS_LIMITS = Object.freeze({ high: 0.3, moderate: 0.1 });
export const RANGES = Object.freeze({ logp: [-4, 9], tpsa: [0, 250], mw: [50, 900] });
// Across the window the ratio of brain to plasma counts as flat when it changes by less than this factor.
export const FLAT_LIMIT = 1.1;
// The original calculation adds this to the plasma mean so that the ratio never divides by zero. Where the plasma mean in
// the window is below GUARD_FLOOR (1000 times the guard, so the guard is worth 0.1% or more of the denominator), the number
// is set by that constant and not by the model; the summary says so (`guarded`).
export const GUARD = 1e-12;
export const GUARD_FLOOR = 1e-9;
/** Half-life in hours of a first-order rate constant in 1/h. */
export const halfLife = (k) => Math.LN2 / k;

const finite = (x) => typeof x === 'number' && Number.isFinite(x);
const missing = (x) => x === null || x === undefined;

/** Passive permeability in cm/s from logP and TPSA: log10 Pm = 0.53 logP - 0.012 TPSA - 6.1. */
export function permeability(logp, tpsa) {
  return 10 ** (0.53 * logp - 0.012 * tpsa - 6.1);
}

/** Glymphatic clearance in mL/min: base x (MW / 200)^-exp. */
export function glymphClearance(mw, base = DEFAULTS.glymphBase, exp = DEFAULTS.glymphExp) {
  return base * (mw / 200) ** -exp;
}

/** Fill in the system parameters and check them. Throws a RangeError that says which one is wrong. */
export function withDefaults(p) {
  if (missing(p)) p = {};
  else if (typeof p !== 'object' || Array.isArray(p)) throw new RangeError('the system parameters must be an object');
  const out = { ...DEFAULTS };
  for (const k of Object.keys(DEFAULTS)) if (!missing(p[k])) out[k] = p[k];
  for (const k of ['vPlasma', 'vBrain', 'bbbSA', 'efflux', 'glymphBase', 'kUp', 'kEx', 'tEnd']) {
    if (!finite(out[k]) || !(out[k] > 0)) throw new RangeError(`${k} must be a positive number`);
  }
  for (const k of ['clRenal', 'clHepatic', 'glymphExp']) {
    if (!finite(out[k]) || out[k] < 0) throw new RangeError(`${k} must be zero or positive`);
  }
  return out;
}

/**
 * The rate constants of one molecule. `mol` is { mw, logp, tpsa } or { mw, pm } with pm in cm/s.
 * Returns the permeability, the clearances in L/h and the three rates that set the shape of the course.
 */
export function rates(mol, params) {
  const p = withDefaults(params);
  if (!mol || typeof mol !== 'object') throw new RangeError('the molecule must be an object with mw and either logp and tpsa or pm');
  if (!finite(mol.mw) || !(mol.mw > 0)) throw new RangeError('mw must be a positive number');
  let pm;
  if (!missing(mol.pm)) {
    if (!finite(mol.pm) || !(mol.pm >= 0)) throw new RangeError('pm must be zero or a positive number (cm/s)');
    pm = mol.pm;
  } else {
    if (!finite(mol.logp) || !finite(mol.tpsa)) throw new RangeError('give logp and tpsa as numbers, or pm in cm/s');
    if (mol.tpsa < 0) throw new RangeError('tpsa cannot be negative');
    pm = permeability(mol.logp, mol.tpsa);
  }
  const glymphMLmin = glymphClearance(mol.mw, p.glymphBase, p.glymphExp);
  const clIn = (pm * p.bbbSA * 3600) / 1000;
  const clOut = clIn * p.efflux;
  const clGlymph = (glymphMLmin / 1000) * 60;
  const lambda = -(p.clRenal + p.clHepatic + clIn) / p.vPlasma; // plasma decay, per hour
  const a = (clOut + clGlymph) / p.vBrain + p.kUp;
  const disc = Math.sqrt((a - p.kEx) ** 2 + 4 * p.kUp * p.kEx);
  const mu1 = (-(a + p.kEx) + disc) / 2; // the slower brain-lysosome mode
  const mu2 = (-(a + p.kEx) - disc) / 2;
  const all = { pm, glymphMLmin, clIn, clOut, clGlymph, lambda, a, mu1, mu2 };
  for (const [k, v] of Object.entries(all)) {
    if (!finite(v)) throw new RangeError(`these values give a ${k} outside the range of double precision`);
  }
  return { ...all, p };
}

// (exp(lambda t) - exp(mu t)) / (lambda - mu), also where lambda and mu are equal or nearly so
function phi(lambda, mu, t) {
  const d = lambda - mu;
  const em = Math.exp(mu * t);
  if (Math.abs(d * t) < 1e-9) return t * em * (1 + (d * t) / 2);
  return (em * Math.expm1(d * t)) / d;
}

/** Concentrations [Cp, Cb, Cl] at time t (h), for a dose of 1. */
export function concentrationsAt(r, t) {
  const { p, lambda, a, mu1, mu2 } = r;
  const cp0 = 1 / p.vPlasma;
  const f1 = (r.clIn / p.vBrain) * cp0;
  const g1 = phi(lambda, mu1, t) / (mu1 - mu2);
  const g2 = phi(lambda, mu2, t) / (mu2 - mu1);
  const cb = f1 * ((-a - mu2) * g1 + (-a - mu1) * g2);
  const cl = f1 * p.kUp * (g1 + g2);
  return [cp0 * Math.exp(lambda * t), cb, cl];
}

/** The course on the grid of the original calculation: 500 points from 0 to tEnd. */
export function trajectory(mol, params) {
  const r = rates(mol, params);
  const n = POINTS;
  const t = new Array(n), cp = new Array(n), cb = new Array(n), cl = new Array(n), ratio = new Array(n);
  for (let i = 0; i < n; i++) {
    t[i] = (r.p.tEnd * i) / (n - 1);
    [cp[i], cb[i], cl[i]] = concentrationsAt(r, t[i]);
    ratio[i] = cp[i] > 0 ? cb[i] / cp[i] : NaN; // NaN only where plasma has underflowed to zero
  }
  let cbMax = 0, clMax = 0;
  for (let i = 0; i < n; i++) {
    if (!finite(cp[i]) || !finite(cb[i]) || !finite(cl[i])) throw new RangeError('the course cannot be computed for these values (a concentration is not a finite number)');
    cbMax = Math.max(cbMax, cb[i]);
    clMax = Math.max(clMax, cl[i]);
  }
  // The closed form is a difference of exponentials. A value below zero by more than rounding error would mean it has lost its accuracy.
  for (let i = 0; i < n; i++) {
    if (cp[i] < 0 || cb[i] < -1e-9 * cbMax || cl[i] < -1e-9 * clMax) {
      throw new RangeError('the course cannot be computed for these values (a concentration came out negative)');
    }
  }
  return { r, t, cp, cb, cl, ratio };
}

const mean = (a, from) => {
  let s = 0;
  for (let i = from; i < a.length; i++) s += a[i];
  return s / (a.length - from);
};

/** The class of a Kp,uu value: HIGH from 0.3, MODERATE from 0.1, otherwise LOW. */
export function classify(kpuu) {
  return kpuu >= CLASS_LIMITS.high ? 'HIGH' : kpuu >= CLASS_LIMITS.moderate ? 'MODERATE' : 'LOW';
}

/**
 * The summary values, read off as the original calculation does:
 *   kpuu   mean brain over mean plasma on the last fifth of the grid
 *   tHalf  from the fall of brain across that window (null if brain does not fall)
 *   cmax   largest brain value on the grid
 *   lysoSS mean lysosome over the window
 * plus what the window hides: the ratio at its start and end and the rate at which the ratio grows.
 */
export function summarize(tr) {
  const { r, t, cp, cb, cl, ratio } = tr;
  const from = Math.floor((1 - WINDOW) * POINTS + 1e-9);
  const plasmaWindow = mean(cp, from);
  const kpuu = mean(cb, from) / (plasmaWindow + GUARD);
  const first = cb[from], last = cb[cb.length - 1];
  const tHalf = last > 0 && first > last ? 0.693 / (Math.log(first / (last + GUARD)) / (0.2 * r.p.tEnd) + GUARD) : null;
  const ratioStart = ratio[from], ratioEnd = ratio[ratio.length - 1];
  return {
    kpuu, class: classify(kpuu), tHalf, plasmaWindow, guarded: !(plasmaWindow >= GUARD_FLOOR), cmax: Math.max(...cb), lysoSS: mean(cl, from), glymph: r.glymphMLmin,
    windowStart: t[from], windowEnd: t[t.length - 1], ratioStart, ratioEnd, ratioGrowth: ratioStart > 0 ? ratioEnd / ratioStart : null, // null: brain stays empty, there is no ratio to compare
    kPlasma: -r.lambda, kSlow: -r.mu1, // the ratio grows as exp((kPlasma - kSlow) t) once plasma falls faster than the slow brain mode
    ratioGrowthRate: -r.lambda + r.mu1,
  };
}

/** The values as the original calculation stores them: Kp,uu to 4 decimals, half-life to 2, Cmax and lysosome to 6, glymphatic to 4. */
export function stored(s) {
  const round = (x, d) => (x === null ? null : Number(x.toFixed(d)));
  return { kpuu: round(s.kpuu, 4), tHalf: round(s.tHalf, 2), cmax: round(s.cmax, 6), lysoSS: round(s.lysoSS, 6), glymph: round(s.glymph, 4), class: s.class };
}

/** One call for everything: { trajectory, summary }. */
export function course(mol, params) {
  const tr = trajectory(mol, params);
  return { ...tr, summary: summarize(tr) };
}

/** Kp,uu read off the same way, for other run lengths: how much the number depends on the horizon. */
export function horizonTable(mol, params, hours = [6, 12, 24, 48, 96]) {
  return hours.map((h) => ({ tEnd: h, kpuu: summarize(trajectory(mol, { ...params, tEnd: h })).kpuu }));
}

/**
 * Check a list of molecules: a name, mw, and either logp and tpsa or pm (cm/s).
 * Returns { ok, errors, compounds }.
 */
export function validateCompounds(list) {
  const errors = [];
  const compounds = [];
  if (!Array.isArray(list)) return { ok: false, errors: ['the file must hold a list of molecules'], compounds };
  list.forEach((c, i) => {
    const at = `entry ${i + 1}${c && c.name ? ` (${c.name})` : ''}`;
    if (!c || typeof c !== 'object') return errors.push(`${at}: not an object`);
    if (typeof c.name !== 'string' || !c.name.trim()) return errors.push(`${at}: a name is needed`);
    if (!finite(c.mw) || !(c.mw > 0)) return errors.push(`${at}: mw must be a positive number`);
    const hasPm = !missing(c.pm_cm_s);
    if (hasPm) {
      if (!finite(c.pm_cm_s) || !(c.pm_cm_s > 0)) return errors.push(`${at}: pm_cm_s must be a positive number`);
    } else if (!finite(c.logp) || !finite(c.tpsa)) {
      return errors.push(`${at}: give logp and tpsa, or pm_cm_s`);
    } else if (c.tpsa < 0) {
      return errors.push(`${at}: tpsa cannot be negative`);
    }
    compounds.push({ ...c, name: c.name.trim() });
  });
  return { ok: errors.length === 0, errors, compounds };
}

/**
 * Whether the working molecule `mol` (in the format of the list) no longer has the numbers of the list entry `base` it
 * was picked from. The component uses it to say "custom values" in the picker once a slider or set() has changed them,
 * instead of going on showing the name of a molecule whose numbers are no longer on the screen.
 */
export function isEdited(mol, base) {
  if (!base || !mol) return false;
  const same = (a, b) => a === b || (a !== a && b !== b);
  return ['name', 'mw', 'logp', 'tpsa', 'pm_cm_s'].some((k) => !same(mol[k] ?? null, base[k] ?? null));
}

/** The molecule object that rates() and trajectory() take, from an entry of the list. */
export function toMol(c) {
  return finite(c.pm_cm_s) ? { mw: c.mw, pm: c.pm_cm_s } : { mw: c.mw, logp: c.logp, tpsa: c.tpsa };
}

// Keys sorted at every level, so the same content always gives the same text.
function canonical(x) {
  if (Array.isArray(x)) return `[${x.map(canonical).join(',')}]`;
  if (x && typeof x === 'object') return `{${Object.keys(x).sort().map((k) => `${JSON.stringify(k)}:${canonical(x[k])}`).join(',')}}`;
  return JSON.stringify(x);
}

/**
 * The record of one calculation: what went in, what the model was, and a SHA-256 of each as canonical JSON.
 * I left out the date and the machine on purpose, so the same input gives the same record anywhere; the
 * `modelSha256` changes when a constant, an expression or the way the summary is read off changes.
 * Throws the same RangeError as course() for input that cannot be computed.
 */
export function provenance(mol, params) {
  const r = rates(mol, params);
  const input = { mw: mol.mw, ...(finite(mol.pm) ? { pm_cm_s: mol.pm } : { logp: mol.logp, tpsa: mol.tpsa }), system: r.p };
  const model = {
    solver: 'closed form, 2x2 response to the plasma exponential',
    permeability: 'log10 Pm = 0.53 logP - 0.012 TPSA - 6.1 (cm/s)',
    clearanceIn: 'CLin = Pm x bbbSA x 3.6 (L/h)',
    glymphatic: 'CLglymph = base x (MW / 200)^-exp (mL/min)',
    points: POINTS, window: WINDOW, guard: GUARD, guardFloor: GUARD_FLOOR, flatLimit: FLAT_LIMIT, classLimits: CLASS_LIMITS, ranges: RANGES,
    tHalf: '0.693 / (ln(Cb first / (Cb last + guard)) / (0.2 tEnd) + guard)',
  };
  return { tool: 'pbpk-course', version: VERSION, input, inputSha256: sha256(canonical(input)), model, modelSha256: sha256(canonical(model)) };
}
