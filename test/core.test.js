import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import {
  DEFAULTS, POINTS, WINDOW, CLASS_LIMITS, permeability, glymphClearance, withDefaults, rates, concentrationsAt, trajectory,
  summarize, stored, course, horizonTable, classify, validateCompounds, toMol, FLAT_LIMIT, halfLife, isEdited,
} from '../src/core.js';

const golden = JSON.parse(readFileSync(new URL('./golden.json', import.meta.url), 'utf8'));
const mol = (c) => (c.pm !== null && c.pm !== undefined ? { mw: c.mw, pm: c.pm } : { mw: c.mw, logp: c.logp, tpsa: c.tpsa });
// Where the reference is the exact solution (matrix exponential) the closed form must agree to rounding error.
// Where it is a numerical integration (RK45 with rtol 1e-6, atol 1e-9) the agreement is that of the integration.
const tol = (c) => (c.method === 'expm' ? { rel: 1e-8, abs: 1e-14 } : { rel: 3e-4, abs: 3e-9 });
const close = (got, want, t, msg) => assert.ok(Math.abs(got - want) <= t.abs + t.rel * Math.abs(want), `${msg}: ${got} vs ${want}`);

test('defaults and the grid are those of the original calculation', () => {
  assert.deepEqual({ ...DEFAULTS, tEnd: undefined }, { ...golden.defaults, tEnd: undefined });
  assert.equal(DEFAULTS.tEnd, 24);
  assert.equal(POINTS, 500);
  assert.equal(WINDOW, 0.2);
  assert.deepEqual({ ...CLASS_LIMITS }, { high: 0.3, moderate: 0.1 });
});

test('permeability and glymphatic clearance expressions', () => {
  assert.equal(permeability(0, 0), 10 ** -6.1);
  close(permeability(2, 50), 10 ** (1.06 - 0.6 - 6.1), { rel: 1e-14, abs: 0 }, 'logPm');
  assert.equal(glymphClearance(200), 3);
  close(glymphClearance(400), 3 * 2 ** -0.3, { rel: 1e-14, abs: 0 }, 'MW 400');
  close(glymphClearance(400, 10, 0.6), 10 * 2 ** -0.6, { rel: 1e-14, abs: 0 }, 'other base and exponent');
  for (const c of golden.compounds) close(permeability(c.logp, c.tpsa), c.Pm, { rel: 1e-13, abs: 0 }, `${c.name} Pm`);
});

test('parameters are checked', () => {
  assert.throws(() => withDefaults({ vBrain: 0 }), /vBrain/);
  assert.throws(() => withDefaults({ kUp: -1 }), /kUp/);
  assert.throws(() => withDefaults({ kEx: 0 }), /kEx/);
  assert.throws(() => withDefaults({ clHepatic: -0.1 }), /clHepatic/);
  assert.throws(() => withDefaults({ tEnd: NaN }), /tEnd/);
  assert.equal(withDefaults({ clRenal: 0 }).clRenal, 0);
  assert.equal(withDefaults({ bbbSA: undefined }).bbbSA, 160);
  assert.throws(() => rates({ mw: 300 }), /logp and tpsa/);
  assert.throws(() => rates({ mw: -1, logp: 1, tpsa: 1 }), /mw/);
});

test('the closed form satisfies the three equations (central differences)', () => {
  for (const c of golden.compounds.slice(0, 6)) {
    const r = rates(mol(c));
    const { p } = r;
    for (const t of [0.5, 3, 11, 23.5]) {
      const h = 1e-4;
      const [p1, b1, l1] = concentrationsAt(r, t + h), [p0, b0, l0] = concentrationsAt(r, t - h), [cp, cb, cl] = concentrationsAt(r, t);
      const d = [(p1 - p0) / (2 * h), (b1 - b0) / (2 * h), (l1 - l0) / (2 * h)];
      const rhs = [
        (-(p.clRenal + p.clHepatic + r.clIn) * cp) / p.vPlasma,
        (r.clIn * cp - r.clOut * cb - r.clGlymph * cb) / p.vBrain - p.kUp * cb + p.kEx * cl,
        p.kUp * cb - p.kEx * cl,
      ];
      d.forEach((v, i) => close(v, rhs[i], { rel: 1e-6, abs: 1e-13 }, `${c.name} t=${t} eq ${i + 1}`));
    }
  }
});

test('initial state: all of the dose in plasma, nothing in brain or lysosome', () => {
  const r = rates({ mw: 300, logp: 2, tpsa: 40 });
  assert.deepEqual(concentrationsAt(r, 0), [1 / 3, 0, 0]);
});

test('trajectories reproduce the reference at 14 grid points for 13 drugs and 12 conditions', () => {
  for (const c of [...golden.compounds, ...golden.conditions]) {
    const tr = trajectory(mol(c), c.overrides);
    const t = tol(c);
    c.idx.forEach((i, j) => {
      close(tr.cp[i], c.cp[j], t, `${c.name} cp[${i}]`);
      close(tr.cb[i], c.cb[j], t, `${c.name} cb[${i}]`);
      close(tr.cl[i], c.cl[j], t, `${c.name} cl[${i}]`);
    });
  }
});

test('summary values reproduce the reference', () => {
  for (const c of [...golden.compounds, ...golden.conditions]) {
    const s = summarize(trajectory(mol(c), c.overrides));
    const t = tol(c);
    close(s.kpuu, c.raw.kpuu, { rel: t.rel * 3, abs: 1e-9 }, `${c.name} kpuu`);
    close(s.cmax, c.raw.cmax, { rel: t.rel * 3, abs: 1e-9 }, `${c.name} cmax`);
    close(s.lysoSS, c.raw.lyso, { rel: t.rel * 3, abs: 1e-9 }, `${c.name} lysosome`);
    close(s.glymph, c.raw.glymph, { rel: 1e-13, abs: 0 }, `${c.name} glymphatic`);
    if (c.raw.tHalf !== null) close(s.tHalf, c.raw.tHalf, { rel: 2e-3, abs: 0 }, `${c.name} half-life`);
  }
});

test('stored values of the 13 drugs equal what the original calculation stored', () => {
  for (const c of golden.compounds) {
    const s = stored(summarize(trajectory(mol(c))));
    const e = c.engine;
    assert.equal(s.class, e.class, `${c.name} class`);
    assert.ok(Math.abs(s.kpuu - e.kpuu) <= 1.0001e-4, `${c.name} kpuu ${s.kpuu} vs ${e.kpuu}`);
    assert.ok(Math.abs(s.cmax - e.cmax) <= 1.0001e-6, `${c.name} cmax ${s.cmax} vs ${e.cmax}`);
    assert.ok(Math.abs(s.lysoSS - e.lyso) <= 1.0001e-6, `${c.name} lysosome ${s.lysoSS} vs ${e.lyso}`);
    assert.equal(s.glymph, e.glymph, `${c.name} glymphatic`);
    assert.ok(Math.abs(s.tHalf - e.tHalf) <= 0.0201, `${c.name} half-life ${s.tHalf} vs ${e.tHalf}`);
  }
});

test('plasma decays as one exponential and does not depend on the molecule except through the BBB clearance', () => {
  const r = rates({ mw: 300, logp: 2, tpsa: 40 });
  for (const t of [1, 5, 24]) close(concentrationsAt(r, t)[0], Math.exp(r.lambda * t) / 3, { rel: 1e-14, abs: 0 }, `t=${t}`);
  const noBBB = rates({ mw: 300, pm: 0 });
  assert.equal(noBBB.lambda, -(0.1 + 0.5) / 3);
  assert.deepEqual(concentrationsAt(noBBB, 10).slice(1), [0, 0]); // no inflow, nothing in brain or lysosome
});

test('the slow brain mode and the plasma rate order the shape of the ratio', () => {
  const r = rates({ mw: 285, logp: 3.15, tpsa: 32.7 });
  assert.ok(r.mu1 < 0 && r.mu2 < r.mu1);
  const s = summarize(trajectory({ mw: 285, logp: 3.15, tpsa: 32.7 }));
  assert.ok(s.kPlasma > s.kSlow, 'plasma falls faster than the slow brain mode');
  assert.ok(s.ratioGrowthRate > 0);
  // the ratio is still rising across the window, so the window mean is not a steady state;
  // it rises towards the rate of the slow mode but never faster than it, because a constant part is added to the growing part
  assert.ok(s.ratioGrowth > 1.5);
  assert.ok(s.ratioGrowth < Math.exp(s.ratioGrowthRate * (s.windowEnd - s.windowStart)));
  assert.equal(s.ratioGrowth, s.ratioEnd / s.ratioStart);
});

test('Kp,uu depends on the length of the run', () => {
  const m = { mw: 285, logp: 3.15, tpsa: 32.7 };
  const h = horizonTable(m);
  assert.deepEqual(h.map((x) => x.tEnd), [6, 12, 24, 48, 96]);
  for (let i = 1; i < h.length; i++) assert.ok(h[i].kpuu > 1.5 * h[i - 1].kpuu, `${h[i].tEnd} h vs ${h[i - 1].tEnd} h`);
  assert.ok(h[3].kpuu > 10 * h[2].kpuu, '48 h against 24 h');
  assert.equal(classify(h[1].kpuu), 'LOW'); // the same molecule is LOW at 12 h and HIGH at 48 h
  assert.equal(classify(h[3].kpuu), 'HIGH');
});

test('a plasma decay rate equal to a brain mode needs no special case', () => {
  const c = golden.conditions.find((x) => /equals the fast brain mode/.test(x.label));
  assert.ok(c, 'the resonance reference is present');
  const tr = trajectory(mol(c), c.overrides);
  assert.ok(Math.abs(tr.r.lambda - tr.r.mu2) < 1e-12 * Math.abs(tr.r.mu2));
  c.idx.forEach((i, j) => {
    close(tr.cb[i], c.cb[j], tol(c), `cb[${i}]`);
    close(tr.cl[i], c.cl[j], tol(c), `cl[${i}]`);
  });
  // and just either side of it the values are continuous
  const base = { ...c.overrides };
  const near = (d) => summarize(trajectory(mol(c), { ...base, clHepatic: base.clHepatic + d })).kpuu;
  close(near(1e-7), near(-1e-7), { rel: 1e-5, abs: 0 }, 'continuity across the double root');
});

test('classes', () => {
  assert.equal(classify(0.3), 'HIGH');
  assert.equal(classify(0.29999), 'MODERATE');
  assert.equal(classify(0.1), 'MODERATE');
  assert.equal(classify(0.0999), 'LOW');
});

test('course() returns the trajectory and the summary together', () => {
  const c = course({ mw: 300, logp: 2, tpsa: 40 });
  assert.equal(c.t.length, 500);
  assert.equal(c.t[0], 0);
  assert.equal(c.t.at(-1), 24);
  assert.equal(c.summary.kpuu, summarize(c).kpuu);
  assert.equal(c.ratio[0], 0);
});

test('validateCompounds accepts the file format and says what is wrong otherwise', () => {
  const ok = validateCompounds([{ name: 'a', mw: 300, logp: 2, tpsa: 40 }, { name: 'b', mw: 250, pm_cm_s: 1e-5 }]);
  assert.equal(ok.ok, true);
  assert.deepEqual(toMol(ok.compounds[0]), { mw: 300, logp: 2, tpsa: 40 });
  assert.deepEqual(toMol(ok.compounds[1]), { mw: 250, pm: 1e-5 });
  const bad = validateCompounds([
    { mw: 1, logp: 1, tpsa: 1 }, { name: 'x', logp: 1, tpsa: 1 }, { name: 'y', mw: 300, logp: 1 }, { name: 'z', mw: 300, logp: 1, tpsa: -5 },
    { name: 'w', mw: 300, pm_cm_s: -1 }, { name: 'v', mw: 'a', logp: 1, tpsa: 1 }, 7,
  ]);
  assert.equal(bad.ok, false);
  assert.equal(bad.errors.length, 7);
  assert.match(bad.errors[0], /name is needed/);
  assert.match(bad.errors[1], /mw must be/);
  assert.match(bad.errors[2], /logp and tpsa/);
  assert.match(bad.errors[3], /cannot be negative/);
  assert.match(bad.errors[4], /pm_cm_s must be/);
  assert.equal(validateCompounds('x').ok, false);
});

test('for the 13 drugs the ratio of brain to plasma is still rising across the window, and Kp,uu grows with the run length', () => {
  for (const c of golden.compounds) {
    const s = summarize(trajectory(mol(c)));
    assert.ok(s.ratioGrowth > FLAT_LIMIT, `${c.name}: ratio changes by x${s.ratioGrowth}`);
    const h = horizonTable(mol(c), {}, [12, 24, 48]);
    assert.ok(h[0].kpuu < h[1].kpuu && h[1].kpuu < h[2].kpuu, `${c.name}: Kp,uu rises with the run length`);
  }
});

test('Kp,uu rises with permeability and brain stays empty without inflow', () => {
  let last = 0;
  for (const logp of [-1, 0, 1, 2, 3, 4, 5]) {
    const k = summarize(trajectory({ mw: 300, logp, tpsa: 40 })).kpuu;
    assert.ok(k > last, `logP ${logp}`);
    last = k;
  }
  const none = summarize(trajectory({ mw: 300, pm: 0 }));
  assert.equal(none.kpuu, 0);
  assert.equal(none.cmax, 0);
  assert.equal(none.tHalf, null);
});

test('concentrations are never negative and plasma only falls', () => {
  for (const c of [...golden.compounds, ...golden.conditions]) {
    const tr = trajectory(mol(c), c.overrides);
    for (let i = 0; i < tr.t.length; i++) {
      assert.ok(tr.cp[i] >= 0 && tr.cb[i] >= 0 && tr.cl[i] >= 0, `${c.name} at point ${i}`);
      if (i) assert.ok(tr.cp[i] <= tr.cp[i - 1], `${c.name}: plasma at point ${i}`);
    }
  }
});

test('the half-life is normalised by a fifth of the run, as in the original calculation, not by the span of the window', () => {
  const tr = trajectory({ mw: 285, logp: 3.15, tpsa: 32.7 });
  const s = summarize(tr);
  const from = Math.floor(0.8 * tr.t.length), span = tr.t.at(-1) - tr.t[from];
  const exact = (0.693 * span) / Math.log(tr.cb[from] / (tr.cb.at(-1) + 1e-12));
  close(s.tHalf, (exact * (0.2 * 24)) / span, { rel: 1e-9, abs: 0 }, 'normalisation');
  assert.ok(s.tHalf > exact, 'it reads slightly high');
  close(halfLife(0.5), Math.LN2 / 0.5, { rel: 1e-15, abs: 0 }, 'halfLife');
});

test('isEdited: the picked molecule is edited once a number differs, and not before', () => {
  const base = { name: 'caffeine', mw: 194.19, logp: -1.029, tpsa: 61.82 };
  assert.equal(isEdited({ ...base }, base), false);
  assert.equal(isEdited({ ...base, logp: 6 }, base), true);
  assert.equal(isEdited({ ...base, tpsa: 120 }, base), true);
  assert.equal(isEdited({ ...base, mw: 195 }, base), true);
  assert.equal(isEdited({ ...base, name: 'my caffeine' }, base), true);
  // a change that is then undone is no change
  const moved = { ...base, logp: 3 };
  moved.logp = base.logp;
  assert.equal(isEdited(moved, base), false);
});

test('isEdited: a molecule given by its permeability is edited when the permeability is dropped or changed', () => {
  const base = { name: 'x', mw: 300, pm_cm_s: 1e-5 };
  assert.equal(isEdited({ ...base }, base), false);
  assert.equal(isEdited({ ...base, pm_cm_s: 2e-5 }, base), true);
  const dropped = { ...base, logp: 2, tpsa: 40 };
  delete dropped.pm_cm_s;
  assert.equal(isEdited(dropped, base), true);
});

test('isEdited: nothing picked, nothing to compare; NaN equals NaN so a bad value does not flicker', () => {
  assert.equal(isEdited({ name: 'a', mw: 1, logp: 1, tpsa: 1 }, undefined), false);
  assert.equal(isEdited(undefined, { name: 'a', mw: 1 }), false);
  assert.equal(isEdited({ name: 'a', mw: NaN }, { name: 'a', mw: NaN }), false);
  assert.equal(isEdited({ name: 'a', mw: 1, logp: 0 }, { name: 'a', mw: 1, logp: -0 }), false);
});
