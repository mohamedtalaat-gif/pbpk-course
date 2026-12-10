import test from 'node:test';
import assert from 'node:assert/strict';
import {
  DEFAULTS, RANGES, GUARD_FLOOR, course, provenance, trajectory, concentrationsAt, rates, validateCompounds, toMol, classify,
} from '../src/core.js';

// Seeded, so a failure repeats. The seeds are fixed in the file; to explore, change them and run again.
function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const ODD = [0, -0, 1e-300, -1e-300, 1e300, -1e300, Infinity, -Infinity, NaN, null, undefined, '2', 'abc', '', true, false, [], [1], {}, 5e-324, Number.MAX_SAFE_INTEGER, -1];
const show = (x) => JSON.stringify(x, (k, v) => (v === undefined ? '<undefined>' : typeof v === 'number' && !Number.isFinite(v) ? String(v) : v));
const finiteNumber = (x) => typeof x === 'number' && Number.isFinite(x);

function generator(seed) {
  const r = rng(seed);
  const pick = (a) => a[Math.floor(r() * a.length)];
  const logu = (lo, hi) => 10 ** (Math.log10(lo) + r() * (Math.log10(hi) - Math.log10(lo)));
  const val = (lo, hi) => (r() < 0.25 ? pick(ODD) : logu(lo, hi));
  const mol = () => {
    const m = r() < 0.5
      ? { mw: val(10, 2000), logp: r() < 0.25 ? pick(ODD) : r() * 14 - 5, tpsa: r() < 0.25 ? pick(ODD) : r() * 300 }
      : { mw: val(10, 2000), pm: val(1e-12, 1e-1) };
    if (r() < 0.05) Object.assign(m, { pm: pick(ODD), logp: 2, tpsa: 40 });
    if (r() < 0.02) return pick(ODD);
    return m;
  };
  const system = () => {
    if (r() < 0.03) return pick(ODD);
    const p = {};
    for (const k of Object.keys(DEFAULTS)) if (r() < 0.2) p[k] = val(1e-6, 1e4);
    return p;
  };
  return { r, pick, logu, val, mol, system };
}

test('fuzz: course() either refuses with a RangeError or returns finite numbers (4 seeds x 2500 inputs)', () => {
  let refused = 0, computed = 0;
  for (const seed of [20261210, 1, 2, 3]) {
    const g = generator(seed);
    for (let i = 0; i < 2500; i++) {
      const mol = g.mol(), sys = g.system();
      const label = `seed ${seed} case ${i}: ${show({ mol, sys })}`;
      let c;
      try {
        c = course(mol, sys);
      } catch (e) {
        assert.ok(e instanceof RangeError, `${label}: threw ${e && e.constructor && e.constructor.name}: ${e && e.message}`);
        assert.ok(e.message.length > 10, `${label}: the message says nothing`);
        refused++;
        continue;
      }
      computed++;
      const s = c.summary;
      for (const k of ['kpuu', 'cmax', 'lysoSS', 'glymph', 'windowStart', 'windowEnd', 'plasmaWindow', 'kPlasma', 'kSlow']) assert.ok(finiteNumber(s[k]), `${label}: ${k} = ${s[k]}`);
      assert.equal(typeof s.guarded, 'boolean', label);
      assert.ok(['HIGH', 'MODERATE', 'LOW'].includes(s.class) && s.class === classify(s.kpuu), label);
      assert.ok(s.tHalf === null || finiteNumber(s.tHalf), `${label}: tHalf`);
      let peakB = 0;
      for (let k = 0; k < c.t.length; k++) {
        assert.ok(finiteNumber(c.cp[k]) && finiteNumber(c.cb[k]) && finiteNumber(c.cl[k]), `${label}: concentration ${k}`);
        assert.ok(c.cp[k] >= 0, `${label}: plasma below zero at ${k}`);
        peakB = Math.max(peakB, c.cb[k]);
      }
      for (let k = 0; k < c.t.length; k++) assert.ok(c.cb[k] >= -1e-9 * peakB, `${label}: brain below zero at ${k}`);
      if (c.cp.every((x) => x > 0)) assert.ok(c.ratio.every(finiteNumber), `${label}: ratio`);
      if (!s.guarded) {
        assert.ok(finiteNumber(s.ratioStart) && finiteNumber(s.ratioEnd), `${label}: ratio values`);
        assert.ok(s.ratioGrowth === null ? s.ratioStart === 0 : finiteNumber(s.ratioGrowth), `${label}: ratio growth`);
      }
    }
  }
  assert.ok(refused > 1000, `only ${refused} inputs were refused: the generator is not hostile enough`);
  assert.ok(computed > 1000, `only ${computed} inputs were computed: the generator refuses too much`);
});

test('fuzz: the record of a calculation refuses only with a RangeError, and is deterministic when it is made', () => {
  const g = generator(99);
  let made = 0;
  for (let i = 0; i < 4000; i++) {
    const mol = g.mol(), sys = g.system();
    let p;
    try {
      p = provenance(mol, sys);
    } catch (e) {
      assert.ok(e instanceof RangeError, `case ${i}: ${show({ mol, sys })}: ${e}`);
      continue;
    }
    made++;
    assert.match(p.inputSha256, /^[0-9a-f]{64}$/);
    assert.deepEqual(p, provenance(mol, sys), `case ${i}`);
  }
  assert.ok(made > 500);
});

test('fuzz: validateCompounds never throws, never loses an entry, and what it accepts can be computed or is refused cleanly', () => {
  const g = generator(7);
  const fields = ['name', 'mw', 'logp', 'tpsa', 'pm_cm_s', 'extra'];
  let accepted = 0;
  for (let i = 0; i < 1500; i++) {
    const n = Math.floor(g.r() * 6);
    const list = Array.from({ length: n }, () => {
      if (g.r() < 0.08) return g.pick(ODD);
      const c = {};
      for (const f of fields) if (g.r() < 0.7) c[f] = f === 'name' ? (g.r() < 0.8 ? `m${Math.floor(g.r() * 99)}` : g.pick(ODD)) : g.val(1e-12, 1e3);
      return c;
    });
    const input = g.r() < 0.05 ? g.pick(ODD) : list;
    const res = validateCompounds(input);
    assert.equal(res.ok, res.errors.length === 0, show(input));
    if (!Array.isArray(input)) { assert.equal(res.ok, false); continue; }
    assert.equal(res.compounds.length + res.errors.length, input.length, `an entry was lost: ${show(input)}`);
    for (const c of res.compounds) {
      accepted++;
      try {
        const out = course(toMol(c));
        assert.ok(finiteNumber(out.summary.kpuu), show(c));
      } catch (e) {
        assert.ok(e instanceof RangeError, `${show(c)}: ${e}`);
      }
    }
  }
  assert.ok(accepted > 200, `only ${accepted} entries were accepted`);
});

test('fuzz: inside the slider ranges the closed form satisfies the three equations, the starting state and the signs (600 cases)', () => {
  const g = generator(424242);
  const times = [0.01, 0.37, 2.5, 8.1, 19.9];
  let checked = 0, tooStiff = 0;
  for (let i = 0; i < 600; i++) {
    const mol = {
      mw: RANGES.mw[0] + g.r() * (RANGES.mw[1] - RANGES.mw[0]),
      logp: RANGES.logp[0] + g.r() * (RANGES.logp[1] - RANGES.logp[0]),
      tpsa: RANGES.tpsa[0] + g.r() * (RANGES.tpsa[1] - RANGES.tpsa[0]),
    };
    const sys = { tEnd: 1 + g.r() * 95 };
    for (const k of ['vPlasma', 'vBrain', 'clRenal', 'clHepatic', 'efflux', 'kUp', 'kEx']) if (g.r() < 0.5) sys[k] = DEFAULTS[k] * g.logu(0.2, 5);
    if (g.r() < 0.5) sys.bbbSA = g.logu(16, 1600);
    let r, tr;
    try {
      r = rates(mol, sys);
      tr = trajectory(mol, sys);
    } catch (e) {
      assert.ok(e instanceof RangeError);
      tooStiff++;
      continue;
    }
    const { p } = r;
    assert.equal(tr.cp[0], 1 / p.vPlasma);
    assert.equal(tr.cb[0], 0);
    assert.equal(tr.cl[0], 0);
    for (let k = 1; k < tr.cp.length; k++) assert.ok(tr.cp[k] <= tr.cp[k - 1], `plasma rises at ${k}`);
    const rate = Math.max(Math.abs(r.lambda), Math.abs(r.mu1), Math.abs(r.mu2));
    for (const t of times) {
      if (t > p.tEnd) continue;
      // small enough for the truncation error of the central difference (rate x h)^2 and, near t = 0 where the lysosome grows as t^2, (h / t)^2
      const h = Math.min(1e-3 / rate, t / 1000);
      const [p1, b1, l1] = concentrationsAt(r, t + h), [p0, b0, l0] = concentrationsAt(r, t - h > 0 ? t - h : 0), [cp, cb, cl] = concentrationsAt(r, t);
      const span = t - h > 0 ? 2 * h : t + h;
      const d = [(p1 - p0) / span, (b1 - b0) / span, (l1 - l0) / span];
      const terms = [
        [(-(p.clRenal + p.clHepatic + r.clIn) * cp) / p.vPlasma],
        [(r.clIn * cp) / p.vBrain, (-r.clOut * cb) / p.vBrain, (-r.clGlymph * cb) / p.vBrain, -p.kUp * cb, p.kEx * cl],
        [p.kUp * cb, -p.kEx * cl],
      ];
      terms.forEach((ts, j) => {
        const rhs = ts.reduce((s, x) => s + x, 0);
        const scale = ts.reduce((s, x) => s + Math.abs(x), 0) + Math.abs(d[j]);
        // a central difference over a span of 2h carries an error of order (rate x h)^2 / 6, here below 2e-7 of the scale
        assert.ok(Math.abs(d[j] - rhs) <= 5e-6 * scale, `case ${i}, t ${t}, equation ${j + 1}: ${d[j]} against ${rhs} for ${show({ mol, sys })}`);
      });
      checked++;
    }
  }
  assert.ok(checked > 1500, `only ${checked} points were checked (${tooStiff} refused)`);
});

test('fuzz: the guard flag agrees with the plasma mean, over the ranges', () => {
  const g = generator(31337);
  let flagged = 0, clear = 0;
  for (let i = 0; i < 800; i++) {
    const mol = { mw: 50 + g.r() * 850, logp: -4 + g.r() * 13, tpsa: g.r() * 250 };
    const s = course(mol).summary;
    assert.equal(s.guarded, !(s.plasmaWindow >= GUARD_FLOOR), show(mol));
    if (s.guarded) flagged++; else clear++;
  }
  assert.ok(flagged >= 5 && clear >= 5, `${flagged} flagged, ${clear} clear: both branches should be reached`);
});
