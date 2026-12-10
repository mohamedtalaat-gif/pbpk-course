import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { validateCompounds, course, provenance, withDefaults, toMol } from '../src/core.js';

const hostile = JSON.parse(readFileSync(new URL('./hostile.json', import.meta.url), 'utf8'));
const MOL = { mw: 300, logp: 1.5, tpsa: 40 };

test('hostile molecule lists are reported with the entry and the reason, and never throw', () => {
  for (const c of hostile.lists) {
    let res;
    assert.doesNotThrow(() => { res = validateCompounds(c.value); }, c.name);
    assert.equal(res.ok, false, c.name);
    assert.ok(res.errors.some((e) => e.includes(c.expect)), `${c.name}: ${JSON.stringify(res.errors)}`);
    assert.equal(res.compounds.length, 0, `${c.name}: nothing from a refused entry is kept`);
  }
});

test('hostile molecules are refused with a RangeError that says why', () => {
  for (const c of hostile.molecules) {
    assert.throws(() => course(c.value), (e) => e instanceof RangeError && e.message.includes(c.expect), c.name);
  }
});

test('hostile system parameters are refused with a RangeError that names the parameter', () => {
  for (const c of hostile.systems) {
    assert.throws(() => course(MOL, c.value), (e) => e instanceof RangeError && e.message.includes(c.expect), c.name);
    if (c.name.startsWith('tEnd huge') || c.name.startsWith('efflux huge')) continue; // these pass the input stage and fail in the course
    assert.throws(() => provenance(MOL, c.value), RangeError, `${c.name} (record)`);
    assert.throws(() => withDefaults(c.value), RangeError, `${c.name} (defaults)`);
  }
});

test('a list is never shortened without saying so: every entry is either kept or reported', () => {
  const list = [{ name: 'ok', mw: 300, logp: 1, tpsa: 40 }, null, { name: 'ok2', mw: 200, pm_cm_s: 1e-5 }, { name: 'bad', mw: -1, logp: 1, tpsa: 1 }];
  const res = validateCompounds(list);
  assert.equal(res.ok, false);
  assert.equal(res.compounds.length + res.errors.length, list.length);
  assert.deepEqual(res.compounds.map((c) => c.name), ['ok', 'ok2']);
  assert.ok(res.errors[0].startsWith('entry 2') && res.errors[1].startsWith('entry 4 (bad)'));
  for (const c of res.compounds) assert.doesNotThrow(() => course(toMol(c)));
});
