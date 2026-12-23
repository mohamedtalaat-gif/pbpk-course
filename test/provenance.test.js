import test from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { sha256 } from '../src/sha256.js';
import { VERSION, DEFAULTS, GUARD, GUARD_FLOOR, provenance, course, summarize, trajectory } from '../src/core.js';

const golden = JSON.parse(readFileSync(new URL('./golden.json', import.meta.url), 'utf8'));
const pkg = JSON.parse(readFileSync(new URL('../package.json', import.meta.url), 'utf8'));
const node256 = (s) => createHash('sha256').update(s, 'utf8').digest('hex');

// I pinned this value on purpose. When the constants, the expressions or the way the summary is read off change, this test
// fails, and I write the new value here in the same change.
const MODEL_SHA256 = '2c5d846527b9c52cfed337a26c9964a91172c005bd96f1b980184cbbcc4605c0';

test('sha256 gives the FIPS 180-4 test vectors', () => {
  assert.equal(sha256(''), 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855');
  assert.equal(sha256('abc'), 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
  assert.equal(sha256('abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq'), '248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1');
});

test('sha256 equals node:crypto on lengths around the block boundaries and on non-ASCII text', () => {
  for (const n of [0, 1, 54, 55, 56, 57, 63, 64, 65, 119, 120, 127, 128, 1000]) {
    const s = 'x'.repeat(n);
    assert.equal(sha256(s), node256(s), `length ${n}`);
  }
  for (const s of ['é', 'ü日本語', '😀 emoji', 'tab\tand\nnewline', '\u0000 nul']) assert.equal(sha256(s), node256(s), s);
});

test('the version in the code is the version in package.json', () => {
  assert.equal(VERSION, pkg.version);
  assert.equal(provenance({ mw: 300, logp: 1, tpsa: 50 }).version, pkg.version);
});

test('the record is deterministic and does not depend on the order of keys', () => {
  const a = provenance({ mw: 300, logp: 1.5, tpsa: 40 });
  assert.deepEqual(a, provenance({ mw: 300, logp: 1.5, tpsa: 40 }));
  assert.equal(a.inputSha256, provenance({ tpsa: 40, logp: 1.5, mw: 300 }).inputSha256);
  assert.equal(a.inputSha256, provenance({ mw: 300, logp: 1.5, tpsa: 40 }, { kUp: 0.2, tEnd: 24 }).inputSha256, 'a value equal to the default is the same input');
  assert.match(a.inputSha256, /^[0-9a-f]{64}$/);
  assert.match(a.modelSha256, /^[0-9a-f]{64}$/);
});

test('the input hash is the SHA-256 of the canonical text of what went in, written out here independently', () => {
  const mol = { mw: 300, logp: 1.5, tpsa: 40 };
  const sys = { ...DEFAULTS };
  const text = JSON.stringify({ logp: 1.5, mw: 300, system: Object.fromEntries(Object.keys(sys).sort().map((k) => [k, sys[k]])), tpsa: 40 });
  assert.equal(provenance(mol).inputSha256, node256(text));
  const pm = JSON.stringify({ mw: 300, pm_cm_s: 2e-5, system: Object.fromEntries(Object.keys(sys).sort().map((k) => [k, sys[k]])) });
  assert.equal(provenance({ mw: 300, pm: 2e-5 }).inputSha256, node256(pm));
});

test('any change of the input changes the input hash, and none of them changes the model hash', () => {
  const base = provenance({ mw: 300, logp: 1.5, tpsa: 40 });
  const changes = [
    provenance({ mw: 300.0001, logp: 1.5, tpsa: 40 }), provenance({ mw: 300, logp: 1.5000001, tpsa: 40 }), provenance({ mw: 300, logp: 1.5, tpsa: 40.0001 }),
    provenance({ mw: 300, logp: 1.5, tpsa: 40 }, { tEnd: 48 }), provenance({ mw: 300, logp: 1.5, tpsa: 40 }, { efflux: 1.2000001 }),
    provenance({ mw: 300, pm: 2e-5 }),
  ];
  assert.equal(new Set([base, ...changes].map((x) => x.inputSha256)).size, changes.length + 1);
  for (const c of changes) assert.equal(c.modelSha256, base.modelSha256);
});

test('the model hash is pinned', () => {
  assert.equal(provenance({ mw: 300, logp: 1, tpsa: 50 }).modelSha256, MODEL_SHA256);
});

test('the record refuses what course() refuses at the input stage', () => {
  assert.throws(() => provenance({ mw: -1, logp: 1, tpsa: 1 }), RangeError);
  assert.throws(() => provenance({ mw: 300, logp: '1', tpsa: 1 }), RangeError);
  assert.throws(() => provenance({ mw: 300, logp: 1, tpsa: 1 }, { kUp: 0 }), /kUp/);
  assert.throws(() => provenance(null), RangeError);
});

test('for the 13 drugs the window mean of plasma is far above the guard, so no number is set by it', () => {
  for (const c of golden.compounds) {
    const mol = c.pm !== null ? { mw: c.mw, pm: c.pm } : { mw: c.mw, logp: c.logp, tpsa: c.tpsa };
    const s = course(mol).summary;
    assert.equal(s.guarded, false, c.name);
    assert.ok(s.plasmaWindow > 1e4 * GUARD_FLOOR, `${c.name}: ${s.plasmaWindow}`);
  }
});

test('where plasma has fallen to nothing in the window, the summary says the number is set by the guard', () => {
  const tr = trajectory({ mw: 300, logp: 9, tpsa: 0 });
  const s = summarize(tr);
  assert.equal(s.guarded, true);
  assert.ok(s.plasmaWindow < GUARD_FLOOR);
  let mb = 0, mp = 0;
  for (let i = 400; i < 500; i++) { mb += tr.cb[i]; mp += tr.cp[i]; }
  assert.equal(s.kpuu, mb / 100 / (mp / 100 + GUARD), 'the value is still the original calculation\'s');
  assert.equal(course({ mw: 300, logp: 0, tpsa: 90 }).summary.guarded, false);
});
