import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { course, horizonTable, provenance } from '../src/core.js';

// Budgets. I measured each value on 10 December 2026 and added a margin. When a feature needs more, I raise the number here
// in the same change, so growth is something I decide and not an accident.
//   source shipped to the page: 42,788 bytes, 15,487 gzipped (core 13,371, sha256 2,706, component 26,711)
//   one redraw of the component (course + six run lengths): 0.11 ms median in Node 24 on an Apple laptop
//   a full pass over the 13 drugs (course, five run lengths, record): 1.6 ms
const BUDGET = { rawBytes: 44000, gzipBytes: 16000, redrawMs: 5, passMs: 50 };

const SRC = new URL('../src/', import.meta.url);
const files = readdirSync(SRC).filter((f) => f.endsWith('.js'));
const golden = JSON.parse(readFileSync(new URL('./golden.json', import.meta.url), 'utf8'));
const mols = golden.compounds.map((c) => (c.pm !== null ? { mw: c.mw, pm: c.pm } : { mw: c.mw, logp: c.logp, tpsa: c.tpsa }));
const median = (a) => [...a].sort((x, y) => x - y)[Math.floor(a.length / 2)];

test('the code shipped to the page stays within its size budget', (t) => {
  let raw = 0, gz = 0;
  for (const f of files) {
    const b = readFileSync(new URL(f, SRC));
    raw += b.length;
    gz += gzipSync(b, { level: 9 }).length;
  }
  t.diagnostic(`source ${raw} bytes, ${gz} gzipped, in ${files.length} files`);
  assert.ok(raw <= BUDGET.rawBytes, `${raw} bytes raw is over the budget of ${BUDGET.rawBytes}`);
  assert.ok(gz <= BUDGET.gzipBytes, `${gz} bytes gzipped is over the budget of ${BUDGET.gzipBytes}`);
});

test('nothing is loaded from another origin: no remote import, fetch or script in the code or the demo', () => {
  const texts = [...files.map((f) => readFileSync(new URL(f, SRC), 'utf8')), readFileSync(new URL('../demo/index.html', import.meta.url), 'utf8')];
  for (const s of texts) {
    assert.doesNotMatch(s, /(?:import|from)\s*\(?\s*['"`]https?:/);
    assert.doesNotMatch(s, /fetch\(\s*['"`]https?:/);
    assert.doesNotMatch(s, /<(?:script|link)[^>]+(?:src|href)=["']https?:/);
    assert.doesNotMatch(s, /@import\s+url\(\s*['"]?https?:/);
  }
});

test('a redraw of the component fits well inside a frame, and a pass over the 13 drugs is quick', (t) => {
  const redraw = (m) => { course(m); horizonTable(m, {}, [6, 12, 24, 48, 96, 24]); };
  const pass = () => { for (const m of mols) { course(m); horizonTable(m, {}, [6, 12, 24, 48, 96]); provenance(m); } };
  for (let i = 0; i < 20; i++) { redraw(mols[3]); pass(); } // warm-up
  const a = [], b = [];
  for (let i = 0; i < 101; i++) { let t0 = performance.now(); redraw(mols[i % mols.length]); a.push(performance.now() - t0); t0 = performance.now(); pass(); b.push(performance.now() - t0); }
  t.diagnostic(`redraw median ${median(a).toFixed(3)} ms, pass median ${median(b).toFixed(2)} ms`);
  assert.ok(median(a) <= BUDGET.redrawMs, `redraw median ${median(a)} ms is over ${BUDGET.redrawMs}`);
  assert.ok(median(b) <= BUDGET.passMs, `pass median ${median(b)} ms is over ${BUDGET.passMs}`);
});
