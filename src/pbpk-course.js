/*!
 * pbpk-course: the time course of a three-compartment brain model (plasma, brain, lysosome) for a small molecule,
 * the ratio of brain to plasma over time, and the window in which a single Kp,uu value is read off.
 * Every number on the page is computed from the model; nothing is typed in. The calculation is in core.js.
 * No dependencies. MIT licence.
 */
import {
  DEFAULTS, WINDOW, CLASS_LIMITS, FLAT_LIMIT, RANGES, course, concentrationsAt, horizonTable, validateCompounds, toMol, permeability,
  halfLife, classify, provenance, GUARD, isEdited,
} from './core.js';

const W = 720, H = 280, M = { l: 62, r: 84, t: 16, b: 38 };
const HORIZONS = [6, 12, 24, 48, 96]; // run lengths of the table that shows how Kp,uu depends on when the run ends

const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]);
const num = (v) => {
  if (v === null || v === undefined || Number.isNaN(v)) return 'n/a';
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a < 1e-3 || a >= 1e5) return v.toExponential(2);
  return String(Number(v.toPrecision(3)));
};
const niceStep = (span, target = 5) => {
  const raw = span / target, mag = 10 ** Math.floor(Math.log10(raw)), f = raw / mag;
  return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * mag;
};
const decade = (e) => (e >= -3 && e <= 3 ? String(10 ** e) : `1e${e}`);

const CSS = `
:host { display: block; font-family: var(--pc-font, system-ui, sans-serif); color: var(--pc-text, #e1e8f2); --_pl: var(--pc-plasma, #6c97ff); --_br: var(--pc-brain, #e5773d); --_ly: var(--pc-lysosome, #e8cf5a); --_ra: var(--pc-ratio, #e1e8f2); }
:host([theme='light']) { color: var(--pc-text, #0e1726); --_pl: var(--pc-plasma, #2c54c9); --_br: var(--pc-brain, #b8531c); --_ly: var(--pc-lysosome, #8f7a10); --_ra: var(--pc-ratio, #0e1726); }
.card { border: 1px solid var(--pc-rule, #2b3d57); border-radius: 8px; background: var(--pc-bg, #162234); padding: 1rem 1.1rem 0.9rem; }
:host([theme='light']) .card { border-color: var(--pc-rule, #cdd6e3); background: var(--pc-bg, #ffffff); }
header { display: flex; flex-wrap: wrap; align-items: baseline; gap: 0.2rem 1rem; margin-bottom: 0.5rem; }
h3 { margin: 0; font-size: 1.1rem; font-weight: 600; } h4 { margin: 0.9rem 0 0.2rem; font-size: 0.95rem; font-weight: 600; }
.sub, .note, .hint { color: var(--pc-muted, #93a3ba); font-size: 0.85rem; }
:host([theme='light']) .sub, :host([theme='light']) .note, :host([theme='light']) .hint { color: var(--pc-muted, #51627b); }
.pick { display: flex; flex-wrap: wrap; align-items: center; gap: 0.5rem; margin: 0 0 0.6rem; font-size: 0.9rem; }
select, button, input { font: inherit; color: inherit; }
select { background: transparent; border: 1px solid var(--pc-rule, #2b3d57); border-radius: 5px; padding: 0.2rem 0.4rem; max-width: 100%; min-width: 0; }
select option { color: #0e1726; }
.chart { overflow-x: auto; } .chart:focus-visible { outline: 2px solid var(--_ly); outline-offset: 2px; }
svg { display: block; width: 100%; min-width: 560px; height: auto; touch-action: pan-y; cursor: crosshair; }
svg text { font-family: inherit; font-size: 11.5px; fill: var(--pc-muted, #93a3ba); }
:host([theme='light']) svg text { fill: var(--pc-muted, #51627b); }
svg text.big { font-size: 12px; fill: var(--pc-text, #e1e8f2); }
:host([theme='light']) svg text.big { fill: var(--pc-text, #0e1726); }
.grid { stroke: var(--pc-rule, #2b3d57); stroke-opacity: 0.55; } .axis { stroke: var(--pc-muted, #93a3ba); }
.lim { stroke: var(--pc-muted, #93a3ba); stroke-dasharray: 3 4; stroke-opacity: 0.8; }
.win { fill: var(--pc-muted, #93a3ba); fill-opacity: 0.14; }
.line { fill: none; stroke-width: 2; stroke-linejoin: round; stroke-linecap: round; }
.pl { stroke: var(--_pl); } .br { stroke: var(--_br); } .ly { stroke: var(--_ly); } .ra { stroke: var(--_ra); }
.kp { stroke: var(--_ra); stroke-dasharray: 5 3; stroke-width: 1.5; }
.mk { stroke: var(--pc-muted, #93a3ba); stroke-width: 1; } .dot-pl { fill: var(--_pl); } .dot-br { fill: var(--_br); } .dot-ly { fill: var(--_ly); } .dot-ra { fill: var(--_ra); }
.legend { display: flex; flex-wrap: wrap; gap: 0.2rem 1rem; font-size: 0.85rem; margin: 0.2rem 0 0.3rem; }
.legend i { display: inline-block; width: 1.4rem; height: 0.18rem; margin-right: 0.35rem; vertical-align: middle; border-radius: 2px; }
.readout { display: grid; grid-template-columns: repeat(auto-fit, minmax(9.5rem, 1fr)); gap: 0.4rem 1rem; margin: 0.6rem 0 0.3rem; }
.readout div { font-size: 0.85rem; color: var(--pc-muted, #93a3ba); }
:host([theme='light']) .readout div { color: var(--pc-muted, #51627b); }
.readout strong { display: block; font-size: 1.1rem; font-weight: 600; color: var(--pc-text, #e1e8f2); font-variant-numeric: tabular-nums; }
:host([theme='light']) .readout strong { color: var(--pc-text, #0e1726); }
.at { font-size: 0.88rem; font-variant-numeric: tabular-nums; min-height: 1.4em; margin: 0.2rem 0; }
.verdict { margin: 0.5rem 0; font-size: 0.92rem; }
.controls { display: grid; grid-template-columns: repeat(auto-fit, minmax(15rem, 1fr)); gap: 0.55rem 1.4rem; }
.controls label { display: grid; grid-template-columns: 1fr auto; gap: 0.1rem 0.6rem; font-size: 0.88rem; align-items: center; }
.controls output { font-variant-numeric: tabular-nums; color: var(--pc-muted, #93a3ba); }
.controls input[type=range] { grid-column: 1 / -1; width: 100%; accent-color: var(--_ly); }
.row { display: flex; flex-wrap: wrap; gap: 0.5rem; align-items: center; margin: 0.8rem 0 0.2rem; font-size: 0.88rem; }
.btn { background: transparent; border: 1px solid var(--pc-rule, #2b3d57); border-radius: 5px; padding: 0.15rem 0.7rem; cursor: pointer; }
.btn[aria-pressed='true'] { border-color: var(--_ly); } .btn:focus-visible { outline: 2px solid var(--_ly); outline-offset: 2px; }
details { margin-top: 0.6rem; font-size: 0.85rem; } summary { cursor: pointer; color: var(--pc-muted, #93a3ba); }
table { border-collapse: collapse; margin-top: 0.4rem; font-variant-numeric: tabular-nums; }
th, td { padding: 0.15rem 0.9rem 0.15rem 0; text-align: right; } th:first-child, td:first-child { text-align: left; }
tr.cur td { font-weight: 600; }
.note { margin: 0.7rem 0 0; } .err { color: var(--_br); font-size: 0.9rem; }
pre.rec { margin: 0.4rem 0 0; font-size: 0.78rem; white-space: pre-wrap; overflow-wrap: anywhere; color: var(--pc-muted, #93a3ba); }
@media (prefers-reduced-motion: reduce) { * { transition: none !important; } }
`;

class PbpkCourse extends HTMLElement {
  static get observedAttributes() { return ['src', 'scale', 'horizon']; }

  constructor() {
    super();
    this.root = this.attachShadow({ mode: 'open' });
    this.compounds = [];
    this.current = null;
    this.mol = { name: 'molecule', mw: 300, logp: 2.5, tpsa: 45 };
    this.sys = {};
    this.scale = 'log';
    this.t = null;
    this.error = '';
    this.attrErrors = [];
    this.built = false;
    this.geom = null;
  }

  connectedCallback() {
    this.attrErrors = [];
    const sc = this.getAttribute('scale');
    if (sc !== null && sc !== 'linear' && sc !== 'log') this.attrErrors.push(`scale="${sc}" is not "log" or "linear"; the logarithmic scale is shown.`);
    this.scale = sc === 'linear' ? 'linear' : 'log';
    for (const k of ['mw', 'logp', 'tpsa']) {
      const a = this.getAttribute(k);
      if (a === null) continue;
      if (a.trim() !== '' && Number.isFinite(Number(a))) this.mol[k] = Number(a);
      else this.attrErrors.push(`${k}="${a}" is not a number; the default ${this.mol[k]} is shown.`);
    }
    const ha = this.getAttribute('horizon');
    if (ha !== null) {
      if (ha.trim() !== '' && Number(ha) > 0 && Number.isFinite(Number(ha))) this.sys.tEnd = Number(ha);
      else this.attrErrors.push(`horizon="${ha}" is not a positive number of hours; ${DEFAULTS.tEnd} h is shown.`);
    }
    this.build();
    this.update();
    if (this.getAttribute('src')) this.loadSrc(this.getAttribute('src'));
  }

  attributeChangedCallback(name, _old, value) {
    if (!this.built || value === null) return;
    if (name === 'src') return this.loadSrc(value);
    if (name === 'scale') this.scale = value === 'linear' ? 'linear' : 'log';
    if (name === 'horizon') {
      const h = Number(value);
      this.attrErrors = this.attrErrors.filter((m) => !m.startsWith('horizon='));
      if (value.trim() !== '' && h > 0 && Number.isFinite(h)) this.sys.tEnd = h;
      else this.attrErrors.push(`horizon="${value}" is not a positive number of hours; the previous run length is kept.`);
    }
    this.update();
  }

  async loadSrc(src) {
    try {
      const res = await fetch(src);
      if (!res.ok) throw new Error(`${src} answered ${res.status}`);
      this.setCompounds(await res.json());
    } catch (e) {
      this.error = `The molecules could not be loaded: ${e.message}`;
      this.update();
    }
  }

  /** Give the component a list of molecules (see validateCompounds in core.js for the format). */
  setCompounds(list) {
    const v = validateCompounds(list);
    this.error = v.ok ? '' : `The list of molecules has problems: ${v.errors.slice(0, 3).join('; ')}${v.errors.length > 3 ? '; ...' : ''}`;
    this.compounds = v.compounds;
    this.current = null;
    if (this.compounds.length) this.choose(0, false);
    this.build();
    this.update();
  }

  /** Change inputs from script: molecule fields (mw, logp, tpsa, pm_cm_s) and system parameters (bbbSA, clRenal, tEnd, ...). */
  set(values = {}) {
    const molKeys = ['mw', 'logp', 'tpsa', 'pm_cm_s', 'name'];
    for (const [k, v] of Object.entries(values)) {
      if (molKeys.includes(k)) this.mol[k] = v; else if (k in DEFAULTS) this.sys[k] = v;
    }
    if ('logp' in values || 'tpsa' in values) delete this.mol.pm_cm_s;
    this.update();
  }

  getState() {
    const c = course(toMol(this.mol), this.sys);
    return { name: this.mol.name, picked: this.picked(), edited: this.edited(), ...c.summary, params: c.r.p, permeability: c.r.pm, blood_brain_clearance_Lh: c.r.clIn, provenance: provenance(toMol(this.mol), this.sys) };
  }

  /** The entry of the list the molecule was picked from, or null. */
  picked() { return this.current !== null && this.compounds[this.current] ? this.compounds[this.current].name : null; }

  /** True once a slider or set() has changed the numbers of the picked molecule. */
  edited() { return this.current !== null && isEdited(this.mol, this.compounds[this.current]); }

  choose(i, rerender = true) {
    if (!this.compounds[i]) return;
    this.current = i;
    this.mol = { ...this.compounds[i] };
    if (rerender) this.update();
  }

  build() {
    this.built = true;
    const pick = this.compounds.length
      ? `<label class="pick">Molecule <select aria-label="Molecule">${this.compounds.map((c, i) => `<option value="${i}">${esc(c.name)}</option>`).join('')}<option value="custom" hidden>custom values</option></select></label>`
      : '';
    const sl = (k, label, min, max, step) => `<label><span>${label}</span><output data-o="${k}"></output><input type="range" data-k="${k}" min="${min}" max="${max}" step="${step}" aria-label="${label}"></label>`;
    this.root.innerHTML = `<style>${CSS}</style>
      <div class="card">
        <header><h3>Plasma, brain and lysosome over time</h3><span class="sub">three-compartment model, a dose of 1 into plasma at time zero</span></header>
        ${pick}
        <div class="err" role="alert"></div>
        <div class="legend"><span><i style="background:var(--_pl)"></i>plasma</span><span><i style="background:var(--_br)"></i>brain</span><span><i style="background:var(--_ly)"></i>lysosome</span></div>
        <div class="chart" data-c="a" tabindex="0" aria-label="Concentrations against time. Left and right arrow keys move the marker."><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Concentrations of plasma, brain and lysosome against time"></svg></div>
        <h4>Brain over plasma, and the window where Kp,uu is read</h4>
        <div class="chart" data-c="b" tabindex="0" aria-label="Ratio of brain to plasma against time. Left and right arrow keys move the marker."><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Ratio of brain to plasma against time"></svg></div>
        <div class="at" aria-live="polite"></div>
        <div class="readout" aria-live="polite"></div>
        <p class="verdict" aria-live="polite"></p>
        <h4>The molecule and the run</h4>
        <div class="controls">
          ${sl('logp', 'logP', RANGES.logp[0], RANGES.logp[1], 0.01)}
          ${sl('tpsa', 'TPSA (A^2)', RANGES.tpsa[0], RANGES.tpsa[1], 0.1)}
          ${sl('mw', 'Molecular weight', RANGES.mw[0], RANGES.mw[1], 1)}
          ${sl('pm', 'Permeability, log10 (cm/s)', -9, -2.5, 0.01)}
          ${sl('tEnd', 'Length of the run (h)', 1, 120, 1)}
        </div>
        <details><summary>System parameters</summary><div class="controls" style="margin-top:0.6rem">
          ${sl('bbbSA', 'Lumped BBB area, log10 (cm^2)', 0.5, 3.5, 0.01)}
          ${sl('clRenal', 'Renal clearance (L/h)', 0, 2, 0.01)}
          ${sl('clHepatic', 'Hepatic clearance (L/h)', 0, 5, 0.01)}
          ${sl('efflux', 'Efflux factor, out over in', 0.1, 5, 0.01)}
          ${sl('kUp', 'Lysosomal uptake (1/h)', 0.01, 2, 0.01)}
          ${sl('kEx', 'Lysosomal release (1/h)', 0.01, 1, 0.01)}
        </div></details>
        <div class="row"><span>Concentration scale</span><button type="button" class="btn" data-scale="log">logarithmic</button><button type="button" class="btn" data-scale="linear">linear</button><button type="button" class="btn" data-reset>reset</button></div>
        <details><summary>Kp,uu read the same way for other run lengths</summary><div class="tbl"></div></details>
        <details><summary>Record of this calculation</summary><pre class="rec"></pre></details>
        <p class="note">The values are computed from the model's equations in closed form. The system parameters are those of the original calculation, and one lumped area stands in for the blood-brain barrier; none of them is fitted here.</p>
      </div>`;
    const $ = (q) => this.root.querySelector(q);
    this.svgA = $('[data-c=a] svg');
    this.svgB = $('[data-c=b] svg');
    const molKeys = { logp: 'logp', tpsa: 'tpsa', mw: 'mw' };
    this.root.querySelectorAll('input[type=range]').forEach((inp) => {
      inp.addEventListener('input', () => {
        const k = inp.dataset.k, v = Number(inp.value);
        if (k in molKeys) { this.mol[k] = v; if (k !== 'mw') delete this.mol.pm_cm_s; } else if (k === 'pm') this.mol.pm_cm_s = 10 ** v;
        else if (k === 'bbbSA') this.sys.bbbSA = 10 ** v;
        else this.sys[k] = v;
        this.update(k);
      });
    });
    const pickEl = $('.pick select');
    if (pickEl) pickEl.addEventListener('change', () => { if (pickEl.value !== 'custom') this.choose(Number(pickEl.value)); });
    this.root.querySelectorAll('[data-scale]').forEach((b) => b.addEventListener('click', () => { this.scale = b.dataset.scale; this.update(); }));
    $('[data-reset]').addEventListener('click', () => { this.sys = {}; if (this.current !== null) this.choose(this.current, false); this.t = null; this.update(); });
    for (const c of this.root.querySelectorAll('.chart')) {
      const move = (e) => {
        if (!this.geom) return;
        const r = c.querySelector('svg').getBoundingClientRect();
        const x = ((e.clientX - r.left) / r.width) * W;
        this.t = Math.max(0, Math.min(this.geom.tEnd, ((x - M.l) / (W - M.l - M.r)) * this.geom.tEnd));
        this.marker();
      };
      c.addEventListener('pointermove', move);
      c.addEventListener('pointerdown', move);
      c.addEventListener('keydown', (e) => {
        if (!this.geom) return;
        const step = this.geom.tEnd / (e.shiftKey ? 20 : 100);
        const keys = { ArrowLeft: -step, ArrowRight: step };
        if (e.key in keys) this.t = Math.max(0, Math.min(this.geom.tEnd, (this.t ?? this.geom.windowStart) + keys[e.key]));
        else if (e.key === 'Home') this.t = 0;
        else if (e.key === 'End') this.t = this.geom.tEnd;
        else return;
        e.preventDefault();
        this.marker();
      });
    }
  }

  update(skip) {
    if (!this.built) return;
    const $ = (q) => this.root.querySelector(q);
    const errs = [this.error, ...this.attrErrors].filter(Boolean).join(' ');
    $('.err').textContent = errs;
    let c, rec;
    try {
      c = course(toMol(this.mol), this.sys);
      rec = provenance(toMol(this.mol), this.sys);
    } catch (e) {
      // Nothing from an earlier, valid state stays on the page next to the message.
      $('.err').textContent = `${errs} ${e.message}`.trim();
      for (const q of ['.readout', '.verdict', '.tbl', '.at', '.rec']) $(q).textContent = '';
      this.svgA.innerHTML = '';
      this.svgB.innerHTML = '';
      this.c = null;
      this.geom = null;
      return;
    }
    this.c = c;
    const s = c.summary, p = c.r.p, tEnd = p.tEnd;
    this.geom = { tEnd, windowStart: s.windowStart };
    if (this.t === null || this.t > tEnd) this.t = s.windowStart;

    // controls
    const set = (k, v) => { const el = $(`input[data-k="${k}"]`); if (el && k !== skip) el.value = v; };
    const out = (k, t) => { const o = $(`[data-o="${k}"]`); if (o) o.textContent = t; };
    const m = this.mol, derived = m.pm_cm_s === undefined;
    set('logp', m.logp ?? 0); set('tpsa', m.tpsa ?? 0); set('mw', m.mw); set('pm', Math.log10(c.r.pm)); set('tEnd', tEnd); set('bbbSA', Math.log10(p.bbbSA));
    for (const k of ['clRenal', 'clHepatic', 'efflux', 'kUp', 'kEx']) set(k, p[k]);
    out('logp', derived ? num(m.logp) : 'not used, permeability given'); out('tpsa', derived ? num(m.tpsa) : 'not used, permeability given'); out('mw', num(m.mw));
    out('pm', `${num(c.r.pm)} cm/s${derived ? ', from logP and TPSA' : ', given'}`); out('tEnd', `${tEnd} h`); out('bbbSA', `${num(p.bbbSA)} cm^2`);
    for (const k of ['clRenal', 'clHepatic', 'efflux', 'kUp', 'kEx']) out(k, num(p[k]));
    const sel = $('.pick select');
    if (sel && this.current !== null) {
      // Once a slider or set() has changed the numbers, the picker says so instead of naming a molecule whose numbers are gone.
      const edited = this.edited();
      sel.querySelector('option[value=custom]').hidden = !edited;
      sel.value = edited ? 'custom' : String(this.current);
    }
    this.root.querySelectorAll('[data-scale]').forEach((b) => b.setAttribute('aria-pressed', String(b.dataset.scale === this.scale)));

    // readout and words, all computed
    $('.readout').innerHTML = [
      ['Kp,uu (window mean)', num(s.kpuu)], ['class', s.guarded ? `${s.class}, not meaningful here` : s.class], ['ratio at window start', num(s.ratioStart)], ['ratio at window end', num(s.ratioEnd)],
      ['change across window', `x${num(s.ratioGrowth)}`], ['brain half-life (as defined in the model)', s.tHalf === null ? 'n/a' : `${num(s.tHalf)} h`],
      ['brain Cmax', num(s.cmax)], ['lysosome, window mean', num(s.lysoSS)], ['plasma half-life', `${num(halfLife(s.kPlasma))} h`],
      ['slow brain-lysosome half-life', `${num(halfLife(s.kSlow))} h`], ['blood-brain clearance in', `${num(c.r.clIn)} L/h`],
    ].map(([k, v]) => `<div>${k}<strong>${v}</strong></div>`).join('');
    const flat = s.ratioGrowth < FLAT_LIMIT;
    if (s.guarded) {
      $('.verdict').textContent = `In this run plasma has fallen to a mean of ${num(s.plasmaWindow)} of the dose across the window, below ${num(GUARD * 1000)}. The original calculation adds ${GUARD} to that mean before dividing, so here the added constant, not the model, sets the ratio. Kp,uu is not a ratio of two real concentrations for these values; shorten the run or lower the permeability.`;
    } else if (s.ratioGrowth === null) {
      $('.verdict').textContent = 'No brain concentration builds up in this run (the permeability is zero), so there is no ratio to compare across the window.';
    } else $('.verdict').textContent = flat
      ? `Across the window (${num(s.windowStart)} to ${num(s.windowEnd)} h) the ratio changes by a factor of ${num(s.ratioGrowth)}, so Kp,uu here is close to a steady-state ratio.`
      : `Across the window (${num(s.windowStart)} to ${num(s.windowEnd)} h) the ratio rises by a factor of ${num(s.ratioGrowth)}, so this Kp,uu belongs to a run of ${tEnd} h and is not a steady-state ratio. The table below shows it for other run lengths.`;
    const rows = [...new Set([...HORIZONS, tEnd])].sort((a, b) => a - b);
    let ht = null;
    try {
      ht = horizonTable(toMol(this.mol), this.sys, rows);
    } catch (e) {
      $('.tbl').textContent = `The table could not be computed: ${e.message}`;
    }
    if (ht) $('.tbl').innerHTML = `<table><thead><tr><th>run length (h)</th><th>Kp,uu</th><th>class</th></tr></thead><tbody>${ht.map((r) => `<tr class="${r.tEnd === tEnd ? 'cur' : ''}"><td>${r.tEnd}</td><td>${num(r.kpuu)}</td><td>${classify(r.kpuu)}</td></tr>`).join('')}</tbody></table>`;
    $('.rec').textContent = [
      `${rec.tool} ${rec.version}`, `input, SHA-256   ${rec.inputSha256}`, `model, SHA-256   ${rec.modelSha256}`,
      `input   ${JSON.stringify(rec.input)}`, 'The hashes are of the canonical text of the input and of the model constants; the same input and version give the same two values anywhere.',
    ].join('\n');

    this.draw(c);
    this.marker();
    this.dispatchEvent(new CustomEvent('pbpk-course-change', {
      detail: { name: m.name, picked: this.picked(), edited: this.edited(), kpuu: s.kpuu, class: s.class, guarded: s.guarded, tHalf: s.tHalf, cmax: s.cmax, lysoSS: s.lysoSS, ratioGrowth: s.ratioGrowth, tEnd, permeability: c.r.pm, inputSha256: rec.inputSha256 },
      bubbles: true, composed: true,
    }));
  }

  draw(c) {
    const { t, cp, cb, cl, ratio, r, summary: s } = c;
    const tEnd = r.p.tEnd, logScale = this.scale === 'log';
    const px = (v) => M.l + (v / tEnd) * (W - M.l - M.r);
    const base = (yfun, yTicks, extra, curves) => {
      let g = '';
      for (let v = 0, step = niceStep(tEnd, 8); v <= tEnd + 1e-9; v += step) g += `<line class="grid" x1="${px(v)}" x2="${px(v)}" y1="${M.t}" y2="${H - M.b}"/><text x="${px(v)}" y="${H - M.b + 16}" text-anchor="middle">${num(Number(v.toFixed(6)))}</text>`;
      g += `<rect class="win" x="${px(s.windowStart)}" y="${M.t}" width="${px(s.windowEnd) - px(s.windowStart)}" height="${H - M.t - M.b}"/>`;
      yTicks.forEach(([v, label]) => { g += `<line class="grid" x1="${M.l}" x2="${W - M.r}" y1="${yfun(v)}" y2="${yfun(v)}"/><text x="${M.l - 8}" y="${yfun(v) + 4}" text-anchor="end">${label}</text>`; });
      g += `<line class="axis" x1="${M.l}" x2="${W - M.r}" y1="${H - M.b}" y2="${H - M.b}"/><text x="${(M.l + W - M.r) / 2}" y="${H - 4}" text-anchor="middle">time (h)</text>`;
      g += extra;
      for (const [cls, arr] of curves) g += `<path class="line ${cls}" d="${path(arr, yfun)}"/>`;
      return g;
    };
    const path = (arr, yfun) => {
      let d = '', pen = false;
      arr.forEach((v, i) => {
        if (!(v > 0) || !Number.isFinite(yfun(v))) { pen = false; return; }
        d += `${pen ? 'L' : 'M'}${px(t[i]).toFixed(1)} ${yfun(v).toFixed(1)}`;
        pen = true;
      });
      return d;
    };
    const scaleOf = (values, floorDecades) => {
      const pos = values.filter((v) => v > 0 && Number.isFinite(v));
      const top = Math.max(...pos), hi = Math.ceil(Math.log10(top * 1.05));
      const lo = Math.max(Math.floor(Math.log10(Math.min(...pos))), hi - floorDecades);
      return { hi, lo, y: (v) => M.t + ((hi - Math.log10(Math.max(v, 10 ** lo))) / (hi - lo)) * (H - M.t - M.b) };
    };
    // A: concentrations
    let yA, ticksA;
    const winFrom = Math.floor((1 - WINDOW) * t.length + 1e-9);
    if (logScale) {
      const sc = scaleOf([...cp, ...cb.slice(8), ...cl.slice(8)], 10);
      yA = sc.y; ticksA = []; for (let e = sc.lo; e <= sc.hi; e++) ticksA.push([10 ** e, decade(e)]);
      this.yA = (v) => yA(v);
    } else {
      const top = Math.max(...cp, ...cb, ...cl) * 1.05, step = niceStep(top), max = Math.ceil(top / step) * step;
      yA = (v) => M.t + ((max - v) / max) * (H - M.t - M.b); ticksA = []; for (let v = 0; v <= max + step / 2; v += step) ticksA.push([v, num(Number(v.toFixed(8)))]);
      this.yA = yA;
    }
    this.svgA.innerHTML = base(yA, ticksA, `<text x="${(px(s.windowStart) + px(s.windowEnd)) / 2}" y="${M.t + 12}" text-anchor="middle">window</text>`, [['pl', cp], ['br', cb], ['ly', cl]]);
    // B: ratio, always logarithmic (it spans decades)
    const early = ratio.slice(Math.max(8, Math.floor(ratio.length * 0.02)));
    const sb = scaleOf([...early, CLASS_LIMITS.moderate, CLASS_LIMITS.high], 8);
    this.yB = sb.y;
    const ticksB = []; for (let e = sb.lo; e <= sb.hi; e++) ticksB.push([10 ** e, decade(e)]);
    let extra = '';
    for (const [lim, name] of [[CLASS_LIMITS.moderate, 'MODERATE 0.1'], [CLASS_LIMITS.high, 'HIGH 0.3']]) {
      extra += `<line class="lim" x1="${M.l}" x2="${W - M.r + 6}" y1="${sb.y(lim)}" y2="${sb.y(lim)}"/><text x="${W - M.r + 9}" y="${sb.y(lim) + 3.5}" style="font-size:10px">${name}</text>`;
    }
    extra += `<line class="kp" x1="${px(s.windowStart)}" x2="${px(s.windowEnd)}" y1="${sb.y(s.kpuu)}" y2="${sb.y(s.kpuu)}"/><text class="big" x="${W - M.r + 9}" y="${sb.y(s.kpuu) + 3.5}" style="font-size:10.5px">Kp,uu ${num(s.kpuu)}</text>`;
    this.svgB.innerHTML = base(sb.y, ticksB, extra, [['ra', ratio.map((v, i) => (i < 8 ? NaN : v))]]);
    this.px = px;
  }

  marker() {
    if (!this.c || this.t === null) return;
    const c = this.c, t = this.t, [pl, br, ly] = concentrationsAt(c.r, t), ra = pl > 0 ? br / pl : NaN;
    const x = this.px(t);
    const dot = (cls, y) => (Number.isFinite(y) ? `<circle class="${cls}" cx="${x}" cy="${y}" r="4"/>` : '');
    const old = (svg) => svg.querySelectorAll('.mkg').forEach((n) => n.remove());
    old(this.svgA); old(this.svgB);
    const ns = 'http://www.w3.org/2000/svg';
    const add = (svg, html) => { const g = document.createElementNS(ns, 'g'); g.setAttribute('class', 'mkg'); g.innerHTML = html; svg.appendChild(g); };
    const yA = (v) => (v > 0 || this.scale === 'linear' ? this.yA(v) : NaN);
    add(this.svgA, `<line class="mk" x1="${x}" x2="${x}" y1="${M.t}" y2="${H - M.b}"/>${dot('dot-pl', yA(pl))}${dot('dot-br', yA(br))}${dot('dot-ly', yA(ly))}`);
    add(this.svgB, `<line class="mk" x1="${x}" x2="${x}" y1="${M.t}" y2="${H - M.b}"/>${dot('dot-ra', ra > 0 ? this.yB(ra) : NaN)}`);
    this.root.querySelector('.at').textContent = `t = ${num(t)} h: plasma ${num(pl)}, brain ${num(br)}, lysosome ${num(ly)}, brain over plasma ${num(ra)}`;
  }
}

if (!customElements.get('pbpk-course')) customElements.define('pbpk-course', PbpkCourse);
export { PbpkCourse, permeability };
