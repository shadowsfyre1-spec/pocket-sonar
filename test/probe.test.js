// Node test: runs the real worklet processor in a simulated loopback room and checks the ranger.
// Usage: node test/probe.test.js
'use strict';
const fs = require('fs'), path = require('path'), assert = require('assert');
const D = require('../probe-dsp.js');
const FS = 48000;

function loadWorklet() {
  let Proc;
  const port = { msgs: [], postMessage(m) { this.msgs.push(m); } };
  const sandbox = { sampleRate: FS, AudioWorkletProcessor: class { constructor() { this.port = port; } }, registerProcessor: (n, c) => { Proc = c; } };
  new Function(...Object.keys(sandbox), fs.readFileSync(path.join(__dirname, '../probe-worklet.js'), 'utf8'))(...Object.values(sandbox));
  return { proc: new Proc(), port };
}

// Room: output -> input with I/O latency, direct path, echoes, noise. Optional moving target.
function simulate({ latency, direct, echoes, noise, seconds, setup, mover }) {
  const { proc, port } = loadWorklet();
  setup(proc);
  const total = Math.round(seconds * FS), tx = new Float32Array(total + 128), c = 343;
  let rng = 12345; const rnd = () => ((rng = (Math.imul(rng, 1664525) + 1013904223) >>> 0) / 4294967296) - 0.5;
  for (let t0 = 0; t0 < total; t0 += 128) {
    const inp = new Float32Array(128), out = [new Float32Array(128), new Float32Array(128)];
    for (let i = 0; i < 128; i++) {
      const t = t0 + i; let x = 0;
      const at = d => { const q = t - latency - d; if (q < 0) return 0; const a = Math.floor(q), f = q - a; return tx[a] * (1 - f) + (tx[a + 1] || 0) * f; };
      x += direct * at(0);
      for (const e of echoes) x += e.amp * at(2 * e.R / c * FS);
      if (mover) { const R = mover.R0 + mover.v * t / FS; x += mover.amp * at(2 * R / c * FS); }
      inp[i] = x + noise * rnd() * 3.46;   // uniform with std = noise
    }
    proc.process([[inp]], [out]);
    tx.set(out[0], t0);
  }
  return port.msgs;
}

let pass = 0;
function check(name, fn) { fn(); pass++; console.log('ok  ' + name); }

check('FFT round trip', () => {
  const f = new D.FFT(64), re = new Float64Array(64), im = new Float64Array(64);
  for (let i = 0; i < 64; i++) re[i] = Math.sin(i) + i * 0.01;
  const orig = Float64Array.from(re); f.run(re, im, false); f.run(re, im, true);
  for (let i = 0; i < 64; i++) assert(Math.abs(re[i] - orig[i]) < 1e-9 && Math.abs(im[i]) < 1e-9);
});

check('matched filter peak amplitude and position', () => {
  const ch = D.makeChirp(FS, 18000, 22000, 0.01, 0.25), mf = new D.MatchedFilter(FS, ch, 18000, 22000, 4096);
  const seg = new Float32Array(2000); for (let i = 0; i < ch.length; i++) seg[700 + i] = 0.2 * ch[i];
  mf.run(seg, 2000); let b = 0; for (let i = 0; i < 1500; i++) if (Math.hypot(mf.re[i], mf.im[i]) > Math.hypot(mf.re[b], mf.im[b])) b = i;
  assert.strictEqual(b, 700); assert(Math.abs(Math.hypot(mf.re[b], mf.im[b]) - 0.2) < 0.01, 'amp ' + Math.hypot(mf.re[b], mf.im[b]));
});

function runRanger(opts) {
  const r = new D.Ranger(FS, 18000, 22000, { c: 343 }), res = [];
  const msgs = simulate({ ...opts, setup: p => { p.onMsg({ type: 'gain', gain: 0.5 }); p.onMsg({ type: 'chirp', chirp: r.chirp, N: r.N }); } });
  for (const m of msgs) if (m.type === 'frame') res.push(...r.push(m.k, m.data));
  return { r, res };
}

for (const latency of [256, 1234, 3000.4, 5871]) {
  check(`walls at 0.6, 1.5, 3.2 m found with I/O latency ${latency} samples`, () => {
    const { r, res } = runRanger({ latency, direct: 0.3, echoes: [{ R: 0.6, amp: 0.01 }, { R: 1.5, amp: 0.006 }, { R: 3.2, amp: 0.003 }], noise: 0.001, seconds: 3 });
    assert(r.tau !== null, 'locked'); assert(res.length > 40, 'frames ' + res.length);
    const last = res.slice(-20);
    for (const R of [0.6, 1.5, 3.2]) {
      const found = last.filter(x => x.hits.some(h => Math.abs(h.R - R) < 0.03)).length;
      assert(found >= 18, `R=${R} found in ${found}/20 frames; last hits ${JSON.stringify(last[19].hits)}`);
    }
    const ghosts = last.reduce((s, x) => s + x.hits.filter(h => ![0.6, 1.5, 3.2].some(R => Math.abs(h.R - R) < 0.1)).length, 0);
    assert(ghosts <= 4, 'ghost detections ' + ghosts);
    assert(last[19].jitter < 0.2, 'jitter ' + last[19].jitter);
  });
}

check('no false walls in an empty room', () => {
  const { res } = runRanger({ latency: 2000, direct: 0.3, echoes: [], noise: 0.002, seconds: 3 });
  const n = res.slice(-25).reduce((s, x) => s + x.hits.length, 0);
  assert(n <= 3, 'false alarms in 25 frames: ' + n);
});

check('hand approaching through the near field shows in the motion channel', () => {
  const { res } = runRanger({ latency: 900, direct: 0.3, echoes: [], mover: { R0: 0.5, v: -0.1, amp: 0.02 }, noise: 0.002, seconds: 2.5 });
  const last = res.slice(-10), m = last.filter(x => x.motion);
  assert(m.length >= 7, 'motion frames ' + m.length);
  const x = m[m.length - 1], expect = 0.5 - 0.1 * (x.p * 0.04);
  assert(Math.abs(x.motion.R - expect) < 0.08, `motion at ${x.motion.R} expected ~${expect}`);
});

check('moving target flagged in motion channel', () => {
  const { res } = runRanger({ latency: 1500, direct: 0.3, echoes: [{ R: 2.0, amp: 0.006 }], mover: { R0: 1.0, v: 0.5, amp: 0.006 }, noise: 0.002, seconds: 3 });
  const last = res.slice(-15), m = last.filter(x => x.motion);
  assert(m.length >= 10, 'motion frames ' + m.length);
  const x = m[m.length - 1], expect = 1.0 + 0.5 * (x.p * 0.04);
  assert(Math.abs(x.motion.R - expect) < 0.25, `motion at ${x.motion.R} expected ~${expect}`);
});

check('tone sweep recovers a high-frequency roll-off', () => {
  const plan = D.sweepPlan(FS), { proc, port } = loadWorklet();
  proc.onMsg({ type: 'gain', gain: 0.5 }); proc.onMsg({ type: 'sweep', freqs: plan.freqs, step: plan.step, on: plan.on, N: 4096 });
  // Loopback through a crude low-pass: response falls 6 dB per 500 Hz above 20 kHz (two-tap model via per-frequency gain is
  // hard in time domain), so emulate by scaling captured frames afterwards per step instead.
  const total = plan.freqs.length * plan.step + 20000, cap = new Float32Array(total + 8192);
  let rng = 7; const rnd = () => ((rng = (Math.imul(rng, 1664525) + 1013904223) >>> 0) / 4294967296) - 0.5;
  for (let t0 = 0; t0 < total; t0 += 128) {
    const out = [new Float32Array(128), new Float32Array(128)], inp = new Float32Array(128);
    proc.process([[inp]], [out]);
    for (let i = 0; i < 128; i++) {
      const st = Math.floor((t0 + i - 128) / plan.step), f = plan.freqs[st] || 16000;
      const g = f > 20000 ? Math.pow(10, -6 * (f - 20000) / 500 / 20) : 1;
      if (t0 + i + 2000 < cap.length) cap[t0 + i + 2000] += out[0][i] * 0.05 * g;
    }
  }
  for (let i = 0; i < cap.length; i++) cap[i] += rnd() * 0.0005;
  const res = D.analyzeSweep(cap.subarray(128 + 2000), FS, plan);
  const band = D.pickBand(res, 10, 15);
  assert(band && band.f1 === 16000 && band.f2 >= 20500 && band.f2 <= 21250, JSON.stringify(band));
});

check('WAV header', () => { const b = D.wav(new Float32Array(10), FS); assert.strictEqual(b.byteLength, 64); });
console.log(`\n${pass} checks passed`);
