// Pocket sonar probe: DSP core. Pure functions and classes, no DOM, so Node tests can load it.
// Chirp generation, FFT matched filter, direct-path lock, near-field nulling, CA-CFAR, tone sweep analysis.
(function (root) {
  'use strict';
  const TAU = 2 * Math.PI;

  // Speed of sound in dry air, m/s, from temperature in Celsius.
  function speedOfSound(tempC) { return 331.3 * Math.sqrt(1 + tempC / 273.15); }

  function tukey(n, L, alpha) {
    const r = alpha * (L - 1) / 2;
    if (r <= 0) return 1;
    if (n < r) return 0.5 * (1 - Math.cos(Math.PI * n / r));
    if (n > L - 1 - r) return 0.5 * (1 - Math.cos(Math.PI * (L - 1 - n) / r));
    return 1;
  }

  // Linear up-chirp f1 -> f2 over Tc seconds, Tukey-windowed to avoid clicks.
  function makeChirp(fs, f1, f2, Tc, alpha) {
    const L = Math.round(Tc * fs), c = new Float32Array(L), k = (f2 - f1) / Tc;
    for (let n = 0; n < L; n++) {
      const t = n / fs;
      c[n] = tukey(n, L, alpha) * Math.sin(TAU * (f1 * t + 0.5 * k * t * t));
    }
    return c;
  }

  // In-place iterative radix-2 complex FFT with precomputed tables.
  class FFT {
    constructor(n) {
      if (n & (n - 1)) throw new Error('FFT size must be a power of two');
      this.n = n;
      this.rev = new Uint32Array(n);
      const bits = Math.log2(n);
      for (let i = 0; i < n; i++) {
        let r = 0;
        for (let b = 0; b < bits; b++) r |= ((i >> b) & 1) << (bits - 1 - b);
        this.rev[i] = r;
      }
      this.cos = new Float64Array(n / 2); this.sin = new Float64Array(n / 2);
      for (let i = 0; i < n / 2; i++) { this.cos[i] = Math.cos(TAU * i / n); this.sin[i] = Math.sin(TAU * i / n); }
    }
    run(re, im, inverse) {
      const n = this.n, rev = this.rev, C = this.cos, S = this.sin, sg = inverse ? 1 : -1;
      for (let i = 0; i < n; i++) {
        const j = rev[i];
        if (j > i) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
      }
      for (let size = 2; size <= n; size <<= 1) {
        const half = size >> 1, step = n / size;
        for (let i = 0; i < n; i += size) {
          for (let j = i, k = 0; j < i + half; j++, k += step) {
            const l = j + half, wr = C[k], wi = sg * S[k];
            const tr = re[l] * wr - im[l] * wi, ti = re[l] * wi + im[l] * wr;
            re[l] = re[j] - tr; im[l] = im[j] - ti; re[j] += tr; im[j] += ti;
          }
        }
      }
      if (inverse) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
    }
  }

  // Matched filter: correlates a segment with the chirp via FFT, keeps only the chirp band,
  // and returns the analytic (complex) output. |out[lag]| ~ amplitude of a chirp arriving at lag.
  class MatchedFilter {
    constructor(fs, chirp, f1, f2, n, hann) {
      this.n = n; this.fft = new FFT(n); this.L = chirp.length;
      this.re = new Float64Array(n); this.im = new Float64Array(n);
      this.cr = new Float64Array(n); this.ci = new Float64Array(n);
      let E = 0;
      for (let i = 0; i < chirp.length; i++) { this.cr[i] = chirp[i]; E += chirp[i] * chirp[i]; }
      this.fft.run(this.cr, this.ci, false);
      this.scale = 2 / E;
      // Optional Hann weighting across the chirp band: lower range sidelobes, but a ~1.6x wider
      // mainlobe and ~2 dB less SNR. Off by default; in simulation flat weighting detected far walls better.
      const m = hann ? 0 : 500;            // flat weighting keeps the chirp's Tukey skirts
      this.kLo = Math.max(1, Math.floor((f1 - m) / fs * n));
      this.kHi = Math.min(n / 2 - 1, Math.ceil((f2 + m) / fs * n));
      this.win = new Float64Array(n);
      const span = this.kHi - this.kLo;
      let e = 0, ew = 0;
      for (let k = this.kLo; k <= this.kHi; k++) {
        this.win[k] = hann ? 0.5 - 0.5 * Math.cos(2 * Math.PI * (k - this.kLo) / span) : 1;
        const p = this.cr[k] * this.cr[k] + this.ci[k] * this.ci[k];
        e += p; ew += p * this.win[k];
      }
      this.scale *= e / ew;   // keep the peak amplitude estimate unbiased
    }
    run(seg, len) {
      const { re, im, cr, ci, n, kLo, kHi, scale } = this;
      if (len + this.L > n) throw new Error('segment too long for FFT size');
      re.fill(0); im.fill(0);
      for (let i = 0; i < len; i++) re[i] = seg[i];
      this.fft.run(re, im, false);
      for (let k = 0; k < n; k++) {
        if (k < kLo || k > kHi) { re[k] = 0; im[k] = 0; continue; }
        const a = re[k], b = im[k], w = scale * this.win[k];
        re[k] = (a * cr[k] + b * ci[k]) * w;
        im[k] = (b * cr[k] - a * ci[k]) * w;
      }
      this.fft.run(re, im, true);
    }
  }

  // Sub-sample peak offset from three neighbouring magnitudes, in [-0.5, 0.5].
  function parabolic(a, b, c) {
    const d = a - 2 * b + c;
    if (d === 0) return 0;
    return Math.max(-0.5, Math.min(0.5, 0.5 * (a - c) / d));
  }

  // Cell-averaging CFAR over power array P[from..to). Returns local maxima above threshold.
  function cfar(P, from, to, guard, train, alpha, cum, minSep) {
    cum[0] = 0;
    for (let i = 0; i < to; i++) cum[i + 1] = cum[i] + P[i];
    const hits = [];
    for (let j = from; j < to; j++) {
      let sum = 0, cnt = 0;
      const lo1 = j - guard - train, hi1 = j - guard, lo2 = j + guard + 1, hi2 = j + guard + train + 1;
      if (lo1 >= 0) { sum += cum[hi1] - cum[lo1]; cnt += train; }
      if (hi2 <= to) { sum += cum[hi2] - cum[lo2]; cnt += train; }
      if (!cnt) continue;
      const noise = sum / cnt, v = P[j];
      if (v <= alpha * noise) continue;
      let peak = true;
      for (let q = Math.max(from, j - minSep); q <= Math.min(to - 1, j + minSep); q++) if (P[q] > v) { peak = false; break; }
      if (peak) hits.push({ j, snrDb: 10 * Math.log10(v / (noise + 1e-30)) });
    }
    return hits;
  }

  // Hann-windowed Goertzel amplitude of frequency f in x[off..off+len).
  function toneAmp(x, off, len, f, fs) {
    const w = TAU * f / fs, coeff = 2 * Math.cos(w);
    let s1 = 0, s2 = 0, wsum = 0;
    for (let i = 0; i < len; i++) {
      const h = 0.5 - 0.5 * Math.cos(TAU * i / (len - 1));
      wsum += h;
      const s = x[off + i] * h + coeff * s1 - s2;
      s2 = s1; s1 = s;
    }
    const pw = s1 * s1 + s2 * s2 - coeff * s1 * s2;
    return 2 * Math.sqrt(Math.max(pw, 0)) / wsum;
  }

  // Tone sweep plan and analysis. Each step: tone for `on` samples then silence until `step`.
  function sweepPlan(fs) {
    const top = Math.min(22500, fs / 2 - 600), freqs = [];
    for (let f = 16000; f <= top; f += 250) freqs.push(f);
    return { freqs, step: Math.round(0.36 * fs), on: Math.round(0.2 * fs), guard: Math.round(0.1 * fs) };
  }
  function analyzeSweep(x, fs, plan) {
    const { freqs, step, on, guard } = plan, out = [];
    for (let s = 0; s < freqs.length; s++) {
      const b = s * step, f = freqs[s];
      if (b + step > x.length) break;
      const tone = toneAmp(x, b + guard, on - guard, f, fs);
      const quiet = toneAmp(x, b + on + guard, step - on - guard, f, fs);
      // Floor both at -140 dBFS so digital silence can't produce absurd ratios.
      const toneDb = Math.max(-140, 20 * Math.log10(tone + 1e-12)), quietDb = Math.max(-140, 20 * Math.log10(quiet + 1e-12));
      out.push({ f, toneDb, quietDb, snr: toneDb <= -100 ? 0 : toneDb - quietDb });
    }
    return out;
  }
  // Widest contiguous band around 18-19 kHz that stays within `drop` dB of the reference and >= minSnr.
  function pickBand(res, drop, minSnr) {
    if (!res.length) return null;
    let ref = res.reduce((a, b) => Math.abs(b.f - 18500) < Math.abs(a.f - 18500) ? b : a);
    if (ref.snr < minSnr) ref = res.reduce((a, b) => b.snr > a.snr ? b : a);
    if (ref.snr < minSnr) return null;
    const ok = r => r.snr >= Math.max(minSnr, ref.snr - drop);
    let i = res.indexOf(ref), lo = i, hi = i;
    while (lo > 0 && ok(res[lo - 1])) lo--;
    while (hi < res.length - 1 && ok(res[hi + 1])) hi++;
    if (res[hi].f - res[lo].f < 1000) return null;   // a sliver of band is not usable
    return { f1: res[lo].f, f2: res[hi].f, refSnr: ref.snr };
  }

  // 16-bit PCM mono WAV.
  function wav(samples, fs) {
    const n = samples.length, buf = new ArrayBuffer(44 + n * 2), v = new DataView(buf);
    const str = (o, s) => { for (let i = 0; i < s.length; i++) v.setUint8(o + i, s.charCodeAt(i)); };
    str(0, 'RIFF'); v.setUint32(4, 36 + n * 2, true); str(8, 'WAVE'); str(12, 'fmt ');
    v.setUint32(16, 16, true); v.setUint16(20, 1, true); v.setUint16(22, 1, true);
    v.setUint32(24, fs, true); v.setUint32(28, fs * 2, true); v.setUint16(32, 2, true); v.setUint16(34, 16, true);
    str(36, 'data'); v.setUint32(40, n * 2, true);
    for (let i = 0; i < n; i++) v.setInt16(44 + i * 2, Math.max(-1, Math.min(1, samples[i])) * 32767, true);
    return buf;
  }

  // Ranging engine. Feed it consecutive captured frames (frame k = samples k*N .. k*N+N-1 on the
  // transmit clock, chirp starting at each frame's first sample). It locks onto the direct
  // speaker->mic path, then measures every echo relative to it, so unknown I/O latency cancels.
  class Ranger {
    constructor(fs, f1, f2, opts) {
      const o = opts || {};
      this.fs = fs; this.f1 = f1; this.f2 = f2;
      this.Tc = o.Tc || 0.01;
      this.N = Math.round((o.Tf || 0.04) * fs);
      this.chirp = makeChirp(fs, f1, f2, this.Tc, 0.25);
      this.L = this.chirp.length;
      this.c = o.c || 343;
      this.maxR = o.maxRange || 5;
      this.pre = 64;
      this.M = Math.ceil(2 * 6 / 331 * fs);           // bins kept: up to 6 m even when warm
      this.S = this.pre + 24 + this.M + this.L;   // full-overlap lags up to pre+20+M
      const n = 4096;
      if (this.N + this.L > n || this.S + this.L > n) throw new Error('frame too long for 4096 FFT');
      this.mf = new MatchedFilter(fs, this.chirp, f1, f2, n);
      this.seg = new Float32Array(n);
      this.frames = new Map();
      this.alphaDb = o.alphaDb || 12;
      this.calOffset = 0;
      this.dropped = 0; this.lastK = null; this.kmax = -1;
      this.lockAcc = new Float64Array(this.N); this.lockCount = 0;
      this.tau = null; this.lockRatio = 0;
      const M = this.M;
      this.bgRe = new Float64Array(M); this.bgIm = new Float64Array(M);
      this.mRe = new Float64Array(M); this.mIm = new Float64Array(M);
      this.ps = new Float64Array(M); this.mm = new Float64Array(M);
      this.cum = new Float64Array(M + 1); this.sortBuf = new Float64Array(M);
      this.dposHist = [];
      this.resetTracking();
    }
    resetTracking() { this.nbg = 0; this.nps = 0; this.nm = 0; this.drift = 0; this.dposHist.length = 0; }
    rangeOf(j) { return this.c * j / this.fs / 2 + this.calOffset; }      // j = samples after direct path
    binOf(R) { return (R - this.calOffset) * 2 / this.c * this.fs; }
    get(abs, len, out) {
      const N = this.N;
      for (let i = 0; i < len; i++) {
        const a = abs + i, k = Math.floor(a / N), f = this.frames.get(k);
        if (!f) return false;
        out[i] = f[a - k * N];
      }
      return true;
    }
    push(k, data) {
      if (this.lastK !== null && k !== this.lastK + 1) this.dropped += Math.max(0, k - this.lastK - 1);
      this.lastK = k;
      this.frames.set(k, data); this.frames.delete(k - 12);
      if (k > this.kmax) this.kmax = k;
      const results = [];
      if (this.tau === null) { this.lockStep(); return results; }
      while (this.next <= this.kmax) {
        const endAbs = this.next * this.N + this.tau + this.S - 1;
        if (Math.floor(endAbs / this.N) > this.kmax) break;
        const r = this.processFrame(this.next);
        this.next++;
        if (r) results.push(r);
      }
      return results;
    }
    lockStep() {
      const kk = this.kmax - 1, N = this.N, L = this.L;
      if (kk < 3) return;                      // skip warm-up frames
      if (!this.get(kk * N, N + L, this.seg)) return;
      this.mf.run(this.seg, N + L);
      const re = this.mf.re, im = this.mf.im;
      for (let lag = 0; lag < N; lag++) this.lockAcc[lag] += Math.hypot(re[lag], im[lag]);
      if (++this.lockCount < 6) return;
      let best = 0;
      for (let lag = 1; lag < N; lag++) if (this.lockAcc[lag] > this.lockAcc[best]) best = lag;
      const sorted = Float64Array.from(this.lockAcc).sort();
      this.lockRatio = this.lockAcc[best] > 0 ? this.lockAcc[best] / (sorted[N >> 1] + 1e-30) : 1;
      this.directLag = best;                  // direct path position within a frame, samples
      this.tau = best - this.pre;
      this.next = kk;
      this.resetTracking();
    }
    processFrame(p) {
      const { N, pre, M, S, seg, mf } = this;
      if (!this.get(p * N + this.tau, S, seg)) return null;
      mf.run(seg, S);
      const re = mf.re, im = mf.im;
      let dp = pre, best = 0;
      for (let i = pre - 20; i <= pre + 20; i++) { const m = Math.hypot(re[i], im[i]); if (m > best) { best = m; dp = i; } }
      const off = parabolic(Math.hypot(re[dp - 1], im[dp - 1]), best, Math.hypot(re[dp + 1], im[dp + 1]));
      if (Math.abs(dp - pre) > 3) { if (++this.drift >= 5) { this.tau += dp - pre; this.resetTracking(); } }
      else this.drift = 0;
      this.dposHist.push(this.tau + dp + off); if (this.dposHist.length > 50) this.dposHist.shift();

      const a = this.nbg < 30 ? 1 / (this.nbg + 1) : 0.03; this.nbg++;
      const jNear0 = this.binOf(0.35) - this.binOf(0), jNear1 = this.binOf(0.45) - this.binOf(0);
      const ps = this.ps, mm = this.mm, firstPs = this.nps++ === 0, firstM = this.nm++ === 0;
      for (let j = 0; j < M; j++) {
        let pr = re[dp + j], pi = im[dp + j];
        if (j < jNear1) {                    // near-field: subtract the learned static response
          this.bgRe[j] += a * (pr - this.bgRe[j]); this.bgIm[j] += a * (pi - this.bgIm[j]);
          const w = j < jNear0 ? 1 : (jNear1 - j) / (jNear1 - jNear0);
          pr -= w * this.bgRe[j]; pi -= w * this.bgIm[j];
        }
        const P = pr * pr + pi * pi;
        ps[j] = firstPs ? P : 0.85 * ps[j] + 0.15 * P;   // ~0.25 s average for static echoes
        if (firstM) { this.mRe[j] = pr; this.mIm[j] = pi; mm[j] = 0; }
        else {
          const dr = pr - this.mRe[j], di = pi - this.mIm[j];
          mm[j] = dr * dr + di * di;
          this.mRe[j] += 0.1 * dr; this.mIm[j] += 0.1 * di;
        }
      }
      const jStart = Math.max(8, Math.ceil(this.binOf(0.15) - this.binOf(0)));
      const jEnd = Math.min(M, Math.ceil(this.binOf(this.maxR) - this.binOf(0)));
      const sb = this.sortBuf.subarray(0, jEnd - jStart);
      for (let j = jStart; j < jEnd; j++) sb[j - jStart] = ps[j];
      sb.sort();
      const floor = sb[sb.length >> 1] + 1e-30;
      const hits = cfar(ps, jStart, jEnd, 16, 32, Math.pow(10, this.alphaDb / 10), this.cum, 12)
        .map(h => ({ R: this.rangeOf(h.j - off), snrDb: h.snrDb, aboveFloorDb: 10 * Math.log10(ps[h.j] / floor) }));
      let mBest = jStart, mSum = 0;
      for (let j = jStart; j < jEnd; j++) { mSum += mm[j]; if (mm[j] > mm[mBest]) mBest = j; }
      const mRatio = mm[mBest] / (mSum / (jEnd - jStart) + 1e-30);
      return {
        p, off, directDb: 20 * Math.log10(best + 1e-12), floorDb: 10 * Math.log10(floor),
        hits, motion: mRatio > 12 && this.nm > 10 ? { R: this.rangeOf(mBest - off), ratioDb: 10 * Math.log10(mRatio) } : null,
        jitter: this.jitter(), jStart, jEnd,
      };
    }
    jitter() {
      const h = this.dposHist; if (h.length < 5) return null;
      const m = h.reduce((s, v) => s + v, 0) / h.length;
      return Math.sqrt(h.reduce((s, v) => s + (v - m) * (v - m), 0) / h.length);
    }
  }

  const api = { speedOfSound, tukey, makeChirp, FFT, MatchedFilter, parabolic, cfar, toneAmp, sweepPlan, analyzeSweep, pickBand, wav, Ranger };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.ProbeDSP = api;
})(typeof self !== 'undefined' ? self : this);
