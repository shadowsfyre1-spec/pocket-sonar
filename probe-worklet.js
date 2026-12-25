// Pocket sonar probe: audio-thread processor. Transmits and captures in the same callback,
// so every captured sample has a known position on the transmit clock.
// Modes: idle (silence, no capture), chirp (periodic chirp), sweep (stepped tones).
class ProbeProcessor extends AudioWorkletProcessor {
  constructor() {
    super();
    this.t = 0; this.mode = 'idle'; this.gain = 0.5;
    this.N = 1920; this.chirp = null; this.base = 0;
    this.buf = new Float32Array(this.N); this.fill = 0; this.k = 0;
    this.port.onmessage = (e) => this.onMsg(e.data);
  }
  onMsg(m) {
    if (m.type === 'gain') { this.gain = m.gain; return; }
    if (m.type === 'idle') { this.mode = 'idle'; return; }
    if (m.type === 'chirp') { this.chirp = m.chirp; this.N = m.N; }
    if (m.type === 'sweep') { this.freqs = m.freqs; this.step = m.step; this.on = m.on; this.N = m.N; this.done = false; }
    this.mode = m.type;
    this.base = this.t + 128;               // start on a fresh, known sample index
    this.buf = new Float32Array(this.N); this.fill = 0; this.k = 0;
  }
  process(inputs, outputs) {
    const inp = inputs[0] && inputs[0][0], out = outputs[0], n = out[0].length;
    const mode = this.mode, N = this.N, g = this.gain;
    for (let i = 0; i < n; i++) {
      const rel = this.t - this.base;
      let s = 0;
      if (rel >= 0) {
        if (mode === 'chirp') {
          const idx = rel % N;
          if (idx < this.chirp.length) s = this.chirp[idx] * g;
        } else if (mode === 'sweep') {
          const st = Math.floor(rel / this.step);
          if (st < this.freqs.length) {
            const p = rel - st * this.step;
            if (p < this.on) {
              const ramp = Math.min(1, p / 240, (this.on - p) / 240);
              s = g * ramp * Math.sin(2 * Math.PI * this.freqs[st] * rel / sampleRate);
            }
          } else if (!this.done) { this.done = true; this.port.postMessage({ type: 'sweepDone' }); }
        }
      }
      for (let ch = 0; ch < out.length; ch++) out[ch][i] = s;
      if (mode !== 'idle' && rel >= 0) {
        this.buf[this.fill++] = inp ? inp[i] : 0;
        if (this.fill === N) {
          this.port.postMessage({ type: 'frame', mode, k: this.k++, data: this.buf, hasInput: !!inp }, [this.buf.buffer]);
          this.buf = new Float32Array(N); this.fill = 0;
        }
      }
      this.t++;
    }
    return true;
  }
}
registerProcessor('probe', ProbeProcessor);
