# Pocket sentry

A phone-only motion sentry that runs in the browser, built for iPhone Safari.

- **Camera tab:** frame-differencing motion detection with a heatmap, ignore zones, a 10-second arm delay, and an evidence log. Each alert saves a snapshot with a SHA-256 hash and a hash chain (`chain = SHA256(prev_chain|sha256|time|trigger)`). Verify re-checks both, and Export shares the images plus `manifest.json`.
- **Sonar tab:** plays a near-ultrasonic tone and reads Doppler shifts to tell whether motion is toward or away. It can run alongside the camera, with alert modes for camera only, camera or sonar, and camera and sonar agree.

Open the GitHub Pages link on the phone and allow camera access. Everything stays on the device. Add `#demo` to the URL for a simulated sonar run.

## Sonar probe (`probe.html`)

A hardware test bench for the planned chirp sonar, separate from the app above. It runs a 16–22.5 kHz tone sweep to measure what the phone's speaker and mic actually pass, then sends 10 ms linear chirps 25 times a second through an AudioWorklet that transmits and captures in the same callback. Each echo is measured against the direct speaker-to-mic arrival, so unknown audio latency cancels out. Readouts: nearest and strongest echo distance, direct-path level, timing jitter, an echogram, and a "Copy report" button. `probe-dsp.js` holds the DSP (FFT matched filter, direct-path lock, near-field nulling, CA-CFAR); `node test/probe.test.js` runs it, and the real worklet, against simulated rooms.
