# Pocket sentry

A phone-only motion sentry that runs in the browser, built for iPhone Safari.

- **Camera tab:** frame-differencing motion detection with a heatmap, ignore zones, a 10-second arm delay, and an evidence log. Each alert saves a snapshot with a SHA-256 hash and a hash chain (`chain = SHA256(prev_chain|sha256|time|trigger)`). Verify re-checks both, and Export shares the images plus `manifest.json`.
- **Sonar tab:** plays a near-ultrasonic tone and reads Doppler shifts to tell whether motion is toward or away. It can run alongside the camera, with alert modes for camera only, camera or sonar, and camera and sonar agree.

Open the GitHub Pages link on the phone and allow camera access. Everything stays on the device. Add `#demo` to the URL for a simulated sonar run.
