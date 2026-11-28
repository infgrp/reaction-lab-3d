/* 반응 효과음 — 소리 파일 없이 Web Audio 로 합성한다 (인터넷 없이 동작)
 *  시작      : 낮게 차오르는 바람 소리
 *  결합 끊김 : 끊어지는 결합마다 '톡' 하고 튀는 소리 (차수가 클수록 낮고 묵직하게)
 *  이동      : 원자들이 옮겨 가는 동안 흐르는 바람 소리 (원자가 많을수록 넓게)
 *  결합 생성 : 새 결합마다 맑은 종소리, 화음으로 쌓인다
 *  마무리    : 발열이면 따뜻한 울림 + 반짝임(열이 클수록 크게), 흡열이면 차갑게 내려가는 소리
 *  브라우저는 사용자가 한 번 누른 뒤에야 소리를 허락하므로, 재생 버튼을 누를 때 켠다
 */
const ReactionSound = (() => {
  let ctx = null, master = null, verb = null, enabled = true;

  function ready() {
    if (!enabled) return null;
    if (!ctx) {
      const AC = window.AudioContext || window.webkitAudioContext;
      if (!AC) { enabled = false; return null; }
      ctx = new AC();
      master = ctx.createDynamicsCompressor();
      master.threshold.value = -16; master.ratio.value = 4;
      const out = ctx.createGain(); out.gain.value = 0.85;
      master.connect(out); out.connect(ctx.destination);
      // 짧은 잔향 (지수 감쇠 잡음 임펄스)
      verb = ctx.createConvolver();
      const len = ctx.sampleRate * 1.6, ir = ctx.createBuffer(2, len, ctx.sampleRate);
      for (let ch = 0; ch < 2; ch++) { const d = ir.getChannelData(ch); for (let i = 0; i < len; i++) d[i] = (Math.random() * 2 - 1) * Math.pow(1 - i / len, 3.2); }
      verb.buffer = ir;
      const wet = ctx.createGain(); wet.gain.value = 0.28;
      verb.connect(wet); wet.connect(master);
    }
    if (ctx.state === "suspended") ctx.resume();
    return ctx;
  }
  const now = () => ctx.currentTime;
  // 소리 하나를 마스터와 잔향으로 보낸다
  function out(node, wet = 0.5) {
    node.connect(master);
    if (wet > 0) { const g = ctx.createGain(); g.gain.value = wet; node.connect(g); g.connect(verb); }
  }
  function env(g, t, a, peak, d) {
    g.gain.setValueAtTime(0.0001, t);
    g.gain.exponentialRampToValueAtTime(peak, t + a);
    g.gain.exponentialRampToValueAtTime(0.0001, t + a + d);
  }
  function tone(f0, t, dur, { type = "sine", gain = 0.2, f1 = null, a = 0.006, wet = 0.5 } = {}) {
    const o = ctx.createOscillator(), g = ctx.createGain();
    o.type = type; o.frequency.setValueAtTime(f0, t);
    if (f1) o.frequency.exponentialRampToValueAtTime(f1, t + dur);
    env(g, t, a, gain, dur); o.connect(g); out(g, wet);
    o.start(t); o.stop(t + a + dur + 0.05);
  }
  let noiseBuf = null;
  function noise(t, dur, { gain = 0.2, f0 = 800, f1 = 800, q = 1, type = "bandpass", a = 0.02, wet = 0.4 } = {}) {
    if (!noiseBuf) { noiseBuf = ctx.createBuffer(1, ctx.sampleRate * 2, ctx.sampleRate); const d = noiseBuf.getChannelData(0); for (let i = 0; i < d.length; i++) d[i] = Math.random() * 2 - 1; }
    const s = ctx.createBufferSource(), f = ctx.createBiquadFilter(), g = ctx.createGain();
    s.buffer = noiseBuf; s.loop = true;
    f.type = type; f.Q.value = q; f.frequency.setValueAtTime(f0, t); f.frequency.exponentialRampToValueAtTime(f1, t + a + dur);
    env(g, t, a, gain, dur); s.connect(f); f.connect(g); out(g, wet);
    s.start(t); s.stop(t + a + dur + 0.05);
  }
  // 비조화 배음을 섞은 종소리
  function bell(f, t, gain = 0.1, dur = 1.6) {
    for (const [m, gm, dm] of [[1, 1, 1], [2.76, 0.42, 0.55], [5.4, 0.2, 0.32], [8.93, 0.08, 0.2]]) tone(f * m, t, dur * dm, { gain: gain * gm, a: 0.004, wet: 0.7 });
  }
  const safe = fn => (...args) => { try { if (ready()) fn(...args); } catch (e) { console.warn("sound", e); } };

  const PENTA = [0, 2, 4, 7, 9, 12, 14, 16, 19, 21, 24];
  const note = (base, i) => base * Math.pow(2, PENTA[i % PENTA.length] / 12);

  return {
    get enabled() { return enabled; },
    set enabled(v) { enabled = v; if (!v && ctx) ctx.suspend(); if (v) ready(); },
    unlock: () => { try { ready(); } catch (e) { console.warn("sound", e); enabled = false; } },
    // 시작: 차오르는 바람
    start: safe(() => {
      const t = now();
      noise(t, 0.9, { gain: 0.09, f0: 180, f1: 900, q: 0.8, a: 0.35 });
      tone(110, t, 0.9, { gain: 0.05, f1: 165, a: 0.3, type: "triangle" });
    }),
    // 결합이 끊어짐: 결합 차수 목록을 받아 조금씩 엇갈려 '톡'
    breakBonds: safe(orders => {
      const t = now(), n = Math.min(orders.length, 12), gap = Math.min(0.09, 0.6 / Math.max(1, n));
      orders.slice(0, n).forEach((o, i) => {
        const ti = t + i * gap + Math.random() * 0.02, f = 520 / Math.sqrt(o) * (0.9 + Math.random() * 0.25);
        tone(f, ti, 0.12, { type: "triangle", gain: 0.11, f1: f * 0.45, a: 0.002, wet: 0.35 });
        noise(ti, 0.05, { gain: 0.07, f0: 3200, f1: 1800, q: 2.5, a: 0.001, wet: 0.2 });
      });
    }),
    // 이동: 원자들이 옮겨 가는 동안의 바람 (dur 초)
    travel: safe((dur, atoms) => {
      const t = now(), w = Math.min(1, atoms / 20);
      noise(t, dur, { gain: 0.05 + 0.04 * w, f0: 400, f1: 1400 + 800 * w, q: 0.6, a: dur * 0.45 });
      noise(t + dur * 0.2, dur * 0.8, { gain: 0.03, f0: 2200, f1: 600, q: 1.5, a: dur * 0.3 });
    }),
    // 결합이 생김: 새 결합마다 종소리, 오음 음계로 올라가며 화음
    formBonds: safe(count => {
      const t = now(), n = Math.min(count, 12), gap = Math.min(0.08, 0.55 / Math.max(1, n));
      for (let i = 0; i < n; i++) bell(note(523.25, i), t + i * gap, 0.075 / Math.sqrt(1 + i * 0.15), 1.4);
    }),
    // 마무리: ΔH(kJ) 부호와 크기로
    finish: safe(dH => {
      const t = now(), s = Math.min(1, Math.abs(dH) / 1500);
      if (dH < 0) {                                      // 발열: 따뜻한 울림 + 반짝임
        tone(70, t, 0.9 + s, { gain: 0.18 + 0.12 * s, f1: 42, a: 0.01, wet: 0.6 });
        noise(t, 0.5 + 0.6 * s, { gain: 0.06 + 0.08 * s, f0: 900, f1: 160, q: 0.7, a: 0.01 });
        for (const [i, f] of [261.63, 329.63, 392, 523.25].entries()) tone(f, t + 0.05 + i * 0.05, 1.6 + s, { gain: 0.045, type: "triangle", wet: 0.8 });
        const sparks = 3 + Math.round(6 * s);
        for (let i = 0; i < sparks; i++) tone(1800 + Math.random() * 2400, t + 0.15 + i * 0.07, 0.25, { gain: 0.025, wet: 0.9 });
      } else {                                           // 흡열: 차갑게 내려가는 소리
        tone(880, t, 1.1, { gain: 0.06, f1: 330, type: "sine", wet: 0.8 });
        tone(660, t + 0.08, 1.2, { gain: 0.04, f1: 247, type: "triangle", wet: 0.8 });
        noise(t, 0.9, { gain: 0.04, f0: 4000, f1: 900, q: 3, a: 0.05, wet: 0.7 });
      }
    }),
    click: safe(() => tone(1400, now(), 0.05, { gain: 0.03, a: 0.001, wet: 0.1 })),
  };
})();
