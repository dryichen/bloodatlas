/* The cell cloud: the healthy reference in three dimensions, one point per cell, drawn with WebGL2.
   One canvas serves the whole site: the first page and the plate of every gene, class and condition take it over in turn, so the same
   cells change color, or walk to another arrangement, instead of being drawn anew.

   A scene is { pos, look, ... }: pos names an arrangement (three numbers per point, about -1 to 1), look is a color per key (the class of a
   cell, or its small neighborhood). The strip of scenes is moved through by a number: 0 is the first scene, 1.5 is half way from the second
   to the third. This file knows nothing about blood: what is drawn, and what a point means, is decided in app.js. */
window.BDCA_CLOUD = (() => {
'use strict';
const VS = `#version 300 es
precision highp float;
precision highp int;
in vec3 a_from; in vec3 a_to; in float a_lag; in uint a_k0; in uint a_k1;
uniform highp sampler2D u_p0, u_p1;
uniform mat3 u_r0, u_r1;
uniform vec2 u_c0, u_c1, u_vp;
uniform vec4 u_a0, u_a1;                 /* scale, point size, opacity, depth cue of the two scenes */
uniform float u_t, u_stag, u_look, u_loose, u_turn, u_dpr, u_time, u_far;   /* u_far: 1 from outside, less inside the cloud */
uniform vec3 u_ptr;                      /* where the pointer is, and how much it counts (0 to 1) */
flat out vec4 v_col; flat out float v_soft;
float rnd(uint n) { n = (n << 13U) ^ n; n = n * (n * n * 15731U + 789221U) + 1376312589U; return float(n & 0x7fffffffU) / float(0x7fffffff); }
void main() {
  uint id = uint(gl_VertexID);
  float h1 = rnd(id * 3U + 11U), h2 = rnd(id * 5U + 71U), h3 = rnd(id * 7U + 131U);
  float t = clamp(u_t * (1.0 + u_stag) - u_stag * a_lag, 0.0, 1.0);
  t = t * t * t * (t * (t * 6.0 - 15.0) + 10.0);
  vec3 A = u_r0 * a_from * u_a0.x, B = u_r1 * a_to * u_a1.x;
  vec3 P = mix(A, B, t);
  float way = 4.0 * t * (1.0 - t), s = mix(u_a0.x, u_a1.x, t);
  P += way * u_loose * s * (vec3(h1, h2, h3) - 0.5);
  float w = (1.0 - t) * u_turn, cw = cos(w), sw = sin(w);
  P = vec3(cw * P.x + sw * P.z, P.y, cw * P.z - sw * P.x);
  /* the cells are never quite still */
  P += s * 0.0016 * vec3(sin(u_time * 0.7 + h1 * 40.0), cos(u_time * 0.6 + h2 * 40.0), sin(u_time * 0.5 + h3 * 40.0));
  float D = 3.1 * s, per = D / max(D * 0.18, D - P.z);
  vec2 q = mix(u_c0, u_c1, t) + vec2(P.x, -P.y) * per;
  /* under the pointer the cells part a little, as under a lens, and shine */
  vec2 dq = q - u_ptr.xy; float lens = u_ptr.z * exp(-dot(dq, dq) / 5800.0);
  q += dq * lens * 0.26;
  gl_Position = vec4(q.x / u_vp.x * 2.0 - 1.0, 1.0 - q.y / u_vp.y * 2.0, 0.0, 1.0);
  vec4 c = mix(texelFetch(u_p0, ivec2(int(a_k0), 0), 0), texelFetch(u_p1, ivec2(int(a_k1), 0), 0), u_look);
  float cue = mix(u_a0.w, u_a1.w, t), deep = clamp(P.z / s, -1.0, 1.0);
  float near = mix(1.0, mix(0.3, 1.22, smoothstep(-0.85, 0.75, deep)), cue);
  float size = mix(u_a0.y, u_a1.y, t) * per * mix(0.8, 1.28, c.a) * mix(0.82, 1.18, h1) * (1.0 + 0.55 * lens);
  /* the few cells closest to the reader are out of focus */
  float blur = cue * u_far * step(0.988, h2) * smoothstep(0.1, 0.7, deep);
  size = mix(size, size * 6.5, blur);
  float o = min(1.0, mix(u_a0.z, u_a1.z, t) * near * mix(0.1, 1.0, c.a * c.a) * mix(1.0, 0.1, blur) * (1.0 + 0.9 * lens));
  gl_PointSize = c.a <= 0.0 ? 0.0 : max(1.0, size * u_dpr);
  if (c.a <= 0.0) gl_Position = vec4(2.0, 2.0, 0.0, 1.0);
  v_col = vec4(mix(c.rgb * mix(0.72, 1.0, smoothstep(0.0, 1.0, near)), vec3(1.0), 0.16 * lens), o);
  v_soft = mix(0.7, 0.05, blur);
}`;
const FS = `#version 300 es
precision mediump float;
flat in vec4 v_col; flat in float v_soft; out vec4 o;
void main() { float r = length(gl_PointCoord - 0.5) * 2.0; float a = v_col.a * (1.0 - smoothstep(v_soft, 1.0, r)); o = vec4(v_col.rgb * a, a * 0.86); }`;
/* the ground: the color of the plate, a light behind the cells, and a grain that keeps the gradient from showing steps */
const BV = `#version 300 es
in vec2 a_q; void main() { gl_Position = vec4(a_q, 0.0, 1.0); }`;
const BF = `#version 300 es
precision highp float;
uniform vec2 u_px, u_c; uniform vec3 u_deep, u_glow; uniform float u_rad, u_fade; out vec4 o;
void main() { vec2 p = vec2(gl_FragCoord.x, u_px.y - gl_FragCoord.y); float d = length((p - u_c) * vec2(1.0, 1.12)) / u_rad;
  vec2 q = (p - 0.5 * u_px) / (0.5 * u_px); float e = dot(q, q);          /* on a plate the light ends before the canvas does */
  float g = mix(exp(-d * d * 1.9), exp(-e * 2.6) * smoothstep(1.0, 0.35, e), u_fade);
  float n = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715)))) - 0.5;
  o = vec4(mix(u_deep, u_glow, g) + n / 160.0, 1.0); }`;

/* the light: the cells drawn small once more, what they were a moment ago kept and fading (a trail while they walk), the whole blurred and added to the picture */
const CF = `#version 300 es
precision mediump float;
uniform sampler2D u_s; uniform vec2 u_size; uniform float u_gain; out vec4 o;
void main() { o = vec4(texture(u_s, gl_FragCoord.xy / u_size).rgb * u_gain, 1.0); }`;
const LF = `#version 300 es
precision mediump float;
uniform sampler2D u_s; uniform vec2 u_size, u_dir; out vec4 o;
void main() { vec2 p = gl_FragCoord.xy / u_size; vec3 c = texture(u_s, p).rgb * 0.227027;
  c += (texture(u_s, p + u_dir * 1.384615).rgb + texture(u_s, p - u_dir * 1.384615).rgb) * 0.316216;
  c += (texture(u_s, p + u_dir * 3.230769).rgb + texture(u_s, p - u_dir * 3.230769).rgb) * 0.070270;
  o = vec4(c, 1.0); }`;
const MF = `#version 300 es
precision mediump float;
uniform sampler2D u_b, u_t; uniform vec2 u_size; uniform float u_bloom, u_trail; out vec4 o;
void main() { vec2 p = gl_FragCoord.xy / u_size; o = vec4(texture(u_b, p).rgb * u_bloom + texture(u_t, p).rgb * u_trail, 0.0); }`;
const GLOW = 0.54, TRAIL = 0.42, LENS = 5800;      // how much of the blurred light, and of the trail, is added; the reach of the lens under the pointer (pixels, squared; the same number is in the shader)

const rotation = (yaw, pitch) => { const a = Math.cos(yaw), b = Math.sin(yaw), c = Math.cos(pitch), d = Math.sin(pitch); return [a, d * b, -c * b, 0, c, d, b, -d * a, c * a]; };   // by columns: about the upright axis, then toward the reader
const smooth = (x) => { x = Math.max(0, Math.min(1, x)); return x * x * (3 - 2 * x); };
const hex = (c) => [1, 3, 5].map((k) => parseInt(c.slice(k, k + 2), 16) / 255);

function make({ n, still = false }) {
  const cv = document.createElement('canvas');
  cv.className = 'cloud'; cv.setAttribute('aria-hidden', 'true');
  const gl = cv.getContext('webgl2', { alpha: false, antialias: false, depth: false, stencil: false, powerPreference: 'high-performance' });
  if (!gl) return null;
  const sh = (type, src) => { const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s); if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error('cloud: ' + gl.getShaderInfoLog(s)); return s; };
  const program = (v, f, names) => { const p = gl.createProgram(); gl.attachShader(p, sh(gl.VERTEX_SHADER, v)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, f)); names.forEach((a, i) => gl.bindAttribLocation(p, i, a)); gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error('cloud: ' + gl.getProgramInfoLog(p)); const u = {}; for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const k = gl.getActiveUniform(p, i).name; u[k] = gl.getUniformLocation(p, k); } return { p, u }; };
  const main = program(VS, FS, ['a_from', 'a_to', 'a_lag', 'a_k0', 'a_k1']), back = program(BV, BF, ['a_q']), keep = program(BV, CF, ['a_q']), soften = program(BV, LF, ['a_q']), lit = program(BV, MF, ['a_q']);
  const quad = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, quad); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
  const buf = (data) => { const b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW); return b; };
  const pos = {}, keys = {}, lags = {}, raw = {};
  gl.disable(gl.DEPTH_TEST); gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);

  /* a look: one color (r, g, b, emphasis: 0 is not drawn) per key */
  const look = (key, rgba) => { const tex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, tex); gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, rgba.length / 4, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, rgba);
    for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.NEAREST], [gl.TEXTURE_MAG_FILTER, gl.NEAREST], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
    return { key, tex, rgba }; };

  let host = null, S = [], W = 0, H = 0, dpr = 1, at = 0, aim = 0, yaw = 0, pitch = 0, vy = 0, leanX = 0, leanY = 0, toX = 0, toY = 0, raf = 0, last = 0, time = 0, dirty = true, seen = false, count = n, slow = 0, sleepy = false, onframe = null, intro = null, held = false, front = null, sway = 0;
  let ground = { deep: [0, 0, 0], glow: [0, 0, 0], fade: 0 };
  /* the light is drawn at half the size and blurred at a quarter; a machine that cannot keep up loses it first */
  let L = null, light = true, moving = 0, ptr = [0, 0], lens = 0, lensTo = 0;
  const target = (w, h) => { const tex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, tex); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
    const fb = gl.createFramebuffer(); gl.bindFramebuffer(gl.FRAMEBUFFER, fb); gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0); gl.clearColor(0, 0, 0, 1); gl.clear(gl.COLOR_BUFFER_BIT); gl.bindFramebuffer(gl.FRAMEBUFFER, null); return { tex, fb, w, h }; };
  function lights() {
    if (L) for (const t of Object.values(L)) { gl.deleteFramebuffer(t.fb); gl.deleteTexture(t.tex); }
    L = null; if (!light || cv.width < 8 || cv.height < 8) return;
    const w = cv.width >> 1, hh = cv.height >> 1; L = { a: target(w, hh), b: target(w, hh), p: target(w >> 1, hh >> 1), q: target(w >> 1, hh >> 1) };
  }
  const sample = (unit, tex, loc) => { gl.activeTexture(gl.TEXTURE0 + unit); gl.bindTexture(gl.TEXTURE_2D, tex); gl.uniform1i(loc, unit); };
  const screen = (P, to, set) => { gl.bindFramebuffer(gl.FRAMEBUFFER, to ? to.fb : null); const w = to ? to.w : cv.width, hh = to ? to.h : cv.height; gl.viewport(0, 0, w, hh); gl.useProgram(P.p);
    for (let k = 1; k < 5; k++) gl.disableVertexAttribArray(k); attr(0, quad, 2, gl.FLOAT); gl.uniform2f(P.u.u_size, w, hh); set(P.u); gl.drawArrays(gl.TRIANGLES, 0, 3); };
  const calm = () => still || sleepy;
  const io = 'IntersectionObserver' in window ? new IntersectionObserver((es) => { seen = es[es.length - 1].isIntersecting; if (seen) wake(); }, { rootMargin: '60px' }) : null;
  const ro = new ResizeObserver(() => size());
  function size() {
    if (!host) return;
    const r = host.getBoundingClientRect(); W = Math.round(r.width); H = Math.round(r.height);
    if (!W || !H) return;
    dpr = Math.min(window.devicePixelRatio || 1, 2, Math.sqrt(5.5e6 / (W * H))) * (slow > 1 ? 0.75 : 1);
    cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); lights(); dirty = true; wake();
  }
  /* where a scene stands on the canvas, and then how close the reader has come */
  const base = (s) => (s.at ? s.at(W, H) : { x: W / 2, y: H / 2, s: Math.min(W, H) * 0.42 });
  let near = { z: 1, x: 0, y: 0 }, goal = { z: 1, x: 0, y: 0 };
  const fit = (s) => { const F = base(s); return { x: F.x + near.x, y: F.y + near.y, s: F.s * near.z }; };
  const coming = () => Math.abs(goal.z / near.z - 1) > 0.0008 || Math.abs(goal.x - near.x) + Math.abs(goal.y - near.y) > 0.15;
  const turn = (s) => (s.flat ? rotation(leanX * 0.35, leanY * 0.35) : rotation(yaw + (s.yaw || 0) + leanX, pitch + (s.pitch || 0) + leanY));
  const where = () => { const i = Math.min(S.length - 1, Math.floor(at)), f = at - i, j = Math.min(S.length - 1, i + 1); return { i, j, t: i === j ? 0 : Math.max(0, Math.min(1, (f - 0.2) / 0.6)) }; };
  function attr(loc, b, sizeOf, type, whole) { gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.enableVertexAttribArray(loc); if (whole) gl.vertexAttribIPointer(loc, sizeOf, type, 0, 0); else gl.vertexAttribPointer(loc, sizeOf, type, type === gl.UNSIGNED_BYTE, 0, 0); }
  function draw(dt = 0) {
    const { i, j, t } = where(), a = S[i], b = S[j], A = fit(a), B = fit(b), T = intro ? intro.t : t;
    const e = smooth(t), cx = A.x + (B.x - A.x) * e, cy = A.y + (B.y - A.y) * e, rad = (A.s + (B.s - A.s) * e) * 1.55;
    const u = main.u, start = intro && intro.t < 1;
    let l0, l1, m;
    if (start) { l0 = intro.look; l1 = a.look; m = smooth(intro.t * 1.5 - 0.2); }
    else if (t > 0) { l0 = a.look; l1 = b.look; m = e; }
    else { l0 = a.was || a.look; l1 = a.look; m = a.was ? smooth(a.fade) : 1; }
    const ra = turn(start && intro.scene ? intro.scene : a), rb = start ? turn(a) : turn(b), bb = start ? A : B, sb = start ? a : b;
    const thin = Math.sqrt(n / count), big = (s, F) => (s.size || 1.7) * (s.grow ? (F.s / s.grow) * Math.pow(near.z, s.exact ? 0 : -0.5) : 1) * (s.exact ? 1 : Math.min(1.5, thin));
    /* the cells, into whatever is bound; k: the size of that picture against the canvas */
    const cells = (k) => {
      gl.useProgram(main.p);
      attr(0, pos[start ? intro.pos : a.pos], 3, gl.FLOAT); attr(1, pos[start ? a.pos : b.pos], 3, gl.FLOAT); attr(2, lags[start ? intro.lag : b.lag || 'any'], 1, gl.UNSIGNED_BYTE);
      attr(3, keys[l0.key], 1, gl.UNSIGNED_SHORT, true); attr(4, keys[l1.key], 1, gl.UNSIGNED_SHORT, true);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, l0.tex); gl.uniform1i(u.u_p0, 0); gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, l1.tex); gl.uniform1i(u.u_p1, 1);
      gl.uniformMatrix3fv(u.u_r0, false, ra); gl.uniformMatrix3fv(u.u_r1, false, rb);
      gl.uniform2f(u.u_c0, A.x, A.y); gl.uniform2f(u.u_c1, bb.x, bb.y); gl.uniform2f(u.u_vp, W, H);
      gl.uniform4f(u.u_a0, A.s, big(a, A), a.alpha ?? 0.8, a.flat ? 0 : 1); gl.uniform4f(u.u_a1, bb.s, big(sb, bb), sb.alpha ?? 0.8, sb.flat ? 0 : 1);
      gl.uniform1f(u.u_t, start ? intro.t : t); gl.uniform1f(u.u_stag, start ? intro.stag ?? 1.3 : 0.7); gl.uniform1f(u.u_look, m); gl.uniform1f(u.u_loose, start ? 0.5 : 0.7); gl.uniform1f(u.u_turn, start ? intro.turn ?? -2.2 : 0); gl.uniform1f(u.u_dpr, dpr * k); gl.uniform1f(u.u_time, calm() ? 0 : time); gl.uniform1f(u.u_far, 1 / (near.z * near.z));
      gl.uniform3f(u.u_ptr, ptr[0], ptr[1], lens);
      gl.drawArrays(gl.POINTS, 0, count);
    };
    const fx = light && L;
    if (fx) {
      /* what was there a moment ago, fainter; over it the cells as they are now, the brighter of the two kept; then blurred twice */
      gl.disable(gl.BLEND); screen(keep, L.b, (q) => { sample(2, L.a.tex, q.u_s); gl.uniform1f(q.u_gain, calm() ? 0 : Math.exp(-dt / 0.19)); });
      gl.enable(gl.BLEND); gl.blendEquation(gl.MAX); cells(L.b.w / cv.width); gl.blendEquation(gl.FUNC_ADD); gl.disable(gl.BLEND);
      const soft = (from, to, x, y) => screen(soften, to, (q) => { sample(2, from.tex, q.u_s); gl.uniform2f(q.u_dir, x / from.w, y / from.h); });
      soft(L.b, L.p, 1, 0); soft(L.p, L.q, 0, 1); soft(L.q, L.p, 2.2, 0); soft(L.p, L.q, 0, 2.2);
      [L.a, L.b] = [L.b, L.a];
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.viewport(0, 0, cv.width, cv.height);
    gl.disable(gl.BLEND); gl.useProgram(back.p);
    for (let k = 1; k < 5; k++) gl.disableVertexAttribArray(k);
    attr(0, quad, 2, gl.FLOAT);
    gl.uniform2f(back.u.u_px, cv.width, cv.height); gl.uniform2f(back.u.u_c, cx * dpr, cy * dpr); gl.uniform3fv(back.u.u_deep, ground.deep); gl.uniform3fv(back.u.u_glow, ground.glow); gl.uniform1f(back.u.u_rad, rad * dpr); gl.uniform1f(back.u.u_fade, ground.fade);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.enable(gl.BLEND); cells(1);
    if (fx) { gl.blendFunc(gl.ONE, gl.ONE); screen(lit, null, (q) => { sample(2, L.q.tex, q.u_b); sample(3, L.a.tex, q.u_t); gl.uniform1f(q.u_bloom, GLOW * ((a.glow ?? 1) + ((sb.glow ?? 1) - (a.glow ?? 1)) * (start ? 1 : e))); gl.uniform1f(q.u_trail, TRAIL * moving); }); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA); }
    if (onframe) onframe({ i, j, t, W, H, at, intro: start ? T : 1, z: near.z });
  }
  let late = 0, seenFrames = 0;
  function tick(now) {
    raf = 0;
    if (!host || !S.length || !W) return;
    const gap = last ? now - last : 16, dt = Math.min(0.05, gap / 1000); last = now; let busy = dirty; dirty = false;
    /* a machine that cannot keep up gets fewer points, then a coarser picture, then one that rests */
    if (!make.full && last && gap < 1500) { if (gap > 40) late++; if (++seenFrames >= 30) { const g = late; late = seenFrames = 0;
      if (g > 20 && !sleepy) { slow++; if (slow === 1) { light = false; lights(); dirty = true; } else if (slow === 2) size(); else if (slow === 3) count = Math.round(n * 0.55); else if (slow === 4) count = Math.round(n * 0.3); else sleepy = true; } } }
    time += dt;
    if (intro) { intro.t = Math.min(1, intro.t + dt / intro.secs * (at > 0.15 ? 4 : 1)); busy = true; if (intro.t >= 1) { const f = intro.done; intro = null; if (f) f(); } }
    if (Math.abs(aim - at) > 0.0004) { at += (aim - at) * (still ? 1 : 1 - Math.exp(-dt * 7)); busy = true; } else if (at !== aim) { at = aim; busy = true; }
    for (const s of S) if (s.was) { s.fade += still ? 1 : dt / 0.7; busy = true; if (s.fade >= 1) s.was = null; }
    if (Math.abs(vy) > 0.0002) { yaw += vy; vy *= held ? 0 : Math.exp(-dt * 2.6); busy = true; }
    if (Math.abs(toX - leanX) + Math.abs(toY - leanY) > 0.0006) { const k = 1 - Math.exp(-dt * 3); leanX += (toX - leanX) * k; leanY += (toY - leanY) * k; busy = true; }
    /* it turns slowly; when something is lit, that side is brought to the front and the cloud sways about it */
    if (front !== null && !held) { sway += dt; const to = front + (calm() ? 0 : (0.42 / near.z) * Math.sin(sway * 0.22)); let d = (to - yaw) % (2 * Math.PI); if (d > Math.PI) d -= 2 * Math.PI; if (d < -Math.PI) d += 2 * Math.PI; if (Math.abs(d) > 0.0005) { yaw += still ? d : d * (1 - Math.exp(-dt * 1.7)); busy = true; } }
    if (!calm()) { if (front === null && !held && !intro) yaw += (dt * 0.055) / (near.z * near.z); busy = true; }
    const walks = !calm() && (!!intro || Math.abs(aim - at) > 0.003 || coming() || Math.abs(vy) > 0.006) ? 1 : 0; moving = calm() ? 0 : moving + (walks - moving) * (1 - Math.exp(-dt * (walks ? 12 : 3.5)));
    if (Math.abs(lensTo - lens) > 0.004) { lens += (lensTo - lens) * (still ? 1 : 1 - Math.exp(-dt * 9)); busy = true; } else lens = lensTo;
    if (coming()) { const k = still ? 1 : 1 - Math.exp(-dt * 9); near.z += (goal.z - near.z) * k; near.x += (goal.x - near.x) * k; near.y += (goal.y - near.y) * k; busy = true; } else near = { ...goal };
    if (busy) draw(dt);
    if (seen && !document.hidden && (!calm() || dirty || intro || coming() || at !== aim || Math.abs(vy) > 0.0002 || front !== null && sleepy && sway < 4 || S.some((s) => s.was) || lens !== lensTo || Math.abs(toX - leanX) + Math.abs(toY - leanY) > 0.0006)) raf = requestAnimationFrame(tick); else last = 0;
  }
  function wake() { if (!raf && host && !document.hidden && (seen || !io)) { last = 0; raf = requestAnimationFrame(tick); } }
  document.addEventListener('visibilitychange', wake);
  cv.addEventListener('webglcontextlost', (e) => { e.preventDefault(); cancelAnimationFrame(raf); raf = 0; host = null; if (api.lost) api.lost(); });

  /* where a point of an arrangement is on the canvas, for the names over the cells and for picking */
  function project(k, x, y, z) { const s = S[k], F = fit(s), r = turn(s), px = (r[0] * x + r[3] * y + r[6] * z) * F.s, py = (r[1] * x + r[4] * y + r[7] * z) * F.s, pz = (r[2] * x + r[5] * y + r[8] * z) * F.s, per = (3.1 * F.s) / (3.1 * F.s - pz); return [F.x + px * per, F.y - py * per, pz / F.s]; }
  /* the point under the pointer: the closest to the reader among those within a few pixels, points without emphasis left out */
  function pick(mx, my, reach = 7) {
    const { i, t } = where(); if (t > 0 || intro || !S[i]) return -1;
    const s = S[i], F = fit(s), r = turn(s), P = raw[s.pos], K = raw['key ' + s.look.key], C = s.look.rgba, D = 3.1; let best = -1, score = 1e9;
    for (let q = 0; q < count; q++) {
      if (C[K[q] * 4 + 3] < 60) continue;
      const x = P[q * 3], y = P[q * 3 + 1], z = P[q * 3 + 2], pz = r[2] * x + r[5] * y + r[8] * z, k = (D / (D - pz)) * F.s, dx = F.x + (r[0] * x + r[3] * y + r[6] * z) * k - mx; if (dx > reach || dx < -reach) continue;
      const dy = F.y - (r[1] * x + r[4] * y + r[7] * z) * k - my, far = dx * dx + dy * dy, d = far * (1 + 0.26 * lens * Math.exp(-far / LENS)) ** 2; if (d > reach * reach) continue;
      const v = Math.sqrt(d) / reach - pz * 0.8; if (v < score) { score = v; best = q; }
    }
    return best;
  }
  const api = {
    lost: null, state: () => ({ slow, sleepy, count, dpr, W, H, at, yaw, light: !!(light && L), moving, lens }), canvas: cv, n, look, project, pick, wake, where, fit: (k) => fit(S[k]),
    arrangement: (name, xyz) => { pos[name] = buf(xyz); raw[name] = xyz; }, has: (name) => name in pos,
    key: (name, k) => { keys[name] = buf(k); raw['key ' + name] = k; }, lag: (name, l) => { lags[name] = buf(l); },
    /* take the canvas into another part of the page; the cells keep the angle they were at */
    mount(el, scenes, o = {}) {
      const before = S[Math.min(S.length - 1, Math.round(at))]; if (host) { ro.unobserve(host); if (io) io.unobserve(host); }
      host = el; S = scenes; at = aim = o.at || 0; onframe = o.frame || null; front = null; ground = { deep: hex(o.deep), glow: hex(o.glow), fade: o.fade ?? 0 }; toX = toY = 0; intro = o.intro && !still ? { t: 0, ...o.intro } : null;
      /* from another page: the same arrangement changes color, another one is walked to */
      if (before && !intro && !still && at === 0) { if (before.pos !== S[0].pos) intro = { t: 0, scene: before, pos: before.pos, lag: 'any', look: before.look, secs: 1.6, stag: 0.5, turn: 0 }; else if (before.look !== S[0].look) { S[0].was = before.look; S[0].fade = 0; } }
      near = { z: 1, x: 0, y: 0 }; goal = { z: 1, x: 0, y: 0 }; lens = lensTo = 0;
      el.prepend(cv); seen = true; ro.observe(el); if (io) io.observe(el); size();
    },
    recolor(k, l) { const s = S[k]; if (!s || s.look === l) return; s.was = s.fade > 0.5 || !s.was ? s.look : s.was; s.fade = 0; s.look = l; dirty = true; wake(); },
    go(x) { aim = Math.max(0, Math.min(S.length - 1, x)); wake(); },
    lean(x, y) { if (still) return; toX = x; toY = y; wake(); },
    /* the pointer over the cells (pixels of the canvas); without a place it has left */
    point(x, y) { if (x === undefined) lensTo = 0; else { ptr = [x, y]; lensTo = 1; dirty = true; } wake(); },
    drag(dx, dy) { const k = Math.pow(near.z, -0.7); held = true; front = null; vy = dx * 0.0052 * k; pitch = Math.max(-0.9, Math.min(0.9, pitch + dy * 0.004 * k)); dirty = true; wake(); },
    /* closer or farther, about a point of the canvas, which stays where it is; move() shifts the picture; home() gives the whole again */
    zoom(k, mx = W / 2, my = H / 2) { const F = base(S[where().i]), z = Math.max(0.6, Math.min(16, goal.z * k)), q = z / goal.z; goal = { z, x: mx + (F.x + goal.x - mx) * q - F.x, y: my + (F.y + goal.y - my) * q - F.y }; wake(); return z; },
    move(dx, dy) { goal = { z: goal.z, x: goal.x + dx, y: goal.y + dy }; near = { z: near.z, x: near.x + dx, y: near.y + dy }; dirty = true; wake(); },
    home() { goal = { z: 1, x: 0, y: 0 }; wake(); }, closeness: () => goal.z,
    /* the picture as it stands, drawn once more and copied before the browser clears it */
    copyTo(ctx, w, h) { draw(); ctx.drawImage(cv, 0, 0, w, h); },
    drop() { held = false; }, face(y, p = 0) { yaw = y; pitch = p; dirty = true; wake(); }, angle: () => [yaw, pitch],
    /* bring a place of the cloud to the front; without one it goes back to turning */
    seek(x, y, z) { front = x === undefined ? null : Math.atan2(-x, z); sway = 0; dirty = true; wake(); },
    frame(f) { onframe = f; dirty = true; wake(); },
    opening: () => !!intro, count: () => count, host: () => host,
  };
  return api;
}
return { make, smooth };
})();
