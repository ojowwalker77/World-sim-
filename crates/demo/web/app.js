// The "What If" box: draws what the engine computes, live.
// - Flood: worldsim_fluids::shallow_water in a worker (fields every frame).
// - Light: the engine's spectral Sun and sky reduced to display RGB
//   (crates/demo/src/light.rs); exposure by an incident-light meter.
// - Water: Fresnel (IAPWS n), sky reflection, sun glint (Cox & Munk),
//   bed seen through Beer–Lambert absorption (Pope & Fry), wind sea slopes
//   synthesised by the engine (Elfouhaily spectrum).
// - Lens: a thin lens photographing a 1:1000 model (50 mm, f/4, 36 mm
//   sensor), so the blur is the depth of field of a real miniature.
'use strict';
{
  // ------------------------------------------------------------ setup ---
  const $ = id => document.getElementById(id);
  const canvas = $('view');
  const gl = canvas.getContext('webgl2', { antialias: false, alpha: false, depth: true });
  const fail = msg => { $('loading').hidden = false; $('loadmsg').textContent = msg; };
  if (!gl) { fail('This browser has no WebGL 2, which the view needs.'); throw new Error('webgl2'); }
  const hdrOk = !!gl.getExtension('EXT_color_buffer_float');

  // Material slots (crates/demo/src/light.rs, diorama::mat).
  const M = { GROUND: 0, GOLD: 5, WATER: 7, BED: 8, GLASS: 11, GRASS: 12, COUNT: 13 };
  const TOWN_WEST = -380.0;
  const BOX = { x0: -1300, x1: 700, z0: -260, z1: 260, y0: -20, y1: 130 };
  const LIGHT_HEADER = 127, SKY_W = 128, SKY_H = 64, IRR_W = 32, IRR_H = 16;
  const LENS = { scale: 1000, f: 0.05, sensor: 0.036 };

  // ---------------------------------------------------------- shaders ---
  const COMMON = `#version 300 es
precision highp float;
precision highp sampler2DShadow;
uniform vec3 uCam;
uniform vec3 uSun;
uniform vec3 uSunE;
uniform vec3 uSunLit[13];
uniform vec3 uSkyLit[13];
uniform sampler2D uSky;
uniform sampler2D uIrr;
uniform sampler2DShadow uShadow;
uniform mat4 uShadowMat;
uniform float uSunUp;
const float PI = 3.14159265;
vec3 skyRad(vec3 d) {
  float th = acos(clamp(d.y, -1.0, 1.0));
  float ph = atan(d.z, d.x);
  if (ph < 0.0) ph += 2.0 * PI;
  return texture(uSky, vec2(ph / (2.0 * PI), th / PI)).rgb;
}
// Irradiance of sky and ground on a surface facing n, relative to up.
float shIrr(vec3 n) {
  float th = acos(clamp(n.y, -1.0, 1.0));
  float ph = atan(n.z, n.x);
  if (ph < 0.0) ph += 2.0 * PI;
  return texture(uIrr, vec2(ph / (2.0 * PI), th / PI)).r;
}
float shadowAt(vec3 p, vec3 n) {
  if (uSunUp < 0.5) return 0.0;
  float cosT = clamp(dot(n, uSun), 0.0, 1.0);
  vec3 q = p + n * (0.4 + 1.2 * (1.0 - cosT));
  vec4 s = uShadowMat * vec4(q, 1.0);
  vec3 c = s.xyz / s.w * 0.5 + 0.5;
  if (c.x < 0.0 || c.x > 1.0 || c.y < 0.0 || c.y > 1.0 || c.z > 1.0) return 1.0;
  float sum = 0.0;
  vec2 texel = 1.0 / vec2(textureSize(uShadow, 0));
  for (int i = -1; i <= 1; i++) for (int j = -1; j <= 1; j++)
    sum += texture(uShadow, vec3(c.xy + vec2(i, j) * texel, c.z - 0.0005));
  return sum / 9.0;
}
float fresnel(float ci, float n1, float n2) {
  ci = clamp(ci, 0.0, 1.0);
  float eta = n1 / n2;
  float s2 = eta * eta * (1.0 - ci * ci);
  if (s2 >= 1.0) return 1.0;
  float ct = sqrt(1.0 - s2);
  float rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct);
  float rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct);
  return 0.5 * (rs * rs + rp * rp);
}
`;

  const VS_SOLID = `#version 300 es
in vec3 aPos; in vec3 aNor; in float aMat;
uniform mat4 uVP;
out vec3 vPos; out vec3 vNor; flat out int vMat;
void main() { vPos = aPos; vNor = aNor; vMat = int(aMat + 0.5); gl_Position = uVP * vec4(aPos, 1.0); }`;

  const FS_SOLID = COMMON + `
in vec3 vPos; in vec3 vNor; flat in int vMat;
uniform vec3 uGoldF0;
uniform float uDebug;
out vec4 o;
vec3 diffuse(int m, vec3 n, float sh) {
  return uSunLit[m] * max(dot(n, uSun), 0.0) * sh + uSkyLit[m] * max(shIrr(n), 0.0);
}
void main() {
  vec3 n = normalize(vNor);
  vec3 v = normalize(uCam - vPos);
  if (dot(n, v) < 0.0) n = -n;
  float sh = shadowAt(vPos, n);
  int m = vMat;
  vec3 c;
  if (m == 5) {
    // Burnished gold: GGX, alpha 0.2 (the reference diorama's finish).
    vec3 h = normalize(uSun + v);
    float a2 = 0.04, nh = max(dot(n, h), 0.0), nl = max(dot(n, uSun), 0.0), nv = max(dot(n, v), 1e-3);
    float d = a2 / (PI * pow(nh * nh * (a2 - 1.0) + 1.0, 2.0));
    float k = 0.1, g = nl / (nl * (1.0 - k) + k) * nv / (nv * (1.0 - k) + k);
    vec3 F = uGoldF0 + (1.0 - uGoldF0) * pow(1.0 - max(dot(h, v), 0.0), 5.0);
    vec3 Fv = uGoldF0 + (1.0 - uGoldF0) * pow(1.0 - nv, 5.0);
    c = uSunE * F * d * g / (4.0 * nv) * sh + Fv * skyRad(reflect(-v, n)) * 0.8;
  } else if (m >= 11 && (m - 11) % 16 == 0) {
    // Window: glass (n 1.52) over the wall 6 cm behind it.
    int wall = (m - 11) / 16;
    float F = fresnel(dot(n, v), 1.0, 1.52);
    c = F * skyRad(reflect(-v, n)) + (1.0 - F) * (1.0 - F) * diffuse(wall, n, sh);
  } else {
    c = diffuse(m, n, sh);
  }
  if (uDebug > 0.5) c = vec3(sh);
  o = vec4(c, 1.0);
}`;

  const VS_DEPTH = `#version 300 es
in vec3 aPos; uniform mat4 uVP;
void main() { gl_Position = uVP * vec4(aPos, 1.0); }`;
  const FS_DEPTH = `#version 300 es
precision mediump float; out vec4 o; void main() { o = vec4(1.0); }`;

  const VS_WATER = `#version 300 es
in vec2 aXZ; in vec4 aW;
uniform mat4 uVP;
out vec3 vPos; out float vH; out vec2 vGrad; out float vValid;
void main() {
  vValid = aW.x > -1000.0 ? 1.0 : 0.0;
  float y = aW.x > -1000.0 ? aW.x : -30.0;
  vPos = vec3(aXZ.x, y, aXZ.y);
  vH = aW.y; vGrad = aW.zw;
  gl_Position = uVP * vec4(vPos, 1.0);
}`;

  const FS_WATER = COMMON + `
in vec3 vPos; in float vH; in vec2 vGrad; in float vValid;
uniform float uN;
uniform vec3 uWT[12];
uniform sampler2D uWaves;
uniform float uWaveOn;
uniform vec4 uWave;      // unresolved mss along, across; wind dir x, z
uniform float uLost[9];  // slope variance lost by each mip level
out vec4 o;
vec3 transmit(float path) {
  float f = clamp(log2(2.0 * path + 1.0), 0.0, 10.999);
  int i = int(f);
  return mix(uWT[i], uWT[i + 1], f - float(i));
}
void main() {
  if (vValid < 0.999) discard;
  vec3 v = normalize(uCam - vPos);
  vec2 uv = vPos.xz / 16.0;
  vec2 sl = vGrad;
  float su2 = 1e-4, sc2 = 1e-4;
  vec2 W = vec2(1.0, 0.0);
  if (uWaveOn > 0.5) {
    sl += texture(uWaves, uv).rg;
    vec2 t = uv * 256.0;
    float lod = clamp(log2(max(length(dFdx(t)), length(dFdy(t)))), 0.0, 8.0);
    int li = int(lod);
    float lost = mix(uLost[li], uLost[min(li + 1, 8)], lod - float(li));
    su2 = uWave.x + lost; sc2 = uWave.y + lost;
    W = uWave.zw;
  }
  vec3 n = normalize(vec3(-sl.x, 1.0, -sl.y));
  float cv = max(dot(n, v), 1e-3);
  float F = fresnel(cv, 1.0, uN);
  vec3 r = reflect(-v, n);
  vec3 col = F * skyRad(r);
  float sh = shadowAt(vPos, vec3(0.0, 1.0, 0.0));
  // Sun glint on the unresolved facets (Cox & Munk 1954, J. Opt. Soc.
  // Am. 44, 838): L = E F p(zeta) / (4 mu_v cos^4 beta).
  if (uSunUp > 0.5) {
    vec3 h = normalize(uSun + v);
    vec2 zeta = -h.xz / max(h.y, 1e-3) - sl;
    float zu = dot(zeta, W), zc = dot(zeta, vec2(-W.y, W.x));
    float p = exp(-0.5 * (zu * zu / su2 + zc * zc / sc2)) / (2.0 * PI * sqrt(su2 * sc2));
    float cb = h.y;
    float Fh = fresnel(dot(h, v), 1.0, uN);
    col += uSunE * Fh * p / (4.0 * max(v.y, 0.05) * cb * cb * cb * cb) * sh;
  }
  // The bed through the water: refracted in, absorbed both ways,
  // radiance divided by n^2 on the way out.
  float ct = sqrt(max(1.0 - (1.0 - cv * cv) / (uN * uN), 0.0));
  float cs = max(dot(n, uSun), 0.0);
  float cts = sqrt(max(1.0 - (1.0 - cs * cs) / (uN * uN), 0.0));
  float bed = vPos.y - vH;
  int m = bed < -1.0 ? 8 : (vPos.x >= ${TOWN_WEST.toFixed(1)} ? 0 : 12);
  float Fs = fresnel(cs, 1.0, uN);
  vec3 down = uSunLit[m] * cs * (1.0 - Fs) * sh * transmit(vH / max(cts, 0.05) + vH / max(ct, 0.05))
    + uSkyLit[m] * 0.93 * transmit(vH * 2.4 + vH / max(ct, 0.05));
  col += down * (1.0 - F) / (uN * uN);
  o = vec4(col, 1.0);
}`;

  const VS_QUAD = `#version 300 es
out vec2 vUv;
void main() { vec2 p = vec2(gl_VertexID & 1, gl_VertexID >> 1) * 2.0 - 1.0; vUv = p * 0.5 + 0.5; gl_Position = vec4(p, 1.0, 1.0); }`;

  const FS_SKY = COMMON + `
in vec2 vUv;
uniform mat4 uInvVP;
uniform float uSunCos;
uniform vec3 uSunL;
out vec4 o;
void main() {
  vec4 a = uInvVP * vec4(vUv * 2.0 - 1.0, 1.0, 1.0);
  vec3 d = normalize(a.xyz / a.w - uCam);
  vec3 c = skyRad(d);
  if (uSunUp > 0.5 && dot(d, uSun) > uSunCos) c += uSunL;
  o = vec4(c, 1.0);
}`;

  // Thin-lens depth of field, then the reference renderer's display
  // mapping (Reinhard extended on luminance, white 4; sRGB encoding).
  const FS_POST = `#version 300 es
precision highp float;
in vec2 vUv;
uniform sampler2D uColor;
uniform sampler2D uDepth;
uniform float uNear, uFar, uFocus, uAperture, uFocal, uScale, uPxPerM, uMaxR;
uniform float uLensOn;
out vec4 o;
float viewZ(vec2 uv) {
  float d = texture(uDepth, uv).r * 2.0 - 1.0;
  return 2.0 * uNear * uFar / (uFar + uNear - d * (uFar - uNear));
}
float coc(float z) {
  // Circle of confusion on the sensor, in pixels, for the model at 1:scale.
  float dm = z / uScale, S = uFocus / uScale;
  float c = uAperture * uFocal * abs(dm - S) / (dm * (S - uFocal));
  return min(c * uPxPerM, uMaxR);
}
vec3 encode(vec3 c) {
  c = max(c, 0.0);
  float y = dot(c, vec3(0.2126, 0.7152, 0.0722));
  float yd = y * (1.0 + y / 16.0) / (1.0 + y);
  c *= y > 0.0 ? yd / y : 0.0;
  c = clamp(c, 0.0, 1.0);
  return mix(12.92 * c, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055, step(0.0031308, c));
}
void main() {
  vec2 px = 1.0 / vec2(textureSize(uColor, 0));
  vec3 c = texture(uColor, vUv).rgb;
  if (uLensOn > 0.5) {
    float r0 = coc(viewZ(vUv));
    vec3 acc = c / max(r0 * r0, 1.0);
    float wsum = 1.0 / max(r0 * r0, 1.0);
    const int N = 24;
    // Per-pixel rotation of the sample spiral (interleaved gradient noise,
    // Jimenez 2014) turns undersampling patterns into fine grain.
    float rot = 6.2831853 * fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
    for (int i = 1; i <= N; i++) {
      float rr = sqrt((float(i) - 0.5) / float(N)) * uMaxR;
      float a = float(i) * 2.39996323 + rot;
      vec2 off = vec2(cos(a), sin(a)) * rr;
      vec2 uv = vUv + off * px;
      float rs = coc(viewZ(uv));
      // Scatter as gather: a sample lands here if its own circle reaches.
      float w = clamp(rs - rr + 1.0, 0.0, 1.0) / max(rs * rs, 1.0);
      acc += texture(uColor, uv).rgb * w;
      wsum += w;
    }
    c = acc / wsum;
  }
  o = vec4(encode(c), 1.0);
}`;

  function compile(vs, fs) {
    const p = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
      const s = gl.createShader(type);
      gl.shaderSource(s, src);
      gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s) + '\n' + src.split('\n').map((l, i) => (i + 1) + ' ' + l).join('\n'));
      gl.attachShader(p, s);
    }
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    const u = {};
    const n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS);
    for (let i = 0; i < n; i++) {
      const info = gl.getActiveUniform(p, i);
      u[info.name.replace('[0]', '')] = gl.getUniformLocation(p, info.name);
    }
    return { p, u };
  }
  const P = {
    solid: compile(VS_SOLID, FS_SOLID),
    depth: compile(VS_DEPTH, FS_DEPTH),
    water: compile(VS_WATER, FS_WATER),
    sky: compile(VS_QUAD, FS_SKY),
    post: compile(VS_QUAD, FS_POST),
  };

  // ------------------------------------------------------------ math ---
  const mat = {
    mul(a, b) { const o = new Float32Array(16); for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) { let s = 0; for (let k = 0; k < 4; k++) s += a[k * 4 + j] * b[i * 4 + k]; o[i * 4 + j] = s; } return o; },
    persp(fy, asp, n, f) { const t = 1 / Math.tan(fy / 2); return new Float32Array([t / asp, 0, 0, 0, 0, t, 0, 0, 0, 0, (f + n) / (n - f), -1, 0, 0, 2 * f * n / (n - f), 0]); },
    ortho(l, r, b, t, n, f) { return new Float32Array([2 / (r - l), 0, 0, 0, 0, 2 / (t - b), 0, 0, 0, 0, -2 / (f - n), 0, -(r + l) / (r - l), -(t + b) / (t - b), -(f + n) / (f - n), 1]); },
    look(e, c, up) {
      const z = norm(sub(e, c)), x = norm(cross(up, z)), y = cross(z, x);
      return new Float32Array([x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0, -dot(x, e), -dot(y, e), -dot(z, e), 1]);
    },
    inv(m) {
      const inv = new Float32Array(16), a = m;
      const b00 = a[0] * a[5] - a[1] * a[4], b01 = a[0] * a[6] - a[2] * a[4], b02 = a[0] * a[7] - a[3] * a[4], b03 = a[1] * a[6] - a[2] * a[5], b04 = a[1] * a[7] - a[3] * a[5], b05 = a[2] * a[7] - a[3] * a[6], b06 = a[8] * a[13] - a[9] * a[12], b07 = a[8] * a[14] - a[10] * a[12], b08 = a[8] * a[15] - a[11] * a[12], b09 = a[9] * a[14] - a[10] * a[13], b10 = a[9] * a[15] - a[11] * a[13], b11 = a[10] * a[15] - a[11] * a[14];
      const det = 1 / (b00 * b11 - b01 * b10 + b02 * b09 + b03 * b08 - b04 * b07 + b05 * b06);
      inv[0] = (a[5] * b11 - a[6] * b10 + a[7] * b09) * det; inv[1] = (a[2] * b10 - a[1] * b11 - a[3] * b09) * det; inv[2] = (a[13] * b05 - a[14] * b04 + a[15] * b03) * det; inv[3] = (a[10] * b04 - a[9] * b05 - a[11] * b03) * det;
      inv[4] = (a[6] * b08 - a[4] * b11 - a[7] * b07) * det; inv[5] = (a[0] * b11 - a[2] * b08 + a[3] * b07) * det; inv[6] = (a[14] * b02 - a[12] * b05 - a[15] * b01) * det; inv[7] = (a[8] * b05 - a[10] * b02 + a[11] * b01) * det;
      inv[8] = (a[4] * b10 - a[5] * b08 + a[7] * b06) * det; inv[9] = (a[1] * b08 - a[0] * b10 - a[3] * b06) * det; inv[10] = (a[12] * b04 - a[13] * b02 + a[15] * b00) * det; inv[11] = (a[9] * b02 - a[8] * b04 - a[11] * b00) * det;
      inv[12] = (a[5] * b07 - a[4] * b09 - a[6] * b06) * det; inv[13] = (a[0] * b09 - a[1] * b07 + a[2] * b06) * det; inv[14] = (a[13] * b01 - a[12] * b03 - a[14] * b00) * det; inv[15] = (a[8] * b03 - a[9] * b01 + a[10] * b00) * det;
      return inv;
    },
  };
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = a => { const l = Math.hypot(a[0], a[1], a[2]); return [a[0] / l, a[1] / l, a[2] / l]; };

  // ---------------------------------------------------------- buffers ---
  function solidMesh(data) {
    const vao = gl.createVertexArray();
    gl.bindVertexArray(vao);
    const b = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, b);
    gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW);
    const stride = 28;
    const set = (name, size, off) => {
      const l = gl.getAttribLocation(P.solid.p, name);
      if (l < 0) return;
      gl.enableVertexAttribArray(l);
      gl.vertexAttribPointer(l, size, gl.FLOAT, false, stride, off);
    };
    set('aPos', 3, 0); set('aNor', 3, 12); set('aMat', 1, 24);
    gl.bindVertexArray(null);
    // Depth-only VAO for the shadow pass.
    const dvao = gl.createVertexArray();
    gl.bindVertexArray(dvao);
    gl.bindBuffer(gl.ARRAY_BUFFER, b);
    const l = gl.getAttribLocation(P.depth.p, 'aPos');
    gl.enableVertexAttribArray(l);
    gl.vertexAttribPointer(l, 3, gl.FLOAT, false, stride, 0);
    gl.bindVertexArray(null);
    return { vao, dvao, count: data.length / 7 };
  }

  function texture2D(w, h, internal, format, type, data, filter) {
    const t = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, t);
    gl.texImage2D(gl.TEXTURE_2D, 0, internal, w, h, 0, format, type, data);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, filter);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, filter === gl.LINEAR_MIPMAP_LINEAR ? gl.LINEAR : filter);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    return t;
  }

  // Shadow map.
  const SHADOW = Math.min(2048, gl.getParameter(gl.MAX_TEXTURE_SIZE));
  const shadowTex = gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D, shadowTex);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.DEPTH_COMPONENT24, SHADOW, SHADOW, 0, gl.DEPTH_COMPONENT, gl.UNSIGNED_INT, null);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_COMPARE_MODE, gl.COMPARE_REF_TO_TEXTURE);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_COMPARE_FUNC, gl.LEQUAL);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
  const shadowFb = gl.createFramebuffer();
  gl.bindFramebuffer(gl.FRAMEBUFFER, shadowFb);
  gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.TEXTURE_2D, shadowTex, 0);
  gl.drawBuffers([gl.NONE]);
  gl.readBuffer(gl.NONE);
  gl.bindFramebuffer(gl.FRAMEBUFFER, null);

  // Scene framebuffer (HDR colour + depth texture).
  let sceneFb = null, sceneColor = null, sceneDepth = null, fbW = 0, fbH = 0;
  function resizeTargets(w, h) {
    if (w === fbW && h === fbH) return;
    fbW = w; fbH = h;
    if (sceneFb) { gl.deleteFramebuffer(sceneFb); gl.deleteTexture(sceneColor); gl.deleteTexture(sceneDepth); }
    sceneColor = hdrOk ? texture2D(w, h, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, null, gl.NEAREST)
      : texture2D(w, h, gl.RGBA8, gl.RGBA, gl.UNSIGNED_BYTE, null, gl.NEAREST);
    sceneDepth = texture2D(w, h, gl.DEPTH_COMPONENT24, gl.DEPTH_COMPONENT, gl.UNSIGNED_INT, null, gl.NEAREST);
    sceneFb = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, sceneFb);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, sceneColor, 0);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.TEXTURE_2D, sceneDepth, 0);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
  }
  const emptyVao = gl.createVertexArray();

  // ------------------------------------------------------------ state ---
  const S = {
    meshes: null, water: null, grid: null, fields: null, stats: null,
    light: null, lightKey: '', skyTex: null, shadowDirty: true,
    waves: null, waveTex: null, waveLost: new Float32Array(9), waveBusy: false,
    damStanding: true, current: [0, 0],
    cam: { target: [-140, 0, -10], yaw: 1.05, pitch: 0.42, dist: 1250 },
    lens: true, fNumber: 4,
    settings: { hours: 18.5, day: 21, tau: 0.26, wind: 4, from: 270 },
  };

  // ---------------------------------------------------------- workers ---
  const mk = role => {
    const w = new Worker('worker.js');
    w.postMessage({ type: 'start', role });
    w.onerror = e => fail('The engine stopped: ' + (e.message || 'worker error'));
    return w;
  };
  const simW = mk('sim'), skyW = mk('sky'), waveW = mk('waves');
  const lightCache = new Map();
  let skyBusy = false, skyQueue = [];

  const keyOf = (h, d, t) => h.toFixed(2) + '|' + d + '|' + t.toFixed(2);
  function wantLight(force) {
    const s = S.settings;
    const key = keyOf(s.hours, s.day, s.tau);
    if (lightCache.has(key)) { applyLight(key, lightCache.get(key)); return; }
    if (!skyQueue.some(q => q.key === key)) skyQueue.unshift({ key, hours: s.hours, day: s.day, tau: s.tau });
    $('skystate').textContent = 'computing the sky…';
    pumpSky();
  }
  function pumpSky() {
    if (skyBusy || !skyReady || !skyQueue.length) return;
    const m = skyQueue.shift();
    if (lightCache.has(m.key)) { pumpSky(); return; }
    skyBusy = true;
    skyW.postMessage({ type: 'light', ...m });
  }
  let skyReady = false;
  skyW.onmessage = ({ data: m }) => {
    if (m.type === 'loaded') { skyReady = true; wantLight(); return; }
    if (m.type === 'error') { fail(m.message); return; }
    if (m.type === 'light') {
      skyBusy = false;
      lightCache.set(m.key, m.data);
      const s = S.settings;
      if (m.key === keyOf(s.hours, s.day, s.tau)) applyLight(m.key, m.data);
      if (!skyQueue.length && !prefetched) prefetchDay();
      pumpSky();
    }
  };
  let prefetched = false;
  function prefetchDay() {
    prefetched = true;
    const s = S.settings;
    for (let h = 6; h <= 20.5; h += 0.5) skyQueue.push({ key: keyOf(h, s.day, s.tau), hours: h, day: s.day, tau: s.tau });
  }

  function applyLight(key, d) {
    S.light = {
      sun: [d[0], d[1], d[2]], elev: d[3], ev: d[4], lux: d[5], sunE: d.subarray(6, 9),
      n: d[9], gold: d.subarray(10, 13), sunLit: d.subarray(13, 52), skyLit: d.subarray(52, 91), wt: d.subarray(91, 127),
    };
    S.lightKey = key;
    const map = d.subarray(LIGHT_HEADER, LIGHT_HEADER + SKY_W * SKY_H * 3);
    if (S.skyTex) gl.deleteTexture(S.skyTex);
    S.skyTex = texture2D(SKY_W, SKY_H, gl.RGB16F, gl.RGB, gl.FLOAT, map, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
    const irr = d.subarray(LIGHT_HEADER + SKY_W * SKY_H * 3, LIGHT_HEADER + SKY_W * SKY_H * 3 + IRR_W * IRR_H);
    if (S.irrTex) gl.deleteTexture(S.irrTex);
    S.irrTex = texture2D(IRR_W, IRR_H, gl.R16F, gl.RED, gl.FLOAT, irr, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
    S.shadowDirty = true;
    const L = S.light;
    $('skystate').textContent = L.elev > 0
      ? `Sun ${L.elev.toFixed(1)}° up · ${fmtLux(L.lux)} · EV ${L.ev.toFixed(1)}`
      : (L.lux > 1 ? `Sun ${(-L.elev).toFixed(1)}° below the horizon · ${fmtLux(L.lux)}` : 'Night: the engine has no Moon, stars or lamps yet');
  }
  const fmtLux = x => x >= 1000 ? Math.round(x / 100) / 10 + ' klx' : Math.round(x) + ' lx';

  // Waves: ask again as soon as the last field is in (at the sim's clock).
  waveW.onmessage = ({ data: m }) => {
    if (m.type === 'loaded') { requestWaves(); return; }
    if (m.type === 'error') { fail(m.message); return; }
    if (m.type === 'waves') {
      S.waveBusy = false;
      setWaves(m.data);
      setTimeout(requestWaves, 30);
    }
  };
  function requestWaves() {
    if (S.waveBusy || !S.stats) { setTimeout(requestWaves, 100); return; }
    S.waveBusy = true;
    const s = S.settings;
    waveW.postMessage({ type: 'waves', u10: s.wind, toward: (s.from + 180) % 360, t: S.stats.time, cx: S.current[0], cz: S.current[1] });
  }
  function setWaves(d) {
    if (!d) { S.waves = null; return; }
    const N = 256;
    S.waves = { su2: d[0], sc2: d[1], wx: d[2], wz: d[3] };
    const lvl0 = d.subarray(4, 4 + N * N * 2);
    if (!S.waveTex) {
      S.waveTex = gl.createTexture();
      gl.bindTexture(gl.TEXTURE_2D, S.waveTex);
      gl.texStorage2D(gl.TEXTURE_2D, 9, gl.RG16F, N, N);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR_MIPMAP_LINEAR);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.REPEAT);
    }
    gl.bindTexture(gl.TEXTURE_2D, S.waveTex);
    // Mip levels by 2x2 averages; the slope variance each level averages
    // away goes into the glint's roughness instead of vanishing.
    let lvl = lvl0, n = N;
    const v0 = variance(lvl);
    for (let L = 0; L < 9; L++) {
      gl.texSubImage2D(gl.TEXTURE_2D, L, 0, 0, n, n, gl.RG, gl.FLOAT, lvl);
      S.waveLost[L] = Math.max(0, (v0 - variance(lvl)) / 2);
      if (n === 1) break;
      const m = n / 2, nxt = new Float32Array(m * m * 2);
      for (let j = 0; j < m; j++) for (let i = 0; i < m; i++) for (let c = 0; c < 2; c++) {
        const a = (k, l) => lvl[((2 * j + l) * n + 2 * i + k) * 2 + c];
        nxt[(j * m + i) * 2 + c] = 0.25 * (a(0, 0) + a(1, 0) + a(0, 1) + a(1, 1));
      }
      lvl = nxt; n = m;
    }
  }
  function variance(a) { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * a[i]; return s / (a.length / 2); }

  // The flood.
  simW.onmessage = ({ data: m }) => {
    if (m.type === 'progress') {
      const pct = m.total ? Math.round(100 * m.got / m.total) : 0;
      $('loadmsg').textContent = m.what === 'engine'
        ? `Loading the engine: ${(m.got / 1e6).toFixed(1)}${m.total ? ' of ' + (m.total / 1e6).toFixed(1) : ''} MB`
        : `Settling the river: ${pct}%`;
      return;
    }
    if (m.type === 'error') { fail(m.message); return; }
    if (m.type === 'world') { buildWorld(m); $('loadmsg').textContent = 'Placing the river…'; return; }
    if (m.type === 'ready') { $('loading').hidden = true; return; }
    if (m.type === 'fields') {
      S.fields = m.data; S.stats = m.stats; S.achieved = m.achieved;
      S.damStanding = m.stats.sinceBreak < 0;
      updateWater();
      updateReadouts();
      simW.postMessage({ type: 'drawn' });
    }
  };

  function buildWorld(m) {
    S.grid = { nx: m.nx, nz: m.nz, cell: m.cell };
    S.meshes = m.meshes.map(solidMesh);
    // Water grid: one vertex per cell centre.
    const { nx, nz, cell } = S.grid;
    const xz = new Float32Array(nx * nz * 2);
    for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) {
      xz[(j * nx + i) * 2] = BOX.x0 + (i + 0.5) * cell;
      xz[(j * nx + i) * 2 + 1] = BOX.z0 + (j + 0.5) * cell;
    }
    const idx = new Uint32Array((nx - 1) * (nz - 1) * 6);
    let k = 0;
    for (let j = 0; j < nz - 1; j++) for (let i = 0; i < nx - 1; i++) {
      const a = j * nx + i, b = a + 1, c = a + nx, d = c + 1;
      idx[k++] = a; idx[k++] = c; idx[k++] = b; idx[k++] = b; idx[k++] = c; idx[k++] = d;
    }
    const vao = gl.createVertexArray();
    gl.bindVertexArray(vao);
    const bxz = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, bxz);
    gl.bufferData(gl.ARRAY_BUFFER, xz, gl.STATIC_DRAW);
    let l = gl.getAttribLocation(P.water.p, 'aXZ');
    gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, 2, gl.FLOAT, false, 0, 0);
    const bw = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, bw);
    gl.bufferData(gl.ARRAY_BUFFER, nx * nz * 16, gl.DYNAMIC_DRAW);
    l = gl.getAttribLocation(P.water.p, 'aW');
    gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, 4, gl.FLOAT, false, 0, 0);
    const bi = gl.createBuffer();
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, bi);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, idx, gl.STATIC_DRAW);
    gl.bindVertexArray(null);
    S.water = { vao, bw, count: idx.length, data: new Float32Array(nx * nz * 4) };
    S.bridgeCol = Math.round((-60 - BOX.x0) / cell - 0.5);
  }

  function updateWater() {
    const { nx, nz, cell } = S.grid;
    const f = S.fields, w = S.water.data;
    const valid = k => f[k * 4] > -1000;
    let cu = 0, cz = 0, cn = 0;
    for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      const eta = f[k * 4];
      w[k * 4] = eta; w[k * 4 + 1] = f[k * 4 + 1];
      // Surface gradient by central differences over drawn neighbours.
      let gx = 0, gz = 0;
      if (eta > -1000) {
        const e = i < nx - 1 && valid(k + 1) ? f[(k + 1) * 4] : eta;
        const ww = i > 0 && valid(k - 1) ? f[(k - 1) * 4] : eta;
        const s = j < nz - 1 && valid(k + nx) ? f[(k + nx) * 4] : eta;
        const nn = j > 0 && valid(k - nx) ? f[(k - nx) * 4] : eta;
        gx = (e - ww) / (2 * cell); gz = (s - nn) / (2 * cell);
        // Mean surface current of the river channel, for the waves.
        const h = f[k * 4 + 1], bed = eta - h;
        if (h > 0.5 && bed < -5) { cu += f[k * 4 + 2]; cz += f[k * 4 + 3]; cn++; }
      }
      w[k * 4 + 2] = gx; w[k * 4 + 3] = gz;
    }
    if (cn) S.current = [cu / cn, cz / cn];
    gl.bindBuffer(gl.ARRAY_BUFFER, S.water.bw);
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, w);
  }

  function updateReadouts() {
    const { nx, nz, cell } = S.grid;
    const f = S.fields, st = S.stats;
    // Deepest water over the town's streets and the flow under the bridge.
    let deepest = 0, q = 0;
    const i0 = Math.ceil((TOWN_WEST - BOX.x0) / cell);
    for (let j = 0; j < nz; j++) {
      for (let i = i0; i < nx; i++) {
        const k = j * nx + i, eta = f[k * 4], h = f[k * 4 + 1];
        if (eta > -1000 && h > 0 && eta - h > -0.5 && eta - h < 1.0) deepest = Math.max(deepest, h);
      }
      const k = j * nx + S.bridgeCol;
      if (f[k * 4 + 1] > 0) q += f[k * 4 + 1] * f[k * 4 + 2] * cell;
    }
    $('deep').textContent = deepest > 0.005 ? deepest.toFixed(2) + ' m' : 'dry';
    $('flow').textContent = Math.round(q).toLocaleString() + ' m³/s';
    const t = st.sinceBreak;
    $('clock').textContent = t < 0 ? 'Dam holding · river steady' : 'Dam broke ' + fmtTime(t) + ' ago (river time)';
    $('rate').textContent = S.running === false ? 'paused' : (S.achieved ? `running at ${S.achieved.toFixed(1)}× real time` : '');
    $('break').textContent = t < 0 ? 'Break the dam' : 'Rebuild the dam';
    $('break').classList.toggle('reset', t >= 0);
  }
  const fmtTime = s => { const m = Math.floor(s / 60), r = Math.floor(s % 60); return m ? `${m} min ${r} s` : `${r} s`; };

  // ------------------------------------------------------------ input ---
  let drag = null;
  canvas.addEventListener('pointerdown', e => { canvas.setPointerCapture(e.pointerId); drag = { x: e.clientX, y: e.clientY, pan: e.button === 2 || e.shiftKey, id: e.pointerId }; });
  canvas.addEventListener('pointerup', () => { drag = null; });
  canvas.addEventListener('pointercancel', () => { drag = null; });
  canvas.addEventListener('contextmenu', e => e.preventDefault());
  const pointers = new Map();
  canvas.addEventListener('pointermove', e => {
    if (pointers.has(e.pointerId)) pointers.set(e.pointerId, [e.clientX, e.clientY]);
    if (pointers.size === 2) return;
    if (!drag) return;
    const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
    drag.x = e.clientX; drag.y = e.clientY;
    const c = S.cam;
    if (drag.pan) {
      // Move the target so the ground follows the pointer.
      const k = c.dist / canvas.clientHeight * 0.8;
      const cy = Math.cos(c.yaw), sy = Math.sin(c.yaw);
      c.target[0] += (-cy * dx - sy * dy) * k;
      c.target[2] += (sy * dx - cy * dy) * k;
      c.target[0] = Math.max(BOX.x0, Math.min(BOX.x1, c.target[0]));
      c.target[2] = Math.max(BOX.z0, Math.min(BOX.z1, c.target[2]));
    } else {
      c.yaw -= dx * 0.005;
      c.pitch = Math.max(0.05, Math.min(1.45, c.pitch + dy * 0.004));
    }
  });
  canvas.addEventListener('wheel', e => {
    e.preventDefault();
    S.cam.dist = Math.max(120, Math.min(4000, S.cam.dist * Math.exp(e.deltaY * 0.001)));
  }, { passive: false });
  // Two-finger pinch zoom.
  let pinch = 0;
  canvas.addEventListener('pointerdown', e => { if (e.pointerType === 'touch') pointers.set(e.pointerId, [e.clientX, e.clientY]); if (pointers.size === 2) { drag = null; pinch = 0; } });
  const lift = e => { pointers.delete(e.pointerId); pinch = 0; };
  canvas.addEventListener('pointerup', lift);
  canvas.addEventListener('pointercancel', lift);
  canvas.addEventListener('pointermove', () => {
    if (pointers.size !== 2) return;
    const [a, b] = [...pointers.values()];
    const d = Math.hypot(a[0] - b[0], a[1] - b[1]);
    if (pinch) S.cam.dist = Math.max(120, Math.min(4000, S.cam.dist * pinch / d));
    pinch = d;
  });

  // ---------------------------------------------------------- controls ---
  S.running = true;
  $('break').onclick = () => simW.postMessage({ type: S.damStanding ? 'break' : 'reset' });
  $('play').onclick = () => {
    S.running = !S.running;
    $('play').textContent = S.running ? 'Pause' : 'Play';
    simW.postMessage({ type: 'run', running: S.running });
  };
  for (const b of document.querySelectorAll('[data-speed]')) b.onclick = () => {
    for (const o of document.querySelectorAll('[data-speed]')) o.setAttribute('aria-pressed', o === b);
    simW.postMessage({ type: 'speed', speed: +b.dataset.speed });
  };
  const hoursLabel = h => { const m = Math.round(h * 60); return String(Math.floor(m / 60)).padStart(2, '0') + ':' + String(m % 60).padStart(2, '0'); };
  const onTime = () => { S.settings.hours = +$('hours').value; $('hoursv').textContent = hoursLabel(S.settings.hours); wantLight(); };
  $('hours').oninput = onTime;
  const onWind = () => {
    S.settings.wind = +$('wind').value;
    $('windv').textContent = S.settings.wind === 0 ? 'calm' : S.settings.wind.toFixed(0) + ' m/s';
  };
  $('wind').oninput = onWind;
  $('from').onchange = () => { S.settings.from = +$('from').value; };
  $('haze').oninput = () => {
    S.settings.tau = +$('haze').value;
    $('hazev').textContent = S.settings.tau.toFixed(2);
    prefetched = false; skyQueue = [];
    wantLight();
  };
  $('lens').onchange = () => { S.lens = $('lens').checked; };
  onTime(); onWind();

  // ------------------------------------------------------------ frame ---
  function sunView() {
    const L = S.light;
    const c = [(BOX.x0 + BOX.x1) / 2, 30, 0];
    const eye = [c[0] + L.sun[0] * 3000, c[1] + L.sun[1] * 3000, c[2] + L.sun[2] * 3000];
    const up = Math.abs(L.sun[1]) > 0.99 ? [1, 0, 0] : [0, 1, 0];
    const view = mat.look(eye, c, up);
    // Fit the box's corners.
    let lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9];
    for (const x of [BOX.x0 - 60, BOX.x1 + 60]) for (const y of [BOX.y0, BOX.y1]) for (const z of [BOX.z0 - 60, BOX.z1 + 60]) {
      const p = [x, y, z, 1];
      const v = [0, 1, 2].map(r => view[r] * p[0] + view[4 + r] * p[1] + view[8 + r] * p[2] + view[12 + r]);
      for (let r = 0; r < 3; r++) { lo[r] = Math.min(lo[r], v[r]); hi[r] = Math.max(hi[r], v[r]); }
    }
    return mat.mul(mat.ortho(lo[0], hi[0], lo[1], hi[1], -hi[2] - 10, -lo[2] + 10), view);
  }

  function setLightUniforms(u) {
    const L = S.light;
    gl.uniform3fv(u.uSun, L.sun);
    gl.uniform3fv(u.uSunE, L.sunE);
    gl.uniform3fv(u.uSunLit, L.sunLit);
    gl.uniform3fv(u.uSkyLit, L.skyLit);
    gl.uniform1f(u.uSunUp, L.sun[1] > 0 ? 1 : 0);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, S.skyTex); gl.uniform1i(u.uSky, 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, shadowTex); gl.uniform1i(u.uShadow, 1);
    gl.activeTexture(gl.TEXTURE3); gl.bindTexture(gl.TEXTURE_2D, S.irrTex); gl.uniform1i(u.uIrr, 3);
    gl.uniformMatrix4fv(u.uShadowMat, false, S.shadowMat);
  }

  let lastDam = null;
  // Draw only when something on screen changed, at most 30 times a second,
  // and keep the image under a pixel budget that shrinks if the GPU lags:
  // a laptop must stay responsive while the engine runs.
  const MAX_PIXELS = 1.2e6;
  let quality = 1, lastDraw = 0, lastTick = 0, drewLast = false, lastSig = '', lastRefs = [], slow = 0, fast = 0;
  function frame(now) {
    requestAnimationFrame(frame);
    // The tick right after a draw shows how long the GPU took over it.
    const tick = now - lastTick;
    if (drewLast) {
      if (tick > 80) { slow++; fast = 0; } else if (tick < 40) { fast++; slow = 0; }
      if (slow >= 3 && quality > 0.35) { quality *= 0.75; slow = 0; }
      if (fast >= 60 && quality < 1) { quality = Math.min(1, quality / 0.85); fast = 0; }
    }
    lastTick = now; drewLast = false;
    if (!S.meshes || !S.light || !S.fields) return;
    const since = now - lastDraw;
    if (since < 33) return;
    const refs = [S.fields, S.light, S.waves, S.waveTex];
    const sig = JSON.stringify([S.cam, S.settings, S.lens, S.damStanding, S.debug, S.fNumber, canvas.clientWidth, canvas.clientHeight, quality]);
    if (sig === lastSig && refs.every((r, i) => r === lastRefs[i])) return;
    drewLast = true; lastDraw = now; lastSig = sig; lastRefs = refs;
    const css = canvas.clientWidth * canvas.clientHeight;
    const dpr = Math.min(window.devicePixelRatio || 1, Math.sqrt(MAX_PIXELS / Math.max(css, 1))) * Math.sqrt(quality);
    const w = Math.round(canvas.clientWidth * dpr), h = Math.round(canvas.clientHeight * dpr);
    if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
    resizeTargets(w, h);
    const L = S.light;
    const solids = S.damStanding ? S.meshes : S.meshes.slice(0, 3);

    // Shadows: only when the Sun or the dam changes.
    if (S.shadowDirty || lastDam !== S.damStanding) {
      S.shadowDirty = false; lastDam = S.damStanding;
      S.shadowMat = sunView();
      gl.bindFramebuffer(gl.FRAMEBUFFER, shadowFb);
      gl.viewport(0, 0, SHADOW, SHADOW);
      gl.enable(gl.DEPTH_TEST);
      gl.clear(gl.DEPTH_BUFFER_BIT);
      gl.useProgram(P.depth.p);
      gl.uniformMatrix4fv(P.depth.u.uVP, false, S.shadowMat);
      gl.disable(gl.CULL_FACE);
      for (const m of solids) { gl.bindVertexArray(m.dvao); gl.drawArrays(gl.TRIANGLES, 0, m.count); }
    }

    // Camera: a 50 mm lens on a 36 mm sensor, horizontal field.
    const c = S.cam;
    const eye = [c.target[0] + c.dist * Math.cos(c.pitch) * Math.sin(c.yaw), c.target[1] + c.dist * Math.sin(c.pitch), c.target[2] + c.dist * Math.cos(c.pitch) * Math.cos(c.yaw)];
    const asp = w / h;
    const fovx = 2 * Math.atan(LENS.sensor / 2 / LENS.f);
    const fovy = 2 * Math.atan(Math.tan(fovx / 2) / asp);
    const near = 10, far = 20000;
    const vp = mat.mul(mat.persp(fovy, asp, near, far), mat.look(eye, c.target, [0, 1, 0]));

    gl.bindFramebuffer(gl.FRAMEBUFFER, sceneFb);
    gl.viewport(0, 0, w, h);
    gl.disable(gl.DEPTH_TEST);
    // Sky.
    gl.useProgram(P.sky.p);
    setLightUniforms(P.sky.u);
    gl.uniform3fv(P.sky.u.uCam, eye);
    gl.uniformMatrix4fv(P.sky.u.uInvVP, false, mat.inv(vp));
    const sunCos = Math.cos(0.004654);
    const omega = 2 * Math.PI * (1 - sunCos);
    gl.uniform1f(P.sky.u.uSunCos, sunCos);
    gl.uniform3fv(P.sky.u.uSunL, L.sunE.map(v => v / omega));
    gl.bindVertexArray(emptyVao);
    gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
    // Solids.
    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LESS);
    gl.clear(gl.DEPTH_BUFFER_BIT);
    gl.useProgram(P.solid.p);
    setLightUniforms(P.solid.u);
    gl.uniform3fv(P.solid.u.uCam, eye);
    gl.uniformMatrix4fv(P.solid.u.uVP, false, vp);
    gl.uniform3fv(P.solid.u.uGoldF0, L.gold);
    gl.uniform1f(P.solid.u.uDebug, S.debug ? 1 : 0);
    for (const m of solids) { gl.bindVertexArray(m.vao); gl.drawArrays(gl.TRIANGLES, 0, m.count); }
    // Water.
    const u = P.water.u;
    gl.useProgram(P.water.p);
    setLightUniforms(u);
    gl.uniform3fv(u.uCam, eye);
    gl.uniformMatrix4fv(u.uVP, false, vp);
    gl.uniform1f(u.uN, L.n);
    gl.uniform3fv(u.uWT, L.wt);
    const wv = S.waves && S.settings.wind > 0 ? S.waves : null;
    gl.uniform1f(u.uWaveOn, wv && S.waveTex ? 1 : 0);
    if (wv) gl.uniform4f(u.uWave, wv.su2, wv.sc2, wv.wx, wv.wz);
    gl.uniform1fv(u.uLost, S.waveLost);
    gl.activeTexture(gl.TEXTURE2); gl.bindTexture(gl.TEXTURE_2D, S.waveTex || S.skyTex); gl.uniform1i(u.uWaves, 2);
    gl.bindVertexArray(S.water.vao);
    gl.drawElements(gl.TRIANGLES, S.water.count, gl.UNSIGNED_INT, 0);

    // Lens and display.
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, w, h);
    gl.disable(gl.DEPTH_TEST);
    gl.useProgram(P.post.p);
    const pu = P.post.u;
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, sceneColor); gl.uniform1i(pu.uColor, 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, sceneDepth); gl.uniform1i(pu.uDepth, 1);
    gl.uniform1f(pu.uNear, near); gl.uniform1f(pu.uFar, far);
    // Focused on the orbit target, which sits on the optical axis.
    gl.uniform1f(pu.uFocus, c.dist);
    gl.uniform1f(pu.uAperture, LENS.f / S.fNumber);
    gl.uniform1f(pu.uFocal, LENS.f);
    gl.uniform1f(pu.uScale, LENS.scale);
    gl.uniform1f(pu.uPxPerM, w / LENS.sensor);
    gl.uniform1f(pu.uMaxR, Math.min(32, 0.02 * w));
    gl.uniform1f(pu.uLensOn, S.lens ? 1 : 0);
    gl.bindVertexArray(emptyVao);
    gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
  }
  requestAnimationFrame(frame);

  // For tests: a hook to read state.
  window.__whatif = S;
}
