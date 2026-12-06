"""A real-time space renderer for IBScript scenes.

Writes one self-contained HTML file: a WebGL2 renderer that draws bodies as
ray-traced sphere impostors with procedurally generated surfaces, lit by the
system's own stars, with atmospheres, rings, eclipse shadows, a procedural
starfield and Milky Way, additive star glare and 3D orbit trails.  No libraries,
no network.  Falls back to a plain canvas renderer if WebGL2 is missing.
"""
from __future__ import annotations

import base64
import json
import math
import os

from .charts import PALETTE, _esc

KINDS = {"star": 0, "rocky": 1, "gas": 2, "ice": 3, "moon": 4}
TEXTURE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "textures")
_MANIFEST = None


def texture_manifest():
    global _MANIFEST
    if _MANIFEST is None:
        path = os.path.join(TEXTURE_DIR, "manifest.json")
        try:
            with open(path, encoding="utf-8") as fh:
                _MANIFEST = json.load(fh)
        except Exception:
            _MANIFEST = {}
    return _MANIFEST


def has_texture(name):
    return (name or "").lower() in texture_manifest()


def texture_data_uri(name):
    """The map for `name` as a data: URI, or None."""
    entry = texture_manifest().get((name or "").lower())
    if not entry:
        return None
    path = os.path.join(TEXTURE_DIR, entry["file"])
    if not os.path.exists(path):
        return None
    mime = "image/png" if entry["file"].endswith(".png") else "image/jpeg"
    with open(path, "rb") as fh:
        return "data:%s;base64,%s" % (mime, base64.b64encode(fh.read()).decode("ascii"))


def texture_credits(names):
    man = texture_manifest()
    seen, out = set(), []
    for n in names:
        e = man.get((n or "").lower())
        if not e or e["credit"] in seen:
            continue
        seen.add(e["credit"])
        out.append("%s (%s)" % (e["credit"], e["licence"]))
    return out


def _r(x, sig=7):
    if x == 0 or not isinstance(x, float) or not math.isfinite(x):
        return 0.0 if not isinstance(x, int) else x
    return round(x, max(0, sig - 1 - int(math.floor(math.log10(abs(x))))))


def write_scene_html(path, scene):
    blob = json.dumps(scene, separators=(",", ":")).replace("</", "<\\/")
    html = (_TEMPLATE
            .replace("__TITLE__", _esc(scene.get("title", "IBScript")))
            .replace("__DATA__", blob))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(html)
    return path


def sky_payload(mag_limit=6.0, figures=True):
    """Quantised real-sky data for the renderer: stars, IAU figures, named stars."""
    from .data import sky as _sky
    stars = []
    for lon, lat, mag, bv in _sky.STARS:
        if mag > mag_limit:
            continue
        stars.extend((int(round(lon * 100)), int(round(lat * 100)),
                      int(round((mag + 2.0) * 20)), int(round((bv + 0.5) * 50))))
    figs = []
    if figures:
        for _name, segs in _sky.FIGURES:
            for pts in segs:
                flat = []
                for lon, lat in pts:
                    flat.extend((int(round(lon * 50)), int(round(lat * 50))))
                figs.append(flat)
    named = [[n, round(lon, 3), round(lat, 3), round(mag, 2)]
             for n, lon, lat, mag in _sky.NAMED if mag <= max(mag_limit, 2.6)]
    return {"stars": stars, "figs": figs, "named": named,
            "gpole": list(_sky.GALACTIC_POLE), "limit": mag_limit,
            "n": len(stars) // 4}


def _darker(hexcol, f=0.45):
    h = (hexcol or "#888888").lstrip("#")
    if len(h) == 3:
        h = "".join(c * 2 for c in h)
    return "#%02x%02x%02x" % tuple(int(int(h[i:i + 2], 16) * f) for i in (0, 2, 4))


def build_scene(names, colors, radii, times, frames, kinds=None, seeds=None,
                poles=None, spins=None, tilts=None, atmospheres=None, rings=None,
                luminosities=None, surf1=None, surf2=None, sky=None,
                xaxes=None, phases=None, maps=None, cloudy=None, rings_map=True,
                worlds=None,
                unit="AU", time_unit="yr", title="IBScript",
                subtitle="", trail=400, azimuth=45.0, elevation=22.0, focus=0):
    n = len(names)

    def col(v, default):
        return list(v) if v is not None else [default] * n

    data = {
        "title": title, "subtitle": subtitle, "unit": unit, "timeUnit": time_unit,
        "names": list(names),
        "colors": [c or PALETTE[i % len(PALETTE)] for i, c in enumerate(colors)],
        "surf1": [a or (colors[i] or PALETTE[i % len(PALETTE)])
                  for i, a in enumerate(col(surf1, None))],
        "surf2": [b or _darker(surf1[i] if surf1 and surf1[i]
                               else (colors[i] or PALETTE[i % len(PALETTE)]))
                  for i, b in enumerate(col(surf2, None))],
        "radii": [_r(float(r or 0.0)) for r in radii],
        "kinds": [KINDS.get(k, 1) for k in col(kinds, "rocky")],
        "seeds": [_r(float(s)) for s in (seeds or [i * 37.13 + 1.7 for i in range(n)])],
        "poles": [[_r(c) for c in p] for p in col(poles, (0.0, 0.0, 1.0))],
        "spins": [_r(float(s or 0.0)) for s in col(spins, 0.0)],
        "xaxes": [([_r(c) for c in x] if x else None) for x in col(xaxes, None)],
        "phase0": [_r(float(p or 0.0)) for p in col(phases, 0.0)],
        "cloudy": [1 if c else 0 for c in col(cloudy, False)],
        "atmos": [_r(float(a or 0.0)) for a in col(atmospheres, 0.0)],
        "rings": [[_r(float(r[0])), _r(float(r[1]))] if r else [0.0, 0.0]
                  for r in col(rings, None)],
        "lums": [_r(float(l or 0.0)) for l in col(luminosities, 0.0)],
        # modelled planets: sea level, ice-line sine, cloud cover, flag,
        # haze colour, surface temperature
        "worlds": [[_r(float(v)) for v in w] if w else [0, 1, 0, 0, 0, 0, 0, 0]
                   for w in col(worlds, None)],
        "times": [_r(t) for t in times],
        "frames": [[[_r(c) for c in b] for b in snap] for snap in frames],
        "trail": int(trail), "az": azimuth, "el": elevation, "focus": int(focus),
        "sky": sky if sky is not None else sky_payload(),
    }
    keys = col(maps, None)
    order, layer = [], []
    for k in keys:
        k = (k or "").lower() or None
        if k and not has_texture(k):
            k = None
        if k is None:
            layer.append(-1)
        else:
            if k not in order:
                order.append(k)
            layer.append(order.index(k))
    data["texLayer"] = layer
    data["textures"] = [texture_data_uri(k) for k in order]
    data["texNames"] = order
    ring_uri = texture_data_uri("saturn_rings") if rings_map else None
    data["ringTexture"] = ring_uri
    credits = texture_credits(order + (["saturn_rings"] if ring_uri else []))
    data["credits"] = credits
    return data


_TEMPLATE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root { color-scheme: dark; }
  * { box-sizing: border-box; }
  html, body { margin:0; height:100%; background:#000; color:#dce6ff; overflow:hidden;
    font-family: ui-sans-serif, system-ui, "Segoe UI", Helvetica, Arial, sans-serif; }
  canvas { position:fixed; inset:0; width:100%; height:100%; display:block;
    touch-action:none; cursor:grab; }
  canvas.drag { cursor:grabbing; }
  .panel { position:fixed; background:rgba(8,12,26,.72); border:1px solid rgba(120,150,220,.22);
    border-radius:12px; padding:10px 13px; backdrop-filter:blur(10px);
    box-shadow:0 8px 30px rgba(0,0,0,.5); }
  #hud { top:14px; left:14px; max-width:min(42ch,55vw); }
  #hud h1 { margin:0 0 3px; font-size:15px; font-weight:600; letter-spacing:.2px; }
  #hud p { margin:0; font-size:11px; color:#8fa2cc; line-height:1.5; }
  #info { top:14px; right:14px; font-size:12px; min-width:190px; }
  #info b { color:#fff; font-weight:600; }
  #info div { display:flex; justify-content:space-between; gap:14px; padding:1px 0;
    font-variant-numeric:tabular-nums; color:#9fb0d4; }
  #bar { left:14px; right:14px; bottom:14px; display:flex; gap:14px; align-items:center;
    flex-wrap:wrap; font-size:12px; }
  button, select { background:#16213d; color:#dce6ff; border:1px solid #2b3c63;
    border-radius:8px; padding:5px 11px; font:inherit; cursor:pointer; }
  button:hover, select:hover { background:#1e2c4e; }
  input[type=range] { accent-color:#6ea8ff; width:120px; }
  #scrub { flex:1 1 200px; min-width:110px; }
  label { display:flex; align-items:center; gap:6px; color:#93a5cb; white-space:nowrap; }
  #err { position:fixed; inset:auto 14px 14px 14px; background:#2a0f14; border:1px solid #7d2b36;
    color:#ffd9de; font:12px/1.5 ui-monospace,monospace; padding:12px; border-radius:10px;
    white-space:pre-wrap; max-height:45vh; overflow:auto; display:none; z-index:9; }
  @media (max-width:640px){ #info{display:none} #hud{max-width:70vw} }
</style></head>
<body>
<canvas id="gl"></canvas>
<div class="panel" id="hud"><h1></h1><p></p></div>
<div class="panel" id="info"></div>
<div class="panel" id="bar">
  <button id="play">Pause</button>
  <input type="range" id="scrub" min="0" value="0" step="1">
  <label>focus <select id="focus"></select></label>
  <label>size <input type="range" id="size" min="0" max="100" value="50"></label>
  <label>exposure <input type="range" id="exp" min="10" max="240" value="100"></label>
  <label><input type="checkbox" id="orbits" checked> orbits</label>
  <label><input type="checkbox" id="tags" checked> labels</label>
  <label><input type="checkbox" id="stars" checked> stars</label>
  <label><input type="checkbox" id="figs"> constellations</label>
  <button id="wide">Whole system</button><button id="reset">Reset</button>
</div>
<pre id="err"></pre>
<script>
const D = __DATA__;
const NB = D.names.length, NF = D.frames.length;
const cv = document.getElementById('gl');
const errBox = document.getElementById('err');
function fail(msg){ errBox.style.display='block'; errBox.textContent += msg + "\n"; }

/* ------------------------------------------------------------------ maths */
const V = {
  sub:(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]],
  add:(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]],
  mul:(a,s)=>[a[0]*s,a[1]*s,a[2]*s],
  dot:(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],
  cross:(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],
  len:a=>Math.hypot(a[0],a[1],a[2]),
  norm:a=>{const n=Math.hypot(a[0],a[1],a[2])||1;return [a[0]/n,a[1]/n,a[2]/n];}
};
function lookAt(eye,tgt,up){
  const f=V.norm(V.sub(tgt,eye)), s=V.norm(V.cross(f,up)), u=V.cross(s,f);
  return new Float32Array([
    s[0],u[0],-f[0],0, s[1],u[1],-f[1],0, s[2],u[2],-f[2],0,
    -V.dot(s,eye),-V.dot(u,eye),V.dot(f,eye),1]);
}
function perspective(fovy,aspect,near,far){
  const t=1/Math.tan(fovy/2);
  return new Float32Array([t/aspect,0,0,0, 0,t,0,0, 0,0,(far+near)/(near-far),-1,
    0,0,2*far*near/(near-far),0]);
}
function xform(m,p){ return [
  m[0]*p[0]+m[4]*p[1]+m[8]*p[2]+m[12],
  m[1]*p[0]+m[5]*p[1]+m[9]*p[2]+m[13],
  m[2]*p[0]+m[6]*p[1]+m[10]*p[2]+m[14]]; }
function hexRGB(h){ h=(h||'#ffffff').replace('#','');
  if(h.length===3) h=h[0]+h[0]+h[1]+h[1]+h[2]+h[2];
  return [parseInt(h.slice(0,2),16)/255,parseInt(h.slice(2,4),16)/255,parseInt(h.slice(4,6),16)/255]; }

/* ------------------------------------------------------------------ scene */
let lo=[1e308,1e308,1e308], hi=[-1e308,-1e308,-1e308];
for(const snap of D.frames) for(const b of snap) for(let k=0;k<3;k++){
  if(b[k]<lo[k])lo[k]=b[k]; if(b[k]>hi[k])hi[k]=b[k]; }
const centre=[0,1,2].map(k=>(lo[k]+hi[k])/2);
const sceneR=Math.max(...[0,1,2].map(k=>(hi[k]-lo[k])/2),1e-9);
const rgb = D.colors.map(hexRGB);
const surf1 = (D.surf1||D.colors).map(hexRGB);
/* Sunlight is essentially white; take only a hint of tint from the star itself. */
const lightCol = surf1.map(c=>{
  const m=Math.max(c[0],c[1],c[2],1e-6);
  return [0,1,2].map(k=>0.72+0.28*(c[k]/m));
});
const surf2 = (D.surf2||D.colors).map(c=>hexRGB(c).map(v=>v*0.55));
const maxR = Math.max(...D.radii, 1e-12);
const minR = Math.min(...D.radii.filter(r=>r>0), maxR);
/* Default is TRUE SCALE: anything smaller than a couple of pixels is drawn as a
   point of reflected light, which is exactly what it would look like. */
/* only the few brightest stars actually light the scene */
let lights = [];
for(let i=0;i<NB;i++) if(D.kinds[i]===0 || D.lums[i]>0) lights.push(i);
lights.sort((a,b)=>(D.lums[b]||0)-(D.lums[a]||0));
lights=lights.slice(0,4);
if(!lights.length) lights.push(D.radii.indexOf(maxR));

/* ------------------------------------------------------------------- state */
let frame=0, playing=true, focus=D.focus|0, sizeScale=0.0, exposure=1.0;
/* `sizeScale` is a 0..1 "exaggeration" dial, not a multiplier: at 0 every body
   is its true size; at 1 they are pushed towards a visible, still ordered,
   fraction of the scene so a whole system reads at a glance. */
function bodyRadius(i){
  const r=D.radii[i]||sceneR*1e-6;
  if(sizeScale<=0.001) return r;
  const vis=sceneR*0.0045*Math.pow(r/maxR,0.24);
  return r+(Math.max(vis,r)-r)*sizeScale;
}
let az=D.az*Math.PI/180, el=D.el*Math.PI/180;
/* Put the camera off to one side of the incoming sunlight so the focused body
   shows a lit gibbous face rather than its night side. */
function sunlitAzimuth(f,fr){
  const li=lights[0]; if(li===undefined||li===f) return null;
  const p=D.frames[fr][f], q=D.frames[fr][li];
  return Math.atan2(q[1]-p[1],q[0]-p[0])+0.72;
}
{ const a=sunlitAzimuth(focus,0); if(a!==null) az=a; }
let dist=Math.max(bodyRadius(focus)*4.2, sceneR*1e-4);
if(!(dist>0)) dist=sceneR*3.2;
let showOrbits=true, showTags=true, showStars=true, showFigures=false, showStarNames=false;
let W=0,H=0,dpr=1;

/* ---------------------------------------------------------------- shaders */
const BG_VS=`#version 300 es
in vec2 aPos; out vec2 vNdc;
void main(){ vNdc=aPos; gl_Position=vec4(aPos,0.0,1.0); }`;

const NOISE=`
float hash11(float p){ p=fract(p*0.1031); p*=p+33.33; p*=p+p; return fract(p); }
float hash31(vec3 p){ p=fract(p*vec3(0.1031,0.1030,0.0973)); p+=dot(p,p.yxz+33.33);
  return fract((p.x+p.y)*p.z); }
vec3 hash33(vec3 p){ p=fract(p*vec3(0.1031,0.1030,0.0973)); p+=dot(p,p.yxz+33.33);
  return fract((p.xxy+p.yxx)*p.zyx); }
float vnoise(vec3 x){ vec3 i=floor(x), f=fract(x); f=f*f*(3.0-2.0*f);
  float a=hash31(i), b=hash31(i+vec3(1,0,0)), c=hash31(i+vec3(0,1,0)), d=hash31(i+vec3(1,1,0));
  float e=hash31(i+vec3(0,0,1)), g=hash31(i+vec3(1,0,1)), h=hash31(i+vec3(0,1,1)), k=hash31(i+vec3(1,1,1));
  return mix(mix(mix(a,b,f.x),mix(c,d,f.x),f.y),mix(mix(e,g,f.x),mix(h,k,f.x),f.y),f.z); }
float fbm(vec3 p, int oct){ float s=0.0,a=0.5;
  for(int i=0;i<7;i++){ if(i>=oct) break; s+=a*vnoise(p); p=p*2.03+vec3(1.7,9.2,4.3); a*=0.5; }
  return s; }
float ridged(vec3 p, int oct){ float s=0.0,a=0.5;
  for(int i=0;i<7;i++){ if(i>=oct) break; s+=a*(1.0-abs(vnoise(p)*2.0-1.0)); p=p*2.07+vec3(3.1,1.7,6.4); a*=0.5; }
  return s; }
vec3 blackbody(float t){
  t=clamp(t,0.0,1.0);
  vec3 cool=vec3(0.55,0.68,1.00), mid=vec3(1.0,0.97,0.92), warm=vec3(1.0,0.72,0.45);
  return t<0.5 ? mix(cool,mid,t*2.0) : mix(mid,warm,(t-0.5)*2.0); }
`;

const BG_FS=`#version 300 es
precision highp float;
in vec2 vNdc; out vec4 fragColor;
uniform vec3 uRight,uUp,uFwd; uniform float uTanFov,uAspect,uExposure;
uniform vec3 uGPole;
${NOISE}
vec3 starLayer(vec3 dir,float scale,float thresh,float sharp,float gain){
  vec3 p=dir*scale; vec3 id=floor(p); vec3 h=hash33(id+11.3);
  if(h.z>thresh) return vec3(0.0);
  vec3 c=normalize(id+0.5+(h-0.5)*0.9);
  vec3 dv=dir-c; float a2=dot(dv,dv);      /* chord^2 ~ angle^2, no precision loss */
  float b=exp(-a2*sharp)*gain*(0.20+0.80*pow(hash11(h.x*91.7),2.2));
  return b*blackbody(hash11(h.y*57.1));
}
void main(){
  vec3 dir=normalize(uFwd+uRight*(vNdc.x*uTanFov*uAspect)+uUp*(vNdc.y*uTanFov));
  vec3 col=vec3(0.0);
  /* real stars are drawn from the catalogue; this is the unresolved remainder */
  col+=starLayer(dir, 620.0,0.030, 3.4e7,0.30);
  vec3 gpole=normalize(uGPole);
  float b=abs(dot(dir,gpole));
  float band=exp(-b*b*34.0);
  float dust=fbm(dir*22.0,5)*0.6+fbm(dir*70.0,4)*0.4;
  vec3 mw=mix(vec3(0.055,0.065,0.105),vec3(0.105,0.092,0.078),dust);
  col+=mw*band*(0.35+0.65*dust)*0.30;
  col+=vec3(0.0022,0.0028,0.0060);
  col=vec3(1.0)-exp(-col*uExposure);
  fragColor=vec4(pow(clamp(col,0.0,1.0),vec3(0.4545)),1.0);
}`;

const BODY_VS=`#version 300 es
in vec2 aQuad;
in vec3 aCenter; in vec4 aGeom;      /* radius, margin, kind, seed */
in vec3 aColor; in vec3 aColor2; in vec4 aExtra;   /* atmo, ringIn, ringOut, lum */
in vec3 aRotX; in vec3 aRotY; in vec3 aRotZ; in vec2 aTex;   /* layer, cloudy */
in vec4 aWorld; in vec4 aHaze;   /* sea, ice, clouds, modelled; haze rgb, T_surface */
uniform mat4 uProj;
out vec3 vView; flat out vec3 vCenter; flat out vec4 vGeom; flat out vec3 vColor;
flat out vec3 vColor2; flat out vec4 vExtra;
flat out vec3 vRx; flat out vec3 vRy; flat out vec3 vRz; flat out vec2 vTex;
flat out vec4 vWorld; flat out vec4 vHaze;
void main(){
  float r=aGeom.x*aGeom.y;
  vec3 pos=aCenter+vec3(aQuad.x*r,aQuad.y*r,0.0);
  vView=pos; vCenter=aCenter; vGeom=aGeom; vColor=aColor; vColor2=aColor2; vExtra=aExtra;
  vRx=aRotX; vRy=aRotY; vRz=aRotZ; vTex=aTex; vWorld=aWorld; vHaze=aHaze;
  gl_Position=uProj*vec4(pos,1.0);
}`;

const BODY_FS=`#version 300 es
precision highp float;
in vec3 vView; flat in vec3 vCenter; flat in vec4 vGeom; flat in vec3 vColor;
flat in vec3 vColor2; flat in vec4 vExtra;
flat in vec3 vRx; flat in vec3 vRy; flat in vec3 vRz; flat in vec2 vTex;
flat in vec4 vWorld; flat in vec4 vHaze;
out vec4 fragColor;
uniform int uLightCount; uniform vec3 uLightPos[4]; uniform vec3 uLightCol[4];
uniform float uLightPow[4];
uniform int uOccCount; uniform vec4 uOcc[12];
uniform float uTime, uExposure, uEmis;
uniform mediump sampler2DArray uMaps;
uniform sampler2D uRingMap; uniform float uHasRingMap;
${NOISE}

float shadowFactor(vec3 P, vec3 Lp, float selfR){
  vec3 d=Lp-P; float dl=length(d); if(dl<1e-12) return 1.0; d/=dl;
  float f=1.0;
  for(int i=0;i<12;i++){
    if(i>=uOccCount) break;
    vec3 C=uOcc[i].xyz; float R=uOcc[i].w;
    if(distance(C,vCenter)<1e-9) continue;
    vec3 oc=C-P; float t=dot(oc,d);
    if(t<=0.0||t>=dl) continue;
    float m=length(oc-d*t);
    f*=smoothstep(R*0.90,R*1.10,m);
  }
  return f;
}

void main(){
  vec3 ro=vec3(0.0), rd=normalize(vView);
  float R=vGeom.x;
  int kind=int(vGeom.z+0.5);
  float seed=vGeom.w;
  float atmo=vExtra.x, ri=vExtra.y, ro_=vExtra.z, lum=vExtra.w;
  bool world=vWorld.w>0.5;                 /* a planet built from a model */
  vec3 hazeCol=world?vHaze.rgb:vec3(0.25,0.45,0.95);
  float heat=world?smoothstep(800.0,1900.0,vHaze.w):0.0;
  mat3 rot=mat3(vRx,vRy,vRz);           /* body -> view */

  vec3 oc=vCenter-ro;
  float tca=dot(oc,rd);
  float d2=dot(oc,oc)-tca*tca;
  float R2=R*R;
  bool hit = d2<=R2 && tca>0.0;
  float thit = hit ? tca-sqrt(max(R2-d2,0.0)) : 1e30;

  vec4 acc=vec4(0.0);

  /* ---- rings: intersect the body's equatorial plane ---- */
  vec4 ring=vec4(0.0); float tring=1e30;
  if(ro_>1.0){
    vec3 nrm=normalize(vRz);
    float den=dot(rd,nrm);
    if(abs(den)>1e-7){
      float t=dot(vCenter-ro,nrm)/den;
      if(t>0.0){
        vec3 P=ro+rd*t; vec3 rel=P-vCenter; float rr=length(rel)/R;
        if(rr>ri && rr<ro_){
          float u=(rr-ri)/(ro_-ri);
          vec3 lp=transpose(rot)*rel;
          float a; vec3 rc;
          if(uHasRingMap>0.5){
            vec4 rt=texture(uRingMap,vec2(u,0.5));
            rc=pow(rt.rgb,vec3(2.2)); a=rt.a;
          } else {
            float band=fbm(vec3(rr*26.0+seed,0.0,0.0),4);
            float gap=smoothstep(0.0,0.06,u)*smoothstep(1.0,0.90,u);
            a=gap*(0.30+0.55*band)*(0.78+0.45*sin(rr*120.0+seed*3.0)*0.5);
            rc=mix(vec3(0.80,0.77,0.71),vec3(0.52,0.47,0.41),band);
            rc=mix(rc,normalize(vColor+vec3(0.3))*0.78,0.22);
          }
          float lit=0.0; vec3 lc=vec3(0.0);
          for(int i=0;i<4;i++){ if(i>=uLightCount) break;
            float sh=shadowFactor(P,uLightPos[i],R);
            /* the planet casts a shadow on its own rings */
            vec3 dl=normalize(uLightPos[i]-P); vec3 pc=vCenter-P;
            float tt=dot(pc,dl);
            if(tt>0.0) sh*=mix(0.06,1.0,smoothstep(R*0.97,R*1.06,length(pc-dl*tt)));
            float dd=max(length(uLightPos[i]-P),1e-9);
            lit+=uLightPow[i]/(dd*dd)*sh; lc+=uLightCol[i]*uLightPow[i]/(dd*dd)*sh; }
          ring=vec4(rc*lc*1.4, clamp(a,0.0,0.95));
          tring=t;
        }
      }
    }
  }

  if(hit){
    vec3 P=ro+rd*thit;
    vec3 N=normalize(P-vCenter);
    vec3 L3=transpose(rot)*N;            /* surface normal in body coordinates */
    float lat=clamp(L3.z,-1.0,1.0);
    vec3 base=vColor, emissive=vec3(0.0);
    float shine=0.0, bump=0.0;
    float layer=vTex.x;
    bool mapped=layer>=0.0;
    vec3 tex=vec3(0.0);
    if(mapped){
      float u=0.5+atan(L3.y,L3.x)*0.15915494;
      float v=0.5+asin(clamp(L3.z,-1.0,1.0))*0.31830989;
      /* the maps are photographs, stored sRGB-encoded: light them in linear */
      tex=pow(texture(uMaps,vec3(u,v,layer)).rgb,vec3(2.2));
    }

    if(kind==0){                          /* ---- star ---- */
      float g=fbm(L3*9.0+vec3(uTime*0.05,0.0,seed),5);
      float g2=fbm(L3*30.0+vec3(0.0,uTime*0.09,seed),4);
      float gran=0.45+0.95*g+0.40*g2;
      float limb=pow(max(dot(N,-rd),0.0),0.45);
      if(mapped){
        /* the real photosphere, with a little live granulation on top */
        emissive=tex*(0.85+0.30*g)*limb*3.4*uEmis;
      } else {
        emissive=mix(vColor2,vColor*1.35+vec3(0.30,0.18,0.02),gran)*limb*3.4*uEmis;
        float spots=smoothstep(0.63,0.73,fbm(L3*5.0+seed,4));
        emissive*=1.0-spots*0.62;
      }
      acc=vec4(emissive,1.0);
    } else {
      if(mapped){
        base=tex;
        /* water reads as blue in a real map, and water is what glints */
        float sea=clamp((tex.b-max(tex.r,tex.g))*4.0,0.0,1.0);
        shine=0.85*sea;
        bump=0.0;                          /* the map is the detail */
      } else if(kind==2){                 /* ---- gas giant ---- */
        /* Turbulence is stretched along the zonal (east-west) direction so the
           bands stay bands instead of breaking up into blobs. */
        vec3 q=L3*vec3(1.5,1.5,11.0)+vec3(seed);
        float warp=(fbm(q*1.6,5)-0.5)*1.30;
        float y=lat*11.0+warp;
        float bands=sin(y*2.0)*0.62+sin(y*4.7+1.7)*0.26+sin(y*9.3+4.1)*0.12;
        float detail=fbm(L3*vec3(4.0,4.0,26.0)+vec3(seed*3.0),5);
        vec3 dark=vColor2, lightb=vColor, bright=mix(vColor,vec3(1.0,0.96,0.88),0.45);
        base=mix(dark,lightb,smoothstep(-0.38,0.38,bands));
        base=mix(base,bright,smoothstep(0.58,0.90,detail)*0.45);
        base=mix(base,dark*0.78,smoothstep(-0.25,-0.70,bands)*0.75);
        vec3 sp=normalize(vec3(0.42,0.80,-0.42));
        float storm=exp(-pow(distance(L3*vec3(1.0,1.0,2.6),sp*vec3(1.0,1.0,2.6)),2.0)*30.0);
        base=mix(base,vec3(0.80,0.40,0.27),storm*0.80);
        base*=1.0-smoothstep(0.72,1.0,abs(lat))*0.28;      /* polar darkening */
        bump=detail*0.10;
      } else if(kind==3){                 /* ---- ice world ---- */
        float h=fbm(L3*4.5+seed,6);
        float cracks=1.0-smoothstep(0.0,0.05,abs(ridged(L3*9.0+seed,5)-0.62));
        base=mix(vColor,vColor2,0.35+0.45*h);
        base=mix(base,vec3(0.97,0.99,1.0),smoothstep(0.55,0.85,h)*0.6);
        base=mix(base,vColor2*0.7,cracks*0.55);
        shine=0.45; bump=h;
      } else {                            /* ---- rocky / moon ---- */
        float cont=fbm(L3*2.2+vec3(seed*1.7),6);   /* well spread about 0.5 */
        float det=ridged(L3*9.0+vec3(seed),5);
        float sea=(kind==4)?-10.0:(world?vWorld.x:0.505);
        float depth=sea-cont;                      /* >0 in the oceans */
        float h=cont+det*0.14-0.07;
        vec3 deep=vColor2*0.75, shallow=mix(vColor2,vec3(0.20,0.55,0.62),0.45);
        vec3 ocean=mix(shallow,deep,smoothstep(0.0,0.055,depth));
        vec3 land=mix(vColor*0.78,vColor*1.28,smoothstep(0.50,0.78,h));
        land=mix(land,mix(vColor,vec3(0.55,0.47,0.33),0.6),smoothstep(0.52,0.72,det)*0.55);
        base=(depth>0.0)?ocean:land;
        shine=(depth>0.0)?0.9:0.03;
        float iceS=world?vWorld.y:0.86;
        float ice=(iceS>=0.999)?0.0:
          smoothstep(iceS-0.08,iceS+0.08,abs(lat)+(det-0.5)*0.06)*(1.0-smoothstep(0.0,0.04,depth)*0.35);
        base=mix(base,vec3(0.94,0.96,0.99),clamp(ice,0.0,1.0));
        if(kind==4){                      /* cratered, airless */
          float cr=ridged(L3*15.0+vec3(seed*2.3),5);
          float big=smoothstep(0.60,0.30,fbm(L3*3.1+vec3(seed*5.0),4));
          base*=0.72+0.55*cr;
          base=mix(base,vColor2*0.8,big*0.45);
        }
        bump=h;
      }
      if(!mapped) base*=(kind==2)?0.70:0.80;   /* real maps already carry albedo */
      /* clouds, thicker the more atmosphere the body has */
      if(atmo>0.004 && kind!=2 && (!mapped || vTex.y>0.5)){
        float cov=world?clamp(vWorld.z,0.0,1.0):clamp(atmo*14.0,0.0,1.0);
        float cb=fbm(L3*vec3(2.6,2.6,4.6)+vec3(uTime*0.8,0.0,seed*2.0),6);
        float cd=fbm(L3*9.0+vec3(0.0,uTime*1.2,seed),5);
        float c=(cb*0.72+cd*0.28-0.5)*2.3+0.5;     /* stretch the contrast */
        float cw=smoothstep(0.62-cov*0.36,0.80-cov*0.26,c)*min(1.0,cov*1.15);
        if(mapped) cw*=0.62;                    /* the map is already the surface */
        base=mix(base,vec3(0.88,0.90,0.93),clamp(cw,0.0,1.0));
        shine*=1.0-clamp(cw,0.0,1.0);
      }

      /* --- lighting --- */
      vec3 col=vec3(0.0);
      vec3 Nb=normalize(N+ (hash33(L3*90.0)-0.5)*bump*0.05);
      for(int i=0;i<4;i++){
        if(i>=uLightCount) break;
        vec3 dl=uLightPos[i]-P; float dd=max(length(dl),1e-9); dl/=dd;
        float irr=uLightPow[i]/(dd*dd);
        float lam=max(dot(Nb,dl),0.0);
        float sh=shadowFactor(P,uLightPos[i],R);
        if(ro_>1.0){                       /* the rings shadow the planet */
          vec3 nrm=normalize(vRz); float den=dot(dl,nrm);
          if(abs(den)>1e-7){
            float tt=dot(vCenter-P,nrm)/den;
            if(tt>0.0){ float rr2=length((P+dl*tt)-vCenter)/R;
              if(rr2>ri&&rr2<ro_) sh*=0.30; }
          }
        }
        vec3 lc=uLightCol[i]*irr*sh;
        col+=base*lam*lc;
        if(shine>0.0){
          vec3 hv=normalize(dl-rd);
          col+=lc*shine*pow(max(dot(Nb,hv),0.0),90.0)*0.7;
        }
        if(atmo>0.0){
          float rim=pow(1.0-max(dot(N,-rd),0.0),3.4);
          float dayside=max(dot(N,dl),0.0);
          vec3 sky=mix(hazeCol,vec3(1.0,0.55,0.30),pow(1.0-dayside,6.0));
          col+=sky*rim*dayside*lc*3.0*clamp(atmo*16.0,0.0,1.1);
          col+=sky*0.10*pow(max(dot(Nb,dl),0.0),0.8)*lc*clamp(atmo*9.0,0.0,0.8);
        }
      }
      col+=base*0.015;
      if(heat>0.0 && kind!=2){               /* a surface hot enough to glow */
        float lava=ridged(L3*7.0+vec3(seed*1.3),5);
        vec3 glow=mix(vec3(1.0,0.25,0.03),vec3(1.0,0.75,0.35),heat);
        col+=glow*heat*(0.25+0.9*smoothstep(0.55,0.85,lava))*0.9*uEmis;
      }
      acc=vec4(col,1.0);
    }
  } else if(atmo>0.0){
    /* limb haze just outside the disc */
    float b=sqrt(max(d2,0.0));
    float rr=R*(1.0+atmo*4.5);
    if(tca>0.0 && b<rr){
      float t=(rr-b)/(rr-R+1e-9);
      float a=pow(clamp(t,0.0,1.0),2.0);
      vec3 P=ro+rd*tca;
      vec3 col=vec3(0.0);
      for(int i=0;i<4;i++){ if(i>=uLightCount) break;
        vec3 dl=uLightPos[i]-P; float dd=max(length(dl),1e-9); dl/=dd;
        float irr=uLightPow[i]/(dd*dd);
        float front=max(dot(normalize(P-vCenter),dl),0.0);
        col+=(world?hazeCol*1.2:vec3(0.30,0.52,1.0))*uLightCol[i]*irr*front*shadowFactor(P,uLightPos[i],R);
      }
      acc=vec4(col*a*1.5, a*0.70);
    }
  }

  /* composite the rings in front of or behind the globe */
  if(ring.a>0.0){
    if(tring<thit) acc=vec4(ring.rgb*ring.a+acc.rgb*(1.0-ring.a), max(acc.a,ring.a));
    else if(!hit)  acc=vec4(ring.rgb*ring.a+acc.rgb*(1.0-ring.a), max(acc.a,ring.a));
  }
  if(acc.a<=0.002) discard;
  vec3 x=acc.rgb*uExposure;
  vec3 mapped=x*(1.0+x*0.28)/(1.0+x);        /* gentle shoulder, keeps midtones */
  fragColor=vec4(pow(clamp(mapped,0.0,1.0),vec3(0.4545)),clamp(acc.a,0.0,1.0));
}`;

const GLARE_VS=`#version 300 es
in vec2 aQuad; in vec3 aCenter; in vec2 aSize; in vec3 aColor;
uniform mat4 uProj; out vec2 vUv; flat out vec3 vColor; flat out vec2 vSize;
void main(){ vUv=aQuad; vColor=aColor; vSize=aSize;
  vec3 p=aCenter+vec3(aQuad.x*aSize.x,aQuad.y*aSize.x,0.0);
  gl_Position=uProj*vec4(p,1.0); }`;

const GLARE_FS=`#version 300 es
precision highp float;
in vec2 vUv; flat in vec3 vColor; flat in vec2 vSize; out vec4 fragColor;
uniform float uExposure;
void main(){
  float r=length(vUv);
  if(r>1.0) discard;
  float bright=vSize.y;          /* brightness */
  float spikes=step(0.5,fract(bright*0.0+1.0))*0.0;
  float halo=pow(max(1.0-r,0.0),3.2)*0.30;
  float core=exp(-r*r*70.0)*1.45;
  float sp=pow(max(1.0-abs(vUv.x)*9.0,0.0),3.0)*pow(max(1.0-r,0.0),2.4)
          +pow(max(1.0-abs(vUv.y)*9.0,0.0),3.0)*pow(max(1.0-r,0.0),2.4);
  float i=(halo+core+sp*0.22)*abs(bright);
  vec3 c=vColor*i*uExposure;
  c=vec3(1.0)-exp(-c);
  fragColor=vec4(pow(clamp(c,0.0,1.0),vec3(0.4545)),1.0);
}`;

const STAR_VS=`#version 300 es
in vec3 aDir; in vec2 aMagBv;
uniform mat3 uViewRot; uniform mat4 uProj;
uniform float uSkyR, uDpr, uExp;
out vec3 vCol; out float vB;
vec3 starRGB(float bv){
  vec3 c;
  if(bv<0.0)       c=mix(vec3(0.61,0.71,1.00),vec3(0.90,0.93,1.00),(bv+0.4)/0.4);
  else if(bv<0.35) c=mix(vec3(0.90,0.93,1.00),vec3(1.00,0.98,0.95),bv/0.35);
  else if(bv<0.65) c=mix(vec3(1.00,0.98,0.95),vec3(1.00,0.94,0.83),(bv-0.35)/0.30);
  else if(bv<1.10) c=mix(vec3(1.00,0.94,0.83),vec3(1.00,0.85,0.66),(bv-0.65)/0.45);
  else             c=mix(vec3(1.00,0.85,0.66),vec3(1.00,0.70,0.48),clamp((bv-1.10)/0.80,0.0,1.0));
  return c;
}
void main(){
  vec3 d=uViewRot*aDir;
  gl_Position=uProj*vec4(d*uSkyR,1.0);
  float b=clamp(pow(10.0,-0.4*(aMagBv.x-4.0)),0.02,16.0)*uExp;
  vB=b; vCol=starRGB(aMagBv.y);
  gl_PointSize=clamp(1.35+1.30*sqrt(min(b,16.0)),1.0,10.0)*uDpr;
}`;

const STAR_FS=`#version 300 es
precision highp float;
in vec3 vCol; in float vB; out vec4 fragColor;
void main(){
  vec2 p=gl_PointCoord*2.0-1.0;
  float r2=dot(p,p);
  if(r2>1.0) discard;
  float a=exp(-r2*4.2);
  vec3 c=vec3(1.0)-exp(-vCol*vB*a);
  fragColor=vec4(pow(clamp(c,0.0,1.0),vec3(0.4545)),1.0);
}`;

const FIG_VS=`#version 300 es
in vec3 aDir; uniform mat3 uViewRot; uniform mat4 uProj; uniform float uSkyR;
void main(){ gl_Position=uProj*vec4((uViewRot*aDir)*uSkyR,1.0); }`;
const FIG_FS=`#version 300 es
precision highp float; out vec4 fragColor; uniform float uAlpha;
void main(){ fragColor=vec4(0.34,0.48,0.76,uAlpha); }`;

const TRAIL_VS=`#version 300 es
in vec3 aPos; in float aIdx;
uniform mat4 uViewProj; uniform float uHead, uLen; uniform vec3 uColor;
out float vA;
void main(){
  float age=(uHead-aIdx)/max(uLen,1.0);
  vA=clamp(1.0-age,0.0,1.0);
  gl_Position=uViewProj*vec4(aPos,1.0);
}`;
const TRAIL_FS=`#version 300 es
precision highp float;
in float vA; out vec4 fragColor; uniform vec3 uColor;
void main(){ if(vA<=0.003) discard; fragColor=vec4(uColor*(0.25+0.75*vA)*vA,vA*0.85); }`;

/* ------------------------------------------------------------------- gl */
const gl = cv.getContext('webgl2',{antialias:true,alpha:false,premultipliedAlpha:false});
let ok = !!gl;
function compile(type,src,tag){
  const s=gl.createShader(type); gl.shaderSource(s,src); gl.compileShader(s);
  if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)){
    ok=false; fail(tag+" shader:\n"+gl.getShaderInfoLog(s)); return null; }
  return s;
}
function program(vs,fs,tag){
  const p=gl.createProgram();
  const a=compile(gl.VERTEX_SHADER,vs,tag+" vertex"), b=compile(gl.FRAGMENT_SHADER,fs,tag+" fragment");
  if(!a||!b) return null;
  gl.attachShader(p,a); gl.attachShader(p,b); gl.linkProgram(p);
  if(!gl.getProgramParameter(p,gl.LINK_STATUS)){ ok=false; fail(tag+" link:\n"+gl.getProgramInfoLog(p)); return null; }
  return p;
}
let PBG,PBODY,PGLARE,PTRAIL,PSTAR,PFIG,quadBuf,instBuf,glareBuf,trailBufs=[];
let starDirBuf,starMagBuf,starCount=0,figBuf,figCount=0;
let mapTex=null,ringTex=null,texReady=false,ringReady=false;
const SKY=D.sky||{stars:[],figs:[],named:[],gpole:[180,29.8]};
function dirOf(lonDeg,latDeg){
  const a=lonDeg*Math.PI/180, b=latDeg*Math.PI/180, cb=Math.cos(b);
  return [cb*Math.cos(a),cb*Math.sin(a),Math.sin(b)];
}
const gpole=dirOf(SKY.gpole[0],SKY.gpole[1]);
const namedStars=(SKY.named||[]).map(n=>({name:n[0],dir:dirOf(n[1],n[2]),mag:n[3]}));
const MAXB=Math.max(NB,1);
const instData=new Float32Array(MAXB*36);
const glareData=new Float32Array(MAXB*8);

function initGL(){
  PBG=program(BG_VS,BG_FS,"background");
  PBODY=program(BODY_VS,BODY_FS,"body");
  PGLARE=program(GLARE_VS,GLARE_FS,"glare");
  PTRAIL=program(TRAIL_VS,TRAIL_FS,"trail");
  PSTAR=program(STAR_VS,STAR_FS,"star");
  PFIG=program(FIG_VS,FIG_FS,"constellation");
  if(!ok) return;
  starCount=(SKY.stars.length/4)|0;
  if(starCount){
    const dirs=new Float32Array(starCount*3), mb=new Float32Array(starCount*2);
    for(let i=0;i<starCount;i++){
      const d=dirOf(SKY.stars[i*4]/100,SKY.stars[i*4+1]/100);
      dirs[i*3]=d[0]; dirs[i*3+1]=d[1]; dirs[i*3+2]=d[2];
      mb[i*2]=SKY.stars[i*4+2]/20-2.0;      /* V magnitude */
      mb[i*2+1]=SKY.stars[i*4+3]/50-0.5;    /* B-V */
    }
    starDirBuf=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,starDirBuf);
    gl.bufferData(gl.ARRAY_BUFFER,dirs,gl.STATIC_DRAW);
    starMagBuf=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,starMagBuf);
    gl.bufferData(gl.ARRAY_BUFFER,mb,gl.STATIC_DRAW);
  }
  const segs=[];
  for(const line of (SKY.figs||[])){
    for(let i=0;i+3<line.length;i+=2){
      const a=dirOf(line[i]/50,line[i+1]/50), b=dirOf(line[i+2]/50,line[i+3]/50);
      segs.push(a[0],a[1],a[2],b[0],b[1],b[2]);
    }
  }
  figCount=segs.length/3;
  if(figCount){ figBuf=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,figBuf);
    gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(segs),gl.STATIC_DRAW); }
  quadBuf=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,quadBuf);
  gl.bufferData(gl.ARRAY_BUFFER,new Float32Array([-1,-1, 1,-1, -1,1, -1,1, 1,-1, 1,1]),gl.STATIC_DRAW);
  instBuf=gl.createBuffer(); glareBuf=gl.createBuffer();
  for(let b=0;b<NB;b++){
    const pos=new Float32Array(NF*3), idx=new Float32Array(NF);
    for(let i=0;i<NF;i++){ pos[i*3]=D.frames[i][b][0]; pos[i*3+1]=D.frames[i][b][1];
      pos[i*3+2]=D.frames[i][b][2]; idx[i]=i; }
    const pb=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,pb);
    gl.bufferData(gl.ARRAY_BUFFER,pos,gl.STATIC_DRAW);
    const ib=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,ib);
    gl.bufferData(gl.ARRAY_BUFFER,idx,gl.STATIC_DRAW);
    trailBufs.push([pb,ib]);
  }
  gl.disable(gl.DEPTH_TEST);
  gl.enable(gl.BLEND);
  loadTextures();
}

function loadTextures(){
  const uris=(D.textures||[]).filter(Boolean);
  mapTex=gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D_ARRAY,mapTex);
  const W0=1024,H0=512,N=Math.max(uris.length,1);
  gl.texImage3D(gl.TEXTURE_2D_ARRAY,0,gl.RGB8,W0,H0,N,0,gl.RGB,gl.UNSIGNED_BYTE,null);
  gl.texParameteri(gl.TEXTURE_2D_ARRAY,gl.TEXTURE_MIN_FILTER,gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D_ARRAY,gl.TEXTURE_MAG_FILTER,gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D_ARRAY,gl.TEXTURE_WRAP_S,gl.REPEAT);
  gl.texParameteri(gl.TEXTURE_2D_ARRAY,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
  let pending=uris.length;
  if(!pending) texReady=false;
  uris.forEach((uri,layer)=>{
    const img=new Image();
    img.onload=()=>{
      gl.bindTexture(gl.TEXTURE_2D_ARRAY,mapTex);
      gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL,true);
      gl.texSubImage3D(gl.TEXTURE_2D_ARRAY,0,0,0,layer,W0,H0,1,
                       gl.RGB,gl.UNSIGNED_BYTE,img);
      gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL,false);
      if(--pending===0){ texReady=true; draw(); }
    };
    img.onerror=()=>{ if(--pending===0){ texReady=true; draw(); } };
    img.src=uri;
  });
  ringTex=gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D,ringTex);
  gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,1,1,0,gl.RGBA,gl.UNSIGNED_BYTE,
                new Uint8Array([255,255,255,0]));
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
  if(D.ringTexture){
    const rimg=new Image();
    rimg.onload=()=>{
      gl.bindTexture(gl.TEXTURE_2D,ringTex);
      gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,gl.RGBA,gl.UNSIGNED_BYTE,rimg);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.LINEAR);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
      ringReady=true; draw();
    };
    rimg.src=D.ringTexture;
  }
}

function attr(p,name,buf,size,stride,off,divisor){
  const loc=gl.getAttribLocation(p,name);
  if(loc<0) return;
  gl.bindBuffer(gl.ARRAY_BUFFER,buf);
  gl.enableVertexAttribArray(loc);
  gl.vertexAttribPointer(loc,size,gl.FLOAT,false,stride,off);
  gl.vertexAttribDivisor(loc,divisor||0);
}

/* --------------------------------------------------------------- rendering */
function bodyRotation(i,t){
  let p=D.poles[i]; p=V.norm([p[0],p[1],p[2]]);
  let x;
  if(D.xaxes && D.xaxes[i]){              /* IAU prime-meridian direction */
    const ax=D.xaxes[i];
    x=V.norm(V.sub(ax,V.mul(p,V.dot(ax,p))));
  } else {
    const ref=(Math.abs(p[2])>0.92)?[1,0,0]:[0,0,1];
    x=V.norm(V.cross(ref,p));
  }
  const y=V.cross(p,x);
  const s=(D.phase0?D.phase0[i]:0)+(D.spins[i]?(2*Math.PI*t/D.spins[i]):0);
  const cs=Math.cos(s), sn=Math.sin(s);
  return [[x[0]*cs+y[0]*sn, x[1]*cs+y[1]*sn, x[2]*cs+y[2]*sn],
          [-x[0]*sn+y[0]*cs, -x[1]*sn+y[1]*cs, -x[2]*sn+y[2]*cs], p];
}

/* Auto-exposure, like a camera: Saturn really does get 1/90 of Earth's sunlight,
   so expose for the body in focus instead of rendering it nearly black. */
let autoExp=1.0;
function computeAutoExposure(){
  if(D.kinds[focus]===0){ autoExp=1.0; return; }   /* a star lights itself */
  const p=D.frames[frame][focus];
  let irr=0;
  for(const li of lights){
    if(li===focus) continue;
    const d=Math.max(V.len(V.sub(p,D.frames[frame][li])),1e-12);
    irr+=Math.max(D.lums[li],0.05)/(d*d);
  }
  autoExp=Math.max(1e-4,Math.min(6000.0,1.05/Math.max(irr,1e-9)));
}

function draw(){
  if(!ok) return;
  computeAutoExposure();
  const bodyExp=exposure*autoExp;
  const emisScale=1.0/Math.pow(Math.max(autoExp,1e-6),0.82);
  const glareExp=exposure*Math.min(autoExp,14.0);
  const skyExp=exposure*Math.min(autoExp,2.2);
  const tgt=D.frames[frame][focus] || centre;
  const eye=[tgt[0]+dist*Math.cos(el)*Math.cos(az),
             tgt[1]+dist*Math.cos(el)*Math.sin(az),
             tgt[2]+dist*Math.sin(el)];
  const view=lookAt(eye,tgt,[0,0,1]);
  const fovy=42*Math.PI/180, aspect=W/H;
  const near=Math.max(dist*1e-5,1e-11), far=dist*40+sceneR*60;
  const proj=perspective(fovy,aspect,near,far);
  const viewProj=new Float32Array(16);
  for(let r=0;r<4;r++)for(let c=0;c<4;c++){ let s=0;
    for(let k=0;k<4;k++) s+=proj[k*4+r]*view[c*4+k]; viewProj[c*4+r]=s; }

  const f=V.norm(V.sub(tgt,eye)), rgt=V.norm(V.cross(f,[0,0,1])), upv=V.cross(rgt,f);
  gl.viewport(0,0,cv.width,cv.height);
  gl.disable(gl.BLEND);
  gl.useProgram(PBG);
  attr(PBG,'aPos',quadBuf,2,0,0,0);
  gl.uniform3fv(gl.getUniformLocation(PBG,'uRight'),rgt);
  gl.uniform3fv(gl.getUniformLocation(PBG,'uUp'),upv);
  gl.uniform3fv(gl.getUniformLocation(PBG,'uFwd'),f);
  gl.uniform1f(gl.getUniformLocation(PBG,'uTanFov'),Math.tan(fovy/2));
  gl.uniform1f(gl.getUniformLocation(PBG,'uAspect'),aspect);
  gl.uniform1f(gl.getUniformLocation(PBG,'uExposure'),skyExp);
  gl.uniform3fv(gl.getUniformLocation(PBG,'uGPole'),gpole);
  gl.drawArrays(gl.TRIANGLES,0,6);
  gl.enable(gl.BLEND);

  /* the real sky: Yale Bright Star Catalogue, in ecliptic J2000 */
  const viewRot=new Float32Array([rgt[0],upv[0],-f[0], rgt[1],upv[1],-f[1], rgt[2],upv[2],-f[2]]);
  const skyR=Math.max(near*50.0,1e-9);
  if(showFigures && figCount){
    gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
    gl.useProgram(PFIG);
    attr(PFIG,'aDir',figBuf,3,0,0,0);
    gl.uniformMatrix3fv(gl.getUniformLocation(PFIG,'uViewRot'),false,viewRot);
    gl.uniformMatrix4fv(gl.getUniformLocation(PFIG,'uProj'),false,proj);
    gl.uniform1f(gl.getUniformLocation(PFIG,'uSkyR'),skyR);
    gl.uniform1f(gl.getUniformLocation(PFIG,'uAlpha'),0.30);
    gl.drawArrays(gl.LINES,0,figCount);
  }
  if(showStars && starCount){
    gl.blendFunc(gl.SRC_ALPHA,gl.ONE);
    gl.useProgram(PSTAR);
    attr(PSTAR,'aDir',starDirBuf,3,0,0,0);
    attr(PSTAR,'aMagBv',starMagBuf,2,0,0,0);
    gl.uniformMatrix3fv(gl.getUniformLocation(PSTAR,'uViewRot'),false,viewRot);
    gl.uniformMatrix4fv(gl.getUniformLocation(PSTAR,'uProj'),false,proj);
    gl.uniform1f(gl.getUniformLocation(PSTAR,'uSkyR'),skyR);
    gl.uniform1f(gl.getUniformLocation(PSTAR,'uDpr'),dpr);
    gl.uniform1f(gl.getUniformLocation(PSTAR,'uExp'),skyExp);
    gl.drawArrays(gl.POINTS,0,starCount);
  }

  /* trails */
  if(showOrbits && frame>0){
    gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
    gl.useProgram(PTRAIL);
    gl.uniformMatrix4fv(gl.getUniformLocation(PTRAIL,'uViewProj'),false,viewProj);
    gl.uniform1f(gl.getUniformLocation(PTRAIL,'uHead'),frame);
    gl.uniform1f(gl.getUniformLocation(PTRAIL,'uLen'),D.trail||NF);
    for(let b=0;b<NB;b++){
      if(D.kinds[b]===0 && NB>1) continue;
      const start=Math.max(0,frame-(D.trail||NF));
      const count=frame-start+1;
      if(count<2) continue;
      attr(PTRAIL,'aPos',trailBufs[b][0],3,0,0,0);
      attr(PTRAIL,'aIdx',trailBufs[b][1],1,0,0,0);
      gl.uniform3fv(gl.getUniformLocation(PTRAIL,'uColor'),rgb[b]);
      gl.drawArrays(gl.LINE_STRIP,start,count);
    }
  }

  /* bodies, painter's algorithm back to front */
  const t=D.times[frame];
  const viewPos=[], order=[];
  for(let b=0;b<NB;b++){ const p=xform(view,D.frames[frame][b]); viewPos.push(p); order.push(b); }
  order.sort((a,b)=>viewPos[a][2]-viewPos[b][2]);

  const lp=[],lc=[],lpow=[];
  for(const i of lights.slice(0,4)){
    lp.push(viewPos[i][0],viewPos[i][1],viewPos[i][2]);
    lc.push(lightCol[i][0],lightCol[i][1],lightCol[i][2]);
    lpow.push(Math.max(D.lums[i]||1.0,0.02));
  }
  const occ=[];
  for(const i of order) if(occ.length<12*4 && D.kinds[i]!==0)
    occ.push(viewPos[i][0],viewPos[i][1],viewPos[i][2],bodyRadius(i));

  /* which bodies are big enough on screen to be worth ray-tracing? */
  const pxScale=proj[5]*H*0.5;
  const isGlobe=[], pxRad=[];
  for(let b=0;b<NB;b++){
    const w=-viewPos[b][2];
    const px=w>0 ? bodyRadius(b)*pxScale/w : 0;
    pxRad.push(px); isGlobe.push(px>=2.0);
  }
  /* reflected-light brightness, so a far planet reads as a faint dot */
  const inten=[];
  for(let b=0;b<NB;b++){
    const dcam=Math.max(V.len(viewPos[b]),1e-12);
    if(D.kinds[b]===0){ inten.push(Math.max(D.lums[b],0.05)/(dcam*dcam)); continue; }
    let irr=0;
    for(const li of lights){
      const ds=Math.max(V.len(V.sub(viewPos[b],viewPos[li])),1e-12);
      irr+=Math.max(D.lums[li],0.05)/(ds*ds);
    }
    inten.push(0.35*irr*D.radii[b]*D.radii[b]/(dcam*dcam));
  }
  const refI=Math.max(...inten.filter((v,b)=>D.kinds[b]!==0), 1e-30);
  const refS=Math.max(...inten.filter((v,b)=>D.kinds[b]===0), 1e-30);

  let k=0;
  for(const i of order){
    if(!isGlobe[i]) continue;
    const rot=bodyRotation(i,t);
    const rr=Math.max(bodyRadius(i),sceneR*1e-9);
    let margin=1.22+D.atmos[i]*5.0;
    if(D.rings[i][1]>1.0) margin=Math.max(margin,D.rings[i][1]*1.06);
    const o=k*36;
    instData[o]=viewPos[i][0]; instData[o+1]=viewPos[i][1]; instData[o+2]=viewPos[i][2];
    instData[o+3]=rr; instData[o+4]=margin; instData[o+5]=D.kinds[i]; instData[o+6]=D.seeds[i];
    instData[o+7]=surf1[i][0]; instData[o+8]=surf1[i][1]; instData[o+9]=surf1[i][2];
    instData[o+10]=surf2[i][0]; instData[o+11]=surf2[i][1]; instData[o+12]=surf2[i][2];
    instData[o+13]=D.atmos[i]; instData[o+14]=D.rings[i][0]; instData[o+15]=D.rings[i][1];
    instData[o+16]=D.lums[i];
    for(let c=0;c<3;c++){
      instData[o+17+c]=rot[0][0]*view[c*4+0]+rot[0][1]*view[c*4+1]+rot[0][2]*view[c*4+2];
      instData[o+20+c]=rot[1][0]*view[c*4+0]+rot[1][1]*view[c*4+1]+rot[1][2]*view[c*4+2];
      instData[o+23+c]=rot[2][0]*view[c*4+0]+rot[2][1]*view[c*4+1]+rot[2][2]*view[c*4+2];
    }
    instData[o+26]=texReady?(D.texLayer?D.texLayer[i]:-1):-1;
    instData[o+27]=(D.cloudy&&D.cloudy[i])?1.0:0.0;
    const W=(D.worlds&&D.worlds[i])||[0,1,0,0,0,0,0,0];
    for(let c=0;c<8;c++) instData[o+28+c]=W[c];
    k++;
  }
  gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
  gl.useProgram(PBODY);
  gl.bindBuffer(gl.ARRAY_BUFFER,instBuf);
  gl.bufferData(gl.ARRAY_BUFFER,instData,gl.DYNAMIC_DRAW);
  const S=36*4;
  attr(PBODY,'aQuad',quadBuf,2,0,0,0);
  attr(PBODY,'aCenter',instBuf,3,S,0,1);
  attr(PBODY,'aGeom',instBuf,4,S,12,1);
  attr(PBODY,'aColor',instBuf,3,S,28,1);
  attr(PBODY,'aColor2',instBuf,3,S,40,1);
  attr(PBODY,'aExtra',instBuf,4,S,52,1);
  attr(PBODY,'aRotX',instBuf,3,S,68,1);
  attr(PBODY,'aRotY',instBuf,3,S,80,1);
  attr(PBODY,'aRotZ',instBuf,3,S,92,1);
  attr(PBODY,'aTex',instBuf,2,S,104,1);
  attr(PBODY,'aWorld',instBuf,4,S,112,1);
  attr(PBODY,'aHaze',instBuf,4,S,128,1);
  gl.uniformMatrix4fv(gl.getUniformLocation(PBODY,'uProj'),false,proj);
  gl.uniform1i(gl.getUniformLocation(PBODY,'uLightCount'),lpow.length);
  gl.uniform3fv(gl.getUniformLocation(PBODY,'uLightPos'),new Float32Array(lp));
  gl.uniform3fv(gl.getUniformLocation(PBODY,'uLightCol'),new Float32Array(lc));
  gl.uniform1fv(gl.getUniformLocation(PBODY,'uLightPow'),new Float32Array(lpow));
  gl.uniform1i(gl.getUniformLocation(PBODY,'uOccCount'),Math.floor(occ.length/4));
  if(occ.length) gl.uniform4fv(gl.getUniformLocation(PBODY,'uOcc'),new Float32Array(occ));
  gl.uniform1f(gl.getUniformLocation(PBODY,'uTime'),t);
  gl.uniform1f(gl.getUniformLocation(PBODY,'uExposure'),bodyExp);
  gl.uniform1f(gl.getUniformLocation(PBODY,'uEmis'),emisScale);
  gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D_ARRAY,mapTex);
  gl.uniform1i(gl.getUniformLocation(PBODY,'uMaps'),0);
  gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D,ringTex);
  gl.uniform1i(gl.getUniformLocation(PBODY,'uRingMap'),1);
  gl.uniform1f(gl.getUniformLocation(PBODY,'uHasRingMap'),ringReady?1.0:0.0);
  if(k) gl.drawArraysInstanced(gl.TRIANGLES,0,6,k);

  /* additive sprites: star glare, and distant bodies as points of light */
  let g=0;
  for(let i=0;i<NB;i++){
    const w=-viewPos[i][2]; if(w<=0) continue;
    const star=(D.kinds[i]===0);
    let px, bright;
    if(star){
      const rel=Math.pow(inten[i]/refS,0.30);
      bright=Math.max(0.20,Math.min(3.2,0.25+2.2*rel));
      px=Math.min(70.0, Math.max(3.0+9.0*Math.sqrt(bright)+pxRad[i]*1.6, 4.0));
      if(isGlobe[i]) px=Math.min(90.0, Math.max(px, pxRad[i]*1.9));
    } else {
      if(isGlobe[i]) continue;
      const rel=Math.pow(inten[i]/refI,0.32);
      bright=Math.max(0.12,Math.min(2.0,rel*1.15));
      px=2.6+2.6*Math.sqrt(bright);
      /* a distant planet is a point of reflected sunlight, in its own colour */
    }
    const size=px*w/Math.max(pxScale,1e-9);
    glareData[g*8]=viewPos[i][0]; glareData[g*8+1]=viewPos[i][1]; glareData[g*8+2]=viewPos[i][2];
    glareData[g*8+3]=size; glareData[g*8+4]=bright;
    const sc=star?surf1[i]:rgb[i];
    glareData[g*8+5]=sc[0]; glareData[g*8+6]=sc[1]; glareData[g*8+7]=sc[2];
    g++;
    if(g>=MAXB) break;
  }
  if(g){
    gl.blendFunc(gl.SRC_ALPHA,gl.ONE);
    gl.useProgram(PGLARE);
    gl.bindBuffer(gl.ARRAY_BUFFER,glareBuf);
    gl.bufferData(gl.ARRAY_BUFFER,glareData,gl.DYNAMIC_DRAW);
    attr(PGLARE,'aQuad',quadBuf,2,0,0,0);
    attr(PGLARE,'aCenter',glareBuf,3,32,0,1);
    attr(PGLARE,'aSize',glareBuf,2,32,12,1);
    attr(PGLARE,'aColor',glareBuf,3,32,20,1);
    gl.uniformMatrix4fv(gl.getUniformLocation(PGLARE,'uProj'),false,proj);
    gl.uniform1f(gl.getUniformLocation(PGLARE,'uExposure'),glareExp);
    gl.drawArraysInstanced(gl.TRIANGLES,0,6,g);
  }
  drawLabels(viewPos,proj,viewRot);
  updateInfo(eye,tgt);
}

/* labels on a 2D overlay canvas */
const lab=document.createElement('canvas');
lab.style.cssText='position:fixed;inset:0;pointer-events:none';
document.body.appendChild(lab);
const lctx=lab.getContext('2d');
function drawLabels(viewPos,proj,viewRot){
  lctx.clearRect(0,0,lab.width,lab.height);
  lctx.font='11px ui-sans-serif, system-ui, sans-serif';
  if(showStarNames){
    lctx.fillStyle='rgba(150,175,225,.70)';
    for(const st of namedStars){
      const d=[viewRot[0]*st.dir[0]+viewRot[3]*st.dir[1]+viewRot[6]*st.dir[2],
               viewRot[1]*st.dir[0]+viewRot[4]*st.dir[1]+viewRot[7]*st.dir[2],
               viewRot[2]*st.dir[0]+viewRot[5]*st.dir[1]+viewRot[8]*st.dir[2]];
      const w=-d[2]; if(w<=0) continue;
      const cx=(proj[0]*d[0])/w, cy=(proj[5]*d[1])/w;
      if(Math.abs(cx)>1.0||Math.abs(cy)>1.0) continue;
      lctx.fillText(st.name,(cx*0.5+0.5)*W+6,(0.5-cy*0.5)*H+3);
    }
  }
  if(!showTags||NB>48) return;
  const placed=[];
  for(let b=0;b<NB;b++){
    const p=viewPos[b];
    const w=-p[2]; if(w<=0) continue;
    const cx=(proj[0]*p[0])/w, cy=(proj[5]*p[1])/w;
    if(Math.abs(cx)>1.05||Math.abs(cy)>1.05) continue;
    const x=(cx*0.5+0.5)*W, y=(0.5-cy*0.5)*H;
    const r=Math.max(4,(proj[5]*bodyRadius(b)/w)*H*0.5);
    let clash=false;
    for(const q of placed) if(Math.abs(q[0]-x)<62 && Math.abs(q[1]-y)<13){ clash=true; break; }
    if(clash) continue;
    placed.push([x,y]);
    lctx.fillStyle='rgba(210,225,255,.92)';
    lctx.fillText(D.names[b],x+Math.min(r,10)+5,y+4);
    if(r<22){
      lctx.strokeStyle='rgba(140,170,230,.35)';
      lctx.beginPath(); lctx.arc(x,y,r+3,0,6.283); lctx.stroke();
    }
  }
}

/* ------------------------------------------------------------------- ui */
function fmt(x){ const a=Math.abs(x);
  if(a!==0&&(a>=1e5||a<1e-3)) return x.toExponential(3);
  return x.toFixed(a>=100?1:3); }
const info=document.getElementById('info');
function updateInfo(eye,tgt){
  const d=V.len(V.sub(eye,tgt));
  info.innerHTML=
    '<div><span>time</span><b>'+fmt(D.times[frame])+' '+D.timeUnit+'</b></div>'+
    '<div><span>focus</span><b>'+D.names[focus]+'</b></div>'+
    '<div><span>camera</span><b>'+fmt(d)+' '+D.unit+'</b></div>'+
    '<div><span>size</span><b>'+(sizeScale<=0.001?'true scale':Math.round(sizeScale*100)+'% exaggerated')+'</b></div>'+
    '<div><span>exposure</span><b>'+((autoExp>=100||autoExp<0.05)?autoExp.toExponential(1):autoExp.toFixed(1))+'x auto</b></div>'+
    '<div><span>frame</span><b>'+(frame+1)+' / '+NF+'</b></div>';
}
function resize(){
  dpr=Math.min(window.devicePixelRatio||1,2);
  W=cv.clientWidth||window.innerWidth; H=cv.clientHeight||window.innerHeight;
  cv.width=Math.round(W*dpr); cv.height=Math.round(H*dpr);
  lab.width=W; lab.height=H; lab.style.width=W+'px'; lab.style.height=H+'px';
  draw();
}
addEventListener('resize',resize);
let drag=false,lx=0,ly=0;
cv.addEventListener('pointerdown',e=>{drag=true;lx=e.clientX;ly=e.clientY;
  cv.classList.add('drag'); cv.setPointerCapture(e.pointerId);});
cv.addEventListener('pointermove',e=>{ if(!drag) return;
  az-=(e.clientX-lx)*0.006; el+=(e.clientY-ly)*0.005;
  el=Math.max(-1.55,Math.min(1.55,el)); lx=e.clientX; ly=e.clientY; draw();});
addEventListener('pointerup',()=>{drag=false;cv.classList.remove('drag');});
cv.addEventListener('wheel',e=>{e.preventDefault();
  dist*=Math.exp(e.deltaY*0.0012);
  dist=Math.max(Math.max(bodyRadius(focus)*1.05,sceneR*1e-9),
                Math.min(sceneR*600,dist)); draw();},{passive:false});

const scrub=document.getElementById('scrub'), playBtn=document.getElementById('play');
scrub.max=NF-1;
scrub.addEventListener('input',()=>{frame=+scrub.value;playing=false;playBtn.textContent='Play';draw();});
playBtn.onclick=()=>{playing=!playing;playBtn.textContent=playing?'Pause':'Play';};
const fsel=document.getElementById('focus');
D.names.forEach((n,i)=>{const o=document.createElement('option');o.value=i;o.textContent=n;fsel.appendChild(o);});
fsel.value=focus;
fsel.onchange=()=>{ focus=+fsel.value;
  const a=sunlitAzimuth(focus,frame); if(a!==null) az=a;
  dist=Math.max(bodyRadius(focus)*4.2, sceneR*1e-4); draw(); };
const sizeIn=document.getElementById('size');
sizeIn.value=0;
sizeIn.oninput=()=>{ sizeScale=+sizeIn.value/100; draw(); };
document.getElementById('exp').oninput=e=>{exposure=+e.target.value/100;draw();};
document.getElementById('orbits').onchange=e=>{showOrbits=e.target.checked;draw();};
document.getElementById('tags').onchange=e=>{showTags=e.target.checked;draw();};
document.getElementById('stars').onchange=e=>{showStars=e.target.checked;draw();};
document.getElementById('figs').onchange=e=>{showFigures=showStarNames=e.target.checked;draw();};
document.getElementById('reset').onclick=()=>{az=D.az*Math.PI/180;el=D.el*Math.PI/180;
  focus=D.focus|0;fsel.value=focus;
  dist=Math.max(bodyRadius(focus)*4.2,sceneR*1e-4);draw();};
document.getElementById('wide').onclick=()=>{ dist=sceneR*3.2; draw(); };
addEventListener('keydown',e=>{
  if(e.code==='Space'){e.preventDefault();playBtn.click();}
  if(e.key==='ArrowRight'){playing=false;playBtn.textContent='Play';frame=Math.min(NF-1,frame+1);draw();}
  if(e.key==='ArrowLeft'){playing=false;playBtn.textContent='Play';frame=Math.max(0,frame-1);draw();}
});
document.querySelector('#hud h1').textContent=D.title;
document.querySelector('#hud p').textContent=
  (D.subtitle?D.subtitle+' · ':'')+NB+' bodies · '+NF+' frames · '+
  (SKY.n?SKY.n.toLocaleString()+' real stars to V='+SKY.limit+' · ':'')+
  'drag to orbit · wheel to zoom · space to pause';
if((D.credits||[]).length){
  const c=document.createElement('p');
  c.style.cssText='margin:6px 0 0;font-size:10px;color:#6b7ba0;line-height:1.4';
  c.textContent='maps: '+D.credits.join('; ');
  document.getElementById('hud').appendChild(c);
}

function applyHash(){
  const h=location.hash.replace('#','');
  if(!h) return;
  const q={}; h.split('&').forEach(kv=>{const [a,b]=kv.split('='); if(a) q[a]=b;});
  if(q.focus!==undefined){ const i=D.names.findIndex(n=>n.toLowerCase()===String(q.focus).toLowerCase());
    focus=(i>=0)?i:(+q.focus|0); focus=Math.max(0,Math.min(NB-1,focus));
    const a=sunlitAzimuth(focus,frame); if(a!==null) az=a;
    dist=Math.max(D.radii[focus]*4.2,sceneR*1e-4); }
  if(q.frame!==undefined) frame=Math.max(0,Math.min(NF-1,+q.frame|0));
  if(q.size!==undefined) { sizeScale=Math.max(0,Math.min(1,+q.size)); sizeIn.value=sizeScale*100; }
  if(q.dist!==undefined) dist=(+q.dist)*Math.max(bodyRadius(focus),sceneR*1e-9);
  if(q.wide!==undefined) dist=sceneR*(+q.wide||3.2);
  if(q.az!==undefined) az=(+q.az)*Math.PI/180;
  if(q.el!==undefined) el=(+q.el)*Math.PI/180;
  if(q.exposure!==undefined){ exposure=+q.exposure; document.getElementById('exp').value=exposure*100; }
  if(q.play==='0'){ playing=false; playBtn.textContent='Play'; }
  if(q.constellations!==undefined){ showFigures=showStarNames=(q.constellations!=='0');
    document.getElementById('figs').checked=showFigures; }
  if(q.stars!==undefined){ showStars=(q.stars!=='0');
    document.getElementById('stars').checked=showStars; }
  fsel.value=focus; scrub.value=frame;
}

let last=0;
function loop(ts){
  if(playing && ts-last>33){ last=ts; frame=(frame+1)%NF; scrub.value=frame; draw(); }
  requestAnimationFrame(loop);
}
if(!gl){ fail("This page needs WebGL2, which this browser did not provide."); }
else { initGL(); applyHash(); resize();
  if(ok){ requestAnimationFrame(loop); document.title=D.title+" — ready"; } }
</script></body></html>
"""
