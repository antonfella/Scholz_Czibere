"""Laufrad als eigenstaendige HTML-Datei mit WebGL.

Wozu
----
Die raeumliche Ansicht der Oberflaeche benutzt mplot3d, und das hat **keinen
Tiefenpuffer**: Flaechen werden nur nach ihrer mittleren Tiefe sortiert, nicht
je Bildpunkt. Bei einer Nabe von 0,72 m Radius verdeckt die Nabe deshalb die
Schaufeln vollstaendig, obwohl diese davor liegen -- man muss sie ausblenden,
um ueberhaupt etwas zu sehen (`PROJEKTSTAND.md`, Fallstrick 7).

WebGL loest das an der Wurzel: echter Tiefenpuffer je Bildpunkt. Nabe und
Kranz duerfen stehen bleiben, die Schaufeln bleiben sichtbar, und Drehen und
Zoomen laufen fluessig.

Eigenstaendigkeit
-----------------
Die erzeugte Datei haengt an **nichts**: keine Bibliothek, kein CDN, kein
Server. Shader, Matrixrechnung und Maussteuerung stehen darin. Damit laesst sie
sich weitergeben, offline oeffnen und archivieren -- was fuer eine
Auslegungsdokumentation der eigentliche Punkt ist.

Die Geometrie wird als Base64-kodierte Float32-Bloecke eingebettet; **eine**
Schaufel wird uebertragen und im Vertex-Shader B-mal um die Achse gedreht.
"""

from __future__ import annotations

import base64
import os

import numpy as np

__all__ = ["als_html"]


def _netz(x: np.ndarray, y: np.ndarray, z: np.ndarray, umlaufsinn: bool = False):
    """Strukturiertes (n, m)-Gitter in Dreiecke mit gemittelten Normalen."""
    n, m = x.shape
    pos = np.stack([x, y, z], axis=-1).reshape(-1, 3)

    i, j = np.mgrid[0:n - 1, 0:m - 1]
    a = (i * m + j).ravel()
    b = (i * m + j + 1).ravel()
    c = ((i + 1) * m + j).ravel()
    d = ((i + 1) * m + j + 1).ravel()
    if umlaufsinn:
        tri = np.concatenate([np.stack([a, c, b], 1), np.stack([b, c, d], 1)])
    else:
        tri = np.concatenate([np.stack([a, b, c], 1), np.stack([b, d, c], 1)])

    # Vertexnormalen als Mittel der angrenzenden Flaechennormalen
    nrm = np.zeros_like(pos)
    p0, p1, p2 = pos[tri[:, 0]], pos[tri[:, 1]], pos[tri[:, 2]]
    fn = np.cross(p1 - p0, p2 - p0)
    for k in range(3):
        np.add.at(nrm, tri[:, k], fn)
    laenge = np.linalg.norm(nrm, axis=1, keepdims=True)
    nrm = np.divide(nrm, np.maximum(laenge, 1e-30))
    return pos.astype(np.float32), nrm.astype(np.float32), tri.astype(np.uint32)


def _rotationsflaeche(r: np.ndarray, z: np.ndarray, n_umfang: int = 64,
                      n_meridian: int = 40, nach_innen: bool = False):
    """Nabe oder Kranz aus einer Meridianlinie.

    Die Meridianlinie wird auf ``n_meridian`` Punkte ausgeduennt: Nabe und Kranz
    sind glatte Rotationsflaechen, fuer die die volle Gitteraufloesung nichts
    beitraegt -- sie treibt nur die Dateigroesse. Mit dem Rechengitter (151
    Punkten) waeren es 28 500 Dreiecke je Flaeche und 2 MB Datei; so sind es
    rund 5 000 und ein Viertel davon.
    """
    r = np.asarray(r, float)
    z = np.asarray(z, float)
    if r.size > n_meridian:
        i = np.linspace(0, r.size - 1, n_meridian)
        k = np.arange(r.size, dtype=float)
        r, z = np.interp(i, k, r), np.interp(i, k, z)
    ph = np.linspace(0.0, 2.0 * np.pi, n_umfang)
    R, P = np.meshgrid(r, ph, indexing="ij")
    Z, _ = np.meshgrid(z, ph, indexing="ij")
    return _netz(R * np.cos(P), R * np.sin(P), Z, umlaufsinn=nach_innen)


def _b64(a: np.ndarray) -> str:
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode("ascii")


def _teil(name: str, pos, nrm, tri, farbe, drehen: bool) -> dict:
    return {"name": name, "pos": _b64(pos), "nrm": _b64(nrm), "idx": _b64(tri),
            "n": int(tri.size), "farbe": farbe, "drehen": bool(drehen)}


def als_html(ergebnis, pfad: str, schaufelflaechen_fn=None,
             ausduennen: int = 1, hinweis: str = "") -> str:
    """Laufrad als eigenstaendige HTML-Datei schreiben. Gibt den Pfad zurueck.

    ``schaufelflaechen_fn`` ist :func:`kern.schaufelflaechen`; als Argument
    uebergeben, damit dieses Modul nicht von `kern` abhaengt und einzeln
    pruefbar bleibt.
    """
    if schaufelflaechen_fn is None:
        from kern import schaufelflaechen as schaufelflaechen_fn

    e = ergebnis
    bl = schaufelflaechen_fn(e)
    s = max(1, int(ausduennen))
    r, z = bl.r[::s], bl.z[::s]
    tp, ts = bl.theta_pressure[::s], bl.theta_suction[::s]

    teile = []
    # Druck- und Saugseite. Der Umlaufsinn wird bei den beiden Seiten
    # gegenlaeufig gesetzt, damit die Normalen jeweils nach aussen zeigen.
    for th, farbe, dreh in ((tp, [0.18, 0.36, 0.70], False),
                            (ts, [0.30, 0.52, 0.85], True)):
        teile.append(_teil("blade", *_netz(r * np.cos(th), r * np.sin(th), z,
                                           umlaufsinn=dreh), farbe, True))
    # Vorder- und Hinterkante als schmales Band schliessen
    for i in (0, -1):
        rr = np.stack([r[i], r[i]])
        zz = np.stack([z[i], z[i]])
        th = np.stack([tp[i], ts[i]])
        teile.append(_teil("edge", *_netz(rr * np.cos(th), rr * np.sin(th), zz),
                           [0.14, 0.28, 0.56], True))

    m = e.mesh
    teile.append(_teil("hub", *_rotationsflaeche(m.r[:, 0], m.z[:, 0],
                                                 nach_innen=False),
                       [0.62, 0.62, 0.58], False))
    teile.append(_teil("shroud", *_rotationsflaeche(m.r[:, -1], m.z[:, -1],
                                                    nach_innen=True),
                       [0.55, 0.58, 0.62], False))

    bp = e.bp
    mitte = [0.0, 0.0, float(0.5 * (m.z[e.le].mean() + m.z[e.te].mean()))]
    spanne = float(max(2.0 * m.r.max(), m.z[e.te].max() - m.z[e.le].min()))
    kopf = ("D_a %.0f mm · %d Schaufeln · n %.0f min⁻¹ · H %.1f m · Q %.1f m³/s"
            % (1000 * bp.d_a, bp.b, bp.n_rpm, bp.h, bp.q))

    html = _VORLAGE
    html = html.replace("/*TEILE*/", _json(teile))
    html = html.replace("/*B*/", str(int(bp.b)))
    html = html.replace("/*MITTE*/", "[%r,%r,%r]" % tuple(mitte))
    html = html.replace("/*SPANNE*/", repr(spanne))
    html = html.replace("<!--KOPF-->", kopf)
    html = html.replace("<!--HINWEIS-->",
                        ('<div id="warn">%s</div>' % hinweis) if hinweis else "")

    os.makedirs(os.path.dirname(os.path.abspath(pfad)) or ".", exist_ok=True)
    with open(pfad, "w", encoding="utf-8") as f:
        f.write(html)
    return pfad


def _json(teile) -> str:
    import json
    return json.dumps(teile)


_VORLAGE = r"""<!doctype html>
<html lang="de"><head><meta charset="utf-8">
<title>Laufrad — räumliche Ansicht</title>
<style>
  :root { --ink:#1a1a19; --ink2:#55554e; --line:#e6e6e0; --bg:#fcfcfb; }
  * { box-sizing:border-box; }
  html,body { margin:0; height:100%; background:var(--bg); color:var(--ink);
              font:14px/1.5 "Segoe UI",system-ui,sans-serif; }
  #kopf { position:absolute; top:0; left:0; right:0; padding:10px 14px;
          display:flex; gap:18px; align-items:baseline; flex-wrap:wrap;
          border-bottom:1px solid var(--line); background:rgba(252,252,251,.92); }
  #kopf b { font-size:15px; }
  #kopf span { color:var(--ink2); font-size:12.5px; }
  #werkzeug { position:absolute; top:50px; left:14px; display:flex; gap:14px;
              flex-wrap:wrap; align-items:center; font-size:12.5px; color:var(--ink2); }
  label { display:flex; gap:5px; align-items:center; cursor:pointer; user-select:none; }
  button { font:inherit; font-size:12.5px; padding:2px 9px; cursor:pointer;
           border:1px solid var(--line); background:#fff; border-radius:3px; color:var(--ink2); }
  button:hover { border-color:#c9c9c2; }
  canvas { display:block; width:100%; height:100%; }
  #hilfe { position:absolute; bottom:10px; left:14px; color:var(--ink2); font-size:12px; }
  #warn { position:absolute; top:44px; right:14px; max-width:min(46ch,50vw);
          padding:8px 11px; border-left:3px solid #c8532a; background:#fdf3ef;
          color:#7a3419; font-size:12.5px; border-radius:2px; z-index:2; }
</style></head><body>
<div id="kopf"><b>Laufrad — räumliche Ansicht</b><span><!--KOPF--></span></div>
<!--HINWEIS-->
<div id="werkzeug">
  <label><input type="checkbox" id="cAlle" checked> alle Schaufeln</label>
  <label><input type="checkbox" id="cNabe" checked> Nabe</label>
  <label><input type="checkbox" id="cKranz"> Kranz</label>
  <button id="bReset">Ansicht zurücksetzen</button>
</div>
<canvas id="c"></canvas>
<div id="hilfe">ziehen = drehen · Rad = zoomen · rechte Taste oder Umschalt+ziehen = verschieben</div>
<script>
"use strict";
const TEILE = /*TEILE*/, NB = /*B*/, MITTE = /*MITTE*/, SPANNE = /*SPANNE*/;

function entpacke(s, Typ){ const b=atob(s), u=new Uint8Array(b.length);
  for(let i=0;i<b.length;i++) u[i]=b.charCodeAt(i); return new Typ(u.buffer); }

const cv = document.getElementById("c");
const gl = cv.getContext("webgl", {antialias:true, depth:true});
if(!gl){ document.body.innerHTML =
  "<p style='padding:20px'>WebGL steht in diesem Browser nicht zur Verfügung.</p>"; }

const VS = `
attribute vec3 aPos; attribute vec3 aNrm;
uniform mat4 uProj, uView; uniform float uWinkel; uniform bool uDrehen;
varying vec3 vN, vP;
void main(){
  vec3 p = aPos, n = aNrm;
  if(uDrehen){ float c=cos(uWinkel), s=sin(uWinkel);
    p = vec3(c*aPos.x - s*aPos.y, s*aPos.x + c*aPos.y, aPos.z);
    n = vec3(c*aNrm.x - s*aNrm.y, s*aNrm.x + c*aNrm.y, aNrm.z); }
  vN = n; vP = p;
  gl_Position = uProj * uView * vec4(p,1.0);
}`;
const FS = `
precision mediump float;
uniform vec3 uFarbe; uniform float uAlpha;
varying vec3 vN, vP;
void main(){
  vec3 n = normalize(vN);
  // zwei Lichter, damit auch abgewandte Flaechen Struktur zeigen
  float d1 = max(dot(n, normalize(vec3(0.4,0.7,0.6))), 0.0);
  float d2 = max(dot(n, normalize(vec3(-0.5,-0.3,-0.7))), 0.0);
  vec3 col = uFarbe * (0.34 + 0.62*d1 + 0.22*d2);
  gl_FragColor = vec4(col, uAlpha);
}`;
function shader(t,q){ const s=gl.createShader(t); gl.shaderSource(s,q); gl.compileShader(s);
  if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); return s; }
const prog = gl.createProgram();
gl.attachShader(prog, shader(gl.VERTEX_SHADER,VS));
gl.attachShader(prog, shader(gl.FRAGMENT_SHADER,FS));
gl.linkProgram(prog); gl.useProgram(prog);
const A = {pos:gl.getAttribLocation(prog,"aPos"), nrm:gl.getAttribLocation(prog,"aNrm")};
const U = {}; ["uProj","uView","uWinkel","uDrehen","uFarbe","uAlpha"]
  .forEach(k=>U[k]=gl.getUniformLocation(prog,k));

const teile = TEILE.map(t=>{
  const pos=entpacke(t.pos,Float32Array), nrm=entpacke(t.nrm,Float32Array),
        idx=entpacke(t.idx,Uint32Array);
  const bp=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,bp);
  gl.bufferData(gl.ARRAY_BUFFER,pos,gl.STATIC_DRAW);
  const bn=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,bn);
  gl.bufferData(gl.ARRAY_BUFFER,nrm,gl.STATIC_DRAW);
  // WebGL1 kann 32-Bit-Indizes nur mit Erweiterung -> auf 16 Bit stueckeln,
  // falls noetig. Einfacher: Indizes aufloesen und ohne Elementpuffer zeichnen.
  const flach=new Float32Array(idx.length*3), flachN=new Float32Array(idx.length*3);
  for(let i=0;i<idx.length;i++){ const k=idx[i]*3;
    flach[i*3]=pos[k]; flach[i*3+1]=pos[k+1]; flach[i*3+2]=pos[k+2];
    flachN[i*3]=nrm[k]; flachN[i*3+1]=nrm[k+1]; flachN[i*3+2]=nrm[k+2]; }
  const fb=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,fb);
  gl.bufferData(gl.ARRAY_BUFFER,flach,gl.STATIC_DRAW);
  const fnb=gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER,fnb);
  gl.bufferData(gl.ARRAY_BUFFER,flachN,gl.STATIC_DRAW);
  return {name:t.name, farbe:t.farbe, drehen:t.drehen, bp:fb, bn:fnb, n:idx.length};
});

let rotX=-1.15, rotZ=0.6, dist=SPANNE*1.9, panX=0, panY=0;
const START={rotX,rotZ,dist,panX,panY};

function mul(a,b){ const o=new Float32Array(16);
  for(let i=0;i<4;i++) for(let j=0;j<4;j++){ let s=0;
    for(let k=0;k<4;k++) s+=a[k*4+j]*b[i*4+k]; o[i*4+j]=s; } return o; }
function proj(f,ar,zn,zf){ const t=1/Math.tan(f/2);
  return new Float32Array([t/ar,0,0,0, 0,t,0,0, 0,0,(zf+zn)/(zn-zf),-1, 0,0,2*zf*zn/(zn-zf),0]); }
function sicht(){
  const cx=Math.cos(rotX), sx=Math.sin(rotX), cz=Math.cos(rotZ), sz=Math.sin(rotZ);
  const rz=new Float32Array([cz,sz,0,0, -sz,cz,0,0, 0,0,1,0, 0,0,0,1]);
  const rx=new Float32Array([1,0,0,0, 0,cx,sx,0, 0,-sx,cx,0, 0,0,0,1]);
  const tr=new Float32Array([1,0,0,0, 0,1,0,0, 0,0,1,0, -MITTE[0],-MITTE[1],-MITTE[2],1]);
  const ka=new Float32Array([1,0,0,0, 0,1,0,0, 0,0,1,0, panX,panY,-dist,1]);
  return mul(ka, mul(rx, mul(rz, tr)));
}

function zeichne(){
  const w=cv.clientWidth, h=cv.clientHeight, dpr=Math.min(window.devicePixelRatio||1,2);
  if(cv.width!==w*dpr||cv.height!==h*dpr){ cv.width=w*dpr; cv.height=h*dpr; }
  gl.viewport(0,0,cv.width,cv.height);
  gl.clearColor(0.988,0.988,0.984,1); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  gl.enable(gl.DEPTH_TEST); gl.enable(gl.CULL_FACE); gl.cullFace(gl.BACK);
  gl.uniformMatrix4fv(U.uProj,false,proj(0.85, w/Math.max(h,1), SPANNE*0.02, SPANNE*12));
  gl.uniformMatrix4fv(U.uView,false,sicht());

  const alle=document.getElementById("cAlle").checked;
  const zeig={hub:document.getElementById("cNabe").checked,
              shroud:document.getElementById("cKranz").checked};
  // undurchsichtige Teile zuerst, durchscheinende danach
  for(const durchsichtig of [false,true]){
    for(const t of teile){
      if(t.name in zeig && !zeig[t.name]) continue;
      const a = (t.name==="shroud") ? 0.28 : 1.0;
      if((a<1) !== durchsichtig) continue;
      if(durchsichtig){ gl.enable(gl.BLEND); gl.depthMask(false);
        gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA); gl.disable(gl.CULL_FACE); }
      else { gl.disable(gl.BLEND); gl.depthMask(true); gl.enable(gl.CULL_FACE); }
      gl.uniform3fv(U.uFarbe,t.farbe); gl.uniform1f(U.uAlpha,a);
      gl.bindBuffer(gl.ARRAY_BUFFER,t.bp); gl.enableVertexAttribArray(A.pos);
      gl.vertexAttribPointer(A.pos,3,gl.FLOAT,false,0,0);
      gl.bindBuffer(gl.ARRAY_BUFFER,t.bn); gl.enableVertexAttribArray(A.nrm);
      gl.vertexAttribPointer(A.nrm,3,gl.FLOAT,false,0,0);
      const anzahl = t.drehen ? (alle?NB:1) : 1;
      for(let k=0;k<anzahl;k++){
        gl.uniform1f(U.uWinkel, t.drehen ? 2*Math.PI*k/NB : 0);
        gl.uniform1i(U.uDrehen, t.drehen?1:0);
        gl.drawArrays(gl.TRIANGLES,0,t.n);
      }
    }
  }
  gl.depthMask(true);
}

let zieht=false, schwenkt=false, mx=0, my=0;
cv.addEventListener("mousedown",e=>{ zieht=true; schwenkt=(e.button===2||e.shiftKey);
  mx=e.clientX; my=e.clientY; });
window.addEventListener("mouseup",()=>zieht=false);
window.addEventListener("mousemove",e=>{ if(!zieht) return;
  const dx=e.clientX-mx, dy=e.clientY-my; mx=e.clientX; my=e.clientY;
  if(schwenkt){ panX+=dx*dist*0.0016; panY-=dy*dist*0.0016; }
  else { rotZ+=dx*0.008; rotX+=dy*0.008;
         rotX=Math.max(-Math.PI, Math.min(0.2, rotX)); }
  zeichne(); });
cv.addEventListener("contextmenu",e=>e.preventDefault());
cv.addEventListener("wheel",e=>{ e.preventDefault();
  dist*=Math.exp(e.deltaY*0.0012);
  dist=Math.max(SPANNE*0.25, Math.min(SPANNE*8, dist)); zeichne(); },{passive:false});
["cAlle","cNabe","cKranz"].forEach(id=>
  document.getElementById(id).addEventListener("change",zeichne));
document.getElementById("bReset").addEventListener("click",()=>{
  rotX=START.rotX; rotZ=START.rotZ; dist=START.dist; panX=START.panX; panY=START.panY; zeichne(); });
window.addEventListener("resize",zeichne);
zeichne();
</script></body></html>
"""
