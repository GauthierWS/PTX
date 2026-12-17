function roots(c) {
  c = c.slice(); while (c.length > 1 && Math.abs(c[c.length-1]) < 1e-14) c.pop();
  const n = c.length - 1; if (n < 1) return [];
  const an = c[n], a = c.map(x => x/an);
  let z = []; const R = 1 + Math.max(...a.slice(0, n).map(Math.abs));
  for (let k = 0; k < n; k++) z.push([R*Math.cos(2*Math.PI*k/n + 0.4), R*Math.sin(2*Math.PI*k/n + 0.4)]);
  const mul = (p,q) => [p[0]*q[0]-p[1]*q[1], p[0]*q[1]+p[1]*q[0]];
  const div = (p,q) => { const d = q[0]*q[0]+q[1]*q[1]; return [(p[0]*q[0]+p[1]*q[1])/d, (p[1]*q[0]-p[0]*q[1])/d]; };
  for (let it = 0; it < 600; it++) {
    let delta = 0;
    z = z.map((zi, i) => {
      let num = [1, 0];                       // évaluation de Horner
      num = [a[n], 0]; for (let k = n-1; k >= 0; k--) { num = mul(num, zi); num[0] += a[k]; }
      let den = [1, 0];
      z.forEach((zj, j) => { if (j !== i) den = mul(den, [zi[0]-zj[0], zi[1]-zj[1]]); });
      const q = div(num, den); delta = Math.max(delta, Math.hypot(q[0], q[1]));
      return [zi[0]-q[0], zi[1]-q[1]];
    });
    if (delta < 1e-12) break;
  }
  return z.map(r => [Math.abs(r[0]) < 1e-9 ? 0 : r[0], Math.abs(r[1]) < 1e-9 ? 0 : r[1]]);
}
function bisect(fn, lo, hi) { // fn change de signe entre lo et hi (log)
  let flo = fn(lo);
  for (let i = 0; i < 60; i++) { const mid = Math.sqrt(lo*hi), fm = fn(mid);
    if ((fm > 0) === (flo > 0)) { lo = mid; flo = fm; } else hi = mid; }
  return Math.sqrt(lo*hi);
}
function setupCanvas(cv) {
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight || 300;
  cv.width = w*dpr; cv.height = h*dpr; const ctx = cv.getContext("2d"); ctx.setTransform(dpr,0,0,dpr,0,0);
  return { ctx, w, h };
}
function plot(cv, o) {
  const { ctx, w, h } = setupCanvas(cv);
  const L = 52, R = 12, Tm = 10, B = 34, pw = w-L-R, ph = h-Tm-B;
  const X = v => L + (o.xlog ? (Math.log10(v)-Math.log10(o.xmin))/(Math.log10(o.xmax)-Math.log10(o.xmin)) : (v-o.xmin)/(o.xmax-o.xmin)) * pw;
  const Yp = v => Tm + (1 - (v-o.ymin)/(o.ymax-o.ymin)) * ph;
  ctx.clearRect(0,0,w,h); ctx.font = "11px system-ui, sans-serif";
  // grille
  ctx.strokeStyle = "#e6e9ee"; ctx.lineWidth = 1; ctx.fillStyle = "#5b6470";
  if (o.xlog) {
    for (let d = Math.floor(Math.log10(o.xmin)); d < Math.log10(o.xmax); d++)
      for (let m = 1; m < 10; m++) { const v = m*Math.pow(10,d); if (v < o.xmin || v > o.xmax) continue;
        ctx.strokeStyle = m === 1 ? "#cfd5dd" : "#eef0f3"; ctx.beginPath(); ctx.moveTo(X(v),Tm); ctx.lineTo(X(v),Tm+ph); ctx.stroke();
        if (m === 1) { ctx.textAlign = "center"; ctx.fillText(v >= 1 ? String(v) : v.toString(), X(v), Tm+ph+14); } }
    ctx.textAlign = "center"; ctx.fillText(String(o.xmax), X(o.xmax)-8, Tm+ph+14);
  } else {
    for (let v = o.xmin; v <= o.xmax + 1e-9; v += o.xstep) { ctx.strokeStyle = "#e6e9ee";
      ctx.beginPath(); ctx.moveTo(X(v),Tm); ctx.lineTo(X(v),Tm+ph); ctx.stroke();
      ctx.textAlign = "center"; ctx.fillText(+v.toFixed(2), X(v), Tm+ph+14); }
  }
  for (let v = Math.ceil(o.ymin/o.ystep)*o.ystep; v <= o.ymax + 1e-9; v += o.ystep) {
    ctx.strokeStyle = "#e6e9ee"; ctx.beginPath(); ctx.moveTo(L,Yp(v)); ctx.lineTo(L+pw,Yp(v)); ctx.stroke();
    ctx.textAlign = "right"; ctx.fillText(+v.toFixed(1), L-5, Yp(v)+4);
  }
  ctx.strokeStyle = "#9aa3ae"; ctx.strokeRect(L, Tm, pw, ph);
  ctx.textAlign = "center"; ctx.fillText(o.xlabel, L+pw/2, h-4);
  ctx.save(); ctx.translate(12, Tm+ph/2); ctx.rotate(-Math.PI/2); ctx.fillText(o.ylabel, 0, 0); ctx.restore();
  // repères
  ctx.save(); ctx.beginPath(); ctx.rect(L, Tm, pw, ph); ctx.clip();
  (o.hlines||[]).forEach(l => { ctx.strokeStyle = l.color; ctx.lineWidth = l.width||1.2; ctx.setLineDash(l.dash||[]);
    ctx.beginPath(); ctx.moveTo(L, Yp(l.y)); ctx.lineTo(L+pw, Yp(l.y)); ctx.stroke(); });
  (o.bands||[]).forEach(b => { ctx.fillStyle = b.color; ctx.fillRect(L, Yp(b.y2), pw, Yp(b.y1)-Yp(b.y2)); });
  (o.series||[]).forEach(s => { ctx.strokeStyle = s.color; ctx.lineWidth = s.width||2; ctx.setLineDash(s.dash||[]);
    ctx.beginPath(); let started = false;
    s.x.forEach((xv,i) => { const yv = s.y[i]; if (!isFinite(yv)) { started = false; return; }
      const px = X(xv), py = Yp(Math.max(o.ymin-1e3, Math.min(o.ymax+1e3, yv)));
      if (!started) { ctx.moveTo(px,py); started = true; } else ctx.lineTo(px,py); });
    ctx.stroke(); });
  ctx.setLineDash([]);
  (o.vlines||[]).forEach(l => { ctx.strokeStyle = l.color; ctx.lineWidth = 1.2; ctx.setLineDash([4,3]);
    ctx.beginPath(); ctx.moveTo(X(l.x), Yp(l.y1 ?? o.ymin)); ctx.lineTo(X(l.x), Yp(l.y2 ?? o.ymax)); ctx.stroke(); ctx.setLineDash([]);
    if (l.label) { ctx.fillStyle = l.color; ctx.textAlign = "left"; ctx.fillText(l.label, X(l.x)+4, Yp(l.ly ?? o.ymax) + 12); } });
  (o.arrows||[]).forEach(a => { ctx.strokeStyle = a.color; ctx.fillStyle = a.color; ctx.lineWidth = 2.2;
    const x = X(a.x), y1 = Yp(a.y1), y2 = Yp(a.y2); ctx.beginPath(); ctx.moveTo(x,y1); ctx.lineTo(x,y2); ctx.stroke();
    [[y1,y2],[y2,y1]].forEach(([p,q]) => { const s = q > p ? -1 : 1; ctx.beginPath(); ctx.moveTo(x, p);
      ctx.lineTo(x-4, p+s*7); ctx.lineTo(x+4, p+s*7); ctx.closePath(); ctx.fill(); });
    ctx.font = "bold 12px system-ui"; ctx.textAlign = "left";
    ctx.fillText(a.label, x+7, (y1+y2)/2+4); ctx.font = "11px system-ui"; });
  (o.texts||[]).forEach(t => { ctx.fillStyle = t.color; ctx.textAlign = t.align||"left"; ctx.font = t.font||"12px system-ui";
    ctx.fillText(t.s, X(t.x), Yp(t.y)); });
  ctx.restore();
}

