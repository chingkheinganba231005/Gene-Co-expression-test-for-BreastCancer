// Frame-exact capture of the Genesis app using a virtual clock (rAF, timers, performance.now).
// Usage: node record_app.js <outDir> <scenario>
const { chromium } = require('playwright');
const fs = require('fs'), path = require('path');
const SHIM = `(() => {
  let now = 0; const base = Date.now(); const rafs = new Map(); let rid = 0; const timers = new Map(); let tid = 0;
  performance.now = () => now; Date.now = () => base + now;
  window.requestAnimationFrame = cb => { rid++; rafs.set(rid, cb); return rid; };
  window.cancelAnimationFrame = id => rafs.delete(id);
  window.setTimeout = (cb, ms, ...a) => { tid++; timers.set(tid, { due: now + (+ms || 0), cb, a }); return tid; };
  window.clearTimeout = id => timers.delete(id);
  window.setInterval = (cb, ms, ...a) => { tid++; timers.set(tid, { due: now + Math.max(1, +ms || 0), cb, a, every: Math.max(1, +ms || 0) }); return tid; };
  window.clearInterval = id => timers.delete(id);
  window.__step = ms => {
    const target = now + ms;
    for (let guard = 0; guard < 10000; guard++) {
      let nx = null, nid = null;
      for (const [id, t] of timers) if (t.due <= target && (!nx || t.due < nx.due)) { nx = t; nid = id; }
      if (!nx) break;
      now = Math.max(now, nx.due);
      if (nx.every) nx.due += nx.every; else timers.delete(nid);
      try { typeof nx.cb === 'function' ? nx.cb(...nx.a) : (0, eval)(nx.cb); } catch (e) { console.error(e); }
    }
    now = target;
    const cbs = [...rafs.values()]; rafs.clear();
    for (const cb of cbs) { try { cb(now); } catch (e) { console.error(e); } }
  };
})();`;
const CURSOR = `(() => {
  const d = document.createElement('div'); d.id = '__cur';
  d.style.cssText = 'position:fixed;left:0;top:0;width:28px;height:28px;z-index:2147483647;pointer-events:none;will-change:transform';
  d.innerHTML = '<svg width="28" height="28" viewBox="0 0 28 28"><path d="M5 3 L5 22 L10 17.5 L13.5 25 L17 23.5 L13.6 16.2 L20 16.2 Z" fill="#fff" stroke="#000" stroke-width="1.6" stroke-linejoin="round"/></svg>';
  const r = document.createElement('div'); r.id = '__rip';
  r.style.cssText = 'position:fixed;left:0;top:0;width:60px;height:60px;margin:-30px 0 0 -30px;border-radius:50%;border:3px solid rgba(90,200,250,.9);z-index:2147483646;pointer-events:none;opacity:0';
  document.body.append(r, d);
  window.__cur = (x, y, rip) => { d.style.transform = 'translate(' + (x - 5) + 'px,' + (y - 3) + 'px)';
    if (rip != null) { r.style.left = x + 'px'; r.style.top = y + 'px'; r.style.opacity = String(1 - rip); r.style.transform = 'scale(' + (0.3 + rip) + ')'; } else r.style.opacity = '0'; };
})();`;
(async () => {
  const [out, scenario] = process.argv.slice(2);
  fs.mkdirSync(out, { recursive: true });
  const b = await chromium.launch({ args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] });
  const p = await b.newPage({ viewport: { width: 1280, height: 800 }, colorScheme: 'dark', deviceScaleFactor: 1.5 });
  await p.addInitScript(SHIM);
  const tick = async (n = 1) => { for (let i = 0; i < n; i++) { await p.evaluate(() => window.__step(1000 / 30)); await new Promise(r => setTimeout(r, 4)); } };
  await p.goto('http://localhost:8765/desktop/');
  for (let i = 0; i < 80; i++) { await p.evaluate(() => window.__step(1000 / 30)); await new Promise(r => setTimeout(r, 25)); }
  await p.evaluate(CURSOR);
  let f = 0, cx = 980, cy = 640, rip = null;
  const shot = async () => { await p.evaluate(([x, y, r]) => window.__cur(x, y, r), [cx, cy, rip]);
    await p.screenshot({ path: path.join(out, String(f++).padStart(4, '0') + '.png') }); };
  const hold = async n => { for (let i = 0; i < n; i++) { await tick(); if (rip != null) { rip += 0.08; if (rip >= 1) rip = null; } await shot(); } };
  const ease = x => x < .5 ? 4 * x * x * x : 1 - Math.pow(-2 * x + 2, 3) / 2;
  const move = async (x, y, n, drag = false) => { const x0 = cx, y0 = cy;
    for (let i = 1; i <= n; i++) { const k = ease(i / n); cx = x0 + (x - x0) * k; cy = y0 + (y - y0) * k; if (drag) await p.mouse.move(cx, cy); await tick(); await shot(); } };
  const center = async loc => { const bb = await loc.boundingBox(); return [bb.x + bb.width / 2, bb.y + bb.height / 2]; };
  const click = async () => { await p.mouse.click(cx, cy); rip = 0; for (let i = 0; i < 6; i++) { await p.evaluate(() => window.__step(5)); await new Promise(r => setTimeout(r, 15)); } };
  const scrollTo = async (y1, n) => { const y0 = await p.evaluate(() => document.querySelector('.view').scrollTop);
    for (let i = 1; i <= n; i++) { const y = y0 + (y1 - y0) * ease(i / n); await p.evaluate(y => { document.querySelector('.view').scrollTop = y; }, y); await tick(); await shot(); } };

  await hold(12);
  await move(...await center(p.getByText('Try a Sample')), 18); await click(); await hold(14);
  const demo = scenario === 'withheld' ? 'Withheld example · RNA-seq counts' : 'TNBC · RNA-seq counts';
  await move(...await center(p.getByText(demo)), 16); await click(); await hold(22);
  await move(...await center(p.getByRole('button', { name: 'Analyse' }).last()), 18); await click();
  if (scenario === 'withheld') { await hold(20); await move(1150, 700, 20); await hold(50); }
  else {
    await hold(20); await move(1150, 700, 20); await hold(40);
    await scrollTo(330, 36); await hold(40);
    await scrollTo(0, 1); await move(...await center(p.getByText('Modules', { exact: true })), 18); await click(); await hold(24);
    await move(470, 560, 14); await p.mouse.move(cx, cy); await p.mouse.down(); await move(720, 520, 40, true); await p.mouse.up(); await hold(36);
    await move(...await center(p.getByText('Markers', { exact: true })), 16); await click(); await hold(40);
  }
  console.log('frames', f);
  await b.close();
})();
