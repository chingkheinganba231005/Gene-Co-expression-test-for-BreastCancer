// Usage: node render2.js stills t1,t2,...  |  node render2.js video out.mp4 [start end]
const { chromium } = require('playwright');
const { spawn } = require('child_process');
const path = require('path'), fs = require('fs');
const ROOT = __dirname, THREE_DIR = path.join(ROOT, '../../app/node_modules/three');
const TYPES = { '.html': 'text/html', '.js': 'text/javascript', '.json': 'application/json', '.png': 'image/png', '.jpg': 'image/jpeg' };
(async () => {
  const [mode, arg, s0, s1] = process.argv.slice(2);
  const browser = await chromium.launch({ args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] });
  const page = await browser.newPage({ viewport: { width: 1080, height: 1080 } });
  page.on('console', m => { if (m.type() === 'error') console.log('console:', m.text()); });
  page.on('pageerror', e => console.log('pageerror:', e.message));
  await page.route('http://video.local/**', r => { const u = new URL(r.request().url()).pathname;
    const f = u.startsWith('/three/') ? path.join(THREE_DIR, u.slice(7)) : u === '/network.json' ? path.join(ROOT, '../../app/public/bundle/network.json') : path.join(ROOT, u);
    r.fulfill({ body: fs.readFileSync(f), contentType: TYPES[path.extname(f)] || 'application/octet-stream' }); });
  await page.goto('http://video.local/video.html');
  await page.waitForFunction(() => window.isLoaded === true, null, { timeout: 60000 });
  await page.evaluate(() => window.ready);
  const grab = async t => Buffer.from(await page.evaluate(async t => { await drawFrame(t); return document.getElementById('out').toDataURL('image/png').split(',')[1]; }, t), 'base64');
  if (mode === 'stills') {
    fs.mkdirSync(path.join(ROOT, 'stills'), { recursive: true });
    for (const t of arg.split(',').map(Number)) fs.writeFileSync(path.join(ROOT, 'stills', `t${t.toFixed(1)}.png`), await grab(t));
  } else {
    const fps = 30, dur = await page.evaluate(() => DURATION);
    const a = s0 ? Math.round(+s0 * fps) : 0, b = s1 ? Math.round(+s1 * fps) : Math.round(dur * fps);
    const ff = spawn('ffmpeg', ['-y', '-loglevel', 'error', '-f', 'image2pipe', '-framerate', String(fps), '-c:v', 'png', '-i', '-',
      '-c:v', 'libx264', '-preset', 'medium', '-crf', '17', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', arg], { stdio: ['pipe', 'inherit', 'inherit'] });
    for (let i = a; i < b; i++) { const buf = await grab(i / fps); if (!ff.stdin.write(buf)) await new Promise(r => ff.stdin.once('drain', r)); if (i % 300 === 0) console.log('frame', i, '/', b); }
    ff.stdin.end(); await new Promise(r => ff.on('close', r));
  }
  await browser.close();
})();
