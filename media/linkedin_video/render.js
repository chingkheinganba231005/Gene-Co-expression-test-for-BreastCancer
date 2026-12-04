// Usage: node render.js stills t1,t2,...   |   node render.js video out.mp4
const { chromium } = require('playwright');
const { spawn } = require('child_process');
const path = require('path'), fs = require('fs');
(async () => {
  const [mode, arg] = process.argv.slice(2);
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1080, height: 1080 } });
  await page.route('http://video.local/**', r => { const f = path.join(__dirname, new URL(r.request().url()).pathname);
    r.fulfill({ body: fs.readFileSync(f), contentType: f.endsWith('.html') ? 'text/html' : 'image/jpeg' }); });
  await page.goto('http://video.local/video.html');
  await page.evaluate(() => window.ready);
  const grab = async t => Buffer.from((await page.evaluate(t => { drawFrame(t); return document.getElementById('c').toDataURL('image/png').split(',')[1]; }, t)), 'base64');
  if (mode === 'stills') {
    fs.mkdirSync(path.join(__dirname, 'stills'), { recursive: true });
    for (const t of arg.split(',').map(Number)) fs.writeFileSync(path.join(__dirname, 'stills', `t${t.toFixed(1)}.png`), await grab(t));
  } else {
    const fps = 30, dur = await page.evaluate(() => DURATION), n = Math.round(dur * fps);
    const ff = spawn('ffmpeg', ['-y', '-loglevel', 'error', '-f', 'image2pipe', '-framerate', String(fps), '-c:v', 'png', '-i', '-',
      '-c:v', 'libx264', '-preset', 'slow', '-crf', '18', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', arg], { stdio: ['pipe', 'inherit', 'inherit'] });
    for (let i = 0; i < n; i++) { const b = await grab(i / fps); if (!ff.stdin.write(b)) await new Promise(r => ff.stdin.once('drain', r)); if (i % 300 === 0) console.log('frame', i, '/', n); }
    ff.stdin.end(); await new Promise(r => ff.on('close', r));
  }
  await browser.close();
})();
