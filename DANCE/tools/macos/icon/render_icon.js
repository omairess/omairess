const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  for (const s of [16, 32, 64, 128, 256, 512, 1024]) {
    const p = await b.newPage({ viewport: { width: s, height: s }, deviceScaleFactor: 1 });
    await p.goto('file://' + process.argv[2]);
    await p.evaluate((s) => { const e = document.getElementById('i'); e.setAttribute('width', s); e.setAttribute('height', s); }, s);
    await p.screenshot({ path: process.argv[3] + '/icon_' + s + '.png', omitBackground: true, clip: { x: 0, y: 0, width: s, height: s } });
    await p.close();
  }
  await b.close();
})();
