// Screenshots of Lineage with the synthetic demo genome, for the README.
//
//   PLAYWRIGHT=<path to playwright package> [CHROME=<browser binary>] [LANG_UI=en|ru] \
//     node scripts/screenshots.cjs http://127.0.0.1:8197/ examples/demo-genome.csv.gz docs/screenshots
const { chromium } = require(process.env.PLAYWRIGHT || "playwright");
const [, , url, demo, out] = process.argv;
const errors = [];
const lang = process.env.LANG_UI || "en";

async function open(browser, opts) {
  const page = await browser.newPage(opts);
  page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(url);
  await page.click(`[data-lang="${lang}"]`);
  await page.selectOption("#theme", opts.theme);
  return page;
}

async function load(page) {
  await page.setInputFiles("#file", demo);
  await page.waitForSelector("#results:not([hidden])", { timeout: 120000 });
  await page.waitForSelector("#traits-card:not([hidden])", { timeout: 120000 });
  await page.waitForTimeout(1500);
}

(async () => {
  const browser = await chromium.launch(process.env.CHROME ? { executablePath: process.env.CHROME } : {});
  const desk = { viewport: { width: 1200, height: 900 }, deviceScaleFactor: 2, theme: "light" };

  let page = await open(browser, desk);
  await page.waitForTimeout(500);
  await page.screenshot({ path: `${out}/01-upload.png` });
  await load(page);
  const cards = page.locator("#results > section.card");
  await cards.nth(0).screenshot({ path: `${out}/02-summary.png` });
  await cards.nth(1).screenshot({ path: `${out}/03-map.png` });
  await cards.nth(2).screenshot({ path: `${out}/04-shares.png` });
  await page.locator("#ancient-card").screenshot({ path: `${out}/05-ancient.png` });
  await page.locator("#paint-card").screenshot({ path: `${out}/06-painting.png` });
  await page.locator("#nea-card").screenshot({ path: `${out}/07-neanderthal.png` });
  await page.locator("#scores-card").screenshot({ path: `${out}/08-tendencies.png` });
  await page.click("#pgx-show");
  await page.waitForTimeout(500);
  await page.locator("#pgx-card").screenshot({ path: `${out}/09-medicines.png` });
  await page.locator("#traits-card").screenshot({ path: `${out}/10-traits.png` });
  await page.close();

  page = await open(browser, { ...desk, theme: "dark", colorScheme: "dark" });
  await load(page);
  await page.locator("#results > section.card").nth(1).screenshot({ path: `${out}/11-map-dark.png` });
  await page.close();

  page = await open(browser, { viewport: { width: 390, height: 844 }, deviceScaleFactor: 2, theme: "light", isMobile: true });
  await load(page);
  await page.locator("#results > section.card").nth(1).scrollIntoViewIfNeeded();
  await page.evaluate(() => window.scrollBy(0, document.querySelectorAll("#results > section.card")[1].getBoundingClientRect().top - 8));
  await page.waitForTimeout(500);
  await page.screenshot({ path: `${out}/12-mobile.png` });
  await page.close();
  await browser.close();
  console.log(errors.length ? errors : "done, no page errors");
})();
