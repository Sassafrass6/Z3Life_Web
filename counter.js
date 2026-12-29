'use strict';
// The site's visit count, from GoatCounter (goatcounter.com): counts this page view and shows the site's total, the
// number alone, in light text at the bottom of the page. Every page of the site loads this file, so the total is one
// count for the whole site. Needs the GoatCounter setting "Allow adding visitor counts on your website" turned on.
// With CODE empty nothing is counted or shown.
(function () {
  const CODE = 'sassafrass6';                        // the GoatCounter code: https://<CODE>.goatcounter.com
  if (!CODE) return;
  const s = document.createElement('script');
  s.async = true; s.src = 'https://gc.zgo.at/count.js';
  s.dataset.goatcounter = `https://${CODE}.goatcounter.com/count`;
  document.head.appendChild(s);
  const show = () => fetch(`https://${CODE}.goatcounter.com/counter/TOTAL.json`)
    .then(r => r.ok ? r.json() : null)
    .then(d => {
      if (!d || d.count == null) return;
      const el = document.createElement('div');
      el.id = 'visits';
      el.textContent = String(d.count).trim();
      el.style.cssText = 'position: relative; z-index: 1; text-align: center; font: 12px system-ui, sans-serif; color: #ffffff8c; padding: 18px 0 14px; font-variant-numeric: tabular-nums;';
      document.body.appendChild(el);
    })
    .catch(() => {});
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', show); else show();
})();
