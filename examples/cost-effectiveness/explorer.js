// Interactive price explorer for the cost-effectiveness example. It receives
// the yearly person-years and events counted by the R model (averaged over
// simulations) and applies prices to them in the browser. Nothing here
// simulates anything: the arithmetic is the same as in model.R.

import {el, svg, fill} from "../../brand/js/brand.js";

const CSS = `
.cea-explorer { border: 1px solid var(--border); border-radius: 10px; background: var(--surface);
  box-shadow: var(--shadow); padding: 1.1rem 1.25rem; margin: 1rem 0; color: var(--ink); }
.cea-controls { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: .7rem 1.6rem; }
.cea-slider { display: grid; grid-template-columns: 1fr auto; font-size: .9rem; color: var(--ink-2); }
.cea-slider output { font-weight: 700; color: var(--ink); font-variant-numeric: tabular-nums; }
.cea-slider input { grid-column: 1 / -1; width: 100%; accent-color: var(--accent); }
.cea-presets, .cea-scope { display: flex; flex-wrap: wrap; gap: .4rem; }
.cea-scope { grid-column: 1 / -1; }
.cea-explorer button { font: inherit; font-size: .82rem; padding: .2rem .65rem; border: 1px solid var(--border);
  border-radius: 999px; background: var(--surface-2); color: var(--ink-2); cursor: pointer; }
.cea-explorer button:hover { border-color: var(--accent); }
.cea-explorer button:focus-visible, .cea-explorer input:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.cea-explorer button[aria-pressed="true"] { background: var(--accent); border-color: var(--accent); color: #fff; }
.cea-verdict { font-size: 1.08rem; margin: 1rem 0 .4rem; padding: .6rem .85rem; background: var(--accent-soft); border-radius: 6px; }
.cea-chart svg { width: 100%; height: auto; display: block; touch-action: pan-y; }
.cea-chart text { font-family: inherit; fill: var(--ink); }
.cea-tick { font-size: 12px; fill: var(--muted) !important; }
.cea-axis { font-size: 13px; fill: var(--ink-2) !important; }
.cea-label { font-size: 13px; } .cea-value { font-size: 14px; font-weight: 700; }
.cea-label, .cea-value { paint-order: stroke; stroke: #fff; stroke-width: 4px; }
.cea-price { cursor: ns-resize; touch-action: none; }
.cea-price-label { font-size: 13px; font-weight: 700; fill: #c03232 !important; paint-order: stroke; stroke: #fff; stroke-width: 4px; }
.cea-bars { margin: .6rem 0 1rem; } .cea-bars h4 { font-size: .92rem; margin: 0 0 .35rem; }
.cea-bar { display: grid; grid-template-columns: 7.5rem 1fr 5.2rem; gap: .6rem; align-items: center; font-size: .88rem; padding: .1rem 0; }
.cea-bar .num { text-align: right; font-variant-numeric: tabular-nums; }
.cea-track { position: relative; height: 12px; background: linear-gradient(var(--edge), var(--edge)) center / 1px 100% no-repeat; }
.cea-fill { position: absolute; top: 0; height: 100%; background: #9388e6; border-radius: 0 3px 3px 0; }
.cea-fill.neg { background: var(--edge-strong); border-radius: 3px 0 0 3px; }
.cea-bar.best { font-weight: 700; } .cea-bar.best .cea-fill { background: var(--accent); }
.cea-table { overflow-x: auto; } .cea-table table { font-size: .86rem; margin: 0; font-variant-numeric: tabular-nums; }
.cea-table th:not(:first-child), .cea-table td:not(:first-child) { text-align: right; }
.cea-table tr.cea-group th { border-bottom: 0; font-weight: 400; color: var(--muted); padding-bottom: 0; }
.cea-table tr.best td { background: var(--accent-soft); font-weight: 700; }
.cea-note { font-size: .8rem; color: var(--muted); margin: .5rem 0 0; }
@media (max-width: 640px) { .cea-controls { grid-template-columns: 1fr; } .cea-explorer { padding: .8rem; } .cea-tick { font-size: 11px; }
  .cea-bar { grid-template-columns: 6rem 1fr 4.6rem; } }
`;

const money = (x) => (x < 0 ? "−$" : "$") + Math.abs(Math.round(x)).toLocaleString("en-US");
const count = (x) => Math.round(x).toLocaleString("en-US");
const millions = (x) => (x < 0 ? "−$" : "$") + Math.abs(x / 1e6).toFixed(1) + "M";
const STEP_COLORS = ["#35248a", "#6250d6", "#9388e6", "#bfb8f2"];

export function totals(data, {rate, scope}) {
  return data.strategies.map((s) => {
    const t = {name: s.name, users: s.users, infections: 0, prep: 0, qaly: 0,
      treated: 0, under65: 0, over65: 0};
    data.year.forEach((y, k) => {
      const w = Math.pow(1 + rate, -(y - 0.5));
      t.prep += s.prep[k] * w;
      for (const g of scope === "willing" ? ["willing"] : ["willing", "unwilling"]) {
        const d = s[g];
        t.infections += d.infections[k];
        for (const v of ["qaly", "treated", "under65", "over65"]) t[v] += d[v][k] * w;
      }
    });
    return t;
  });
}

export function evaluate(data, p) {
  const t = totals(data, p);
  t.forEach((s) => {
    s.other = s.treated * p.treat + s.under65 * data.care[0] + s.over65 * data.care[1];
    s.value = p.wtp * s.qaly - s.other;
    s.cost = s.other + p.price * s.prep;
    s.nmb = s.value - p.price * s.prep;
  });
  const base = t[0];
  t.forEach((s) => {
    s.averted = base.infections - s.infections;
    s.dq = s.qaly - base.qaly;
    s.dc = s.cost - base.cost;
    s.dnmb = s.nmb - base.nmb;
  });
  // Programs worth buying at some price: the upper hull of value against
  // person-years of PrEP. Its slopes are the highest prices worth paying.
  const hull = [t[0]];
  for (const s of t.slice(1)) {
    const slope = (a, b) => (b.value - a.value) / (b.prep - a.prep);
    while (hull.length > 1 &&
           slope(hull[hull.length - 1], s) >= slope(hull[hull.length - 2], hull[hull.length - 1])) hull.pop();
    hull.push(s);
  }
  const steps = hull.slice(1).map((s, i) => ({from: hull[i], to: s,
    price: (s.value - hull[i].value) / (s.prep - hull[i].prep)}));
  const best = t.reduce((a, b) => (b.nmb > a.nmb ? b : a));
  return {t, steps, best};
}

function slider(label, {min, max, step, value, format, scale = (x) => x}, onInput) {
  const out = el("output", {class: "cea-out", text: format(scale(value))});
  const input = el("input", {type: "range", min, max, step, value, "aria-label": label});
  const show = () => { out.textContent = format(scale(+input.value)); input.setAttribute("aria-valuetext", out.textContent); };
  input.addEventListener("input", () => { show(); onInput(scale(+input.value)); });
  show();
  const node = el("label", {class: "cea-slider"}, el("span", {text: label}), out, input);
  node.set = (raw, text) => { input.value = raw; out.textContent = text; input.setAttribute("aria-valuetext", text); };
  return node;
}

export function explorer(data) {
  const p = {...data.defaults, scope: "all"};
  const LOG = [Math.log10(200), Math.log10(100000)];
  const chart = el("div", {class: "cea-chart"});
  const bars = el("div", {class: "cea-bars"});
  const verdict = el("p", {class: "cea-verdict", "aria-live": "polite"});
  const table = el("div", {class: "cea-table"});

  const price = slider("Price of a year of PrEP", {min: LOG[0], max: LOG[1], step: 0.005,
    value: Math.log10(p.price), format: money, scale: (x) => Math.pow(10, x)}, (v) => { p.price = v; draw(); });
  const setPrice = (v) => { p.price = Math.min(Math.max(v, 200), 100000); price.set(Math.log10(p.price), money(p.price)); draw(); };
  const presets = el("div", {class: "cea-presets"}, data.presets.map((d) =>
    el("button", {type: "button", onclick: () => setPrice(d.price)}, `${d.name} ${money(d.price)}`)));
  const treat = slider("A year of HIV treatment", {min: 2000, max: 60000, step: 500, value: p.treat, format: money}, (v) => { p.treat = v; draw(); });
  const wtp = slider("Value of a QALY", {min: 25000, max: 250000, step: 5000, value: p.wtp, format: money}, (v) => { p.wtp = v; draw(); });
  const rate = slider("Discount rate", {min: 0, max: 0.07, step: 0.005, value: p.rate, format: (x) => (100 * x).toFixed(1) + "%"}, (v) => { p.rate = v; draw(); });
  const scope = el("div", {class: "cea-scope", role: "group", "aria-label": "Whose health and costs count"},
    [["all", "Count everyone"], ["willing", "Count only people willing to take PrEP"]].map(([k, name]) =>
      el("button", {type: "button", "data-scope": k, "aria-pressed": String(k === p.scope), text: name, onclick: () => {
        p.scope = k; draw();
      }})));

  function drawChart(r) {
    const narrow = chart.clientWidth > 0 && chart.clientWidth < 600;
    const W = narrow ? 420 : 940, H = narrow ? 380 : 400, m = {l: narrow ? 58 : 74, r: narrow ? 4 : 16, t: 44, b: 48};
    const most = Math.max(...r.t.map((s) => s.users)) * 1.04;
    const x = (u) => m.l + (W - m.l - m.r) * u / most;
    const y = (v) => H - m.b - (H - m.t - m.b) * (Math.log10(Math.max(v, 200)) - LOG[0]) / (LOG[1] - LOG[0]);
    const root = svg("svg", {viewBox: `0 0 ${W} ${H}`, role: "img",
      "aria-label": "Highest price worth paying for each step up in PrEP eligibility, against the number of people on PrEP"});
    for (const v of [200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]) root.append(
      svg("line", {x1: m.l, x2: W - m.r, y1: y(v), y2: y(v), stroke: "#e7ecf0"}),
      svg("text", {x: m.l - 8, y: y(v) + 4, "text-anchor": "end", class: "cea-tick", text: money(v)}));
    for (let u = 0; u <= most; u += 200) root.append(
      svg("text", {x: x(u), y: H - m.b + 18, "text-anchor": "middle", class: "cea-tick", text: String(u)}));
    root.append(svg("text", {x: (m.l + W - m.r) / 2, y: H - 8, "text-anchor": "middle", class: "cea-axis",
      text: "People on PrEP, in a population of 3,000 adults"}),
      svg("text", {x: 2, y: 14, class: "cea-axis", text: "Highest price worth paying for a year of PrEP (logarithmic scale)"}));
    const labels = svg("g", {"pointer-events": "none"});
    r.steps.forEach((s) => {
      const on = s.price > p.price, x0 = x(s.from.users), x1 = x(s.to.users);
      const fillColor = STEP_COLORS[Math.min(r.t.indexOf(s.to) - 1, 3)];
      if (s.price > 200) root.append(svg("rect", {x: x0 + 1, width: Math.max(x1 - x0 - 2, 1), y: y(s.price),
        height: H - m.b - y(s.price), fill: fillColor, opacity: on ? 1 : 0.28}));
      const top = Math.max(Math.min(y(s.price), H - m.b - 4), m.t);
      labels.append(
        svg("text", {x: (x0 + x1) / 2, y: top - 21, "text-anchor": "middle", class: "cea-label", text: s.to.name}),
        svg("text", {x: (x0 + x1) / 2, y: top - 6, "text-anchor": "middle", class: "cea-value",
          text: s.price > 0 ? money(+s.price.toPrecision(3)) : "not at any price"}));
    });
    const yp = y(p.price);
    const line = svg("g", {class: "cea-price"},
      svg("line", {x1: m.l, x2: W - m.r, y1: yp, y2: yp, stroke: "#e34948", "stroke-width": 2}),
      svg("rect", {x: m.l, width: W - m.l - m.r, y: yp - 12, height: 24, fill: "transparent"}),
      svg("text", {x: W - m.r - 4, y: yp - 6, "text-anchor": "end", class: "cea-price-label", text: `PrEP costs ${money(p.price)}  ↕`}));
    line.addEventListener("pointerdown", (e) => {
      e.preventDefault();
      const move = (ev) => {
        const b = chart.getBoundingClientRect(), h = (ev.clientY - b.top) / b.height * H;
        setPrice(Math.pow(10, LOG[0] + (H - m.b - h) / (H - m.t - m.b) * (LOG[1] - LOG[0])));
      };
      const up = () => { window.removeEventListener("pointermove", move); window.removeEventListener("pointerup", up); };
      window.addEventListener("pointermove", move);
      window.addEventListener("pointerup", up);
    });
    root.append(line, labels);
    fill(chart, root);
  }

  function draw() {
    const r = evaluate(data, p);
    drawChart(r);
    scope.querySelectorAll("button").forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.scope === p.scope)));
    const b = r.best, k = r.t.indexOf(b);
    const who = ["nobody", "people with 3 or more partners in 6 months", "people with 2 or more partners in 6 months",
      "people with 1 or more partners in 6 months", "every adult under 65 without HIV"][k];
    fill(verdict, `At ${money(p.price)} a year, the best program offers PrEP to `, el("strong", {text: who}),
      k === 0 ? "." : `: ${count(b.averted)} fewer infections and ${count(b.dq)} more QALYs, for ` +
        (b.dc < 0 ? `${millions(-b.dc)} less spending than no program.` : `${millions(b.dc)} more spending than no program.`));
    const most = Math.max(...r.t.map((s) => Math.abs(s.dnmb)), 1);
    fill(bars, el("h4", {text: "Net benefit compared with no PrEP: value of the QALYs gained, less the added cost"}), r.t.slice(1).map((s) => el("div", {class: "cea-bar" + (s === b ? " best" : "")},
      el("span", {text: s.name}),
      el("div", {class: "cea-track"}, el("div", {class: "cea-fill" + (s.dnmb < 0 ? " neg" : ""), style: {width: (50 * Math.abs(s.dnmb) / most) + "%",
        left: s.dnmb < 0 ? (50 - 50 * Math.abs(s.dnmb) / most) + "%" : "50%"}})),
      el("span", {class: "num", text: millions(s.dnmb)}))));
    const row = (tag, cells, cls) => el("tr", cls ? {class: cls} : {}, cells.map((c) => el(tag, {text: c})));
    fill(table, el("table", {class: "table table-sm"},
      el("thead", {},
        el("tr", {class: "cea-group"}, el("th", {}), el("th", {}), el("th", {colspan: 3, text: "Compared with no PrEP"}), el("th", {text: "With the row above"})),
        row("th", ["Program", "On PrEP", "Infections averted", "QALYs gained", "Added cost", "Cost per added QALY"])),
      el("tbody", {}, r.t.slice(1).map((s) => {
        const last = r.t[r.t.indexOf(s) - 1], dc = s.cost - last.cost, dq = s.qaly - last.qaly;
        const icer = dq <= 0 ? "no gain" : dc <= 0 ? "saves money" : money(+(dc / dq).toPrecision(3));
        return row("td", [s.name, count(s.users), count(s.averted), count(s.dq), millions(s.dc), icer], s === b ? "best" : null);
      }))));
  }
  setPrice(p.price);
  let width = 0;
  new ResizeObserver(() => { if (chart.clientWidth !== width) { width = chart.clientWidth; draw(); } }).observe(chart);
  return el("div", {class: "cea-explorer"}, el("style", {text: CSS}),
    el("div", {class: "cea-controls"}, el("div", {}, price, presets), treat, wtp, rate, scope),
    verdict, chart, bars, table,
    el("p", {class: "cea-note", text: "Results are for a population of 3,000 adults and the people who turn 18 during the 40-year program, followed for life. Half of them would accept PrEP, and people over 65 or with HIV are not offered it. The number on PrEP is an average over the 40 years."}));
}
