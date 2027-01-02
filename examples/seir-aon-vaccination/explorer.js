// Coverage by clustering explorer. It shows the outbreak sizes that the R
// model simulated at each setting. Nothing here simulates anything.

import {el, svg, fill} from "../../brand/js/brand.js";

const CSS = `
.mx { border: 1px solid var(--border); border-radius: 10px; background: var(--surface); box-shadow: var(--shadow); padding: 1rem 1.1rem; margin: 1rem 0 1.4rem; color: var(--ink); }
.mx-grid { display: grid; grid-template-columns: minmax(0, 1.15fr) minmax(0, 1fr); gap: 1rem 1.8rem; }
.mx h4 { font: 700 1rem var(--head-font); margin: 0 0 .4rem; }
.mx-map { width: 100%; border-collapse: separate; border-spacing: 3px; margin: 0; font-size: .92rem; table-layout: fixed; }
.mx-map th { font-weight: 400; color: var(--ink-2); padding: .15rem; text-align: center; border: 0; }
.mx-map th[scope="row"] { text-align: right; padding-right: .5rem; }
.mx-map td { padding: 0; border: 0; } .mx-map td.mx-first { width: 24%; }
.mx-map button { width: 100%; height: 2.5rem; font: 700 1rem var(--head-font); font-variant-numeric: tabular-nums; border: 2px solid transparent; border-radius: 6px; cursor: pointer; }
.mx-map button:hover { border-color: var(--edge-strong); }
.mx-map button:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.mx-map button[aria-pressed="true"] { border-color: var(--navy); box-shadow: 0 0 0 2px var(--navy); }
.mx-say { font-size: 1.04rem; margin: 0 0 .9rem; padding: .6rem .85rem; background: var(--accent-soft); border-radius: 6px; }
.mx-note { font-size: .86rem; color: var(--ink-2); margin: .4rem 0 0; }
.mx svg { width: 100%; height: auto; display: block; }
.mx svg text { font-family: inherit; fill: var(--ink-2); }
.mx-schools { margin-bottom: 1rem; }
.mx-key { display: flex; flex-wrap: wrap; gap: .2rem 1rem; font-size: .88rem; color: var(--ink-2); margin-top: .5rem; }
.mx-key span { display: inline-flex; align-items: center; gap: .35rem; }
.mx-key i { width: 12px; height: 12px; border-radius: 2px; }
@media (max-width: 700px) { .mx { padding: .75rem .7rem; } .mx-grid { grid-template-columns: minmax(0, 1fr); }
  .mx-map th[scope="row"] { font-size: .8rem; line-height: 1.2; padding-right: .3rem; } }
`;

const BANDS = [[1, 2, "1 or 2 cases", "#dfe5ea"], [3, 19, "3 to 19", "#f3c98f"], [20, 49, "20 to 49", "#dd7a35"], [50, Infinity, "50 or more", "#8f2f16"]];
const shade = (p) => { const a = [238, 244, 243], b = [143, 47, 22], t = Math.min(1, p * 1.05); return `rgb(${a.map((v, k) => Math.round(v + (b[k] - v) * t)).join(",")})`; };
const pct = (x) => `${Math.round(100 * x)}%`;

export function explorer(data) {
  const box = el("div", {class: "mx"}), say = el("p", {class: "mx-say", "aria-live": "polite"});
  const schools = el("div", {class: "mx-schools"}), waffle = el("div");
  const large = (c) => c.sizes.filter((x) => x >= 20).length / c.sizes.length;
  const cell = (cv, cl) => data.cells.find((c) => c.coverage === cv && c.clustering === cl);
  let now = cell(data.start[0], data.start[1]);
  const buttons = [];

  const head = el("tr", {}, el("td", {class: "mx-first"}), data.coverages.map((cv) => el("th", {scope: "col", text: pct(cv)})));
  const rows = data.clusterings.map((cl, k) => el("tr", {}, el("th", {scope: "row", text: data.labels[k]}), data.coverages.map((cv) => {
    const c = cell(cv, cl), p = large(c);
    const b = el("button", {type: "button", text: pct(p), style: `background:${shade(p)};color:${p > .42 ? "#fff" : "#1f2a33"}`,
      "aria-label": `${pct(cv)} vaccinated, clustering ${data.labels[k]}: ${pct(p)} of introductions reach 20 cases`, onclick: () => { now = c; draw(); }});
    buttons.push([b, c]);
    return el("td", {}, b);
  })));

  function draw() {
    buttons.forEach(([b, c]) => b.setAttribute("aria-pressed", String(c === now)));
    const k = now.sizes.slice().sort((a, b) => a - b), mid = (k[Math.floor((k.length - 1) / 2)] + k[Math.ceil((k.length - 1) / 2)]) / 2;
    fill(say, el("b", {text: `${pct(now.coverage)} vaccinated. `}),
      `The average unvaccinated child goes to a school where ${pct(now.isolation)} are unvaccinated. `,
      el("b", {text: `${pct(large(now))} of introductions reach 20 cases`}), `; the median is ${mid} ${mid === 1 ? "case" : "cases"}.`);

    // Share unvaccinated in each school.
    const top = Math.max(...data.cells.flatMap((c) => c.unvax)) / 150, w = 400, h = 128, bw = (w - 8) / 10, y = (u) => 100 - 78 * u / top;
    const root = svg("svg", {viewBox: `0 0 ${w} ${h}`, role: "img", "aria-label": `Unvaccinated in each school: ${now.unvax.map((u) => pct(u / 150)).join(", ")}`});
    now.unvax.forEach((u, s) => { const x = 4 + s * bw;
      root.append(svg("rect", {x: x + 3, y: y(u / 150), width: bw - 6, height: 100 - y(u / 150), fill: "#2a78d6", rx: 2}),
        svg("text", {x: x + bw / 2, y: y(u / 150) - 5, "font-size": 13, "text-anchor": "middle", text: pct(u / 150)}),
        svg("text", {x: x + bw / 2, y: 118, "font-size": 13, "text-anchor": "middle", text: String(s + 1)})); });
    root.append(svg("line", {x1: 4, x2: w - 4, y1: 100, y2: 100, stroke: "#9aa7b2"}));
    fill(schools, el("h4", {text: "Unvaccinated, by school"}), root);

    // One square per introduction, smallest outbreak first.
    const per = 20, d = 20, grid = svg("svg", {viewBox: `0 0 ${per * d} ${Math.ceil(k.length / per) * d}`, role: "img", "aria-label":
      BANDS.map(([a, b, name]) => `${name}: ${k.filter((x) => x >= a && x <= b).length}`).join("; ")});
    k.forEach((x, i) => { const band = BANDS.find(([a, b]) => x >= a && x <= b) || BANDS[0];
      grid.append(svg("rect", {x: (i % per) * d + 1, y: Math.floor(i / per) * d + 1, width: d - 2, height: d - 2, rx: 2, fill: band[3]}, svg("title", {text: `${x} cases`}))); });
    fill(waffle, el("h4", {text: `${k.length} introductions of measles`}), grid,
      el("div", {class: "mx-key"}, BANDS.map(([a, b, name, c]) => el("span", {}, el("i", {style: `background:${c}`}), name))));
  }

  box.append(el("style", {text: CSS}), say, el("div", {class: "mx-grid"},
    el("div", {}, el("h4", {text: "Introductions that reach 20 cases"}), el("table", {class: "mx-map"}, el("thead", {}, el("tr", {}, el("td", {class: "mx-first"}), el("th", {colspan: data.coverages.length, scope: "colgroup", text: "Vaccinated, whole community"})), head), el("tbody", {}, rows)),
      el("p", {class: "mx-note", text: data.note})),
    el("div", {}, schools, waffle)));
  draw();
  return box;
}
