// Replay of simulated measles outbreaks. It draws the infections that the R
// model recorded: the same first child with the same luck in three communities
// with the same vaccination coverage. Nothing here simulates anything.

import {el, svg, fill, rng, onWidth, onVisible, reducedMotion} from "../../brand/js/brand.js";

const CSS = `
.mr { border: 1px solid var(--border); border-radius: 10px; background: var(--surface); box-shadow: var(--shadow);
  padding: 1rem 1.1rem; margin: 1rem 0 1.4rem; color: var(--ink); }
.mr-row { display: flex; flex-wrap: wrap; align-items: center; gap: .45rem .7rem; margin-bottom: .6rem; }
.mr-row > span.lab { font-size: .9rem; color: var(--ink-2); }
.mr button { font: inherit; font-size: .88rem; padding: .25rem .8rem; border: 1px solid var(--border); border-radius: 999px;
  background: var(--surface-2); color: var(--ink-2); cursor: pointer; }
.mr button:hover { border-color: var(--accent); }
.mr button:focus-visible, .mr input:focus-visible, .mr-bars svg:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.mr button[aria-pressed="true"] { background: var(--accent); border-color: var(--accent); color: #fff; }
.mr button.play { background: var(--navy); border-color: var(--navy); color: #fff; min-width: 5.2rem; font-weight: 700; }
.mr-clock { font: 700 1rem var(--head-font); font-variant-numeric: tabular-nums; min-width: 4.6rem; }
.mr-note { font-size: .88rem; color: var(--ink-2); margin: 0; }
.mr-sides { display: grid; gap: 1.1rem; margin: .7rem 0 .3rem; }
.mr.wide .mr-sides { grid-template-columns: repeat(2, minmax(0, 1fr)); }
.mr-side h4 { font: 700 1rem var(--head-font); margin: 0; display: flex; justify-content: space-between; align-items: baseline; gap: .5rem; }
.mr-side h4 b { font-size: 1.35rem; font-variant-numeric: tabular-nums; }
.mr-side h4 small { font-weight: 400; font-size: .86rem; color: var(--ink-2); }
.mr-side p { font-size: .88rem; color: var(--ink-2); margin: 0 0 .35rem; }
.mr svg { width: 100%; height: auto; display: block; }
.mr svg text { font-family: inherit; fill: var(--ink-2); }
.mr-key { display: flex; flex-wrap: wrap; gap: .2rem 1rem; font-size: .86rem; color: var(--ink-2); margin: .5rem 0 .2rem; }
.mr-key span { display: inline-flex; align-items: center; gap: .35rem; }
.mr-key svg { width: 18px; height: 14px; flex: none; }
.mr-scrub { display: block; accent-color: var(--navy); margin: .1rem 0 0; }
.mr-lines, .mr-bars { touch-action: pan-y; cursor: pointer; }
.mr-bars { margin-top: 1rem; border-top: 1px solid var(--border); padding-top: .8rem; }
.mr-bars h4 { font: 700 1rem var(--head-font); margin: 0 0 .15rem; }
.mr-bars svg { margin-top: .5rem; }
@media (max-width: 640px) { .mr { padding: .75rem .7rem; } }
`;

const COLOR = {s: "#2a78d6", e: "#eda100", i: "#e34948", r: "#1baf7a", v: "#d3d0ee"};
const INK = "#17324d", ARM = ["#7f8e9c", "#1a6b54", "#c25b12"], ARM_TEXT = ["#5b6873", "#1a6b54", "#a84c0c"];
const DAY_MS = 110, TRAIL = 6;

// Ten schools in two rows, 150 children in each. A child keeps the same place
// in every community, scattered so that the unvaccinated are not in a block.
const BOX = {w: 92, h: 104, gap: 5, top: 19}, COLS = 13, D = 6.5;
const W = 5 * BOX.w + 4 * BOX.gap, H = 2 * BOX.h + BOX.gap + 2;
const SEATS = Array.from({length: 10}, (_, s) => {
  const r = rng(`school ${s + 1}`), p = Array.from({length: 150}, (_, k) => k);
  for (let k = 149; k > 0; k--) { const j = Math.floor(r() * (k + 1)); [p[k], p[j]] = [p[j], p[k]]; }
  return p;
});
function spot(id) {
  const s = Math.floor(id / 150), k = SEATS[s][id % 150];
  return [(s % 5) * (BOX.w + BOX.gap) + 7 + (k % COLS) * D, Math.floor(s / 5) * (BOX.h + BOX.gap) + BOX.top + 6 + Math.floor(k / COLS) * D];
}

function map(unvax, name) {
  const root = svg("svg", {viewBox: `-1 -1 ${W + 2} ${H + 1}`, role: "img", "aria-label": `Ten schools, ${name.toLowerCase()}`});
  const lines = svg("g"), dots = [];
  for (let s = 0; s < 10; s++) {
    const x = (s % 5) * (BOX.w + BOX.gap), y = Math.floor(s / 5) * (BOX.h + BOX.gap);
    root.append(svg("rect", {x, y, width: BOX.w, height: BOX.h, rx: 6, fill: "#f7f9fb", stroke: "#d9e0e6"}),
      svg("text", {x: x + 6, y: y + 13.5, "font-size": 11, "font-weight": 700, text: String(s + 1)}),
      svg("text", {x: x + BOX.w - 6, y: y + 13.5, "font-size": 11, "text-anchor": "end", text: `${Math.round(100 * (1 - unvax[s] / 150))}%`}));
  }
  const g = svg("g");
  for (let id = 0; id < 1500; id++) {
    const [cx, cy] = spot(id), un = id % 150 < unvax[Math.floor(id / 150)];
    const dot = svg("circle", {cx, cy, r: un ? 2.7 : 2.1, fill: un ? COLOR.s : COLOR.v});
    dots.push(dot); g.append(dot);
  }
  root.append(g, lines);
  const isUn = (id) => id % 150 < unvax[Math.floor(id / 150)];
  let touched = [];
  function draw(cases, day) {
    for (const id of touched) { const d = dots[id], un = isUn(id); d.setAttribute("r", un ? 2.7 : 2.1); d.setAttribute("fill", un ? COLOR.s : COLOR.v); d.removeAttribute("stroke"); }
    touched = [];
    fill(lines);
    for (const [t, id, from, latent, infectious] of cases) {
      if (t > day) continue;
      const age = day - t, st = age < latent ? "e" : age < latent + infectious ? "i" : "r", d = dots[id];
      d.setAttribute("fill", COLOR[st]); d.setAttribute("r", st === "i" ? 4.2 : 3.4);
      if (!isUn(id)) { d.setAttribute("stroke", INK); d.setAttribute("stroke-width", 1.1); }
      touched.push(id);
      if (from >= 0) {
        const a = spot(from), b = spot(id), fresh = age < TRAIL;
        lines.append(svg("line", {x1: a[0], y1: a[1], x2: b[0], y2: b[1], stroke: INK, "stroke-width": fresh ? 1.5 : .8, opacity: fresh ? 1 - .7 * age / TRAIL : .22}));
      }
    }
  }
  return {root, draw};
}

export function replay(data) {
  const arms = data.communities, runs = data.runs;
  const size = (r, k) => r.cases[k].length;
  let other = 1, run = runs[data.picks[0].run], day = 0, playing = false, visible = false, wide = null, shown = 1, timer = 0, last = 1;
  const box = el("div", {class: "mr"});
  const clock = el("span", {class: "mr-clock"}), note = el("p", {class: "mr-note"});
  const play = el("button", {type: "button", class: "play", onclick: () => toggle(!playing)});
  const step = (d, label, text) => el("button", {type: "button", "aria-label": label, text, onclick: () => { toggle(false); go(day + d); }});
  const versus = [1, 2].map((k) => el("button", {type: "button", text: arms[k].name, onclick: () => { other = k; shown = shown ? k : 0; start(); }}));
  const picks = data.picks.map((p) => el("button", {type: "button", text: p.label, onclick: () => { run = runs[p.run]; start(); }}));
  const sidePicks = [0, 1].map((j) => el("button", {type: "button", onclick: () => { shown = j ? other : 0; layout(); }}));
  const sideRow = el("div", {class: "mr-row", role: "group", "aria-label": "Community shown"}, sidePicks);
  const sides = el("div", {class: "mr-sides"}), lines = el("div", {class: "mr-lines"}), bars = el("div", {class: "mr-bars"});
  const scrub = el("input", {type: "range", class: "mr-scrub", min: 0, step: 1, "aria-label": "Day", oninput: () => { toggle(false); go(+scrub.value); }});
  let views = [], cursor = null, xOf = null;

  const mark = (c, r, ring) => svg("svg", {viewBox: "0 0 18 14"}, svg("circle", {cx: 9, cy: 7, r, fill: c, stroke: ring ? INK : null, "stroke-width": ring ? 1.6 : null}));
  const key = el("div", {class: "mr-key"}, [[COLOR.v, 4, 0, "vaccinated"], [COLOR.s, 4.5, 0, "unvaccinated"], [COLOR.e, 5, 0, "infected, not yet contagious"], [COLOR.i, 6, 0, "contagious"],
    [COLOR.r, 5, 0, "recovered"], [COLOR.i, 5, 1, "outlined: infected although vaccinated"]].map(([c, r, ring, text]) => el("span", {}, mark(c, r, ring), text)));

  function layout() {
    box.classList.toggle("wide", !!wide);
    sideRow.style.display = wide ? "none" : "";
    sidePicks.forEach((b, j) => { b.textContent = arms[j ? other : 0].name; b.setAttribute("aria-pressed", String((j ? other : 0) === shown)); });
    versus.forEach((b, j) => b.setAttribute("aria-pressed", String(j + 1 === other)));
    views = (wide ? [0, other] : [shown]).map((k) => {
      const m = map(arms[k].unvax, arms[k].name), count = el("b"), unit = el("small");
      const node = el("div", {class: "mr-side"}, el("h4", {}, el("span", {text: arms[k].name}), el("span", {}, count, unit)), el("p", {text: arms[k].note}), m.root);
      return {k, node, count, unit, draw: m.draw};
    });
    fill(sides, views.map((v) => v.node));
    drawLines(); drawBars(); go(day);
  }

  const soFar = (k, d) => run.cases[k].filter((c) => c[0] <= d).length;

  // Cumulative cases in the two communities.
  function drawLines() {
    const w = wide ? 940 : 400, h = wide ? 165 : 190, m = {l: 38, r: wide ? 210 : 14, t: wide ? 10 : 38, b: 34};
    const top = Math.max(size(run, 0), size(run, other), 5) * 1.06;
    const x = (d) => m.l + (w - m.l - m.r) * d / last, y = (v) => h - m.b - (h - m.t - m.b) * v / top;
    xOf = x;
    scrub.style.marginLeft = `calc(${100 * m.l / w}% - 8px)`;
    scrub.style.width = `calc(${100 * (w - m.l - m.r) / w}% + 16px)`;
    const root = svg("svg", {viewBox: `0 0 ${w} ${h}`, role: "img", "aria-label": `Cases so far by day: ${[0, other].map((k) => `${size(run, k)} by the end, ${arms[k].name.toLowerCase()}`).join("; ")}`});
    const tick = [1, 2, 5, 10, 20, 50].find((d) => top / d <= 5) || 50;
    for (let v = 0; v <= top; v += tick) root.append(svg("line", {x1: m.l, x2: w - m.r, y1: y(v), y2: y(v), stroke: "#e7ecf0"}), svg("text", {x: m.l - 7, y: y(v) + 4, "font-size": 12, "text-anchor": "end", text: String(v)}));
    const every = last > 120 ? 30 : last > 50 ? 20 : 10;
    for (let d = 0; d <= last; d += every) root.append(svg("text", {x: x(d), y: h - m.b + 16, "font-size": 12, "text-anchor": "middle", text: String(d)}));
    root.append(svg("text", {x: (m.l + w - m.r) / 2, y: h - 3, "font-size": 12.5, "text-anchor": "middle", text: "Days since the first child became contagious"}));
    const ends = [0, other].map((k) => y(size(run, k)));
    if (Math.abs(ends[0] - ends[1]) < 17) { const up = ends[0] <= ends[1] ? 0 : 1, mid = (ends[0] + ends[1]) / 2; ends[up] = mid - 9; ends[1 - up] = mid + 9; }
    [0, other].forEach((k, j) => {
      const days = run.cases[k].map((c) => Math.max(0, c[0])).sort((a, b) => a - b);
      let p = `M${x(0)} ${y(0)}`; days.forEach((d, i) => { p += `H${x(d).toFixed(1)}V${y(i + 1).toFixed(1)}`; }); p += `H${x(last).toFixed(1)}`;
      root.append(svg("path", {d: p, fill: "none", stroke: ARM[k], "stroke-width": 2.6}));
      const text = `${arms[k].name}: ${size(run, k)}`;
      root.append(svg("text", wide ? {x: w - m.r + 8, y: ends[j] + 4, "font-size": 13, "font-weight": 700, style: `fill:${ARM_TEXT[k]}`, text} :
        {x: m.l + 4, y: 13 + 17 * j, "font-size": 13.5, "font-weight": 700, style: `fill:${ARM_TEXT[k]}`, text: `${text} cases by the end`}));
    });
    cursor = svg("line", {y1: m.t, y2: h - m.b, stroke: "#e34948", "stroke-width": 1.8});
    root.append(cursor);
    const seek = (e) => { const r = root.getBoundingClientRect(); toggle(false); go(Math.round(((e.clientX - r.left) / r.width * w - m.l) / (w - m.l - m.r) * last)); };
    root.addEventListener("pointerdown", (e) => {
      const move = (m) => { if (m.pointerId === e.pointerId) seek(m); };
      const stop = new AbortController(), end = (m) => { if (m.pointerId === e.pointerId) stop.abort(); };
      seek(e);
      root.addEventListener("pointermove", move, {signal: stop.signal});
      for (const type of ["pointerup", "pointercancel"]) window.addEventListener(type, end, {signal: stop.signal});
    });
    fill(lines, root);
  }

  // All the recorded introductions: the clustered community above the line,
  // the even one below. Choosing a bar replays it.
  function drawBars() {
    const order = runs.slice().sort((a, b) => size(a, other) - size(b, other) || size(a, 0) - size(b, 0));
    const w = wide ? 940 : 400, m = {l: 38, r: 6, t: 20, b: 20}, up = wide ? 120 : 130;
    const top = Math.max(...runs.map((r) => Math.max(size(r, 1), size(r, 2)))), low = Math.max(...runs.map((r) => size(r, 0)));
    const unit = up / top, h = m.t + up + low * unit + m.b + 4, zero = m.t + up, bw = (w - m.l - m.r) / order.length;
    const root = svg("svg", {viewBox: `0 0 ${w} ${h}`, role: "slider", tabindex: 0, "aria-label": "Introduction shown, ordered by outbreak size", "aria-valuemin": 1, "aria-valuemax": order.length});
    for (let v = 0; v <= top; v += 20) root.append(svg("line", {x1: m.l, x2: w - m.r, y1: zero - v * unit, y2: zero - v * unit, stroke: "#e7ecf0"}), svg("text", {x: m.l - 7, y: zero - v * unit + 4, "font-size": 12, "text-anchor": "end", text: String(v)}));
    order.forEach((r, i) => {
      const on = r === run, x = m.l + i * bw + bw * .12, bwi = bw * .76;
      if (on) root.append(svg("rect", {x: m.l + i * bw - bw * .2, y: m.t - 6, width: bw * 1.4, height: up + low * unit + 12, fill: "#fff4cc", stroke: "#e0bf4a", "stroke-width": .8}));
      root.append(svg("rect", {x, y: zero - size(r, other) * unit, width: bwi, height: size(r, other) * unit, fill: ARM[other], opacity: on ? 1 : .75}),
        svg("rect", {x, y: zero + 1.5, width: bwi, height: size(r, 0) * unit, fill: ARM[0], opacity: on ? 1 : .75}));
    });
    root.append(svg("text", {x: m.l + 4, y: 12, "font-size": 13, "font-weight": 700, style: `fill:${ARM_TEXT[other]}`, text: `Cases, ${arms[other].name.toLowerCase()} ↑`}),
      svg("text", {x: m.l + 4, y: h - 5, "font-size": 13, "font-weight": 700, style: `fill:${ARM_TEXT[0]}`, text: `Cases, ${arms[0].name.toLowerCase()} ↓`}));
    const at = order.indexOf(run);
    root.setAttribute("aria-valuenow", at + 1);
    root.setAttribute("aria-valuetext", `${size(run, other)} cases ${arms[other].name.toLowerCase()}, ${size(run, 0)} ${arms[0].name.toLowerCase()}`);
    const choose = (i) => { run = order[Math.max(0, Math.min(order.length - 1, i))]; start(); };
    root.addEventListener("click", (e) => { const r = root.getBoundingClientRect(); choose(Math.floor(((e.clientX - r.left) / r.width * w - m.l) / bw)); });
    root.addEventListener("keydown", (e) => { const d = {ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1}[e.key]; if (d) { e.preventDefault(); choose(at + d); bars.querySelector("svg").focus(); } });
    const big = (k) => runs.filter((r) => size(r, k) >= 20).length;
    fill(bars, el("h4", {text: `${runs.length} introductions, one bar each. Choose any to replay it.`}),
      el("p", {class: "mr-note", text: `Same first child above and below. ${big(other)} of ${runs.length} reach 20 cases when refusal is ${arms[other].name.toLowerCase()}, and ${big(0)} when it is ${arms[0].name.toLowerCase()}.`}), root);
  }

  function go(d) {
    day = Math.max(0, Math.min(last, d));
    clock.textContent = `Day ${day}`;
    scrub.max = last; scrub.value = day;
    scrub.setAttribute("aria-valuetext", `Day ${day}: ${[0, other].map((k) => `${soFar(k, day)} cases, ${arms[k].name.toLowerCase()}`).join("; ")}`);
    for (const v of views) {
      const n = soFar(v.k, day);
      v.count.textContent = n; v.unit.textContent = n === 1 ? " case so far" : " cases so far";
      v.draw(run.cases[v.k], day);
    }
    if (cursor) { cursor.setAttribute("x1", xOf(day)); cursor.setAttribute("x2", xOf(day)); }
    if (day === last) toggle(false);
  }
  function tick() { timer = 0; if (!playing || !visible) return; go(day + 1); if (playing) timer = setTimeout(tick, DAY_MS); }
  function toggle(on) {
    if (on && day >= last) go(0);
    playing = on; play.textContent = playing ? "Pause" : "Play";
    clearTimeout(timer); timer = 0;
    if (playing) timer = setTimeout(tick, DAY_MS);
  }
  function start() {
    const end = (k) => Math.max(...run.cases[k].map((c) => c[0] + c[3] + c[4]));
    last = Math.ceil(Math.max(end(0), end(other)) + 2); day = 0;
    picks.forEach((b, j) => b.setAttribute("aria-pressed", String(runs[data.picks[j].run] === run)));
    const first = run.cases[0][0][1];
    note.textContent = `The first case is an unvaccinated child in School ${Math.floor(first / 150) + 1}.`;
    if (wide !== null) layout();
    toggle(!reducedMotion());
    if (reducedMotion()) go(last);
  }

  box.append(el("style", {text: CSS}),
    el("div", {class: "mr-row", role: "group", "aria-label": "Comparison"}, el("span", {class: "lab", text: "Compare refusal spread evenly with refusal"}), versus),
    el("div", {class: "mr-row", role: "group", "aria-label": "Introduction"}, picks),
    el("div", {class: "mr-row"}, play, step(-1, "Back one day", "‹"), step(1, "Forward one day", "›"), clock, note),
    sideRow, sides, key, lines, scrub, bars);
  start();
  onVisible(box, (v) => { visible = v; if (v && playing && !timer) timer = setTimeout(tick, DAY_MS); });
  onWidth(box, (w) => { const now = w >= 720; if (now !== wide) { wide = now; layout(); } });
  return box;
}
