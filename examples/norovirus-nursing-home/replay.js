// Replay of simulated outbreaks for the norovirus example. It draws the shift
// by shift records that the record module saved in R: the same season, with
// the same introductions, under two policies side by side. Nothing here
// simulates anything.

import {el, svg, fill, onWidth, onVisible, reducedMotion} from "../../brand/js/brand.js";

const CSS = `
.nr { border: 1px solid var(--border); border-radius: 10px; background: var(--surface); box-shadow: var(--shadow);
  padding: 1rem 1.1rem; margin: 1rem 0 1.4rem; color: var(--ink); }
.nr-row { display: flex; flex-wrap: wrap; align-items: center; gap: .45rem .7rem; margin-bottom: .5rem; }
.nr-pick { margin-bottom: .7rem; }
.nr button { font: inherit; font-size: .86rem; padding: .25rem .75rem; border: 1px solid var(--border); border-radius: 999px;
  background: var(--surface-2); color: var(--ink-2); cursor: pointer; }
.nr button:hover { border-color: var(--accent); }
.nr button:focus-visible, .nr input:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.nr button[aria-pressed="true"] { background: var(--accent); border-color: var(--accent); color: #fff; }
.nr button.play { background: var(--navy); border-color: var(--navy); color: #fff; min-width: 5.2rem; font-weight: 700; }
.nr-note { font-size: .84rem; color: var(--muted); margin: 0 0 0 .2rem; }
.nr-clock { font: 700 1rem var(--head-font); font-variant-numeric: tabular-nums; min-width: 4.6rem; }
.nr-shifts { display: inline-flex; border: 1px solid var(--border); border-radius: 6px; overflow: hidden; font-size: .8rem; }
.nr-shifts span { padding: .12rem .6rem; color: var(--muted); }
.nr-shifts span.on { background: var(--navy); color: #fff; }
.nr-homes { display: grid; gap: 1.1rem; margin: .8rem 0 .4rem; }
.nr.wide .nr-homes { grid-template-columns: repeat(2, minmax(0, 1fr)); }
.nr-home h4 { font: 700 .98rem var(--head-font); margin: 0 0 .3rem; display: flex; justify-content: space-between; align-items: baseline; gap: .5rem; }
.nr-home h4 b { font-size: 1.25rem; font-variant-numeric: tabular-nums; }
.nr-home h4 small { font-weight: 400; font-size: .84rem; color: var(--ink-2); }
.nr-banner { font-size: .84rem; padding: .12rem .6rem; border-radius: 5px; margin: 0 0 .4rem; background: var(--surface-2); color: var(--muted); }
.nr-banner.on { background: #fdeaea; color: #a32626; font-weight: 700; }
.nr svg { width: 100%; height: auto; display: block; }
.nr svg text { font-family: inherit; fill: var(--ink-2); }
.nr-key { display: flex; flex-wrap: wrap; gap: .2rem 1rem; font-size: .84rem; color: var(--ink-2); margin: .5rem 0 .2rem; }
.nr-key span { display: inline-flex; align-items: center; gap: .35rem; }
.nr-key svg { width: 18px; height: 14px; flex: none; }
.nr-scrub { display: block; accent-color: var(--navy); margin: .1rem 0 0; }
.nr-lines { touch-action: pan-y; cursor: pointer; }
@media (max-width: 640px) { .nr { padding: .75rem .7rem; } }
`;

const COLOR = {s: "#2a78d6", e: "#eda100", i: "#e34948", a: "#f0a3a3", r: "#1baf7a"};
const DIRECT = "#17324d", SURFACE = "#a8692a", ARM = ["#7f8e9c", "#1a6b54"];
const SHIFTS = ["day", "evening", "night"];
const STEP_MS = 300, TRAIL = 4;

// Where each bed is drawn: 13 double rooms, then 6 single rooms, 5 to a row.
const CELL = {w: 28, h: 24, x: 6, y: 47};
function bedSpot(b) {
  const room = b < 26 ? Math.floor(b / 2) : 13 + (b - 26);
  const cx = CELL.x + (room % 5) * CELL.w + CELL.w / 2, cy = CELL.y + Math.floor(room / 5) * CELL.h + CELL.h / 2;
  return [b < 26 ? cx + (b % 2 ? 5.8 : -5.8) : cx, cy, room];
}
const UNIT = {w: 152, gap: 12, h: 188};
const unitX = (u) => u * (UNIT.w + UNIT.gap);
const RES = {x: 8, y: 163, w: 136, h: 14};

function home(roster, title, narrow) {
  const W = 480, H = 226, fs = narrow ? 15 : 11.5;
  const root = svg("svg", {viewBox: `-1 -1 ${W + 2} ${H + 2}`, role: "img", "aria-label": `Floor plan of the nursing home, ${title.toLowerCase()}`});
  const lines = svg("g"), people = svg("g");
  const fills = [];
  for (let u = 0; u < 3; u++) {
    const x = unitX(u);
    root.append(svg("rect", {x, y: 0, width: UNIT.w, height: UNIT.h, rx: 7, fill: "#f5f8fa", stroke: "#d9e0e6"}),
      svg("text", {x: x + 8, y: 17, "font-size": fs + 1.5, "font-weight": 700, text: `Unit ${u + 1}`}));
    for (let r = 0; r < 19; r++) root.append(svg("rect", {x: x + CELL.x + (r % 5) * CELL.w + 1.5, y: CELL.y + Math.floor(r / 5) * CELL.h + 1.5,
      width: CELL.w - 3, height: CELL.h - 3, rx: 3, fill: "#fff", stroke: "#cfd8df", "stroke-width": .8}));
    root.append(svg("text", {x: x + RES.x, y: RES.y - 4, "font-size": fs, style: "fill:#7d4c1c", text: "surfaces"}),
      svg("rect", {x: x + RES.x, y: RES.y, width: RES.w, height: RES.h, rx: 4, fill: "#f8ebdf", stroke: SURFACE, "stroke-width": 1}));
    const f = svg("rect", {x: x + RES.x + 1, y: RES.y + 1, width: 0, height: RES.h - 2, rx: 3, fill: SURFACE});
    fills.push(f); root.append(f);
  }
  root.append(svg("rect", {x: 0, y: 196, width: W, height: 28, rx: 7, fill: "#fdf3e7", stroke: "#e5b988"}),
    svg("text", {x: 8, y: 214, "font-size": fs, text: "float staff"}));
  const away = svg("text", {x: W - 8, y: 214, "font-size": fs, "text-anchor": "end"});
  root.append(away, lines, people);

  // One mark per bed (circle) and per staff member (square).
  const marks = [], spots = [];
  for (let k = 0; k < 96; k++) {
    const u = Math.floor(k / 32), [x, y, room] = bedSpot(k % 32);
    spots.push([unitX(u) + x, y]);
    const g = svg("g", {transform: `translate(${unitX(u) + x} ${y})`});
    const halo = svg("circle", {r: 8.6, fill: COLOR.i, opacity: 0}), dot = svg("circle", {r: 4.4});
    const wall = svg("rect", {x: -5.6, y: -9.4, width: 11.2, height: 18.8, rx: 2, fill: "none", stroke: DIRECT, "stroke-width": 1.5, opacity: 0});
    g.append(halo, dot, wall); people.append(g);
    marks.push({g, halo, dot, wall, last: ""});
  }
  roster.role.forEach((role, j) => {
    const g = svg("g"), halo = svg("rect", {x: -7.6, y: -7.6, width: 15.2, height: 15.2, rx: 4, fill: COLOR.i, opacity: 0});
    const dot = svg("rect", {x: -4.6, y: -4.6, width: 9.2, height: 9.2, rx: 1.8, stroke: "#fff", "stroke-width": .8});
    g.append(halo, dot); people.append(g);
    marks.push({g, halo, dot, last: "", staff: j});
  });

  // Staff at work line up on their unit, or in the float lane, so where a
  // staff member stands depends on who else is on the shift.
  function seats(people) {
    const seat = [0, 0, 0, 0], at = {};
    roster.unit.forEach((u, j) => {
      const c = people[96 + j];
      if (c === c.toLowerCase()) return;
      const n = seat[u]++;
      at[96 + j] = u === 0 ? [84 + n * 17 + (narrow ? 16 : 0), 210] : [unitX(u - 1) + 13 + n * 15.5, 33];
    });
    return at;
  }

  function draw(arm, t, envMax) {
    const p = arm.people[t], now = seats(p);
    let ill = 0;
    for (let k = 0; k < marks.length; k++) {
      const m = marks[k], c = p[k], st = c.toLowerCase(), on = c !== st;
      if (m.staff !== undefined) {
        if (st === "i" && !on) ill++;
        if (on) m.g.setAttribute("transform", `translate(${now[k].join(" ")})`);
        m.g.style.display = on ? "" : "none";
      } else m.g.style.display = c === "." ? "none" : "";
      if (c === m.last || c === ".") { m.last = c; continue; }
      m.last = c;
      m.dot.setAttribute("fill", COLOR[st]);
      m.dot.setAttribute("opacity", st === "s" ? .55 : st === "r" ? .38 : 1);
      m.halo.setAttribute("opacity", st === "i" ? .28 : 0);
      if (m.wall) m.wall.setAttribute("opacity", on ? 1 : 0);
    }
    away.textContent = ill ? `${ill} staff ill, not at work` : "";
    arm.env[t].forEach((e, u) => fills[u].setAttribute("width", (RES.w - 2) * Math.min(1, e / envMax)));
    // Infections of the last few shifts, fading, drawn where people were then.
    fill(lines);
    for (const [at, to, from, route] of arm.infections) {
      const age = t - at;
      if (age < 0 || age >= TRAIL) continue;
      const then = age ? seats(arm.people[at]) : now;
      const a = spots[from] || then[from], b = spots[to] || then[to], o = 1 - age / TRAIL;
      if (!b) continue;
      if (route === "env") {
        const u = to < 96 ? Math.floor(to / 32) : roster.unit[to - 96] - 1;
        if (u >= 0) lines.append(svg("line", {x1: Math.max(unitX(u) + 14, Math.min(b[0], unitX(u) + 138)), y1: RES.y, x2: b[0], y2: b[1], stroke: SURFACE, "stroke-width": 2, "stroke-dasharray": "4 3", opacity: o}));
      } else if (a) {
        lines.append(svg("line", {x1: a[0], y1: a[1], x2: b[0], y2: b[1], stroke: DIRECT, "stroke-width": 1.8, opacity: o}));
      }
      // Staff whose shift has ended since stay as a fading square.
      for (const k of [from, to]) if (k >= 96 && age && !now[k] && then[k]) lines.append(svg("rect", {x: then[k][0] - 4.6, y: then[k][1] - 4.6, width: 9.2, height: 9.2, rx: 1.8, fill: DIRECT, opacity: o}));
      if (to < 96 || !age) lines.append(svg("circle", {cx: b[0], cy: b[1], r: 7 + age, fill: "none", stroke: route === "env" ? SURFACE : DIRECT, "stroke-width": 1.6, opacity: o}));
    }
  }
  return {root, draw};
}

export function replay(data) {
  const names = data.arms;
  let season = data.seasons[0], t = 0, playing = false, visible = false, wide = null, shown = 0, timer = 0;
  const box = el("div", {class: "nr"});
  const note = el("p", {class: "nr-note"});
  const clock = el("span", {class: "nr-clock"});
  const pills = SHIFTS.map((s) => el("span", {text: s}));
  const play = el("button", {type: "button", class: "play", onclick: () => { toggle(!playing); }});
  const step = (d, label, text) => el("button", {type: "button", "aria-label": label, text, onclick: () => { toggle(false); go(t + d); }});
  const picks = data.seasons.map((s) => el("button", {type: "button", text: s.label, onclick: () => { choose(s); }}));
  const armPicks = names.map((n, k) => el("button", {type: "button", text: n, onclick: () => { shown = k; layout(); }}));
  const armRow = el("div", {class: "nr-row", role: "group", "aria-label": "Policy shown"}, armPicks);
  const homes = el("div", {class: "nr-homes"});
  const lines = el("div", {class: "nr-lines"});
  const scrub = el("input", {type: "range", class: "nr-scrub", min: 0, step: 1, "aria-label": "Shift", oninput: () => { toggle(false); go(+scrub.value); }});
  let views = [], cursor = null, xOf = null;

  function mark(kind, color) {
    return svg("svg", {viewBox: "0 0 18 14"}, kind === "circle" ? svg("circle", {cx: 9, cy: 7, r: 5, fill: color}) :
      kind === "square" ? svg("rect", {x: 4, y: 2, width: 10, height: 10, rx: 2, fill: color}) :
      kind === "room" ? svg("rect", {x: 4, y: 1, width: 10, height: 12, rx: 2, fill: "none", stroke: DIRECT, "stroke-width": 1.6}) :
      svg("line", {x1: 1, y1: 7, x2: 17, y2: 7, stroke: color, "stroke-width": 2.2, "stroke-dasharray": kind === "dash" ? "4 3" : null}));
  }
  const key = el("div", {class: "nr-key"},
    [["circle", COLOR.s, "susceptible"], ["circle", COLOR.e, "incubating"], ["circle", COLOR.i, "ill"], ["circle", COLOR.a, "shedding, no symptoms"],
      ["circle", COLOR.r, "immune"], ["square", "#7f8e9c", "staff at work"], ["room", "", "isolated"], ["line", DIRECT, "infected by a person"],
      ["dash", SURFACE, "infected from surfaces"]].map(([k, c, n]) => el("span", {}, mark(k, c), n)));

  function layout() {
    box.classList.toggle("wide", !!wide);
    armRow.style.display = wide ? "none" : "";
    armPicks.forEach((b, k) => b.setAttribute("aria-pressed", String(k === shown)));
    views = names.map((n, k) => {
      const h = home(data.roster, n, !wide), count = el("b"), unit = el("small"), banner = el("p", {class: "nr-banner"});
      const node = el("div", {class: "nr-home"}, el("h4", {}, el("span", {text: n}), el("span", {}, count, unit)), banner, h.root);
      return {node, count, unit, banner, draw: h.draw};
    });
    fill(homes, views.filter((v, k) => wide || k === shown).map((v) => v.node));
    drawLines();
    go(t);
  }

  // Cumulative cases under both policies; the shaded bars mark a declared outbreak.
  function drawLines() {
    const n = season.arms[0].people.length, W = wide ? 940 : 400, H = wide ? 170 : 190, m = {l: 40, r: wide ? 150 : 14, t: wide ? 10 : 34, b: 34};
    const top = Math.max(...season.arms.map((a) => a.cases[n - 1]), 5) * 1.06;
    const x = (i) => m.l + (W - m.l - m.r) * i / (n - 1), y = (v) => H - m.b - (H - m.t - m.b) * v / top;
    xOf = x;
    // The slider's thumb (16 pixels wide) follows the line in the chart.
    scrub.style.marginLeft = `calc(${100 * m.l / W}% - 8px)`;
    scrub.style.width = `calc(${100 * (W - m.l - m.r) / W}% + 16px)`;
    const root = svg("svg", {viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label":
      `Cases so far by day: ${names.map((a, k) => `${season.arms[k].cases[n - 1]} by the end with ${a.toLowerCase()}`).join(", ")}`});
    const tick = Math.max(1, [1, 2, 5, 10, 20, 50].find((d) => top / d <= 5));
    for (let v = 0; v <= top; v += tick) root.append(svg("line", {x1: m.l, x2: W - m.r, y1: y(v), y2: y(v), stroke: "#e7ecf0"}),
      svg("text", {x: m.l - 7, y: y(v) + 4, "font-size": 12, "text-anchor": "end", text: String(v)}));
    const every = n > 3 * 40 ? 10 : 5;
    for (let d = 0; 3 * d < n; d += every) root.append(svg("text", {x: x(3 * d), y: H - m.b + 16, "font-size": 12, "text-anchor": "middle", text: String(d)}));
    root.append(svg("text", {x: (m.l + W - m.r) / 2, y: H - 3, "font-size": 12.5, "text-anchor": "middle", text: "Day"}));
    const ends = season.arms.map((a) => y(a.cases[n - 1]));
    if (Math.abs(ends[0] - ends[1]) < 17) { const up = ends[0] <= ends[1] ? 0 : 1, mid = (ends[0] + ends[1]) / 2; ends[up] = mid - 9; ends[1 - up] = mid + 9; }
    season.arms.forEach((a, k) => {
      let d = "";
      a.cases.forEach((v, i) => { d += i ? `H${x(i).toFixed(1)}V${y(v).toFixed(1)}` : `M${x(i)} ${y(v)}`; });
      root.append(svg("path", {d, fill: "none", stroke: ARM[k], "stroke-width": 2.6}));
      if (wide) root.append(svg("text", {x: W - m.r + 8, y: ends[k] + 4, "font-size": 13, "font-weight": 700, style: `fill:${ARM[k] === "#7f8e9c" ? "#5b6873" : ARM[k]}`, text: `${names[k]}: ${a.cases[n - 1]}`}));
      else root.append(svg("text", {x: m.l + 4, y: 13 + 16 * k, "font-size": 13.5, "font-weight": 700, style: `fill:${k ? ARM[k] : "#5b6873"}`, text: `${names[k]}: ${a.cases[n - 1]} cases by the end`}));
    });
    cursor = svg("line", {y1: m.t, y2: H - m.b, stroke: "#e34948", "stroke-width": 1.8});
    root.append(cursor);
    const seek = (e) => { const r = root.getBoundingClientRect(); toggle(false);
      go(Math.round(((e.clientX - r.left) / r.width * W - m.l) / (W - m.l - m.r) * (n - 1))); };
    root.addEventListener("pointerdown", (e) => { seek(e); const up = () => { root.removeEventListener("pointermove", seek); }; root.addEventListener("pointermove", seek); window.addEventListener("pointerup", up, {once: true}); });
    fill(lines, root);
  }

  function go(i) {
    const n = season.arms[0].people.length;
    t = Math.max(0, Math.min(n - 1, i));
    const at = season.start + t - 1;
    clock.textContent = `Day ${Math.floor(t / 3)}`;
    pills.forEach((p, k) => p.classList.toggle("on", k === at % 3));
    scrub.max = n - 1; scrub.value = t;
    scrub.setAttribute("aria-valuetext", `Day ${Math.floor(t / 3)}, ${SHIFTS[at % 3]} shift: ${season.arms.map((a, k) => `${a.cases[t]} cases with ${names[k].toLowerCase()}`).join(", ")}`);
    views.forEach((v, k) => {
      const a = season.arms[k], on = a.declared[t] === "1";
      const before = a.declared.slice(0, t).includes("1");
      v.count.textContent = a.cases[t];
      v.unit.textContent = a.cases[t] === 1 ? " case so far" : " cases so far";
      v.banner.classList.toggle("on", on);
      v.banner.textContent = on ? (k ? "Outbreak declared: measures on" : "Outbreak declared: nothing changes") :
        before ? (k ? "Outbreak over: measures off" : "Outbreak over") : "No outbreak declared";
      if (wide || k === shown) v.draw(a, t, season.envMax);
    });
    if (cursor) { cursor.setAttribute("x1", xOf(t)); cursor.setAttribute("x2", xOf(t)); }
    if (t === n - 1) toggle(false);
  }
  function tick() { timer = 0; if (!playing || !visible) return; go(t + 1); if (playing) timer = setTimeout(tick, STEP_MS); }
  function toggle(on) {
    if (on && t >= season.arms[0].people.length - 1) t = 0;
    playing = on; play.textContent = playing ? "Pause" : "Play";
    clearTimeout(timer); timer = 0;
    if (playing) timer = setTimeout(tick, STEP_MS);
  }
  function choose(s) {
    season = s; t = 0;
    picks.forEach((b, k) => b.setAttribute("aria-pressed", String(data.seasons[k] === s)));
    note.textContent = s.note;
    if (wide !== null) layout();
    toggle(!reducedMotion());
    if (reducedMotion()) go(season.still);
  }

  box.append(el("style", {text: CSS}),
    el("div", {class: "nr-row nr-pick", role: "group", "aria-label": "Season"}, picks, note),
    el("div", {class: "nr-row"}, play, step(-1, "Back one shift", "‹"), step(1, "Forward one shift", "›"), clock, el("span", {class: "nr-shifts"}, pills)),
    armRow, homes, key, lines, scrub);
  choose(season);
  onVisible(box, (v) => { visible = v; if (v && playing && !timer) timer = setTimeout(tick, STEP_MS); });
  onWidth(box, (w) => { const now = w >= 720; if (now !== wide) { wide = now; layout(); } });
  return box;
}
