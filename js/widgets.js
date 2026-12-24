// Interactive figures. Each function returns an element which redraws itself,
// so a chapter only needs, in an ojs chunk,
//   import {explorer} from "./js/widgets.js"
//   explorer({Plot, Inputs}, spec)
// where spec comes from widget_data() in R/book.R.

import { colours } from "./colours.js";
import { distributions } from "./distributions.js";

const POINTS = 400;

// ---- Helpers ----

function element(tag, className, ...children) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  node.append(...children);
  return node;
}

const format = (x) =>
  Number.isFinite(x) ? String(+x.toPrecision(3)) : x > 0 ? "∞" : "–";

const code = (spec, parameters) =>
  `${spec.constructor}(${spec.parameters
    .map((p) => `${p.name} = ${+parameters[p.name].toFixed(2)}`)
    .join(", ")})`;

function parameterInputs(Inputs, spec) {
  const inputs = spec.parameters.map((p) =>
    Inputs.range(p.range, {
      value: p.default,
      step: p.step,
      label: `${p.name[0].toUpperCase()}${p.name.slice(1)} ${p.label}`,
    })
  );
  return {
    inputs,
    values: () =>
      Object.fromEntries(spec.parameters.map((p, i) => [p.name, inputs[i].value])),
  };
}

// Redraw when an input changes, or when the width of the figure does
function connect(root, inputs, draw) {
  inputs.forEach((input) => input.addEventListener("input", draw));
  let width = 0;
  new ResizeObserver(([entry]) => {
    if (Math.abs(entry.contentRect.width - width) > 1) {
      width = entry.contentRect.width;
      draw();
    }
  }).observe(root);
  return root;
}

function plotSize(plots) {
  const width = plots.clientWidth || 700;
  return { width, height: Math.min(300, 0.6 * width) };
}

const plotOptions = {
  style: { fontFamily: "Fira Sans, sans-serif", fontSize: "13px" },
  marginLeft: 46,
  marginBottom: 38,
};

function curve(f, [lower, upper]) {
  return Array.from({ length: POINTS + 1 }, (_, i) => {
    // Start just above 0, where a density can be infinite
    const x = lower + (upper - lower) * Math.max(i / POINTS, 1e-4);
    return { x, y: Math.min(f(x), 1e6) };
  });
}

// ---- Density, with sliders for the parameters ----

export function explorer({ Plot, Inputs }, spec) {
  const dist = distributions[spec.name];
  const { inputs, values } = parameterInputs(Inputs, spec);
  const rescale = Inputs.toggle({ label: "Rescale axes", value: false });
  const plots = element("div", "");
  const call = element("code", "widget-code");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");

  function draw() {
    const par = values();
    const f = (x) => dist.pdf(x, par);
    const mean = dist.mean(par);
    const median = dist.quantile(0.5, par);
    const mode = dist.mode(par);

    let { x: xlim, y: ylim } = spec.figure;
    if (rescale.value) {
      xlim = [0, dist.quantile(0.995, par)];
      const top = mode > 0 ? f(mode) : f(dist.quantile(0.1, par));
      ylim = [0, 1.08 * top];
    }

    const marks = [
      { name: "Mean", x: mean, colour: colours.mean },
      { name: "Median", x: median, colour: colours.median },
      { name: "Mode", x: mode, colour: colours.mode },
    ];
    const { width, height } = plotSize(plots);
    const density = Plot.plot({
      ...plotOptions,
      width,
      height,
      ariaLabel: "Probability density function",
      ariaDescription: `Density of ${code(spec, par)}`,
      x: { domain: xlim, label: "x" },
      y: { domain: ylim, label: "Density f(x)", grid: true },
      marks: [
        ...marks.map((m) =>
          Plot.ruleX([m.x], {
            stroke: m.colour,
            strokeWidth: 2,
            clip: true,
          })
        ),
        Plot.line(curve(f, xlim), {
          x: "x",
          y: "y",
          stroke: colours.curve,
          strokeWidth: 2.5,
          clip: true,
        }),
        Plot.ruleY([0]),
      ],
    });
    plots.replaceChildren(density);

    call.textContent = code(spec, par);
    summary.replaceChildren(
      ...marks.map((m) => {
        const key = element("span", "widget-key");
        key.style.borderTop = `3px solid ${m.colour}`;
        return element("span", "", key, `${m.name} ${format(m.x)}`);
      }),
      element("span", "", `Standard deviation ${format(dist.sd(par))}`)
    );
  }

  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", ...inputs, rescale),
    call,
    plots,
    summary
  );
  return connect(root, [...inputs, rescale], draw);
}

// ---- Hazard function, with sliders for the parameters ----

export function hazard({ Plot, Inputs }, spec) {
  const dist = distributions[spec.name];
  const { inputs, values } = parameterInputs(Inputs, spec);
  const rescale = Inputs.toggle({ label: "Rescale axes", value: false });
  const plots = element("div", "");
  const call = element("code", "widget-code");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");

  function draw() {
    const par = values();
    const h = (x) => dist.pdf(x, par) / dist.survival(x, par);
    const limit = dist.hazardLimit(par);
    let { x: xlim, hazard: ylim } = spec.figure;
    if (rescale.value) {
      xlim = [0, dist.quantile(0.999, par)];
      ylim = [0, 2 * limit];
    }
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      Plot.plot({
        ...plotOptions,
        width,
        height,
        ariaLabel: "Hazard function",
        ariaDescription: `Hazard of ${code(spec, par)}, with limit ${format(limit)}`,
        x: { domain: xlim, label: "x" },
        y: { domain: ylim, label: "Hazard h(x)", grid: true },
        marks: [
          Plot.ruleY([limit], { stroke: colours.reference, clip: true }),
          Plot.line(curve(h, xlim), {
            x: "x",
            y: "y",
            stroke: colours.curve,
            strokeWidth: 2.5,
            clip: true,
          }),
          Plot.ruleY([0]),
        ],
      })
    );
    call.textContent = code(spec, par);
    const key = element("span", "widget-key");
    key.style.borderTop = `2px solid ${colours.reference}`;
    summary.replaceChildren(element("span", "", key, `Limit ${format(limit)}`));
  }

  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", ...inputs, rescale),
    call,
    plots,
    summary
  );
  return connect(root, [...inputs, rescale], draw);
}

// ---- Probability of an interval, shown as a shaded area ----

export function probability({ Plot, Inputs }, spec, { lower = 1, upper = 4 } = {}) {
  const dist = distributions[spec.name];
  const { inputs, values } = parameterInputs(Inputs, spec);
  const [min, max] = spec.figure.x;
  const from = Inputs.range([min, max], { value: lower, step: 0.1, label: "From a" });
  const to = Inputs.range([min, max], { value: upper, step: 0.1, label: "To b" });
  const plots = element("div", "");
  const call = element("code", "widget-code");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");

  function draw() {
    const par = values();
    const f = (x) => dist.pdf(x, par);
    const [a, b] = [from.value, to.value];
    const p = Math.max(0, dist.cdf(b, par) - dist.cdf(a, par));
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      Plot.plot({
        ...plotOptions,
        width,
        height,
        ariaLabel: "Density with the area between a and b shaded",
        ariaDescription: `The shaded area is ${p.toFixed(3)}`,
        x: { domain: spec.figure.x, label: "x" },
        y: { domain: spec.figure.y, label: "Density f(x)", grid: true },
        marks: [
          b > a
            ? Plot.areaY(curve(f, [a, b]), {
                x: "x",
                y: "y",
                fill: colours.area,
                fillOpacity: 0.6,
                clip: true,
              })
            : null,
          Plot.line(curve(f, spec.figure.x), {
            x: "x",
            y: "y",
            stroke: colours.curve,
            strokeWidth: 2.5,
            clip: true,
          }),
          Plot.ruleY([0]),
        ],
      })
    );
    call.textContent =
      `dist <- ${code(spec, par)}\n` + `cdf(dist, ${b}) - cdf(dist, ${a})`;
    summary.textContent =
      b < a ? "Choose b larger than a." : `P(${a} < X ≤ ${b}) = ${p.toFixed(4)}`;
  }

  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", ...inputs, from, to),
    call,
    plots,
    summary
  );
  return connect(root, [...inputs, from, to], draw);
}

// ---- Gamma variables as the waiting time for several events ----

export function waitingTimes({ Plot, Inputs }) {
  const { pdf } = distributions.gamma;
  const events = Inputs.range([1, 10], {
    value: 3,
    step: 1,
    label: "Events α",
  });
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => add(1, n)],
      ["Simulate 500 times", (n) => add(500, n)],
      ["Start again", () => ((times = []), (gaps = []), 0)],
    ],
    { value: 0 }
  );
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");
  let times = [];
  let gaps = [];

  function add(n, total) {
    for (let i = 0; i < n; i++) {
      gaps = Array.from({ length: events.value }, () => -Math.log(1 - Math.random()));
      times.push(gaps.reduce((a, b) => a + b));
    }
    return total + n;
  }

  function draw() {
    const alpha = events.value;
    const xlim = [0, 20];
    const { width, height } = plotSize(plots);
    let end = 0;
    const segments = gaps.map((gap) => ({ from: end, to: (end += gap) }));
    const timeline = Plot.plot({
      ...plotOptions,
      width,
      height: 88,
      ariaLabel: "Events in the latest simulation",
      x: { domain: xlim, label: "Time" },
      y: { domain: [-1, 1], axis: null },
      marks: [
        Plot.ruleY(segments, {
          y: 0,
          x1: "from",
          x2: "to",
          stroke: (d, i) => (i % 2 ? "#999" : "#444"),
          strokeWidth: 5,
          clip: true,
        }),
        Plot.dot(segments, {
          x: "to",
          y: 0,
          r: 6,
          fill: (d, i) => (i === segments.length - 1 ? colours.event : "#fff"),
          stroke: colours.event,
          strokeWidth: 2,
          clip: true,
        }),
      ],
    });
    // Histogram on the density scale
    const binWidth = 0.5;
    const counts = Array(xlim[1] / binWidth).fill(0);
    times.forEach((t) => t < xlim[1] && counts[Math.floor(t / binWidth)]++);
    const bins = counts.map((count, i) => ({
      x1: i * binWidth,
      x2: (i + 1) * binWidth,
      y: count / (Math.max(times.length, 1) * binWidth),
    }));
    const line = curve((x) => pdf(x, { shape: alpha, rate: 1 }), xlim);
    const top = 1.25 * Math.max(...line.map((d) => d.y));
    const histogram = Plot.plot({
      ...plotOptions,
      width,
      height,
      ariaLabel: "Histogram of the simulated waiting times",
      ariaDescription: `${times.length} simulations, with the Gamma(${alpha}, 1) density`,
      x: { domain: xlim, label: "Total waiting time" },
      y: { domain: [0, top], label: "Density", grid: true },
      marks: [
        Plot.rect(bins, {
          x1: "x1",
          x2: "x2",
          y1: 0,
          y2: "y",
          fill: colours.area,
          fillOpacity: 0.6,
          inset: 0.5,
          clip: true,
        }),
        Plot.line(line, { x: "x", y: "y", stroke: colours.curve, strokeWidth: 2.5 }),
        Plot.ruleY([0]),
      ],
    });
    plots.replaceChildren(timeline, histogram);
    const n = times.length;
    summary.textContent =
      n === 0
        ? "Press a button to simulate."
        : `${n} simulation${n === 1 ? "" : "s"}. ` +
          `Average waiting time ${format(times.reduce((a, b) => a + b) / n)}; ` +
          `the mean of the distribution is α/β = ${alpha}.`;
  }

  // Earlier simulations were for a different number of events
  events.addEventListener("input", () => {
    times = [];
    gaps = [];
  });
  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", events, buttons),
    plots,
    summary
  );
  return connect(root, [events, buttons], draw);
}
