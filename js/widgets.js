// Interactive figures. Each function returns an element which redraws itself,
// so a chapter only needs, in an ojs chunk,
//   import {explorer} from "./js/widgets.js"
//   explorer({Plot, Inputs}, spec)
// where spec comes from widget_data() in R/book.R.

import { colours } from "./colours.js";
import { binomialPmf, distributions } from "./distributions.js";
import { themedPlot } from "./theme.js";

const POINTS = 400;

// ---- Helpers ----

function element(tag, className, ...children) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  node.append(...children);
  return node;
}

const format = (x) =>
  Number.isFinite(x)
    ? String(Math.abs(x) >= 1000 ? Math.round(x) : +x.toPrecision(3))
    : x > 0 ? "∞" : "–";

const code = (spec, parameters) =>
  `${spec.constructor}(${spec.parameters
    .map((p) => `${p.name} = ${parameters[p.name]}`)
    .join(", ")})`;

// The slider has a limited range, but any positive value can be typed in the box
function parameterInputs(Inputs, spec) {
  const valid = (box, p) => box.valueAsNumber > 0 || box.valueAsNumber === p.range[0];
  const inputs = spec.parameters.map((p) => {
    const title = p.title ?? p.name;
    const input = Inputs.range(p.range, {
      value: p.default,
      step: p.step,
      label: `${title[0].toUpperCase()}${title.slice(1)} ${p.label}`,
      validate: (box) => valid(box, p),
    });
    input.noValidate = true; // or Enter would reject values between the steps
    const box = input.querySelector("input[type=number]");
    box.min = 0;
    box.removeAttribute("max");
    return input;
  });
  // The value of an input is limited to the range of its slider, so read the box.
  // Keep the last valid value while the box is empty or being edited
  const current = {};
  const values = () => {
    spec.parameters.forEach((p, i) => {
      const box = inputs[i].querySelector("input[type=number]");
      if (valid(box, p)) current[p.name] = box.valueAsNumber;
    });
    return { ...current };
  };
  values();
  return { inputs, values };
}

// Axes which are rescaled to suit the parameters, unless they have been fixed
function fixableAxes(Inputs) {
  const fix = Inputs.toggle({ label: "Fix axes", value: false });
  let current;
  const axes = (rescaled) => {
    if (!fix.value || !current) current = rescaled();
    return current;
  };
  return { fix, axes };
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

function curve(f, [lower, upper]) {
  return Array.from({ length: POINTS + 1 }, (_, i) => {
    // Start just above 0, where a density can be infinite
    const x = lower + (upper - lower) * Math.max(i / POINTS, 1e-4);
    return { x, y: Math.min(f(x), 1e6) };
  });
}

// The values of a mass function at the integers on an axis
function mass(f, [lower, upper]) {
  const first = Math.ceil(lower);
  const count = Math.floor(upper) - first + 1;
  const step = Math.ceil(count / POINTS); // more spikes than this would overlap
  return Array.from({ length: Math.ceil(count / step) }, (_, i) => ({
    x: first + i * step,
    y: f(first + i * step),
  }));
}

const spikes = (Plot, values, stroke) => [
  Plot.ruleX(values, { x: "x", y1: 0, y2: "y", stroke, strokeWidth: 2.5, clip: true }),
  Plot.dot(values, { x: "x", y: "y", fill: stroke, r: 3.5, clip: true }),
];

function lineKey(colour) {
  const key = element("span", "widget-key");
  key.style.borderTop = `3px solid ${colour}`;
  return key;
}

function dotKey(colour) {
  const key = element("span", "widget-dot");
  key.style.background = colour;
  return key;
}

// ---- Density or mass function, with sliders for the parameters ----

export function explorer({ Plot, Inputs }, spec) {
  const dist = distributions[spec.name];
  const { inputs, values } = parameterInputs(Inputs, spec);
  const { fix, axes } = fixableAxes(Inputs);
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

    const { xlim, top } = axes(() => {
      // Start at 0 until the mean is 8 standard deviations away, then move
      // gradually to the lower tail. (With no variation, the weight is NaN)
      const weight = Math.min(1, Math.max(0, mean / (8 * dist.sd(par)) - 1)) || 0;
      const lower = weight * dist.quantile(0.005, par);
      let upper = dist.quantile(0.995, par);
      if (spec.discrete && upper === 0) upper = 1; // all the probability is at 0
      // A density which is infinite at the mode has to be cut off somewhere
      const peak = f(mode);
      return {
        xlim: [lower, upper],
        top: 1.08 * (Number.isFinite(peak) ? peak : f(0.02 * upper)),
      };
    });
    // The averages of a count often coincide, so they are marked by points in
    // separate rows below the axis, not by lines
    const ylim = [spec.discrete ? -0.15 * top : 0, top];

    const marks = [
      { name: "Mean", x: mean, colour: colours.mean },
      { name: "Median", x: median, colour: colours.median },
      { name: "Mode", x: mode, colour: colours.mode },
    ].sort((a, b) => a.x - b.x); // so the legend matches the order of the lines
    const { width, height } = plotSize(plots);
    const density = themedPlot(Plot, {
      width,
      height,
      ariaLabel: `Probability ${spec.discrete ? "mass" : "density"} function`,
      ariaDescription: `${spec.discrete ? "Probabilities" : "Density"} of ${code(spec, par)}`,
      x: { domain: xlim, label: "x" },
      y: { domain: ylim, label: spec.discrete ? "Probability f(x)" : "Density f(x)" },
      marks: spec.discrete
        ? [
            ...spikes(Plot, mass(f, xlim), colours.curve),
            ...marks.map((m, i) =>
              Plot.dot([m.x], {
                x: (d) => d,
                y: () => -0.05 * (i + 1) * top,
                fill: m.colour,
                r: 4.5,
                clip: true,
              })
            ),
          ]
        : [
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
          ],
    });
    plots.replaceChildren(density);

    call.textContent = code(spec, par);
    summary.replaceChildren(
      ...marks.map((m) =>
        element(
          "span",
          "",
          spec.discrete ? dotKey(m.colour) : lineKey(m.colour),
          `${m.name} ${format(m.x)}`
        )
      ),
      element("span", "", `Standard deviation ${format(dist.sd(par))}`)
    );
  }

  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", ...inputs, fix),
    call,
    plots,
    summary
  );
  return connect(root, [...inputs, fix], draw);
}

// ---- Hazard function, with sliders for the parameters ----

export function hazard({ Plot, Inputs }, spec) {
  const dist = distributions[spec.name];
  const { inputs, values } = parameterInputs(Inputs, spec);
  const { fix, axes } = fixableAxes(Inputs);
  const plots = element("div", "");
  const call = element("code", "widget-code");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");

  function draw() {
    const par = values();
    const h = (x) => dist.pdf(x, par) / dist.survival(x, par);
    const limit = dist.hazardLimit(par);
    const { xlim, ylim } = axes(() => ({
      xlim: [0, dist.quantile(0.999, par)],
      ylim: [0, 2 * limit],
    }));
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Hazard function",
        ariaDescription: `Hazard of ${code(spec, par)}, with limit ${format(limit)}`,
        x: { domain: xlim, label: "x" },
        y: { domain: ylim, label: "Hazard h(x)" },
        marks: [
          Plot.ruleY([limit], { stroke: colours.reference, clip: true }),
          Plot.line(curve(h, xlim), {
            x: "x",
            y: "y",
            stroke: colours.curve,
            strokeWidth: 2.5,
            clip: true,
          }),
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
    element("div", "widget-controls", ...inputs, fix),
    call,
    plots,
    summary
  );
  return connect(root, [...inputs, fix], draw);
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
    const timeline = themedPlot(Plot, {
      width,
      height: 100,
      ariaLabel: "Events in the latest simulation",
      x: { domain: xlim, label: "Time" },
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
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Histogram of the simulated waiting times",
      ariaDescription: `${times.length} simulations, with the Gamma(${alpha}, 1) density`,
      x: { domain: xlim, label: "Total waiting time" },
      y: { domain: [0, top], label: "Density" },
      marks: [
        Plot.rect(bins, {
          x1: "x1",
          x2: "x2",
          y1: 0,
          y2: "y",
          fill: colours.area,
          fillOpacity: 0.6,
          shapeRendering: "crispEdges",
          clip: true,
        }),
        Plot.line(line, { x: "x", y: "y", stroke: colours.curve, strokeWidth: 2.5 }),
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

// ---- The area under a density as the height of the cdf ----

export function densityCdf({ Plot, Inputs }) {
  const { pdf, cdf } = distributions.gamma;
  const par = { shape: 3, rate: 1 };
  const xlim = [0, 12];
  const value = Inputs.range(xlim, { value: 3, step: 0.1, label: "Value x" });
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");

  function draw() {
    const x = value.value;
    const probability = cdf(x, par);
    const { width, height } = plotSize(plots);
    const panel = (f, ylim, label, ariaLabel, mark) =>
      themedPlot(Plot, {
        width,
        height: 0.8 * height,
        ariaLabel,
        x: { domain: xlim, label: "x" },
        y: { domain: ylim, label },
        marks: [
          mark,
          Plot.line(curve(f, xlim), {
            x: "x",
            y: "y",
            stroke: colours.curve,
            strokeWidth: 2.5,
          }),
        ],
      });
    const density = (z) => pdf(z, par);
    plots.replaceChildren(
      panel(
        density,
        [0, 0.3],
        "Density f(x)",
        "Density, with the area to the left of x shaded",
        Plot.areaY(x > 0 ? curve(density, [0, x]) : [], {
          x: "x",
          y: "y",
          fill: colours.area,
        })
      ),
      panel(
        (z) => cdf(z, par),
        [0, 1],
        "Cdf F(x)",
        "Cdf, with its height at x",
        Plot.ruleX([x], {
          y1: 0,
          y2: probability,
          stroke: colours.area,
          strokeWidth: 4,
        })
      )
    );
    summary.replaceChildren(
      element("span", "", `Density f(x) = ${pdf(x, par).toFixed(3)}`),
      element("span", "", `Area = F(x) = ${probability.toFixed(3)}`)
    );
  }

  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", value),
    plots,
    summary
  );
  return connect(root, [value], draw);
}

// ---- Location, scale and shape, using a shifted gamma distribution ----

export function locationScale({ Plot, Inputs }) {
  const { pdf } = distributions.gamma;
  const location = Inputs.range([-4, 4], { value: 2, step: 0.1, label: "Location μ" });
  const scale = Inputs.range([0.5, 2], { value: 1.5, step: 0.1, label: "Scale σ" });
  const shape = Inputs.range([2, 6], { value: 3, step: 0.1, label: "Shape α" });
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");
  const xlim = [-4, 16];

  function draw() {
    const [mu, sigma, alpha] = [location, scale, shape].map((input) => input.value);
    const { width, height } = plotSize(plots);
    const line = (m, s, stroke, strokeWidth) =>
      Plot.line(
        curve((x) => pdf(x - m, { shape: alpha, rate: 1 / s }), xlim),
        { x: "x", y: "y", stroke, strokeWidth, clip: true }
      );
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density with a location, scale and shape parameter",
        ariaDescription: `Location ${mu}, scale ${sigma} and shape ${alpha}`,
        x: { domain: xlim, label: "x" },
        y: { domain: [0, 0.75], label: "Density f(x)" },
        marks: [line(0, 1, colours.reference, 1.5), line(mu, sigma, colours.curve, 2.5)],
      })
    );
    summary.replaceChildren(
      element("span", "", `Mean ${format(mu + sigma * alpha)}`),
      element("span", "", `Standard deviation ${format(sigma * Math.sqrt(alpha))}`),
      element("span", "", `Skewness ${format(2 / Math.sqrt(alpha))}`)
    );
  }

  const inputs = [location, scale, shape];
  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", ...inputs),
    plots,
    summary
  );
  return connect(root, inputs, draw);
}

// ---- Poisson variables as the number of events in an interval ----

export function eventCounts({ Plot, Inputs }) {
  const { pdf } = distributions.poisson;
  const rate = Inputs.range([0.5, 15], { value: 4, step: 0.1, label: "Rate λ" });
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => add(1, n)],
      ["Simulate 500 times", (n) => add(500, n)],
      ["Start again", () => ((counts = []), (events = []), 0)],
    ],
    { value: 0 }
  );
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");
  let counts = []; // from each simulation
  let events = []; // times, from the latest

  function add(n, total) {
    for (let i = 0; i < n; i++) {
      events = [];
      let time = 0;
      while ((time += -Math.log(1 - Math.random()) / rate.value) < 1) events.push(time);
      counts.push(events.length);
    }
    return total + n;
  }

  function draw() {
    const lambda = rate.value;
    const xlim = [0, 30];
    const { width, height } = plotSize(plots);
    const timeline = themedPlot(Plot, {
      width,
      height: 100,
      ariaLabel: "Events in the latest simulation",
      x: { domain: [0, 1], label: "Time" },
      marks: [
        Plot.ruleY([0], { x1: 0, x2: 1, stroke: "#999", strokeWidth: 3 }),
        Plot.dot(events, { x: (d) => d, y: () => 0, r: 6, fill: colours.event }),
      ],
    });
    const n = counts.length;
    const tally = Array(xlim[1] + 1).fill(0);
    counts.forEach((count) => count <= xlim[1] && tally[count]++);
    const bars = tally.map((count, x) => ({
      x1: x - 0.4,
      x2: x + 0.4,
      y: count / Math.max(n, 1),
    }));
    const values = mass((x) => pdf(x, { lambda }), xlim);
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Proportions of the simulated counts",
      ariaDescription: `${n} simulations, with the Poisson(${lambda}) probabilities`,
      x: { domain: xlim, label: "Number of events" },
      y: { domain: [0, 1.3 * Math.max(...values.map((d) => d.y))], label: "Proportion" },
      marks: [
        Plot.rect(bars, {
          x1: "x1",
          x2: "x2",
          y1: 0,
          y2: "y",
          fill: colours.area,
          fillOpacity: 0.6,
          clip: true,
        }),
        Plot.dot(values, { x: "x", y: "y", fill: colours.curve, r: 4 }),
      ],
    });
    plots.replaceChildren(timeline, histogram);
    if (n === 0) {
      summary.textContent = "Press a button to simulate.";
      return;
    }
    const mean = counts.reduce((a, b) => a + b) / n;
    summary.textContent =
      `${n} simulation${n === 1 ? "" : "s"}, with ${events.length} ` +
      `event${events.length === 1 ? "" : "s"} in the latest. ` +
      `Average number of events ${format(mean)}; the mean of the distribution is λ = ${lambda}.`;
  }

  // Earlier simulations were for a different rate
  rate.addEventListener("input", () => {
    counts = [];
    events = [];
  });
  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", rate, buttons),
    plots,
    summary
  );
  return connect(root, [rate, buttons], draw);
}

// ---- Binomial distributions approaching a Poisson ----

export function binomialLimit({ Plot, Inputs }) {
  const { pdf } = distributions.poisson;
  const mean = Inputs.range([0.5, 8], { value: 4, step: 0.1, label: "Mean λ" });
  const size = Inputs.range([10, 200], { value: 10, step: 1, label: "Trials n" });
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");
  const xlim = [0, 20];

  function draw() {
    const lambda = mean.value;
    const n = size.value;
    const p = lambda / n;
    const binomial = mass((x) => binomialPmf(x, n, p), xlim);
    const poisson = mass((x) => pdf(x, { lambda }), xlim);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Binomial and Poisson probabilities",
        ariaDescription: `Binomial with ${n} trials, and Poisson, both with mean ${lambda}`,
        x: { domain: xlim, label: "x" },
        y: {
          domain: [0, 1.08 * Math.max(...[...binomial, ...poisson].map((d) => d.y))],
          label: "Probability f(x)",
        },
        marks: [
          ...spikes(Plot, binomial, colours.curve),
          Plot.dot(poisson, {
            x: "x",
            y: "y",
            r: 5,
            stroke: colours.reference,
            strokeWidth: 1.5,
          }),
        ],
      })
    );
    const key = element("span", "widget-dot");
    key.style.border = `1.5px solid ${colours.reference}`;
    summary.replaceChildren(
      element("span", "", dotKey(colours.curve), `Binomial(${n}, ${format(p)})`),
      element("span", "", key, `Poisson(${lambda})`),
      element("span", "", `Variances ${format(lambda * (1 - p))} and ${format(lambda)}`)
    );
  }

  const root = element(
    "div",
    "widget",
    element("div", "widget-controls", mean, size),
    plots,
    summary
  );
  return connect(root, [mean, size], draw);
}
