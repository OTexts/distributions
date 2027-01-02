// Interactive figures. Each function returns an element which redraws itself,
// so a chapter only needs, in an ojs chunk,
//   import {explorer} from "./js/widgets.js"
//   explorer({Plot, Inputs}, spec)
// where spec comes from widget_data() in R/book.R.

import { colours } from "./colours.js";
import { binomialPmf, convolutions, dirichletLevels, dirichletLogPdf, distributions, dnorm, lgamma, multinomialPmf, noncentralFPdf, noncentralFUpper, normalMixtureSummary, pgamma, variableSums } from "./distributions.js";
import { sumHistogram } from "./simulate.js";
import { themedPlot } from "./theme.js";

const POINTS = 400;

// ---- Helpers, some of which are also used in lookup.js ----

export function element(tag, className, ...children) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  node.append(...children);
  return node;
}

export const format = (x) =>
  Number.isFinite(x)
    ? String(Math.abs(x) >= 1000 ? Math.round(x) : +x.toPrecision(3))
    : x > 0 ? "∞" : "–";

export const code = (spec, parameters) =>
  `${spec.constructor}(${spec.parameters
    .map((p) => `${p.name} = ${parameters[p.name]}`)
    .join(", ")})`;

// The values which each type of parameter can take. Most must be positive
export const allowed = {
  positive: (value) => value > 0,
  real: (value) => Number.isFinite(value),
  probability: (value) => value > 0 && value <= 1,
  count: (value) => value > 0 && Number.isInteger(value),
  power: (value) => value > 1 && value < 2, // of a Tweedie distribution
};

// The slider has a limited range, but any allowed value can be typed in the box
export function parameterInputs(Inputs, spec) {
  const valid = ({ valueAsNumber: value }, p) =>
    allowed[p.type ?? "positive"](value) || value === p.range[0];
  const inputs = spec.parameters.map((p) => {
    const title = p.title ?? p.name;
    const input = Inputs.range(p.range, {
      value: p.default,
      step: p.step,
      label: `${title[0].toUpperCase()}${title.slice(1)} ${p.label}`,
      validate: (box) => valid(box, p),
    });
    input.noValidate = true; // or Enter would reject values between the steps
    // The label is only for the box
    const slider = input.querySelector("input[type=range]");
    slider.setAttribute("aria-label", input.querySelector("label").textContent);
    const box = input.querySelector("input[type=number]");
    if (p.type === "real") box.removeAttribute("min");
    else box.min = p.type === "power" ? 1 : 0;
    if (p.type === "probability") box.max = 1;
    else if (p.type === "power") box.max = 2;
    else box.removeAttribute("max");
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

// Axes which are rescaled to suit the parameters, unless they have been fixed. If
// they start fixed, `current` gives their limits. This is for distributions which
// would otherwise look the same whatever the parameters
function fixableAxes(Inputs, current) {
  const fix = Inputs.toggle({ label: "Fix axes", value: current !== undefined });
  const axes = (rescaled) => {
    if (!fix.value || !current) current = rescaled();
    return current;
  };
  return { fix, axes };
}

// Redraw when an input changes, or when the width of the figure does
export function connect(root, inputs, draw) {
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

export function plotSize(plots) {
  const width = plots.clientWidth || 700;
  return { width, height: Math.min(300, 0.6 * width) };
}

export function curve(f, [lower, upper]) {
  return Array.from({ length: POINTS + 1 }, (_, i) => {
    // Start just above 0, where a density can be infinite
    const x = lower + (upper - lower) * Math.max(i / POINTS, 1e-4);
    return { x, y: Math.min(f(x), 1e6) };
  });
}

// The values of a mass function at the integers on an axis
export function mass(f, [lower, upper]) {
  const first = Math.ceil(lower);
  const count = Math.floor(upper) - first + 1;
  const step = Math.ceil(count / POINTS); // more spikes than this would overlap
  return Array.from({ length: Math.ceil(count / step) }, (_, i) => ({
    x: first + i * step,
    y: f(first + i * step),
  }));
}

// The part of the horizontal axis needed for a distribution
export function limits(dist, par, discrete) {
  let [lower, upper] = dist.axis?.(par) ?? [dist.quantile(0.005, par), dist.quantile(0.995, par)];
  if (lower > 0 && lower < 0.3 * upper) lower = 0;
  if (discrete && upper === lower) upper = lower + 1; // all the probability is at one value
  return [lower, upper];
}

// The height needed to draw a density or mass function, given its values over the limits. A
// density which is infinite somewhere has to be cut off
export function highest(dist, par, discrete, [lower, upper], values) {
  const f = (x) => dist.pdf(x, par);
  const heights = [dist.mode(par)].flat().map(f);
  const zero = dist.zero?.(par); // P(X = 0), for a mixed distribution
  const smooth = heights.length > 0 && heights.every(Number.isFinite) && zero === undefined;
  if (discrete || smooth) {
    return Math.max(...heights.filter(Number.isFinite), ...values.map((d) => d.y));
  }
  const inside = curve(f, [lower + 0.02 * (upper - lower), upper - 0.02 * (upper - lower)]);
  return Math.max(zero ?? 0, ...inside.map((d) => d.y));
}

const spikes = (Plot, values, stroke) => [
  Plot.ruleX(values, { x: "x", y1: 0, y2: "y", stroke, strokeWidth: 2.5, clip: true }),
  Plot.dot(values, { x: "x", y: "y", fill: stroke, r: 3.5, clip: true }),
];

export function lineKey(colour) {
  const key = element("span", "widget-key");
  key.style.borderTop = `3px solid ${colour}`;
  return key;
}

export function dotKey(colour) {
  const key = element("span", "widget-dot");
  key.style.background = colour;
  return key;
}

// The mean, median and mode are marked by points just below zero. They often coincide,
// so the points have different sizes, with the smallest on top. The vertical axis should
// start at -0.05 * top
const averagePoints = (Plot, averages, top) =>
  Object.entries({ Mean: 7, Median: 5, Mode: 3 }).map(([name, r]) =>
    Plot.dot(averages.filter((a) => a.name === name), {
      x: "x",
      y: () => -0.05 * top,
      fill: "colour",
      r,
      clip: true,
    })
  );

// ---- Density or mass function, with sliders for the parameters ----

export function explorer({ Plot, Inputs }, spec) {
  const dist = distributions[spec.name];
  const { inputs, values } = parameterInputs(Inputs, spec);
  const { fix, axes } = fixableAxes(
    Inputs,
    spec.axes && { xlim: spec.axes.xlim, top: spec.axes.ylim[1] }
  );
  const plots = element("div", "");
  const call = element("code", "widget-code");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");

  function draw() {
    const par = values();
    if (dist.valid && !dist.valid(par)) {
      call.textContent = code(spec, par);
      plots.replaceChildren();
      summary.textContent = "There is no distribution with these parameters.";
      return;
    }
    const f = (x) => dist.pdf(x, par);
    const mean = dist.mean(par);
    const median = dist.quantile(0.5, par);
    const modes = [dist.mode(par)].flat();
    const zero = dist.zero?.(par); // P(X = 0), for a mixed distribution

    const { xlim, top } = axes(() => {
      // Start at 0 until the mean is 8 standard deviations away, then move
      // gradually to the lower tail. (With no variation, the weight is NaN)
      const weight = Math.min(1, Math.max(0, mean / (8 * dist.sd(par)) - 1)) || 0;
      let [lower, upper] = dist.axis?.(par) ?? [
        weight * dist.quantile(0.005, par),
        // Of the positive values, if the distribution is mixed
        dist.quantile(1 - 0.005 * (1 - (zero ?? 0)), par),
      ];
      if (spec.discrete && upper === 0) upper = 1; // all the probability is at 0
      // A density which is infinite at a mode has to be cut off somewhere
      const height = (mode) => {
        const inside = mode === upper ? 0.98 : 0.02;
        const peak = f(mode);
        return Number.isFinite(peak) ? peak : f(lower + inside * (upper - lower));
      };
      const peaks = modes.length > 0 ? modes : [median];
      const heights =
        zero === undefined
          ? peaks.map(height)
          : // There can be several peaks, or none if the density is infinite at 0
            curve(f, [lower, upper]).slice(0.02 * POINTS).map((d) => d.y);
      return { xlim: [lower, upper], top: 1.08 * Math.max(...heights) };
    });

    const marks = [
      { name: "Mean", x: mean, colour: colours.mean },
      { name: "Median", x: median, colour: colours.median },
      ...modes.map((x) => ({ name: "Mode", x, colour: colours.mode })),
    ].sort((a, b) => a.x - b.x); // so the legend matches the order of the points
    const { width, height } = plotSize(plots);
    const zeroWidth = zero === undefined ? 0 : 115; // a panel beside the density
    const density = themedPlot(Plot, {
      width: width - zeroWidth,
      height,
      ariaLabel: `Probability ${spec.discrete ? "mass" : "density"} function`,
      ariaDescription: `${spec.discrete ? "Probabilities" : "Density"} of ${code(spec, par)}`,
      x: { domain: xlim, label: "x" },
      y: { domain: [-0.05 * top, top], label: spec.discrete ? "Probability f(x)" : "Density f(x)" },
      marks: spec.discrete
        ? [
            ...spikes(Plot, mass(f, xlim), colours.curve),
            ...averagePoints(Plot, marks, top),
          ]
        : [
            ...averagePoints(Plot, marks, top),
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
    if (zero !== undefined) {
      plots.style.display = "flex";
      plots.prepend(
        themedPlot(Plot, {
          width: zeroWidth,
          height,
          ariaLabel: "Probability of zero",
          ariaDescription: `The probability of zero is ${format(zero)}`,
          x: {
            domain: [-1, 1],
            breaks: { major: [0], minor: [], format: String },
            label: "x",
          },
          y: { domain: [0, 1], label: "P(X = 0)" },
          marks: spikes(Plot, [{ x: 0, y: zero }], colours.curve),
        })
      );
    }

    call.textContent = code(spec, par);
    summary.replaceChildren(
      ...marks.map((m) =>
        element("span", "", dotKey(m.colour), `${m.name} ${format(m.x)}`)
      ),
      element("span", "", `Standard deviation ${format(dist.sd(par))}`),
      ...(zero === undefined ? [] : [element("span", "", `P(X = 0) = ${format(zero)}`)])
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
      xlim: [0, dist.hazardUpper?.(par) ?? dist.quantile(0.999, par)],
      ylim: [0, dist.hazardTop?.(par) ?? 2 * limit],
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
          Plot.ruleY([limit].filter(Number.isFinite), { stroke: colours.reference, clip: true }),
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
    // No line is drawn for an infinite limit, so it has no key
    summary.replaceChildren(
      element("span", "", ...(Number.isFinite(limit) ? [key] : []), `Limit ${format(limit)}`)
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

// ---- Parts of the figures below ----

// A figure with inputs at the top, plots, and a line of text. draw(plots, summary)
// is called when an input changes
function figure(inputs, draw) {
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");
  const controls = element("div", "widget-controls", ...inputs);
  const root = element("div", "widget", controls, plots, summary);
  return connect(root, inputs, () => draw(plots, summary));
}

const item = (...children) => element("span", "", ...children);
const line = (Plot, data, stroke, strokeWidth = 2.5) =>
  Plot.line(data, { x: "x", y: "y", stroke, strokeWidth, clip: true });

// ---- Sums of independent variables approaching a Normal ----

export function centralLimit({ Plot, Inputs }) {
  const type = Inputs.select(Object.keys(variableSums), {
    value: "Exponential",
    label: "Variables",
  });
  const terms = Inputs.range([1, 50], { value: 3, step: 1, label: "Number n" });
  const xlim = [-4, 4];

  return figure([type, terms], (plots, summary) => {
    const n = terms.value;
    const { mean, sd, pdf, discrete } = variableSums[type.value];
    // Cauchy variables can't be standardised, so show their average
    const average = Number.isNaN(sd);
    const centre = average ? 0 : n * mean;
    const scale = average ? n : sd * Math.sqrt(n);
    const { width, height } = plotSize(plots);
    // Multiplying a probability by the scale makes it comparable with a density
    const values = discrete
      ? mass((s) => scale * pdf(s, n), xlim.map((z) => centre + z * scale))
          .filter(({ y }) => y > 0) // only possible values
          .map(({ x, y }) => ({ x: (x - centre) / scale, y }))
      : curve((z) => scale * pdf(centre + z * scale, n), xlim);
    const spacing = width / (10 * scale); // roughly, in pixels
    const strokeWidth = Math.min(2.5, 0.4 * spacing);
    const sum = discrete
      ? [
          Plot.ruleX(values, { x: "x", y1: 0, y2: "y", stroke: colours.curve, strokeWidth, clip: true }),
          Plot.dot(values, { x: "x", y: "y", fill: colours.curve, r: 1.4 * strokeWidth, clip: true }),
        ]
      : [line(Plot, values, colours.curve)];
    const name = `${average ? "Average" : "Sum"} of ${n} ${type.value} variable${n === 1 ? "" : "s"}`;
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: `Distribution of ${average ? "an average" : "a standardised sum"}`,
        ariaDescription: `${name}, and the standard Normal density`,
        x: { domain: xlim, label: average ? "Average" : "Standardised sum z" },
        y: { domain: [0, 1], label: discrete ? "Scaled probability" : "Density" },
        marks: [...sum, line(Plot, curve(dnorm, xlim), colours.reference, 1.5)],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.curve), name),
      item(lineKey(colours.reference), "Normal")
    );
  });
}

// ---- Simulated sums of independent variables from any distribution ----

export function simulatedSums({ Plot, Inputs }, specs, initial = "lognormal") {
  const available = specs
    .filter((spec) => distributions[spec.name])
    .sort((a, b) => a.label.localeCompare(b.label));
  const type = Inputs.select(new Map(available.map((spec) => [spec.label, spec])), {
    value: available.find((spec) => spec.name === initial),
    label: "Distribution",
  });
  // Larger sizes can be typed in the box
  const size = parameterInputs(Inputs, {
    parameters: [
      { name: "n", title: "Sample size", label: "n", type: "count", range: [1, 50], step: 1, default: 5 },
    ],
  });
  const repeats = Inputs.range([100, 20000], { value: 10000, step: 100, label: "Simulations" });
  const button = Inputs.button("Simulate again");
  const sliders = element("div", "widget-parameters");
  const call = element("code", "widget-code");
  const plots = element("div", "");
  const summary = element("p", "widget-summary");
  summary.setAttribute("aria-live", "polite");
  let values;
  const choose = () => {
    const parameters = parameterInputs(Inputs, type.value);
    values = parameters.values;
    sliders.replaceChildren(...parameters.inputs);
  };
  type.addEventListener("input", choose); // before the figure is redrawn
  choose();
  const xlim = [-4, 4];
  let histogram;
  let timer;

  // There is an event if an input has changed, but not if only the width has
  function draw(event) {
    clearTimeout(timer);
    summary.setAttribute("aria-busy", false);
    const spec = type.value;
    const { discrete = false, label } = spec;
    const dist = distributions[spec.name];
    const par = values();
    call.textContent = code(spec, par);
    if (dist.valid && !dist.valid(par)) {
      plots.replaceChildren();
      summary.textContent = "There is no distribution with these parameters.";
      return;
    }
    const n = Math.min(size.values().n, 1e6); // or even one sum would be slow
    const simulations = repeats.value;
    const sd = dist.sd(par);
    const defined = Number.isFinite(sd) && sd > 0;
    if (defined && (event || !histogram)) histogram = sumHistogram(spec.name, par, { n, discrete });

    const { width, height } = plotSize(plots);
    const range = limits(dist, par, discrete);
    const shape = (discrete ? mass : curve)((x) => dist.pdf(x, par), range);
    const zero = dist.zero?.(par); // P(X = 0), for a mixed distribution
    const name = discrete ? "Probability" : zero === undefined ? "Density" : "Density or probability";
    const original = themedPlot(Plot, {
      width,
      height: 0.7 * height,
      ariaLabel: `Probability ${discrete ? "mass" : "density"} function of each variable`,
      ariaDescription: code(spec, par),
      x: { domain: range, label: "x" },
      y: {
        domain: [0, 1.08 * highest(dist, par, discrete, range, shape)],
        label: zero === undefined ? `${name} f(x)` : name,
      },
      marks: [
        ...(discrete ? spikes(Plot, shape, colours.curve) : [line(Plot, shape, colours.curve)]),
        ...(zero === undefined ? [] : spikes(Plot, [{ x: 0, y: zero }], colours.curve)),
      ],
    });
    if (!defined) {
      plots.replaceChildren(original);
      summary.textContent =
        sd === 0
          ? "The variance is zero, so the sum can’t be standardised."
          : "The variance is not finite, so the sum can’t be standardised.";
      return;
    }
    // Show the histogram as it grows, so that large samples don't stop the page responding
    const simulate = () => {
      const done = histogram.add(simulations, 100);
      const bars = histogram.bars();
      // In steps, so that the axis rarely changes when simulating again
      const top = Math.max(0.5, Math.ceil(4.2 * Math.max(...bars.map((d) => d.y))) / 4);
      const lower = themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Histogram of the simulated standardised sums",
        ariaDescription: `${done} simulated sums of ${n} variables, with the standard Normal density`,
        x: { domain: xlim, label: "Standardised sum z" },
        y: { domain: [0, top], label: "Density" },
        marks: [
          Plot.rect(bars, {
            x1: "x1",
            x2: "x2",
            y1: 0,
            y2: "y",
            fill: colours.area,
            fillOpacity: 0.6,
            shapeRendering: "crispEdges",
            clip: true,
          }),
          line(Plot, curve(dnorm, xlim), colours.reference, 1.5),
        ],
      });
      plots.replaceChildren(original, lower);
      summary.replaceChildren(
        item(lineKey(colours.curve), `${label} variable`),
        item(dotKey(colours.area), n === 1 ? "Standardised variable" : `Standardised sum of ${n} variables`),
        item(lineKey(colours.reference), "N(0, 1)"),
        ...(done < simulations ? [item(`${done} of ${simulations} simulations`)] : [])
      );
      summary.setAttribute("aria-busy", done < simulations);
      if (done < simulations && plots.isConnected) timer = setTimeout(simulate);
    };
    simulate();
  }

  const controls = element("div", "widget-controls", type, sliders, ...size.inputs, repeats, button);
  return connect(element("div", "widget", controls, call, plots, summary), [controls], draw);
}

// ---- The t statistics of samples from a Normal distribution ----

export function tStatistics({ Plot, Inputs }) {
  const { pdf, survival } = distributions["student-t"];
  const size = Inputs.range([2, 30], { value: 4, step: 1, label: "Sample size n" });
  let statistics = [];
  let latest = [];
  // The Box-Muller transform
  const normal = () =>
    Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random());
  const average = (x) => x.reduce((a, b) => a + b) / x.length;
  const add = (count) => {
    const n = size.value;
    for (let i = 0; i < count; i++) {
      latest = Array.from({ length: n }, normal);
      const mean = average(latest);
      const variance = latest.reduce((sum, x) => sum + (x - mean) ** 2, 0) / (n - 1);
      statistics.push(mean / Math.sqrt(variance / n));
    }
  };
  const restart = () => {
    statistics = [];
    latest = [];
  };
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => (add(1), n + 1)],
      ["Simulate 1000 times", (n) => (add(1000), n + 1)],
      ["Start again", (n) => (restart(), n + 1)],
    ],
    { value: 0 }
  );
  size.addEventListener("input", restart); // earlier samples had a different size

  return figure([size, buttons], (plots, summary) => {
    const par = { df: size.value - 1, mu: 0, sigma: 1 };
    const { width, height } = plotSize(plots);
    const observations = themedPlot(Plot, {
      width,
      height: 100,
      ariaLabel: "Observations in the latest sample, with their mean",
      x: { domain: [-4, 4], label: "Observation" },
      marks: [
        Plot.ruleX(latest.length > 0 ? [average(latest)] : [], {
          stroke: colours.mean,
          strokeWidth: 2.5,
        }),
        Plot.dot(latest, { x: (d) => d, y: () => 0, r: 6, fill: colours.event, clip: true }),
      ],
    });
    const xlim = [-8, 8];
    const binWidth = 0.5;
    const n = statistics.length;
    const counts = Array((xlim[1] - xlim[0]) / binWidth).fill(0);
    statistics.forEach((t) => {
      if (t >= xlim[0] && t < xlim[1]) counts[Math.floor((t - xlim[0]) / binWidth)]++;
    });
    const bins = counts.map((count, i) => ({
      x1: xlim[0] + i * binWidth,
      x2: xlim[0] + (i + 1) * binWidth,
      y: count / (Math.max(n, 1) * binWidth),
    }));
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Histogram of the simulated t statistics",
      ariaDescription: `${n} simulations, with the t density with ${par.df} degrees of freedom, and the standard Normal density`,
      x: { domain: xlim, label: "t statistic" },
      y: { domain: [0, 0.5], label: "Density" },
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
        line(Plot, curve(dnorm, xlim), colours.reference, 1.5),
        line(Plot, curve((t) => pdf(t, par), xlim), colours.curve),
      ],
    });
    plots.replaceChildren(observations, histogram);
    const extreme = statistics.filter((t) => Math.abs(t) > 1.96).length;
    summary.replaceChildren(
      item(lineKey(colours.curve), `t with ${par.df} degree${par.df === 1 ? "" : "s"} of freedom`),
      item(lineKey(colours.reference), "Normal"),
      item(`P(|T| > 1.96) = ${(2 * survival(1.96, par)).toFixed(3)}`),
      item(
        n === 0
          ? "Press a button to simulate."
          : `Proportion in ${n} simulation${n === 1 ? "" : "s"} ${(extreme / n).toFixed(3)}`
      )
    );
  });
}

// ---- The lack of memory of an Exponential distribution ----

export function remainingLife({ Plot, Inputs }) {
  const age = Inputs.range([0, 4], { value: 1.5, step: 0.1, label: "Age s" });
  const xlim = [0, 6];

  return figure([age], (plots, summary) => {
    const s = age.value;
    const survival = Math.exp(-s);
    const { width, height } = plotSize(plots);
    const conditional = curve((x) => Math.exp(-(x - s)), [s, xlim[1]]);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of a lifetime, and its density given survival to age s",
        ariaDescription: `Exponential density with rate 1, and the same density starting at ${s}`,
        x: { domain: xlim, label: "Lifetime x" },
        y: { domain: [0, 1], label: "Density" },
        marks: [
          Plot.areaY(curve((x) => Math.exp(-x), [s, xlim[1]]), {
            x: "x",
            y: "y",
            fill: colours.area,
            fillOpacity: 0.6,
          }),
          line(Plot, curve((x) => Math.exp(-x), xlim), colours.reference, 1.5),
          line(Plot, [{ x: s, y: 0 }, ...conditional], colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), "All items"),
      item(lineKey(colours.curve), `Items which survive to age ${s}`),
      item(`Proportion surviving ${survival.toFixed(3)}`),
      item(`Mean remaining life 1`)
    );
  });
}

// ---- Applying a quantile function to Uniform values ----

export function inverseTransform({ Plot, Inputs }) {
  const { pdf, cdf, quantile } = distributions.gamma;
  const par = { shape: 3, rate: 1 };
  const xlim = [0, 10];
  let values = [];
  const add = (n) => {
    for (let i = 0; i < n; i++) {
      const u = Math.random();
      values.push({ u, x: quantile(u, par) });
    }
  };
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => (add(1), n + 1)],
      ["Simulate 100 times", (n) => (add(100), n + 1)],
      ["Start again", (n) => ((values = []), n + 1)],
    ],
    { value: 0 }
  );

  return figure([buttons], (plots, summary) => {
    const { width, height } = plotSize(plots);
    const latest = values.at(-1);
    const top = themedPlot(Plot, {
      width,
      height: 0.9 * height,
      ariaLabel: "Cdf, with the simulated values",
      ariaDescription: "Uniform values on the vertical axis become Gamma values on the horizontal axis",
      x: { domain: xlim, label: "x" },
      y: { domain: [0, 1], label: "Cdf F(x)" },
      marks: [
        line(Plot, curve((x) => cdf(x, par), xlim), colours.curve),
        // On the axes themselves
        Plot.dot(values, { x: () => xlim[0], y: "u", r: 3, fill: colours.area }),
        Plot.dot(values, { x: "x", y: () => 0, r: 3, fill: colours.area, clip: true }),
        latest &&
          Plot.line([{ x: xlim[0], y: latest.u }, { x: latest.x, y: latest.u }, { x: latest.x, y: 0 }], {
            x: "x",
            y: "y",
            stroke: colours.event,
            strokeWidth: 2,
            clip: true,
            markerEnd: "arrow",
          }),
      ],
    });
    const binWidth = 0.5;
    const counts = Array(xlim[1] / binWidth).fill(0);
    values.forEach(({ x }) => x < xlim[1] && counts[Math.floor(x / binWidth)]++);
    const bins = counts.map((count, i) => ({
      x1: i * binWidth,
      x2: (i + 1) * binWidth,
      y: count / (Math.max(values.length, 1) * binWidth),
    }));
    const bottom = themedPlot(Plot, {
      width,
      height: 0.7 * height,
      ariaLabel: "Histogram of the transformed values, with the Gamma density",
      x: { domain: xlim, label: "x" },
      y: { domain: [0, 0.4], label: "Density f(x)" },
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
        line(Plot, curve((x) => pdf(x, par), xlim), colours.curve),
      ],
    });
    plots.replaceChildren(top, bottom);
    if (!latest) {
      summary.textContent = "Press a button to simulate.";
      return;
    }
    const n = values.length;
    summary.textContent =
      `${n} simulation${n === 1 ? "" : "s"}. ` +
      `The latest is u = ${latest.u.toFixed(3)}, giving x = ${latest.x.toFixed(2)}.`;
  });
}

// ---- Beta distributions as the order statistics of Uniform variables ----

export function orderStatistics({ Plot, Inputs }) {
  const { pdf, mean } = distributions.beta;
  const size = Inputs.range([1, 20], { value: 5, step: 1, label: "Sample size n" });
  const rank = Inputs.range([1, 20], { value: 2, step: 1, label: "Rank k" });
  const xlim = [0, 1];

  return figure([size, rank], (plots, summary) => {
    const n = size.value;
    const k = Math.min(rank.value, n);
    const density = (j) => curve((x) => pdf(x, { shape1: j, shape2: n - j + 1 }), xlim);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Densities of the order statistics",
        ariaDescription: `The value of rank ${k} among ${n} is highlighted`,
        x: { domain: xlim, label: "x" },
        y: { domain: [0, Math.max(n, 2)], label: "Density f(x)" },
        marks: [
          ...Array.from({ length: n }, (_, i) => i + 1)
            .filter((j) => j !== k)
            .map((j) => line(Plot, density(j), "#999", 1)),
          line(Plot, density(k), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.curve), `Rank ${k} of ${n}: Beta(${k}, ${n - k + 1})`),
      item(`Mean ${format(mean({ shape1: k, shape2: n - k + 1 }))}`),
      ...(rank.value > n ? [item("The rank can't be more than the sample size.")] : [])
    );
  });
}

// ---- Counts from independent trials ----

// `simulate` returns the trials (true for a success), and `count` finds the
// variable of interest from them
function trials({ Plot, Inputs }, { name, sizeLabel, sizes, simulate, count, label, mean }) {
  const dist = distributions[name];
  const size = Inputs.range(sizes.range, { value: sizes.value, step: 1, label: sizeLabel });
  const prob = Inputs.range([0.1, 0.9], { value: 0.4, step: 0.05, label: "Probability p" });
  let counts = [];
  let latest = [];
  const add = (n) => {
    for (let i = 0; i < n; i++) {
      latest = simulate(size.value, prob.value);
      counts.push(count(latest));
    }
  };
  const restart = () => {
    counts = [];
    latest = [];
  };
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => (add(1), n + 1)],
      ["Simulate 500 times", (n) => (add(500), n + 1)],
      ["Start again", (n) => (restart(), n + 1)],
    ],
    { value: 0 }
  );
  // Earlier simulations were for different parameters
  size.addEventListener("input", restart);
  prob.addEventListener("input", restart);

  return figure([size, prob, buttons], (plots, summary) => {
    const par = { size: size.value, prob: prob.value };
    const xlim = dist.axis?.(par) ?? [0, Math.max(5, dist.quantile(0.999, par))];
    const { width, height } = plotSize(plots);
    const row = themedPlot(Plot, {
      width,
      height: 100,
      ariaLabel: "Trials in the latest simulation, with successes filled in",
      x: { domain: [0, Math.max(10, latest.length)], label: "Trial" },
      marks: [
        Plot.dot(latest, {
          x: (d, i) => i + 1,
          y: () => 0,
          r: Math.min(6, (0.35 * width) / Math.max(10, latest.length)),
          fill: (d) => (d ? colours.event : "#fff"),
          stroke: colours.event,
          strokeWidth: 1.5,
        }),
      ],
    });
    const n = counts.length;
    const tally = Array(xlim[1] + 1).fill(0);
    counts.forEach((x) => x <= xlim[1] && tally[x]++);
    const bars = tally.map((total, x) => ({
      x1: x - 0.4,
      x2: x + 0.4,
      y: total / Math.max(n, 1),
    }));
    const values = mass((x) => dist.pdf(x, par), xlim);
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Proportions of the simulated counts",
      ariaDescription: `${n} simulations, with the probabilities of the distribution`,
      x: { domain: xlim, label },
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
    plots.replaceChildren(row, histogram);
    summary.textContent =
      n === 0
        ? "Press a button to simulate."
        : `${n} simulation${n === 1 ? "" : "s"}, with a count of ${counts.at(-1)} in the latest. ` +
          `Average count ${format(counts.reduce((a, b) => a + b) / n)}; ` +
          `the mean of the distribution is ${mean} = ${format(dist.mean(par))}.`;
  });
}

const successes = (values) => values.filter(Boolean).length;

export const binomialTrials = (libraries) =>
  trials(libraries, {
    name: "binomial",
    sizeLabel: "Trials n",
    sizes: { range: [1, 30], value: 10 },
    simulate: (n, p) => Array.from({ length: n }, () => Math.random() < p),
    count: successes,
    label: "Number of successes",
    mean: "np",
  });

export const negativeBinomialTrials = (libraries) =>
  trials(libraries, {
    name: "negative-binomial",
    sizeLabel: "Successes n",
    sizes: { range: [1, 10], value: 3 },
    simulate(n, p) {
      const values = [];
      for (let left = n; left > 0; ) {
        const success = Math.random() < p;
        values.push(success);
        if (success) left--;
      }
      return values;
    },
    count: (values) => values.length - successes(values),
    label: "Number of failures",
    mean: "n(1 − p)/p",
  });

// ---- Zero-truncated Negative Binomials approaching a Logarithmic ----

export function logarithmicLimit({ Plot, Inputs }) {
  const { pdf } = distributions["negative-binomial"];
  const size = Inputs.range([0.01, 3], { value: 1, step: 0.01, label: "Size n" });
  const prob = Inputs.range([0.1, 0.95], { value: 0.8, step: 0.01, label: "Probability p" });
  const xlim = [1, 15];

  return figure([size, prob], (plots, summary) => {
    const n = size.value;
    const p = prob.value;
    const zero = (1 - p) ** n;
    const truncated = mass((x) => pdf(x, { size: n, prob: 1 - p }) / (1 - zero), xlim);
    const limit = mass((x) => distributions.logarithmic.pdf(x, { prob: p }), xlim);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Zero-truncated Negative Binomial and Logarithmic probabilities",
        ariaDescription: `Negative Binomial with size ${n} and probability ${format(1 - p)}, without zeros, and Logarithmic with probability ${p}`,
        x: { domain: xlim, label: "x" },
        y: {
          domain: [0, 1.08 * Math.max(...[...truncated, ...limit].map((d) => d.y))],
          label: "Probability f(x)",
        },
        marks: [
          ...spikes(Plot, truncated, colours.curve),
          Plot.dot(limit, {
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
      item(dotKey(colours.curve), `Negative Binomial(${n}, ${format(1 - p)}) without zeros`),
      item(key, `Logarithmic(${p})`),
      item(`P(X = 0) before truncation ${format(zero)}`)
    );
  });
}

// ---- Poisson counts with Inverse Gaussian or Gamma means ----

export function poissonMixtures({ Plot, Inputs }) {
  const pig = distributions["poisson-inverse-gaussian"];
  const nb = distributions["negative-binomial"];
  const mean = Inputs.range([0.5, 20], { value: 5, step: 0.1, label: "Mean μ" });
  const ratio = Inputs.range([1.5, 20], { value: 5, step: 0.1, label: "Variance / mean" });

  return figure([mean, ratio], (plots, summary) => {
    const mu = mean.value;
    // Both distributions have variance mu + mu^2 / size
    const size = mu / (ratio.value - 1);
    const shape = mu * size;
    const pigPar = { mean: mu, shape };
    const nbPar = { size, prob: 1 / ratio.value };
    const inverseGaussian = (x) =>
      Math.sqrt(shape / (2 * Math.PI * x ** 3)) *
      Math.exp((-shape * (x - mu) ** 2) / (2 * mu * mu * x));
    const xlim = [0, pig.quantile(0.9999, pigPar)];
    const { width, height } = plotSize(plots);
    const density = curve(inverseGaussian, xlim);
    const logs = (f) => mass((x) => Math.log10(f(x)), xlim);
    const points = [
      { values: logs((x) => pig.pdf(x, pigPar)), colour: colours.curve },
      { values: logs((x) => nb.pdf(x, nbPar)), colour: colours.event },
    ];
    const heights = points.flatMap((d) => d.values.map((v) => v.y));
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height: 0.7 * height,
        ariaLabel: "Densities of the Poisson mean",
        ariaDescription: `Inverse Gaussian and Gamma densities with mean ${mu} and variance ${format(mu * (ratio.value - 1))}`,
        x: { domain: xlim, label: "Poisson mean" },
        y: { domain: [0, 1.3 * Math.max(...density.map((d) => d.y))], label: "Density" },
        marks: [
          line(Plot, density, colours.curve),
          line(
            Plot,
            curve((x) => distributions.gamma.pdf(x, { shape: size, rate: size / mu }), xlim),
            colours.event
          ),
        ],
      }),
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Logarithms of the probabilities of the counts",
        ariaDescription: `Poisson-Inverse Gaussian and Negative Binomial with mean ${mu} and variance ${format(mu * ratio.value)}`,
        x: { domain: xlim, label: "x" },
        y: { domain: [Math.min(...heights), Math.max(...heights)], label: "log₁₀ f(x)" },
        marks: points.map(({ values, colour }) =>
          Plot.dot(values, { x: "x", y: "y", fill: colour, r: 3, clip: true })
        ),
      })
    );
    summary.replaceChildren(
      item(
        dotKey(colours.curve),
        `Poisson-Inverse Gaussian, P(X = 0) = ${format(pig.pdf(0, pigPar))}`
      ),
      item(dotKey(colours.event), `Negative Binomial, P(X = 0) = ${format(nb.pdf(0, nbPar))}`)
    );
  });
}

// ---- Bivariate Normal distributions ----

const LEVELS = [0.5, 0.9, 0.99];

// The contour of a standardised bivariate Normal density containing a given probability
function ellipse(probability, rho) {
  const radius = Math.sqrt(-2 * Math.log(1 - probability));
  return Array.from({ length: 201 }, (_, i) => {
    const angle = (2 * Math.PI * i) / 200;
    const u = radius * Math.cos(angle);
    const v = radius * Math.sin(angle);
    return { x: u, y: rho * u + Math.sqrt(1 - rho * rho) * v };
  });
}

// The conditional distribution of Y given X = x, compared with its marginal
export function conditionalSlice({ Plot, Inputs }) {
  const correlation = Inputs.range([-0.95, 0.95], {
    value: 0.7,
    step: 0.05,
    label: "Correlation ρ",
  });
  const value = Inputs.range([-3, 3], { value: 1.5, step: 0.1, label: "Value of X" });
  const xlim = [-4, 4];

  return figure([correlation, value], (plots, summary) => {
    const rho = correlation.value;
    const x = value.value;
    const mean = rho * x;
    const sd = Math.sqrt(1 - rho * rho);
    const { width, height } = plotSize(plots);
    const joint = themedPlot(Plot, {
      width,
      height: 1.1 * height,
      ariaLabel: "Contours of the joint density, with a line at the given value of X",
      ariaDescription: `Correlation ${rho}, and X = ${x}`,
      x: { domain: xlim, label: "x" },
      y: { domain: xlim, label: "y" },
      marks: [
        ...LEVELS.map((level) => line(Plot, ellipse(level, rho), colours.curve, 1.5)),
        Plot.ruleX([x], { stroke: colours.event, strokeWidth: 2.5 }),
      ],
    });
    const densities = themedPlot(Plot, {
      width,
      height: 0.8 * height,
      ariaLabel: "Marginal density of Y, and its conditional density given X",
      ariaDescription: `The conditional density has mean ${format(mean)} and standard deviation ${format(sd)}`,
      x: { domain: xlim, label: "y" },
      y: { domain: [0, 1.3], label: "Density" },
      marks: [
        line(Plot, curve(dnorm, xlim), colours.reference, 1.5),
        line(Plot, curve((y) => dnorm((y - mean) / sd) / sd, xlim), colours.event),
      ],
    });
    plots.replaceChildren(joint, densities);
    summary.replaceChildren(
      item(lineKey(colours.reference), "Marginal density of Y"),
      item(lineKey(colours.event), `Conditional density given X = ${format(x)}`),
      item(`Conditional mean ${format(mean) === "-0" ? "0" : format(mean)}`),
      item(`Conditional standard deviation ${format(sd)}`)
    );
  });
}

// Contours for any standard deviations and correlation
export function normalContours({ Plot, Inputs }) {
  const sd1 = Inputs.range([0.5, 3], { value: 2, step: 0.1, label: "St. dev. σ₁" });
  const sd2 = Inputs.range([0.5, 3], { value: 1.5, step: 0.1, label: "St. dev. σ₂" });
  const correlation = Inputs.range([-0.95, 0.95], {
    value: 0.6,
    step: 0.05,
    label: "Correlation ρ",
  });
  const xlim = [-8, 8];

  return figure([sd1, sd2, correlation], (plots, summary) => {
    const [s1, s2, rho] = [sd1.value, sd2.value, correlation.value];
    const { width } = plotSize(plots);
    // The same scale on both axes, except on narrow screens
    const height = Math.min(500, 0.9 * width);
    const half = Math.min(8, (8 * (height - 54)) / (width - 78));
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Contours of a bivariate Normal density",
        ariaDescription: `Standard deviations ${s1} and ${s2}, and correlation ${rho}`,
        x: { domain: xlim, label: "x₁" },
        y: { domain: [-half, half], label: "x₂" },
        marks: LEVELS.map((level) =>
          line(
            Plot,
            ellipse(level, rho).map(({ x, y }) => ({ x: s1 * x, y: s2 * y })),
            colours.curve,
            2
          )
        ),
      })
    );
    summary.replaceChildren(
      item(`Variances ${format(s1 * s1)} and ${format(s2 * s2)}`),
      item(`Covariance ${format(rho * s1 * s2)}`)
    );
  });
}

// ---- A Multinomial distribution with three categories ----

export function multinomialMass({ Plot, Inputs }) {
  const size = Inputs.range([1, 20], { value: 6, step: 1, label: "Trials n" });
  const first = Inputs.range([0, 1], { value: 0.5, step: 0.05, label: "Probability p₁" });
  const second = Inputs.range([0, 1], { value: 0.3, step: 0.05, label: "Probability p₂" });

  return figure([size, first, second], (plots, summary) => {
    const n = size.value;
    const [p1, p2] = [first.value, second.value];
    const p3 = 1 - p1 - p2;
    if (p3 < -1e-9) {
      plots.replaceChildren();
      summary.textContent = "The probabilities add to more than 1.";
      return;
    }
    const prob = [p1, p2, Math.max(0, p3)];
    const points = [];
    for (let x1 = 0; x1 <= n; x1++) {
      for (let x2 = 0; x2 <= n - x1; x2++) {
        points.push({ x1, x2, f: multinomialPmf([x1, x2, n - x1 - x2], prob) });
      }
    }
    const top = Math.max(...points.map((d) => d.f));
    const { width } = plotSize(plots);
    const height = Math.min(450, 0.9 * width);
    const largest = Math.min(26, (0.4 * height) / (n + 1));
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Probabilities of a Multinomial distribution",
        ariaDescription: `${n} trials with probabilities ${prob.map(format).join(", ")}`,
        x: { domain: [0, n], label: "x₁" },
        y: { domain: [0, n], label: "x₂" },
        marks: [
          Plot.dot(points, { x: "x1", y: "x2", r: 1.5, fill: "#999" }),
          Plot.dot(points, {
            x: "x1",
            y: "x2",
            // A constant scale, so that the area is proportional to the probability
            r: { transform: () => points.map((d) => largest * Math.sqrt(d.f / top)) },
            fill: colours.curve,
          }),
          Plot.dot([{ x: n * p1, y: n * p2 }], {
            x: "x",
            y: "y",
            r: 4.5,
            fill: colours.mean,
          }),
        ],
        r: { type: "identity" },
      })
    );
    summary.replaceChildren(
      item(dotKey(colours.mean), `Mean (${prob.map((p) => format(n * p)).join(", ")})`),
      item(dotKey(colours.curve), `Largest probability ${format(top)}`),
      item(`p₃ = ${format(prob[2])}`)
    );
  });
}

// ---- Geometric distributions approaching an Exponential ----

export function geometricLimit({ Plot, Inputs }) {
  const { pdf } = distributions.geometric;
  const trials = Inputs.range([2, 40], { value: 4, step: 1, label: "Trials per unit of time" });
  const xlim = [0, 5];

  return figure([trials], (plots, summary) => {
    const m = trials.value;
    const prob = 1 / m;
    // The first success is at trial k + 1, between times k / m and (k + 1) / m
    const bars = Array.from({ length: xlim[1] * m }, (_, k) => ({
      x1: k / m,
      x2: (k + 1) / m,
      y: m * pdf(k, { prob }),
    }));
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Geometric probabilities as a histogram, and an Exponential density",
        ariaDescription: `${m} trials per unit of time, each with probability ${format(prob)}`,
        x: { domain: xlim, label: "Time" },
        y: { domain: [0, 1.05], label: "Density" },
        marks: [
          Plot.rect(bars, {
            x1: "x1",
            x2: "x2",
            y1: 0,
            y2: "y",
            fill: colours.area,
            fillOpacity: 0.6,
          }),
          line(Plot, curve((x) => Math.exp(-x), xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(`Geometric with probability 1/${m}`),
      item(lineKey(colours.curve), "Exponential with rate 1")
    );
  });
}

// ---- The sum of squares of independent standard Normal variables ----

export function sumsOfSquares({ Plot, Inputs }) {
  const { pdf } = distributions["chi-squared"];
  const df = Inputs.range([1, 10], { value: 3, step: 1, label: "Number of variables ν" });
  let sums = [];
  let latest = [];
  // The Box-Muller transform
  const normal = () =>
    Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random());
  const add = (count) => {
    for (let i = 0; i < count; i++) {
      latest = Array.from({ length: df.value }, normal);
      sums.push(latest.reduce((sum, z) => sum + z * z, 0));
    }
  };
  const restart = () => {
    sums = [];
    latest = [];
  };
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => (add(1), n + 1)],
      ["Simulate 1000 times", (n) => (add(1000), n + 1)],
      ["Start again", (n) => (restart(), n + 1)],
    ],
    { value: 0 }
  );
  df.addEventListener("input", restart); // earlier sums had a different number

  return figure([df, buttons], (plots, summary) => {
    const nu = df.value;
    const { width, height } = plotSize(plots);
    const variables = themedPlot(Plot, {
      width,
      height: 90,
      ariaLabel: "Values of the Normal variables in the latest simulation",
      x: { domain: [-4, 4], label: "Value of each Normal variable" },
      marks: [
        Plot.ruleX([0], { stroke: colours.reference }),
        Plot.dot(latest, { x: (d) => d, y: () => 0, r: 6, fill: colours.event, clip: true }),
      ],
    });
    const upper = 30;
    const n = sums.length;
    const counts = Array(upper).fill(0);
    sums.forEach((x) => {
      if (x < upper) counts[Math.floor(x)]++;
    });
    const bins = counts.map((count, i) => ({ x1: i, x2: i + 1, y: count / Math.max(n, 1) }));
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Histogram of the simulated sums of squares",
      ariaDescription: `${n} simulations, with the Chi-squared density with ${nu} degrees of freedom`,
      x: { domain: [0, upper], label: "Sum of squares" },
      y: { domain: [0, nu === 1 ? 0.8 : nu === 2 ? 0.55 : 0.28], label: "Density" },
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
        line(Plot, curve((x) => pdf(x, { df: nu }), [0, upper]), colours.curve),
      ],
    });
    plots.replaceChildren(variables, histogram);
    summary.replaceChildren(
      item(
        lineKey(colours.curve),
        `Chi-squared with ${nu} degree${nu === 1 ? "" : "s"} of freedom`
      ),
      ...(n === 0
        ? [item("Press a button to simulate.")]
        : [
            item(`Latest sum of squares ${format(sums[n - 1])}`),
            item(`Mean of ${n} simulation${n === 1 ? "" : "s"} ${format(sums.reduce((a, b) => a + b) / n)}`),
          ])
    );
  });
}

// ---- The strength of a chain, whose links have Gamma strengths ----

export function weakestLink({ Plot, Inputs }) {
  const links = Inputs.range([1, 200], { value: 10, step: 1, label: "Number of links m" });
  const power = Inputs.range([1, 5], { value: 2, step: 0.1, label: "Shape α" });
  const { fix, axes } = fixableAxes(Inputs);

  return figure([links, power, fix], (plots, summary) => {
    const m = links.value;
    const shape = power.value;
    const link = { shape, rate: 1 };
    const par = { shape, scale: Math.exp((lgamma(shape + 1) - Math.log(m)) / shape) };
    const { gamma, weibull } = distributions;
    // The smallest of the strengths is more than x if they all are
    const exact = (x) => m * gamma.pdf(x, link) * gamma.survival(x, link) ** (m - 1);
    const limit = (x) => weibull.pdf(x, par);
    const { xlim, top } = axes(() => {
      // The quantile of the smallest of m
      const xlim = [0, gamma.quantile(1 - 0.005 ** (1 / m), link)];
      const heights = [exact, limit].flatMap((f) => curve(f, xlim).map((d) => d.y));
      return { xlim, top: 1.08 * Math.max(...heights) };
    });
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of the strength of a chain",
        ariaDescription: `Density of the smallest of ${m} Gamma strengths with shape ${shape}, and a Weibull density with shape ${shape} and scale ${format(par.scale)}`,
        x: { domain: xlim, label: "Strength of the chain" },
        y: { domain: [0, top], label: "Density" },
        marks: [
          line(Plot, curve(exact, xlim), colours.reference, 1.5),
          line(Plot, curve(limit, xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), "Exact"),
      item(lineKey(colours.curve), `Weibull(${format(shape)}, ${format(par.scale)})`)
    );
  });
}

// ---- The largest of n values, approaching a Generalised Extreme Value distribution ----

export function blockMaxima({ Plot, Inputs }) {
  // The parameters of each distribution, and the shape of the limit
  const types = {
    Normal: { name: "normal", par: { mu: 0, sigma: 1 }, shape: 0 },
    Exponential: { name: "exponential", par: { rate: 1 }, shape: 0 },
    Cauchy: { name: "cauchy", par: { location: 0, scale: 1 }, shape: 1 },
    "Pareto(2, 1)": { name: "pareto", par: { shape: 2, scale: 1 }, shape: 0.5 },
    "Beta(2, 2)": { name: "beta", par: { shape1: 2, shape2: 2 }, shape: -0.5 },
    Uniform: { name: "uniform", par: { min: 0, max: 1 }, shape: -1 },
  };
  const type = Inputs.select(Object.keys(types), { label: "Distribution of each value" });
  const size = Inputs.range([2, 500], { value: 10, step: 1, label: "Number of values n" });

  return figure([type, size], (plots, summary) => {
    const n = size.value;
    const { name, par, shape } = types[type.value];
    const { pdf, cdf, quantile } = distributions[name];
    const gev = distributions["generalised-extreme-value"];
    // The constants to subtract and divide by
    const b = quantile(1 - 1 / n, par);
    const a = 1 / (n * pdf(b, par));
    const exact = (z) => a * n * pdf(b + a * z, par) * cdf(b + a * z, par) ** (n - 1);
    const limit = (z) => gev.pdf(z, { location: 0, scale: 1, shape });
    const xlim = [-4, 8];
    const curves = [curve(exact, xlim), curve(limit, xlim)];
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of the standardised largest value",
        ariaDescription: `Density of the standardised largest of ${n} ${type.value} values, and the Generalised Extreme Value density with shape ${shape}`,
        x: { domain: xlim, label: "(Largest value − b) / a" },
        y: { domain: [0, 1.08 * Math.max(...curves.flat().map((d) => d.y))], label: "Density" },
        marks: [
          line(Plot, curves[0], colours.reference, 1.5),
          line(Plot, curves[1], colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), `Exact, with a = ${format(a)} and b = ${format(b)}`),
      item(lineKey(colours.curve), `GEV(0, 1, ${format(shape)})`)
    );
  });
}

// ---- The largest of n Exponential values, moving to the right as n increases ----

export function exponentialMaxima({ Plot, Inputs }) {
  // Logarithmic, so that the density moves at a constant speed
  const size = Inputs.range([1, 1000], {
    value: 10,
    label: "Number of values n",
    transform: Math.log,
    format: Math.round,
  });
  const slider = size.querySelector("input[type=range]");
  // Fixed, to show the density moving
  const xlim = [-2, 12];

  return figure([size], (plots, summary) => {
    const n = Math.round(size.value);
    // Otherwise the browser gives log n
    slider.title = n;
    slider.setAttribute("aria-valuetext", n);
    const location = Math.log(n);
    const exact = (x) => (x < 0 ? 0 : n * Math.exp(-x) * (1 - Math.exp(-x)) ** (n - 1));
    const limit = (x) => n * Math.exp(-x - n * Math.exp(-x));
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of the largest value",
        ariaDescription: `Density of the largest of ${n} Exponential values with rate 1, and the Gumbel density with location ${format(location)} and scale 1`,
        x: { domain: xlim, label: "Largest value" },
        y: { domain: [0, 1], label: "Density" },
        marks: [
          line(Plot, curve(exact, xlim), colours.reference, 1.5),
          line(Plot, curve(limit, xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), "Exact"),
      item(lineKey(colours.curve), `Gumbel(${format(location)}, 1)`)
    );
  });
}

// ---- Values above a threshold, approaching a Generalised Pareto distribution ----

export function thresholdExcess({ Plot, Inputs }) {
  // The parameters of each distribution, and the shape of the limit
  const types = {
    Normal: { name: "normal", par: { mu: 0, sigma: 1 }, shape: 0 },
    "Gamma(3, 1)": { name: "gamma", par: { shape: 3, rate: 1 }, shape: 0 },
    Cauchy: { name: "cauchy", par: { location: 0, scale: 1 }, shape: 1 },
    "Student's t, 4 df": { name: "student-t", par: { df: 4, mu: 0, sigma: 1 }, shape: 0.25 },
    "Beta(2, 3)": { name: "beta", par: { shape1: 2, shape2: 3 }, shape: -1 / 3 },
  };
  const type = Inputs.select(Object.keys(types), { label: "Distribution of X" });
  const below = Inputs.range([0.5, 0.999], { value: 0.9, step: 0.001, label: "P(X ≤ u)" });

  return figure([type, below], (plots, summary) => {
    const { name, par, shape } = types[type.value];
    const { pdf, survival, quantile } = distributions[name];
    const u = quantile(below.value, par);
    const above = survival(u, par);
    // The densities are equal at 0
    const scale = above / pdf(u, par);
    const exact = (y) => pdf(u + y, par) / above;
    const limit = (y) => distributions["generalised-pareto"].pdf(y, { location: 0, scale, shape });
    const xlim = [0, 6 * scale];
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of the excess over the threshold",
        ariaDescription: `Density of X − u, given that X is more than ${format(u)}, and the Generalised Pareto density with scale ${format(scale)} and shape ${format(shape)}`,
        x: { domain: xlim, label: "Excess X − u" },
        y: { domain: [0, 1.2 / scale], label: "Density" },
        marks: [
          line(Plot, curve(exact, xlim), colours.reference, 1.5),
          line(Plot, curve(limit, xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), `Exact, above u = ${format(u)}`),
      item(lineKey(colours.curve), `GPD(0, ${format(scale)}, ${format(shape)})`)
    );
  });
}

// ---- Repeated random growth, approaching a Lognormal ----

export function growthPaths({ Plot, Inputs }) {
  const [low, high] = [0.7, 1.4]; // each factor is Uniform between these
  const [runs, longest, shown] = [500, 50, 40];
  // The mean and variance of the log of a factor
  const integral = (g) => (g(high) - g(low)) / (high - low);
  const mean = integral((u) => u * Math.log(u) - u);
  const variance = integral((u) => u * (Math.log(u) ** 2 - 2 * Math.log(u) + 2)) - mean ** 2;

  const simulate = () =>
    Array.from({ length: runs }, () => {
      const sizes = [1];
      for (let i = 0; i < longest; i++) {
        sizes.push(sizes[i] * (low + (high - low) * Math.random()));
      }
      return sizes;
    });
  let paths = simulate();
  const periods = Inputs.range([1, longest], { value: 20, step: 1, label: "Periods n" });
  const button = Inputs.button("Simulate again", {
    value: 0,
    reduce: (count) => ((paths = simulate()), count + 1),
  });

  return figure([periods, button], (plots, summary) => {
    const n = periods.value;
    const par = { mu: n * mean, sigma: Math.sqrt(n * variance) };
    const { quantile, pdf } = distributions.lognormal;
    const limits = [0, quantile(0.98, par)];
    const { width, height } = plotSize(plots);
    const growth = themedPlot(Plot, {
      width,
      height: 0.65 * height,
      ariaLabel: "Size after each period",
      ariaDescription: `${shown} simulations of ${n} periods of growth`,
      x: { domain: [0, n], label: "Period" },
      y: { domain: limits, label: "Size" },
      marks: paths.slice(0, shown).map((sizes, run) =>
        Plot.line(sizes.slice(0, n + 1), {
          x: (d, i) => i,
          y: (d) => d,
          stroke: run === shown - 1 ? colours.event : colours.area,
          strokeWidth: run === shown - 1 ? 2.5 : 1,
          strokeOpacity: run === shown - 1 ? 1 : 0.6,
          clip: true,
        })
      ),
    });

    const binWidth = limits[1] / 30;
    const counts = Array(30).fill(0);
    paths.forEach((sizes) => sizes[n] < limits[1] && counts[Math.floor(sizes[n] / binWidth)]++);
    const bins = counts.map((count, i) => ({
      x1: i * binWidth,
      x2: (i + 1) * binWidth,
      y: count / (runs * binWidth),
    }));
    const density = curve((x) => pdf(x, par), limits);
    const averages = [
      { name: "Median", x: Math.exp(par.mu), colour: colours.median },
      { name: "Mean", x: Math.exp(par.mu + par.sigma ** 2 / 2), colour: colours.mean },
    ];
    const top = 1.3 * Math.max(...density.map((d) => d.y));
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Histogram of the final sizes",
      ariaDescription: `${runs} simulations of ${n} periods, with the Lognormal density`,
      x: { domain: limits, label: `Size after ${n} period${n === 1 ? "" : "s"}` },
      y: { domain: [-0.05 * top, top], label: "Density" },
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
        ...averagePoints(Plot, averages, top),
        line(Plot, density, colours.curve),
      ],
    });
    plots.replaceChildren(growth, histogram);
    summary.replaceChildren(
      item(lineKey(colours.curve), "Lognormal density"),
      ...averages.map((a) => item(dotKey(a.colour), `${a.name} ${format(a.x)}`))
    );
  });
}

// ---- Brownian motion until it first reaches 1, with an Inverse Gaussian time ----

export function firstPassage({ Plot, Inputs }) {
  const [runs, steps, shown] = [500, 400, 20];
  // Standard Normal increments, and Uniform variables to decide whether a path reached
  // 1 between two steps. The same ones are used when the sliders change
  let random;
  const simulate = () => {
    const normal = () =>
      Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random());
    random = Array.from({ length: runs }, () => ({
      z: Float64Array.from({ length: steps }, normal),
      u: Float64Array.from({ length: steps }, Math.random),
    }));
  };
  simulate();
  const drift = Inputs.range([0.2, 3], { value: 1, step: 0.1, label: "Drift v" });
  const spread = Inputs.range([0.2, 2], { value: 0.7, step: 0.1, label: "Variability σ" });
  const button = Inputs.button([["Simulate again", (n) => (simulate(), n + 1)]], { value: 0 });

  return figure([drift, spread, button], (plots, summary) => {
    const [v, sigma] = [drift.value, spread.value];
    const par = { mean: 1 / v, shape: 1 / sigma ** 2 };
    const { pdf, quantile, mode } = distributions["inverse-gaussian"];
    const end = Math.min(quantile(0.98, par), 40 * mode(par));
    const dt = end / steps;
    const paths = random.map(({ z, u }) => {
      const path = [{ x: 0, y: 0 }];
      for (let i = 0; i < steps; i++) {
        const before = path[i].y;
        const after = before + v * dt + sigma * Math.sqrt(dt) * z[i];
        // The probability that a Brownian bridge between two points below 1 reaches 1
        const reached =
          after >= 1 || u[i] < Math.exp((-2 * (1 - before) * (1 - after)) / (sigma ** 2 * dt));
        if (reached) {
          const time = (i + 0.5) * dt;
          return { path: [...path, { x: time, y: 1 }], time };
        }
        path.push({ x: (i + 1) * dt, y: after });
      }
      return { path, time: Infinity };
    });

    const { width, height } = plotSize(plots);
    const first = paths.slice(0, shown);
    const lowest = Math.min(-0.2, ...first.flatMap((d) => d.path.map((p) => p.y)));
    const motion = themedPlot(Plot, {
      width,
      height: 0.75 * height,
      ariaLabel: "Paths of Brownian motion with drift",
      ariaDescription: `${shown} simulations with drift ${v} and variability ${sigma}, each stopped when it reaches 1`,
      x: { domain: [0, end], label: "Time" },
      y: { domain: [lowest, 1.1], label: "Position" },
      marks: [
        ...first.map(({ path }, i) =>
          Plot.line(path, {
            x: "x",
            y: "y",
            stroke: i === shown - 1 ? colours.event : colours.area,
            strokeWidth: i === shown - 1 ? 2 : 1,
            strokeOpacity: i === shown - 1 ? 1 : 0.6,
            clip: true,
          })
        ),
        Plot.ruleY([1], { stroke: colours.reference }),
      ],
    });

    const binWidth = end / 40;
    const counts = Array(40).fill(0);
    paths.forEach(({ time }) => time < end && counts[Math.floor(time / binWidth)]++);
    const bins = counts.map((count, i) => ({
      x1: i * binWidth,
      x2: (i + 1) * binWidth,
      y: count / (runs * binWidth),
    }));
    const density = curve((x) => pdf(x, par), [0, end]);
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Histogram of the times taken to reach 1",
      ariaDescription: `${runs} simulations, with the Inverse Gaussian density`,
      x: { domain: [0, end], label: "Time taken to reach 1" },
      y: { domain: [0, 1.4 * Math.max(...density.map((d) => d.y))], label: "Density" },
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
        line(Plot, density, colours.curve),
      ],
    });
    plots.replaceChildren(motion, histogram);
    summary.replaceChildren(
      item(
        lineKey(colours.curve),
        `Inverse Gaussian density with mean ${format(par.mean)} and shape ${format(par.shape)}`
      )
    );
  });
}

// ---- Prior and posterior densities of a Normal variance ----

export function variancePosterior({ Plot, Inputs }) {
  const [prior, observed] = [1, 2]; // the prior scale, and the average squared deviation
  const df = Inputs.range([1, 50], { value: 5, step: 1, label: "Prior df ν₀" });
  const size = Inputs.range([1, 100], { value: 20, step: 1, label: "Sample size n" });
  const { pdf, quantile, mode } = distributions["inverse-gamma"];
  const parameters = (nu, value) => ({ shape: nu / 2, scale: (nu * value) / 2 });

  return figure([df, size], (plots, summary) => {
    const total = df.value + size.value;
    const value = (df.value * prior + size.value * observed) / total;
    const before = parameters(df.value, prior);
    const after = parameters(total, value);
    const xlim = [0, 5];
    const top = 1.08 * Math.max(...[before, after].map((par) => pdf(mode(par), par)));
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Prior and posterior densities of a variance",
        ariaDescription: `Prior with ${df.value} degrees of freedom, and posterior after ${size.value} observations`,
        x: { domain: xlim, label: "Variance" },
        y: { domain: [0, top], label: "Density" },
        marks: [
          Plot.ruleX([observed], { stroke: colours.event, strokeWidth: 2 }),
          line(Plot, curve((x) => pdf(x, before), xlim), colours.reference, 1.5),
          line(Plot, curve((x) => pdf(x, after), xlim), colours.curve),
        ],
      })
    );
    const interval = [0.025, 0.975].map((p) => quantile(p, after).toFixed(2));
    summary.replaceChildren(
      item(lineKey(colours.reference), "Prior"),
      item(lineKey(colours.curve), "Posterior"),
      item(lineKey(colours.event), `Average squared deviation ${observed}`),
      item(`95% credible interval ${interval[0]} to ${interval[1]}`)
    );
  });
}

// ---- The mean and median of a growing sample from a Cauchy distribution ----

export function cauchyAverages({ Plot, Inputs }) {
  const size = 1000;
  let averages;
  const simulate = () => {
    const sorted = [];
    let total = 0;
    averages = Array.from({ length: size }, (_, i) => {
      const x = Math.tan(Math.PI * (Math.random() - 0.5));
      total += x;
      const place = sorted.findIndex((value) => value > x);
      sorted.splice(place < 0 ? i : place, 0, x);
      const middle = (sorted[i >> 1] + sorted[(i + 1) >> 1]) / 2;
      return { n: i + 1, mean: total / (i + 1), median: middle };
    });
  };
  simulate();
  const button = Inputs.button([["Simulate again", (n) => (simulate(), n + 1)]], { value: 0 });

  return figure([button], (plots, summary) => {
    const { width, height } = plotSize(plots);
    const path = (name) => averages.map((d) => ({ x: d.n, y: d[name] }));
    // The axis always includes -2 to 2, so that small changes don't look large
    const values = averages.flatMap((d) => [d.mean, d.median]);
    const domain = [Math.min(-2, ...values), Math.max(2, ...values)];
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Mean and median of the first n observations, against n",
        ariaDescription: `A sample of ${size} from a standard Cauchy distribution`,
        x: { domain: [0, size], label: "Number of observations n" },
        y: { domain, label: "Average" },
        marks: [
          line(Plot, path("mean"), colours.mean),
          line(Plot, path("median"), colours.median),
        ],
      })
    );
    const last = averages.at(-1);
    summary.replaceChildren(
      item(lineKey(colours.mean), `Mean of all ${size} observations ${last.mean.toFixed(2)}`),
      item(lineKey(colours.median), `Median ${last.median.toFixed(2)}`)
    );
  });
}

// ---- A binary variable from an unobserved Logistic or Normal variable ----

export function binaryThreshold({ Plot, Inputs }) {
  const types = {
    Logistic: {
      pdf: (x, eta) => distributions.logistic.pdf(x, { location: eta, scale: 1 }),
      cdf: (eta) => distributions.logistic.cdf(eta, { location: 0, scale: 1 }),
    },
    Normal: {
      pdf: (x, eta) => dnorm(x - eta),
      cdf: (eta) => distributions.normal.cdf(eta, { mu: 0, sigma: 1 }),
    },
  };
  const type = Inputs.select(Object.keys(types), { label: "Distribution of X" });
  const location = Inputs.range([-5, 5], { value: 1, step: 0.1, label: "Location η" });
  const xlim = [-10, 10];

  return figure([type, location], (plots, summary) => {
    const { pdf, cdf } = types[type.value];
    const eta = location.value;
    const probability = cdf(eta);
    const { width, height } = plotSize(plots);
    const density = (x) => pdf(x, eta);
    const panel = (options) => themedPlot(Plot, { width, height: 0.8 * height, ...options });
    plots.replaceChildren(
      panel({
        ariaLabel: "Density of X, with the area above zero shaded",
        x: { domain: xlim, label: "x" },
        y: { domain: [0, 0.45], label: "Density of X" },
        marks: [
          Plot.areaY(curve(density, [0, xlim[1]]), { x: "x", y: "y", fill: colours.area }),
          line(Plot, curve(density, xlim), colours.curve),
          Plot.ruleX([0], { stroke: colours.reference }),
        ],
      }),
      panel({
        ariaLabel: "Probability that Y is 1, for each location",
        x: { domain: xlim, label: "Location η" },
        y: { domain: [0, 1], label: "P(Y = 1)" },
        marks: [
          Plot.ruleX([eta], { y1: 0, y2: probability, stroke: colours.area, strokeWidth: 4 }),
          line(Plot, curve(cdf, xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(`Area above zero = P(Y = 1) = ${probability.toFixed(3)}`),
      item(`Log odds ${format(Math.log(probability / (1 - probability)))}`)
    );
  });
}

// ---- A generalised Logistic density, compared with the standard Logistic ----

export function generalisedLogistic({ Plot, Inputs }) {
  const left = Inputs.range([0.5, 5], { value: 3, step: 0.1, label: "Left shape α" });
  const right = Inputs.range([0.5, 5], { value: 1, step: 0.1, label: "Right shape β" });
  const xlim = [-10, 10];
  const standard = { location: 0, scale: 1 };

  return figure([left, right], (plots, summary) => {
    const [alpha, beta] = [left.value, right.value];
    // The density of a transformed Beta variable
    const f = (z) => {
      const y = distributions.logistic.cdf(z, standard);
      return distributions.beta.pdf(y, { shape1: alpha, shape2: beta }) * y * (1 - y);
    };
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of a generalised Logistic distribution",
        ariaDescription: `Generalised Logistic density with α = ${alpha} and β = ${beta}, and the standard Logistic density`,
        x: { domain: xlim, label: "z" },
        y: { domain: [0, 0.65], label: "Density f(z)" },
        marks: [
          line(Plot, curve((z) => distributions.logistic.pdf(z, standard), xlim), colours.reference, 1.5),
          line(Plot, curve(f, xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), "α = 1, β = 1"),
      item(lineKey(colours.curve), `α = ${alpha}, β = ${beta}`)
    );
  });
}

// A symmetric density f, and two ways to skew it
export function skewedDensities({ Plot, Inputs }) {
  const standard = { mu: 0, sigma: 1 };
  const t = { ...standard, df: 3 };
  const symmetric = {
    Normal: {
      f: (x) => distributions.normal.pdf(x, standard),
      cdf: (x) => distributions.normal.cdf(x, standard),
    },
    Laplace: {
      f: (x) => 0.5 * Math.exp(-Math.abs(x)),
      cdf: (x) => (x < 0 ? 0.5 * Math.exp(x) : 1 - 0.5 * Math.exp(-x)),
    },
    "Student's t, 3 df": {
      f: (x) => distributions["student-t"].pdf(x, t),
      cdf: (x) => distributions["student-t"].cdf(x, t),
    },
  };
  const type = Inputs.select(Object.keys(symmetric), { label: "Symmetric density" });
  const alpha = Inputs.range([-10, 10], { value: 2, step: 0.1, label: "Azzalini α" });
  const gamma = Inputs.range([0.2, 5], { value: 1.5, step: 0.1, label: "Fernández–Steel γ" });
  const xlim = [-6, 6];

  return figure([type, alpha, gamma], (plots, summary) => {
    const { f, cdf } = symmetric[type.value];
    const [a, g] = [alpha.value, gamma.value];
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "A symmetric density, and two skewed versions",
        ariaDescription: `${type.value} density, with α = ${a} and γ = ${g}`,
        x: { domain: xlim, label: "x" },
        y: { domain: [0, 0.8], label: "Density f(x)" },
        marks: [
          line(Plot, curve(f, xlim), colours.reference, 1.5),
          line(Plot, curve((x) => 2 * f(x) * cdf(a * x), xlim), colours.curve),
          line(
            Plot,
            curve((x) => (2 / (g + 1 / g)) * f(x >= 0 ? x / g : x * g), xlim),
            colours.event
          ),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), "Symmetric"),
      item(lineKey(colours.curve), "Azzalini"),
      item(lineKey(colours.event), "Fernández and Steel")
    );
  });
}

// ---- An asymmetric Laplace density, compared with the symmetric one ----

export function asymmetricLaplace({ Plot, Inputs }) {
  const asymmetry = Inputs.range([0.05, 0.95], { value: 0.2, step: 0.01, label: "Asymmetry τ" });
  const xlim = [-5, 5];
  // Only the shape changes, because the variance is always 1
  const scale = (tau) => (tau * (1 - tau)) / Math.sqrt(1 - 2 * tau + 2 * tau * tau);
  const density = (tau) => {
    const sigma = scale(tau);
    return (x) => ((tau * (1 - tau)) / sigma) * Math.exp((-x * (x <= 0 ? tau - 1 : tau)) / sigma);
  };

  return figure([asymmetry], (plots, summary) => {
    const tau = asymmetry.value;
    const f = density(tau);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of an asymmetric Laplace distribution",
        ariaDescription: `Asymmetric Laplace density with location 0, variance 1 and τ = ${tau}, with the area below 0 shaded, and the symmetric Laplace density with variance 1`,
        x: { domain: xlim, label: "x" },
        y: { domain: [0, 1], label: "Density f(x)" },
        marks: [
          Plot.areaY(curve(f, [xlim[0], 0]), { x: "x", y: "y", fill: colours.area }),
          line(Plot, curve(density(0.5), xlim), colours.reference, 1.5),
          line(Plot, curve(f, xlim), colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.reference), "τ = 0.5"),
      item(lineKey(colours.curve), `τ = ${tau}`),
      item(`Scale σ = ${format(scale(tau))}`),
      item(`Mean ${format((1 - 2 * tau) / Math.sqrt(1 - 2 * tau + 2 * tau * tau))}`)
    );
  });
}

// ---- QQ plots of samples from different distributions, against a Normal ----

export function qqPatterns({ Plot, Inputs }) {
  const normal = { mu: 0, sigma: 1 };
  const uniform = Math.random;
  const z = () => distributions.normal.quantile(1 - uniform(), normal);
  const component = (x, mu) => 0.5 * dnorm((x - mu) / 0.5) / 0.5;
  const t = { df: 3, mu: 0, sigma: 1 };
  const sources = {
    Normal: { pdf: dnorm, xlim: [-4, 4], generate: z },
    "Skewed to the right": {
      pdf: (x) => (x > 0 ? x * Math.exp(-x) : 0),
      xlim: [-0.5, 8],
      generate: () => -Math.log((1 - uniform()) * (1 - uniform())),
    },
    "Skewed to the left": {
      pdf: (x) => (x < 0 ? -x * Math.exp(x) : 0),
      xlim: [-8, 0.5],
      generate: () => Math.log((1 - uniform()) * (1 - uniform())),
    },
    "Long tails": {
      pdf: (x) => distributions["student-t"].pdf(x, t),
      xlim: [-8, 8],
      generate: () => z() / Math.sqrt((z() ** 2 + z() ** 2 + z() ** 2) / 3),
    },
    "Short tails": {
      pdf: (x) => (x >= 0 && x <= 1 ? 1 : 0),
      xlim: [-0.25, 1.25],
      generate: uniform,
    },
    "Two groups": {
      pdf: (x) => component(x, -1.5) + component(x, 1.5),
      xlim: [-4, 4],
      generate: () => (uniform() < 0.5 ? -1.5 : 1.5) + 0.5 * z(),
    },
  };
  const source = Inputs.select(Object.keys(sources), {
    label: "Distribution",
    value: "Skewed to the right",
  });
  const size = Inputs.range([10, 500], { value: 100, step: 10, label: "Sample size n" });
  const button = Inputs.button("New sample");
  let sample = [];
  const simulate = () => {
    sample = Array.from({ length: size.value }, sources[source.value].generate);
    sample.sort((a, b) => a - b);
  };
  simulate();
  [source, size, button].forEach((input) => input.addEventListener("input", simulate));

  return figure([source, size, button], (plots, summary) => {
    const { pdf, xlim } = sources[source.value];
    const n = sample.length;
    const mean = sample.reduce((a, b) => a + b) / n;
    const sd = Math.sqrt(sample.reduce((sum, x) => sum + (x - mean) ** 2, 0) / (n - 1));
    const points = sample.map((y, i) => ({
      x: distributions.normal.quantile((i + 1) / (n + 1), normal),
      y,
    }));
    const { width, height } = plotSize(plots);
    const ends = [-3.2, 3.2].map((x) => ({ x, y: mean + sd * x }));
    const values = [...sample, ...ends.map((d) => d.y)];
    const density = curve(pdf, xlim);
    const top = 1.08 * Math.max(...density.map((d) => d.y));
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height: Math.max(0.6 * height, 170),
        ariaLabel: "Density of the distribution, with the sample",
        ariaDescription: `${source.value}, with ${n} observations marked on the axis`,
        x: { domain: xlim, label: "x" },
        y: { domain: [0, top], label: "Density f(x)" },
        marks: [
          line(Plot, density, colours.curve),
          Plot.ruleX(sample, {
            y1: 0,
            y2: 0.08 * top,
            stroke: colours.event,
            strokeOpacity: 0.6,
            clip: true,
          }),
        ],
      }),
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "QQ plot of the sample against a Normal distribution",
        ariaDescription: `${n} points, with a line for a Normal distribution with the same mean and standard deviation`,
        x: { domain: [-3.2, 3.2], label: "Standard Normal quantile" },
        y: { domain: [Math.min(...values), Math.max(...values)], label: "Observation" },
        marks: [
          line(Plot, ends, colours.reference, 1.5),
          Plot.dot(points, { x: "x", y: "y", fill: colours.event, r: 3 }),
        ],
      })
    );
    summary.replaceChildren(
      item(dotKey(colours.event), "Observations"),
      item(lineKey(colours.reference), "Normal, with the same mean and standard deviation")
    );
  });
}

// ---- Hypergeometric distributions approaching a Binomial ----

export function hypergeometricLimit({ Plot, Inputs }) {
  const { pdf, sd } = distributions.hypergeometric;
  const prob = 0.4;
  const population = Inputs.range([20, 500], { value: 20, step: 10, label: "Population N" });
  const sample = Inputs.range([1, 20], { value: 10, step: 1, label: "Sample size k" });

  return figure([population, sample], (plots, summary) => {
    const k = sample.value;
    const m = Math.round(prob * population.value);
    const par = { m, n: population.value - m, k };
    const xlim = [0, k];
    const hypergeometric = mass((x) => pdf(x, par), xlim);
    const binomial = mass((x) => binomialPmf(x, k, prob), xlim);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Hypergeometric and Binomial probabilities",
        ariaDescription: `A sample of ${k} from a population of ${population.value}, without and with replacement`,
        x: { domain: xlim, label: "x" },
        y: {
          domain: [0, 1.08 * Math.max(...[...hypergeometric, ...binomial].map((d) => d.y))],
          label: "Probability f(x)",
        },
        marks: [
          ...spikes(Plot, hypergeometric, colours.curve),
          Plot.dot(binomial, {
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
      item(dotKey(colours.curve), `Hypergeometric(${m}, ${par.n}, ${k})`),
      item(key, `Binomial(${k}, ${prob})`),
      item(`Variances ${format(sd(par) ** 2)} and ${format(k * prob * (1 - prob))}`)
    );
  });
}

// ---- Truncating a distribution, with movable limits ----

export function truncation({ Plot, Inputs }) {
  const gammaPar = { shape: 3, rate: 1 };
  const poissonPar = { lambda: 3 };
  const xlim = [0, 10];
  // The probability, mean and standard deviation of the values from a to b
  const fromMoments = (prob, first, second) => {
    const mean = first / prob;
    return { prob, mean, sd: Math.sqrt(Math.max(0, second / prob - mean ** 2)) };
  };
  const types = {
    Gamma: {
      f: (x) => distributions.gamma.pdf(x, gammaPar),
      // x f(x) and x^2 f(x) are multiples of Gamma densities with larger shapes
      kept(a, b) {
        const part = (shape) => pgamma(b, shape) - pgamma(a, shape);
        return fromMoments(part(3), 3 * part(4), 12 * part(5));
      },
    },
    Poisson: {
      discrete: true,
      f: (x) => distributions.poisson.pdf(x, poissonPar),
      kept(a, b) {
        const values = mass(this.f, [a, b]);
        const sum = (g) => values.reduce((total, { x, y }) => total + g(x) * y, 0);
        return fromMoments(sum(() => 1), sum((x) => x), sum((x) => x * x));
      },
    },
  };
  const type = Inputs.select(Object.keys(types), { label: "Distribution" });
  const lower = Inputs.range([0, 8], { value: 1.5, step: 0.5, label: "Lower limit a" });
  const upper = Inputs.range([1, 10], { value: 5, step: 0.5, label: "Upper limit b" });

  return figure([type, lower, upper], (plots, summary) => {
    const a = lower.value;
    const b = upper.value;
    if (a >= b) {
      plots.replaceChildren();
      summary.textContent = "The lower limit must be less than the upper limit.";
      return;
    }
    const { f, kept, discrete } = types[type.value];
    const { prob, mean, sd } = kept.call(types[type.value], a, b);
    const truncated = (x) => f(x) / prob;
    const inside = discrete ? mass(truncated, [a, b]) : curve(truncated, [a, b]);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: `${discrete ? "Mass" : "Density"} function before and after truncation`,
        ariaDescription: `${type.value} distribution truncated to the values from ${a} to ${b}`,
        x: { domain: xlim, label: "x" },
        y: {
          domain: [0, 1.08 * Math.max(...inside.map((d) => d.y))],
          label: discrete ? "Probability" : "Density",
        },
        marks: discrete
          ? [
              ...spikes(Plot, inside, colours.curve),
              Plot.dot(mass(f, xlim), { x: "x", y: "y", fill: colours.reference, r: 3.5 }),
            ]
          : [
              Plot.areaY(curve(f, [a, b]), {
                x: "x",
                y: "y",
                fill: colours.area,
                fillOpacity: 0.6,
              }),
              line(Plot, curve(f, xlim), colours.reference, 1.5),
              line(
                Plot,
                [{ x: a, y: 0 }, ...inside, { x: b, y: 0 }],
                colours.curve
              ),
            ],
      })
    );
    const key = discrete ? dotKey : lineKey;
    summary.replaceChildren(
      item(key(colours.reference), type.value),
      item(key(colours.curve), "Truncated"),
      item(`Probability kept ${format(prob)}`),
      item(`Mean ${format(mean)}`),
      item(`Standard deviation ${format(sd)}`)
    );
  });
}

// ---- Categorical probabilities, with the entropy ----

export function categoricalMass({ Plot, Inputs }) {
  const weights = [5, 3, 2, 1].map((value, i) =>
    Inputs.range([0, 10], { value, step: 0.5, label: `Weight ${i + 1}` })
  );

  return figure(weights, (plots, summary) => {
    const w = weights.map((input) => input.value);
    const total = w.reduce((a, b) => a + b);
    if (total === 0) {
      plots.replaceChildren();
      summary.textContent = "At least one weight must be positive.";
      return;
    }
    const values = w.map((d, i) => ({ x: i + 1, y: d / total }));
    const modes = values.filter((d, i) => w[i] === Math.max(...w));
    const entropy = -values.reduce((sum, { y }) => sum + (y > 0 ? y * Math.log(y) : 0), 0);
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Probability mass function",
        ariaDescription: `Probabilities ${values.map((d) => format(d.y)).join(", ")}`,
        x: { domain: [1, w.length], label: "Category" },
        y: { domain: [-0.05, 1], label: "Probability" },
        marks: [
          ...spikes(Plot, values, colours.curve),
          Plot.dot(modes, { x: "x", y: () => -0.05, fill: colours.mode, r: 3 }),
        ],
      })
    );
    summary.replaceChildren(
      item(`Probabilities ${values.map((d) => format(d.y)).join(", ")}`),
      item(dotKey(colours.mode), `Mode ${modes.map((d) => d.x).join(", ")}`),
      item(`Entropy ${format(Math.abs(entropy))} (at most log 4 = ${format(Math.log(4))})`)
    );
  });
}

// ---- The category with the largest score is Categorical ----

export function gumbelMax({ Plot, Inputs }) {
  const sliders = [1, 0.5, -0.5].map((value, i) =>
    Inputs.range([-3, 3], { value, step: 0.1, label: `Fixed part η${"₁₂₃"[i]}` })
  );
  const k = sliders.length;
  let tally = Array(k).fill(0);
  let scores = [];
  const add = (n) => {
    for (let i = 0; i < n; i++) {
      scores = sliders.map((s) => s.value - Math.log(-Math.log(1 - Math.random())));
      tally[scores.indexOf(Math.max(...scores))]++;
    }
  };
  const restart = () => {
    tally = Array(k).fill(0);
    scores = [];
  };
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => (add(1), n + 1)],
      ["Simulate 500 times", (n) => (add(500), n + 1)],
      ["Start again", (n) => (restart(), n + 1)],
    ],
    { value: 0 }
  );
  // Earlier simulations were for different probabilities
  sliders.forEach((s) => s.addEventListener("input", restart));

  return figure([...sliders, buttons], (plots, summary) => {
    const eta = sliders.map((s) => s.value);
    const total = eta.reduce((sum, e) => sum + Math.exp(e), 0);
    const prob = eta.map((e, i) => ({ x: i + 1, y: Math.exp(e) / total }));
    const best = scores.indexOf(Math.max(...scores));
    const latest = scores.map((y, i) => ({ x: i + 1, from: eta[i], y }));
    const { width, height } = plotSize(plots);
    const x = { domain: [0.5, k + 0.5], label: "Category" };
    const top = themedPlot(Plot, {
      width,
      height: 0.8 * height,
      ariaLabel: "Scores of the categories in the latest simulation, with the largest filled in",
      x,
      y: { domain: [-5, 10], label: "Score" },
      marks: [
        Plot.ruleX(latest, { x: "x", y1: "from", y2: "y", stroke: "#999", strokeWidth: 2, clip: true }),
        Plot.ruleY(eta, {
          y: (d) => d,
          x1: (d, i) => i + 0.8,
          x2: (d, i) => i + 1.2,
          stroke: colours.reference,
          strokeWidth: 2,
        }),
        Plot.dot(latest, {
          x: "x",
          y: "y",
          r: 6,
          fill: (d, i) => (i === best ? colours.event : "#fff"),
          stroke: colours.event,
          strokeWidth: 2,
          clip: true,
        }),
      ],
    });
    const n = tally.reduce((a, b) => a + b);
    const bars = tally.map((count, i) => ({
      x1: i + 0.6,
      x2: i + 1.4,
      y: count / Math.max(n, 1),
    }));
    const bottom = themedPlot(Plot, {
      width,
      height: 0.8 * height,
      ariaLabel: "Proportion of simulations in which each category had the largest score",
      ariaDescription: `${n} simulations, with probabilities ${prob.map((d) => format(d.y)).join(", ")}`,
      x,
      y: { domain: [0, 1], label: "Proportion" },
      marks: [
        Plot.rect(bars, {
          x1: "x1",
          x2: "x2",
          y1: 0,
          y2: "y",
          fill: colours.area,
          fillOpacity: 0.6,
        }),
        Plot.dot(prob, { x: "x", y: "y", fill: colours.curve, r: 4 }),
      ],
    });
    plots.replaceChildren(top, bottom);
    summary.replaceChildren(
      item(dotKey(colours.curve), `Probabilities ${prob.map((d) => format(d.y)).join(", ")}`),
      item(
        n === 0
          ? "Press a button to simulate."
          : `${n} simulation${n === 1 ? "" : "s"}, with category ${best + 1} the largest in the latest`
      )
    );
  });
}

// ---- F statistics from a one-way analysis of variance ----

export function fStatistics({ Plot, Inputs }) {
  const groups = Inputs.range([2, 6], { value: 3, step: 1, label: "Number of groups g" });
  const size = Inputs.range([2, 20], { value: 10, step: 1, label: "Observations per group" });
  const spread = Inputs.range([0, 0.6], {
    value: 0,
    step: 0.1,
    label: "Standard deviation of the true means",
  });
  let statistics = [];
  let latest = [];
  // The Box-Muller transform
  const normal = () =>
    Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random());
  const average = (x) => x.reduce((a, b) => a + b) / x.length;
  const squares = (x, centre) => x.reduce((sum, z) => sum + (z - centre) ** 2, 0);
  const add = (count) => {
    const g = groups.value;
    const n = size.value;
    // Equally spaced, and the observations have standard deviation 1
    const centre = (i) => spread.value * (i - (g - 1) / 2) * Math.sqrt(12 / (g * g - 1));
    for (let i = 0; i < count; i++) {
      latest = Array.from({ length: g }, (_, i) =>
        Array.from({ length: n }, () => centre(i) + normal())
      );
      const means = latest.map(average);
      const between = (n * squares(means, average(means))) / (g - 1);
      const within =
        latest.reduce((sum, x, i) => sum + squares(x, means[i]), 0) / (g * (n - 1));
      statistics.push(between / within);
    }
  };
  const restart = () => {
    statistics = [];
    latest = [];
  };
  const buttons = Inputs.button(
    [
      ["Simulate once", (n) => (add(1), n + 1)],
      ["Simulate 1000 times", (n) => (add(1000), n + 1)],
      ["Start again", (n) => (restart(), n + 1)],
    ],
    { value: 0 }
  );
  // Earlier statistics had a different distribution
  [groups, size, spread].forEach((input) => input.addEventListener("input", restart));

  return figure([groups, size, spread, buttons], (plots, summary) => {
    const g = groups.value;
    const central = { df1: g - 1, df2: g * (size.value - 1) };
    const par = { ...central, ncp: g * size.value * spread.value ** 2 };
    const { width, height } = plotSize(plots);
    const row = (i) => (2 * i + 1) / g - 1;
    const observations = themedPlot(Plot, {
      width,
      height: 60 + 22 * g,
      ariaLabel: "Observations in the latest simulation, with a row for each group and its mean",
      x: { domain: [-5, 5], label: "Observation" },
      marks: [
        Plot.dot(
          latest.flatMap((x, i) => x.map((value) => ({ x: value, y: row(i) }))),
          { x: "x", y: "y", r: 4, fill: colours.event, clip: true }
        ),
        Plot.ruleX(
          latest.map((x, i) => ({ x: average(x), y1: row(i) - 0.7 / g, y2: row(i) + 0.7 / g })),
          { x: "x", y1: "y1", y2: "y2", stroke: colours.mean, strokeWidth: 2.5, clip: true }
        ),
      ],
    });
    const upper = 8;
    const binWidth = 0.25;
    const n = statistics.length;
    const counts = Array(upper / binWidth).fill(0);
    statistics.forEach((x) => {
      if (x < upper) counts[Math.floor(x / binWidth)]++;
    });
    const bins = counts.map((count, i) => ({
      x1: i * binWidth,
      x2: (i + 1) * binWidth,
      y: count / (Math.max(n, 1) * binWidth),
    }));
    const histogram = themedPlot(Plot, {
      width,
      height,
      ariaLabel: "Histogram of the simulated F statistics",
      ariaDescription: `${n} simulations, with the density of the statistic, and the F density with ${par.df1} and ${par.df2} degrees of freedom`,
      x: { domain: [0, upper], label: "F statistic" },
      y: { domain: [0, g === 2 ? 1.7 : g === 3 ? 1.1 : 0.9], label: "Density" },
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
        line(Plot, curve((x) => noncentralFPdf(x, par), [0, upper]), colours.curve),
        line(Plot, curve((x) => distributions.f.pdf(x, central), [0, upper]), colours.reference, 1.5),
      ],
    });
    plots.replaceChildren(observations, histogram);
    const critical = distributions.f.quantile(0.95, central);
    const beyond = statistics.filter((x) => x > critical).length;
    summary.replaceChildren(
      item(lineKey(colours.curve), "Density of the statistic"),
      item(lineKey(colours.reference), `F(${par.df1}, ${par.df2})`),
      item(`P(F > ${critical.toFixed(2)}) = ${noncentralFUpper(critical, par).toFixed(3)}`),
      item(
        n === 0
          ? "Press a button to simulate."
          : `Proportion in ${n} simulation${n === 1 ? "" : "s"} ${(beyond / n).toFixed(3)}`
      )
    );
  });
}

// ---- A zero-inflated Poisson, and a Poisson or Negative Binomial to compare ----

export function zeroInflation({ Plot, Inputs }) {
  const types = ["Poisson", "Negative Binomial"];
  const inflation = Inputs.range([0, 0.9], {
    value: 0.3,
    step: 0.01,
    label: "Inflation probability ω",
  });
  const rate = Inputs.range([0.5, 12], { value: 4, step: 0.1, label: "Poisson mean λ" });
  const compare = Inputs.select(types, { label: "Compare with" });
  const xlim = [0, 25];

  return figure([inflation, rate, compare], (plots, summary) => {
    const omega = inflation.value;
    const lambda = rate.value;
    const poisson = (x) => distributions.poisson.pdf(x, { lambda });
    const inflated = mass((x) => omega * (x === 0) + (1 - omega) * poisson(x), xlim);
    const mean = (1 - omega) * lambda;
    const size = (1 - omega) / omega;
    const prob = 1 / (1 + omega * lambda);
    // Without inflation, the limit of the Negative Binomial is the same Poisson
    const other = mass(
      compare.value === types[0] || omega === 0
        ? poisson
        : (x) => distributions["negative-binomial"].pdf(x, { size, prob }),
      xlim
    );
    const { width, height } = plotSize(plots);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Zero-inflated Poisson probabilities, and those of another distribution",
        ariaDescription: `Inflation probability ${omega} and Poisson mean ${lambda}, compared with a ${compare.value} distribution`,
        x: { domain: xlim, label: "x" },
        y: {
          domain: [0, 1.08 * Math.max(...[...inflated, ...other].map((d) => d.y))],
          label: "Probability f(x)",
        },
        marks: [
          ...spikes(Plot, inflated, colours.curve),
          Plot.dot(other, {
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
      item(dotKey(colours.curve), "Zero-inflated Poisson"),
      item(key, compare.value),
      item(`P(X = 0) = ${format(inflated[0].y)} and ${format(other[0].y)}`),
      item(`Inflated mean ${format(mean)}, variance ${format(mean * (1 + omega * lambda))}`)
    );
  });
}

// The density of a variable before and after a transformation, with strips of equal
// probability. For transformed.qmd
export function transformedDensity({ Plot, Inputs }) {
  const par = { shape: 3, rate: 1 };
  const f = (x) => distributions.gamma.pdf(x, par);
  const xlim = [0, 10];
  // `slope` is the absolute derivative of the inverse, the Jacobian
  const transformations = {
    "√x": { g: Math.sqrt, inverse: (y) => y * y, slope: (y) => 2 * y, xlim: [0, 4], ylim: [0, 1] },
    "x²": {
      g: (x) => x * x,
      inverse: Math.sqrt,
      slope: (y) => 1 / (2 * Math.sqrt(y)),
      xlim: [0, 80],
      ylim: [0, 0.1],
    },
    "log x": { g: Math.log, inverse: Math.exp, slope: Math.exp, xlim: [-2, 3], ylim: [0, 0.8] },
    "1/x": { g: (x) => 1 / x, inverse: (y) => 1 / y, slope: (y) => 1 / (y * y), xlim: [0, 2], ylim: [0, 2.5] },
  };
  const transformation = Inputs.select(Object.keys(transformations), { label: "Function g(x)" });
  const value = Inputs.range([1, 8], { value: 4, step: 0.1, label: "Value x" });

  return figure([transformation, value], (plots, summary) => {
    const { g, inverse, slope, ...axes } = transformations[transformation.value];
    const x = value.value;
    const y = g(x);
    const fY = (y) => f(inverse(y)) * slope(y);
    const strip = [x - 0.25, x + 0.25];
    const { width, height } = plotSize(plots);
    const panel = (density, xlim, ylim, strip, label, ariaLabel) =>
      themedPlot(Plot, {
        width,
        height: 0.8 * height,
        ariaLabel,
        x: { domain: xlim, label },
        y: { domain: ylim, label: "Density" },
        marks: [
          Plot.areaY(curve(density, strip), { x: "x", y: "y", fill: colours.area }),
          line(Plot, curve(density, xlim), colours.curve),
        ],
      });
    plots.replaceChildren(
      panel(f, xlim, [0, 0.3], strip, "x", "Density of X, with a strip shaded around x"),
      panel(
        fY,
        axes.xlim,
        axes.ylim,
        strip.map(g).sort((a, b) => a - b),
        "y",
        "Density of Y, with the transformed strip shaded"
      )
    );
    summary.replaceChildren(
      element("span", "", `y = ${format(y)}`),
      element("span", "", `Density of X = ${format(f(x))}`),
      element("span", "", `Jacobian = ${format(slope(y))}`),
      element("span", "", `Density of Y = ${format(fY(y))}`)
    );
  });
}

// ---- The density of a sum, as the area under a product of densities ----

export function convolution({ Plot, Inputs }) {
  const pair = Inputs.select(Object.keys(convolutions), { label: "Distributions of X and Y" });
  const total = Inputs.range([0, 12], { value: 5, step: 0.1, label: "Sum s" });
  const xlim = [-4, 12];

  return figure([pair, total], (plots, summary) => {
    const f = convolutions[pair.value];
    const s = total.value;
    const reversed = (x) => f.y(s - x);
    const { width, height } = plotSize(plots);
    const panel = (marks, top, label, y, ariaLabel) =>
      themedPlot(Plot, {
        width,
        height: 0.8 * height,
        ariaLabel,
        x: { domain: xlim, label },
        y: { domain: [0, top], label: y },
        marks,
      });
    plots.replaceChildren(
      panel(
        [
          Plot.areaY(curve((x) => f.x(x) * reversed(x), xlim), { x: "x", y: "y", fill: colours.area }),
          line(Plot, curve(f.x, xlim), colours.curve),
          line(Plot, curve(reversed, xlim), colours.event),
        ],
        0.52,
        "x",
        "Density",
        "Density of X, the density of Y reversed and shifted, and the area under their product"
      ),
      panel(
        [
          line(Plot, curve(f.sum, xlim), colours.curve),
          Plot.dot([s], { x: (d) => d, y: f.sum, fill: colours.area, stroke: colours.reference, r: 6 }),
        ],
        0.27,
        "s",
        "Density of X + Y",
        "Density of the sum, with a point at s"
      )
    );
    summary.replaceChildren(
      item(lineKey(colours.curve), "Density of X"),
      item(lineKey(colours.event), "Density of Y at s − x"),
      item(dotKey(colours.area), `Area = density of X + Y at ${format(s)} = ${format(f.sum(s))}`)
    );
  });
}

// ---- A mixture of N(0, 1) and another Normal distribution ----

export function normalMixture({ Plot, Inputs }) {
  const weight = Inputs.range([0, 1], { value: 0.6, step: 0.01, label: "Weight w₁" });
  const mean = Inputs.range([0, 5], { value: 3, step: 0.1, label: "Mean μ₂" });
  const sd = Inputs.range([0.2, 3], { value: 1, step: 0.1, label: "Standard deviation σ₂" });
  const xlim = [-4, 10];

  return figure([weight, mean, sd], (plots, summary) => {
    const par = { w: weight.value, mu: mean.value, sigma: sd.value };
    const mixture = normalMixtureSummary(par);
    const { width, height } = plotSize(plots);
    const density = curve(mixture.pdf, xlim);
    const top = Math.max(0.42, 1.08 * Math.max(...mixture.modes.map(mixture.pdf)));
    const averages = [
      { name: "Mean", x: mixture.mean, colour: colours.mean },
      ...mixture.modes.map((x) => ({ name: "Mode", x, colour: colours.mode })),
    ].sort((a, b) => a.x - b.x);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density of a mixture of two Normal distributions",
        ariaDescription: `Weight ${par.w} on N(0, 1), and the rest on a Normal distribution with mean ${par.mu} and standard deviation ${par.sigma}`,
        x: { domain: xlim, label: "x" },
        y: { domain: [-0.05 * top, top], label: "Density f(x)" },
        marks: [
          ...averagePoints(Plot, averages, top),
          ...mixture.parts.map((part) =>
            Plot.line(
              curve((x) => mixture.component(part, x), xlim),
              { x: "x", y: "y", stroke: colours.reference, strokeWidth: 1.5, clip: true }
            )
          ),
          line(Plot, density, colours.curve),
        ],
      })
    );
    summary.replaceChildren(
      ...averages.map((a) => item(dotKey(a.colour), `${a.name} ${format(a.x)}`)),
      item(`Standard deviation ${format(mixture.sd)}`),
      item(`Skewness ${mixture.skewness.toFixed(2)}`),
      item(`Excess kurtosis ${mixture.kurtosis.toFixed(2)}`)
    );
  });
}

// ---- Kernel density estimates with different bandwidths ----

// `x` has the observations, and `bandwidths` has named values for the buttons, one
// of them called default
export function kernelDensity({ Plot, Inputs }, { x, label, bandwidths, range }) {
  const bandwidth = Inputs.range(range, {
    value: bandwidths.default,
    step: 0.005,
    label: "Bandwidth h",
  });
  const buttons = Inputs.button(
    Object.keys(bandwidths).map((name) => [
      `${name[0].toUpperCase()}${name.slice(1)}`,
      () => {
        bandwidth.value = bandwidths[name];
        bandwidth.dispatchEvent(new Event("input", { bubbles: true }));
      },
    ])
  );
  const margin = 0.2 * (Math.max(...x) - Math.min(...x));
  const xlim = [Math.min(...x) - margin, Math.max(...x) + margin];

  return figure([bandwidth, buttons], (plots, summary) => {
    const h = bandwidth.value;
    const estimate = curve(
      (at) => x.reduce((sum, xi) => sum + dnorm((at - xi) / h), 0) / (x.length * h),
      xlim
    );
    const peaks = estimate.filter(
      (d, i) => i > 0 && i < POINTS && d.y > estimate[i - 1].y && d.y >= estimate[i + 1].y
    ).length;
    const { width, height } = plotSize(plots);
    const top = 1.08 * Math.max(0.6, ...estimate.map((d) => d.y));
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Kernel density estimate",
        ariaDescription: `Bandwidth ${h}, with ${x.length} observations marked on the axis`,
        x: { domain: xlim, label },
        y: { domain: [0, top], label: "Density" },
        marks: [
          line(Plot, estimate, colours.curve),
          Plot.ruleX(x, {
            y1: 0,
            y2: 0.04 * top,
            stroke: colours.event,
            strokeOpacity: 0.4,
          }),
        ],
      })
    );
    summary.replaceChildren(
      item(lineKey(colours.curve), `Estimate, h = ${format(h)}`),
      item(lineKey(colours.event), "Observations"),
      item(`Number of peaks: ${peaks}`)
    );
  });
}

// ---- The density of a Dirichlet distribution with three parts, on a triangle ----

export function dirichletDensity({ Plot, Inputs }) {
  const inputs = [2, 3, 4].map((value, i) =>
    Inputs.range([0.2, 10], { value, step: 0.1, label: `Shape α${"₁₂₃"[i]}` })
  );
  // For 50%, 90% and 99%. The last two are colours.curve at 60% and 30% opacity on the
  // grey background, because Plot.raster ignores the opacity of a colour
  const blues = [colours.curve, "#5EA2C9", "#A5C7DA"];
  const top = Math.sqrt(3) / 2;
  const point = ([, x2, x3]) => ({ x: x2 + x3 / 2, y: top * x3 });
  const corners = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(point);
  // Lines where one part is 0.2, 0.4, 0.6 or 0.8
  const grid = [0, 1, 2].flatMap((part) =>
    [0.2, 0.4, 0.6, 0.8].map((value) =>
      [0, 1].map((end) => {
        const x = [0, 0, 0];
        x[part] = value;
        x[(part + 1 + end) % 3] = 1 - value;
        return point(x);
      })
    )
  );

  return figure(inputs, (plots, summary) => {
    const alpha = inputs.map((input) => input.value);
    const total = alpha.reduce((a, b) => a + b);
    const uniform = alpha.every((a) => a === 1);
    const levels = dirichletLevels(alpha, LEVELS);
    // The log density, without calculating its constant for every pixel
    const constant = dirichletLogPdf([1, 1, 1], alpha);
    const logDensity = (x) =>
      constant + x.reduce((sum, value, i) => sum + (alpha[i] - 1) * Math.log(value), 0);
    const fill = (h, v) => {
      const x3 = v / top;
      const x2 = h - x3 / 2;
      const x = [1 - x2 - x3, x2, x3];
      if (Math.min(...x) <= 0) return undefined;
      const density = logDensity(x);
      return uniform ? blues[2] : blues[levels.findIndex((level) => density >= level)];
    };
    const mean = alpha.map((a) => a / total);
    const mode = alpha.every((a) => a > 1) && alpha.map((a) => (a - 1) / (total - 3));
    const dot = (x, colour) =>
      Plot.dot([point(x)], { x: "x", y: "y", r: 4.5, fill: colour, stroke: "white" });
    const width = Math.min(plotSize(plots).width, 560);
    const margin = { marginLeft: 30, marginRight: 30, marginTop: 28, marginBottom: 28 };
    plots.replaceChildren(
      Plot.plot({
        ...margin,
        width,
        height: Math.round((width - 60) * top + 56),
        ariaLabel: "Density of a Dirichlet distribution with three parts",
        ariaDescription: `Parameters ${alpha.join(", ")}`,
        style: { fontFamily: "Fira Sans, sans-serif", fontSize: "15px", margin: "auto" },
        x: { domain: [0, 1], axis: null },
        y: { domain: [0, top], axis: null },
        color: { type: "identity" },
        marks: [
          Plot.line([...corners, corners[0]], { x: "x", y: "y", fill: "#EBEBEB" }),
          Plot.raster({ fill, x1: 0, x2: 1, y1: 0, y2: top, pixelSize: 1 }),
          grid.map((line) =>
            Plot.line(line, { x: "x", y: "y", stroke: "white", strokeOpacity: 0.6, strokeWidth: 1 })
          ),
          Plot.line([...corners, corners[0]], { x: "x", y: "y", stroke: "#333333" }),
          ...corners.map((corner, i) =>
            Plot.text([corner], {
              x: "x",
              y: "y",
              text: () => `x${"₁₂₃"[i]} = 1`,
              dy: i === 2 ? -14 : 16,
            })
          ),
          dot(mean, colours.mean),
          ...(mode ? [dot(mode, colours.mode)] : []),
        ],
      })
    );
    const list = (x) => x.map(format).join(", ");
    summary.replaceChildren(
      item(dotKey(colours.mean), `Mean (${list(mean)})`),
      ...(mode ? [item(dotKey(colours.mode), `Mode (${list(mode)})`)] : []),
      ...(uniform ? [item("The density is constant")] : []),
      item(`Total α₀ = ${format(total)}`)
    );
  });
}

// Lower case, without accents, punctuation or the word "distribution", and with one
// spelling of generalised and noncentral, for the search in finder()
const simplify = (text) =>
  text
    .normalize("NFKD")
    .replace(/[\u0300-\u036f]/g, "")
    .toLowerCase()
    .replace(/['’.*]/g, "")
    .replace(/[^a-z0-9]+/g, " ")
    .replace(/\bdistributions?\b/g, "")
    .replace(/iz(e|a)/g, "is$1")
    .replace(/\bnon /g, "non")
    .replace(/ +/g, " ")
    .trim();

// How well a distribution matches the words typed: 0 if it doesn't, 1 if the words
// are in its description, 2 if they are in one of its names, 3 if they start a name,
// and 4 if they are a whole name
export function finderRank({ names, text }, query) {
  const words = simplify(query);
  if (!words) return 1;
  const known = names.map(simplify);
  if (known.includes(words)) return 4;
  if (known.some((name) => name.startsWith(words))) return 3;
  if (known.some((name) => name.includes(words))) return 2;
  const all = ` ${known.join(" ")} ${simplify(text)}`;
  return words.split(" ").every((word) => all.includes(` ${word}`)) ? 1 : 0;
}

// Filters and a search box for the list of distributions in the page (R/finder.R),
// which is complete without them
export function finder({ Inputs }, { items, filters }) {
  const search = Inputs.text({
    label: "Search",
    placeholder: "Name or use",
    spellcheck: false,
  });
  const selects = filters.map(({ label, options }) =>
    Inputs.select(new Map([["Any", null], ...Object.entries(options).map(([k, v]) => [v, k])]), {
      label,
    })
  );
  const status = element("p", "finder-status");
  status.setAttribute("role", "status");
  const reset = element("button", null, "Clear");
  reset.type = "button";
  const controls = element("div", "widget-controls finder-controls", search, ...selects);
  const root = element("div", "widget", controls, element("div", "finder-summary", status, reset));

  const update = () => {
    const ranked = items
      .map((item) => ({
        node: document.getElementById(item.id),
        rank: filters.every(
          ({ key }, i) => selects[i].value === null || item[key].includes(selects[i].value)
        )
          ? finderRank(item, search.value)
          : 0,
      }))
      // Best matches first, and otherwise in the order of the book
      .sort((a, b) => b.rank - a.rank);
    for (const { node, rank } of ranked) {
      node.hidden = rank === 0;
      node.parentNode.append(node);
    }
    const count = ranked.filter(({ rank }) => rank > 0).length;
    status.textContent =
      count === 0
        ? "No distributions match"
        : `${count} of ${items.length} distributions`;
  };
  root.addEventListener("input", update);
  reset.addEventListener("click", () => {
    search.value = "";
    for (const select of selects) select.value = null;
    update();
    search.querySelector("input").focus();
  });
  update();
  return root;
}

// ---- A bivariate t distribution, compared with the Normal ----

// The squared distance from the centre of the contour of a bivariate t density which
// contains a given probability, in units of the scale matrix
export const tContour = (probability, df) =>
  df * Math.expm1((-2 / df) * Math.log1p(-probability));

export function tContours({ Plot, Inputs }) {
  const freedom = Inputs.range([1, 30], { value: 3, step: 0.5, label: "Degrees of freedom ν" });
  const scale1 = Inputs.range([0.5, 2], { value: 1.2, step: 0.1, label: "Scale σ₁" });
  const scale2 = Inputs.range([0.5, 2], { value: 1, step: 0.1, label: "Scale σ₂" });
  const correlation = Inputs.range([-0.95, 0.95], {
    value: 0.6,
    step: 0.05,
    label: "Correlation ρ",
  });
  const xlim = [-10, 10];

  return figure([freedom, scale1, scale2, correlation], (plots, summary) => {
    const [df, s1, s2, rho] = [freedom, scale1, scale2, correlation].map((d) => d.value);
    const { width } = plotSize(plots);
    // The same scale on both axes, except on narrow screens
    const height = Math.min(500, 0.9 * width);
    const half = Math.min(10, (10 * (height - 54)) / (width - 78));
    // The ellipses of the Normal, enlarged for the t distribution
    const contour = (level, enlarge) =>
      ellipse(level, rho).map(({ x, y }) => ({ x: enlarge * s1 * x, y: enlarge * s2 * y }));
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Contours of a bivariate t density and a bivariate Normal density",
        ariaDescription: `${df} degrees of freedom, scales ${s1} and ${s2}, and correlation ${rho}`,
        x: { domain: xlim, label: "x₁" },
        y: { domain: [-half, half], label: "x₂" },
        marks: [
          ...LEVELS.map((level) => line(Plot, contour(level, 1), colours.reference, 1)),
          ...LEVELS.map((level) =>
            line(
              Plot,
              contour(level, Math.sqrt(tContour(level, df) / (-2 * Math.log(1 - level)))),
              colours.curve,
              2
            )
          ),
        ],
      })
    );
    const variance = (s) => (df > 2 ? format((s * s * df) / (df - 2)) : "∞");
    summary.replaceChildren(
      item(lineKey(colours.curve), `t with ν = ${format(df)}`),
      item(lineKey(colours.reference), "Normal"),
      item(`Squared scales ${format(s1 * s1)} and ${format(s2 * s2)}`),
      item(
        df > 1
          ? `Variances ${variance(s1)} and ${variance(s2)}`
          : "Variances do not exist"
      )
    );
  });
}
