// The interactive parts of the look-up pages: relationship-map.qmd, comparison.qmd and
// property-tables.qmd. The data come from R/lookup.R.

import { colours } from "./colours.js";
import { distributions } from "./distributions.js";
import { themedPlot } from "./theme.js";
import {
  allowed, code, connect, curve, dotKey, element, format, lineKey, mass, parameterInputs, plotSize,
} from "./widgets.js";

// ---- Comparing two distributions ----

// Each type of parameter on a scale with no limits
const unlimited = {
  positive: { to: Math.log, from: Math.exp },
  real: { to: (x) => x, from: (z) => z },
  probability: { to: (p) => Math.log(p / (1 - p)), from: (z) => 1 / (1 + Math.exp(-z)) },
};
unlimited.count = unlimited.positive;
const scaleOf = (p) => unlimited[p.type ?? "positive"] ?? unlimited.positive;

// The mean and standard deviation, or null if either doesn't exist
function moments(dist, par) {
  if (dist.valid && !dist.valid(par)) return null;
  const mean = dist.mean(par);
  const sd = dist.sd(par);
  return Number.isFinite(mean) && Number.isFinite(sd) && sd > 0 ? { mean, sd } : null;
}

// Solve f(z) = 0, for one or two unknowns and the same number of equations, by the
// Levenberg-Marquardt method. f returns null where it is undefined
function solve(f, start, deadline) {
  const n = start.length;
  const size = (r) => r.reduce((sum, e) => sum + e * e, 0);
  let z = start;
  let r = f(z);
  if (!r) return null;
  let damping = 1e-3;
  for (let i = 0; i < 100 && size(r) > 1e-24; i++) {
    if (performance.now() > deadline) break;
    // Each column of the matrix of derivatives, by differences
    const columns = z.map((value, j) => {
      const step = 1e-6 * Math.max(1, Math.abs(value));
      const ahead = f(z.map((v, k) => (k === j ? v + step : v)));
      return ahead?.map((e, k) => (e - r[k]) / step);
    });
    if (columns.includes(undefined)) return null;
    const dot = (a, b) => a.reduce((sum, e, k) => sum + e * b[k], 0);
    const gradient = columns.map((c) => dot(c, r));
    let improved = false;
    while (!improved && damping < 1e12) {
      const a = columns.map((c, j) =>
        columns.map((d, k) => dot(c, d) * (j === k ? 1 + damping : 1) + (j === k ? 1e-14 : 0))
      );
      const change =
        n === 1
          ? [gradient[0] / a[0][0]]
          : [
              (gradient[0] * a[1][1] - gradient[1] * a[0][1]) / (a[0][0] * a[1][1] - a[0][1] * a[1][0]),
              (gradient[1] * a[0][0] - gradient[0] * a[1][0]) / (a[0][0] * a[1][1] - a[0][1] * a[1][0]),
            ];
      const next = z.map((v, j) => v - change[j]);
      const value = f(next);
      if (value && size(value) < size(r)) {
        z = next;
        r = value;
        damping = Math.max(damping / 10, 1e-12);
        improved = true;
      } else {
        damping *= 10;
      }
    }
    if (!improved) break;
  }
  return { z, error: Math.sqrt(size(r)) };
}

// Change some of the parameters, given by their positions in the list, to get closest to a
// mean and standard deviation, or only the mean if one is changed. Returns null if the
// values can't be reached, or if the search takes too long
function fit(spec, dist, par, target, chosen, deadline) {
  const parameters = chosen.map((i) => spec.parameters[i]);
  const change = (z) => ({
    ...par,
    ...Object.fromEntries(parameters.map((p, i) => [p.name, scaleOf(p).from(z[i])])),
  });
  const furthest = 14 + Math.abs(Math.log(target.sd));
  const distance = (z) => {
    const m = moments(dist, change(z));
    // With extreme parameters, rounding error could be mistaken for a match
    if (!m || parameters.some((p, i) => p.type !== "real" && Math.abs(z[i]) > furthest)) return null;
    const errors = [(m.mean - target.mean) / target.sd, Math.log(m.sd / target.sd)];
    return errors.slice(0, chosen.length);
  };
  // Whether the mean depends on the parameters at a solution. If not, it is only getting
  // closer to a limit, such as a mean of 0 for a positive variable
  const responds = (z) =>
    z.some((_, i) => {
      const moved = distance(z.map((v, j) => (i === j ? v + 0.1 : v)));
      return !moved || Math.abs(moved[0]) > 1e-5;
    });
  // Start from the present values, and from points across the sliders
  const grids = parameters.map((p) =>
    [0.02, 0.2, 0.5, 0.9].map((w) => scaleOf(p).to(p.range[0] + w * (p.range[1] - p.range[0])))
  );
  const starts = [
    parameters.map((p) => scaleOf(p).to(par[p.name])),
    ...(grids.length === 1
      ? grids[0].map((a) => [a])
      : grids[0].flatMap((a) => grids[1].map((b) => [a, b]))),
  ];
  for (const start of starts) {
    if (performance.now() > deadline) return null;
    if (!start.every(Number.isFinite)) continue;
    const solution = solve(distance, start, deadline);
    if (!solution || solution.error > 1e-8 || !responds(solution.z)) continue;
    const result = change(solution.z);
    if (parameters.every((p) => (allowed[p.type] ?? allowed.positive)(result[p.name]))) return result;
    if (parameters.some((p) => p.type === "count")) {
      return wholeNumbers(spec, dist, result, target, chosen, deadline);
    }
  }
  return null;
}

// How far a distribution is from a mean and standard deviation, or only from the mean
function distanceFrom(dist, par, target, onlyMean = false) {
  const m = par && moments(dist, par);
  if (!m) return Infinity;
  return Math.hypot((m.mean - target.mean) / target.sd, onlyMean ? 0 : Math.log(m.sd / target.sd));
}

// The closest match with whole numbers for the counts, found by rounding them and then
// moving to a closer neighbour while there is one. If another parameter was also chosen, it
// gives the same mean. Returns null if nothing is close
function wholeNumbers(spec, dist, par, target, chosen, deadline) {
  const counts = chosen.map((i) => spec.parameters[i]).filter((p) => p.type === "count");
  const others = chosen.filter((i) => spec.parameters[i].type !== "count");
  const candidate = (values) => {
    if (values.some((v) => v < 1)) return { distance: Infinity };
    const rounded = { ...par, ...Object.fromEntries(counts.map((p, i) => [p.name, values[i]])) };
    const full = others.length === 1 ? fit(spec, dist, rounded, target, others, deadline) : rounded;
    return { values, par: full, distance: distanceFrom(dist, full, target, chosen.length === 1) };
  };
  const steps = counts.reduce((all, _) => all.flatMap((s) => [-1, 0, 1].map((d) => [...s, d])), [[]]);
  let values = counts.map((p) => Math.max(1, Math.round(par[p.name])));
  let best = candidate(values);
  // A few steps are enough, unless the numbers are enormous
  for (let i = 0; i < 50 && performance.now() < deadline; i++) {
    const next = steps
      .map((step) => candidate(values.map((v, i) => v + step[i])))
      .reduce((a, b) => (b.distance < a.distance ? b : a));
    if (!(next.distance < best.distance)) break;
    ({ values } = best = next);
  }
  if (!Number.isFinite(best.distance)) return null;
  const m = moments(dist, best.par);
  const near = Math.abs(m.mean - target.mean) < 0.25 * Math.max(m.sd, target.sd);
  const similar = chosen.length === 1 || others.length === 1 || Math.abs(Math.log(m.sd / target.sd)) < 0.25;
  return near && similar ? best.par : null;
}

// The parameters of a distribution which match a mean and standard deviation, starting from
// `par`. Returns the new values, the names of those which have been chosen, and whether the
// means and standard deviations are now equal, or null if there is no match
export function matchMoments(spec, par, target) {
  const dist = distributions[spec.name];
  // Some moments are found by slow numerical integration
  const deadline = performance.now() + 400;
  const indices = spec.parameters.map((_, i) => i);
  const base = moments(dist, par);
  const near = (a, b) => Math.abs(a - b) <= 1e-9 * (1 + Math.abs(b));
  // A location adds to the mean and leaves the standard deviation, which a scale multiplies
  const isKind = (kind) => (i) => {
    const p = spec.parameters[i];
    if (!base || p.type === "count" || p.type === "probability") return false;
    const change = kind === "location" ? par[p.name] + base.sd : par[p.name] * 2;
    const m = moments(dist, { ...par, [p.name]: change });
    if (!m) return false;
    return kind === "location"
      ? near(m.mean, base.mean + base.sd) && near(m.sd, base.sd)
      : near(m.sd, 2 * base.sd);
  };
  const pairs = indices.flatMap((i) => indices.slice(i + 1).map((j) => [i, j]));
  const location = indices.find(isKind("location"));
  const scale = location === undefined ? undefined : indices.find(isKind("scale"));
  if (scale !== undefined) pairs.unshift([location, scale]);
  const match = (chosen) => {
    let result;
    if (scale !== undefined && chosen === pairs[0]) {
      const [a, b] = chosen.map((i) => spec.parameters[i].name);
      result = { ...par, [b]: (par[b] * target.sd) / base.sd };
      result[a] += target.mean - dist.mean(result);
    } else {
      result = fit(spec, dist, par, target, chosen, deadline);
    }
    if (!result) return null;
    const m = moments(dist, result);
    const close = (a, b) => Math.abs(a - b) < 1e-6 * target.sd;
    return {
      par: result,
      chosen: chosen.map((i) => spec.parameters[i].name),
      mean: close(m.mean, target.mean),
      sd: close(m.sd, target.sd),
      distance: distanceFrom(dist, result, target, chosen.length === 1),
    };
  };
  // Two parameters if possible, and otherwise one, which only matches the mean. A parameter
  // which must be a whole number is the last choice, as it can't match the mean exactly
  const isCount = (i) => spec.parameters[i].type === "count";
  const singles = [...indices.filter((i) => !isCount(i)), ...indices.filter(isCount)].map((i) => [i]);
  for (const choices of [pairs, singles]) {
    let best = null;
    for (const chosen of choices) {
      const result = match(chosen);
      if (!result) continue;
      if (result.mean && (result.sd || choices === singles)) return result;
      if (!best || result.distance < best.distance) best = result;
      // Good enough, unless every parameter is a whole number
      if (best.mean && !chosen.every(isCount)) break;
    }
    if (best) return best;
  }
  return null;
}

// The part of the horizontal axis needed for a distribution
function limits(dist, par, discrete) {
  let [lower, upper] = dist.axis?.(par) ?? [dist.quantile(0.005, par), dist.quantile(0.995, par)];
  if (lower > 0 && lower < 0.3 * upper) lower = 0;
  if (discrete && upper === lower) upper = lower + 1; // all the probability is at one value
  return [lower, upper];
}

export function comparison({ Plot, Inputs }, specs, defaults = ["gamma", "lognormal"]) {
  // The usual colours of two groups
  const pair = [colours.mean, colours.curve];
  const available = specs.filter((spec) => distributions[spec.name]);
  const plots = element("div", "");
  const status = element("p", "comparison-status");
  status.setAttribute("role", "status");
  const table = element("div", "comparison-table");
  const match = Inputs.toggle({ label: "Match the mean and variance", value: true });
  match.className += " comparison-match";

  const sides = ["First", "Second"].map((order, i) => {
    const select = element("select", "");
    for (const group of new Set(available.map((spec) => spec.group))) {
      const options = element("optgroup", "");
      options.label = group;
      for (const { name, label, group: g } of available) {
        if (g === group) options.append(new Option(label, name));
      }
      select.append(options);
    }
    select.value = available.some((d) => d.name === defaults[i]) ? defaults[i] : available[i].name;
    const heading = element("label", "comparison-choice", lineKey(pair[i]), `${order} distribution`, select);
    const sliders = element("div", "comparison-sliders");
    const call = element("code", "widget-code");
    const side = { root: element("div", "", heading, sliders, call), call };
    const choose = () => {
      side.spec = available.find((spec) => spec.name === select.value);
      side.dist = distributions[side.spec.name];
      Object.assign(side, parameterInputs(Inputs, side.spec));
      sliders.replaceChildren(...side.inputs);
    };
    select.addEventListener("input", choose); // before the figure is redrawn
    choose();
    return side;
  });

  const describe = (spec, par) =>
    code(spec, Object.fromEntries(Object.entries(par).map(([k, v]) => [k, +v.toPrecision(4)])));

  function draw() {
    const [first, second] = sides;
    first.par = first.values();
    second.par = second.values();
    const invalid = sides.find(({ dist, par }) => dist.valid && !dist.valid(par));
    let chosen = [];
    let message = "";
    if (match.value && invalid !== first) {
      const target = moments(first.dist, first.par);
      if (!target) {
        message = `${describe(first.spec, first.par)} doesn’t have a finite mean and a positive, finite variance to match.`;
      } else {
        const result = matchMoments(second.spec, second.par, target);
        if (!result) {
          const close = second.spec.parameters.some((p) => p.type === "count") ? "close to" : "of";
          message = `No ${second.spec.label} distribution with a mean ${close} ${format(target.mean)} and a finite variance was found, so the sliders give its parameters.`;
        } else {
          second.par = result.par;
          chosen = result.chosen;
          const names = chosen.join(" and ");
          const counts = chosen.filter(
            (name) => second.spec.parameters.find((p) => p.name === name).type === "count"
          );
          const whole = `${counts.join(" and ")} must be ${counts.length > 1 ? "whole numbers" : "a whole number"}`;
          message =
            result.mean && result.sd
              ? `The mean and variance are equal, with ${names} chosen to match.`
              : chosen.length === 2
                ? result.mean
                  ? `The mean is equal but the variance is not, with ${names} chosen to match, because ${whole}.`
                  : `The mean and variance are close but not equal, with ${names} chosen to match, because ${whole}.`
                : `Only the mean is ${result.mean ? "matched" : "close"}, with ${names} chosen to match.`;
        }
      }
    }
    second.inputs.forEach((input, i) => {
      input.hidden = chosen.includes(second.spec.parameters[i].name);
    });
    for (const { call, spec, par } of sides) call.textContent = describe(spec, par);
    if (sides.some(({ dist, par }) => dist.valid && !dist.valid(par))) {
      status.textContent = "There is no distribution with these parameters.";
      plots.replaceChildren();
      table.replaceChildren();
      return;
    }
    status.textContent = message;

    const ranges = sides.map(({ dist, par, spec }) => limits(dist, par, spec.discrete));
    const xlim = [Math.min(...ranges.map((r) => r[0])), Math.max(...ranges.map((r) => r[1]))];
    const lines = sides.map(({ dist, par, spec }) =>
      (spec.discrete ? mass : curve)((x) => dist.pdf(x, par), xlim)
    );
    // P(X = 0) for a continuous distribution which is mixed with zeros
    const zeros = sides.map(({ dist, par }) => dist.zero?.(par));
    // A density which is infinite somewhere has to be cut off
    const tops = sides.map(({ dist, par, spec }, i) => {
      const [lower, upper] = ranges[i];
      const f = (x) => dist.pdf(x, par);
      const heights = [dist.mode(par)].flat().map(f);
      const smooth = heights.length > 0 && heights.every(Number.isFinite) && zeros[i] === undefined;
      if (spec.discrete || smooth) {
        return Math.max(...heights.filter(Number.isFinite), ...lines[i].map((d) => d.y));
      }
      const inside = curve(f, [lower + 0.02 * (upper - lower), upper - 0.02 * (upper - lower)]);
      return Math.max(zeros[i] ?? 0, ...inside.map((d) => d.y));
    });
    const kinds = ["Density", "Probability"].filter((kind) =>
      sides.some(({ spec }, i) =>
        kind === "Density" ? !spec.discrete : spec.discrete || zeros[i] !== undefined
      )
    );
    const { width, height } = plotSize(plots);
    const both = sides.every(({ spec }, i) => spec.discrete || zeros[i] !== undefined);
    plots.replaceChildren(
      themedPlot(Plot, {
        width,
        height,
        ariaLabel: "Density or probability mass functions of two distributions",
        ariaDescription: sides.map(({ spec, par }) => describe(spec, par)).join(" and "),
        x: { domain: xlim, label: "x" },
        y: {
          domain: [0, 1.08 * Math.max(...tops)],
          label: kinds.length > 1 ? "Density or probability" : `${kinds[0]} f(x)`,
        },
        marks: sides.flatMap(({ spec }, i) => {
          const density = Plot.line(lines[i], {
            x: "x", y: "y", stroke: pair[i], strokeWidth: 2.5, clip: true,
          });
          if (!spec.discrete && zeros[i] === undefined) return [density];
          const spikes = spec.discrete ? lines[i] : [{ x: 0, y: zeros[i] }];
          // Side by side if both have spikes
          const options = { x: "x", dx: both ? (i === 0 ? -2.5 : 2.5) : 0, clip: true };
          return [
            ...(spec.discrete ? [] : [density]),
            Plot.ruleX(spikes, { ...options, y1: 0, y2: "y", stroke: pair[i], strokeWidth: 2.5 }),
            Plot.dot(spikes, { ...options, y: "y", fill: pair[i], r: 3.5 }),
          ];
        }),
      })
    );

    const rows = [
      ["Mean", ({ dist, par }) => dist.mean(par)],
      ["Standard deviation", ({ dist, par }) => dist.sd(par)],
      ["Median", ({ dist, par }) => dist.quantile(0.5, par)],
      [
        "Mode",
        ({ dist, par }) => {
          // A matched shape can be 1 + 2e-16, which gives a mode just above zero
          const spread = dist.quantile(0.99, par) - dist.quantile(0.01, par);
          return [dist.mode(par)].flat().map((x) => (Math.abs(x) < 1e-9 * spread ? 0 : x));
        },
      ],
      ["1% quantile", ({ dist, par }) => dist.quantile(0.01, par)],
      ["99% quantile", ({ dist, par }) => dist.quantile(0.99, par)],
      ...(zeros.some((zero) => zero !== undefined)
        ? [["P(X = 0)", ({ spec, dist, par }) => dist.zero?.(par) ?? (spec.discrete ? dist.pdf(0, par) : 0)]]
        : []),
    ];
    const cell = (value) => element("td", "", [value].flat().map(format).join(", ") || "–");
    const header = (text, scope, ...before) => {
      const node = element("th", "", ...before, text);
      node.scope = scope;
      return node;
    };
    table.replaceChildren(
      element(
        "table",
        "",
        element(
          "thead",
          "",
          element(
            "tr",
            "",
            element("td", ""),
            ...sides.map(({ spec }, i) =>
              header(spec.label, "col", (spec.discrete ? dotKey : lineKey)(pair[i]))
            )
          )
        ),
        element(
          "tbody",
          "",
          ...rows.map(([name, f]) =>
            element("tr", "", header(name, "row"), ...sides.map((side) => cell(f(side))))
          )
        )
      )
    );
  }

  const root = element(
    "div",
    "widget comparison",
    element("div", "widget-controls", ...sides.map((side) => side.root)),
    match,
    status,
    plots,
    table
  );
  root.addEventListener("input", draw); // the sliders are replaced, so listen here
  return connect(root, [], draw);
}

// ---- Relationship map ----

// A name on one or two lines, with the size of its box
function label(name) {
  const middle = (i) => Math.abs(i + 0.5 - name.length / 2);
  const breaks = [...name.matchAll(/ /g)]
    .map(({ index }) => index)
    .filter((i) => i > 1 && i < name.length - 2) // not one letter, as in Student's t
    .sort((a, b) => middle(a) - middle(b));
  const at = name.length > 10 && breaks[0];
  const lines = at ? [name.slice(0, at + 1).trim(), name.slice(at + 1)] : [name];
  return {
    lines,
    w: 7.3 * Math.max(...lines.map((line) => line.length)) + 14,
    h: 15 * lines.length + 9,
  };
}

// Positions for the nodes of a graph, in a box of a given width and whatever height is
// needed, with no two labels overlapping. Related nodes attract each other, and all nodes
// repel each other (Fruchterman and Reingold, 1991). There is nothing random, so a map is
// always the same
export function mapLayout(nodes, edges, width) {
  const boxes = nodes.map((node) => ({ ...node, ...label(node.name) }));
  const gap = width < 500 ? 7 : 16;
  const area = boxes.reduce((sum, b) => sum + (b.w + gap) * (b.h + gap), 0);
  const height = Math.max(320, ((width < 500 ? 2 : 2.4) * area) / width);
  const index = new Map(nodes.map(({ id }, i) => [id, i]));
  const links = edges.map(({ a, b }) => [index.get(a), index.get(b)]);
  const n = boxes.length;
  const keepInside = (b) => {
    b.x = Math.min(width - b.w / 2 - 2, Math.max(b.w / 2 + 2, b.x));
    b.y = Math.min(height - b.h / 2 - 2, Math.max(b.h / 2 + 2, b.y));
  };
  // Start on an ellipse, in the order of the book
  boxes.forEach((b, i) => {
    const angle = (2 * Math.PI * i) / n;
    b.x = width / 2 + 0.4 * width * Math.cos(angle);
    b.y = height / 2 + 0.4 * height * Math.sin(angle);
  });
  const ideal = Math.sqrt((width * height) / n);
  const steps = 500;
  for (let step = 0; step < steps; step++) {
    const moves = boxes.map(() => [0, 0]);
    const push = (i, j, force) => {
      const dx = boxes[i].x - boxes[j].x || 0.01 * (i - j);
      const dy = boxes[i].y - boxes[j].y || 0.01 * (j - i);
      const d = Math.hypot(dx, dy);
      const f = force(d) / d;
      moves[i][0] += f * dx;
      moves[i][1] += f * dy;
      moves[j][0] -= f * dx;
      moves[j][1] -= f * dy;
    };
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < i; j++) {
        push(i, j, (d) => ideal ** 2 / d);
        // Keep each group together
        if (boxes[i].group === boxes[j].group) push(i, j, (d) => -(d ** 2) / (12 * ideal));
      }
    }
    for (const [i, j] of links) push(i, j, (d) => -(d ** 2) / (2.5 * ideal));
    const limit = 0.1 * Math.max(width, height) * (1 - step / steps);
    boxes.forEach((b, i) => {
      const [dx, dy] = moves[i];
      const d = Math.hypot(dx, dy) || 1;
      b.x += (dx / d) * Math.min(d, limit);
      b.y += (dy / d) * Math.min(d, limit);
      keepInside(b);
    });
  }
  // Move apart any labels that overlap, in the direction that needs the smaller move
  for (let round = 0, overlaps = true; overlaps && round < 2000; round++) {
    overlaps = false;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < i; j++) {
        const [a, b] = [boxes[i], boxes[j]];
        const x = (a.w + b.w) / 2 + gap - Math.abs(a.x - b.x);
        const y = (a.h + b.h) / 2 + gap - Math.abs(a.y - b.y);
        if (x <= 0.01 || y <= 0.01) continue;
        overlaps = true;
        // Sometimes the other way, or labels can be stuck against the sides
        const across = x < y !== (round % 7 === 6);
        const axis = across ? "x" : "y";
        const move = ((across ? x : y) / 2) * (a[axis] < b[axis] ? -1 : 1);
        a[axis] += move;
        b[axis] -= move;
        keepInside(a);
        keepInside(b);
      }
    }
  }
  return { boxes, height };
}

const svg = (tag, attributes, ...children) => {
  const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, value);
  node.append(...children);
  return node;
};

// The distance from a point to the line between the centres of two boxes
function distanceToEdge([x, y], a, b) {
  const [dx, dy] = [b.x - a.x, b.y - a.y];
  const w = Math.min(1, Math.max(0, ((x - a.x) * dx + (y - a.y) * dy) / (dx * dx + dy * dy)));
  return Math.hypot(a.x + w * dx - x, a.y + w * dy - y);
}

export function relationshipMap({ Inputs }, { nodes, edges, groups, types }) {
  const palette = [
    colours.mean, colours.curve, colours.median, colours.mode, colours.event, colours.area,
  ];
  const colour = (group) => palette[group % palette.length];
  const byId = new Map(nodes.map((node) => [node.id, node]));
  const alphabetical = [...nodes].sort((a, b) => a.name.localeCompare(b.name));
  const menu = Inputs.select(new Map([["All", null], ...alphabetical.map((d) => [d.name, d.id])]), {
    label: "Distribution",
  });
  const kind = Inputs.select(new Map([["Any", null], ...types.map((t) => [t, t])]), {
    label: "Relationship",
  });
  const legend = element(
    "p",
    "widget-summary",
    ...groups.map((group, i) => element("span", "", dotKey(colour(i)), group))
  );
  const holder = element("div", "map-holder");
  const panel = element("div", "map-panel");
  panel.setAttribute("aria-live", "polite");

  let chosen = null; // the distribution in the menu
  let edge = null; // the relationship which is shown in words
  let nearby = []; // the lines where the map was clicked, which can be on top of each other
  let pointed = null; // the node or edge under the pointer
  let current = nodes[0].id; // the node which the Tab key goes to
  let boxes = new Map();
  let drawn = { nodes: new Map(), edges: new Map() };

  const usable = () => edges.filter((e) => kind.value === null || e.types.includes(kind.value));
  const other = (e, id) => (e.a === id ? e.b : e.a);

  // Highlight what is chosen or pointed to, and fade the rest
  function highlight() {
    const shown = new Set(usable());
    const node = byId.has(pointed) ? pointed : chosen;
    const line = edges.includes(pointed) ? pointed : edge;
    const near = new Set(node ? [node] : []);
    for (const e of shown) {
      if (node && (e.a === node || e.b === node)) near.add(e.a).add(e.b);
    }
    if (line && !byId.has(pointed)) near.add(line.a).add(line.b);
    for (const [e, path] of drawn.edges) {
      const strong = e === line || (node !== null && (e.a === node || e.b === node));
      path.setAttribute("class", !shown.has(e) ? "off" : e === line ? "chosen" : strong ? "near" : "");
    }
    for (const [id, group] of drawn.nodes) {
      group.classList.toggle("faded", near.size > 0 && !near.has(id));
      group.classList.toggle("chosen", id === node);
    }
    holder.classList.toggle("active", near.size > 0);
  }

  // The words come from the list in the page (map_list() in R/lookup.R)
  function copyRows(from, to) {
    const item = document.getElementById(`map-${from}`);
    const rows = item ? [...item.querySelectorAll(`.map-row[data-to="${to}"]`)] : [];
    if (rows.length === 0) return [];
    return [item.querySelector(".map-notation"), ...rows].map((node) => {
      const copy = node.cloneNode(true);
      copy.removeAttribute("id");
      return copy;
    });
  }

  // Buttons to choose which relationship is shown
  function edgeButtons(choices, name) {
    const buttons = choices.map((e) => {
      const button = element("button", "", name(e));
      button.type = "button";
      button.setAttribute("aria-pressed", e === edge);
      button.addEventListener("click", () => {
        const position = [...button.parentNode.children].indexOf(button);
        edge = e;
        update();
        // The buttons have been replaced
        panel.querySelectorAll("button")[position]?.focus({ preventScroll: true });
      });
      return button;
    });
    return element("div", "map-buttons", ...buttons);
  }

  function describe() {
    const parts = [];
    const names = (e) => [e.a, e.b].map((id) => byId.get(id).name);
    if (chosen) {
      const link = element("a", "", byId.get(chosen).name);
      link.href = byId.get(chosen).href;
      const related = usable()
        .filter((e) => e.a === chosen || e.b === chosen)
        .sort((e, f) => byId.get(other(e, chosen)).name.localeCompare(byId.get(other(f, chosen)).name));
      parts.push(
        element("p", "map-heading", link, related.length > 0 ? " is related to" : " has no relationships of this type"),
        edgeButtons(related, (e) => byId.get(other(e, chosen)).name)
      );
    } else if (nearby.length > 1) {
      parts.push(
        element("p", "map-heading", "Lines close to this point"),
        edgeButtons(nearby, (e) => names(e).join(" \u2013 "))
      );
    } else if (edge) {
      parts.push(element("p", "map-heading", names(edge).join(" and ")));
    }
    if (edge) {
      const [from, to] = chosen ? [chosen, other(edge, chosen)] : [edge.a, edge.b];
      parts.push(element("div", "map-rows", ...copyRows(from, to), ...copyRows(to, from)));
    }
    if (parts.length === 0) {
      parts.push(
        element("p", "map-hint", "Click a line to see the relationship, or a name to open its chapter.")
      );
    }
    panel.replaceChildren(...parts);
    // On a phone, the buttons can leave no room for the relationship
    const rows = chosen && panel.querySelector(".map-rows");
    const hidden = rows && rows.offsetTop + rows.offsetHeight > panel.clientHeight;
    panel.scrollTop = hidden ? rows.offsetTop : 0;
  }

  function update() {
    if (edge && (!usable().includes(edge) || (chosen && edge.a !== chosen && edge.b !== chosen))) {
      edge = null;
    }
    nearby = nearby.includes(edge) ? nearby.filter((e) => usable().includes(e)) : [];
    highlight();
    describe();
  }

  function draw() {
    const width = holder.clientWidth || 700;
    const layout = mapLayout(nodes, edges, width);
    boxes = new Map(layout.boxes.map((b) => [b.id, b]));
    drawn = { nodes: new Map(), edges: new Map() };
    const lines = svg("g", { class: "map-edges" });
    for (const e of edges) {
      const [a, b] = [boxes.get(e.a), boxes.get(e.b)];
      const path = svg("line", { x1: a.x, y1: a.y, x2: b.x, y2: b.y });
      drawn.edges.set(e, path);
      lines.append(path);
    }
    const names = svg("g", { class: "map-nodes" });
    for (const b of layout.boxes) {
      const count = edges.filter((e) => e.a === b.id || e.b === b.id).length;
      const link = svg(
        "a",
        {
          href: b.href,
          tabindex: b.id === current ? 0 : -1,
          "aria-label": `${b.name}, related to ${count} other distribution${count === 1 ? "" : "s"}`,
          transform: `translate(${b.x.toFixed(1)},${b.y.toFixed(1)})`,
        },
        svg("rect", {
          x: -b.w / 2, y: -b.h / 2, width: b.w, height: b.h, rx: 6, stroke: colour(b.group),
        }),
        ...b.lines.map((text, i) =>
          svg("text", { y: 15 * (i - (b.lines.length - 1) / 2) + 4.5 }, text)
        )
      );
      link.addEventListener("focus", () => {
        // Only for the keyboard, as a click opens the chapter
        if (!link.matches(":focus-visible")) return;
        menu.value = chosen = b.id;
        update();
      });
      drawn.nodes.set(b.id, link);
      names.append(link);
    }
    const root = svg(
      "svg",
      {
        width,
        height: layout.height,
        viewBox: `0 0 ${width} ${layout.height}`,
        role: "group",
        "aria-label": `Map of the relationships between ${nodes.length} distributions. Use the arrow keys to move between them.`,
      },
      lines,
      names
    );

    // The lines close to the pointer, which is easier than hitting a thin line. The closest
    // is first, followed by any that are almost as close
    const closest = (event, reach) => {
      if (event.target.closest("a")) return [];
      const { left, top } = root.getBoundingClientRect();
      const point = [event.clientX - left, event.clientY - top];
      const distances = usable()
        .filter((e) => !chosen || e.a === chosen || e.b === chosen)
        .map((e) => [distanceToEdge(point, boxes.get(e.a), boxes.get(e.b)), e])
        .filter(([d]) => d < reach)
        .sort((a, b) => a[0] - b[0]);
      return distances.filter(([d]) => d < distances[0][0] + 5).map(([, e]) => e);
    };
    root.addEventListener("pointermove", (event) => {
      if (event.pointerType === "touch") return;
      const link = event.target.closest("a");
      const next = link ? [...drawn.nodes].find(([, node]) => node === link)[0] : closest(event, 8)[0] ?? null;
      root.style.cursor = next ? "pointer" : "";
      if (next !== pointed) {
        pointed = next;
        highlight();
      }
    });
    root.addEventListener("pointerleave", () => {
      pointed = null;
      highlight();
    });
    root.addEventListener("click", (event) => {
      if (event.target.closest("a")) return; // opens the chapter
      nearby = closest(event, 20);
      edge = nearby[0] ?? null;
      if (!edge) menu.value = chosen = null; // a click on the background
      update();
    });
    root.addEventListener("keydown", (event) => {
      const direction = {
        ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1],
      }[event.key];
      if (event.key === "Escape") {
        menu.value = chosen = edge = null;
        update();
      }
      if (!direction) return;
      event.preventDefault();
      // The nearest in that direction, counting a sideways distance as twice as far
      const from = boxes.get(current);
      const candidates = layout.boxes
        .map((b) => {
          const [dx, dy] = [b.x - from.x, b.y - from.y];
          const ahead = dx * direction[0] + dy * direction[1];
          const aside = Math.abs(dx * direction[1]) + Math.abs(dy * direction[0]);
          return { id: b.id, ahead, cost: ahead + 2 * aside };
        })
        .filter(({ ahead }) => ahead > 1)
        .sort((a, b) => a.cost - b.cost);
      if (candidates.length === 0) return;
      drawn.nodes.get(current).setAttribute("tabindex", -1);
      current = candidates[0].id;
      const node = drawn.nodes.get(current);
      node.setAttribute("tabindex", 0);
      node.focus();
    });
    holder.replaceChildren(root);
    update();
  }

  menu.addEventListener("input", () => {
    chosen = menu.value;
    if (chosen) {
      drawn.nodes.get(current)?.setAttribute("tabindex", -1);
      current = chosen;
      drawn.nodes.get(current)?.setAttribute("tabindex", 0);
    }
    edge = null;
    update();
  });
  kind.addEventListener("input", update);
  const root = element(
    "div",
    "widget map",
    element("div", "widget-controls finder-controls", menu, kind),
    legend,
    holder,
    panel
  );
  return connect(root, [], draw);
}

// ---- Tables that can be sorted ----

// The order of the rows for one column. Numbers are sorted as numbers
export function sortedOrder(keys, direction) {
  const collator = new Intl.Collator("en", { numeric: true, sensitivity: "base" });
  return keys
    .map((_, i) => i)
    .sort((a, b) => direction * collator.compare(keys[a], keys[b]) || a - b);
}

// Add a button to each heading of the tables in elements with class "sortable". The key of a
// cell is in data-key, or is its text. The third click restores the order of the book
export function sortableTables(root = document) {
  for (const table of root.querySelectorAll(".sortable table")) {
    const rows = [...table.tBodies[0].rows];
    const headings = [...table.tHead.rows[0].cells];
    headings.forEach((heading, column) => {
      const button = element("button", "sort-button", ...heading.childNodes);
      button.type = "button";
      button.addEventListener("click", () => {
        const state = heading.getAttribute("aria-sort");
        const next = state === "ascending" ? "descending" : state === "descending" ? null : "ascending";
        for (const h of headings) h.removeAttribute("aria-sort");
        let order = rows.map((_, i) => i);
        if (next) {
          heading.setAttribute("aria-sort", next);
          const keys = rows.map((row) => {
            const cell = row.cells[column];
            return cell.querySelector("[data-key]")?.dataset.key ?? cell.textContent.trim();
          });
          order = sortedOrder(keys, next === "ascending" ? 1 : -1);
        }
        table.tBodies[0].append(...order.map((i) => rows[i]));
      });
      heading.replaceChildren(button);
    });
  }
}
