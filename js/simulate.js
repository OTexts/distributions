// Random values from the distributions in distributions.js, for the interactive figures.
// Some of their quantile functions are too slow to use for thousands of values

import { distributions, lgamma, normalRange } from "./distributions.js";

const uniform = () => 1 - Math.random(); // never 0

// The Box-Muller transform
export const normal = () =>
  Math.sqrt(-2 * Math.log(uniform())) * Math.cos(2 * Math.PI * uniform());

// Gamma(shape, 1), by the method of Marsaglia and Tsang (2000)
function gamma(shape) {
  if (shape < 1) return gamma(shape + 1) * uniform() ** (1 / shape);
  const d = shape - 1 / 3;
  const c = 1 / Math.sqrt(9 * d);
  for (;;) {
    const z = normal();
    const v = (1 + c * z) ** 3;
    if (v > 0 && Math.log(uniform()) < (z * z) / 2 + d * (1 - v + Math.log(v))) return d * v;
  }
}

const chiSquared = (df) => 2 * gamma(df / 2);

// By multiplying Uniform values if lambda is small, and otherwise by the transformed
// rejection method of Hörmann (1993)
function poisson(lambda) {
  if (lambda < 10) {
    const limit = Math.exp(-lambda);
    let count = 0;
    for (let product = uniform(); product > limit; product *= uniform()) count++;
    return count;
  }
  const b = 0.931 + 2.53 * Math.sqrt(lambda);
  const a = -0.059 + 0.02483 * b;
  const scale = 1.1239 + 1.1328 / (b - 3.4);
  for (;;) {
    const u = uniform() - 0.5;
    const v = uniform();
    const us = 0.5 - Math.abs(u);
    const k = Math.floor(((2 * a) / us + b) * u + lambda + 0.43);
    if (us >= 0.07 && v <= 0.9277 - 3.6224 / (b - 2)) return k;
    if (k < 0 || (us < 0.013 && v > us)) continue;
    if (
      Math.log((v * scale) / (a / (us * us) + b)) <=
      k * Math.log(lambda) - lambda - lgamma(k + 1)
    ) return k;
  }
}

// By the method of Michael, Schucany and Haas (1976)
function inverseGaussian(mean, shape) {
  const w = (mean * normal() ** 2) / (2 * shape);
  // The smaller root, in a form which doesn't lose accuracy when w is large
  const x = mean / (1 + w + Math.sqrt(w * (2 + w)));
  return uniform() <= mean / (mean + x) ? x : (mean * mean) / x;
}

// A function which finds where an increasing list of probabilities reaches a Uniform value
function search(cumulative) {
  const total = cumulative.at(-1);
  return () => {
    const u = uniform() * total;
    let [lower, upper] = [0, cumulative.length - 1];
    while (lower < upper) {
      const middle = (lower + upper) >> 1;
      if (cumulative[middle] < u) lower = middle + 1;
      else upper = middle;
    }
    return { i: lower, u };
  };
}

// For a bounded distribution on the integers, leaving out negligible probabilities
function fromMass(name, par, [lower, upper]) {
  const { pdf, mean, sd } = distributions[name];
  const reach = 12 * sd(par) + 20;
  const first = Math.max(lower, Math.floor(mean(par) - reach));
  const last = Math.min(upper, Math.ceil(mean(par) + reach));
  let total = 0;
  const draw = search(
    Array.from({ length: last - first + 1 }, (_, i) => (total += pdf(first + i, par)))
  );
  return () => first + draw().i;
}

// Functions of the parameters which return a function that gives one random value. The
// other distributions have simple quantile functions
const samplers = {
  normal: ({ mu, sigma }) => () => mu + sigma * normal(),
  lognormal: ({ mu, sigma }) => () => Math.exp(mu + sigma * normal()),
  "student-t": ({ df, mu, sigma }) => () =>
    mu + (sigma * normal()) / Math.sqrt(chiSquared(df) / df),
  "g-and-h": (par) => () => distributions["g-and-h"].fromNormal(normal(), par),
  "g-and-k": (par) => () => distributions["g-and-k"].fromNormal(normal(), par),
  gamma: ({ shape, rate }) => () => gamma(shape) / rate,
  "chi-squared": ({ df }) => () => chiSquared(df),
  "inverse-gamma": ({ shape, scale }) => () => scale / gamma(shape),
  "inverse-gaussian": ({ mean, shape }) => () => inverseGaussian(mean, shape),
  beta: ({ shape1, shape2 }) => () => {
    const x = gamma(shape1);
    return x / (x + gamma(shape2));
  },
  f: ({ df1, df2 }) => () => chiSquared(df1) / df1 / (chiSquared(df2) / df2),
  tweedie({ mean, dispersion, power }) {
    // The sum of a Poisson number of Gamma variables
    const lambda = mean ** (2 - power) / (dispersion * (2 - power));
    const shape = (2 - power) / (power - 1);
    const rate = mean ** (1 - power) / (dispersion * (power - 1));
    return () => {
      const count = poisson(lambda);
      return count === 0 ? 0 : gamma(count * shape) / rate;
    };
  },
  "studentised-range"({ nmeans, df, nranges }) {
    const { at } = normalRange(nmeans, nranges);
    const step = 0.01;
    const cdf = Array.from({ length: 1751 }, (_, i) => at(0, i * step));
    const draw = search(cdf);
    return () => {
      const { i, u } = draw();
      const range = i === 0 ? 0 : step * (i - (cdf[i] - u) / (cdf[i] - cdf[i - 1]));
      return range / Math.sqrt(chiSquared(df) / df);
    };
  },
  binomial: (par) => fromMass("binomial", par, [0, par.size]),
  hypergeometric: (par) =>
    fromMass("hypergeometric", par, distributions.hypergeometric.range(par)),
  poisson: ({ lambda }) => () => poisson(lambda),
  geometric: ({ prob }) => () => Math.floor(Math.log(uniform()) / Math.log1p(-prob)),
  "negative-binomial": ({ size, prob }) => () => poisson((gamma(size) * (1 - prob)) / prob),
  "poisson-inverse-gaussian": ({ mean, shape }) => () => poisson(inverseGaussian(mean, shape)),
  // By the method of Kemp (1981)
  logarithmic: ({ prob }) => () => {
    const v = uniform();
    if (v >= prob) return 1;
    const q = -Math.expm1(uniform() * Math.log1p(-prob));
    return v <= q * q ? Math.floor(1 + Math.log(v) / Math.log(q)) : v <= q ? 2 : 1;
  },
};

// A function which gives one random value from a distribution
export const sampler = (name, par) =>
  samplers[name]?.(par) ?? (() => distributions[name].quantile(Math.random(), par));

// A histogram of the standardised sums of n variables, for z from -4 to 4. The bars are
// about 0.2 wide. For variables on the integers, each covers the same number of values.
// add() simulates until there are `target` sums, or a time in milliseconds has passed
export function sumHistogram(name, par, { n, discrete }) {
  const draw = sampler(name, par);
  const centre = n * distributions[name].mean(par);
  const scale = Math.sqrt(n) * distributions[name].sd(par);
  const limit = 4;
  const width = discrete ? Math.max(1, Math.round(0.2 * scale)) : 0.2 * scale;
  // The left side of the bar which contains the mean, or has the mean on its left side
  const origin = discrete ? Math.round(centre) - Math.floor((width - 1) / 2) - 0.5 : centre;
  const first = Math.floor((centre - limit * scale - origin) / width + 1e-9);
  const last = Math.ceil((centre + limit * scale - origin) / width - 1e-9);
  const counts = Array(last - first).fill(0);
  let simulations = 0;
  return {
    add(target, time = Infinity) {
      const deadline = performance.now() + time;
      while (simulations < target) {
        let sum = 0;
        for (let j = 0; j < n; j++) sum += draw();
        const bar = Math.floor((sum - origin) / width) - first;
        if (bar >= 0 && bar < counts.length) counts[bar]++;
        simulations++;
        if (performance.now() > deadline) break;
      }
      return simulations;
    },
    bars: () =>
      counts.map((count, i) => ({
        x1: (origin + (first + i) * width - centre) / scale,
        x2: (origin + (first + i + 1) * width - centre) / scale,
        y: (count * scale) / (simulations * width),
      })),
  };
}
