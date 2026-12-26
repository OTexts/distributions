// Distribution functions for the interactive figures. Everything else in the
// book is computed with the distributional package, and tests/test-js.R checks
// that these agree with it.

const LANCZOS = [
  676.5203681218851, -1259.1392167224028, 771.32342877765313,
  -176.61502916214059, 12.507343278686905, -0.13857109526572012,
  9.9843695780195716e-6, 1.5056327351493116e-7,
];

export function lgamma(z) {
  if (z < 0.5) {
    return Math.log(Math.PI / Math.sin(Math.PI * z)) - lgamma(1 - z);
  }
  const x = LANCZOS.reduce(
    (sum, c, i) => sum + c / (z + i),
    0.99999999999980993
  );
  const t = z + 6.5;
  return 0.5 * Math.log(2 * Math.PI) + (z - 0.5) * Math.log(t) - t + Math.log(x);
}

// Regularised incomplete gamma functions: a series for small x and a continued
// fraction (Lentz's method) for large x. Each tail is found directly where it is
// small, as 1 minus the other would lose accuracy
function gammaTails(x, a) {
  // About this many terms are needed when x and a are large and similar
  const terms = Math.min(1e5, 1000 + 10 * Math.sqrt(a));
  if (x <= 0) return { lower: 0, upper: 1 };
  if (x === Infinity) return { lower: 1, upper: 0 };
  const front = Math.exp(a * Math.log(x) - x - lgamma(a));
  if (x < a + 1) {
    let term = 1 / a;
    let sum = term;
    for (let n = 1; n < terms && term > sum * 1e-16; n++) {
      term *= x / (a + n);
      sum += term;
    }
    return { lower: front * sum, upper: 1 - front * sum };
  }
  let b = x + 1 - a;
  let c = 1e300;
  let d = 1 / b;
  let h = d;
  for (let i = 1; i < terms; i++) {
    const an = -i * (i - a);
    b += 2;
    d = 1 / (an * d + b);
    c = b + an / c;
    const delta = d * c;
    h *= delta;
    if (Math.abs(delta - 1) < 1e-16) break;
  }
  return { lower: 1 - front * h, upper: front * h };
}

export const pgamma = (x, a) => gammaTails(x, a).lower;

// Quantile of a distribution on (0, Infinity), by bisection
function positiveQuantile(cdf, p) {
  if (p <= 0) return 0;
  if (p >= 1) return Infinity;
  let upper = 1;
  while (cdf(upper) < p) upper *= 2;
  let lower = 0;
  for (let i = 0; i < 200 && upper - lower > 1e-14 * upper; i++) {
    const mid = (lower + upper) / 2;
    if (cdf(mid) < p) lower = mid;
    else upper = mid;
  }
  return (lower + upper) / 2;
}

// Quantile of a distribution on 0, 1, 2, ...
function countQuantile(cdf, p) {
  if (p >= 1) return Infinity;
  const reached = (x) => cdf(x) >= p * (1 - 1e-12);
  if (reached(0)) return 0;
  let upper = 1;
  while (!reached(upper)) upper *= 2;
  let lower = Math.floor(upper / 2);
  for (let i = 0; i < 200 && upper - lower > 1; i++) {
    const mid = Math.floor((lower + upper) / 2);
    if (reached(mid)) upper = mid;
    else lower = mid;
  }
  return upper;
}

export function binomialPmf(x, n, p) {
  if (x < 0 || x > n || !Number.isInteger(x)) return 0;
  if (p === 1) return x === n ? 1 : 0;
  return Math.exp(
    lgamma(n + 1) - lgamma(x + 1) - lgamma(n - x + 1) + x * Math.log(p) + (n - x) * Math.log1p(-p)
  );
}

// For each distribution, functions of its parameters, which are given as an
// object named by the arguments of the distributional constructor
export const distributions = {
  gamma: {
    pdf(x, { shape, rate }) {
      if (x < 0) return 0;
      if (x === 0) return shape < 1 ? Infinity : shape === 1 ? rate : 0;
      return Math.exp(
        shape * Math.log(rate) + (shape - 1) * Math.log(x) - rate * x - lgamma(shape)
      );
    },
    cdf: (x, { shape, rate }) => pgamma(rate * x, shape),
    survival: (x, { shape, rate }) => gammaTails(rate * x, shape).upper,
    hazardLimit: ({ rate }) => rate, // as x increases
    quantile: (p, { shape, rate }) =>
      positiveQuantile((x) => pgamma(x, shape), p) / rate,
    mean: ({ shape, rate }) => shape / rate,
    mode: ({ shape, rate }) => Math.max(0, (shape - 1) / rate),
    sd: ({ shape, rate }) => Math.sqrt(shape) / rate,
  },
  poisson: {
    // The probability mass function
    pdf(x, { lambda }) {
      if (x < 0 || !Number.isInteger(x)) return 0;
      if (lambda === 0) return x === 0 ? 1 : 0;
      return Math.exp(x * Math.log(lambda) - lambda - lgamma(x + 1));
    },
    cdf: (x, { lambda }) => (x < 0 ? 0 : gammaTails(lambda, Math.floor(x) + 1).upper),
    survival: (x, { lambda }) => (x < 0 ? 1 : gammaTails(lambda, Math.floor(x) + 1).lower),
    quantile: (p, par) => countQuantile((x) => distributions.poisson.cdf(x, par), p),
    mean: ({ lambda }) => lambda,
    mode: ({ lambda }) => Math.floor(lambda),
    sd: ({ lambda }) => Math.sqrt(lambda),
  },
};
