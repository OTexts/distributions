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

// Regularised incomplete beta function, from a continued fraction (Lentz's method).
// As above, each tail is found directly where it is small
function betaTails(x, a, b) {
  if (x <= 0) return { lower: 0, upper: 1 };
  if (x >= 1) return { lower: 1, upper: 0 };
  const front = Math.exp(
    lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log1p(-x)
  );
  const fraction = (x, a, b) => {
    const nonzero = (z) => (Math.abs(z) < 1e-300 ? 1e-300 : z);
    let c = 1;
    let d = 1 / nonzero(1 - ((a + b) * x) / (a + 1));
    let h = d;
    for (let m = 1; m < 1e5; m++) {
      const even = (m * (b - m) * x) / ((a + 2 * m - 1) * (a + 2 * m));
      const odd = (-(a + m) * (a + b + m) * x) / ((a + 2 * m) * (a + 2 * m + 1));
      let delta;
      for (const term of [even, odd]) {
        d = 1 / nonzero(1 + term * d);
        c = nonzero(1 + term / c);
        delta = c * d;
        h *= delta;
      }
      if (Math.abs(delta - 1) < 1e-15) break;
    }
    return h;
  };
  if (x < (a + 1) / (a + b + 2)) {
    const lower = (front * fraction(x, a, b)) / a;
    return { lower, upper: 1 - lower };
  }
  const upper = (front * fraction(1 - x, b, a)) / b;
  return { lower: 1 - upper, upper };
}

// P(Z > z) for a standard Normal variable
const normalUpper = (z) => {
  const tail = gammaTails((z * z) / 2, 0.5).upper / 2;
  return z < 0 ? 1 - tail : tail;
};

// P(Z > z) / dnorm(z) for z > 0, using an asymptotic series where both are tiny
const millsRatio = (z) =>
  z < 25
    ? normalUpper(z) / dnorm(z)
    : (1 - (1 - (3 - (15 - 105 / z ** 2) / z ** 2) / z ** 2) / z ** 2) / z;

// P(X <= x) and P(X > x) for an Inverse Gaussian variable. The usual formula for the cdf,
// Phi(a) + exp(2 * shape / mean) * Phi(-b), overflows when the shape is much larger than
// the mean, but the second term is dnorm(a) * millsRatio(b)
function inverseGaussianTails(x, { mean, shape }) {
  if (x <= 0) return { lower: 0, upper: 1 };
  if (x === Infinity) return { lower: 1, upper: 0 };
  const a = Math.sqrt(shape / x) * (x / mean - 1);
  const b = Math.sqrt(shape / x) * (x / mean + 1);
  const second = dnorm(a) * millsRatio(b);
  const upper = a > 0 ? dnorm(a) * (millsRatio(a) - millsRatio(b)) : normalUpper(a) - second;
  return { lower: normalUpper(-a) + second, upper };
}

// log(gamma(a + 1/2) / gamma(a)). The difference loses accuracy when a is large, so
// use its asymptotic series there
const lgammaHalf = (a) =>
  a > 100
    ? Math.log(a) / 2 - 1 / (8 * a) + 1 / (192 * a ** 3)
    : lgamma(a + 0.5) - lgamma(a);

// P(T > z) for a standard Student's t variable
const studentUpper = (z, df) => {
  const tail = betaTails(df / (df + z * z), df / 2, 0.5).lower / 2;
  return z < 0 ? 1 - tail : tail;
};

export const dnorm = (z) => Math.exp((-z * z) / 2) / Math.sqrt(2 * Math.PI);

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
  if (p === 0) return x === 0 ? 1 : 0;
  if (p === 1) return x === n ? 1 : 0;
  return Math.exp(
    lgamma(n + 1) - lgamma(x + 1) - lgamma(n - x + 1) + x * Math.log(p) + (n - x) * Math.log1p(-p)
  );
}

export function multinomialPmf(x, prob) {
  if (x.some((count, i) => count > 0 && prob[i] === 0)) return 0;
  const size = x.reduce((a, b) => a + b);
  return Math.exp(
    x.reduce(
      (sum, count, i) => sum - lgamma(count + 1) + (count > 0 ? count * Math.log(prob[i]) : 0),
      lgamma(size + 1)
    )
  );
}

// Density of the sum of n Uniform(0, 1) variables (the Irwin-Hall distribution).
// The sum loses accuracy for large x, so use the symmetry about n / 2
export function uniformSumPdf(x, n) {
  if (x < 0 || x > n) return 0;
  const y = Math.min(x, n - x);
  let sum = 0;
  let term = Math.exp(-lgamma(n)); // (-1)^k * choose(n, k) / (n - 1)!
  for (let k = 0; k <= y; k++) {
    sum += term * (y - k) ** (n - 1);
    term *= -(n - k) / (k + 1);
  }
  return sum;
}

// Density of the sum of n standard Laplace variables, which is the difference between two
// Gamma(n, 1) variables. All the terms are positive, so no accuracy is lost
function laplaceSumPdf(x, n) {
  const y = Math.abs(x);
  let sum = 0;
  let term = Math.exp(lgamma(2 * n - 1) - 2 * lgamma(n) - (2 * n - 1) * Math.LN2 - y); // y^0
  for (let j = 0; j < n; j++) {
    sum += term;
    term *= (2 * y * (n - 1 - j)) / ((j + 1) * (2 * n - 2 - j));
  }
  return sum;
}

// Pairs of independent variables X and Y, with the density of their sum
export const convolutions = {
  "Gamma + Exponential": {
    x: (x) => distributions.gamma.pdf(x, { shape: 3, rate: 1 }),
    y: (y) => distributions.exponential.pdf(y, { rate: 0.5 }),
    sum: (s) => (s <= 0 ? 0 : 4 * Math.exp(-s / 2) * pgamma(s / 2, 3)),
  },
  "Uniform + Uniform": {
    x: (x) => distributions.uniform.pdf(x, { min: 0, max: 4 }),
    y: (y) => distributions.uniform.pdf(y, { min: 0, max: 4 }),
    sum: (s) => uniformSumPdf(s / 4, 2) / 4,
  },
  "Uniform + Normal": {
    x: (x) => distributions.uniform.pdf(x, { min: 0, max: 8 }),
    y: dnorm,
    sum: (s) => (normalUpper(s - 8) - normalUpper(s)) / 8,
  },
};

// The largest integer up to m > 0, and the one below if m is an integer, apart from
// rounding error
const countModes = (m) => {
  const nearest = Math.round(m);
  return nearest > 0 && Math.abs(m - nearest) < 1e-9 * nearest
    ? [nearest - 1, nearest]
    : Math.floor(m);
};

// P(X >= x) and P(X < x) for the number of failures before a success. When x is 0,
// the logarithm must not be used, because it is infinite if prob is 1
const geometricUpper = (x, prob) => (x === 0 ? 1 : Math.exp(x * Math.log1p(-prob)));
const geometricLower = (x, prob) => (x === 0 ? 0 : -Math.expm1(x * Math.log1p(-prob)));

// The sum of prob^k / k for k > x, relative to the sum for all k >= 1. When x is large
// enough this is an incomplete beta function, found from its continued fraction.
// Otherwise subtract the sum for k <= x, which is H_x minus a short series in 1 - prob,
// where H_x is a harmonic number
function logarithmicTails(x, prob) {
  if (prob === 0) return { lower: 1, upper: 0 };
  const total = -Math.log1p(-prob);
  const q = 1 - prob;
  if (x * q > 1) {
    const upper = betaUpperZero(prob, x + 1) / total;
    return { lower: 1 - upper, upper };
  }
  let sum;
  if (x < 1000) {
    sum = 0;
    for (let k = x; k >= 1; k--) sum += prob ** k / k;
  } else {
    sum = Math.log(x) + 0.5772156649015329 + 1 / (2 * x) - 1 / (12 * x * x);
    let term = -1; // (-1)^(j + 1) * choose(x, j) * q^j
    for (let j = 1; j < 100 && Math.abs(term) > 1e-17; j++) {
      term *= (-(x - j + 1) * q) / j;
      sum -= term / j;
    }
  }
  return { lower: sum / total, upper: 1 - sum / total };
}

// The integral of t^(a - 1) / (1 - t) from 0 to x, for x < (a + 1) / (a + 2). It is a
// continued fraction in the same way as betaTails(), with b = 0
function betaUpperZero(x, a) {
  let c = 1;
  let d = 1 / (1 - (a * x) / (a + 1));
  let h = d;
  for (let m = 1; m < 1e5; m++) {
    const even = (-m * m * x) / ((a + 2 * m - 1) * (a + 2 * m));
    const odd = (-(a + m) * (a + m) * x) / ((a + 2 * m) * (a + 2 * m + 1));
    let delta;
    for (const term of [even, odd]) {
      d = 1 / (1 + term * d);
      c = 1 + term / c;
      delta = c * d;
      h *= delta;
    }
    if (Math.abs(delta - 1) < 1e-15) break;
  }
  return (Math.exp(a * Math.log(x)) * h) / a;
}

// The probabilities and cdf of a Poisson-Inverse Gaussian distribution, for counts up
// to at least x. Each probability is its ratio to the one before, found from a
// recurrence, times the one before. All the terms are positive, so no accuracy is lost,
// and logarithms are used because f(0) can be too small to represent. The values are kept
// until the parameters change
const pig = { log: [], cdf: [] };
function pigValues(x, { mean, shape }) {
  const u = (2 * mean * mean) / shape;
  const root = Math.sqrt(1 + u);
  if (pig.mean !== mean || pig.shape !== shape) {
    const log = (-2 * mean) / (1 + root); // log f(0)
    Object.assign(pig, { mean, shape, ratio: 0, log: [log], cdf: [Math.exp(log)] });
  }
  const { log, cdf } = pig;
  for (let k = log.length; k <= x; k++) {
    pig.ratio =
      k === 1
        ? mean / root
        : (u / (1 + u)) * (1 - 1.5 / k) + (mean * mean) / ((1 + u) * k * (k - 1) * pig.ratio);
    log.push(log[k - 1] + Math.log(pig.ratio));
    cdf.push(cdf[k - 1] + Math.exp(log[k]));
  }
  return pig;
}

// The variance of a standard Weibull variable, divided by the square of its mean:
// gamma(1 + 2 / shape) / gamma(1 + 1 / shape)^2 - 1. The difference loses accuracy
// when the shape is large, so use the series for log(gamma(1 + z)) there. A negative
// shape gives the same ratio for a Generalised Extreme Value distribution
function weibullVariation(shape) {
  const z = 1 / shape;
  if (Math.abs(shape) < 100) return Math.expm1(lgamma(1 + 2 * z) - 2 * lgamma(1 + z));
  const zeta = [Math.PI ** 2 / 6, 1.2020569031595942, Math.PI ** 4 / 90, 1.03692775514337, Math.PI ** 6 / 945];
  return Math.expm1(
    zeta.reduce((sum, c, i) => {
      const k = i + 2;
      return sum + ((-1) ** k * c * (2 ** k - 2) * z ** k) / k;
    }, 0)
  );
}

// Mean of a standard Generalised Extreme Value distribution, (gamma(1 - shape) - 1) / shape.
// Near 0 this is calculated from the series for the log gamma function
function gevMean(shape) {
  if (shape === 0) return 0.5772156649015329;
  if (Math.abs(shape) > 0.01) return Math.expm1(lgamma(1 - shape)) / shape;
  const zeta = [0.5772156649015329, Math.PI ** 2 / 6, 1.2020569031595942, Math.PI ** 4 / 90, 1.03692775514337];
  return Math.expm1(zeta.reduce((sum, c, i) => sum + (c * shape ** (i + 1)) / (i + 1), 0)) / shape;
}

// Log density of a Dirichlet distribution, where x adds to 1
export function dirichletLogPdf(x, alpha) {
  return alpha.reduce(
    (sum, a, i) => sum - lgamma(a) + (a === 1 ? 0 : (a - 1) * Math.log(x[i])),
    lgamma(alpha.reduce((a, b) => a + b))
  );
}

// The log density on the edges of the highest density regions of a Dirichlet
// distribution with three parts. The probabilities are found on a grid of
// y = (log(x1 / x3), log(x2 / x3)), which has a smooth density even if that of x
// is infinite at the edges
export function dirichletLevels(alpha, probabilities) {
  const last = alpha[2];
  const n = 200;
  const axis = (a) => {
    const spread = 6 * Math.sqrt(1 / a + 1 / last);
    const lower = Math.log(a / last) - 8 / a - spread;
    const step = (8 / a + 8 / last + 2 * spread) / n;
    return Array.from({ length: n }, (_, i) => lower + (i + 0.5) * step);
  };
  const columns = axis(alpha[1]);
  const cells = axis(alpha[0]).flatMap((y1) =>
    columns.map((y2) => {
      const top = Math.max(0, y1, y2);
      const total = top + Math.log(Math.exp(-top) + Math.exp(y1 - top) + Math.exp(y2 - top));
      const logs = [y1 - total, y2 - total, -total];
      const sum = (powers) => powers.reduce((s, a, i) => s + a * logs[i], 0);
      // The probability is only needed up to a constant
      return { height: sum(alpha.map((a) => a - 1)), mass: Math.exp(sum(alpha)) };
    })
  );
  cells.sort((a, b) => b.height - a.height);
  const total = cells.reduce((s, cell) => s + cell.mass, 0);
  const constant = dirichletLogPdf([1, 1, 1], alpha);
  let i = 0;
  let sum = cells[0].mass;
  return probabilities.map((p) => {
    while (sum < p * total && i < cells.length - 1) sum += cells[++i].mass;
    return constant + cells[i].height;
  });
}

// Properties of a mixture of N(0, 1), with weight w, and N(mu, sigma^2)
export function normalMixtureSummary({ w, mu, sigma }) {
  const parts = [
    { weight: w, mean: 0, sd: 1 },
    { weight: 1 - w, mean: mu, sd: sigma },
  ];
  const sum = (g) => g(parts[0]) + g(parts[1]);
  const component = (part, x) =>
    (part.weight * dnorm((x - part.mean) / part.sd)) / part.sd;
  const mean = sum((k) => k.weight * k.mean);
  const central = (g) => sum((k) => k.weight * g(k.mean - mean, k.sd ** 2));
  const variance = central((d, v) => d ** 2 + v);
  // The modes are where the slope changes from positive to negative, and are all
  // between the two means
  const slope = (x) => sum((k) => (component(k, x) * (k.mean - x)) / k.sd ** 2);
  const steps = 2000;
  const modes = [];
  let rising = true;
  for (let i = 1; i <= steps; i++) {
    const wasRising = rising;
    rising = i < steps && slope((mu * i) / steps) > 0;
    if (wasRising && !rising) {
      let [lower, upper] = [(mu * (i - 1)) / steps, (mu * i) / steps];
      for (let j = 0; j < 50; j++) {
        const middle = (lower + upper) / 2;
        if (slope(middle) > 0) lower = middle;
        else upper = middle;
      }
      modes.push(upper < 1e-12 ? 0 : (lower + upper) / 2);
    }
  }
  return {
    parts,
    component,
    pdf: (x) => sum((k) => component(k, x)),
    mean,
    sd: Math.sqrt(variance),
    skewness: central((d, v) => d ** 3 + 3 * d * v) / variance ** 1.5,
    kurtosis: central((d, v) => d ** 4 + 6 * d ** 2 * v + 3 * v ** 2) / variance ** 2 - 3,
    modes,
  };
}

// P(X <= x) and P(X > x) for x inside the support. The smaller tail is summed from x
// outwards, using the ratios of successive probabilities, until the terms are negligible
function hypergeometricTails(x, { m, n, k }) {
  const { pdf, mean } = distributions.hypergeometric;
  const par = { m, n, k };
  const below = x < mean(par);
  let term = pdf(below ? x : x + 1, par);
  let sum = term;
  for (let y = below ? x : x + 1; term > 1e-17 * sum; ) {
    if (below) {
      term *= (y * (n - k + y)) / ((m - y + 1) * (k - y + 1));
      y--;
    } else {
      y++;
      term *= ((m - y + 1) * (k - y + 1)) / (y * (n - k + y));
    }
    sum += term;
  }
  return below ? { lower: sum, upper: 1 - sum } : { lower: 1 - sum, upper: sum };
}

// An F variable x gives a Beta variable df1 * x / (df1 * x + df2).
// Use its reflection when it is close to 1, so both tails are accurate
const fTails = (x, df1, df2) => {
  if (x <= 0) return { lower: 0, upper: 1 };
  const ratio = (df1 * x) / df2;
  if (ratio < 1) return betaTails(ratio / (1 + ratio), df1 / 2, df2 / 2);
  const { lower, upper } = betaTails(1 / (1 + ratio), df2 / 2, df1 / 2);
  return { lower: upper, upper: lower };
};

// The density of the noncentral F distribution, and P(X > x). The numerator has
// df1 + 2j degrees of freedom, where j is a Poisson variable with mean ncp / 2
const noncentralSum = (ncp, term) => {
  let sum = 0;
  for (let j = 0; j < 50 + 2 * ncp; j++) {
    const weight = ncp === 0 ? +(j === 0) : Math.exp(j * Math.log(ncp / 2) - ncp / 2 - lgamma(j + 1));
    if (weight > 1e-14) sum += weight * term(j);
  }
  return sum;
};
export const noncentralFPdf = (x, { df1, df2, ncp }) =>
  noncentralSum(ncp, (j) => {
    const scale = df1 / (df1 + 2 * j);
    return scale * distributions.f.pdf(scale * x, { df1: df1 + 2 * j, df2 });
  });
export const noncentralFUpper = (x, { df1, df2, ncp }) =>
  noncentralSum(ncp, (j) => fTails((df1 * x) / (df1 + 2 * j), df1 + 2 * j, df2).upper);

// log(1 + e^z), which doesn't overflow for large z
const softplus = (z) => (z > 0 ? z + Math.log1p(Math.exp(-z)) : Math.log1p(Math.exp(z)));

// log(gamma(a) * gamma(a - 2h) / gamma(a - h)^2). The difference between the logarithms
// loses accuracy when h is small, so use a product with the end approximated by an integral
function lgammaSpread(a, h) {
  if (h > 0.05) return lgamma(a) + lgamma(a - 2 * h) - 2 * lgamma(a - h);
  const n = 2000;
  let sum = 0;
  for (let i = 0; i < n; i++) sum += Math.log1p((h * h) / ((a + i) * (a + i - 2 * h)));
  return sum + (h / 2) * Math.log1p((2 * h) / (a + n - 0.5 - 2 * h));
}

// A Tweedie variable with a power between 1 and 2 is the sum of a Poisson(lambda) number
// of Gamma(alpha, beta) variables. There is no closed form, but all the terms of the series
// are positive, so adding them loses no accuracy
const tweedieParts = ({ mean, dispersion, power }) => ({
  lambda: mean ** (2 - power) / (dispersion * (2 - power)),
  alpha: (2 - power) / (power - 1),
  beta: mean ** (1 - power) / (dispersion * (power - 1)),
});

// Add term(n) for n = 1, 2, ... where the terms have a single peak near the start given
function sumFromPeak(term, peak) {
  const start = Math.max(1, Math.round(peak));
  let sum = term(start);
  for (const step of [1, -1]) {
    for (let n = start + step; n >= 1; n += step) {
      const value = term(n);
      sum += value;
      if (!(value > 1e-17 * sum)) break;
    }
  }
  return sum;
}

// The largest term of the density at x
const tweediePeak = (x, { lambda, alpha, beta }) =>
  Math.exp((Math.log(lambda) + alpha * Math.log((beta * x) / alpha)) / (1 + alpha));

// P(0 < X <= x) or P(X > x), for x > 0, from the Gamma probabilities for each n
function tweedieTail(x, par, tail) {
  const parts = tweedieParts(par);
  const { lambda, alpha, beta } = parts;
  const peak = tweediePeak(x, parts);
  return sumFromPeak(
    (n) =>
      Math.exp(n * Math.log(lambda) - lambda - lgamma(n + 1)) *
      gammaTails(beta * x, n * alpha)[tail],
    tail === "lower" ? Math.min(peak, lambda) : Math.max(peak, lambda)
  );
}

// The g-and-h and g-and-k distributions, where x = A + B * T(z) for a standard Normal
// variable z, and T(z) = {1 + c * tanh(g * z / 2)} * z * H(z). `tail` gives log(H(z))
// and its derivative, and `finite` is whether the rth moment is finite
const SKEW = 0.8; // c, which is nearly always fixed
function transformedNormal({ tail, finite, spread, ...others }) {
  const transform = (z, par) => {
    const { log, slope } = tail(z, par);
    const u = (par.g * z) / 2;
    const skew = 1 + SKEW * Math.tanh(u);
    const change = Math.abs(u) > 300 ? 0 : (SKEW * u) / Math.cosh(u) ** 2;
    const height = Math.exp(log);
    return { value: skew * z * height, log, factor: skew * (1 + z * slope) + change };
  };
  const quantileAt = (z, par) => par.A + par.B * transform(z, par).value;
  // The density at the point that z gives
  const density = (z, par) => {
    const { log, factor } = transform(z, par);
    return Math.exp((-z * z) / 2 - log) / (Math.sqrt(2 * Math.PI) * par.B * factor);
  };
  // The value of z that gives x, by bisection
  const inverse = (x, par) => {
    const y = (x - par.A) / par.B;
    if (y === 0) return 0;
    const sign = Math.sign(y);
    const before = (z) => sign * transform(sign * z, par).value < Math.abs(y);
    let upper = 1;
    while (before(upper) && upper < 1e3) upper *= 2;
    let lower = 0;
    for (let i = 0; i < 200 && upper - lower > 1e-15 * upper; i++) {
      const middle = (lower + upper) / 2;
      if (before(middle)) lower = middle;
      else upper = middle;
    }
    return (sign * (lower + upper)) / 2;
  };
  // E[T(Z)^r], by the trapezoidal rule
  const moment = (r, par) => {
    const limit = 12 * spread(r, par);
    const n = 20000;
    let sum = 0;
    for (let i = -n; i <= n; i++) {
      const z = (limit * i) / n;
      const { value } = transform(z, par);
      if (value !== 0) sum += Math.sign(value) ** r * Math.exp(r * Math.log(Math.abs(value)) - (z * z) / 2);
    }
    return (sum * limit) / n / Math.sqrt(2 * Math.PI);
  };
  const standard = { mu: 0, sigma: 1 };
  return {
    pdf: (x, par) => density(inverse(x, par), par),
    cdf: (x, par) => distributions.normal.cdf(inverse(x, par), standard),
    survival: (x, par) => distributions.normal.survival(inverse(x, par), standard),
    quantile(p, par) {
      if (p <= 0) return -Infinity;
      if (p >= 1) return Infinity;
      return quantileAt(distributions.normal.quantile(p, standard), par);
    },
    fromNormal: quantileAt,
    mean: (par) =>
      !finite(1, par) ? NaN : par.g === 0 ? par.A : par.A + par.B * moment(1, par),
    sd(par) {
      if (!finite(1, par)) return NaN;
      return finite(2, par) ? par.B * Math.sqrt(moment(2, par) - moment(1, par) ** 2) : Infinity;
    },
    // Every local maximum of the density
    mode(par) {
      const f = (z) => density(z, par);
      const step = 0.02 / Math.max(1, Math.abs(par.g));
      const modes = [];
      for (let z = -8; z < 8; z += step) {
        if (!(f(z) > f(z - step) && f(z) >= f(z + step))) continue;
        let [lower, upper] = [z - step, z + step];
        for (let i = 0; i < 100; i++) {
          const third = (upper - lower) / 3;
          if (f(lower + third) < f(upper - third)) lower += third;
          else upper -= third;
        }
        const mode = (lower + upper) / 2;
        modes.push(quantileAt(Math.abs(mode) < 1e-6 ? 0 : mode, par));
      }
      return modes;
    },
    ...others,
  };
}

// The range of k standard Normal variables, or the largest of m independent ranges. The
// cdf and density are found at the points of a grid by the trapezoidal rule, which is
// very accurate for a smooth function that is negligible at both ends, and interpolated
// between them. Only the latest table is kept
let latestRange = {};
export function normalRange(k, m) {
  if (latestRange.k === k && latestRange.m === m) return latestRange;
  // The cdf is steeper if m is large. The sums need a step of only 0.05
  const stride = m > 20 ? 8 : 2;
  const step = 0.05 / stride;
  const n = 350 * stride; // up to 17.5
  const last = 170 * stride; // z from -8.5 to 8.5
  const z = Array.from({ length: 2 * last + n + 1 }, (_, i) => (i - last - n) * step);
  const phi = z.map(dnorm);
  const Phi = z.map((v) => distributions.normal.cdf(v, { mu: 0, sigma: 1 }));
  // Each has a value, first derivative and second derivative
  const table = Array.from({ length: n + 1 }, (_, i) => {
    let [F, f, slope] = [0, 0, 0];
    if (i === 0) {
      if (k === 2) f = 1 / Math.sqrt(Math.PI);
      if (k === 3) slope = Math.sqrt(3) / Math.PI;
    } else {
      for (let j = n; j < z.length; j += stride) {
        const inside = Phi[j] - Phi[j - i];
        if (inside <= 0) continue;
        const [a, b] = [phi[j], phi[j - i]];
        const power = inside ** (k - 2);
        F += a * power * inside;
        f += a * b * power;
        slope += a * b * (z[j - i] * power + (k > 2 ? ((k - 2) * b * power) / inside : 0));
      }
      const constant = k * 0.05;
      [F, f, slope] = [constant * F, constant * (k - 1) * f, constant * (k - 1) * slope];
    }
    const lower = F ** (m - 1);
    const next = m === 1 ? 0 : m === 2 ? 1 : F ** (m - 2);
    return [F * lower, m * lower * f, m * ((m - 1) * next * f * f + lower * slope)];
  });
  // Cubic interpolation of the cdf (0) or density (1), from values and slopes
  const at = (order, w) => {
    const i = Math.floor(w / step);
    if (!(i < n)) return order === 0 ? 1 : 0;
    const t = w / step - i;
    const [a, b] = [table[i], table[i + 1]];
    return (
      (1 + 2 * t) * (1 - t) ** 2 * a[order] + t * t * (3 - 2 * t) * b[order] +
      step * (t * (1 - t) ** 2 * a[order + 1] - t * t * (1 - t) * b[order + 1])
    );
  };
  // E[R] and E[R^2], from Simpson's rule
  const integral = (g) =>
    (step / 3) *
    table.reduce((sum, [F], i) => {
      const weight = i === 0 || i === n ? 1 : i % 2 ? 4 : 2;
      return sum + weight * g(i * step) * (1 - F);
    }, 0);
  latestRange = { k, m, at, mean: integral(() => 1), square: integral((w) => 2 * w) };
  return latestRange;
}

// E[g(S)], where df * S^2 has a Chi-squared distribution. The sum is over equally
// spaced values of log(S)
let latestScale = {};
function averageOverScale(df, g) {
  if (latestScale.df !== df) {
    const step = Math.min(0.1, 0.25 / Math.sqrt(df));
    const weights = [];
    for (const direction of [-1, 1]) {
      for (let i = direction > 0 ? 0 : 1; ; i++) {
        const u = direction * i * step;
        const log = df * (u - Math.expm1(2 * u) / 2);
        if (log < -40) break;
        weights.push({ s: Math.exp(u), weight: Math.exp(log) });
      }
    }
    const total = weights.reduce((sum, { weight }) => sum + weight, 0);
    weights.forEach((d) => (d.weight /= total));
    latestScale = { df, weights };
  }
  return latestScale.weights.reduce((sum, { s, weight }) => sum + weight * g(s), 0);
}

// For each distribution, functions of its parameters, which are given as an
// object named by the arguments of the distributional constructor. Those with
// a restriction on their parameters jointly have valid(), and those which don't
// suit the usual limits of the horizontal axis have axis(). The mode is a list if
// there can be more or fewer than one. A mixed distribution has zero(), for P(X = 0),
// and its pdf() is the density of the positive values
export const distributions = {
  normal: {
    pdf: (x, { mu, sigma }) => dnorm((x - mu) / sigma) / sigma,
    cdf: (x, { mu, sigma }) => normalUpper((mu - x) / sigma),
    survival: (x, { mu, sigma }) => normalUpper((x - mu) / sigma),
    quantile(p, { mu, sigma }) {
      if (p <= 0) return -Infinity;
      if (p === 0.5) return mu;
      // The distance from the mean, where 1 - 2 * tail is P(|Z| < z)
      const tail = Math.min(p, 1 - p);
      const z = positiveQuantile((z) => 1 - 2 * normalUpper(z), 1 - 2 * tail);
      return mu + (p < 0.5 ? -z : z) * sigma;
    },
    mean: ({ mu }) => mu,
    mode: ({ mu }) => mu,
    sd: ({ sigma }) => sigma,
    axis: ({ mu, sigma }) => [mu - 3.5 * sigma, mu + 3.5 * sigma],
  },
  "student-t": {
    pdf(x, { df, mu, sigma }) {
      const z = (x - mu) / sigma;
      return (
        Math.exp(lgammaHalf(df / 2) - ((df + 1) / 2) * Math.log1p((z * z) / df)) /
        (sigma * Math.sqrt(Math.PI * df))
      );
    },
    cdf: (x, { df, mu, sigma }) => studentUpper((mu - x) / sigma, df),
    survival: (x, { df, mu, sigma }) => studentUpper((x - mu) / sigma, df),
    quantile(p, { df, mu, sigma }) {
      if (p <= 0) return -Infinity;
      if (p >= 1) return Infinity;
      if (p === 0.5) return mu;
      // As for the Normal distribution
      const tail = Math.min(p, 1 - p);
      const z = positiveQuantile((z) => 1 - 2 * studentUpper(z, df), 1 - 2 * tail);
      return mu + (p < 0.5 ? -z : z) * sigma;
    },
    // NaN where they don't exist
    mean: ({ df, mu }) => (df > 1 ? mu : NaN),
    mode: ({ mu }) => mu,
    sd: ({ df, sigma }) =>
      df > 2 ? sigma * Math.sqrt(df / (df - 2)) : df > 1 ? Infinity : NaN,
    axis: ({ mu, sigma }) => [mu - 6 * sigma, mu + 6 * sigma],
  },
  laplace: {
    pdf: (x, { mu, sigma }) => Math.exp(-Math.abs(x - mu) / sigma) / (2 * sigma),
    cdf(x, { mu, sigma }) {
      const tail = Math.exp(-Math.abs(x - mu) / sigma) / 2;
      return x < mu ? tail : 1 - tail;
    },
    survival(x, { mu, sigma }) {
      const tail = Math.exp(-Math.abs(x - mu) / sigma) / 2;
      return x < mu ? 1 - tail : tail;
    },
    quantile: (p, { mu, sigma }) =>
      p <= 0.5 ? mu + sigma * Math.log(2 * p) : mu - sigma * Math.log(2 * (1 - p)),
    mean: ({ mu }) => mu,
    mode: ({ mu }) => mu,
    sd: ({ sigma }) => sigma * Math.SQRT2,
    axis: ({ mu, sigma }) => [mu - 6 * sigma, mu + 6 * sigma],
  },
  cauchy: {
    pdf: (x, { location, scale }) => {
      const z = (x - location) / scale;
      return 1 / (Math.PI * scale * (1 + z * z));
    },
    // Accurate in both tails, unlike 1/2 + atan(z) / pi
    cdf: (x, { location, scale }) => Math.atan2(1, (location - x) / scale) / Math.PI,
    survival: (x, { location, scale }) => Math.atan2(1, (x - location) / scale) / Math.PI,
    quantile(p, { location, scale }) {
      if (p <= 0) return -Infinity;
      if (p >= 1) return Infinity;
      if (p === 0.5) return location;
      return location + (p < 0.5 ? -1 / Math.tan(Math.PI * p) : 1 / Math.tan(Math.PI * (1 - p))) * scale;
    },
    mean: () => NaN, // doesn't exist
    mode: ({ location }) => location,
    sd: () => NaN,
    axis: ({ location, scale }) => [location - 6 * scale, location + 6 * scale],
  },
  logistic: {
    // Symmetric in z, and zero rather than NaN when z is very large
    pdf(x, { location, scale }) {
      const z = (x - location) / scale;
      return 1 / (scale * (Math.exp(z / 2) + Math.exp(-z / 2)) ** 2);
    },
    cdf: (x, { location, scale }) => 1 / (1 + Math.exp((location - x) / scale)),
    survival: (x, { location, scale }) => 1 / (1 + Math.exp((x - location) / scale)),
    quantile(p, { location, scale }) {
      if (p <= 0) return -Infinity;
      if (p >= 1) return Infinity;
      return location + scale * Math.log(p / (1 - p));
    },
    mean: ({ location }) => location,
    mode: ({ location }) => location,
    sd: ({ scale }) => (scale * Math.PI) / Math.sqrt(3),
    axis: ({ location, scale }) => [location - 7 * scale, location + 7 * scale],
  },
  "g-and-h": transformedNormal({
    tail: (z, { h }) => ({ log: (h * z * z) / 2, slope: h * z }),
    finite: (r, { h }) => r * h < 1,
    spread: (r, { h }) => 1 / Math.sqrt(1 - r * h),
    axis: ({ A, B }) => [A - 6 * B, A + 6 * B],
  }),
  "g-and-k": transformedNormal({
    tail: (z, { k }) => ({ log: k * Math.log1p(z * z), slope: (2 * k * z) / (1 + z * z) }),
    finite: () => true,
    spread: (r, { k }) => 1 + Math.sqrt(Math.max(0, r * k)) / 4,
    axis: ({ A, B }) => [A - 6 * B, A + 6 * B],
    // The quantile function must be increasing, which isn't always so if k is negative
    valid({ g, k }) {
      if (k >= 0) return true;
      if (k <= -0.5) return false;
      return Array.from({ length: 4001 }, (_, i) => (i - 2000) / 100).every((z) => {
        const u = (g * z) / 2;
        const skew = 1 + SKEW * Math.tanh(u);
        const change = Math.abs(u) > 300 ? 0 : (SKEW * u) / Math.cosh(u) ** 2;
        return skew * (1 + (2 * k * z * z) / (1 + z * z)) + change > 0;
      });
    },
  }),
  gumbel: {
    pdf(x, { alpha, scale }) {
      const z = (x - alpha) / scale;
      return Math.exp(-z - Math.exp(-z)) / scale;
    },
    cdf: (x, { alpha, scale }) => Math.exp(-Math.exp((alpha - x) / scale)),
    survival: (x, { alpha, scale }) => -Math.expm1(-Math.exp((alpha - x) / scale)),
    quantile: (p, { alpha, scale }) => alpha - scale * Math.log(-Math.log(p)),
    mean: ({ alpha, scale }) => alpha + 0.5772156649015329 * scale,
    mode: ({ alpha }) => alpha,
    sd: ({ scale }) => (scale * Math.PI) / Math.sqrt(6),
    axis: ({ alpha, scale }) => [alpha - 2.5 * scale, alpha + 6 * scale],
  },
  "generalised-extreme-value": {
    // The Exponential variable t(x) has log t = -log(1 + shape * z) / shape
    logT(x, { location, scale, shape }) {
      const z = (x - location) / scale;
      if (shape === 0) return -z;
      const y = shape * z;
      // The limit itself may not be exact, because of rounding
      return y <= -1 + 1e-14 ? Math.sign(shape) * Infinity : -Math.log1p(y) / shape;
    },
    pdf(x, par) {
      const { scale, shape } = par;
      const logT = distributions["generalised-extreme-value"].logT(x, par);
      if (logT === Infinity) return 0; // below the lower limit
      if (logT === -Infinity) {
        // At or above the upper limit
        if ((shape * (x - par.location)) / scale < -1 - 1e-14) return 0;
        return shape < -1 ? Infinity : shape === -1 ? 1 / scale : 0;
      }
      return Math.exp((1 + shape) * logT - Math.exp(logT)) / scale;
    },
    cdf: (x, par) => Math.exp(-Math.exp(distributions["generalised-extreme-value"].logT(x, par))),
    survival: (x, par) =>
      -Math.expm1(-Math.exp(distributions["generalised-extreme-value"].logT(x, par))),
    quantile(p, { location, scale, shape }) {
      const y = -Math.log(-Math.log(p));
      return location + scale * (shape === 0 ? y : Math.expm1(shape * y) / shape);
    },
    mean: ({ location, scale, shape }) =>
      shape < 1 ? location + scale * gevMean(shape) : Infinity,
    mode({ location, scale, shape }) {
      if (shape === 0) return location;
      if (shape <= -1) return location - scale / shape;
      return location + (scale * Math.expm1(-shape * Math.log1p(shape))) / shape;
    },
    // NaN where it doesn't exist
    sd({ scale, shape }) {
      if (shape >= 0.5) return shape < 1 ? Infinity : NaN;
      if (shape === 0) return (scale * Math.PI) / Math.sqrt(6);
      return (scale * Math.exp(lgamma(1 - shape)) * Math.sqrt(weibullVariation(-1 / shape))) / Math.abs(shape);
    },
    // The 0.995 quantile is too far away when the shape is large
    axis(par) {
      const { quantile } = distributions["generalised-extreme-value"];
      // or the upper limit, when the shape is negative
      const upper = par.shape < 0 ? par.location - par.scale / par.shape : quantile(0.9999, par);
      return [quantile(0.001, par), Math.min(upper, par.location + 8 * par.scale)];
    },
  },
  exponential: {
    pdf: (x, { rate }) => (x < 0 ? 0 : rate * Math.exp(-rate * x)),
    cdf: (x, { rate }) => (x < 0 ? 0 : -Math.expm1(-rate * x)),
    survival: (x, { rate }) => (x < 0 ? 1 : Math.exp(-rate * x)),
    quantile: (p, { rate }) => -Math.log1p(-p) / rate,
    mean: ({ rate }) => 1 / rate,
    mode: () => 0,
    sd: ({ rate }) => 1 / rate,
  },
  lognormal: {
    pdf(x, { mu, sigma }) {
      if (!(x > 0) || x === Infinity) return 0;
      const z = (Math.log(x) - mu) / sigma;
      // Combined on the log scale, because 1 / x can overflow
      return Math.exp((-z * z) / 2 - Math.log(x)) / (sigma * Math.sqrt(2 * Math.PI));
    },
    cdf: (x, par) => (x > 0 ? distributions.normal.cdf(Math.log(x), par) : 0),
    survival: (x, par) => (x > 0 ? distributions.normal.survival(Math.log(x), par) : 1),
    quantile: (p, par) => Math.exp(distributions.normal.quantile(p, par)),
    mean: ({ mu, sigma }) => Math.exp(mu + sigma ** 2 / 2),
    mode: ({ mu, sigma }) => Math.exp(mu - sigma ** 2),
    sd: ({ mu, sigma }) => Math.sqrt(-Math.expm1(-(sigma ** 2))) * Math.exp(mu + sigma ** 2),
    // Leave out most of a very long tail, or the peak would be too narrow to see
    axis: ({ mu, sigma }) =>
      sigma < 0.2 ? undefined : [0, Math.exp(Math.min(mu + Math.min(2.6 * sigma, 3), 200))],
  },
  pareto: {
    // The type II distribution (Lomax), which starts at 0
    pdf: (x, { shape, scale }) =>
      x < 0 ? 0 : (shape / scale) * Math.exp(-(shape + 1) * Math.log1p(x / scale)),
    cdf: (x, { shape, scale }) => (x < 0 ? 0 : -Math.expm1(-shape * Math.log1p(x / scale))),
    survival: (x, { shape, scale }) => (x < 0 ? 1 : Math.exp(-shape * Math.log1p(x / scale))),
    quantile: (p, { shape, scale }) => scale * Math.expm1(-Math.log1p(-p) / shape),
    mean: ({ shape, scale }) => (shape > 1 ? scale / (shape - 1) : Infinity),
    mode: () => 0,
    // NaN where it doesn't exist
    sd: ({ shape, scale }) =>
      shape > 2
        ? (scale / (shape - 1)) * Math.sqrt(shape / (shape - 2))
        : shape > 1 ? Infinity : NaN,
    // The 0.995 quantile is too far away when the shape is small
    axis(par) {
      const { quantile } = distributions.pareto;
      const limit = Math.max(8 * par.scale, 2 * quantile(0.5, par));
      return [0, Math.min(quantile(0.995, par), limit)];
    },
  },
  burr: {
    // Type XII, for which (x / scale)^shape2 has a Pareto distribution
    pdf(x, { shape1, shape2, scale }) {
      if (x < 0) return 0;
      if (x === 0) return shape2 < 1 ? Infinity : shape2 === 1 ? shape1 / scale : 0;
      const z = Math.log(x / scale);
      return Math.exp(
        Math.log((shape1 * shape2) / scale) + (shape2 - 1) * z -
          (shape1 + 1) * softplus(shape2 * z)
      );
    },
    cdf: (x, { shape1, shape2, scale }) =>
      x <= 0 ? 0 : -Math.expm1(-shape1 * softplus(shape2 * Math.log(x / scale))),
    survival: (x, { shape1, shape2, scale }) =>
      x <= 0 ? 1 : Math.exp(-shape1 * softplus(shape2 * Math.log(x / scale))),
    quantile: (p, { shape1, shape2, scale }) =>
      scale * Math.expm1(-Math.log1p(-p) / shape1) ** (1 / shape2),
    mean: ({ shape1: a, shape2, scale }) =>
      a * shape2 > 1
        ? scale * Math.exp(lgamma(a - 1 / shape2) + lgamma(1 + 1 / shape2) - lgamma(a))
        : Infinity,
    mode: ({ shape1, shape2, scale }) =>
      shape2 <= 1 ? 0 : scale * ((shape2 - 1) / (shape1 * shape2 + 1)) ** (1 / shape2),
    // NaN where it doesn't exist
    sd(par) {
      const { shape1: a, shape2 } = par;
      if (a * shape2 <= 2) return a * shape2 > 1 ? Infinity : NaN;
      const h = 1 / shape2;
      const variation = Math.expm1(lgammaSpread(a, h) + lgammaSpread(1 + 2 * h, h));
      return distributions.burr.mean(par) * Math.sqrt(variation);
    },
    // Leave out most of a very long tail
    axis(par) {
      const { quantile } = distributions.burr;
      const limit = 5 * quantile(0.5, par);
      return quantile(0.995, par) > limit ? [0, limit] : undefined;
    },
  },
  tweedie: {
    zero: (par) => Math.exp(-tweedieParts(par).lambda),
    pdf(x, par) {
      const { mean, dispersion, power } = par;
      const parts = tweedieParts(par);
      const { lambda, alpha, beta } = parts;
      if (x < 0) return 0;
      if (x === 0) return alpha < 1 ? Infinity : alpha === 1 ? lambda * beta * Math.exp(-lambda) : 0;
      if (dispersion * mean ** (power - 2) < 1e-6) {
        // Millions of terms would be needed, but the saddlepoint approximation is accurate
        const deviance =
          (x * (x ** (1 - power) - mean ** (1 - power))) / (1 - power) -
          (x ** (2 - power) - mean ** (2 - power)) / (2 - power);
        return Math.exp(-deviance / dispersion) / Math.sqrt(2 * Math.PI * dispersion * x ** power);
      }
      const log = (n) =>
        n * Math.log(lambda) + n * alpha * Math.log(beta * x) - lgamma(n + 1) - lgamma(n * alpha);
      const peak = Math.max(1, Math.round(tweediePeak(x, parts)));
      const top = log(peak);
      return (
        Math.exp(top - lambda - beta * x - Math.log(x)) *
        sumFromPeak((n) => Math.exp(log(n) - top), peak)
      );
    },
    cdf: (x, par) =>
      x < 0 ? 0 : distributions.tweedie.zero(par) + (x === 0 ? 0 : tweedieTail(x, par, "lower")),
    survival: (x, par) =>
      x < 0 ? 1 : x === 0 ? -Math.expm1(-tweedieParts(par).lambda) : tweedieTail(x, par, "upper"),
    quantile(p, par) {
      const { zero, pdf, cdf, survival } = distributions.tweedie;
      const { mean, dispersion, power } = par;
      if (p <= zero(par)) return 0;
      if (p >= 1) return Infinity;
      // The Cornish-Fisher expansion, which is accurate when the variation is small
      const cv = Math.sqrt(dispersion * mean ** (power - 2));
      const z = distributions.normal.quantile(p, { mu: 0, sigma: 1 });
      const w =
        z + (power * cv * (z ** 2 - 1)) / 6 +
        (power * (2 * power - 1) * cv ** 2 * (z ** 3 - 3 * z)) / 24 -
        (power ** 2 * cv ** 2 * (2 * z ** 3 - 5 * z)) / 36;
      let x = mean * Math.max(1 + cv * w, 0.01);
      if (cv < 0.01) return x;
      // Newton's method for log(x), or bisection if that goes too far
      let [lower, upper] = [0, Infinity];
      for (let i = 0; i < 500; i++) {
        const error = p < 0.5 ? cdf(x, par) - p : 1 - p - survival(x, par);
        if (error < 0) lower = x;
        else upper = x;
        let next = x * Math.exp(-error / (x * pdf(x, par)));
        if (!(next > lower && next < upper)) {
          next =
            lower === 0 ? x / 100 : upper === Infinity ? 2 * x : Math.sqrt(lower) * Math.sqrt(upper);
        }
        if (Math.abs(next - x) <= 1e-14 * x || next < 1e-300) return next;
        x = next;
      }
      return x;
    },
    mean: ({ mean }) => mean,
    mode: () => [], // zero, and any peaks of the density
    sd: ({ mean, dispersion, power }) => Math.sqrt(dispersion * mean ** power),
  },
  "generalised-pareto": {
    // log(1 + shape * z) / shape has an Exponential(1) distribution
    transform(x, { location, scale, shape }) {
      const z = (x - location) / scale;
      if (shape === 0) return z;
      const y = shape * z;
      // The upper limit may not be exact, because of rounding
      return y <= -1 + 1e-14 ? Infinity : Math.log1p(y) / shape;
    },
    pdf(x, par) {
      const { location, scale, shape } = par;
      if (x < location) return 0;
      const y = distributions["generalised-pareto"].transform(x, par);
      if (y === Infinity) {
        if ((shape * (x - location)) / scale < -1 - 1e-14) return 0;
        return shape < -1 ? Infinity : shape === -1 ? 1 / scale : 0;
      }
      return Math.exp(-(1 + shape) * y) / scale;
    },
    cdf: (x, par) =>
      x < par.location ? 0 : -Math.expm1(-distributions["generalised-pareto"].transform(x, par)),
    survival: (x, par) =>
      x < par.location ? 1 : Math.exp(-distributions["generalised-pareto"].transform(x, par)),
    quantile(p, { location, scale, shape }) {
      const y = -Math.log1p(-p);
      return location + scale * (shape === 0 ? y : Math.expm1(shape * y) / shape);
    },
    mean: ({ location, scale, shape }) => (shape < 1 ? location + scale / (1 - shape) : Infinity),
    mode: ({ location, scale, shape }) =>
      shape > -1 ? location : shape === -1 ? [] : location - scale / shape,
    // NaN where it doesn't exist
    sd: ({ scale, shape }) =>
      shape < 0.5 ? scale / ((1 - shape) * Math.sqrt(1 - 2 * shape)) : shape < 1 ? Infinity : NaN,
    // The 0.995 quantile is too far away when the shape is large
    axis(par) {
      const { quantile } = distributions["generalised-pareto"];
      // or the upper limit, when the shape is negative
      const upper = par.shape < 0 ? par.location - par.scale / par.shape : quantile(0.9999, par);
      return [par.location, Math.min(upper, par.location + 8 * par.scale)];
    },
  },
  uniform: {
    pdf: (x, { min, max }) => (x < min || x > max ? 0 : 1 / (max - min)),
    cdf: (x, { min, max }) => Math.min(1, Math.max(0, (x - min) / (max - min))),
    survival: (x, { min, max }) => Math.min(1, Math.max(0, (max - x) / (max - min))),
    quantile: (p, { min, max }) => min + p * (max - min),
    mean: ({ min, max }) => (min + max) / 2,
    mode: () => [], // every point
    sd: ({ min, max }) => (max - min) / Math.sqrt(12),
    axis: ({ min, max }) => [min - 0.1 * (max - min), max + 0.1 * (max - min)],
    valid: ({ min, max }) => min < max,
  },
  beta: {
    pdf(x, { shape1: a, shape2: b }) {
      if (x < 0 || x > 1) return 0;
      const end = (shape, other) => (shape < 1 ? Infinity : shape === 1 ? other : 0);
      if (x === 0) return end(a, b);
      if (x === 1) return end(b, a);
      return Math.exp(
        lgamma(a + b) - lgamma(a) - lgamma(b) + (a - 1) * Math.log(x) + (b - 1) * Math.log1p(-x)
      );
    },
    cdf: (x, { shape1, shape2 }) => betaTails(x, shape1, shape2).lower,
    survival: (x, { shape1, shape2 }) => betaTails(x, shape1, shape2).upper,
    quantile(p, { shape1, shape2 }) {
      if (p >= 1) return 1;
      return positiveQuantile((x) => betaTails(x, shape1, shape2).lower, p);
    },
    mean: ({ shape1: a, shape2: b }) => a / (a + b),
    mode({ shape1: a, shape2: b }) {
      if (a === 1 && b === 1) return []; // every point
      if (a < 1 && b < 1) return [0, 1];
      if (a <= 1 && b >= 1) return 0;
      if (a >= 1 && b <= 1) return 1;
      return (a - 1) / (a + b - 2);
    },
    sd: ({ shape1: a, shape2: b }) => Math.sqrt((a * b) / (a + b + 1)) / (a + b),
    axis: () => [0, 1],
  },
  bernoulli: {
    pdf: (x, { prob }) => binomialPmf(x, 1, prob),
    cdf: (x, { prob }) => (x < 0 ? 0 : x < 1 ? 1 - prob : 1),
    survival: (x, { prob }) => (x < 0 ? 1 : x < 1 ? prob : 0),
    quantile: (p, { prob }) => (p <= 1 - prob ? 0 : 1),
    mean: ({ prob }) => prob,
    mode: ({ prob }) => (prob === 0.5 ? [0, 1] : prob < 0.5 ? 0 : 1),
    sd: ({ prob }) => Math.sqrt(prob * (1 - prob)),
    axis: () => [0, 1],
  },
  binomial: {
    pdf: (x, { size, prob }) => binomialPmf(x, size, prob),
    cdf(x, { size, prob }) {
      const k = Math.floor(x);
      if (k < 0) return 0;
      return k >= size ? 1 : betaTails(prob, k + 1, size - k).upper;
    },
    survival(x, { size, prob }) {
      const k = Math.floor(x);
      if (k < 0) return 1;
      return k >= size ? 0 : betaTails(prob, k + 1, size - k).lower;
    },
    quantile: (p, par) =>
      p >= 1 ? par.size : countQuantile((x) => distributions.binomial.cdf(x, par), p),
    mean: ({ size, prob }) => size * prob,
    mode({ size, prob }) {
      const m = (size + 1) * prob;
      if (prob === 1) return size;
      return m > 0 ? countModes(m) : 0;
    },
    sd: ({ size, prob }) => Math.sqrt(size * prob * (1 - prob)),
    // All possible values, unless there are too many
    axis: ({ size }) => (size <= 30 ? [0, size] : undefined),
  },
  geometric: {
    // Counts failures. The probability of at least x failures is (1 - prob)^x
    pdf: (x, { prob }) =>
      x < 0 || !Number.isInteger(x) ? 0 : prob * geometricUpper(x, prob),
    cdf: (x, { prob }) => (x < 0 ? 0 : geometricLower(Math.floor(x) + 1, prob)),
    survival: (x, { prob }) => (x < 0 ? 1 : geometricUpper(Math.floor(x) + 1, prob)),
    quantile: (p, par) => countQuantile((x) => distributions.geometric.cdf(x, par), p),
    mean: ({ prob }) => (1 - prob) / prob,
    mode: () => 0,
    sd: ({ prob }) => Math.sqrt(1 - prob) / prob,
  },
  hypergeometric: {
    valid: ({ m, n, k }) => k <= m + n,
    range: ({ m, n, k }) => [Math.max(0, k - n), Math.min(k, m)],
    pdf(x, { m, n, k }) {
      const [lower, upper] = distributions.hypergeometric.range({ m, n, k });
      if (x < lower || x > upper || !Number.isInteger(x)) return 0;
      const logChoose = (a, b) => lgamma(a + 1) - lgamma(b + 1) - lgamma(a - b + 1);
      return Math.exp(logChoose(m, x) + logChoose(n, k - x) - logChoose(m + n, k));
    },
    cdf(x, par) {
      const [lower, upper] = distributions.hypergeometric.range(par);
      if (x < lower) return 0;
      return x >= upper ? 1 : hypergeometricTails(Math.floor(x), par).lower;
    },
    survival(x, par) {
      const [lower, upper] = distributions.hypergeometric.range(par);
      if (x < lower) return 1;
      return x >= upper ? 0 : hypergeometricTails(Math.floor(x), par).upper;
    },
    quantile: (p, par) =>
      p >= 1
        ? distributions.hypergeometric.range(par)[1]
        : countQuantile((x) => distributions.hypergeometric.cdf(x, par), p),
    mean: ({ m, n, k }) => (k * m) / (m + n),
    mode: ({ m, n, k }) => countModes(((m + 1) * (k + 1)) / (m + n + 2)),
    sd: ({ m, n, k }) =>
      Math.sqrt((((k * m) / (m + n)) * (n / (m + n)) * (m + n - k)) / (m + n - 1)),
    // All possible values, unless there are too many
    axis(par) {
      const [lower, upper] = distributions.hypergeometric.range(par);
      if (lower === upper) return [lower - 1, upper + 1];
      return upper - lower <= 30 ? [lower, upper] : undefined;
    },
  },
  "negative-binomial": {
    pdf(x, { size, prob }) {
      if (x < 0 || !Number.isInteger(x)) return 0;
      if (prob === 1) return x === 0 ? 1 : 0;
      return Math.exp(
        lgamma(x + size) - lgamma(size) - lgamma(x + 1) +
          size * Math.log(prob) + x * Math.log1p(-prob)
      );
    },
    cdf: (x, { size, prob }) => (x < 0 ? 0 : betaTails(prob, size, Math.floor(x) + 1).lower),
    survival: (x, { size, prob }) =>
      x < 0 ? 1 : betaTails(prob, size, Math.floor(x) + 1).upper,
    quantile: (p, par) =>
      countQuantile((x) => distributions["negative-binomial"].cdf(x, par), p),
    mean: ({ size, prob }) => (size * (1 - prob)) / prob,
    mode({ size, prob }) {
      const m = ((size - 1) * (1 - prob)) / prob;
      if (m <= 0) return 0;
      return countModes(m);
    },
    sd: ({ size, prob }) => Math.sqrt(size * (1 - prob)) / prob,
  },
  logarithmic: {
    valid: ({ prob }) => prob < 1,
    pdf(x, { prob }) {
      if (x < 1 || !Number.isInteger(x)) return 0;
      if (prob === 0) return x === 1 ? 1 : 0;
      return prob ** x / (-x * Math.log1p(-prob));
    },
    cdf: (x, { prob }) => (x < 1 ? 0 : logarithmicTails(Math.floor(x), prob).lower),
    survival: (x, { prob }) => (x < 1 ? 1 : logarithmicTails(Math.floor(x), prob).upper),
    quantile: (p, par) =>
      Math.max(1, countQuantile((x) => distributions.logarithmic.cdf(x, par), p)),
    mean: ({ prob }) => (prob === 0 ? 1 : prob / (prob - 1) / Math.log1p(-prob)),
    mode: () => 1,
    sd({ prob }) {
      if (prob === 0) return 0;
      const total = -Math.log1p(-prob);
      // total - prob loses accuracy when prob is small, so use its series
      let excess = total - prob;
      if (prob < 0.01) {
        excess = 0;
        for (let k = 9; k >= 2; k--) excess += prob ** k / k;
      }
      return Math.sqrt(prob * excess) / (total * (1 - prob));
    },
    // The support starts at 1, not 0
    axis: (par) => [1, Math.max(2, distributions.logarithmic.quantile(0.995, par))],
  },
  "poisson-inverse-gaussian": {
    pdf: (x, par) =>
      x < 0 || !Number.isInteger(x) ? 0 : Math.exp(pigValues(x, par).log[x]),
    cdf(x, par) {
      if (x < 0) return 0;
      const k = Math.floor(x);
      return Math.min(1, pigValues(k, par).cdf[k]);
    },
    survival: (x, par) => 1 - distributions["poisson-inverse-gaussian"].cdf(x, par),
    quantile: (p, par) =>
      countQuantile((x) => distributions["poisson-inverse-gaussian"].cdf(x, par), p),
    mean: ({ mean }) => mean,
    mode(par) {
      const change = (k) => {
        const { log } = pigValues(k + 1, par);
        return log[k + 1] - log[k];
      };
      let mode = 0;
      while (change(mode) > 1e-9) mode++;
      return change(mode) > -1e-9 ? [mode, mode + 1] : mode;
    },
    sd: ({ mean, shape }) => Math.sqrt(mean + mean ** 3 / shape),
  },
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
  "inverse-gamma": {
    // The reciprocal of a Gamma variable, whose rate is the scale here
    pdf(x, { shape, scale }) {
      if (!(x > 0) || x === Infinity) return 0;
      return Math.exp(
        shape * Math.log(scale) - (shape + 1) * Math.log(x) - scale / x - lgamma(shape)
      );
    },
    cdf: (x, { shape, scale }) => (x > 0 ? gammaTails(scale / x, shape).upper : 0),
    survival: (x, { shape, scale }) => (x > 0 ? gammaTails(scale / x, shape).lower : 1),
    quantile: (p, { shape, scale }) =>
      scale * positiveQuantile((x) => (x > 0 ? gammaTails(1 / x, shape).upper : 0), p),
    mean: ({ shape, scale }) => (shape > 1 ? scale / (shape - 1) : Infinity),
    mode: ({ shape, scale }) => scale / (shape + 1),
    // NaN where it doesn't exist
    sd: ({ shape, scale }) =>
      shape > 2
        ? scale / ((shape - 1) * Math.sqrt(shape - 2))
        : shape > 1 ? Infinity : NaN,
    // The 0.995 quantile is too far away when the shape is small. The usual limits suit
    // large shapes
    axis(par) {
      if (par.shape > 10) return undefined;
      const { quantile, mode } = distributions["inverse-gamma"];
      return [0, Math.min(quantile(0.995, par), 16 * mode(par))];
    },
  },
  "inverse-gaussian": {
    pdf(x, { mean, shape }) {
      if (!(x > 0) || x === Infinity) return 0;
      const z = Math.sqrt(shape / x) * (x / mean - 1);
      return Math.exp((Math.log(shape) - 3 * Math.log(x) - z * z) / 2) / Math.sqrt(2 * Math.PI);
    },
    cdf: (x, par) => inverseGaussianTails(x, par).lower,
    survival: (x, par) => inverseGaussianTails(x, par).upper,
    hazardLimit: ({ mean, shape }) => shape / (2 * mean ** 2),
    // The limit is too far away to show with the peak when the shape is small
    hazardUpper(par) {
      const { quantile, mode } = distributions["inverse-gaussian"];
      return Math.min(quantile(0.999, par), 40 * mode(par));
    },
    // Enough for the peak of the hazard, which is above the limit
    hazardTop(par) {
      const { pdf, survival, quantile, hazardLimit } = distributions["inverse-gaussian"];
      const upper = quantile(0.999, par);
      let top = hazardLimit(par);
      for (let i = 1; i <= 1000; i++) {
        const x = upper * (i / 1000) ** 3; // the peak can be close to 0
        top = Math.max(top, pdf(x, par) / survival(x, par));
      }
      return 1.1 * top;
    },
    quantile: (p, par) => positiveQuantile((x) => inverseGaussianTails(x, par).lower, p),
    mean: ({ mean }) => mean,
    // The same as the formula in the book, but accurate when the shape is small
    mode({ mean, shape }) {
      const k = (1.5 * mean) / shape;
      return mean / (Math.sqrt(1 + k * k) + k);
    },
    sd: ({ mean, shape }) => mean * Math.sqrt(mean / shape),
    // Leave out most of a very long tail, or the peak would be too narrow to see
    axis(par) {
      if (par.shape > 10 * par.mean) return undefined;
      const { quantile, mode } = distributions["inverse-gaussian"];
      return [0, Math.min(quantile(0.995, par), 40 * mode(par))];
    },
  },
  "chi-squared": {
    // The same as a Gamma distribution with shape df / 2 and rate 1 / 2
    pdf: (x, { df }) => distributions.gamma.pdf(x, { shape: df / 2, rate: 0.5 }),
    cdf: (x, { df }) => gammaTails(x / 2, df / 2).lower,
    survival: (x, { df }) => gammaTails(x / 2, df / 2).upper,
    quantile: (p, { df }) => distributions.gamma.quantile(p, { shape: df / 2, rate: 0.5 }),
    mean: ({ df }) => df,
    mode: ({ df }) => Math.max(0, df - 2),
    sd: ({ df }) => Math.sqrt(2 * df),
  },
  weibull: {
    pdf(x, { shape, scale }) {
      if (x < 0) return 0;
      if (x === 0) return shape < 1 ? Infinity : shape === 1 ? 1 / scale : 0;
      const z = Math.log(x / scale);
      return Math.exp(Math.log(shape / scale) + (shape - 1) * z - Math.exp(shape * z));
    },
    cdf: (x, { shape, scale }) => (x <= 0 ? 0 : -Math.expm1(-((x / scale) ** shape))),
    survival: (x, { shape, scale }) => (x <= 0 ? 1 : Math.exp(-((x / scale) ** shape))),
    hazardLimit: ({ shape, scale }) =>
      shape < 1 ? 0 : shape === 1 ? 1 / scale : Infinity,
    // Just enough for the hazard at the 0.999 quantile if the shape is 2 or more
    hazardTop: ({ shape, scale }) =>
      (shape / scale) * Math.max(2, Math.log(1000) ** (1 - 1 / shape)),
    quantile: (p, { shape, scale }) => scale * (-Math.log1p(-p)) ** (1 / shape),
    mean: ({ shape, scale }) => scale * Math.exp(lgamma(1 + 1 / shape)),
    mode: ({ shape, scale }) => (shape <= 1 ? 0 : scale * (1 - 1 / shape) ** (1 / shape)),
    sd: (par) => distributions.weibull.mean(par) * Math.sqrt(weibullVariation(par.shape)),
  },
  f: {
    pdf(x, { df1, df2 }) {
      if (x < 0) return 0;
      if (x === 0) return df1 < 2 ? Infinity : df1 === 2 ? 1 : 0;
      const ratio = (df1 * x) / df2;
      const a = df1 / 2;
      const b = df2 / 2;
      return Math.exp(
        lgamma(a + b) - lgamma(a) - lgamma(b) +
          a * Math.log(ratio / (1 + ratio)) - b * Math.log1p(ratio) - Math.log(x)
      );
    },
    cdf: (x, { df1, df2 }) => fTails(x, df1, df2).lower,
    survival: (x, { df1, df2 }) => fTails(x, df1, df2).upper,
    quantile: (p, { df1, df2 }) => positiveQuantile((x) => fTails(x, df1, df2).lower, p),
    mean: ({ df2 }) => (df2 > 2 ? df2 / (df2 - 2) : Infinity),
    mode: ({ df1, df2 }) => (df2 * Math.max(0, df1 - 2)) / (df1 * (df2 + 2)),
    // NaN where it doesn't exist
    sd: ({ df1, df2 }) =>
      df2 > 4
        ? (df2 / (df2 - 2)) * Math.sqrt((2 * (df1 + df2 - 2)) / (df1 * (df2 - 4)))
        : df2 > 2 ? Infinity : NaN,
    // The 0.995 quantile is too far away when df2 is small
    axis: (par) => [0, Math.min(6, distributions.f.quantile(0.995, par))],
  },
  "studentised-range": {
    // ptukey(), which distributional uses, needs at least 2 degrees of freedom
    valid: ({ nmeans, df }) => nmeans > 1 && df >= 2,
    pdf(x, { nmeans, df, nranges }) {
      if (x < 0) return 0;
      const { at } = normalRange(nmeans, nranges);
      return averageOverScale(df, (s) => s * at(1, x * s));
    },
    cdf(x, { nmeans, df, nranges }) {
      if (x <= 0) return 0;
      const { at } = normalRange(nmeans, nranges);
      return averageOverScale(df, (s) => at(0, x * s));
    },
    survival(x, { nmeans, df, nranges }) {
      if (x <= 0) return 1;
      const { at } = normalRange(nmeans, nranges);
      return averageOverScale(df, (s) => 1 - at(0, x * s));
    },
    quantile: (p, par) =>
      positiveQuantile((x) => distributions["studentised-range"].cdf(x, par), p),
    // Dividing by S multiplies the mean of the range by E[1 / S]
    mean: ({ nmeans, df, nranges }) =>
      df > 1
        ? normalRange(nmeans, nranges).mean *
          Math.exp(Math.log(df / 2) / 2 - lgammaHalf((df - 1) / 2))
        : Infinity,
    mode(par) {
      if (par.nmeans === 2 && par.nranges === 1) return 0;
      const { pdf, quantile } = distributions["studentised-range"];
      let [lower, upper] = [0, quantile(0.95, par)];
      for (let i = 0; i < 60; i++) {
        const third = (upper - lower) / 3;
        if (pdf(lower + third, par) < pdf(upper - third, par)) lower += third;
        else upper -= third;
      }
      return (lower + upper) / 2;
    },
    sd(par) {
      const { df, nmeans, nranges } = par;
      if (df <= 2) return df > 1 ? Infinity : NaN;
      const square = (normalRange(nmeans, nranges).square * df) / (df - 2);
      return Math.sqrt(square - distributions["studentised-range"].mean(par) ** 2);
    },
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
    mode: ({ lambda }) => countModes(lambda),
    sd: ({ lambda }) => Math.sqrt(lambda),
  },
};

// Variables with a known distribution for the sum of n of them: the mean and standard
// deviation of each variable, and the density or mass function of the sum
const sumOf = (name, parameters, total) => ({
  mean: distributions[name].mean(parameters),
  sd: distributions[name].sd(parameters),
  pdf: (x, n) => distributions[name].pdf(x, total(n)),
});
const countsOf = (...args) => ({ ...sumOf(...args), discrete: true });
export const variableSums = {
  Uniform: { mean: 1 / 2, sd: Math.sqrt(1 / 12), pdf: uniformSumPdf },
  Normal: sumOf("normal", { mu: 0, sigma: 1 }, (n) => ({ mu: 0, sigma: Math.sqrt(n) })),
  Laplace: { mean: 0, sd: Math.SQRT2, pdf: laplaceSumPdf },
  Exponential: sumOf("gamma", { shape: 1, rate: 1 }, (n) => ({ shape: n, rate: 1 })),
  "Gamma(2, 1)": sumOf("gamma", { shape: 2, rate: 1 }, (n) => ({ shape: 2 * n, rate: 1 })),
  "Chi-squared(1)": sumOf("chi-squared", { df: 1 }, (n) => ({ df: n })),
  "Inverse Gaussian(1, 2)": sumOf("inverse-gaussian", { mean: 1, shape: 2 }, (n) => ({
    mean: n,
    shape: 2 * n * n,
  })),
  "Bernoulli(0.2)": countsOf("binomial", { size: 1, prob: 0.2 }, (n) => ({ size: n, prob: 0.2 })),
  "Binomial(4, 0.5)": countsOf("binomial", { size: 4, prob: 0.5 }, (n) => ({
    size: 4 * n,
    prob: 0.5,
  })),
  "Poisson(1)": countsOf("poisson", { lambda: 1 }, (n) => ({ lambda: n })),
  "Geometric(0.5)": countsOf("negative-binomial", { size: 1, prob: 0.5 }, (n) => ({
    size: n,
    prob: 0.5,
  })),
  "Negative Binomial(2, 0.6)": countsOf("negative-binomial", { size: 2, prob: 0.6 }, (n) => ({
    size: 2 * n,
    prob: 0.6,
  })),
  "Poisson-Inverse Gaussian(1, 1)": countsOf(
    "poisson-inverse-gaussian",
    { mean: 1, shape: 1 },
    (n) => ({ mean: n, shape: n * n })
  ),
  // The mean and standard deviation don't exist
  Cauchy: sumOf("cauchy", { location: 0, scale: 1 }, (n) => ({ location: 0, scale: n })),
};
