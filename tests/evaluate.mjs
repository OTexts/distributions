// Evaluate the functions in js/distributions.js for test-js.R. Reads a JSON
// array of {name, parameters, x, p} from stdin.
import { readFileSync } from "node:fs";
import { distributions } from "../js/distributions.js";

// JSON has no infinite or missing numbers
const number = (x) => (Number.isFinite(x) ? x : String(x));
const cases = JSON.parse(readFileSync(0, "utf8"));
const results = cases.map(({ name, parameters, x, p }) => {
  const d = distributions[name];
  return {
    pdf: x.map((v) => d.pdf(v, parameters)),
    cdf: x.map((v) => d.cdf(v, parameters)),
    survival: x.map((v) => d.survival(v, parameters)),
    quantile: p.map((v) => d.quantile(v, parameters)),
    mean: number(d.mean(parameters)),
    sd: number(d.sd(parameters)),
    modes: [d.mode(parameters)].flat(),
    zero: d.zero?.(parameters) ?? 0,
  };
});
console.log(JSON.stringify(results));
