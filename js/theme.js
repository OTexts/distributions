// Observable Plot in the style of the static figures: theme_grey() from ggplot2,
// as modified by set_book_theme() in the otexts package. Sizes are those of a
// 7 inch figure shown about 700 pixels wide.

const theme = {
  font: "Fira Sans, sans-serif",
  panel: "#EBEBEB", // grey92
  grid: "#FFFFFF",
  ticks: "#333333", // grey20
  axisText: "#4D4D4D", // grey30
  title: "#000000",
  textSize: 13.5,
  titleSize: 15,
  major: 1.5,
  minor: 0.75,
  tickSize: 4,
  expand: 0.05, // of the axis, at each end
};
const MARGIN = { left: 70, right: 8, top: 8, bottom: 46 };

// About five round numbers, with the gridlines halfway between them
function breaks([lower, upper]) {
  const target = (upper - lower) / 5;
  const power = Math.floor(Math.log10(target));
  const multiple = [1, 2, 2.5, 5, 10].find((m) => m * 10 ** power >= target * 0.999);
  const step = multiple * 10 ** power;
  const digits = Math.max(0, multiple === 2.5 ? 1 - power : multiple === 10 ? -power - 1 : -power);
  const first = Math.ceil(lower / step - 1e-9);
  const last = Math.floor(upper / step + 1e-9);
  const major = Array.from({ length: last - first + 1 }, (_, i) => (first + i) * step);
  const margin = theme.expand * (upper - lower);
  const minor = [major[0] - step, ...major]
    .map((x) => x + step / 2)
    .filter((x) => x >= lower - margin && x <= upper + margin);
  return { major, minor, format: (x) => x.toFixed(digits) };
}

// Every value, or only the multiples of a larger step if the labels would overlap in a
// narrow figure, which keeps any label at 0
function labelled({ major, format }, [lower, upper], width) {
  const step = major[1] - major[0];
  const spacing = (width * step) / (upper - lower);
  const longest = Math.max(...major.map((x) => format(x).length));
  const every = Math.ceil((0.6 * theme.textSize * longest) / spacing) || 1;
  return every > 1 ? major.filter((x) => Math.round(x / step) % every === 0) : major;
}

// Like Plot.plot(), but x and y need a domain and a label, and x can have its own
// breaks. Without y there is no vertical axis, and the vertical scale runs from -1 to 1
export function themedPlot(Plot, { width, height, x, y, marks, ...options }) {
  const xBreaks = x.breaks ?? breaks(x.domain);
  const yBreaks = y && breaks(y.domain);
  const insetX = theme.expand * (width - MARGIN.left - MARGIN.right);
  const insetY = theme.expand * (height - MARGIN.top - MARGIN.bottom);
  const xLabels = labelled(xBreaks, x.domain, width - MARGIN.left - MARGIN.right - 2 * insetX);
  const major = { stroke: theme.grid, strokeOpacity: 1, strokeWidth: theme.major };
  const minor = { ...major, strokeWidth: theme.minor };
  const axis = {
    label: null,
    color: theme.ticks,
    fill: theme.axisText,
    fontSize: theme.textSize,
    tickSize: theme.tickSize,
  };
  const title = { fill: theme.title, fontSize: theme.titleSize };
  return Plot.plot({
    ...options,
    width,
    height,
    style: { fontFamily: theme.font },
    marginLeft: MARGIN.left,
    marginRight: MARGIN.right,
    marginTop: MARGIN.top,
    marginBottom: MARGIN.bottom,
    // The ranges are inset within the panel, to expand the axes
    x: { domain: x.domain, insetLeft: insetX, insetRight: insetX, axis: null },
    y: { domain: y ? y.domain : [-1, 1], insetTop: insetY, insetBottom: insetY, axis: null },
    marks: [
      Plot.frame({ fill: theme.panel, stroke: "none" }),
      Plot.ruleX(xBreaks.minor, minor),
      y && Plot.ruleY(yBreaks.minor, minor),
      Plot.ruleX(xBreaks.major, major),
      y && Plot.ruleY(yBreaks.major, major),
      ...marks,
      Plot.axisX(xLabels, { ...axis, tickFormat: xBreaks.format }),
      Plot.text([x.label], {
        ...title,
        frameAnchor: "bottom",
        lineAnchor: "bottom",
        dy: MARGIN.bottom - 5,
      }),
      y && Plot.axisY(yBreaks.major, { ...axis, tickFormat: yBreaks.format }),
      y &&
        Plot.text([y.label], {
          ...title,
          frameAnchor: "left",
          textAnchor: "middle",
          rotate: -90,
          dx: 12 - MARGIN.left,
        }),
    ],
  });
}
