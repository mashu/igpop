// Figures for print: the pieces they are made of. A figure is an SVG
// picture measured in points (1/72 inch) that carries its own colours and
// type, so that the file saved from it looks the same in a drawing
// program, a journal's system or a browser, whatever the colours of the
// page. Each figure (fig-*.js) draws its body with these pieces; `figure`
// puts the panel letter, the title and the legend above it.

import { svg } from './dom.js?v=BUILD';

/** Points per millimetre. */
export const MM = 72 / 25.4;
export const FONT = 'Arial, Helvetica, sans-serif';

// Colours on white. The four verdict colours and the six colours of the
// ancestry groups stay apart in every common kind of colour blindness;
// grey stands for "no data" and is named in every legend that uses it.
export const INK = '#000000';
export const SOFT = '#595959';
export const RULE = '#404040';
export const GRID = '#e3e3e3';
export const BLANK = '#f2f2f2';
export const VERDICT = {
  supported: '#2a78d6',
  matches_reference: '#1baf7a',
  inconclusive: '#eda100',
  needs_confirmation: '#c8361b',
  not_assessed: '#a3a3a3',
  not_placed: '#6e6e6e',
};
export const ANCESTRY = {
  european: '#2a78d6', african: '#eb6834', east_asian: '#1baf7a', middle_eastern: '#eda100',
  south_asian: '#e87ba4', american: '#008300', other: '#a3a3a3',
};
export const ANCESTRY_NAMES = {
  european: 'European', african: 'African', east_asian: 'East Asian', middle_eastern: 'Middle Eastern',
  south_asian: 'South Asian', american: 'American', other: 'mixed or other',
};

/** The three sizes of type of a figure, in points, from the smallest:
 *  titles and axis names, then legend and notes, then tick labels. */
export const sizes = (smallest) => ({ base: smallest + 2, small: smallest + 1, tick: smallest });

const ruler = document.createElement('canvas').getContext('2d');
/** The width of `text` in points, set at `size` points. */
export function textWidth(text, size, bold = false) {
  ruler.font = `${bold ? 'bold ' : ''}${size}px ${FONT}`;
  return ruler.measureText(String(text)).width;
}

/** A line of text whose baseline is at `y`. */
export function text(x, y, words, size, { anchor = 'start', weight = null, fill = INK, rotate = 0, italic = false } = {}) {
  const attrs = { x: round(x), y: round(y), 'font-size': size };
  if (anchor !== 'start') attrs['text-anchor'] = anchor;
  if (weight) attrs['font-weight'] = weight;
  if (italic) attrs['font-style'] = 'italic';
  if (fill !== INK) attrs.fill = fill;
  if (rotate) attrs.transform = `rotate(${rotate} ${round(x)} ${round(y)})`;
  return svg('text', attrs, String(words));
}

/** Text centred on `y` rather than standing on it. */
export const middleY = (y, size) => y + size * 0.35;

export const round = (x) => Math.round(x * 100) / 100;

/** Words broken into lines no wider than `width`. */
export function wrap(words, size, width, bold = false) {
  const lines = [];
  let line = '';
  for (const word of String(words).split(/\s+/).filter(Boolean)) {
    const next = line ? `${line} ${word}` : word;
    if (line && textWidth(next, size, bold) > width) {
      lines.push(line);
      line = word;
    } else line = next;
  }
  if (line) lines.push(line);
  return lines;
}

// ---- Scales and axes ----

/** A log scale from `lo` to `hi` onto `a`..`b`; values outside are held
 *  at the ends. `ticks` are the powers of ten between. */
export function logScale(lo, hi, a, b) {
  const [l, h] = [Math.log10(lo), Math.log10(hi)];
  const f = (v) => a + ((Math.min(h, Math.max(l, Math.log10(v))) - l) / (h - l)) * (b - a);
  f.ticks = [];
  for (let e = Math.ceil(l - 1e-9); e <= h + 1e-9; e += 1) f.ticks.push(10 ** e);
  return f;
}

/** A straight scale from `lo` to `hi` onto `a`..`b`, with about `n`
 *  round ticks. */
export function linearScale(lo, hi, a, b, n = 5) {
  const f = (v) => a + ((v - lo) / (hi - lo || 1)) * (b - a);
  const raw = (hi - lo) / Math.max(1, n);
  const power = 10 ** Math.floor(Math.log10(raw || 1));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * power).find((s) => s >= raw) || power;
  f.step = step;
  f.ticks = [];
  for (let t = Math.ceil(lo / step - 1e-9) * step; t <= hi + 1e-9; t += step) f.ticks.push(Number(t.toPrecision(12)));
  return f;
}

/** A number as a tick label: no more digits than it has. */
export const tickNumber = (v) => (Math.abs(v) >= 1e4 ? `${Number((v / 1000).toPrecision(3))}k` : String(Number(v.toPrecision(6))));

/** A share as a tick label, such as 0.1% or 100%. */
export const tickShare = (v) => `${Number((100 * v).toPrecision(2))}%`;

/** A scale below a plot: its line, its ticks and their labels, and its
 *  name. Returns how far below `y` it reaches. */
export function axisBottom(g, scale, { y, from, to, ticks = scale.ticks, label = tickNumber, size, name = '', nameSize = size, grid = null }) {
  g.append(svg('line', { x1: round(from), x2: round(to), y1: round(y), y2: round(y), stroke: RULE, 'stroke-width': 0.5 }));
  for (const t of ticks) {
    const x = scale(t);
    if (grid) g.append(svg('line', { x1: round(x), x2: round(x), y1: round(grid[0]), y2: round(grid[1]), stroke: GRID, 'stroke-width': 0.5 }));
    g.append(svg('line', { x1: round(x), x2: round(x), y1: round(y), y2: round(y + 2.5), stroke: RULE, 'stroke-width': 0.5 }));
    // A label at either end stays within the scale.
    const half = textWidth(label(t), size) / 2;
    const anchor = x - half < from - 1 ? 'start' : x + half > to + 1 ? 'end' : 'middle';
    g.append(text(anchor === 'start' ? Math.max(x - 1, from - 1) : anchor === 'end' ? Math.min(x + 1, to + 1) : x, y + 2.5 + size, label(t), size, { anchor }));
  }
  if (!name) return 3 + size * 1.2;
  g.append(text((from + to) / 2, y + 4 + size * 1.2 + nameSize, name, nameSize, { anchor: 'middle' }));
  return 5 + size * 1.2 + nameSize * 1.2;
}

/** How wide the labels of a scale at the left are, with its name. */
export const axisLeftWidth = (labels, size, nameSize = 0) => 4 + Math.max(0, ...labels.map((l) => textWidth(l, size))) + (nameSize ? nameSize * 1.4 : 0);

/** A scale at the left of a plot, its labels right-aligned against it. */
export function axisLeft(g, scale, { x, from, to, ticks = scale.ticks, label = tickNumber, size, name = '', nameSize = size, grid = null }) {
  g.append(svg('line', { x1: round(x), x2: round(x), y1: round(from), y2: round(to), stroke: RULE, 'stroke-width': 0.5 }));
  let widest = 0;
  for (const t of ticks) {
    const y = scale(t);
    if (grid) g.append(svg('line', { x1: round(grid[0]), x2: round(grid[1]), y1: round(y), y2: round(y), stroke: GRID, 'stroke-width': 0.5 }));
    g.append(svg('line', { x1: round(x - 2.5), x2: round(x), y1: round(y), y2: round(y), stroke: RULE, 'stroke-width': 0.5 }));
    const words = label(t);
    widest = Math.max(widest, textWidth(words, size));
    g.append(text(x - 4, middleY(y, size), words, size, { anchor: 'end' }));
  }
  if (name) {
    const at = x - 4 - widest - nameSize * 0.5;
    g.append(text(at, (from + to) / 2, name, nameSize, { anchor: 'middle', rotate: -90 }));
  }
}

/** A dashed level line across a plot. */
export function levelLine(g, y, from, to, colour = SOFT) {
  g.append(svg('line', { x1: round(from), x2: round(to), y1: round(y), y2: round(y), stroke: colour, 'stroke-width': 0.6, 'stroke-dasharray': '2.5 2' }));
}

/** The name of a level line at its right end, on a white ground of its
 *  own: drawn after the points, so that they do not hide it. */
export function levelName(g, y, to, name, size) {
  const wide = textWidth(name, size);
  g.append(svg('rect', { x: round(to - 2 - wide), y: round(y - 2 - size * 0.85), width: round(wide + 2), height: round(size * 1.05), fill: '#ffffff', 'fill-opacity': 0.85 }));
  g.append(text(to - 1, y - 2, name, size, { anchor: 'end', fill: SOFT }));
}

/** A log range for scores that holds `values` with room around them and
 *  the limits of the verdict: [low, high]. */
export function scoreRange(values, limit) {
  const finite = values.filter((v) => v > 0 && Number.isFinite(v));
  const [least, most] = finite.length ? [Math.min(...finite), Math.max(...finite)] : [0.1, 10];
  return [Math.min(0.01, least / 1.6), Math.max(10 * limit, most * 1.6)];
}

/** Every other power of ten of a log scale where they would crowd. */
export function sparseTicks(scale, room, size) {
  const ticks = scale.ticks;
  const per = room / Math.max(1, ticks.length - 1);
  return per >= size * 3.2 ? ticks : ticks.filter((t) => Math.round(Math.log10(t)) % 2 === 0);
}

// ---- Fills ----

/** Paints that need a definition in the picture: hatching in a colour. */
export function paints(defs) {
  const made = new Set();
  return {
    hatch(colour) {
      const id = `igpop-hatch-${colour.replace('#', '')}`;
      if (!made.has(id)) {
        made.add(id);
        defs.append(svg('pattern', { id, width: 3, height: 3, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' },
          svg('rect', { width: 3, height: 3, fill: '#ffffff' }),
          svg('line', { x1: 0, y1: 0, x2: 0, y2: 3, stroke: colour, 'stroke-width': 1.6 })));
      }
      return `url(#${id})`;
    },
  };
}

// ---- Colour scales ----

const toLinear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
const toGamma = (c) => (c <= 0.0031308 ? 12.92 * c : 1.055 * c ** (1 / 2.4) - 0.055);
function toLab(hex) {
  const [r, g, b] = [1, 3, 5].map((i) => toLinear(parseInt(hex.slice(i, i + 2), 16) / 255));
  const [l, m, s] = [
    0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b,
    0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b,
    0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b].map(Math.cbrt);
  return [0.2104542553 * l + 0.793617785 * m - 0.0040720468 * s, 1.9779984951 * l - 2.428592205 * m + 0.4505937099 * s, 0.0259040371 * l + 0.7827717662 * m - 0.808675766 * s];
}
function fromLab([L, A, B]) {
  const [l, m, s] = [L + 0.3963377774 * A + 0.2158037573 * B, L - 0.1055613458 * A - 0.0638541728 * B, L - 0.0894841775 * A - 1.291485548 * B].map((v) => v ** 3);
  const rgb = [4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s, -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s, -0.0041960863 * l - 0.7034186147 * m + 1.707614701 * s];
  return `#${rgb.map((c) => Math.round(255 * Math.min(1, Math.max(0, toGamma(c)))).toString(16).padStart(2, '0')).join('')}`;
}

/** A colour from light to dark in one hue, `t` from 0 to 1, evenly
 *  stepped to the eye. */
export function ramp(t, light = '#f1eefb', dark = '#2b1680') {
  const [a, b] = [toLab(light), toLab(dark)];
  const k = Math.min(1, Math.max(0, t));
  return fromLab(a.map((v, i) => v + (b[i] - v) * k));
}

/** Whether text on `fill` should be white rather than black. */
export function onDark(fill) {
  return toLab(fill)[0] < 0.62;
}

/** A circle struck through: something looked for and not found. */
export function crossedCircle(cx, cy, r, colour = INK) {
  const d = r * Math.SQRT1_2;
  return svg('g', { fill: 'none', stroke: colour, 'stroke-width': 0.8 },
    svg('circle', { cx: round(cx), cy: round(cy), r }),
    svg('line', { x1: round(cx - d), y1: round(cy + d), x2: round(cx + d), y2: round(cy - d) }));
}

// ---- Legend keys: each draws its mark at (x, middle line y) ----

const KEY = 7;
export const keys = {
  box: (colour, edge = null) => ({ width: KEY, draw: (g, x, y) => g.append(svg('rect', { x: round(x), y: round(y - KEY / 2), width: KEY, height: KEY, fill: colour, ...(edge ? { stroke: edge, 'stroke-width': 0.5 } : {}) })) }),
  hatch: (colour, paint) => ({ width: KEY, draw: (g, x, y) => g.append(svg('rect', { x: round(x), y: round(y - KEY / 2), width: KEY, height: KEY, fill: paint.hatch(colour), stroke: colour, 'stroke-width': 0.5 })) }),
  outline: (colour) => ({ width: KEY, draw: (g, x, y) => g.append(svg('rect', { x: round(x + 0.6), y: round(y - KEY / 2 + 0.6), width: KEY - 1.2, height: KEY - 1.2, fill: '#ffffff', stroke: colour, 'stroke-width': 1.2 })) }),
  dot: (colour, r = 2.6) => ({ width: KEY, draw: (g, x, y) => g.append(svg('circle', { cx: round(x + KEY / 2), cy: round(y), r, fill: colour })) }),
  ring: (colour = INK, r = 2.6) => ({ width: KEY, draw: (g, x, y) => g.append(svg('circle', { cx: round(x + KEY / 2), cy: round(y), r: r + 0.9, fill: 'none', stroke: colour, 'stroke-width': 0.8 })) }),
  line: (colour, width = 1.2) => ({ width: 12, draw: (g, x, y) => g.append(svg('line', { x1: round(x), x2: round(x + 12), y1: round(y), y2: round(y), stroke: colour, 'stroke-width': width })) }),
  dash: (colour = SOFT) => ({ width: 12, draw: (g, x, y) => g.append(svg('line', { x1: round(x), x2: round(x + 12), y1: round(y), y2: round(y), stroke: colour, 'stroke-width': 0.6, 'stroke-dasharray': '2.5 2' })) }),
  crossed: (colour = INK, r = 2.6) => ({ width: KEY, draw: (g, x, y) => g.append(crossedCircle(x + KEY / 2, y, r, colour)) }),
  band: (colour) => ({ width: 12, draw: (g, x, y) => g.append(svg('rect', { x: round(x), y: round(y - 3), width: 12, height: 6, fill: colour, 'fill-opacity': 0.18 })) }),
  glyph: (glyph, size, fill = INK, back = null) => ({ width: KEY, draw: (g, x, y) => {
    if (back) g.append(svg('rect', { x: round(x), y: round(y - KEY / 2), width: KEY, height: KEY, fill: back }));
    g.append(text(x + KEY / 2, middleY(y, size), glyph, size, { anchor: 'middle', fill, weight: 'bold' }));
  } }),
};

/** A colour bar as a legend key: `stops` of [value, colour] from left to
 *  right, with tick labels under it. */
export function rampKey(values, colourOf, label, size, width = 70) {
  return {
    width, below: size + 2,
    draw: (g, x, y) => {
      const steps = 40;
      for (let i = 0; i < steps; i += 1) {
        g.append(svg('rect', { x: round(x + (i * width) / steps), y: round(y - 3.5), width: round(width / steps + 0.2), height: 7, fill: colourOf(i / (steps - 1)) }));
      }
      values.forEach(([t, name]) => {
        const at = x + t * width;
        g.append(svg('line', { x1: round(at), x2: round(at), y1: round(y + 3.5), y2: round(y + 5), stroke: RULE, 'stroke-width': 0.5 }));
        g.append(text(at, y + 5.5 + size * 0.9, name, size, { anchor: t <= 0 ? 'start' : t >= 1 ? 'end' : 'middle' }));
      });
      g.append(text(x, y - 5.5, label, size));
    },
    above: size + 2,
  };
}

/** The legend: each entry a key and its name, in rows no wider than
 *  `width`. Returns its height. */
function legendRows(g, entries, width, size, y0) {
  const gap = size * 1.2;
  let [x, y, row] = [0, y0, size * 1.55];
  let extra = 0;
  for (const entry of entries) {
    // A name wider than the figure breaks into lines.
    const lines = entry.name ? wrap(entry.name, size, width - entry.key.width - 3) : [];
    const w = entry.key.width + (lines.length ? 3 + Math.max(...lines.map((line) => textWidth(line, size))) : 0);
    if (x > 0 && x + w > width) {
      x = 0;
      y += row + extra;
      extra = 0;
    }
    const mid = y + row / 2 + (entry.key.above || 0);
    entry.key.draw(g, x, mid);
    lines.forEach((line, i) => g.append(text(x + entry.key.width + 3, middleY(mid, size) + i * size * 1.2, line, size)));
    extra = Math.max(extra, (entry.key.above || 0) + (entry.key.below || 0), Math.max(0, lines.length - 1) * size * 1.2);
    x += w + gap;
  }
  return y + row + extra - y0;
}

/** A whole figure: panel letter and title, legend, and the body that
 *  `body(g, width, paint)` draws below them and whose height it returns.
 *  `width` is in millimetres; `smallest` is the size of the smallest
 *  type, in points. Returns the picture. */
export function figure({ width, smallest, letter = '', title = '', legend = [], body, label }) {
  const type = sizes(smallest);
  const W = width * MM;
  const pad = 3;
  const picture = svg('svg', { xmlns: 'http://www.w3.org/2000/svg', 'font-family': FONT, role: 'img', 'aria-label': label || title || 'figure' });
  const defs = svg('defs', {});
  const back = svg('rect', { x: 0, y: 0, width: round(W), fill: '#ffffff' });
  const g = svg('g', { transform: `translate(${pad} ${pad})` });
  picture.append(defs, back, g);
  const paint = paints(defs);
  const inner = W - 2 * pad;
  let y = 0;
  const letterSize = type.base + 2;
  const indent = letter ? textWidth(letter, letterSize, true) + 5 : 0;
  if (letter) g.append(text(0, letterSize * 0.85, letter, letterSize, { weight: 'bold' }));
  if (title) {
    const lines = wrap(title, type.base, inner - indent);
    lines.forEach((line, i) => g.append(text(indent, type.base * 0.85 + i * type.base * 1.25, line, type.base)));
    y = Math.max(letter ? letterSize : 0, type.base * 1.25 * lines.length) + 2;
  } else if (letter) y = letterSize + 2;
  const entries = (typeof legend === 'function' ? legend(paint) : legend).filter(Boolean);
  if (entries.length) y += legendRows(g, entries, inner, type.small, y) + 4;
  const part = svg('g', { transform: `translate(0 ${round(y)})` });
  g.append(part);
  const tall = body(part, inner, paint, type);
  const H = y + tall + 2 * pad;
  back.setAttribute('height', round(H));
  picture.setAttribute('viewBox', `0 0 ${round(W)} ${round(H)}`);
  picture.setAttribute('width', `${round(width)}mm`);
  picture.setAttribute('height', `${round(H / MM)}mm`);
  picture.dataset.height = String(H / MM);
  return picture;
}

// ---- Saving ----

/** The picture as the text of an SVG file. */
export function svgFile(picture) {
  const copy = picture.cloneNode(true);
  copy.removeAttribute('role');
  copy.removeAttribute('data-height');
  copy.removeAttribute('style');
  copy.setAttribute('version', '1.1');
  return `<?xml version="1.0" encoding="UTF-8"?>\n${new XMLSerializer().serializeToString(copy)}\n`;
}

const CRC = Array.from({ length: 256 }, (_, n) => {
  let c = n;
  for (let k = 0; k < 8; k += 1) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
  return c >>> 0;
});
function crc32(bytes) {
  let c = 0xffffffff;
  for (const b of bytes) c = CRC[(c ^ b) & 0xff] ^ (c >>> 8);
  return (c ^ 0xffffffff) >>> 0;
}

/** A PNG with its resolution written into it (the pHYs block), so that a
 *  journal's system reads it as `dpi` dots per inch. */
function withResolution(png, dpi) {
  const perMetre = Math.round(dpi / 0.0254);
  const block = new Uint8Array(21);
  const view = new DataView(block.buffer);
  view.setUint32(0, 9);
  block.set([0x70, 0x48, 0x59, 0x73], 4);
  view.setUint32(8, perMetre);
  view.setUint32(12, perMetre);
  block[16] = 1;
  view.setUint32(17, crc32(block.subarray(4, 17)));
  // After the signature (8 bytes) and the IHDR block (25 bytes).
  const out = new Uint8Array(png.length + block.length);
  out.set(png.subarray(0, 33), 0);
  out.set(block, 33);
  out.set(png.subarray(33), 33 + block.length);
  return out;
}

/** The picture as a PNG file of `dpi` dots per inch, on white. */
export async function pngFile(picture, dpi) {
  const url = URL.createObjectURL(new Blob([svgFile(picture)], { type: 'image/svg+xml' }));
  try {
    const image = new Image();
    image.src = url;
    await image.decode();
    const [w, h] = [Number(picture.getAttribute('width').replace('mm', '')), Number(picture.dataset.height)];
    const canvas = document.createElement('canvas');
    canvas.width = Math.round((w / 25.4) * dpi);
    canvas.height = Math.round((h / 25.4) * dpi);
    const context = canvas.getContext('2d');
    context.fillStyle = '#ffffff';
    context.fillRect(0, 0, canvas.width, canvas.height);
    context.drawImage(image, 0, 0, canvas.width, canvas.height);
    const blob = await new Promise((done) => canvas.toBlob(done, 'image/png'));
    return new Blob([withResolution(new Uint8Array(await blob.arrayBuffer()), dpi)], { type: 'image/png' });
  } finally {
    URL.revokeObjectURL(url);
  }
}
