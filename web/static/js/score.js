// The score of a difference: the curve of the run, and the picture that
// places a difference on it.

import { el, hint, plural, svg } from './dom.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { given, number, parseTSV } from './tsv.js?v=BUILD';
import { pct, percent, scoreText } from './words.js?v=BUILD';

/** The curve the scores of this run come from (score_model.tsv), with the
 *  real variants it was drawn through. Worked out once per result. */
export function scoreModel() {
  if (state.model !== undefined) return state.model;
  state.model = null;
  const text = state.files['score_model.tsv'];
  if (!text) return null;
  const lines = text.split('\n').map((line) => line.split('\t'));
  const value = (key) => (lines.find((f) => f[0] === key) || [])[1];
  const beta = ['b0', 'b1', 'b2'].map((key) => Number(value(key)));
  const never = Number(value('never'));
  const c = (value('cov') || '').split(',').map(Number);
  if (!Number.isFinite(never) || beta.some((b) => !Number.isFinite(b)) || c.length !== 6) return null;
  const cov = [[c[0], c[1], c[2]], [c[1], c[3], c[4]], [c[2], c[4], c[5]]];
  const counts = Object.fromEntries(['arbitrary', 'arbitrary_seen', 'trusted', 'trusted_seen'].map((key) => [key, Number(value(key))]));
  // The share of transitions among the real variants and among all
  // possible changes: the possible changes are weighted from theirs to
  // that of the real variants.
  const mix = { trusted: Number(value('transitions_trusted')), arbitrary: Number(value('transitions_arbitrary')) };
  const curve = (support) => {
    const x = Math.log10(Math.min(1, Math.max(1e-6, support)));
    const basis = [1, x, x * x];
    const log = basis.reduce((sum, b, i) => sum + b * beta[i], 0);
    let variance = 0;
    for (let i = 0; i < 3; i += 1) for (let j = 0; j < 3; j += 1) variance += basis[i] * cov[i][j] * basis[j];
    return [log, Math.sqrt(Math.max(0, variance))];
  };
  const score = (support) => (support > 0 ? Math.max(never, Math.exp(curve(support)[0])) : never);
  const interval = (support) => {
    const [log, se] = curve(support);
    return [Math.max(Math.min(never, score(support)), Math.exp(log - 1.96 * se)), Math.max(never, Math.exp(log + 1.96 * se))];
  };
  // The real variants: with their names when this run made the curve
  // itself, otherwise only their supports as kept with the curve.
  const levels = state.files['score_levels.tsv'] ? parseTSV(state.files['score_levels.tsv']) : [];
  const own = levels.some((r) => r.score_source === 'run');
  const accepted = new Set(state.alleles.filter((a) => given(a.yardstick)).map((a) => a.allele_name));
  const named = new Map();
  if (own) for (const name of accepted) for (const v of state.variants.get(name) || []) {
    if (v.type === 'SNV' && v.build === state.build) named.set(`${v.contig}|${v.genome_pos}|${v.query_variant}`, v);
  }
  const real = own && named.size
    ? [...named.values()].map((v) => ({ support: number(v.support), label: `${given(v.rsid) ? v.rsid : 'no rsID'} in ${v.gene}` }))
    : lines.filter((f) => f[0] === 'real').map((f) => ({ support: Number(f[1]), label: 'a variant of a real allele' }));
  const tail = lines.filter((f) => f[0] === 'tail').map((f) => ({ support: Number(f[1]), share: Number(f[2]) }));
  // Every possible change that was seen, counted by support in hundredths
  // of a step of ten: fine enough to draw each of them where it lies.
  const possible = lines.filter((f) => f[0] === 'possible' && f[2]).map((f) => {
    const [transitions, transversions] = f[2].split(',').map(Number);
    return { support: Number(f[1]), transitions, transversions };
  });
  // Share of all possible changes supported at least this well.
  const chance = (support) => (support > 0 ? (tail.filter((t) => t.support <= support * (1 + 1e-9)).pop() || { share: 1 }).share : 1);
  // The smallest support whose score reaches a limit.
  const supportAt = (limit) => {
    if (score(1) < limit) return NaN;
    let [low, high] = [-6, 0];
    for (let i = 0; i < 50; i += 1) {
      const middle = (low + high) / 2;
      if (score(10 ** middle) >= limit) high = middle; else low = middle;
    }
    return 10 ** high;
  };
  state.model = {
    never, beta, counts, mix, score, interval, real, own, levels, chance, supportAt,
    tail, possible,
    seenShare: counts.arbitrary_seen / counts.arbitrary,
    alleles: accepted.size,
    genes: new Set(state.alleles.filter((a) => accepted.has(a.allele_name)).map((a) => a.gene)).size,
  };
  return state.model;
}

// A row of numbers that looks random and is the same every time, so that
// the points of a picture stay where they are when it is drawn again.
function shuffler(seed) {
  let a = seed;
  return () => {
    a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Every possible change of the model, as needed to draw each one: how
 *  many were never seen, and for those that were seen `cells` of
 *  [log10 of the lowest support, width in steps of ten, how many, how
 *  many as weighted in the fit]. An analysis kept from an earlier version
 *  has them only in eighths of a step of ten, and only as weighted. */
function possibleChanges(model) {
  const total = model.counts.arbitrary;
  const { trusted, arbitrary } = model.mix;
  // What a possible transition and a possible transversion count for.
  const weight = arbitrary > 0 && arbitrary < 1 ? [trusted / arbitrary, (1 - trusted) / (1 - arbitrary)] : [1, 1];
  const exact = model.possible.length > 0;
  const cells = exact
    ? model.possible.map((c) => [Math.log10(c.support), 0.01, c.transitions + c.transversions, c.transitions * weight[0] + c.transversions * weight[1]])
    : model.tail.slice(0, 48).map((t, k) => (t.share - (model.tail[k + 1] ? model.tail[k + 1].share : 0)) * total).map((n, k) => [-6 + k / 8, 1 / 8, Math.round(n), n]);
  const seen = cells.reduce((sum, c) => sum + c[2], 0);
  return { cells, seen, never: Math.max(0, total - seen), neverWeighted: Math.max(0, total - model.counts.arbitrary_seen), weighted: !exact };
}

/** The share of points that are real variants, counted directly to hold
 *  against the curve: among the points never seen, and in each slice of
 *  half a step of ten of support. Possible changes count as weighted in
 *  the fit, and the two groups count the same, as on the axis of the
 *  picture. The range is the 95% range (Wilson) of a share of that many
 *  points, put on that axis. Each is { at, from, to, real, possible, share, low, high },
 *  with `at` the mean place of the points (log10 of support; null for
 *  those never seen). Slices without any point are left out. */
function countedShares(model, changes) {
  const z = 1.96;
  // A share of the points as they are, as the share it would be if the
  // real variants were as many as the possible changes.
  const times = model.counts.arbitrary / Math.max(1, model.counts.trusted);
  const even = (p) => (p >= 1 ? 1 : (p * times) / (p * times + 1 - p));
  const counted = (real, possible, where) => {
    const n = real + possible;
    const p = real / n;
    const middle = (p + (z * z) / (2 * n)) / (1 + (z * z) / n);
    const half = (z * Math.sqrt((p * (1 - p)) / n + (z * z) / (4 * n * n))) / (1 + (z * z) / n);
    return { ...where, real, possible, share: even(p), low: even(Math.max(0, middle - half)), high: even(Math.min(1, middle + half)) };
  };
  const slice = (x) => Math.min(11, Math.max(0, Math.floor((x + 6) * 2 + 1e-6)));
  const slices = Array.from({ length: 12 }, () => ({ real: 0, possible: 0, sum: 0 }));
  let never = 0;
  for (const variant of model.real) {
    if (!(variant.support > 0)) { never += 1; continue; }
    const x = Math.log10(Math.min(1, Math.max(1e-6, variant.support)));
    const into = slices[slice(x)];
    into.real += 1;
    into.sum += x;
  }
  for (const [low, wide, , weighted] of changes.cells) {
    const into = slices[slice(low)];
    into.possible += weighted;
    into.sum += weighted * (low + wide / 2);
  }
  const shares = [];
  if (never + changes.neverWeighted > 0) shares.push(counted(never, changes.neverWeighted, { at: null, from: 0, to: 0 }));
  slices.forEach((s, k) => {
    if (s.real + s.possible > 0) shares.push(counted(s.real, s.possible, { at: s.sum / (s.real + s.possible), from: 10 ** (-6 + k / 2), to: 10 ** (-6 + (k + 1) / 2) }));
  });
  return shares;
}

// What the upright axis of the picture shows: the fitted share of real
// variants ('share'), or the same curve as the score ('score'). Kept for
// the pictures drawn later.
let upright = 'share';

/** A picture of what a difference was compared with: the logistic
 *  regression the score comes from, over the axis of support. Every real
 *  variant is a point at the upper end of the upright axis and every
 *  possible change a point at its lower end; the fitted curve runs from
 *  the one to the other, with its uncertainty, the two limits of the
 *  verdict, and the share counted directly in slices of the axis to hold
 *  against the curve. `view` is what the upright axis shows: the share of
 *  points that are real variants ('share', from 0% to 100%), or the same
 *  curve as the score ('score': the share as odds, on a log scale). `v`
 *  marks one difference; without it the picture shows the fit alone. */
export function comparisonChart(v, view = upright) {
  const model = scoreModel();
  if (!model) return null;
  const asScore = view === 'score';
  const support = v ? number(v.support) : NaN;
  const W = 700;
  const [slot0, slot1, x0, x1] = [52, 104, 122, 688];
  // The plot, with its title and legend above and the axis of support
  // below. Its upright axis runs between two lines with room beyond
  // them: the points lie on those lines, spread out around them.
  const PLOT = { top: 78, bottom: 296 };
  const AXIS = { top: PLOT.top + 24, bottom: PLOT.bottom - 28 };
  const ROW1 = { top: AXIS.top - 15, bottom: AXIS.top + 15 };
  const ROW0 = { top: AXIS.bottom - 19, bottom: AXIS.bottom + 19 };
  const H = PLOT.bottom + 38;
  const middle = (slot0 + slot1) / 2;
  const xOf = (s) => (s > 0 ? x0 + ((Math.log10(Math.min(1, Math.max(1e-6, s))) + 6) / 6) * (x1 - x0) : middle);
  // Where a score lies on the upright axis. As a share: of the points
  // with this support, the share that are real variants when the two
  // groups count the same, which is score / (1 + score). (Counted as they
  // are, there are so many more possible changes that the share would
  // stay near 0 everywhere.) As a score: on a log scale between two
  // scores that no support reaches.
  const [lowest, highest] = [0.002, 300];
  const yOf = asScore
    ? (score) => AXIS.bottom - ((Math.log10(Math.min(highest, Math.max(lowest, score))) - Math.log10(lowest)) / (Math.log10(highest) - Math.log10(lowest))) * (AXIS.bottom - AXIS.top)
    : (score) => AXIS.bottom - (score / (1 + score)) * (AXIS.bottom - AXIS.top);
  // A share, as the score it stands for.
  const scoreOf = (share) => (share >= 1 ? Infinity : share / (1 - share));
  const yShare = (share) => (share >= 1 ? AXIS.top : yOf(scoreOf(share)));
  const said = (share) => (asScore ? `a score of ${share > 0 ? scoreText(scoreOf(share)) : '0'}` : percent(share));
  const changes = possibleChanges(model);
  const count = (n) => n.toLocaleString('en');
  const picture = svg('svg', { viewBox: `0 0 ${W} ${H}`, class: 'compare', role: 'img',
    'aria-label': `The fit behind the score, over the axis of support: ${count(model.real.length)} real variants and ${count(model.counts.arbitrary)} possible changes as points, and a curve that runs from the possible changes to the real variants, shown ${asScore ? 'as the score on a log scale' : 'as the fitted share of real variants when both groups count the same'}.${v ? ` This difference has a support of ${support > 0 ? percent(support) : 'zero (never seen)'} and a score of ${scoreText(Number(v.score))}.` : ''}` });
  const text = (x, y, cls, words, anchor = 'middle') => svg('text', { x, y, class: cls, 'text-anchor': anchor }, words);

  // What the marks mean, drawn as the plot draws them: each key is a
  // function that draws the mark at (x, y) into a group. Rows of keys
  // with their names stand above the plot, under its title.
  const keys = {
    curve: (g, x, y) => g.append(svg('line', { x1: x, x2: x + 16, y1: y, y2: y, class: 'curve' })),
    band: (g, x, y) => g.append(svg('rect', { x, y: y - 5, width: 16, height: 10, class: 'band' })),
    limits: (g, x, y) => g.append(svg('line', { x1: x, x2: x + 16, y1: y - 3, y2: y - 3, class: 'limit high' }), svg('line', { x1: x, x2: x + 16, y1: y + 3, y2: y + 3, class: 'limit low' })),
    onePercent: (g, x, y) => g.append(svg('line', { x1: x + 8, x2: x + 8, y1: y - 6, y2: y + 6, class: 'one-percent' })),
    this: (g, x, y) => g.append(svg('line', { x1: x + 8, x2: x + 8, y1: y - 6, y2: y + 6, class: 'this' }), svg('circle', { cx: x + 8, cy: y, r: 3, class: 'this-dot' })),
    real: (g, x, y) => g.append(...[[3, 2], [8, -2], [13, 1]].map(([dx, dy]) => svg('circle', { cx: x + dx, cy: y + dy, r: 2.3, class: 'real-dot' }))),
    possible: (g, x, y) => g.append(...[[2, 2], [6, -2], [10, 1], [14, -1]].map(([dx, dy]) => svg('circle', { cx: x + dx, cy: y + dy, r: 1.5, class: 'possible-key' }))),
    counted: (g, x, y) => g.append(svg('line', { x1: x, x2: x + 16, y1: y, y2: y, class: 'seen-range' }), svg('line', { x1: x + 8, x2: x + 8, y1: y - 6, y2: y + 6, class: 'seen-range' }), svg('circle', { cx: x + 8, cy: y, r: 3, class: 'seen-dot' })),
  };
  const rows = [
    [['real', asScore ? 'real variant (upper edge)' : 'real variant (at 100%)'], ['possible', asScore ? 'possible change (lower edge)' : 'possible change (at 0%)'], ['curve', asScore ? 'score: the fitted curve' : 'fitted curve'], ['band', 'its 95% range']],
    [['counted', `${asScore ? 'score' : 'share'} counted in a slice of the axis (across: the slice; up and down: its 95% range)`]],
    [['limits', 'limits for the verdict'], ['onePercent', 'a support of 1%'], ...(v ? [['this', 'this difference']] : [])],
  ];
  rows.forEach((row, i) => {
    let x = slot0;
    for (const [key, name] of row) {
      const group = svg('g', {});
      keys[key](group, x, PLOT.top - 12.5 - 15 * (rows.length - 1 - i));
      group.append(text(x + 21, PLOT.top - 9 - 15 * (rows.length - 1 - i), 'key-name', name, 'start'));
      picture.append(group);
      // About 5 units for a letter of this size.
      x += 21 + name.length * 5 + 14;
    }
  });
  picture.append(text(slot0, PLOT.top - 12 - 15 * rows.length, 'plot-title', asScore
    ? 'The fit behind the score, as the score: the fitted share written as odds'
    : 'The fit behind the score: the fitted share of real variants (both groups counting the same)', 'start'));

  // The ground, and the two axes with their names.
  picture.append(svg('rect', { x: slot0, y: PLOT.top, width: slot1 - slot0, height: PLOT.bottom - PLOT.top, class: 'panel' }));
  picture.append(svg('rect', { x: x0, y: PLOT.top, width: x1 - x0, height: PLOT.bottom - PLOT.top, class: 'panel' }));
  const centre = (PLOT.top + PLOT.bottom) / 2;
  picture.append(svg('text', { x: 11, y: centre, class: 'axis-name', 'text-anchor': 'middle', transform: `rotate(-90 11 ${centre})` }, asScore ? 'Score (log scale)' : 'Share that are real variants'));
  for (let decade = -6; decade <= 0; decade += 1) {
    picture.append(svg('line', { x1: xOf(10 ** decade), x2: xOf(10 ** decade), y1: PLOT.top, y2: PLOT.bottom, class: 'grid' }));
    if (decade > -6) picture.append(text(xOf(10 ** decade), PLOT.bottom + 14, 'tick', `${Number((100 * 10 ** decade).toPrecision(1))}%`, decade === 0 ? 'end' : 'middle'));
  }
  picture.append(text(middle, PLOT.bottom + 14, 'tick', 'never seen'));
  picture.append(text((x0 + x1) / 2, PLOT.bottom + 29, 'axis-name', 'Support: the lowest plausible frequency in the best population (log scale)'));
  for (const [score, name] of asScore ? [0.01, 0.1, 1, 10, 100].map((tick) => [tick, String(tick)]) : [[0, '0%'], [1, '50%'], [Infinity, '100%']]) {
    const y = score === Infinity ? AXIS.top : yOf(score);
    picture.append(svg('line', { x1: slot0, x2: x1, y1: y, y2: y, class: 'grid' }));
    picture.append(text(slot0 - 5, y + 3, 'tick', name, 'end'));
  }

  // Each point lies at its support; up and down the points are only
  // spread out around their line, so that they hide each other less.
  const random = shuffler(20260);
  // Every possible change is one point. They are far too many for a mark
  // each, so they are drawn as a few paths of dots (a line of no length
  // with round ends), one on top of the other: where points crowd, the
  // band gets darker.
  const layers = [[], [], []];
  const dot = (x, y) => layers[Math.floor(random() * layers.length)].push(`M${x.toFixed(1)} ${y.toFixed(1)}h.01`);
  const tall0 = ROW0.bottom - ROW0.top - 4;
  for (const [low, wide, n] of changes.cells) {
    const [left, right] = [x0 + ((low + 6) / 6) * (x1 - x0), x0 + ((Math.min(0, low + wide) + 6) / 6) * (x1 - x0)];
    for (let i = 0; i < n; i += 1) dot(left + random() * (right - left), ROW0.top + 2 + random() * tall0);
  }
  for (let i = 0; i < changes.never; i += 1) dot(slot0 + 7 + random() * (slot1 - slot0 - 14), ROW0.top + 2 + random() * tall0);
  const row0 = svg('g', { class: 'possible-dots' });
  row0.append(svg('title', {}, `All ${count(model.counts.arbitrary)} possible changes, each a point at its support: ${count(changes.seen)} that some dataset has seen and ${count(changes.never)} that none has.${changes.weighted ? ' This analysis was kept from an earlier version of igpop: the two numbers are weighted by kind, as in the fit, and the points are placed less finely.' : ''}`));
  // A sheet under the points, so that the whole band answers the pointer.
  row0.append(svg('rect', { x: slot0, y: ROW0.top, width: x1 - slot0, height: ROW0.bottom - ROW0.top, class: 'sheet' }));
  for (const layer of layers) row0.append(svg('path', { d: layer.join('') }));
  picture.append(row0);
  // Every real variant is one point, with its name.
  const tall1 = ROW1.bottom - ROW1.top - 6;
  for (const variant of [...model.real].sort((a, b) => a.support - b.support)) {
    const seen = variant.support > 0;
    const point = svg('circle', { cx: seen ? xOf(variant.support) : slot0 + 8 + random() * (slot1 - slot0 - 16), cy: ROW1.top + 3 + random() * tall1, r: 2.3, class: 'real-dot' });
    point.append(svg('title', {}, `${variant.label}: ${seen ? `support ${percent(variant.support)}` : 'never seen'}`));
    picture.append(point);
  }

  // The limits of the verdict, and the frequency a variant must
  // demonstrably reach to be called common.
  picture.append(svg('line', { x1: slot0, x2: x1, y1: yOf(state.limit), y2: yOf(state.limit), class: 'limit high' }));
  picture.append(svg('line', { x1: slot0, x2: x1, y1: yOf(0.1), y2: yOf(0.1), class: 'limit low' }));
  picture.append(svg('line', { x1: xOf(0.01), x2: xOf(0.01), y1: PLOT.top, y2: PLOT.bottom, class: 'one-percent' }));

  // The curve of the regression with its range, from the possible
  // changes to the real variants; over the points it has an edge in the
  // colour of the ground. A change never seen has a line of its own.
  const samples = Array.from({ length: 121 }, (_, i) => 10 ** (-6 + i / 20));
  const band = [...samples.map((s) => `${xOf(s).toFixed(1)},${yOf(model.interval(s)[1]).toFixed(1)}`),
    ...[...samples].reverse().map((s) => `${xOf(s).toFixed(1)},${yOf(model.interval(s)[0]).toFixed(1)}`)];
  picture.append(svg('polygon', { points: band.join(' '), class: 'band' }));
  for (const cls of ['curve-edge', 'curve']) {
    picture.append(svg('polyline', { points: samples.map((s) => `${xOf(s).toFixed(1)},${yOf(model.score(s)).toFixed(1)}`).join(' '), class: cls }));
    picture.append(svg('line', { x1: slot0 + 8, x2: slot1 - 8, y1: yOf(model.never), y2: yOf(model.never), class: cls }));
  }
  // What the curve has to pass through: the share counted directly in
  // each slice of the axis. Across: the slice the circle stands for. Up
  // and down: its range.
  for (const slice of countedShares(model, changes)) {
    const seen = slice.at !== null;
    const x = seen ? xOf(10 ** slice.at) : middle;
    const mark = svg('g', { class: 'seen' });
    mark.append(svg('title', {}, `Counted directly: ${count(slice.real)} of the ${count(model.counts.trusted)} real variants (${percent(slice.real / model.counts.trusted)}) and ${percent(slice.possible / model.counts.arbitrary)} of all possible changes ${seen ? `have a support from ${percent(slice.from)} to ${percent(slice.to)}` : 'have never been seen'}. ${asScore ? `That is ${said(slice.share)}` : `With both groups counting the same, ${slice.real ? percent(slice.share) : 'none'} of these points are real variants`} (95% range ${asScore ? `${slice.low > 0 ? scoreText(scoreOf(slice.low)) : '0'} to ${scoreText(scoreOf(slice.high))}` : `${percent(slice.low)} to ${percent(slice.high)}`}). The curve gives ${asScore ? scoreText(model.score(seen ? 10 ** slice.at : 0)) : percent(model.score(seen ? 10 ** slice.at : 0) / (1 + model.score(seen ? 10 ** slice.at : 0)))} here.`));
    mark.append(svg('line', { x1: (seen ? xOf(slice.from) : slot0 + 8) + 2, x2: (seen ? xOf(slice.to) : slot1 - 8) - 2, y1: yShare(slice.share), y2: yShare(slice.share), class: 'seen-range' }));
    mark.append(svg('line', { x1: x, x2: x, y1: yShare(slice.high), y2: yShare(slice.low), class: 'seen-range' }));
    mark.append(svg('circle', { cx: x, cy: yShare(slice.share), r: 3.4, class: 'seen-dot' }));
    picture.append(mark);
  }

  // The names of the two limits, at the right end where little else lies.
  picture.append(text(x1 - 5, yOf(state.limit) - 4, 'limit-name', `supported from a score of ${state.limit}`, 'end'));
  picture.append(text(x1 - 5, yOf(0.1) - 4, 'limit-name', 'needs confirmation up to a score of 0.1', 'end'));

  if (v) {
    const at = xOf(support);
    picture.append(svg('line', { x1: at, x2: at, y1: PLOT.top, y2: PLOT.bottom, class: 'this' }));
    picture.append(svg('circle', { cx: at, cy: yOf(Number(v.score)), r: 4.5, class: 'this-dot' }));
    picture.append(text(x1, PLOT.top - 12 - 15 * rows.length, 'this-label', `this difference: score ${scoreText(Number(v.score))}`, 'end'));
  }
  return picture;
}

/** The picture with the switch for its upright axis: the fitted share of
 *  real variants, or the same curve as the score. */
export function comparisonFigure(v) {
  const holder = el('div', { class: 'scroll' }, comparisonChart(v));
  const choices = [['share', 'Share of real variants'], ['score', 'Score']].map(([view, name]) => {
    const button = el('button', { type: 'button', class: 'ghost view-choice', 'aria-pressed': String(view === upright), text: name });
    button.addEventListener('click', () => {
      upright = view;
      for (const other of choices) other.setAttribute('aria-pressed', String(other === button));
      holder.replaceChildren(comparisonChart(v));
    });
    return button;
  });
  return el('div', { class: 'compare-figure' },
    el('p', { class: 'view-switch', role: 'group', 'aria-label': 'What the upright axis shows' }, el('span', { class: 'muted', text: 'Upright axis: ' }), choices),
    holder);
}

/** Why and how the possible changes are weighted, in words; nothing
 *  where the two groups have the same mix of kinds. */
export function mixWords(model) {
  const { trusted, arbitrary } = model.mix;
  if (!(trusted > 0) || !(arbitrary > 0) || Math.abs(trusted - arbitrary) < 0.005) return '';
  return ` One thing is set right first. ${pct(arbitrary)} of all possible changes are transitions (A with G, C with T), but ${pct(trusted)} of the real variants are, and a transition is more often a variant that people carry. The possible changes are therefore weighted so that transitions are as frequent among them as among the real variants: an error then gets no less credit than a real variant for being a transition.`;
}

/** How to read the picture, for the "?" beside it. `brief` leaves out
 *  what the page around the picture already says. */
export function comparisonHelp(model, brief = false) {
  const each = Math.round(model.counts.arbitrary / Math.max(1, model.counts.trusted));
  const weighted = mixWords(model) ? ' In the fit and in the circles a possible transition counts for more than a possible transversion, so that both groups have the same mix of the two kinds.' : '';
  return el('span', { class: 'help-text' },
    brief ? null : el('span', { text: model.own
      ? `The real variants are the ${model.real.length} distinct single-base variants of the ${model.alleles} alleles (${plural(model.genes, 'gene')}) that this run accepts as real, namely the database alleles and the candidates whose whole sequence was found on several phased chromosomes. All possible changes are the ${model.counts.arbitrary.toLocaleString('en')} single-base changes that are possible in the genes of the run, which is what an arbitrary error looks like.${mixWords(model)}`
      : `The scores of this run come from igpop's built-in curve, because the run has too few established alleles to make its own. The curve was made from ${model.counts.trusted} real variants and ${model.counts.arbitrary.toLocaleString('en')} possible changes in human IGHV genes.` }),
    el('span', { text: `The plot is the fit itself. Every real variant is a blue point (a 1 for the fit) and every possible change a red point (a 0), each at its support. A real variant lies at 100% and a possible change at 0%; around those two lines the points are spread out up and down, only so that they hide each other less. Point at a real variant for its name. A logistic regression is fitted to all these points at once. Its curve runs from the red points to the blue points: at each support it gives the share of points that are real variants. There are about ${each} possible changes for every real variant, so the share is shown as it would be if the two groups were equally large; counted as they are, it would stay near 0% everywhere. At 50% a support is as typical of one group as of the other.` }),
    el('span', { text: `The score is this same curve, written as odds: the share divided by the rest. 50% is a score of 1, 91% a score of 10 and 9% a score of 0.1. The switch above the plot changes only what the upright axis shows: the share from 0% to 100%, where the curve is an S, or the score on a log scale, where the same curve is nearly straight. On the score axis the points have no place of their own (a point is all or nothing), so they lie along its upper and lower edge. A change that no dataset has seen is not part of the curve: its score is counted directly, from how many of each group were never seen.` }),
    el('span', { text: `The curve cannot pass through single points: a point is either a real variant or a possible change, and the curve is a share of points. What it has to pass through are the open circles. A share can only be counted over a group of points, not at one single support, so the axis is cut into slices of equal width, half a step of ten each (from 0.1% to 0.32%, from 0.32% to 1%, and so on), and each slice gets one circle. The slices are fixed; they are not chosen to suit the curve. The bar across a circle shows its slice, and the circle sits at the average support of the points in it. Its height is the share of the real variants found in the slice, against the share of the possible changes found there. The bar up and down is the 95% range of that share: it is long where a slice holds few real variants. Where the circles lie on the curve, the curve fits.${weighted}` }),
    brief ? null : el('span', { text: `The limits for the verdict (${state.limit} for "supported", which you can move above the list of alleles, and 0.1 for "needs confirmation") are conventions, not measurements. Where likelihood ratios are used, 1 to 3 is usually read as weak, 3 to 10 as positive and 10 or more as strong evidence. Because the score is smooth, a difference just below a limit is nearly as well supported as one just above it: read the number, not only the verdict.` }));
}

/** The part of the evidence panel that shows what a single-base difference
 *  was compared with, and what its score is worth. */
export function comparison(v) {
  if (!given(v.score)) return null;
  const model = scoreModel();
  if (!model) return null;
  const score = Number(v.score);
  const [low, high] = given(v.score_low) ? [Number(v.score_low), Number(v.score_high)] : model.interval(number(v.support));
  const reading = score >= 10 ? 'That is strong evidence for a real variant.' : score >= state.limit && score > 1 ? 'That speaks for a real variant and is above the limit for a supported difference, without being strong evidence.'
    : score > 1 ? 'That speaks for a real variant, the more so the higher the score, but is not strong evidence by itself. "Inconclusive" means exactly that, not "ruled out".'
      : score > 0.1 ? 'That speaks mildly against a real variant without ruling it out.'
        : 'That is what an arbitrary change looks like: the difference needs confirmation from other data.';
  return el('div', { class: 'evidence-part' },
    el('h4', {}, 'Score against support ', hint('How to read this figure', comparisonHelp(model))),
    el('p', {}, `Score ${scoreText(score)} (95% range ${scoreText(low)} to ${scoreText(high)}). ${reading}`),
    comparisonFigure(v),
    v.score_basis === 'borrowed' ? el('p', { class: 'muted', text: 'An insertion or deletion: its score is read from the same line as a lower bound.' }) : null);
}

