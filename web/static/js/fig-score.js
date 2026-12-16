// Figure: the fit behind the score. Every real variant is a point at the
// top and every possible single-base change a point at the bottom, each at
// its support; the logistic regression fitted to all of them runs from the
// one to the other, with its 95% range. Upright, the fitted share of real
// variants (both groups counting the same), or the same curve as the score.

import { versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { RULE, SOFT, axisBottom, axisLeftWidth, figure, keys, levelLine, levelName, middleY, round, text, textWidth, tickShare } from './print.js?v=BUILD';
import { possibleChanges, scoreModel, shuffler } from './score.js?v=BUILD';
import { state } from './state.js?v=BUILD';

const REAL = '#2a78d6';
const POSSIBLE = '#c8361b';

export const scoreFigure = {
  id: 'score',
  name: 'The fit behind the score',
  about: 'Real variants and possible changes by support, with the fitted curve.',
  genes: 'none',
  available: () => Boolean(scoreModel()),
  options: [
    { id: 'upright', label: 'Upright axis', choices: [['share', 'share of real variants'], ['score', 'score (log scale)']] },
  ],
  title: () => 'The score: a logistic regression of real variants against possible changes',
  draw,
};

const count = (n) => n.toLocaleString('en');

function draw({ width, smallest, letter, title, options }) {
  const model = scoreModel();
  const asScore = options.upright === 'score';
  const changes = possibleChanges(model);
  const random = shuffler(20260);

  const picture = figure({
    width, smallest, letter, title,
    label: `The fit behind the score: ${model.real.length} real variants and ${model.counts.arbitrary} possible changes by support, with the fitted curve`,
    legend: [
      { key: keys.dot(REAL, 1.6), name: `real variant (${count(model.real.length)})` },
      { key: keys.dot(POSSIBLE, 1.2), name: `possible change (${count(model.counts.arbitrary)})` },
      { key: keys.line('#000000', 1.1), name: asScore ? 'fitted curve, as the score' : 'fitted share' },
      { key: keys.band('#000000'), name: '95% range' },
      { key: keys.line(SOFT, 0.6), name: 'support of 1%' },
    ],
    body: (g, inner, paint, type) => {
      const height = Math.max(140, Math.min(260, inner * 0.55));
      const ticks = asScore ? [[0, '0'], ...[0.01, 0.1, 1, 10, 100].map((t) => [t, String(t)]), [Infinity, '∞']] : [[0, '0%'], [1, '50%'], [Infinity, '100%']];
      const labelWidth = axisLeftWidth(ticks.map(([, n]) => n), type.tick, type.base);
      const left = labelWidth + 2;
      const slot = Math.max(22, (inner - left) * 0.08);
      const [n0, n1] = [left, left + slot];
      const [x0, x1] = [n1 + 6, inner - 2];
      const [y0, y1] = [2, 2 + height];
      // The points lie in two rows at the ends of the upright axis; the
      // axis itself runs between the rows.
      const row = Math.max(8, height * 0.09);
      const [top, bottom] = [y0 + row, y1 - row];
      const [lowest, highest] = [0.002, 300];
      const yOf = asScore
        ? (s) => bottom - ((Math.log10(Math.min(highest, Math.max(lowest, s))) - Math.log10(lowest)) / (Math.log10(highest) - Math.log10(lowest))) * (bottom - top)
        : (s) => bottom - (s / (1 + s)) * (bottom - top);
      const yAt = (s) => (s === Infinity ? top : s === 0 ? bottom : yOf(s));
      const xOf = (s) => x0 + ((Math.log10(Math.min(1, Math.max(1e-6, s))) + 6) / 6) * (x1 - x0);

      for (const [a, b] of [[n0, n1], [x0, x1]]) {
        for (const [s] of ticks) g.append(svg('line', { x1: round(a), x2: round(b), y1: round(yAt(s)), y2: round(yAt(s)), stroke: '#e3e3e3', 'stroke-width': 0.5 }));
        g.append(svg('line', { x1: round(a), x2: round(b), y1: round(y1), y2: round(y1), stroke: RULE, 'stroke-width': 0.5 }));
      }
      g.append(svg('line', { x1: round(n0), x2: round(n0), y1: round(y0), y2: round(y1), stroke: RULE, 'stroke-width': 0.5 }));
      for (const [s, name] of ticks) {
        g.append(svg('line', { x1: round(n0 - 2.5), x2: round(n0), y1: round(yAt(s)), y2: round(yAt(s)), stroke: RULE, 'stroke-width': 0.5 }));
        g.append(text(n0 - 4, middleY(yAt(s), type.tick), name, type.tick, { anchor: 'end' }));
      }
      g.append(text(n0 - 4 - Math.max(...ticks.map(([, n]) => textWidth(n, type.tick))) - type.base * 0.5, (y0 + y1) / 2, asScore ? 'Score (log scale)' : 'Share that are real variants', type.base, { anchor: 'middle', rotate: -90 }));
      for (let e = -6; e <= 0; e += 1) g.append(svg('line', { x1: round(xOf(10 ** e)), x2: round(xOf(10 ** e)), y1: round(y0), y2: round(y1), stroke: '#e3e3e3', 'stroke-width': 0.5 }));

      // Every possible change, a dot each; then every real variant.
      const dots = [];
      const tall = row * 1.5;
      for (const [low, wide, n] of changes.cells) {
        const [a, b] = [x0 + ((low + 6) / 6) * (x1 - x0), x0 + ((Math.min(0, low + wide) + 6) / 6) * (x1 - x0)];
        for (let i = 0; i < n; i += 1) dots.push(`M${(a + random() * (b - a)).toFixed(1)} ${(bottom - tall / 2 + random() * tall).toFixed(1)}h0`);
      }
      for (let i = 0; i < changes.never; i += 1) dots.push(`M${(n0 + 3 + random() * (slot - 6)).toFixed(1)} ${(bottom - tall / 2 + random() * tall).toFixed(1)}h0`);
      g.append(svg('path', { d: dots.join(''), stroke: POSSIBLE, 'stroke-width': 1, 'stroke-linecap': 'round', 'stroke-opacity': 0.35, fill: 'none' }));
      for (const variant of model.real) {
        const seen = variant.support > 0;
        g.append(svg('circle', { cx: round(seen ? xOf(variant.support) : n0 + 3 + random() * (slot - 6)), cy: round(top - tall / 2 + random() * tall), r: 1.3, fill: REAL, 'fill-opacity': 0.8 }));
      }

      // The limits of the verdict, the 1% line, the band and the curve.
      levelLine(g, yOf(state.limit), x0, x1);
      levelLine(g, yOf(0.1), x0, x1);
      g.append(svg('line', { x1: round(xOf(0.01)), x2: round(xOf(0.01)), y1: round(y0), y2: round(y1), stroke: SOFT, 'stroke-width': 0.6 }));
      const samples = Array.from({ length: 121 }, (_, i) => 10 ** (-6 + i / 20));
      const band = [...samples.map((s) => `${xOf(s).toFixed(1)},${yOf(model.interval(s)[1]).toFixed(1)}`), ...[...samples].reverse().map((s) => `${xOf(s).toFixed(1)},${yOf(model.interval(s)[0]).toFixed(1)}`)];
      g.append(svg('polygon', { points: band.join(' '), fill: '#000000', 'fill-opacity': 0.18 }));
      g.append(svg('polyline', { points: samples.map((s) => `${xOf(s).toFixed(1)},${yOf(model.score(s)).toFixed(1)}`).join(' '), fill: 'none', stroke: '#ffffff', 'stroke-width': 3, 'stroke-linejoin': 'round' }));
      g.append(svg('polyline', { points: samples.map((s) => `${xOf(s).toFixed(1)},${yOf(model.score(s)).toFixed(1)}`).join(' '), fill: 'none', stroke: '#000000', 'stroke-width': 1.1, 'stroke-linejoin': 'round' }));
      g.append(svg('line', { x1: round(n0 + 3), x2: round(n1 - 3), y1: round(yOf(model.never)), y2: round(yOf(model.never)), stroke: '#000000', 'stroke-width': 1.1 }));
      levelName(g, yOf(state.limit), x1, `supported from ${state.limit}`, type.tick);
      levelName(g, yOf(0.1), x1, 'needs confirmation up to 0.1', type.tick);

      // The scale of support.
      const scale = (e) => xOf(10 ** e);
      scale.ticks = [-5, -4, -3, -2, -1, 0];
      const below = axisBottom(g, scale, { y: y1, from: x0, to: x1, size: type.tick, label: (e) => tickShare(10 ** e), name: 'Support (log scale)', nameSize: type.base });
      g.append(text((n0 + n1) / 2, y1 + 2.5 + type.tick, 'never', type.tick, { anchor: 'middle' }));
      g.append(text((n0 + n1) / 2, y1 + 2.5 + type.tick * 2.1, 'seen', type.tick, { anchor: 'middle' }));
      return y1 + below;
    },
  });

  const table = [['support', 'score', 'score_low', 'score_high', 'share_equal_groups'],
    ...Array.from({ length: 61 }, (_, i) => 10 ** (-6 + i / 10)).map((s) => {
      const score = model.score(s);
      const [lo, hi] = model.interval(s);
      return [s.toPrecision(3), score.toPrecision(4), lo.toPrecision(4), hi.toPrecision(4), (score / (1 + score)).toPrecision(4)];
    }),
    ['never_seen', model.never.toPrecision(4), '', '', (model.never / (1 + model.never)).toPrecision(4)]];
  const caption = `The score of a difference is a logistic regression of real variants (${count(model.real.length)} single-base variants of ${model.alleles} alleles accepted as real; at the top) against all ${count(model.counts.arbitrary)} possible single-base changes in the same genes (at the bottom), on their support: the lowest frequency compatible with the counts of the best population (one-sided 95% bound). `
    + `${asScore ? 'The curve is shown as the score, the fitted odds for groups of equal size, on a log scale; real variants lie at infinity and possible changes at 0. ' : 'The curve is shown as the fitted share of real variants for groups of equal size; the score is this share written as odds, so 50% is a score of 1. '}`
    + `The shaded band is its 95% range. Changes never seen by any dataset are scored directly, at the left. Points are spread out up and down only so that they hide each other less. Dashed lines: the limits of the verdict (supported from ${state.limit}, needs confirmation up to 0.1); the vertical line marks a support of 1%. Fitted by ${versionWords()}.`;
  return { picture, table, caption };
}
